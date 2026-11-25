"""Content-level duplicate check for the REVISE candidate set (read-only on the data).

Phase 1: one fingerprint per h5ad (obs names, per-obs total / detected genes / two exact gene-weighted sums).
Phase 2: compare fingerprints: identical count rows across files, and total-count correlation on shared obs names.
Writes OUT/<id>.npz per file and RESULT (json). Re-running skips fingerprints that already exist.

Run on qz with the REVISE venv python (needs h5py, numpy, pandas):
  DUP_ITEMS=items.json [DUP_EXTRA=extra.json] [DUP_OUT=dir] [DUP_RESULT=file.json] python st_duplicate_check.py
"""
import hashlib, json, os, re, sys, time, traceback
from multiprocessing import Pool
import h5py
import numpy as np

ITEMS = json.loads(open(os.environ['DUP_ITEMS']).read())      # [{id, path, kind: st|ref, platform, n_obs}]
OUT = os.environ.get('DUP_OUT', '/tmp/revise_inventory/fp')
RESULT = os.environ.get('DUP_RESULT', '/tmp/revise_inventory/dup_check.json')
EXTRA = json.loads(open(os.environ['DUP_EXTRA']).read()) if os.environ.get('DUP_EXTRA') else {}      # {peek: {name: h5ad}, list: {name: folder}}
CHUNK = 30_000_000
_W = {}


def text(a):
    return np.array([x.decode() if isinstance(x, bytes) else str(x) for x in a], dtype=object)


def index_of(g):
    k = g.attrs.get('_index', '_index')
    k = k.decode() if isinstance(k, bytes) else k
    a = g[k]
    if isinstance(a, h5py.Group):
        return text(a['categories'][:])[a['codes'][:]]
    return text(a[:])


def weight(gene, salt):
    key = (salt, gene)
    if key not in _W:
        _W[key] = int(hashlib.md5((salt + gene).encode()).hexdigest()[:5], 16) + 1   # < 2**20, so the sums stay exact in float64
    return _W[key]


def fingerprint(item):
    out = os.path.join(OUT, item['id'] + '.npz')
    if os.path.exists(out):
        return item['id'], 'cached'
    t0 = time.time()
    try:
        with h5py.File(item['path'], 'r') as f:
            names, genes = index_of(f['obs']), index_of(f['var'])
            n, m = len(names), len(genes)
            w1 = np.array([weight(g, 'a') for g in genes], dtype=np.float64)
            w2 = np.array([weight(g, 'b') for g in genes], dtype=np.float64)
            tot, nd, p1, p2 = (np.zeros(n) for _ in range(4))
            X = f['X']
            if isinstance(X, h5py.Dataset):
                for s in range(0, n, 20000):
                    a = np.asarray(X[s:s + 20000], dtype=np.float64)
                    e = s + len(a)
                    tot[s:e], nd[s:e], p1[s:e], p2[s:e] = a.sum(1), (a > 0).sum(1), a @ w1, a @ w2
            else:
                enc = X.attrs.get('encoding-type', X.attrs.get('h5sparse_format', b''))
                enc = enc.decode() if isinstance(enc, bytes) else str(enc)
                indptr = X['indptr'][:].astype(np.int64)
                major = len(indptr) - 1
                csr = enc.startswith('csr')
                assert major == (n if csr else m), (enc, major, n, m)
                a0 = 0
                while a0 < major:
                    a1 = int(np.searchsorted(indptr, indptr[a0] + CHUNK, 'right')) - 1
                    a1 = min(major, max(a0 + 1, a1))
                    lo, hi = int(indptr[a0]), int(indptr[a1])
                    if hi > lo:
                        d = np.asarray(X['data'][lo:hi], dtype=np.float64)
                        ix = np.asarray(X['indices'][lo:hi], dtype=np.int64)
                        mj = np.repeat(np.arange(a0, a1), np.diff(indptr[a0:a1 + 1]))
                        rows, cols = (mj, ix) if csr else (ix, mj)
                        tot += np.bincount(rows, d, n)
                        nd += np.bincount(rows, d > 0, n)
                        p1 += np.bincount(rows, d * w1[cols], n)
                        p2 += np.bincount(rows, d * w2[cols], n)
                    a0 = a1
        var_hash = hashlib.md5('\n'.join(sorted(genes)).encode()).hexdigest()
        tmp = out + '.tmp.npz'
        np.savez_compressed(tmp, names=names.astype(str), tot=tot, nd=nd, p1=p1, p2=p2, n_vars=m, var_hash=var_hash)
        os.replace(tmp, out)
        return item['id'], f'ok {n}x{m} {time.time() - t0:.0f}s'
    except Exception:
        return item['id'], 'ERROR ' + traceback.format_exc()[-600:]


def corr_on_shared(a_names, a_tot, b_names, b_tot):
    ia = {k: i for i, k in enumerate(a_names)}
    pairs = [(ia[k], j) for j, k in enumerate(b_names) if k in ia]
    if len(pairs) < 200:
        return len(pairs), None
    i, j = np.array(pairs).T
    x, y = np.log1p(a_tot[i]), np.log1p(b_tot[j])
    if x.std() == 0 or y.std() == 0:
        return len(pairs), None
    return len(pairs), float(np.corrcoef(x, y)[0, 1])


def compare(fps):
    import pandas as pd
    res = {}
    meta = {it['id']: it for it in ITEMS if it['id'] in fps}
    ids = sorted(fps)
    # 1. identical count rows (same counts on the same named genes), any platform, obs with total >= 20
    frames, denom = [], {}
    for k in ids:
        f = fps[k]
        keep = f['tot'] >= 20
        d = pd.DataFrame({'p1': f['p1'][keep], 'p2': f['p2'][keep], 'tot': f['tot'][keep], 'nd': f['nd'][keep]}).drop_duplicates()
        d['id'] = k
        denom[k] = len(d)
        frames.append(d)
    big = pd.concat(frames, ignore_index=True)
    dup = big[big.duplicated(['p1', 'p2', 'tot', 'nd'], keep=False)]
    j = dup.merge(dup, on=['p1', 'p2', 'tot', 'nd'])
    j = j[j.id_x < j.id_y]
    cnt = j.groupby(['id_x', 'id_y']).size().reset_index(name='shared')
    rows = []
    for r in cnt.itertuples():
        small = min(denom[r.id_x], denom[r.id_y])
        rows.append(dict(a=r.id_x, b=r.id_y, shared_rows=int(r.shared), rows_a=denom[r.id_x], rows_b=denom[r.id_y], frac_of_smaller=round(r.shared / max(small, 1), 4)))
    res['identical_rows'] = sorted(rows, key=lambda x: -x['frac_of_smaller'])[:400]
    res['identical_rows_pairs_total'] = len(rows)

    # 2. same obs names with correlated totals
    def norm(names, platform):
        pat = r'[ACGT]{16}' if platform == 'Visium' else (r's_\d{3}um_\d{5}_\d{5}' if platform == 'Visium HD' else None)
        if pat is None:
            return names, 1.0
        hit = [re.search(pat, x) for x in names[:2000]]
        ok = np.mean([h is not None for h in hit]) if len(hit) else 0
        if ok < 0.9:
            return names, float(ok)
        return np.array([(re.search(pat, x) or [x])[0] for x in names], dtype=object), float(ok)

    groups = {}
    for k in ids:
        groups.setdefault((meta[k]['kind'], meta[k]['platform'] if meta[k]['kind'] == 'st' else 'ref'), []).append(k)
    name_pairs, barcode_ok, visium_summary = [], {}, {}
    for (kind, platform), members in groups.items():
        normed = {}
        for k in members:
            normed[k], barcode_ok[k] = norm(fps[k]['names'], platform)
        if kind == 'st' and platform == 'Visium':
            vocab = {}
            for k in members:
                for b in normed[k]:
                    vocab.setdefault(b, len(vocab))
            F, B = len(members), len(vocab)
            M = np.zeros((F, B), dtype=np.float32); V = np.zeros((F, B), dtype=np.float32)
            for i, k in enumerate(members):
                col = np.array([vocab[b] for b in normed[k]])
                M[i, col] = np.log1p(fps[k]['tot']); V[i, col] = 1
            M2 = M * M
            sizes = V.sum(1)
            allc = []
            for i in range(F):
                nsh = V @ V[i]; sx = M @ V[i]; sy = V @ M[i]; sxy = M @ M[i]; sxx = M2 @ V[i]; syy = V @ M2[i]
                with np.errstate(all='ignore'):
                    c = (nsh * sxy - sx * sy) / np.sqrt((nsh * sxx - sx ** 2) * (nsh * syy - sy ** 2))
                for jx in range(i + 1, F):
                    if nsh[jx] >= 200 and nsh[jx] >= 0.5 * min(sizes[i], sizes[jx]) and np.isfinite(c[jx]):
                        allc.append((float(c[jx]), members[i], members[jx], int(nsh[jx])))
            allc.sort(reverse=True)
            cs = np.array([x[0] for x in allc]) if allc else np.array([0.0])
            visium_summary = dict(files=F, barcodes=B, pairs_compared=len(allc), quantiles={q: float(np.quantile(cs, q)) for q in (0.5, 0.9, 0.99, 0.999, 1.0)},
                                  top=[dict(corr=round(c, 4), a=a, b=b, shared=s) for c, a, b, s in allc[:60]])
            name_pairs += [dict(group='Visium', a=a, b=b, shared=s, corr=round(c, 4)) for c, a, b, s in allc if c > 0.9]
        else:
            for x in range(len(members)):
                for y in range(x + 1, len(members)):
                    a, b = members[x], members[y]
                    nsh, c = corr_on_shared(normed[a], fps[a]['tot'], normed[b], fps[b]['tot'])
                    small = min(len(normed[a]), len(normed[b]))
                    if nsh >= max(50, 0.05 * small):
                        name_pairs.append(dict(group=f'{kind}:{platform}', a=a, b=b, shared=nsh, frac_of_smaller=round(nsh / small, 4), corr=None if c is None else round(c, 4)))
    res['same_names'] = name_pairs
    res['visium_summary'] = visium_summary
    res['barcode_pattern_low'] = {k: v for k, v in barcode_ok.items() if v < 0.9 and meta[k]['kind'] == 'st' and meta[k]['platform'] in ('Visium', 'Visium HD')}
    res['files'] = {k: dict(n_obs=int(len(fps[k]['tot'])), n_vars=int(fps[k]['n_vars']), var_hash=str(fps[k]['var_hash']), total=float(fps[k]['tot'].sum()),
                            name_hash=hashlib.md5('\n'.join(sorted(fps[k]['names'].tolist())).encode()).hexdigest(), first_names=fps[k]['names'][:3].tolist()) for k in ids}
    return res


def peek_h5ad(path):
    out = {}
    try:
        with h5py.File(path, 'r') as f:
            o = f['obs']
            out['obs_columns'] = list(o.keys()); out['uns'] = list(f['uns'].keys()) if 'uns' in f else []
            out['obsm'] = list(f['obsm'].keys()) if 'obsm' in f else []
            out['shape'] = [len(index_of(o)), len(index_of(f['var']))]
            cols = {}
            for c in o.keys():
                g = o[c]
                try:
                    if isinstance(g, h5py.Group) and 'categories' in g:
                        cols[c] = text(g['categories'][:])[:12].tolist()
                    elif isinstance(g, h5py.Dataset) and g.dtype.kind in 'OSU':
                        cols[c] = sorted(set(text(g[:50])))[:6]
                except Exception as e:
                    cols[c] = repr(e)[:80]
            out['obs_values'] = cols
            if 'uns' in f:
                u = {}
                for k in f['uns'].keys():
                    g = f['uns'][k]
                    if isinstance(g, h5py.Dataset) and g.shape == ():
                        v = g[()]; u[k] = (v.decode() if isinstance(v, bytes) else str(v))[:300]
                    elif isinstance(g, h5py.Group):
                        u[k] = list(g.keys())[:12]
                out['uns_values'] = u
    except Exception:
        out['error'] = traceback.format_exc()[-400:]
    return out


def listing(root, depth=2):
    out = {}
    def walk(d, lvl):
        try:
            ents = sorted(os.listdir(d))
        except Exception as e:
            out[d] = repr(e)[:100]; return
        out[d] = ents[:200]
        if lvl < depth:
            for e in ents[:60]:
                p = os.path.join(d, e)
                if os.path.isdir(p):
                    walk(p, lvl + 1)
    walk(root, 0)
    return out


def main():
    os.makedirs(OUT, exist_ok=True)
    extra = {}
    for k, p in EXTRA.get('peek', {}).items():
        extra[k] = peek_h5ad(p)
    for k, root in EXTRA.get('list', {}).items():
        ls = listing(root)
        texts = {}
        for d, ents in ls.items():
            if isinstance(ents, list):
                for e in ents:
                    p = os.path.join(d, e)
                    if e.lower().endswith(('.csv', '.tsv', '.json', '.md', '.txt', '.yaml', '.yml')) and os.path.isfile(p) and os.path.getsize(p) < 400000:
                        texts[p] = open(p, errors='replace').read()[:120000]
        extra[k] = dict(listing=ls, texts=texts)
    json.dump(extra, open(RESULT.replace('.json', '_extra.json'), 'w'), ensure_ascii=False)
    print('extra done', flush=True)
    order = sorted(ITEMS, key=lambda it: it.get('n_obs', 0))
    errors = {}
    with Pool(int(os.environ.get('DUP_WORKERS', '8'))) as pool:
        for i, (k, msg) in enumerate(pool.imap_unordered(fingerprint, order)):
            if msg.startswith('ERROR'):
                errors[k] = msg
            if i % 25 == 0 or msg.startswith('ERROR'):
                print(i, k, msg[:300], flush=True)
    fps = {}
    for it in ITEMS:
        p = os.path.join(OUT, it['id'] + '.npz')
        if os.path.exists(p):
            z = np.load(p, allow_pickle=False)
            fps[it['id']] = {k: z[k] for k in ('names', 'tot', 'nd', 'p1', 'p2', 'n_vars', 'var_hash')}
    print('loaded', len(fps), 'errors', len(errors), flush=True)
    res = compare(fps)
    res['errors'] = errors
    json.dump(res, open(RESULT, 'w'), ensure_ascii=False)
    print('done', len(res['identical_rows']), len(res['same_names']), flush=True)


if __name__ == '__main__':
    main()
