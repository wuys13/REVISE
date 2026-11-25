"""Minimal RDS -> Python conversion for Seurat objects (via the rdata parser): S4 objects and named lists become dicts."""
import numpy as np, rdata

def _sym(tag):
    if tag is None: return None
    if tag.info.type.name == 'REF': tag = tag.referenced_object
    v = tag.value
    v = v.value if hasattr(v, 'value') else v
    return v.decode() if isinstance(v, bytes) else v

def _attrs(o):
    out, a = {}, o.attributes
    while a is not None and a.info.type.name == 'LIST':
        out[_sym(a.tag)] = a.value[0]; a = a.value[1]
    return out

def conv(o, depth=0):
    if o is None: return None
    t = o.info.type.name
    if t == 'REF': return conv(o.referenced_object, depth)
    at = _attrs(o)
    if t == 'S4':
        d = {k: conv(v, depth + 1) for k, v in at.items()}
        return d
    if t in ('VEC', 'EXPR'):
        items = [conv(x, depth + 1) for x in o.value]
        names = conv(at['names']) if 'names' in at else None
        extra = {('@' + k): conv(v, depth + 1) for k, v in at.items() if k != 'names'}
        if names is not None and len(names) == len(items):
            d = dict(zip(names, items)); d.update(extra); return d
        return {'@items': items, **extra} if extra else items
    if t == 'STR': return [x.value.decode() if x.value is not None else None for x in o.value]
    if t == 'CHAR': return o.value.decode() if o.value is not None else None
    if t in ('INT', 'REAL', 'LGL', 'CPLX'):
        v = np.asarray(o.value)
        if 'levels' in at:
            lv = np.array(conv(at['levels']), dtype=object); return {'@factor': True, 'codes': v, 'levels': lv}
        if at:
            extra = {('@' + k): conv(x, depth + 1) for k, x in at.items()}
            return {'@value': v, **extra}
        return v
    if t == 'NILVALUE': return None
    if t == 'LIST':
        out, a = {}, o
        while a is not None and a.info.type.name == 'LIST':
            out[_sym(a.tag)] = conv(a.value[0], depth + 1); a = a.value[1]
        return out
    return f'<{t}>'

def load(path): return conv(rdata.parser.parse_file(path).object)

def tree(d, name='root', depth=0, maxd=6, out=print):
    pad = '  ' * depth
    if isinstance(d, dict):
        out(f"{pad}{name}: dict[{len(d)}] {list(d)[:12]}")
        if depth < maxd:
            for k, v in list(d.items())[:25]: tree(v, str(k), depth + 1, maxd, out)
    elif isinstance(d, list): out(f"{pad}{name}: list[{len(d)}] {str(d[:4])[:100]}")
    elif isinstance(d, np.ndarray): out(f"{pad}{name}: array{d.shape} {d.dtype} {str(d[:4])[:60]}")
    else: out(f"{pad}{name}: {type(d).__name__} {str(d)[:80]}")
