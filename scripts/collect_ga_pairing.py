#!/usr/bin/env python3
"""Local collector for one existing qz GA job; no science is submitted here."""
import argparse
import base64
import csv
import hashlib
import io
import json
import os
from pathlib import Path
import runpy
import subprocess
import tarfile
import tempfile
import time

ROOT = Path(__file__).resolve().parents[1]


def collect(bridge, nid, args):
    existing = [p.name for p in (args.out / 'unit_metrics').glob('*.csv.gz')]
    remote_archive = '/tmp/ga-snapshot-' + args.job + '.tar.gz'
    code = f'''import pathlib,csv,io,json,tarfile,hashlib,collections,time
p=pathlib.Path({args.remote!r})
raw=(p/'pair_results.csv').read_bytes()
rows=list(csv.DictReader(io.StringIO(raw.decode())))
a=pathlib.Path({remote_archive!r}); existing=set({existing!r})
with tarfile.open(a,'w:gz') as t:
 info=tarfile.TarInfo('pair_results.csv');info.size=len(raw);t.addfile(info,io.BytesIO(raw))
 for name in ['run.json','st_meta.csv','sc_meta.csv','resources.jsonl','imported_results.json','baseline_pairs.csv']:
  if (p/name).exists():t.add(p/name,arcname=name)
 for row in rows:
  name=row['pair_id']+'.csv.gz'
  if row['status']=='success' and name not in existing:t.add(p/'unit_metrics'/name,arcname='unit_metrics/'+name)
print(json.dumps(dict(size=a.stat().st_size,sha256=hashlib.sha256(a.read_bytes()).hexdigest(),counts=dict(collections.Counter(r['status'] for r in rows)),captured_at=time.time())))
'''
    info = json.loads(bridge.run(nid, code, timeout=120, retry=False).strip())
    with tempfile.TemporaryDirectory(prefix='.collect-', dir=args.out) as tmp:
        stage = Path(tmp)
        archive = stage / 'download.tar.gz'
        with archive.open('wb') as output:
            for offset in range(0, info['size'], 524288):
                code = f"import base64\nwith open({remote_archive!r},'rb') as f:\n f.seek({offset})\n print(base64.b64encode(f.read(524288)).decode())"
                output.write(base64.b64decode(bridge.run(nid, code, timeout=60).strip()))
        assert hashlib.sha256(archive.read_bytes()).hexdigest() == info['sha256']
        with tarfile.open(archive) as tar:
            for member in tar.getmembers():
                assert member.isfile() and not Path(member.name).is_absolute() and '..' not in Path(member.name).parts
            tar.extractall(stage)
        (stage / 'unit_metrics').mkdir(exist_ok=True)
        for p in (args.out / 'unit_metrics').glob('*.csv.gz'):
            if not (stage / 'unit_metrics' / p.name).exists():
                os.link(p, stage / 'unit_metrics' / p.name)
        subprocess.run([args.python, str(ROOT/'scripts/ga_pairing.py'), 'aggregate', '--out', str(stage)], check=True)
        # Publish the HTML last: its data are embedded and represent one snapshot.
        for p in sorted(stage.rglob('*'), key=lambda x: x.name == 'report.html'):
            if p.is_file() and p != archive:
                dest = args.out / p.relative_to(stage)
                dest.parent.mkdir(parents=True, exist_ok=True)
                os.replace(p, dest)
    (args.out / 'collection-status.json').write_text(json.dumps(info, indent=2)+'\n')
    print('SYNC', json.dumps(info), flush=True)
    return info['counts']


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--qz', required=True)
    parser.add_argument('--notebook', default='jyf-h800')
    parser.add_argument('--job', required=True)
    parser.add_argument('--remote', required=True)
    parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--python', required=True)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    import fcntl
    from types import SimpleNamespace
    with (args.out/'.collector.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        qz = runpy.run_path(args.qz)
        _, bridge, nb = qz['_open_notebook'](SimpleNamespace(notebook=args.notebook, base_url=None))
        nid = nb['notebook_id']
        last_counts, last_sync = None, 0.0
        reconnect = False
        while True:
            if reconnect:
                try:
                    _, bridge, nb = qz['_open_notebook'](SimpleNamespace(notebook=args.notebook, base_url=None))
                    nid = nb['notebook_id']
                    reconnect = False
                    print('SESSION RECONNECTED', flush=True)
                except Exception as exc:
                    print('RECONNECT RETRY', type(exc).__name__, flush=True)
                    time.sleep(55)
                    continue
            code = f'''import pathlib,json,csv,collections
p=pathlib.Path({args.remote!r})
r=json.loads((p/'run.json').read_text())
counts=dict(collections.Counter(x['status'] for x in csv.DictReader((p/'pair_results.csv').open())))
j=pathlib.Path('/tmp/qz_jobs/{args.job}/status').read_text().strip()
print(json.dumps(dict(run=r['status'],job=j,counts=counts)))
'''
            try:
                state = json.loads(bridge.run(nid, code, timeout=30).strip())
            except Exception as exc:
                print(time.strftime('%Y-%m-%dT%H:%M:%SZ',time.gmtime()), 'STATUS RETRY', type(exc).__name__, flush=True)
                reconnect = True
                time.sleep(55)
                continue
            print(time.strftime('%Y-%m-%dT%H:%M:%SZ',time.gmtime()), json.dumps(state), flush=True)
            finished = state['job'] != 'running'
            if finished or (state['counts'] != last_counts and time.monotonic()-last_sync >= 300):
                try:
                    last_counts = collect(bridge, nid, args)
                    last_sync = time.monotonic()
                except Exception as exc:
                    print('COLLECTION ERROR', type(exc).__name__, flush=True)
                    reconnect = True
                    if finished:
                        raise
                    time.sleep(55)
                    continue
            if finished:
                if state['job'] != 'exited 0' or state['run'] not in {'complete','complete_with_errors'}:
                    raise RuntimeError('Evaluation needs attention: '+json.dumps(state))
                print('COMPLETE: successful unit files reread; matrices and report regenerated.', flush=True)
                break
            time.sleep(55)


if __name__ == '__main__':
    main()
