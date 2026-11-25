"""Read REVISE's existing QZ status and count bounded delivery markers."""

import datetime as dt
import json
import sys

import qz_verified_cli as tls

NOTEBOOK = "6403acda-c1be-4569-beaf-44da0285fad5"
ENDPOINT = "https://qz-sais.ai4s.com.cn:8443"
SOURCE = """
import json
from collections import Counter
from pathlib import Path

root = Path('/inspire/hdd/project/sais-phenotype-fm/public/jiaoyifeng/REVISE')
nov17 = root / 'tier1_runs_20261117'
nov20 = root / 'tier1_ist_soft_20261120'
jobs = {
    'initial_ist': '20261120-214605-6n1ujk',
    'heldout': '20261120-214648-mhrotw',
    'ist_controller': '20261120-222711-9fsh96',
}
states = {}
for key, job_id in jobs.items():
    try:
        state = (Path('/tmp/qz_jobs') / job_id / 'status').read_text().strip()
    except OSError:
        state = 'status-file-unavailable'
    states[key] = {'job_id': job_id, 'state': state[:64]}

def is_nonempty(path):
    try:
        return path.is_file() and path.stat().st_size > 0
    except OSError:
        return False

def markers(folder):
    if not folder.is_dir():
        return None
    delivered = 0
    for sample in folder.glob('*/*/sample.yaml'):
        if all(is_nonempty(sample.parent / x) for x in ('sample.yaml','raw.h5ad','SVC.h5ad')):
            delivered += 1
    return delivered

status_path = nov20/'status.json'
try:
    snapshot = json.loads(status_path.read_text())
    ist_status = dict(Counter(str(row['status']) for row in snapshot.values()
                              if isinstance(row, dict) and 'status' in row))
except (OSError, ValueError, AttributeError):
    ist_status = None
print(json.dumps({
    'jobs': states,
    'iST_status_rows': ist_status,
    'delivery_marker_counts': {
        'hST': markers(nov17/'outputs/hST'),
        'sST': markers(nov17/'outputs/sST'),
        'iST': markers(nov20/'outputs'),
    }
}))
"""


def main():
    tls.requests.Session.request = tls._verified_request
    tls.websocket.create_connection = tls._verified_connection
    sys.path.insert(0, str(tls.QZ_CLI.parent))
    import dsw_lib as qz

    phase = "QZ login"
    try:
        credentials = qz.load_credentials()
        if credentials.base_url.rstrip("/") != ENDPOINT:
            raise ValueError("Unexpected QZ endpoint")
        session = qz.DSWSession(credentials)
        session.login()
        phase = "Notebook identity"
        notebook = next(n for n in session.list_notebooks() if n["notebook_id"] == NOTEBOOK)
        result = {"checked_at_utc":dt.datetime.now(dt.timezone.utc).isoformat(),
                  "notebook":notebook["name"],"notebook_state":notebook["status"]}
        if notebook["status"] == "RUNNING":
            phase = "Existing REVISE records"
            bridge = qz.KernelBridge(session)
            response = bridge.run(NOTEBOOK, SOURCE, timeout=35, retry=False)
            result.update(json.loads(response.strip().splitlines()[-1]))
        print(json.dumps(result, ensure_ascii=False, indent=2))
    except Exception as exc:
        raise SystemExit(f"{phase} check failed ({type(exc).__name__}).") from None


if __name__ == "__main__":
    main()
