"""Run and verify the 25 manifest-listed iST reconstructions in an isolated output tree."""
import argparse
from collections import Counter
from contextlib import ExitStack
import fcntl
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import time

import anndata as ad
import numpy as np
import yaml
from scipy import sparse

PILOTS = ("MERFISH__MERFISH-Allen-VISp__MERFISH", "CosMx-SMI__CosMx-AD__fov09-20",
          "osmFISH__osmFISH__TonT-segmented-cells")


def save(path, data):
    path.parent.mkdir(exist_ok=True, parents=True)
    temporary = path.with_suffix(".tmp")
    temporary.write_text(json.dumps(data, indent=2, ensure_ascii=False))
    temporary.replace(path)


def backed(path, stack):
    value = ad.read_h5ad(path, backed="r")
    stack.callback(value.file.close)
    return value


def dense(x):
    return x.toarray() if sparse.issparse(x) else np.asarray(x)


def panel_route(entry):
    return entry["platform"] == "CosMx SMI" and int(entry["n_genes"]) > 1000


def detected_genes(adata, min_cells):
    positive = np.zeros(adata.n_vars, dtype=np.int64)
    for start in range(0, adata.n_obs, 512):
        positive += np.asarray((adata.X[start:start+512] > 0).sum(axis=0)).ravel().astype(np.int64)
    return adata.var_names[positive >= min_cells]


def verify(out, st, ref, baseline, doc):
    assert all((out / name).is_file() for name in ("sample.yaml", "SVC.h5ad", "raw.h5ad", "reconstruction.json"))
    handoff = json.loads((out / "reconstruction.json").read_text())
    assert handoff["status"] == "succeeded" and handoff["pairing"]["status"] == "available"
    with ExitStack() as stack:
        src, raw, svc, reference = [backed(p, stack) for p in (st, out/"raw.h5ad", out/"SVC.h5ad", ref)]
        assert raw.obs_names.equals(src.obs_names) and raw.var_names.equals(src.var_names)
        assert np.array_equal(raw.obsm["spatial"], src.obsm["spatial"])
        pos = raw.obs_names.get_indexer(svc.obs_names)
        assert svc.obs_names.is_unique and (pos >= 0).all()
        assert np.array_equal(svc.obsm["spatial"], src.obsm["spatial"][pos])
        limits = doc["preprocessing"]["reference"]
        assert not limits.get("min_genes") and not limits.get("min_transcript_counts")
        ref_genes = detected_genes(reference, limits["min_cell_counts"])
        if doc["algorithm"].get("svc_type") == "sp-SVC":
            assert handoff["modality"] == "iST" and handoff["svc_type"] == "sp-SVC"
            assert handoff["ist_mapping"] is None
            assert svc.uns["revise_reconstruction"]["svc_type"] == "sp-SVC"
            qc = doc["preprocessing"]["spatial"]
            assert not qc.get("min_counts") and not qc.get("min_transcript_counts")
            expected = detected_genes(src, qc["min_cell_counts"]).intersection(ref_genes, sort=False)
            assert svc.var_names.equals(expected)
            return dict(raw_shape=list(raw.shape), svc_shape=list(svc.shape),
                        native_cells=svc.n_obs, gene_axis="QC-passing spatial/reference overlap",
                        fingerprint=handoff["fingerprint"], output=str(out))
        assert svc.var_names.equals(ref_genes)
        support = raw.obs["revise_ist_support"].astype(str)
        np.testing.assert_array_equal(support.iloc[pos], svc.obs["revise_ist_support"].astype(str))
        counts = Counter(support)
        meta = svc.uns["revise_reconstruction"]["soft_rescue"]
        assert counts["within_cluster"] + counts["soft_rescue"] == svc.n_obs
        assert svc.n_obs + counts["insufficient_support"] == meta["entered_cells"]
        broad = doc["global_anchoring"]["broad_column"]
        if doc["local_refinement"].get("exclude_cell_types"):
            assert not set(src.obs.iloc[pos][broad].astype(str)) & set(doc["local_refinement"]["exclude_cell_types"])
        regression = None
        if baseline is not None:
            old = backed(baseline, stack)
            assert old.obs_names.equals(svc.obs_names) and old.var_names.equals(svc.var_names)
            assert np.array_equal(old.obsm["spatial"], svc.obsm["spatial"])
            for i in range(0, old.n_obs, 256):
                np.testing.assert_allclose(dense(old.X[i:i+256]), dense(svc.X[i:i+256]), rtol=1e-6, atol=1e-8)
            regression = "old within_cluster axes and expression matched"
        broad_counts = {}
        for label, frame in raw.obs.groupby("revise_Level1", observed=True):
            broad_counts[str(label)] = dict(Counter(frame["revise_ist_support"].astype(str)))
        return dict(raw_shape=list(raw.shape), svc_shape=list(svc.shape), support=dict(counts),
                    entered_cells=int(meta["entered_cells"]), by_broad=broad_counts, regression=regression,
                    fingerprint=handoff["fingerprint"], output=str(out))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("original", type=Path)
    parser.add_argument("run", type=Path)
    args = parser.parse_args()
    root, run = args.original.resolve(), args.run.resolve()
    run.mkdir(parents=True, exist_ok=True)
    lock = (run/"driver.lock").open("a")
    fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    targets = [e for e in json.loads((root/"prep/staged.json").read_text()) if e["modality"] == "iST"]
    manifest = {e["sample_id"]: e for e in json.loads((root/"prep/tier1_manifest.json").read_text()) if e["modality"] == "iST"}
    assert len(targets) == len(manifest) == 25 and {e["sample_id"] for e in targets} == set(manifest)
    targets.sort(key=lambda e: (PILOTS.index(e["sample_id"]) if e["sample_id"] in PILOTS else 3,
                                manifest[e["sample_id"]]["n_obs"]))
    previous = json.loads((run/"status.json").read_text()) if (run/"status.json").exists() else {}
    report = {e["sample_id"]: dict(previous.get(e["sample_id"], {"status":"queued"}),
                                  route="sp-SVC" if panel_route(manifest[e["sample_id"]]) else "sc-SVC")
              for e in targets}
    # Let the three pilots finish, then exercise the panel route on the smallest large-panel CosMx.
    targets.sort(key=lambda e: (PILOTS.index(e["sample_id"]) if e["sample_id"] in PILOTS else
                                3 if e["sample_id"] == "CosMx-SMI__CosMx-SMI-CRC__267T-not" else 4,
                                manifest[e["sample_id"]]["n_obs"]))
    save(run/"status.json", report)
    for entry in targets:
        name = entry["sample_id"]
        project = Path(entry["project"])
        doc = yaml.safe_load(Path(entry["config"]).read_text())
        input_root = (project / doc["input_root"]).resolve()
        st = input_root / name / "spatial.h5ad"
        ref = Path(doc["inputs"]["reference"]["path"])
        output_root = run / "outputs" / name
        out = output_root / name
        doc["input_root"] = str(input_root)
        doc["output_root"] = str(output_root)
        assert doc["output"]["ist_mapping"] == "within_cluster" and doc["algorithm"]["ot_method"] == "tacco"
        crc_xenium = name.startswith("Xenium__10x-CRC__")
        if crc_xenium:
            # Earlier staged configs excluded these two types. Clear that
            # historical profile in the config written for whole-sample runs.
            refinement = doc["local_refinement"]
            excluded = refinement.get("exclude_cell_types") or []
            if {label.strip().casefold() for label in excluded} == {"tumor", "intestinal epithelial"}:
                refinement["exclude_cell_types"] = None
        use_panel = panel_route(manifest[name])
        if use_panel:
            doc["algorithm"]["svc_type"] = "sp-SVC"
            doc["local_refinement"] = {"strength": 0.0 if name.endswith("267T-not") else 0.2}
            doc["output"] = {}
        else:
            doc["output"]["ist_ot"]["soft_rescue"] = True
        config = run / "configs" / name / "batch.yaml"
        save(config, doc)
        log = run/(name + ".log")
        start = time.time()
        record = report[name] = dict(status="running", route="sp-SVC" if use_panel else "sc-SVC", output=str(out), config=str(config), log=str(log),
                                     interpreter=sys.executable, config_sha256=hashlib.sha256(config.read_bytes()).hexdigest())
        save(run/"status.json", report)
        try:
            if crc_xenium:
                with ExitStack() as stack:
                    assert doc["global_anchoring"]["broad_column"] in backed(st,stack).obs
                    assert doc["global_anchoring"]["broad_column"] in backed(ref,stack).obs
            with log.open("a") as stream:
                command = [sys.executable, "-m", "revise.batch.cli", "--config", str(config)]
                engine = run / ("sp_code" if use_panel else "code")
                env = dict(os.environ, PYTHONPATH=str(engine), NUMPY_MADVISE_HUGEPAGE='0')
                with subprocess.Popen(command, stdout=stream, stderr=subprocess.STDOUT, cwd=engine, env=env) as process:
                    _, status, usage = os.wait4(process.pid, 0)
                    process.returncode = os.waitstatus_to_exitcode(status)
                    record["peak_rss_kib"] = usage.ru_maxrss
                    if process.returncode:
                        raise subprocess.CalledProcessError(process.returncode, command)
            baseline = Path(entry["output"])/"SVC.h5ad" if name == PILOTS[0] else None
            record.update(verify(out, st, ref, baseline, doc), status="verified")
        except Exception as error:
            record.update(status="failed", error=repr(error))
        record["seconds"] = round(time.time()-start)
        save(run/"status.json", report)
        print(name, record["status"], record.get("error",""), flush=True)


if __name__ == "__main__":
    main()
