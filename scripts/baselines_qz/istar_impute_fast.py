#!/usr/bin/env python3
"""Archived iStar impute.py with the post-training prediction kept on the GPU. The upstream file is not modified.

Why: upstream `predict` copies the latent map of every model state back to the CPU, then for every group of 100
genes copies it to the GPU again (once per state), and takes the median of the five states with numpy on one CPU
thread. On the Tier 1 Visium slices that step writes 400-760 genes per hour (2-4 days per slice) while the GPU sits
idle. Here the latents stay on the GPU and the median is taken there; only the final group leaves the device.

Same numbers as upstream, by construction:
  * lat_to_out runs on the same latent tensors, batch by batch with the same shapes, as upstream (which rebuilt them
    from their exact float32 CPU copies);
  * upstream scales each state (y * (max - min) + min, float32, max >= min) and then takes the numpy median of an odd
    number of states, i.e. picks the middle value. Scaling is monotone, so picking the middle value first and scaling
    it afterwards gives the same float32 value. With an even number of states the upstream path is used unchanged.
Verify with --compare-with on a finished slice before use (bit-for-bit, per gene).

Usage (in place of `impute.py`, same cwd and arguments as the archived runner):
  istar_impute_fast.py <upstream impute.py> <prefix> --epochs=400 --n-states=5 --device=cuda --n-jobs=1
      [--load-saved --epochs=0] [--compare-with <finished prefix> [--compare-h5ad <reconstructed.h5ad>] --compare-groups N]
Resume: gene groups whose pickles all exist are skipped (they were written from the same saved model states). Note that
upstream --load-saved with --epochs=400 trains 400 more epochs on top of the checkpoint; reuse needs --epochs=0.
Compare: against the finished run's cnts-super pickles, or, when those were deleted after combining, against the
columns of its reconstructed.h5ad (X[:, j] is gene j's grid, raveled, float32).
"""
from __future__ import annotations

import importlib.util
import os
import sys
import time
from pathlib import Path


def _take(argv, flag, cast=str, default=None):
    if flag in argv:
        i = argv.index(flag)
        value = cast(argv[i + 1])
        del argv[i:i + 2]
        return value
    return default


def median_values(torch, ys):
    """ys.median(dim=0).values. Only the values are used, and they do not depend on the algorithm (the middle order
    statistic of an odd count). Upstream training switches on torch.use_deterministic_algorithms, which rejects CUDA
    median because of its indices output, so the switch is lifted for this one call and then restored."""
    if not torch.are_deterministic_algorithms_enabled():
        return ys.median(dim=0).values
    warn_only = torch.is_deterministic_algorithms_warn_only_enabled()
    torch.use_deterministic_algorithms(False)
    try:
        return ys.median(dim=0).values
    finally:
        torch.use_deterministic_algorithms(True, warn_only=warn_only)


def make_predict(module, compare_with=None, compare_groups=None, compare_h5ad=None):
    torch, np = module.torch, module.np
    save_pickle = module.save_pickle

    def predict(model_states, x_batches, name_list, y_range, prefix, device='cuda'):
        if len(model_states) % 2 == 0:                       # median of two middle values: keep upstream
            return module.predict_upstream(model_states, x_batches, name_list, y_range, prefix, device=device)
        batch_size_outcome = 100
        model_states = [mod.to(device) for mod in model_states]
        start = time.time()
        with torch.no_grad():
            latents = [[mod.inp_to_lat(torch.tensor(x_bat, device=mod.device)) for mod in model_states]
                       for x_bat in x_batches]
            embedding = Path(prefix + 'embeddings-gene.pickle')
            if not embedding.is_file() or compare_with:
                z_point = np.concatenate([np.median([z.cpu().numpy() for z in zs], 0) for zs in latents])
                if compare_with:
                    reference = module_load_pickle(Path(compare_with) / 'embeddings-gene.pickle')['cls']
                    same = np.array_equal(reference, z_point.transpose(2, 0, 1), equal_nan=True)
                    print('COMPARE embeddings-gene', 'identical' if same else 'DIFFERENT', flush=True)
                save_pickle(dict(cls=z_point.transpose(2, 0, 1)), prefix + 'embeddings-gene.pickle')
                del z_point
            print(f'FAST latents on {device}: {len(latents)} row batches x {len(model_states)} states, '
                  f'{time.time() - start:.1f}s', flush=True)

            idx_list = np.arange(len(name_list))
            idx_groups = np.array_split(idx_list, len(idx_list) // batch_size_outcome + 1)
            done = skipped = differ = checked = 0
            chosen = None if compare_groups is None else set(
                np.linspace(0, len(idx_groups) - 1, compare_groups).round().astype(int).tolist())
            for k, idx_grp in enumerate(idx_groups):
                if chosen is not None and k not in chosen:      # compare mode: groups spread over the gene list
                    continue
                name_grp = name_list[idx_grp]
                paths = [f'{prefix}cnts-super/{name}.pickle' for name in name_grp]
                if compare_with is None and all(os.path.exists(p) for p in paths):
                    skipped += 1
                    continue
                y_ran = y_range[idx_grp]
                parts = []
                for zs in latents:
                    ys = torch.stack([mod.lat_to_out(z, indices=idx_grp) for mod, z in zip(model_states, zs)])
                    y = median_values(torch, ys).cpu().numpy()
                    y *= y_ran[:, 1] - y_ran[:, 0]
                    y += y_ran[:, 0]
                    parts.append(y)
                y_grp = np.concatenate(parts)
                reference = None
                if compare_h5ad:
                    import h5py
                    with h5py.File(compare_h5ad, 'r') as handle:
                        reference = handle['X'][:, int(idx_grp[0]):int(idx_grp[-1]) + 1]
                for i, name in enumerate(name_grp):
                    if compare_with:
                        if reference is not None:
                            old = reference[:, i].reshape(y_grp.shape[:2])
                        else:
                            old = module_load_pickle(Path(compare_with) / 'cnts-super' / f'{name}.pickle')
                        checked += 1
                        if not (old.dtype == y_grp[..., i].dtype and np.array_equal(old, y_grp[..., i], equal_nan=True)):
                            differ += 1
                            print('COMPARE DIFFERENT', name, float(np.nanmax(np.abs(old - y_grp[..., i]))), flush=True)
                    save_pickle(y_grp[..., i], paths[i])
                done += 1
                if k % 20 == 0:
                    print(f'FAST group {k + 1}/{len(idx_groups)} {time.time() - start:.0f}s', flush=True)
            print(f'FAST done: {done} groups written, {skipped} already present, {time.time() - start:.0f}s', flush=True)
            if compare_with:
                print(f'COMPARE genes checked {checked}, different {differ}', flush=True)
                if differ:
                    raise SystemExit(2)

    return predict


def module_load_pickle(path):
    import pickle
    with open(path, 'rb') as handle:
        return pickle.load(handle)


def main():
    argv = sys.argv[1:]
    compare_with = _take(argv, '--compare-with')
    compare_groups = _take(argv, '--compare-groups', int)
    compare_h5ad = _take(argv, '--compare-h5ad')
    upstream = Path(argv.pop(0)).resolve()
    sys.path.insert(0, str(upstream.parent))
    import pytorch_lightning as pl
    pl.seed_everything(42, workers=True)                 # as the archived runner's seeded command
    spec = importlib.util.spec_from_file_location('istar_impute_upstream', upstream)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    module.predict_upstream = module.predict
    module.predict = make_predict(module, compare_with, compare_groups, compare_h5ad)
    sys.argv = [str(upstream)] + argv
    module.main()


if __name__ == '__main__':
    main()
