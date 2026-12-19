"""Adapt the archived iST baseline launcher to the observed input metadata."""

from pathlib import Path


FILTERS = """
from anndata import read_h5ad
for role, input_role in (('spatial', 'st'), ('reference', 'reference')):
    qc = config.get('preprocessing', {}).get(role, {})
    threshold = qc.get('min_transcript_counts')
    if threshold is None:
        continue
    source = read_h5ad(config['inputs'][input_role]['path'], backed='r')
    try:
        available = 'transcript_counts' in source.obs and source.obs['transcript_counts'].notna().any()
    finally:
        source.file.close()
    if not available:
        qc['min_transcript_counts'] = None
        print(f'{role}: no transcript_counts; omitting the archived {threshold} transcript filter', flush=True)
"""


def adapt_ist_launcher(source: Path, destination: Path) -> None:
    """Adjust only the optional filter gated on an absent assay annotation."""
    text = source.read_text()
    anchor = "config['output'] = dict(dir=a.out, name='reconstructed')"
    if text.count(anchor) != 1:
        raise ValueError(f'archived launcher no longer has the expected config boundary: {source}')
    updated = text.replace(anchor, anchor + '\n' + FILTERS)
    compile(updated, str(destination), 'exec')
    destination.write_text(updated)
