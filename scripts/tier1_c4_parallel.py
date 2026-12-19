"""Repeat the serial CellPhoneDB shuffle sequence in forked workers."""

from functools import partial
from multiprocessing import get_context

import numpy as np


def _set_worker_analysis(analysis):
    global _worker_analysis
    _worker_analysis = analysis


def _evaluate_shuffle(job):
    iteration, state = job
    np.random.set_state(state)
    return _worker_analysis(iteration)


def shuffled_analysis(iterations, meta, counts, interactions, cluster_combinations,
                      complex_to_protein_ids, real_mean_analysis, threads, separator):
    from cellphonedb.src.core.methods import cpdb_statistical_analysis_helper as helper

    # CellPhoneDB's serial loop consumes one shuffle of the original metadata per iteration.
    # Record the state before each shuffle so process scheduling cannot change the permutations.
    jobs = []
    for iteration in range(iterations):
        jobs.append((iteration, np.random.get_state()))
        helper.shuffle_meta(meta)

    analysis = partial(helper._statistical_analysis, cluster_combinations, counts, interactions,
                       meta, complex_to_protein_ids, separator, real_mean_analysis)
    # Fork inherits the expression matrix once. Pool tasks carry only an index and RNG state.
    with get_context('fork').Pool(processes=threads, initializer=_set_worker_analysis,
                                  initargs=(analysis,)) as pool:
        return list(pool.imap(_evaluate_shuffle, jobs))


def call_with_seeded_shuffles(**kwargs):
    """Use the parallel shuffle engine in one isolated CellPhoneDB scorer."""
    from cellphonedb.src.core.methods import cpdb_statistical_analysis_helper as helper
    from cellphonedb.src.core.methods import cpdb_statistical_analysis_method as method

    original = helper.shuffled_analysis
    helper.shuffled_analysis = shuffled_analysis
    try:
        return method.call(**kwargs)
    finally:
        helper.shuffled_analysis = original
