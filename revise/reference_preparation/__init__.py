"""Prepare and verify single-cell references for REVISE reconstruction."""

from .api import (
    NoUsableReferenceError,
    PreparationResult,
    load_reference_config,
    prepare_reference,
)
from .evidence import assert_reference_unchanged, resolve_reference_input
from .profile_match import (
    MatchParameters,
    MatchResult,
    ReferenceProfile,
    match_reference,
    profile_score,
    pseudobulk,
    rank_references,
    reference_profile_from_adata,
)

__all__ = [
    "MatchParameters",
    "MatchResult",
    "NoUsableReferenceError",
    "PreparationResult",
    "ReferenceProfile",
    "assert_reference_unchanged",
    "load_reference_config",
    "match_reference",
    "prepare_reference",
    "profile_score",
    "pseudobulk",
    "rank_references",
    "reference_profile_from_adata",
    "resolve_reference_input",
]
