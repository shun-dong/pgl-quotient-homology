"""Slow definition-level oracle for tiny quotient posets.

This deliberately does *not* use modular cuts.  It scans subfamilies of the
original flat lattice and checks the flats axioms directly, so it is useful as
an independent regression check for the practical modular-cut BFS.
"""

from __future__ import annotations

from typing import Iterable, Optional, Set, Tuple

from .flat_matroid import EnumerationLimit, FlatLatticeMatroid
from .quotient_poset import QuotientPoset


def _strict_subset(left: int, right: int) -> bool:
    return left != right and left & ~right == 0


def is_matroid_flat_family(
    family: Iterable[int], ground_mask: int
) -> bool:
    """Check the intersection and upper-cover partition axioms for flats."""

    flats = tuple(sorted(set(int(mask) for mask in family)))
    flat_set = set(flats)
    if not flats or ground_mask not in flat_set:
        return False

    for left in flats:
        for right in flats:
            if left & right not in flat_set:
                return False

    for flat in flats:
        strict_upper = [
            candidate
            for candidate in flats
            if _strict_subset(flat, candidate)
        ]
        covers = []
        for candidate in strict_upper:
            if not any(
                _strict_subset(flat, middle)
                and _strict_subset(middle, candidate)
                for middle in flats
            ):
                covers.append(candidate)

        union = 0
        for cover in covers:
            difference = cover & ~flat
            if union & difference:
                return False
            union |= difference
        if union != ground_mask & ~flat:
            return False
    return True


def exhaustive_quotient_keys(
    initial: FlatLatticeMatroid,
    *,
    max_flats: int = 20,
    max_families: Optional[int] = None,
) -> Set[Tuple[int, ...]]:
    """Enumerate quotients by scanning every top-containing flat subfamily."""

    flats = initial.flat_masks
    if len(flats) > max_flats:
        raise EnumerationLimit(
            f"Reference scan disabled for {len(flats)} flats; "
            f"limit is {max_flats}."
        )
    top = initial.ground_mask
    other = tuple(mask for mask in flats if mask != top)
    number_of_families = 1 << len(other)
    if max_families is not None and number_of_families > max_families:
        raise EnumerationLimit(
            f"Reference scan needs {number_of_families} families; "
            f"limit is {max_families}."
        )

    result: Set[Tuple[int, ...]] = set()
    for choice in range(number_of_families):
        family = [top]
        for i, mask in enumerate(other):
            if choice & (1 << i):
                family.append(mask)
        if is_matroid_flat_family(family, initial.ground_mask):
            result.add(tuple(sorted(family)))
    return result


def cross_check_modular_bfs(
    initial: FlatLatticeMatroid,
    quotient_poset: QuotientPoset,
    *,
    max_flats: int = 20,
) -> dict:
    """Compare the practical backend with the definition-level oracle."""

    reference = exhaustive_quotient_keys(initial, max_flats=max_flats)
    practical = {obj.canonical_key for obj in quotient_poset.objects}
    missing = reference - practical
    extra = practical - reference
    if missing or extra:
        raise AssertionError(
            f"Backend disagreement: missing={len(missing)}, extra={len(extra)}"
        )
    return {
        "method": "exhaustive_flat_subfamilies_plus_flat_partition_axiom",
        "number_of_candidate_families": 2 ** (len(initial.flat_masks) - 1),
        "number_of_valid_quotients": len(reference),
        "agrees_with_modular_cut_bfs": True,
    }
