"""Complete enumeration of the fixed-ground-set quotient poset."""

from __future__ import annotations

from collections import defaultdict, deque
from dataclasses import dataclass
from typing import Dict, Iterable, List, Optional, Sequence, Set, Tuple

from .flat_matroid import (
    EnumerationLimit,
    FlatLatticeMatroid,
    iter_set_bits,
)


def permute_mask(mask: int, zero_based_images: Sequence[int]) -> int:
    """Apply a ground-set permutation to a bitmask."""

    image = 0
    for i in iter_set_bits(mask):
        image |= 1 << int(zero_based_images[i])
    return image


@dataclass
class EnumerationStats:
    modular_cuts_seen: int = 0
    elementary_quotients_built: int = 0
    duplicate_quotients: int = 0

    def as_dict(self) -> dict:
        return {
            "modular_cuts_seen": self.modular_cuts_seen,
            "elementary_quotients_built": self.elementary_quotients_built,
            "duplicate_quotients": self.duplicate_quotients,
        }


class QuotientPoset:
    """The labelled poset ``Q(M)``.

    Our order convention is

    ``N <= M  iff  M -> N  iff  L(N) subseteq L(M)``.

    Hence the input matroid is the unique maximum and the all-loop matroid is
    the unique minimum.  The proper part removes both.
    """

    def __init__(
        self,
        initial: FlatLatticeMatroid,
        objects: List[FlatLatticeMatroid],
        covers: Iterable[Tuple[int, int]],
        stats: EnumerationStats,
    ) -> None:
        self.initial = initial
        self.objects = objects
        self.covers: Tuple[Tuple[int, int], ...] = tuple(
            sorted(set(covers))
        )
        self.stats = stats
        self.id_by_key = {
            obj.canonical_key: i for i, obj in enumerate(self.objects)
        }
        self.levels: Dict[int, Tuple[int, ...]] = {}
        for rank in range(initial.rank + 1):
            self.levels[rank] = tuple(
                i for i, obj in enumerate(self.objects) if obj.rank == rank
            )
        self.top_id = self.id_by_key[initial.canonical_key]
        if len(self.levels[0]) != 1:
            raise AssertionError("Q(M) must have a unique rank-zero quotient.")
        self.bottom_id = self.levels[0][0]

    @classmethod
    def enumerate(
        cls,
        initial: FlatLatticeMatroid,
        *,
        max_quotients: Optional[int] = None,
        max_cuts_per_object: Optional[int] = None,
        validate_children: bool = False,
    ) -> "QuotientPoset":
        """Enumerate all quotients by modular-cut BFS.

        Higgs factorization makes the recursion complete: every corank-k
        quotient factors into k elementary quotients.
        """

        objects = [initial]
        id_by_key = {initial.canonical_key: 0}
        queue = deque([0])
        covers: Set[Tuple[int, int]] = set()
        stats = EnumerationStats()

        while queue:
            parent_id = queue.popleft()
            parent = objects[parent_id]
            if parent.rank == 0:
                continue

            for cut_number, cut in enumerate(
                parent.modular_cuts(max_cuts=max_cuts_per_object), start=1
            ):
                stats.modular_cuts_seen += 1
                child = parent.elementary_quotient(
                    cut,
                    name=f"Q?({parent.name})",
                    validate=validate_children,
                )
                stats.elementary_quotients_built += 1
                key = child.canonical_key

                if key in id_by_key:
                    child_id = id_by_key[key]
                    stats.duplicate_quotients += 1
                    if objects[child_id].rank != child.rank:
                        raise AssertionError(
                            "One flat family cannot have two matroid ranks."
                        )
                else:
                    if (
                        max_quotients is not None
                        and len(objects) >= max_quotients
                    ):
                        raise EnumerationLimit(
                            f"Q({initial.name}) exceeds {max_quotients} objects"
                        )
                    child_id = len(objects)
                    child.name = f"Q{child.rank}_{child_id}"
                    objects.append(child)
                    id_by_key[key] = child_id
                    queue.append(child_id)
                covers.add((parent_id, child_id))

        result = cls(initial, objects, covers, stats)
        result.validate(deep=False)
        return result

    @property
    def proper_ids(self) -> Tuple[int, ...]:
        return tuple(
            i
            for i, obj in enumerate(self.objects)
            if 0 < obj.rank < self.initial.rank
        )

    def level_sizes(self) -> Dict[int, int]:
        return {rank: len(ids) for rank, ids in self.levels.items()}

    def is_less(self, lower_id: int, upper_id: int) -> bool:
        """Strict quotient order ``lower < upper``."""

        lower = self.objects[lower_id]
        upper = self.objects[upper_id]
        return (
            lower.rank < upper.rank
            and set(lower.flat_masks).issubset(upper.flat_masks)
        )

    def comparable_pairs(
        self, ids: Optional[Iterable[int]] = None
    ) -> Tuple[Tuple[int, int], ...]:
        """All strict pairs ``(lower, upper)`` in an induced subposet."""

        chosen = tuple(self.proper_ids if ids is None else ids)
        result: List[Tuple[int, int]] = []
        for lower in chosen:
            for upper in chosen:
                if self.is_less(lower, upper):
                    result.append((lower, upper))
        return tuple(result)

    def chains_by_dimension(
        self,
        *,
        ids: Optional[Iterable[int]] = None,
        max_chains: Optional[int] = None,
    ) -> Tuple[Tuple[Tuple[int, ...], ...], ...]:
        """Enumerate every strict chain, including non-saturated chains."""

        chosen = tuple(
            sorted(
                self.proper_ids if ids is None else set(ids),
                key=lambda i: (self.objects[i].rank, i),
            )
        )
        if not chosen:
            return tuple()

        up: Dict[int, Tuple[int, ...]] = {}
        for lower in chosen:
            up[lower] = tuple(
                upper for upper in chosen if self.is_less(lower, upper)
            )

        dimensions: List[Tuple[Tuple[int, ...], ...]] = []
        current: Tuple[Tuple[int, ...], ...] = tuple((i,) for i in chosen)
        total = len(current)
        if max_chains is not None and total > max_chains:
            raise EnumerationLimit(
                f"Order complex already has more than {max_chains} vertices"
            )
        dimensions.append(current)

        while current:
            following: List[Tuple[int, ...]] = []
            for chain in current:
                for upper in up[chain[-1]]:
                    following.append(chain + (upper,))
                    total += 1
                    if max_chains is not None and total > max_chains:
                        raise EnumerationLimit(
                            f"Order complex exceeds {max_chains} simplices"
                        )
            if not following:
                break
            current = tuple(following)
            dimensions.append(current)
        return tuple(dimensions)

    def f_vector(
        self,
        *,
        ids: Optional[Iterable[int]] = None,
        max_chains: Optional[int] = None,
    ) -> Tuple[int, ...]:
        return tuple(
            len(chains)
            for chains in self.chains_by_dimension(
                ids=ids, max_chains=max_chains
            )
        )

    def object_permutation(
        self, zero_based_point_images: Sequence[int]
    ) -> Tuple[int, ...]:
        """Induced permutation of all objects of Q(M)."""

        images: List[int] = []
        for obj in self.objects:
            transformed_key = tuple(
                sorted(
                    permute_mask(mask, zero_based_point_images)
                    for mask in obj.flat_masks
                )
            )
            try:
                images.append(self.id_by_key[transformed_key])
            except KeyError as exc:
                raise AssertionError(
                    "The enumerated quotient set is not group-stable."
                ) from exc
        return tuple(images)

    def cover_counts_by_rank(self) -> Dict[str, int]:
        counts: Dict[str, int] = defaultdict(int)
        for parent, child in self.covers:
            key = f"{self.objects[parent].rank}->{self.objects[child].rank}"
            counts[key] += 1
        return dict(sorted(counts.items()))

    def comparability_counts_by_rank(self) -> Dict[str, int]:
        counts: Dict[str, int] = defaultdict(int)
        for lower, upper in self.comparable_pairs():
            key = f"{self.objects[lower].rank}<{self.objects[upper].rank}"
            counts[key] += 1
        return dict(sorted(counts.items()))

    def validate(self, *, deep: bool = False) -> None:
        if len(self.id_by_key) != len(self.objects):
            raise AssertionError("Duplicate flat families in quotient list.")
        if len(self.levels[self.initial.rank]) != 1:
            raise AssertionError("Q(M) must have a unique maximum.")
        if self.top_id != 0:
            raise AssertionError("Enumeration should keep the input at id zero.")

        initial_flats = set(self.initial.flat_masks)
        for obj in self.objects:
            if not set(obj.flat_masks).issubset(initial_flats):
                raise AssertionError("A purported quotient has a new flat.")
            if deep:
                obj.validate()

        cover_set = set(self.covers)
        for parent, child in cover_set:
            if self.objects[parent].rank != self.objects[child].rank + 1:
                raise AssertionError("A Hasse edge must drop rank by one.")
            if not self.objects[child].is_quotient_of(self.objects[parent]):
                raise AssertionError("A Hasse edge is not a quotient relation.")

        # In a graded quotient poset every comparable rank-difference-one pair
        # is a cover and must have been produced by a modular cut.
        for parent, upper_obj in enumerate(self.objects):
            for child, lower_obj in enumerate(self.objects):
                if upper_obj.rank != lower_obj.rank + 1:
                    continue
                if lower_obj.is_quotient_of(upper_obj):
                    if (parent, child) not in cover_set:
                        raise AssertionError(
                            "Modular-cut BFS missed an elementary quotient."
                        )

    def metadata(self) -> dict:
        return {
            "number_of_quotients": len(self.objects),
            "proper_part_size": len(self.proper_ids),
            "level_sizes": {
                str(rank): len(ids) for rank, ids in self.levels.items()
            },
            "number_of_hasse_covers": len(self.covers),
            "cover_counts_by_rank": self.cover_counts_by_rank(),
            "comparability_counts_by_rank": self.comparability_counts_by_rank(),
            "enumeration_stats": self.stats.as_dict(),
        }
