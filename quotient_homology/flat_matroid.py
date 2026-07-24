"""Matroids represented by their lattices of flats.

The ground set is labelled ``0, ..., n-1``.  A flat is stored as an integer
bitmask.  This is the natural representation for this project because a
fixed-ground-set quotient ``M -> N`` is exactly the inclusion
``L(N) subseteq L(M)``.

No representability assumption is made for quotients.  This matters already
for PG(3,q): restricting to linear projections would miss many quotients.
"""

from __future__ import annotations

from functools import cached_property
from typing import Dict, Iterable, Iterator, List, Optional, Sequence, Tuple


class EnumerationLimit(RuntimeError):
    """Raised before an output-sensitive enumeration exceeds a user limit."""


def iter_set_bits(bits: int) -> Iterator[int]:
    """Yield the indices of the one-bits of ``bits`` in increasing order."""

    while bits:
        low = bits & -bits
        yield low.bit_length() - 1
        bits ^= low


class FlatLatticeMatroid:
    """A finite matroid encoded by all of its flats and their ranks."""

    def __init__(
        self,
        ground_size: int,
        flat_rank_pairs: Iterable[Tuple[int, int]],
        *,
        name: str = "M",
        validate: bool = False,
    ) -> None:
        self.ground_size = int(ground_size)
        self.ground_mask = (1 << self.ground_size) - 1
        pairs = [(int(mask), int(rank)) for mask, rank in flat_rank_pairs]
        if not pairs:
            raise ValueError("A matroid must have at least its top flat.")
        if len({mask for mask, _ in pairs}) != len(pairs):
            raise ValueError("Duplicate flat masks.")
        if any(mask < 0 or mask & ~self.ground_mask for mask, _ in pairs):
            raise ValueError("A flat mask uses an element outside the ground set.")

        pairs.sort(key=lambda item: (item[1], item[0].bit_count(), item[0]))
        self.flat_masks: Tuple[int, ...] = tuple(mask for mask, _ in pairs)
        self.flat_ranks: Tuple[int, ...] = tuple(rank for _, rank in pairs)
        self.rank_by_mask: Dict[int, int] = dict(pairs)
        self.index_by_mask: Dict[int, int] = {
            mask: i for i, mask in enumerate(self.flat_masks)
        }
        self.name = name
        self.rank = max(self.flat_ranks)

        if self.ground_mask not in self.rank_by_mask:
            raise ValueError("The whole ground set must be a flat.")
        if self.rank_by_mask[self.ground_mask] != self.rank:
            raise ValueError("The top flat must have maximal rank.")
        rank_zero = [
            mask for mask, rank in pairs if rank == 0
        ]
        if len(rank_zero) != 1:
            raise ValueError("There must be exactly one rank-zero flat (the loops).")
        self.loop_mask = rank_zero[0]
        if validate:
            self.validate()

    @property
    def canonical_key(self) -> Tuple[int, ...]:
        """The flat family; it uniquely determines a labelled matroid."""

        return tuple(sorted(self.flat_masks))

    def __repr__(self) -> str:
        return (
            f"FlatLatticeMatroid(name={self.name!r}, rank={self.rank}, "
            f"ground_size={self.ground_size}, flats={len(self.flat_masks)})"
        )

    def is_subset(self, left: int, right: int) -> bool:
        return left & ~right == 0

    @cached_property
    def upper_bitsets(self) -> Tuple[int, ...]:
        """For every flat index, the bitset of all flats above it."""

        result: List[int] = []
        for left in self.flat_masks:
            upper = 0
            for j, right in enumerate(self.flat_masks):
                if self.is_subset(left, right):
                    upper |= 1 << j
            result.append(upper)
        return tuple(result)

    @cached_property
    def cover_up_bitsets(self) -> Tuple[int, ...]:
        """For every flat index, the bitset of its upper covers."""

        result: List[int] = []
        for i, left in enumerate(self.flat_masks):
            rank = self.flat_ranks[i]
            covers = 0
            for j, right in enumerate(self.flat_masks):
                if (
                    self.flat_ranks[j] == rank + 1
                    and self.is_subset(left, right)
                ):
                    covers |= 1 << j
            result.append(covers)
        return tuple(result)

    def meet_index(self, i: int, j: int) -> int:
        """Return the flat-lattice meet index; meets are set intersections."""

        mask = self.flat_masks[i] & self.flat_masks[j]
        try:
            return self.index_by_mask[mask]
        except KeyError as exc:
            raise AssertionError("Flat family is not intersection-closed.") from exc

    def join_index(self, i: int, j: int) -> int:
        """Return the least flat containing the union of two flats."""

        union = self.flat_masks[i] | self.flat_masks[j]
        containing = [
            mask for mask in self.flat_masks if self.is_subset(union, mask)
        ]
        if not containing:
            raise AssertionError("The top flat does not contain a union.")
        closure = self.ground_mask
        for mask in containing:
            closure &= mask
        try:
            return self.index_by_mask[closure]
        except KeyError as exc:
            raise AssertionError("Flat family is not intersection-closed.") from exc

    def is_modular_pair(self, i: int, j: int) -> bool:
        meet = self.meet_index(i, j)
        join = self.join_index(i, j)
        return (
            self.flat_ranks[i] + self.flat_ranks[j]
            == self.flat_ranks[meet] + self.flat_ranks[join]
        )

    @cached_property
    def modular_implications(self) -> Tuple[Tuple[int, int], ...]:
        """Implications ``{F,G} -> up(F meet G)`` for modular pairs."""

        implications: List[Tuple[int, int]] = []
        m = len(self.flat_masks)
        for i in range(m):
            for j in range(i + 1, m):
                meet = self.meet_index(i, j)
                if meet in (i, j):
                    # Comparable pairs add nothing beyond upward closure.
                    continue
                if self.is_modular_pair(i, j):
                    premise = (1 << i) | (1 << j)
                    implications.append((premise, self.upper_bitsets[meet]))
        return tuple(implications)

    def modular_cut_closure(self, seed_bits: int) -> int:
        """Smallest modular cut containing a set of flat indices."""

        closed = 0
        for i in iter_set_bits(seed_bits):
            closed |= self.upper_bitsets[i]

        while True:
            old = closed
            for premise, consequence in self.modular_implications:
                if closed & premise == premise:
                    closed |= consequence
            if closed == old:
                return closed

    def modular_cuts(
        self, *, max_cuts: Optional[int] = None
    ) -> Iterator[int]:
        """Enumerate all nonempty proper modular cuts with Next-Closure.

        A modular cut is returned as a bitset of indices in ``flat_masks``.
        Empty and full cuts give no proper rank drop and are omitted.
        """

        m = len(self.flat_masks)
        full = (1 << m) - 1
        current = self.modular_cut_closure(0)
        emitted = 0

        while True:
            if current not in (0, full):
                emitted += 1
                if max_cuts is not None and emitted > max_cuts:
                    raise EnumerationLimit(
                        f"{self.name}: more than {max_cuts} modular cuts"
                    )
                yield current

            successor = None
            for i in range(m - 1, -1, -1):
                if current & (1 << i):
                    continue
                prefix_mask = (1 << i) - 1
                prefix = current & prefix_mask
                candidate = self.modular_cut_closure(prefix | (1 << i))
                if candidate & prefix_mask == prefix:
                    successor = candidate
                    break
            if successor is None:
                return
            current = successor

    def elementary_quotient(
        self,
        cut_bits: int,
        *,
        name: Optional[str] = None,
        validate: bool = False,
    ) -> "FlatLatticeMatroid":
        """Construct the elementary quotient associated with a modular cut.

        The surviving flats are

        ``C union {F notin C : no upper cover of F belongs to C}``.

        A flat in the cut loses one unit of rank; every other surviving flat
        retains its rank.
        """

        m = len(self.flat_masks)
        full = (1 << m) - 1
        if cut_bits in (0, full):
            raise ValueError("Only nonempty proper modular cuts rank-drop.")
        if self.modular_cut_closure(cut_bits) != cut_bits:
            raise ValueError("The supplied flat-index set is not a modular cut.")

        pairs: List[Tuple[int, int]] = []
        for i, mask in enumerate(self.flat_masks):
            in_cut = bool(cut_bits & (1 << i))
            if not in_cut and self.cover_up_bitsets[i] & cut_bits:
                continue
            rank = self.flat_ranks[i] - (1 if in_cut else 0)
            pairs.append((mask, rank))

        child_name = name or f"quotient({self.name})"
        child = FlatLatticeMatroid(
            self.ground_size,
            pairs,
            name=child_name,
            validate=validate,
        )
        if child.rank != self.rank - 1:
            raise AssertionError("An elementary quotient must drop rank by one.")
        return child

    def is_quotient_of(self, parent: "FlatLatticeMatroid") -> bool:
        """Whether ``parent -> self`` is a fixed-ground-set quotient."""

        if self.ground_size != parent.ground_size:
            return False
        return set(self.flat_masks).issubset(parent.flat_masks)

    def validate(self) -> None:
        """Check rank monotonicity and the flats partition axiom."""

        flats = self.flat_masks
        flat_set = set(flats)
        for left in flats:
            for right in flats:
                if left & right not in flat_set:
                    raise AssertionError("Flats are not closed under intersection.")

        for i, left in enumerate(flats):
            for j, right in enumerate(flats):
                if left != right and self.is_subset(left, right):
                    if self.flat_ranks[i] >= self.flat_ranks[j]:
                        raise AssertionError(
                            "Flat ranks are not strictly increasing under inclusion."
                        )

        for i, flat in enumerate(flats):
            outside = self.ground_mask & ~flat
            covered = 0
            for j in iter_set_bits(self.cover_up_bitsets[i]):
                difference = self.flat_masks[j] & ~flat
                if covered & difference:
                    raise AssertionError(
                        "Upper-cover differences do not form a partition."
                    )
                covered |= difference
            if covered != outside:
                raise AssertionError(
                    "Upper-cover differences do not cover the complement."
                )

        # The rank labels must agree with cover steps.
        for i in range(len(flats)):
            for j in iter_set_bits(self.cover_up_bitsets[i]):
                if self.flat_ranks[j] != self.flat_ranks[i] + 1:
                    raise AssertionError("A lattice cover must increase rank by one.")
