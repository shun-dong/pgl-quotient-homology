"""Finite projective geometry, plus the formal F1/free-matroid model."""

from __future__ import annotations

from dataclasses import dataclass
from functools import cached_property
from typing import Dict, Iterable, List, Sequence, Tuple

from sage.all import GF, GL, PermutationGroup, SymmetricGroup, VectorSpace, vector

from .flat_matroid import FlatLatticeMatroid


def normalize_projective(coords: Iterable) -> Tuple:
    """Normalize a nonzero vector so its first nonzero coordinate is one."""

    coords = tuple(coords)
    for entry in coords:
        if entry:
            inverse = entry**-1
            return tuple(inverse * value for value in coords)
    raise ValueError("The zero vector is not a projective point.")


@dataclass
class ProjectiveGeometry:
    """The labelled matroid ``PG(vector_rank - 1, q)`` for ``q >= 2``.

    ``vector_rank`` is deliberately used instead of an ambiguous ``r``:
    projective dimension is ``vector_rank - 1`` and matroid rank is
    ``vector_rank``.  The explicit ``q == 1`` branch is the combinatorial
    convention ``PG(R-1,1) := U_{R,R}``; it does not construct a field GF(1).
    """

    vector_rank: int
    q: int

    def __post_init__(self) -> None:
        self.vector_rank = int(self.vector_rank)
        self.q = int(self.q)
        if self.vector_rank < 1:
            raise ValueError("vector_rank must be positive.")
        if self.q < 1:
            raise ValueError("q must be 1 or a prime power at least 2.")
        if self.q == 1:
            self.field = None
            self.vector_space = None
        else:
            self.field = GF(self.q, name="a")
            self.vector_space = VectorSpace(self.field, self.vector_rank)

    @property
    def is_f1_model(self) -> bool:
        return self.q == 1

    @property
    def model_kind(self) -> str:
        return (
            "F1_combinatorial_free_matroid"
            if self.is_f1_model
            else "finite_field_projective_geometry"
        )

    @cached_property
    def point_coordinates(self) -> Tuple[Tuple, ...]:
        if self.is_f1_model:
            # The R formal projective points are the coordinate axes.  Integer
            # one-hot labels are enough because no field arithmetic is used.
            return tuple(
                tuple(1 if i == j else 0 for i in range(self.vector_rank))
                for j in range(self.vector_rank)
            )

        seen: Dict[Tuple, None] = {}
        for value in self.vector_space:
            if value.is_zero():
                continue
            seen.setdefault(normalize_projective(value), None)
        # The vector-space iteration is deterministic; sorting by repr also
        # keeps extension-field point labels stable across dictionary changes.
        return tuple(
            sorted(seen, key=lambda point: tuple(repr(x) for x in point))
        )

    @cached_property
    def point_index(self) -> Dict[Tuple, int]:
        return {
            point: i for i, point in enumerate(self.point_coordinates)
        }

    @property
    def number_of_points(self) -> int:
        return len(self.point_coordinates)

    def flat_mask_of_subspace(self, subspace) -> int:
        if self.is_f1_model:
            raise TypeError("The F1 model has no vector subspaces over GF(1).")
        mask = 0
        for i, point in enumerate(self.point_coordinates):
            if vector(self.field, point) in subspace:
                mask |= 1 << i
        return mask

    @cached_property
    def matroid(self) -> FlatLatticeMatroid:
        if self.is_f1_model:
            # U_{R,R} is the free matroid: every subset is a flat and its rank
            # is its cardinality.
            return FlatLatticeMatroid(
                self.vector_rank,
                (
                    (mask, mask.bit_count())
                    for mask in range(1 << self.vector_rank)
                ),
                name=f"U({self.vector_rank},{self.vector_rank}) [F1 model]",
                validate=True,
            )

        pairs: List[Tuple[int, int]] = []
        for dimension in range(self.vector_rank + 1):
            for subspace in self.vector_space.subspaces(dimension):
                pairs.append((self.flat_mask_of_subspace(subspace), dimension))
        return FlatLatticeMatroid(
            self.number_of_points,
            pairs,
            name=f"PG({self.vector_rank - 1},{self.q})",
            validate=True,
        )

    def matrix_point_permutation(self, matrix) -> Tuple[int, ...]:
        """The zero-based point permutation induced by a GL matrix."""

        if self.is_f1_model:
            raise TypeError("The F1 model uses S_R, not matrices over GF(1).")
        images: List[int] = []
        for point in self.point_coordinates:
            image = normalize_projective(matrix * vector(self.field, point))
            images.append(self.point_index[image])
        return tuple(images)

    @cached_property
    def symmetry_group(self):
        """Natural symmetry group: ``S_R`` for F1, otherwise ``PGL_R(q)``."""

        if self.is_f1_model:
            return SymmetricGroup(self.vector_rank)

        symmetric = SymmetricGroup(self.number_of_points)
        generators = []
        for matrix in GL(self.vector_rank, self.field).gens():
            images = self.matrix_point_permutation(matrix)
            generators.append(symmetric([i + 1 for i in images]))
        group = PermutationGroup(generators, canonicalize=False)

        gl_order = GL(self.vector_rank, self.field).order()
        expected = gl_order // (self.q - 1)
        if group.order() != expected:
            raise AssertionError(
                f"Projective image has order {group.order()}, expected {expected}."
            )
        return group

    @property
    def symmetry_group_name(self) -> str:
        if self.is_f1_model:
            return f"S_{self.vector_rank}"
        return f"PGL({self.vector_rank},{self.q})"

    @property
    def symmetry_group_construction(self) -> str:
        if self.is_f1_model:
            return (
                "Natural permutation action of S_R on the R elements of "
                "U_{R,R}; this is the F1 combinatorial analogue, not PGL "
                "over an actual field."
            )
        return (
            "Faithful projective-point permutation image of GL generators; "
            "scalar matrices are the kernel."
        )

    @cached_property
    def pgl_group(self):
        """Backward-compatible alias for the natural symmetry group.

        New code should use ``symmetry_group``.  For ``q == 1`` this alias
        returns ``S_R`` and must not be interpreted as an actual PGL_R(1).
        """

        return self.symmetry_group

    def metadata(self) -> dict:
        by_rank: Dict[int, int] = {}
        for rank in self.matroid.flat_ranks:
            by_rank[rank] = by_rank.get(rank, 0) + 1
        return {
            "q": self.q,
            "vector_rank": self.vector_rank,
            "projective_dimension": self.vector_rank - 1,
            "projective_dimension_is_formal": self.is_f1_model,
            "model_kind": self.model_kind,
            "is_actual_finite_field": not self.is_f1_model,
            "display_name": self.matroid.name,
            "formal_projective_name": (
                f"PG({self.vector_rank - 1},1)"
                if self.is_f1_model
                else self.matroid.name
            ),
            "symmetry_group_name": self.symmetry_group_name,
            "semantic_note": (
                "q=1 means the combinatorial convention "
                "PG(R-1,1):=U_{R,R}; GF(1) was not constructed."
                if self.is_f1_model
                else "Constructed over the genuine finite field GF(q)."
            ),
            "number_of_points": self.number_of_points,
            "number_of_flats": len(self.matroid.flat_masks),
            "flats_by_rank": {
                str(rank): by_rank[rank] for rank in sorted(by_rank)
            },
        }
