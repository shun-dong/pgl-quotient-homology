"""Order-complex chains and reduced homology."""

from __future__ import annotations

from typing import Dict, Optional, Sequence, Tuple

from sage.all import GF, QQ, matrix

from .quotient_poset import QuotientPoset


def reduced_euler_characteristic(f_vector: Sequence[int]) -> int:
    """``-1 + f_0 - f_1 + ...`` for a finite complex."""

    return -1 + sum(
        ((-1) ** degree) * int(count)
        for degree, count in enumerate(f_vector)
    )


def coefficient_field(specification: str):
    value = specification.strip().upper()
    if value == "QQ":
        return QQ
    if value.startswith("GF(") and value.endswith(")"):
        return GF(int(value[3:-1]))
    raise ValueError("Coefficient field must be QQ or GF(p), for example GF(2).")


def boundary_matrices(chains_by_dimension, ring=QQ):
    """Build the reduced simplicial boundary matrices.

    The returned tuple has entry ``k`` equal to
    ``d_k : C_k -> C_{k-1}``.  In particular ``d_0`` is the one-row
    augmentation matrix.
    """

    if not chains_by_dimension:
        return tuple()

    boundaries = []
    vertices = chains_by_dimension[0]
    boundaries.append(
        matrix(
            ring,
            1,
            len(vertices),
            {(0, column): ring.one() for column in range(len(vertices))},
            sparse=True,
        )
    )

    for degree in range(1, len(chains_by_dimension)):
        lower = chains_by_dimension[degree - 1]
        upper = chains_by_dimension[degree]
        row_of = {chain: row for row, chain in enumerate(lower)}
        entries = {}
        for column, chain in enumerate(upper):
            for deleted in range(degree + 1):
                face = chain[:deleted] + chain[deleted + 1 :]
                entries[(row_of[face], column)] = ring((-1) ** deleted)
        boundaries.append(
            matrix(
                ring,
                len(lower),
                len(upper),
                entries,
                sparse=True,
            )
        )
    return tuple(boundaries)


def matrix_homology(
    quotient_poset: QuotientPoset,
    *,
    coefficient: str = "QQ",
    max_chains: Optional[int] = None,
    check_boundary_squared: bool = True,
) -> dict:
    """Compute reduced Betti numbers by exact sparse matrix ranks."""

    ring = coefficient_field(coefficient)
    chains = quotient_poset.chains_by_dimension(max_chains=max_chains)
    f_vector = tuple(len(level) for level in chains)
    boundaries = boundary_matrices(chains, ring=ring)
    ranks = tuple(int(boundary.rank()) for boundary in boundaries)

    d_squared_checks = []
    if check_boundary_squared:
        for degree in range(1, len(boundaries)):
            is_zero = bool((boundaries[degree - 1] * boundaries[degree]).is_zero())
            d_squared_checks.append(is_zero)
            if not is_zero:
                raise AssertionError(f"d_{degree - 1} * d_{degree} is nonzero.")

    betti: Dict[str, int] = {}
    for degree, chain_dimension in enumerate(f_vector):
        outgoing_rank = ranks[degree]
        incoming_rank = ranks[degree + 1] if degree + 1 < len(ranks) else 0
        value = int(chain_dimension - outgoing_rank - incoming_rank)
        if value:
            betti[str(degree)] = value

    return {
        "method": "exact_sparse_boundary_ranks",
        "coefficient_field": str(ring),
        "f_vector": list(f_vector),
        "boundary_shapes": [
            [int(boundary.nrows()), int(boundary.ncols())]
            for boundary in boundaries
        ],
        "boundary_ranks": list(ranks),
        "boundary_squared_zero": d_squared_checks,
        "reduced_betti_numbers": betti,
        "reduced_euler_characteristic": reduced_euler_characteristic(f_vector),
    }


def shellable_top_homology(
    quotient_poset: QuotientPoset,
    *,
    max_chains: Optional[int] = None,
) -> dict:
    """Infer integral reduced homology from shellability and Euler data.

    This is not a matrix computation.  The proper quotient complex is pure
    shellable, hence its integral reduced homology is torsion-free and
    concentrated in degree ``rank(M)-2``.
    """

    f_vector = quotient_poset.f_vector(max_chains=max_chains)
    top_degree = quotient_poset.initial.rank - 2
    mu = reduced_euler_characteristic(f_vector)
    top_betti = ((-1) ** top_degree) * mu
    if top_betti < 0:
        raise AssertionError(
            "Euler sign contradicts top-dimensional homology concentration."
        )
    betti = {str(top_degree): int(top_betti)} if top_betti else {}
    return {
        "method": "shellability_plus_reduced_euler_characteristic",
        "theorem_boundary": (
            "Uses purity and shellability of the proper quotient order complex; "
            "no boundary-matrix rank was computed in this mode."
        ),
        "coefficient_ring": "ZZ",
        "torsion_free": True,
        "homology_concentrated_in_top_degree": True,
        "top_degree": top_degree,
        "f_vector": list(f_vector),
        "moebius_number": int(mu),
        "reduced_euler_characteristic": int(mu),
        "reduced_betti_numbers": betti,
    }


def homology_summary(
    quotient_poset: QuotientPoset,
    *,
    mode: str = "auto",
    coefficient: str = "QQ",
    max_chains: Optional[int] = None,
    matrix_simplex_threshold: int = 25_000,
) -> dict:
    """Choose an explicit matrix computation or the shellability shortcut."""

    mode = mode.lower()
    if mode not in {"auto", "matrix", "shellable-euler", "both"}:
        raise ValueError(
            "homology mode must be auto, matrix, shellable-euler, or both"
        )

    shellable = shellable_top_homology(
        quotient_poset, max_chains=max_chains
    )
    total_simplices = sum(shellable["f_vector"])
    run_matrix = mode in {"matrix", "both"} or (
        mode == "auto" and total_simplices <= matrix_simplex_threshold
    )

    result = {"shellable_euler": shellable}
    if run_matrix:
        explicit = matrix_homology(
            quotient_poset,
            coefficient=coefficient,
            max_chains=max_chains,
        )
        result["matrix"] = explicit
        if (
            explicit["reduced_betti_numbers"]
            != shellable["reduced_betti_numbers"]
        ):
            raise AssertionError(
                "Boundary ranks disagree with the shellability/Euler result."
            )
    result["selected_method"] = (
        "matrix" if run_matrix else "shellable-euler"
    )
    return result
