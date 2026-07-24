"""Symmetry-group action, fixed-chain character, and decomposition."""

from __future__ import annotations

from collections import Counter, deque
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

from sage.all import (
    ClassFunction,
    Partitions,
    SymmetricGroupRepresentation,
    ZZ,
)

from .finite_geometry import ProjectiveGeometry
from .homology import reduced_euler_characteristic
from .quotient_poset import QuotientPoset


def permutation_images(element, degree: int) -> Tuple[int, ...]:
    """Convert a Sage one-based permutation to zero-based images."""

    return tuple(int(element(i + 1)) - 1 for i in range(degree))


def orbit_partition(
    chosen: Iterable[int], generator_images: Sequence[Sequence[int]]
) -> Tuple[Tuple[int, ...], ...]:
    """Orbits of a generated permutation action on a chosen invariant set."""

    chosen_set = set(chosen)
    remaining = set(chosen_set)
    orbits: List[Tuple[int, ...]] = []
    while remaining:
        seed = min(remaining)
        orbit = {seed}
        queue = deque([seed])
        while queue:
            current = queue.popleft()
            for images in generator_images:
                following = int(images[current])
                if following not in orbit:
                    orbit.add(following)
                    queue.append(following)
        if not orbit.issubset(chosen_set):
            raise AssertionError("The chosen set is not action-invariant.")
        remaining.difference_update(orbit)
        orbits.append(tuple(sorted(orbit)))
    return tuple(sorted(orbits, key=lambda orbit: (len(orbit), orbit)))


def quotient_orbit_summary(
    geometry: ProjectiveGeometry, quotient_poset: QuotientPoset
) -> dict:
    group = geometry.symmetry_group
    elements = list(group.gens()) + [~g for g in group.gens()]
    point_maps = [
        permutation_images(g, geometry.number_of_points) for g in elements
    ]
    object_maps = [
        quotient_poset.object_permutation(images) for images in point_maps
    ]

    by_rank = {}
    for rank, ids in quotient_poset.levels.items():
        orbits = orbit_partition(ids, object_maps)
        entries = []
        for orbit in orbits:
            representative = quotient_poset.objects[orbit[0]]
            entries.append(
                {
                    "size": len(orbit),
                    "stabilizer_order": int(group.order() // len(orbit)),
                    "representative_id": orbit[0],
                    "representative_number_of_flats": len(
                        representative.flat_masks
                    ),
                    "representative_number_of_loops": (
                        representative.loop_mask.bit_count()
                    ),
                }
            )
        by_rank[str(rank)] = entries

    return {
        "number_of_orbits_by_rank": {
            rank: len(orbits) for rank, orbits in by_rank.items()
        },
        "orbits_by_rank": by_rank,
    }


def chain_orbit_summary(
    geometry: ProjectiveGeometry,
    quotient_poset: QuotientPoset,
    *,
    max_chains: Optional[int] = None,
) -> dict:
    """Summarize symmetry-group orbits on every chain group basis."""

    group = geometry.symmetry_group
    group_elements = list(group.gens()) + [~g for g in group.gens()]
    object_maps = [
        quotient_poset.object_permutation(
            permutation_images(g, geometry.number_of_points)
        )
        for g in group_elements
    ]
    all_chains = quotient_poset.chains_by_dimension(max_chains=max_chains)
    by_degree = {}

    for degree, chains in enumerate(all_chains):
        chain_index = {chain: i for i, chain in enumerate(chains)}
        generator_chain_maps = []
        for object_map in object_maps:
            images = []
            for chain in chains:
                transformed = tuple(object_map[object_id] for object_id in chain)
                try:
                    images.append(chain_index[transformed])
                except KeyError as exc:
                    raise AssertionError(
                        "The symmetry-group action did not preserve the chain basis."
                    ) from exc
            generator_chain_maps.append(tuple(images))

        orbits = orbit_partition(range(len(chains)), generator_chain_maps)
        size_histogram = Counter(len(orbit) for orbit in orbits)
        stabilizer_histogram = Counter(
            int(group.order() // len(orbit)) for orbit in orbits
        )
        by_degree[str(degree)] = {
            "number_of_chains": len(chains),
            "number_of_orbits": len(orbits),
            "orbit_size_histogram": {
                str(size): count
                for size, count in sorted(size_histogram.items())
            },
            "stabilizer_order_histogram": {
                str(order): count
                for order, count in sorted(stabilizer_histogram.items())
            },
        }

    return {
        "module_interpretation": (
            "For each degree, C_k is the direct sum over chain orbits of "
            "Ind_{stabilizer}^{G}(1). Histograms retain orbit and stabilizer "
            "orders without dumping every chain."
        ),
        "by_degree": by_degree,
    }


def _integer_or_string(value):
    try:
        return int(ZZ(value))
    except (TypeError, ValueError):
        return str(value)


def fixed_chain_character(
    geometry: ProjectiveGeometry,
    quotient_poset: QuotientPoset,
    *,
    decompose: bool = True,
    max_group_order: Optional[int] = None,
    max_chains: Optional[int] = None,
) -> dict:
    """Compute the top homology character using equivariant Hopf trace.

    A chain preserved setwise is fixed vertex-by-vertex because quotient rank
    strictly orders its vertices.  Thus the chain trace is simply the number
    of fixed chains, with no orientation sign.
    """

    group = geometry.symmetry_group
    group_order = int(group.order())
    if max_group_order is not None and group_order > max_group_order:
        raise RuntimeError(
            f"|{geometry.symmetry_group_name}|={group_order} exceeds "
            f"--max-group-order={max_group_order}"
        )

    classes = tuple(group.conjugacy_classes())
    representatives = tuple(
        conjugacy_class.representative() for conjugacy_class in classes
    )
    top_degree = quotient_poset.initial.rank - 2
    rows = []
    character_values: List[int] = []

    for index, (conjugacy_class, representative) in enumerate(
        zip(classes, representatives), start=1
    ):
        point_images = permutation_images(
            representative, geometry.number_of_points
        )
        object_images = quotient_poset.object_permutation(point_images)
        fixed_ids = tuple(
            i
            for i in quotient_poset.proper_ids
            if object_images[i] == i
        )
        fixed_chains = quotient_poset.f_vector(
            ids=fixed_ids, max_chains=max_chains
        )
        fixed_mu = reduced_euler_characteristic(fixed_chains)
        character_value = int(((-1) ** top_degree) * fixed_mu)
        character_values.append(character_value)

        fixed_by_rank: Dict[str, int] = {}
        for object_id in fixed_ids:
            rank = str(quotient_poset.objects[object_id].rank)
            fixed_by_rank[rank] = fixed_by_rank.get(rank, 0) + 1

        fixed_action_points = sum(
            1 for i, image in enumerate(point_images) if image == i
        )
        row = {
            "class_index": index,
            "class_size": int(conjugacy_class.cardinality()),
            "element_order": int(representative.order()),
            "centralizer_order": int(
                group_order // conjugacy_class.cardinality()
            ),
            "fixed_action_points": fixed_action_points,
            "fixed_proper_quotients_by_rank": fixed_by_rank,
            "fixed_chain_counts": list(fixed_chains),
            "fixed_poset_moebius_number": int(fixed_mu),
            "top_homology_character": character_value,
        }
        if geometry.is_f1_model:
            row["fixed_formal_coordinate_points"] = fixed_action_points
        else:
            row["fixed_projective_points"] = fixed_action_points
        rows.append(row)

    identity_dimension = int(
        ((-1) ** top_degree)
        * reduced_euler_characteristic(quotient_poset.f_vector())
    )
    if character_values[0] != identity_dimension:
        raise AssertionError(
            "Identity character value does not equal the top Betti number."
        )

    result = {
        "method": "fixed_chain_hopf_trace",
        "theorem_boundary": (
            "Uses top-degree concentration from shellability. Without it, "
            "the same alternating sum is only a virtual homology character."
        ),
        "top_degree": top_degree,
        "group_order": group_order,
        "permutation_degree": int(group.degree()),
        "number_of_conjugacy_classes": len(classes),
        "class_rows": rows,
        "character_values": character_values,
        "identity_dimension_check": identity_dimension,
    }

    if decompose:
        homology_character = ClassFunction(group, character_values)
        irreducibles = tuple(group.irreducible_characters())
        partition_by_character = {}
        if geometry.is_f1_model:
            # Label S_R irreducibles by partitions.  We match actual Specht
            # character vectors, rather than assuming a GAP row order.
            for partition in Partitions(geometry.vector_rank):
                representation = SymmetricGroupRepresentation(partition)
                values = tuple(
                    representation(representative).trace()
                    for representative in representatives
                )
                partition_by_character[values] = [
                    int(part) for part in partition
                ]

        constituents = []
        reconstructed_dimension = 0
        for row_index, irreducible in enumerate(irreducibles, start=1):
            scalar = homology_character.scalar_product(irreducible)
            try:
                multiplicity = int(ZZ(scalar))
            except (TypeError, ValueError) as exc:
                raise AssertionError(
                    f"Nonintegral scalar product with irreducible {row_index}: "
                    f"{scalar}"
                ) from exc
            if multiplicity < 0:
                raise AssertionError("A genuine character has no negative multiplicity.")
            if not multiplicity:
                continue
            degree = int(ZZ(irreducible.degree()))
            irreducible_values = tuple(irreducible.values())
            reconstructed_dimension += multiplicity * degree
            constituent = {
                "character_table_row": row_index,
                "degree": degree,
                "multiplicity": multiplicity,
                "character_values": [
                    _integer_or_string(value) for value in irreducible_values
                ],
            }
            if geometry.is_f1_model:
                partition = partition_by_character.get(irreducible_values)
                if partition is None:
                    raise AssertionError(
                        "Could not match an S_R irreducible to a partition."
                    )
                constituent["partition"] = partition
                constituent["family_label"] = (
                    "[" + ",".join(str(part) for part in partition) + "]"
                )
            constituents.append(constituent)
        if reconstructed_dimension != identity_dimension:
            raise AssertionError(
                "Irreducible constituents do not reconstruct the dimension."
            )
        result["irreducible_decomposition"] = {
            "labelling_note": (
                "For q=1, S_R irreducibles are labelled by partitions using "
                "matched Specht character vectors."
                if geometry.is_f1_model
                else (
                    "Rows are Sage/GAP character-table rows. General family "
                    "names such as Steinberg are not inferred automatically."
                )
            ),
            "constituents": constituents,
            "reconstructed_dimension": reconstructed_dimension,
        }
    return result


def representation_summary(
    geometry: ProjectiveGeometry,
    quotient_poset: QuotientPoset,
    *,
    decompose: bool = True,
    max_group_order: Optional[int] = None,
    max_chains: Optional[int] = None,
) -> dict:
    group = geometry.symmetry_group
    orbit_data = quotient_orbit_summary(geometry, quotient_poset)
    chain_orbit_data = chain_orbit_summary(
        geometry, quotient_poset, max_chains=max_chains
    )
    character_data = fixed_chain_character(
        geometry,
        quotient_poset,
        decompose=decompose,
        max_group_order=max_group_order,
        max_chains=max_chains,
    )
    group_metadata = {
        "name": geometry.symmetry_group_name,
        "order": int(group.order()),
        "permutation_degree": int(group.degree()),
        "action_set": (
            "The R labelled ground elements of U_{R,R}, regarded as formal "
            "F1 coordinate points."
            if geometry.is_f1_model
            else "The projective points of PG(R-1,q)."
        ),
        "number_of_generators": len(group.gens()),
        "generator_cycle_notation": [str(g) for g in group.gens()],
        "construction": geometry.symmetry_group_construction,
        "is_actual_pgl": not geometry.is_f1_model,
    }
    if not geometry.is_f1_model:
        group_metadata["projective_point_degree"] = int(group.degree())

    return {
        "group": group_metadata,
        "quotient_orbits": orbit_data,
        "chain_orbits": chain_orbit_data,
        "top_homology_character": character_data,
    }
