#!/usr/bin/env sage-python
"""Compute Q(PG), its homology, and the natural symmetry representation."""

from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[1]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from quotient_homology import ProjectiveGeometry, QuotientPoset
from quotient_homology.homology import homology_summary
from quotient_homology.reference import cross_check_modular_bfs
from quotient_homology.representation import representation_summary


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Enumerate the fixed-ground-set quotient poset of "
            "PG(vector_rank-1,q), with q=1 interpreted as U_{R,R}; then "
            "compute its proper order complex, reduced homology, and natural "
            "symmetry-group character."
        )
    )
    rank_group = parser.add_mutually_exclusive_group(required=True)
    rank_group.add_argument(
        "--vector-rank",
        "--matroid-rank",
        type=int,
        help="Vector-space dimension = matroid rank R; geometry is PG(R-1,q).",
    )
    rank_group.add_argument(
        "--projective-dimension",
        type=int,
        help="Projective dimension d; internally vector rank is d+1.",
    )
    parser.add_argument(
        "--q",
        type=int,
        required=True,
        help=(
            "Use q=1 for the formal F1 model U_{R,R}; otherwise q must be "
            "a prime-power finite-field order."
        ),
    )
    parser.add_argument(
        "--homology-mode",
        choices=("auto", "matrix", "shellable-euler", "both"),
        default="auto",
    )
    parser.add_argument(
        "--coefficient",
        default="QQ",
        help="Field for explicit matrix ranks: QQ or GF(p).",
    )
    parser.add_argument(
        "--representation",
        choices=("none", "character"),
        default="character",
        help="Compute the top-homology symmetry character and GAP decomposition.",
    )
    parser.add_argument(
        "--no-decompose",
        action="store_true",
        help="Compute the character but skip GAP irreducible decomposition.",
    )
    parser.add_argument(
        "--reference-check",
        action="store_true",
        help="For tiny flat lattices, scan every flat subfamily as an oracle.",
    )
    parser.add_argument(
        "--validate-children",
        action="store_true",
        help="Check the flat axioms for every newly generated quotient.",
    )
    parser.add_argument(
        "--deep-validate",
        action="store_true",
        help="Recheck the flat axioms for every final quotient.",
    )
    parser.add_argument("--max-quotients", type=int, default=200_000)
    parser.add_argument("--max-cuts-per-object", type=int, default=500_000)
    parser.add_argument("--max-chains", type=int, default=5_000_000)
    parser.add_argument("--max-group-order", type=int, default=2_000_000)
    parser.add_argument("--matrix-simplex-threshold", type=int, default=25_000)
    parser.add_argument(
        "--dump-objects",
        action="store_true",
        help="Include every quotient's flat masks in JSON (can be large).",
    )
    parser.add_argument(
        "--output",
        type=Path,
        help=(
            "JSON path; defaults to outputs/pg_rank_R_q_Q.json, or "
            "outputs/f1_uniform_rank_R.json for q=1."
        ),
    )
    return parser.parse_args()


def timed(label, function):
    print(f"[start] {label}", flush=True)
    start = time.perf_counter()
    value = function()
    elapsed = time.perf_counter() - start
    print(f"[done ] {label}: {elapsed:.3f}s", flush=True)
    return value, elapsed


def object_dump(quotient_poset: QuotientPoset) -> list:
    result = []
    for object_id, obj in enumerate(quotient_poset.objects):
        result.append(
            {
                "id": object_id,
                "rank": obj.rank,
                "number_of_flats": len(obj.flat_masks),
                "loop_mask_hex": hex(obj.loop_mask),
                "flats": [
                    {"mask_hex": hex(mask), "rank": rank}
                    for mask, rank in zip(obj.flat_masks, obj.flat_ranks)
                ],
            }
        )
    return result


def main() -> int:
    args = parse_args()
    vector_rank = (
        args.vector_rank
        if args.vector_rank is not None
        else args.projective_dimension + 1
    )
    if vector_rank < 2:
        raise SystemExit("This CLI currently expects vector rank at least 2.")

    geometry, geometry_seconds = timed(
        "construct geometry/model and flat lattice",
        lambda: ProjectiveGeometry(vector_rank, args.q),
    )
    # Force the cached construction inside the measured stage.
    geometry_start = time.perf_counter()
    geometry_metadata = geometry.metadata()
    geometry_seconds += time.perf_counter() - geometry_start

    quotient_poset, quotient_seconds = timed(
        "enumerate all quotients by modular-cut BFS",
        lambda: QuotientPoset.enumerate(
            geometry.matroid,
            max_quotients=args.max_quotients,
            max_cuts_per_object=args.max_cuts_per_object,
            validate_children=args.validate_children,
        ),
    )
    if args.deep_validate:
        _, validation_seconds = timed(
            "deep flat-axiom validation",
            lambda: quotient_poset.validate(deep=True),
        )
    else:
        validation_seconds = 0.0

    homology, homology_seconds = timed(
        "construct chains and compute reduced homology",
        lambda: homology_summary(
            quotient_poset,
            mode=args.homology_mode,
            coefficient=args.coefficient,
            max_chains=args.max_chains,
            matrix_simplex_threshold=args.matrix_simplex_threshold,
        ),
    )

    reference = None
    reference_seconds = 0.0
    if args.reference_check:
        reference, reference_seconds = timed(
            "definition-level exhaustive flat-family cross-check",
            lambda: cross_check_modular_bfs(
                geometry.matroid, quotient_poset
            ),
        )

    representation = None
    representation_seconds = 0.0
    if args.representation == "character":
        representation, representation_seconds = timed(
            "compute symmetry orbits, fixed-chain character, and decomposition",
            lambda: representation_summary(
                geometry,
                quotient_poset,
                decompose=not args.no_decompose,
                max_group_order=args.max_group_order,
                max_chains=args.max_chains,
            ),
        )

    report = {
        "schema_version": 2,
        "definition": {
            "quotient": (
                "N <= M iff L(N) is a subset of L(M) on the same labelled "
                "ground set (identity strong map)."
            ),
            "proper_part": "Qbar(M) = Q(M) minus its rank-zero minimum and M.",
            "rank_convention": (
                "vector_rank R = matroid rank; geometry is PG(R-1,q); "
                "top reduced homology degree is R-2."
            ),
            "q_equals_one_convention": (
                "For q=1 only, PG(R-1,1) means the combinatorial free "
                "matroid U_{R,R}, with natural symmetry group S_R. No finite "
                "field GF(1) or actual PGL_R(1) is constructed."
            ),
        },
        "geometry": geometry_metadata,
        "quotient_poset": quotient_poset.metadata(),
        "homology": homology,
        "representation": representation,
        "reference_cross_check": reference,
        "timings_seconds": {
            "geometry": geometry_seconds,
            "quotient_enumeration": quotient_seconds,
            "deep_validation": validation_seconds,
            "homology": homology_seconds,
            "reference_cross_check": reference_seconds,
            "representation": representation_seconds,
        },
        "limits": {
            "max_quotients": args.max_quotients,
            "max_cuts_per_object": args.max_cuts_per_object,
            "max_chains": args.max_chains,
            "max_group_order": args.max_group_order,
        },
    }
    if args.dump_objects:
        report["quotient_objects"] = object_dump(quotient_poset)

    output = args.output
    if output is None:
        filename = (
            f"f1_uniform_rank_{vector_rank}.json"
            if geometry.is_f1_model
            else f"pg_rank_{vector_rank}_q_{args.q}.json"
        )
        output = PROJECT_ROOT / "outputs" / filename
    elif not output.is_absolute():
        output = PROJECT_ROOT / output
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(
        json.dumps(report, ensure_ascii=False, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )

    shellable = homology["shellable_euler"]
    print()
    print(f"Geometry/model: {geometry.matroid.name}")
    print(f"Quotient levels: {quotient_poset.level_sizes()}")
    print(f"Proper f-vector: {tuple(shellable['f_vector'])}")
    print(
        "Reduced homology: "
        f"{shellable['reduced_betti_numbers']} "
        f"(top degree {shellable['top_degree']})"
    )
    if representation:
        decomposition = representation["top_homology_character"].get(
            "irreducible_decomposition"
        )
        if decomposition:
            if geometry.is_f1_model:
                compact = [
                    (
                        item["family_label"],
                        item["degree"],
                        item["multiplicity"],
                    )
                    for item in decomposition["constituents"]
                ]
                print(
                    "Irreducibles (partition, degree, multiplicity): "
                    f"{compact}"
                )
            else:
                compact = [
                    (item["degree"], item["multiplicity"])
                    for item in decomposition["constituents"]
                ]
                print(f"Irreducibles (degree, multiplicity): {compact}")
    print(f"JSON report: {output}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
