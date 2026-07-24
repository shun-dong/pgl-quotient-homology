"""Fast deterministic regressions.  Run with Sage's Python."""

from __future__ import annotations

import os
import sys
import unittest
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[1]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from quotient_homology import ProjectiveGeometry, QuotientPoset
from quotient_homology.homology import homology_summary
from quotient_homology.reference import cross_check_modular_bfs
from quotient_homology.representation import fixed_chain_character


class TestProjectiveQuotientHomology(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.fano = ProjectiveGeometry(3, 2)
        cls.fano_q = QuotientPoset.enumerate(
            cls.fano.matroid, validate_children=True
        )

    def test_fano_geometry_and_quotient_layers(self):
        self.assertEqual(self.fano.number_of_points, 7)
        self.assertEqual(
            self.fano.metadata()["flats_by_rank"],
            {"0": 1, "1": 7, "2": 7, "3": 1},
        )
        self.assertEqual(self.fano_q.level_sizes(), {0: 1, 1: 15, 2: 15, 3: 1})
        self.assertEqual(self.fano_q.f_vector(), (30, 78))

    def test_fano_reference_backend(self):
        audit = cross_check_modular_bfs(self.fano.matroid, self.fano_q)
        self.assertTrue(audit["agrees_with_modular_cut_bfs"])
        self.assertEqual(audit["number_of_valid_quotients"], 32)

    def test_fano_boundary_matrices(self):
        result = homology_summary(self.fano_q, mode="both")
        self.assertEqual(
            result["shellable_euler"]["reduced_betti_numbers"], {"1": 49}
        )
        self.assertEqual(result["matrix"]["boundary_ranks"], [1, 29])
        self.assertEqual(result["matrix"]["boundary_squared_zero"], [True])

    def test_fano_pgl_character(self):
        result = fixed_chain_character(self.fano, self.fano_q)
        rows = result["class_rows"]
        observed = [
            (
                row["element_order"],
                row["class_size"],
                row["fixed_projective_points"],
                row["top_homology_character"],
            )
            for row in rows
        ]
        self.assertEqual(
            observed,
            [
                (1, 1, 7, 49),
                (2, 21, 3, 9),
                (4, 42, 1, 1),
                (3, 56, 1, 1),
                (7, 24, 0, 0),
                (7, 24, 0, 0),
            ],
        )
        decomposition = [
            (item["degree"], item["multiplicity"])
            for item in result["irreducible_decomposition"]["constituents"]
        ]
        self.assertEqual(decomposition, [(1, 2), (6, 4), (7, 1), (8, 2)])

    def test_rank_two_example(self):
        line = ProjectiveGeometry(2, 2)
        quotient_poset = QuotientPoset.enumerate(line.matroid)
        self.assertEqual(quotient_poset.level_sizes(), {0: 1, 1: 4, 2: 1})
        self.assertEqual(quotient_poset.f_vector(), (4,))
        result = homology_summary(quotient_poset, mode="both")
        self.assertEqual(
            result["matrix"]["reduced_betti_numbers"], {"0": 3}
        )

    def test_pg2_q3_formula(self):
        geometry = ProjectiveGeometry(3, 3)
        quotient_poset = QuotientPoset.enumerate(geometry.matroid)
        self.assertEqual(
            quotient_poset.level_sizes(), {0: 1, 1: 27, 2: 27, 3: 1}
        )
        self.assertEqual(quotient_poset.f_vector(), (54, 222))
        result = homology_summary(quotient_poset, mode="shellable-euler")
        self.assertEqual(
            result["shellable_euler"]["reduced_betti_numbers"], {"1": 169}
        )

    def test_f1_rank_three_uniform_model(self):
        geometry = ProjectiveGeometry(3, 1)
        self.assertTrue(geometry.is_f1_model)
        self.assertIsNone(geometry.field)
        self.assertEqual(geometry.matroid.name, "U(3,3) [F1 model]")
        self.assertEqual(geometry.symmetry_group_name, "S_3")

        quotient_poset = QuotientPoset.enumerate(
            geometry.matroid, validate_children=True
        )
        self.assertEqual(
            quotient_poset.level_sizes(), {0: 1, 1: 7, 2: 7, 3: 1}
        )
        self.assertEqual(quotient_poset.f_vector(), (14, 22))
        self.assertTrue(
            cross_check_modular_bfs(
                geometry.matroid, quotient_poset
            )["agrees_with_modular_cut_bfs"]
        )
        homology = homology_summary(quotient_poset, mode="both")
        self.assertEqual(
            homology["matrix"]["reduced_betti_numbers"], {"1": 9}
        )

        character = fixed_chain_character(geometry, quotient_poset)
        self.assertEqual(
            sorted(
                (
                    row["element_order"],
                    row["class_size"],
                    row["fixed_action_points"],
                    tuple(row["fixed_chain_counts"]),
                    row["top_homology_character"],
                )
                for row in character["class_rows"]
            ),
            sorted(
                [
                    (1, 1, 3, (14, 22), 9),
                    (2, 3, 1, (6, 6), 1),
                    (3, 2, 0, (2, 1), 0),
                ]
            ),
        )
        self.assertEqual(
            sorted(
                (item["degree"], item["multiplicity"])
                for item in character["irreducible_decomposition"][
                    "constituents"
                ]
            ),
            [(1, 1), (1, 2), (2, 3)],
        )
        self.assertEqual(
            sorted(
                (tuple(item["partition"]), item["multiplicity"])
                for item in character["irreducible_decomposition"][
                    "constituents"
                ]
            ),
            [((1, 1, 1), 1), ((2, 1), 3), ((3,), 2)],
        )

    def test_f1_rank_four_uniform_model(self):
        geometry = ProjectiveGeometry(4, 1)
        quotient_poset = QuotientPoset.enumerate(geometry.matroid)
        self.assertEqual(
            quotient_poset.level_sizes(),
            {0: 1, 1: 15, 2: 36, 3: 15, 4: 1},
        )
        self.assertEqual(quotient_poset.f_vector(), (66, 357, 406))
        homology = homology_summary(quotient_poset, mode="both")
        self.assertEqual(
            homology["matrix"]["reduced_betti_numbers"], {"2": 114}
        )

        character = fixed_chain_character(geometry, quotient_poset)
        self.assertEqual(
            sorted(
                (
                    row["element_order"],
                    row["class_size"],
                    row["fixed_action_points"],
                    row["top_homology_character"],
                )
                for row in character["class_rows"]
            ),
            sorted(
                [
                    (1, 1, 4, 114),
                    (2, 6, 2, 12),
                    (2, 3, 0, 2),
                    (3, 8, 1, 0),
                    (4, 6, 0, 0),
                ]
            ),
        )
        self.assertEqual(
            sorted(
                (item["degree"], item["multiplicity"])
                for item in character["irreducible_decomposition"][
                    "constituents"
                ]
            ),
            sorted([(1, 2), (1, 8), (2, 10), (3, 11), (3, 17)]),
        )
        self.assertEqual(
            sorted(
                (tuple(item["partition"]), item["multiplicity"])
                for item in character["irreducible_decomposition"][
                    "constituents"
                ]
            ),
            [
                ((1, 1, 1, 1), 2),
                ((2, 1, 1), 11),
                ((2, 2), 10),
                ((3, 1), 17),
                ((4,), 8),
            ],
        )

    @unittest.skipUnless(
        os.environ.get("RUN_SLOW") == "1",
        "set RUN_SLOW=1 for the PG(3,2) integration regression",
    )
    def test_pg3_q2_large_regression(self):
        geometry = ProjectiveGeometry(4, 2)
        quotient_poset = QuotientPoset.enumerate(geometry.matroid)
        self.assertEqual(
            quotient_poset.level_sizes(),
            {0: 1, 1: 66, 2: 1382, 3: 66, 4: 1},
        )
        self.assertEqual(quotient_poset.f_vector(), (1514, 28270, 130112))
        result = homology_summary(quotient_poset, mode="shellable-euler")
        self.assertEqual(
            result["shellable_euler"]["reduced_betti_numbers"],
            {"2": 103355},
        )
        character = fixed_chain_character(geometry, quotient_poset)
        self.assertEqual(
            sorted(
                (
                    row["element_order"],
                    row["class_size"],
                    row["fixed_projective_points"],
                    row["top_homology_character"],
                )
                for row in character["class_rows"]
            ),
            sorted(
                [
                    (1, 1, 15, 103355),
                    (2, 105, 7, 971),
                    (2, 210, 3, 867),
                    (3, 112, 0, 275),
                    (3, 1120, 3, 65),
                    (4, 1260, 3, 27),
                    (4, 2520, 1, 7),
                    (5, 1344, 0, 0),
                    (6, 1680, 0, 3),
                    (6, 3360, 1, 5),
                    (7, 2880, 1, 0),
                    (7, 2880, 1, 0),
                    (15, 1344, 0, 0),
                    (15, 1344, 0, 0),
                ]
            ),
        )
        self.assertEqual(
            sorted(
                (item["degree"], item["multiplicity"])
                for item in character["irreducible_decomposition"][
                    "constituents"
                ]
            ),
            sorted(
                [
                (1, 28),
                (7, 66),
                (14, 129),
                (20, 164),
                (21, 111),
                (21, 98),
                (21, 98),
                (28, 164),
                (35, 162),
                (45, 191),
                (45, 191),
                (56, 317),
                (64, 327),
                (70, 360),
                ]
            ),
        )


if __name__ == "__main__":
    unittest.main(verbosity=2)
