"""Black-box CLI tests with synthetic survey layouts and exact enumeration."""

from fractions import Fraction
from itertools import combinations
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest


CLI = Path(__file__).with_name("quadrat_lens.py").resolve()
TAXA = ["A", "B", "C", "D"]
CLUMPED = [[4, 0, 0, 0], [0, 4, 0, 0], [0, 0, 4, 0], [0, 0, 0, 4]]
MIXED = [[1, 1, 1, 1] for _ in range(4)]


def layouts(*named_plots, taxa=TAXA):
    return {"taxa": taxa, "sites": [{"name": name, "plots": plots} for name, plots in named_plots]}


def run_cli(document, plots, individuals):
    with tempfile.TemporaryDirectory() as directory:
        source = Path(directory) / "layouts.json"
        source.write_text(document if isinstance(document, str) else json.dumps(document), encoding="utf-8")
        return subprocess.run(
            [sys.executable, str(CLI), str(source), "--plots", str(plots), "--individuals", str(individuals)],
            cwd=directory,
            capture_output=True,
            encoding="utf-8",
            timeout=15,
            check=False,
        )


def enumerated_expectations(plots, nplots, nindividuals):
    """Average observed richness over explicit tiny samples, no binomial formula."""
    plot_presence = [frozenset(i for i, count in enumerate(plot) if count) for plot in plots]
    individual_tags = [i for plot in plots for i, count in enumerate(plot) for _ in range(count)]
    quadrat = [len(frozenset().union(*picked)) for picked in combinations(plot_presence, nplots)]
    individual = [len(set(picked)) for picked in combinations(individual_tags, nindividuals)]
    return Fraction(sum(quadrat), len(quadrat)), Fraction(sum(individual), len(individual))


class QuadratLensTests(unittest.TestCase):
    def audit(self, document, plots, individuals):
        result = run_cli(document, plots, individuals)
        self.assertEqual(result.returncode, 0, result.stderr)
        report = json.loads(result.stdout)
        self.assertEqual(type(report["plots"]), int)
        self.assertEqual(type(report["individuals"]), int)
        self.assertEqual((report["plots"], report["individuals"]), (plots, individuals))
        self.assertEqual([row["name"] for row in report["sites"]], [site["name"] for site in document["sites"]])
        return report["sites"]

    def assert_exact(self, result, quadrat, individual):
        self.assertIsInstance(result["quadrat_richness"], str)
        self.assertIsInstance(result["individual_richness"], str)
        self.assertEqual(result["quadrat_richness"], str(quadrat))
        self.assertEqual(result["individual_richness"], str(individual))

    def assert_rejected(self, document, plots=1, individuals=1):
        result = run_cli(document, plots, individuals)
        self.assertEqual(result.returncode, 2, result.stderr)
        self.assertEqual(result.stdout.strip(), "")
        self.assertTrue(result.stderr.strip())
        self.assertNotIn("Traceback (most recent call last)", result.stderr)

    def test_clumped_and_mixed_have_same_individual_but_different_quadrat_richness(self):
        document = layouts(("mixed", MIXED), ("clumped", CLUMPED))
        mixed, clumped = self.audit(document, plots=2, individuals=4)
        for result in (mixed, clumped):
            self.assertEqual(result["surveyed_plots"], 4)
            self.assertEqual(result["empty_plots"], 0)
            self.assertEqual(result["total_individuals"], 16)
        self.assert_exact(mixed, 4, Fraction(265, 91))
        self.assert_exact(clumped, 2, Fraction(265, 91))
        self.assert_exact(mixed, *enumerated_expectations(MIXED, 2, 4))
        self.assert_exact(clumped, *enumerated_expectations(CLUMPED, 2, 4))

    def test_asymmetric_layout_matches_enumeration_at_partial_and_full_effort(self):
        plots = [[0, 2, 1], [0, 0, 0], [3, 0, 1]]
        document = layouts(("asymmetric", plots), taxa=["A", "B", "C"])
        for q, n in [(0, 0), (0, 2), (1, 0), (1, 1), (2, 3), (3, 7)]:
            with self.subTest(plots=q, individuals=n):
                [site] = self.audit(document, q, n)
                self.assertEqual(site["surveyed_plots"], 3)
                self.assertEqual(site["empty_plots"], 1)
                self.assertEqual(site["total_individuals"], 7)
                self.assert_exact(site, *enumerated_expectations(plots, q, n))

    def test_all_surveyed_empty_is_valid_at_zero_individual_effort(self):
        rows = [[0, 0], [0, 0]]
        document = layouts(("empty", rows), taxa=["A", "B"])
        for q in (0, 1, 2):
            with self.subTest(plots=q):
                [site] = self.audit(document, q, 0)
                self.assertEqual((site["surveyed_plots"], site["empty_plots"], site["total_individuals"]), (2, 2, 0))
                self.assert_exact(site, 0, 0)
        self.assert_rejected(document, 2, 1)

    def test_effort_must_be_nonnegative_integer_within_each_site(self):
        document = layouts(("large", [[2, 3], [4, 0]]), ("small", [[1, 1]]), taxa=["A", "B"])
        for q, n in [(2, 1), (1, 3), (-1, 0), (0, -1), ("1.5", 0), (0, "one")]:
            with self.subTest(plots=q, individuals=n):
                self.assert_rejected(document, q, n)

    def test_rejects_malformed_json_schemas_and_counts(self):
        for bad in (
            '{"sites":',
            [],
            {"taxa": ["A", "B"]},
            {"taxa": ["A", "B"], "sites": {}},
            {"taxa": ["A", "B"], "sites": [{"plots": [[1, 1]]}]},
            {"taxa": ["A", "B"], "sites": [{"name": "bad"}]},
            layouts(("width", [[1]]), taxa=["A", "B"]),
            layouts(("width", [[1, 2, 3]]), taxa=["A", "B"]),
            layouts(("not-a-row", ["10"]), taxa=["A", "B"]),
            layouts(("negative", [[-1, 2]]), taxa=["A", "B"]),
            layouts(("float", [[1.0, 2]]), taxa=["A", "B"]),
            layouts(("boolean", [[True, 2]]), taxa=["A", "B"]),
            layouts(("string", [["1", 2]]), taxa=["A", "B"]),
            layouts(("ambiguous-taxa", [[1, 1]]), taxa=["A", "A"]),
        ):
            with self.subTest(document=bad):
                self.assert_rejected(bad)


if __name__ == "__main__":
    unittest.main()
