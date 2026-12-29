"""Regression checks for the record, including deliberately damaged copies.

Run with python3 -B -m unittest discover -s research/tests. Every edit in a
test is confined to a temporary copy. These checks cover bookkeeping, not
mathematical proof.
"""

import csv
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import tomllib
import unittest

ROOT = Path(__file__).resolve().parents[1]


class RecordTest(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name) / "research"
        shutil.copytree(ROOT, self.root)

    def check(self, *args, error=None):
        p = subprocess.run([sys.executable, "-B", "check.py", *args], cwd=self.root,
                           text=True, capture_output=True)
        if error is None:
            self.assertEqual(p.returncode, 0, p.stderr)
            self.assertIn("23 snapshot files", p.stdout)
        else:
            self.assertNotEqual(p.returncode, 0)
            self.assertIn(error, p.stderr)

    def replace(self, name, old, new):
        path = self.root / name
        before = path.read_text()
        self.assertIn(old, before)
        path.write_text(before.replace(old, new, 1))

    def test_roundtrip(self):
        self.check()
        self.check("--write")
        self.check()
        for file in ("dag.md", "glossary.md", "figures.html"):
            self.assertEqual((self.root / file).read_bytes(), (ROOT / file).read_bytes())

    def test_unknown_dependency(self):
        self.replace("db/results.toml", 'uses = ["B1"]', 'uses = ["Q404"]')
        self.check(error="unknown dependency")

    def test_cycle(self):
        self.replace("db/results.toml", 'uses = ["B1"]', 'uses = ["U1"]')
        self.check(error="cycle")

    def test_diagnostic_cannot_prove_claim(self):
        self.replace("db/results.toml", 'uses = ["B1"]', 'uses = ["I1"]')
        self.check(error="diagnostic")

    def test_missing_symbol(self):
        self.replace("db/notation.toml", "[airy]", "[missing]")
        self.check(error="unknown symbol")

    def test_missing_source(self):
        self.replace("db/sources.toml", "[TW]", "[missing]")
        self.check(error="unknown input")

    def test_unreviewed(self):
        self.replace("db/results.toml", 'status = "proposed"', 'status = "reviewed"')
        self.check(error="review report")

    def test_self_review_link(self):
        self.replace("db/results.toml", 'status = "proposed"',
                     'status = "reviewed"\nreview = "proofs/airy.md"')
        self.check(error="review report")

    def test_truncated_proof(self):
        self.replace("proofs/replicas.md", "**⟨1⟩QED.**", "")
        self.check(error="missing proof marker")

    def test_embedded_plot_drift(self):
        self.replace("figures.html", "0.567023446,", "0.567123446,")
        self.check(error="stale figures.html")

    def test_broken_anchor(self):
        self.replace("README.md", "#the-square-torus-test", "#not-a-section")
        self.check(error="missing anchor")

    def test_document_drift(self):
        self.replace("db/results.toml", "One-particle energies", "Changed scope")
        self.check(error="stale dag.md")

    def test_frozen_bytes(self):
        self.replace("2026-12-29/edge.py", "One set of curves", "Two sets of curves")
        self.check("--write", error="edge.py")

    def test_frozen_zip(self):
        (self.root / "2026-12-29/universality-reproduction.zip").write_bytes(b"invalid")
        self.check(error="ZIP")

    def test_scope_and_values(self):
        results = tomllib.loads((self.root / "db/results.toml").read_text())
        self.assertIn("moments", results["S1"]["inputs"])
        self.assertEqual(results["S1"]["uses"], [])
        self.assertIn("T0", results["T1"]["uses"])
        record = self.root / "2026-12-29"
        with (record / "edge-poles.csv").open() as stream:
            poles = list(csv.DictReader(stream))
        self.assertEqual([sum(int(p["E"]) == E for p in poles) for E in [-2, 0, 2]], [3, 4, 5])
        self.assertLess(max(float(p["absolute_difference"]) for p in poles), 6e-12)
        with (record / "equal.csv").open() as stream:
            largest = list(csv.DictReader(stream))[-1]
        self.assertEqual(int(largest["N"]), 294912)
        self.assertAlmostEqual(float(largest["R20"]), .5772128728347, places=12)
        with (record / "fits-equal.csv").open() as stream:
            fit = next(r for r in csv.DictReader(stream) if
                       (r["degree"], r["window"], r["exponent"]) == ("3", "6", "0.25"))
        self.assertAlmostEqual(float(fit["R20"]), .56702428365, places=10)
