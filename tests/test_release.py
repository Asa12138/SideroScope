"""Tests for community division-of-labor projection math, tabular I/O, and SQLite validation."""
from __future__ import annotations

import gzip
import io
import json
import sqlite3
import tempfile
import unittest
from contextlib import redirect_stdout
from pathlib import Path

import numpy as np

from sideroscope.app import main
from sideroscope.catalog import connect
from sideroscope.projection import paired_delta, summarize, summarize_batch
from sideroscope.tabular import project


class ProjectionAndCatalogTests(unittest.TestCase):
    def setUp(self):
        t = tempfile.TemporaryDirectory()
        self.addCleanup(t.cleanup)
        self.tmp = Path(t.name)

    def file(self, name: str, body: str) -> Path:
        p = self.tmp / name
        with (gzip.open(p, "wt", encoding="utf-8") if name.endswith(".gz") else p.open("w", encoding="utf-8")) as f:
            f.write(body)
        return p

    def test_project_matched_and_unknown_bounds(self):
        a = summarize([0.4, 0.4], [[1, 1], [0, 1]], [[1, 1], [1, 0]], unknown_mass=0.2)
        b = summarize([0.4, 0.4], [[1, 1], [1, 0]], [[1, 0], [0, 0]], unknown_mass=0.2)
        d = paired_delta(a, b)
        self.assertEqual(d["n_common"], 1)
        self.assertAlmostEqual(d["D"], 1.0)
        self.assertAlmostEqual(d["Hu"] - d["Hs"], d["D"])
        self.assertAlmostEqual(d["L"], 2 * np.log(2))
        self.assertLess(d["lower"], d["D"])
        self.assertGreater(d["upper"], d["D"])
        self.assertTrue(np.isnan(b["D"][1]))
        empty = summarize([], np.empty((0, 2)), np.empty((0, 2)), unknown_mass=1.0)
        self.assertTrue(np.isnan(paired_delta(a, empty)["D"]))

    def test_ragged_batch_equivalence(self):
        items = [
            ([0.5, 0.5], [[1, 0], [1, 0]], [[1, 1], [0, 1]]),
            ([], np.empty((0, 2)), np.empty((0, 2))),
            ([0.4], [[0.1, 0.1]], [[1, 0.8]]),
        ]
        mass = [0.0, 1.0, 0.6]
        for cases, unknown in [(items, mass), ([items[1]], [1.0])]:
            batch = summarize_batch(cases, unknown=unknown)
            for i, z in enumerate(cases):
                for k, ref in summarize(*z, unknown_mass=unknown[i]).items():
                    np.testing.assert_allclose(batch[k][i], ref, equal_nan=True, atol=1e-12)
        with self.assertRaises(ValueError):
            summarize_batch(items, unknown=[0.0, 0.1])

    def test_no_negative_or_infinite_inputs(self):
        for x in [-1, np.inf, np.nan, 1.001]:
            with self.assertRaises(ValueError):
                summarize([x], [[0]], [[0]])
        with self.assertRaises(ValueError):
            summarize([0.9], [[1]], [[1]], unknown_mass=0.2)

    def test_cli_project_command(self):
        w = self.file("weights.tsv", "species_id\tsystem\tsynthesis\tuptake\na\tA\t1\t1\nb\tA\t0\t1\n")
        a = self.file("x.tsv", "sample_id\tspecies_id\tabundance\nx\ta\t50\nx\tb\t50\ny\ta\t10\ny\tc\t40\nz\tc\t1\n")
        p = self.file("p.tsv", "pair_id\tfirst\tsecond\n1\tx\ty\n2\tx\tz\n")
        out = io.StringIO()
        with redirect_stdout(out):
            self.assertEqual(
                main(["project", "--weights", str(w), "--abundances", str(a), "--pairs", str(p), "--json"]),
                0,
            )
        vals = json.loads(out.getvalue())
        self.assertEqual(vals[0]["D"], 0.5)
        self.assertAlmostEqual(vals[0]["second_matched"], 0.2)
        self.assertIsNone(vals[1]["D"])
        self.assertEqual(vals[1]["n_common"], 0)
        for k in ["a\tA\t0\t1", "c\tB\t1\t0"]:
            t = self.file("bad.tsv", w.read_text(encoding="utf-8") + k + "\n")
            with self.assertRaises(ValueError):
                list(project(a, t))

    def test_reject_non_siderodb_sqlite(self):
        path = self.tmp / "other.sqlite"
        sqlite3.connect(path).close()
        with self.assertRaisesRegex(ValueError, "SideroDB"):
            with connect(path):
                pass


if __name__ == "__main__":
    unittest.main()
