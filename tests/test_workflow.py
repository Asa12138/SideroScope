"""Tests for database setup (`download-db` / `db`), demo workflow, chemical matching, and manifest verification."""
from __future__ import annotations

import gzip
import io
import json
import os
import sqlite3
import tempfile
import unittest
from contextlib import redirect_stderr, redirect_stdout
from pathlib import Path
from unittest.mock import patch

from sideroscope.app import main
from sideroscope.matching import queries
from sideroscope.workflow import sha256, verify


def _build_minimal_siderodb_sqlite(path: Path) -> None:
    """Create a minimal valid SideroDB v2 SQLite database (including unified protein table) for offline unit tests."""
    cx = sqlite3.connect(path)
    cx.executescript(
        """
        PRAGMA application_id = 1396986418;
        PRAGMA user_version = 200;
        CREATE TABLE release (release TEXT, built TEXT);
        INSERT INTO release VALUES ('2.0.0-test', '2026-12-18');

        CREATE TABLE chemical_source (source_id TEXT PRIMARY KEY, source_url TEXT, terms TEXT, sha256 TEXT);
        INSERT INTO chemical_source VALUES ('S4', 'https://example.org/siderite', 'CC BY 4.0', '00');

        CREATE TABLE family (family TEXT PRIMARY KEY, projected INTEGER);
        INSERT INTO family VALUES ('enterobactin', 1), ('yersiniabactin', 1);

        CREATE TABLE compound (
            compound_id TEXT PRIMARY KEY,
            preferred_name TEXT,
            preferred_source TEXT,
            preferred_ligand TEXT,
            preferred_route TEXT,
            molecular_formula TEXT,
            average_mass REAL,
            inchikey TEXT,
            isomeric_smiles TEXT,
            connectivity_id TEXT,
            graph_size INTEGER,
            unspecified_stereo INTEGER,
            n_reports INTEGER,
            n_products INTEGER
        );
        INSERT INTO compound VALUES (
            'SD2-4A7775CDC3624818', 'Enterobactin', 'S4', 'Catecholate', 'NRPS',
            'C30H27N3O15', 669.55, 'SERLGMQXQTDNQT-UHFFFAOYSA-N', 'O=C1...',
            'G-0123456789ABCDEF', 48, 0, 12, 2
        );

        CREATE TABLE entry (
            entry_id TEXT PRIMARY KEY, compound_id TEXT, source_id TEXT, original_id TEXT,
            name TEXT, other_names TEXT, ligand TEXT, route TEXT, report_count_agrees INTEGER
        );
        INSERT INTO entry VALUES (
            'S4-1', 'SD2-4A7775CDC3624818', 'S4', '1',
            'Enterobactin', 'enterochelin', 'Catecholate', 'NRPS', 1
        );

        CREATE TABLE alias (compound_id TEXT, normalized TEXT);
        INSERT INTO alias VALUES ('SD2-4A7775CDC3624818', 'enterobactin'), ('SD2-4A7775CDC3624818', 'enterochelin');

        CREATE TABLE lookup (term TEXT, compound_id TEXT);
        INSERT INTO lookup VALUES ('enterobactin', 'SD2-4A7775CDC3624818'), ('c30h27n3o15', 'SD2-4A7775CDC3624818');

        CREATE TABLE excluded_chemical (exclusion_id TEXT PRIMARY KEY, name TEXT, source_id TEXT);
        CREATE TABLE crosswalk (entry_id TEXT, family TEXT, term TEXT, field TEXT, strength TEXT);
        INSERT INTO crosswalk VALUES ('S4-1', 'enterobactin', 'enterobactin', 'name', 'exact');

        CREATE VIEW family_match AS SELECT DISTINCT family, compound_id FROM crosswalk JOIN entry USING(entry_id);
        CREATE TABLE occurrence_detail (
            compound_id TEXT, report_id TEXT, name TEXT, species_verbatim TEXT,
            species_taxonomic TEXT, taxonomy_id TEXT, citation TEXT, name_equal INTEGER
        );
        CREATE TABLE product_link (
            product_id TEXT PRIMARY KEY, accession TEXT, product_number INTEGER,
            name TEXT, match_type TEXT, compound_id TEXT
        );
        INSERT INTO product_link VALUES ('BGC0002476-1', 'BGC0002476', 1, 'enterobactin', 'exact', 'SD2-4A7775CDC3624818');

        CREATE TABLE protein (
            protein_id TEXT PRIMARY KEY,
            accession TEXT,
            gene_symbol TEXT,
            product TEXT,
            role TEXT,
            sub_role TEXT,
            family TEXT,
            named_family TEXT,
            source_db TEXT,
            source_unit TEXT,
            eco_269 INTEGER,
            aa_length INTEGER,
            screened_retained INTEGER,
            seq_sha256 TEXT UNIQUE,
            sequence TEXT
        );
        """
    )
    seq = "MKKL" * 40
    import hashlib
    sha = hashlib.sha256(seq.encode("ascii")).hexdigest()
    cx.execute(
        "INSERT INTO protein VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)",
        (
            "UP_P0A937", "P0A937", "entC", "Isochorismate synthase EntC",
            "biosynthesis", "core_scaffold", "enterobactin", "enterobactin",
            "MIBiG_5.0", "BGC0002476", 1, len(seq), 1, sha, seq,
        ),
    )
    cx.commit()
    cx.close()


class WorkflowAndDatabaseTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.tmp = Path(tmp.name)
        self.home_dir = self.tmp / "sidero_home"
        self.env_patch = patch.dict(os.environ, {"SIDEROSCOPE_HOME": str(self.home_dir)}, clear=False)
        self.env_patch.start()
        self.addCleanup(self.env_patch.stop)

    def call(self, *args, failure: bool = False) -> str:
        out, err = io.StringIO(), io.StringIO()
        with redirect_stdout(out), redirect_stderr(err):
            if failure:
                with self.assertRaises(SystemExit) as ctx:
                    main([str(a) for a in args])
                self.assertEqual(ctx.exception.code, 2)
                return err.getvalue()
            self.assertEqual(main([str(a) for a in args]), 0, err.getvalue())
        return out.getvalue()

    def test_demo_doctor_and_manifest_tamper_detection(self):
        doc_no_db = json.loads(self.call("doctor", "--no-db", "--json"))
        self.assertIsNone(doc_no_db["database"])
        self.assertEqual(doc_no_db["canonical_compounds"]["families"], 26)

        demo_out = self.tmp / "demo_run"
        info = json.loads(self.call("demo", "--no-db", "-o", demo_out, "--json"))
        self.assertEqual(info["summary"]["genomes"]["genomes"], 3)
        self.assertGreaterEqual(info["summary"]["genomes"]["compounds"], 3)
        self.assertEqual(info["summary"]["pairs"]["eligible"], 1)
        self.assertEqual(json.loads(self.call("verify", demo_out, "--json"))["verified_files"], 20)

        # Refuse to overwrite existing directory
        self.assertIn("already exists", self.call("demo", "--no-db", "-o", demo_out, failure=True))

        # Detect tampering via SHA256SUMS
        (demo_out / "compounds.tsv").write_text("tampered\n", encoding="utf-8")
        self.assertIn("SHA-256 mismatch", self.call("verify", demo_out, failure=True))

    def test_download_db_offline_archive_search_match_and_hybrid_annotation(self):
        raw_db = self.tmp / "source_SideroDB.sqlite"
        _build_minimal_siderodb_sqlite(raw_db)
        gz_db = self.tmp / "SideroDB.sqlite.gz"
        with gzip.open(gz_db, "wb") as gz:
            gz.write(raw_db.read_bytes())

        # Install database via `sideroscope download-db --from-file`
        dl_info = json.loads(self.call("download-db", "--from-file", gz_db, "--json"))
        self.assertEqual(dl_info["release"], "2.0.0-test")
        self.assertEqual(dl_info["compounds"], 1)
        self.assertEqual(dl_info["proteins"], 1)
        self.assertTrue(Path(dl_info["path"]).is_file())

        # `db info` and `doctor` now auto-resolve the configured database without `-d`
        db_info = json.loads(self.call("db", "info", "--json"))
        self.assertEqual(db_info["path"], dl_info["path"])
        doc = json.loads(self.call("doctor", "--json"))
        self.assertEqual(doc["database"]["release"], "2.0.0-test")

        # `db search` and `match` use the configured database automatically
        hits = json.loads(self.call("db", "search", "enterobactin", "--json"))
        self.assertEqual(len(hits), 1)
        self.assertEqual(hits[0]["compound_id"], "SD2-4A7775CDC3624818")

        q_tsv = self.tmp / "queries.tsv"
        q_tsv.write_text("query_id\tquery\nQ1\tenterochelin\nQ2\tSERLGMQXQTDNQT-UHFFFAOYSA-N\n", encoding="utf-8")
        matched = json.loads(self.call("match", q_tsv, "--json"))
        self.assertEqual(len(matched), 2)
        self.assertTrue(all(r["status"] == "unique" for r in matched))

        # Annotate a protein FASTA matching the curated SideroDB protein -> records `siderodb_hybrid_v2` & exact hit
        prot_faa = self.tmp / "query_proteins.faa"
        prot_faa.write_text(">q_entC\n" + ("MKKL" * 40) + "\n", encoding="utf-8")
        ann_out = self.tmp / "hybrid_ann"
        ann_info = json.loads(self.call("annotate", prot_faa, "-o", ann_out, "--json"))
        self.assertEqual(ann_info["summary"]["genomes"]["inference_tiers"], ["siderodb_hybrid_v2"])
        genes_txt = (ann_out / "genes.tsv").read_text(encoding="utf-8")
        self.assertIn("UP_P0A937", genes_txt)

    def test_reject_malformed_query_tables_and_manifest_escape(self):
        for body in (
            "query_id\tquery\n",
            "query\tquery\nA\tB\n",
            "query_id\tquery\nA\tx\nA\ty\n",
            "query_id\tquery\tkind\nA\tX\tinchikey\n",
            "query_id\tquery\tsource\nA\tx\tS9\n",
        ):
            p = self.tmp / "bad.tsv"
            p.write_text(body, encoding="utf-8")
            with self.subTest(body=body), self.assertRaises(ValueError):
                list(queries(p))

        run_dir = self.tmp / "run"
        run_dir.mkdir()
        outside = self.tmp / "outside"
        outside.write_text("test", encoding="utf-8")
        (run_dir / "link").symlink_to(outside)
        for name in ("link", "../outside", str(outside), "inputs/../../outside"):
            (run_dir / "SHA256SUMS").write_text(f"{sha256(outside)}  {name}\n", encoding="utf-8")
            with self.subTest(name=name), self.assertRaises(ValueError):
                verify(run_dir)


if __name__ == "__main__":
    unittest.main()
