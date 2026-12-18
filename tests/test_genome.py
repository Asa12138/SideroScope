"""Tests for biological parsing, gene/cluster/compound annotation, FASTA/GFF3 tracks, and community coupling."""
from __future__ import annotations

import gzip
import io
import json
import shutil
import tempfile
import unittest
from contextlib import redirect_stderr, redirect_stdout
from pathlib import Path

from sideroscope.app import main
from sideroscope.genome import annotate_single_genome, collect_genome_inputs
from sideroscope.io_parsers import load_genome_input, reverse_complement, translate_table11
from sideroscope.schema import InputStatus
from sideroscope.workflow import verify

REPO_ROOT = Path(__file__).resolve().parents[1]
EXAMPLES_DIR = REPO_ROOT / "examples"


class GenomeAndCompoundTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.tmp = Path(tmp.name)

    def cli(self, *args, expect_error: bool = False) -> str:
        out, err = io.StringIO(), io.StringIO()
        with redirect_stdout(out), redirect_stderr(err):
            if expect_error:
                with self.assertRaises(SystemExit) as ctx:
                    main([str(a) for a in args])
                self.assertEqual(ctx.exception.code, 2)
                return err.getvalue()
            rc = main([str(a) for a in args])
            self.assertEqual(rc, 0, err.getvalue())
        return out.getvalue()

    def test_genbank_to_genes_clusters_and_enterobactin_compound(self):
        self.assertEqual(translate_table11("GTGAAAAAGCTGTAA", cds_first_met=True), "MKKL")
        self.assertEqual(reverse_complement("ATGC"), "GCAT")

        gbk = EXAMPLES_DIR / "genomes/ecoli_enterobactin_locus.gbk"
        res = annotate_single_genome("ecoli_test", gbk)
        self.assertEqual(res["qc"]["status"], InputStatus.POSITIVE_DETECTED.value)
        self.assertEqual(res["qc"]["inference_tier"], "standalone_numpy_v2")
        self.assertTrue(res["qc"]["fur_box_scored"])
        self.assertGreaterEqual(res["qc"]["n_siderophore_genes"], 6)
        self.assertGreaterEqual(res["qc"]["n_clusters"], 1)
        self.assertGreaterEqual(res["qc"]["n_compounds"], 1)

        roles = {g["gene_name"]: g["predicted_role"] for g in res["genes"]}
        self.assertEqual(roles["btuB"], "confounder_non_siderophore")
        self.assertEqual(roles["fepA"], "specific_uptake")
        self.assertEqual(roles["fes"], "modification")
        self.assertEqual(roles["entS"], "export")
        self.assertEqual(roles["entC"], "biosynthesis")

        ent_cmp = next((c for c in res["compounds"] if c["family"] == "enterobactin"), None)
        self.assertIsNotNone(ent_cmp)
        self.assertEqual(ent_cmp["compound_id"], "SD2-4A7775CDC3624818")
        self.assertEqual(ent_cmp["compound_name"], "Enterobactin")
        self.assertEqual(ent_cmp["molecular_formula"], "C30H27N3O15")
        self.assertEqual(ent_cmp["biological_activity"], "biosynthesis_and_uptake")

    def test_fragmented_mag_builtin_orf_caller_and_m3_calibration(self):
        fna = EXAMPLES_DIR / "genomes/fragmented_yersiniabactin_mag.fna"
        gz_fna = self.tmp / "mag.fna.gz"
        with gzip.open(gz_fna, "wb") as fh:
            fh.write(fna.read_bytes())
        res = annotate_single_genome("frag_mag", gz_fna, orf_caller="builtin")
        self.assertEqual(res["qc"]["status"], InputStatus.POSITIVE_DETECTED.value)
        self.assertEqual(res["qc"]["n_contigs"], 2)
        self.assertLess(res["qc"]["n50_bp"], 10_000)

        ybt = next((r for r in res["systems"] if r["family"] == "yersiniabactin"), None)
        self.assertIsNotNone(ybt)
        self.assertIn(ybt["corrected_role"], ("uptake_supported_biosynthesis_unknown", "insufficient_evidence"))

        ybt_cmp = next((c for c in res["compounds"] if c["family"] == "yersiniabactin"), None)
        self.assertIsNotNone(ybt_cmp)
        self.assertEqual(ybt_cmp["compound_id"], "SD2-5D4C1D930C32B550")
        self.assertEqual(ybt_cmp["compound_name"], "Yersiniabactin")

    def test_protein_with_gff_and_standalone_protein_without_gff(self):
        faa = EXAMPLES_DIR / "genomes/commensal_xenosiderophore.faa"
        gff = EXAMPLES_DIR / "genomes/commensal_xenosiderophore.gff"
        res_paired = annotate_single_genome("commensal_paired", faa, gff_path=gff)
        self.assertTrue(res_paired["qc"]["has_genomic_context"])
        by_gene = {g["gene_name"]: g for g in res_paired["genes"]}
        self.assertEqual(by_gene["chuA"]["predicted_role"], "confounder_non_siderophore")
        self.assertEqual(by_gene["xusA"]["predicted_role"], "specific_uptake")
        self.assertEqual(by_gene["fhuA"]["predicted_role"], "specific_uptake")
        cmp_names = {c["compound_name"] for c in res_paired["compounds"]}
        self.assertIn("Enterobactin", cmp_names)
        self.assertIn("Ferrichrome", cmp_names)

        # Standalone .faa copied without sibling .gff must still annotate genes and compounds cleanly
        isolated_faa = self.tmp / "isolated_proteome.faa"
        shutil.copyfile(faa, isolated_faa)
        res_iso = annotate_single_genome("isolated_proteome", isolated_faa)
        self.assertFalse(res_iso["qc"]["has_genomic_context"])
        self.assertEqual(res_iso["qc"]["notes"], "protein_only_no_genomic_context")
        self.assertGreaterEqual(res_iso["qc"]["n_siderophore_genes"], 2)
        self.assertGreaterEqual(res_iso["qc"]["n_compounds"], 1)
        self.assertTrue(all("no_genomic_coordinates" in cl["uncertainty_flags"] for cl in res_iso["clusters"]))

    def test_batch_cli_outputs_fasta_gff3_congeners_and_community_projection(self):
        specs = collect_genome_inputs([EXAMPLES_DIR / "genomes"])
        self.assertEqual(
            [s["genome_id"] for s in specs],
            [
                "commensal_xenosiderophore",
                "ecoli_enterobactin_locus",
                "fragmented_yersiniabactin_mag",
            ],
        )

        ann_dir = self.tmp / "annotated_genomes"
        info_ann = json.loads(
            self.cli("annotate", EXAMPLES_DIR / "genomes", "--no-db", "--all-congeners", "-o", ann_dir, "--json")
        )
        self.assertEqual(info_ann["summary"]["genomes"]["genomes"], 3)
        self.assertGreater(info_ann["summary"]["genomes"]["compounds"], 3)
        for fname in (
            "qc.tsv",
            "genes.tsv",
            "clusters.tsv",
            "compounds.tsv",
            "systems.tsv",
            "weights.tsv",
            "siderophore_genes.faa",
            "siderophore_genes.gff3",
            "report.html",
            "run.json",
            "SHA256SUMS",
        ):
            self.assertTrue((ann_dir / fname).is_file(), fname)
        faa_txt = (ann_dir / "siderophore_genes.faa").read_text(encoding="utf-8")
        gff_txt = (ann_dir / "siderophore_genes.gff3").read_text(encoding="utf-8")
        self.assertIn("role=biosynthesis", faa_txt)
        self.assertIn("biosynthetic_gene_cluster", gff_txt)
        self.assertIn("compound=Enterobactin", gff_txt)
        self.assertEqual(verify(ann_dir)["verified_files"], 10)

        # End-to-end genome annotation + paired community ΔD
        e2e_dir = self.tmp / "e2e_pipeline"
        info_e2e = json.loads(
            self.cli(
                "annotate",
                EXAMPLES_DIR / "genomes",
                "--no-db",
                "--abundances",
                EXAMPLES_DIR / "community/abundances.tsv",
                "--pairs",
                EXAMPLES_DIR / "community/pairs.tsv",
                "-o",
                e2e_dir,
                "--json",
            )
        )
        self.assertEqual(info_e2e["summary"]["pairs"]["eligible"], 1)
        self.assertLess(info_e2e["summary"]["pairs"]["mean_D"], -0.30)
        html = (e2e_dir / "report.html").read_text(encoding="utf-8")
        self.assertIn('id="compounds"', html)
        self.assertIn('id="community"', html)
        self.assertEqual(verify(e2e_dir)["verified_files"], 13)

    def test_corrupt_and_missing_profile_inputs_fail_safely(self):
        bad = self.tmp / "corrupt.fna"
        bad.write_text(">c1\nACGT$$$BAD\n", encoding="utf-8")
        st, genes = load_genome_input("bad", bad)
        self.assertEqual(st.status, InputStatus.CORRUPT_INPUT)
        self.assertEqual(genes, [])

        gbk = EXAMPLES_DIR / "genomes/ecoli_enterobactin_locus.gbk"
        err_prof = self.cli("annotate", gbk, "--no-db", "--genome-mode", "profile", "-o", self.tmp / "no_prof", expect_error=True)
        self.assertIn("--hmm-tbl", err_prof)
        self.assertFalse((self.tmp / "no_prof").exists())


if __name__ == "__main__":
    unittest.main()
