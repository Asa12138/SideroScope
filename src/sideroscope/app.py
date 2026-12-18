"""Command-line interface for SideroScope biological annotation, database setup, and community projection."""
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
import sqlite3
import sys

from . import __version__
from .db import (
    DEFAULT_DB_URL,
    default_db_dir,
    download_database,
    inspect_database,
    resolve_database,
    set_database_path,
)
from .workflow import clean, doctor, run_annotation_workflow, verify, write_table


def show(rows, as_json: bool, output: Path | None = None) -> None:
    if not rows and not as_json:
        print("No matching records", file=sys.stderr)
        return
    if output and output.exists():
        raise ValueError(f"{output} already exists. Choose another output file")
    stream = output.open("x", encoding="utf-8", newline="") if output else sys.stdout
    try:
        if as_json:
            print(json.dumps(rows, ensure_ascii=False, indent=2, allow_nan=False), file=stream)
        else:
            write_table(stream, rows)
    finally:
        if output:
            stream.close()


def _add_db_download_args(cmd: argparse.ArgumentParser) -> None:
    cmd.add_argument(
        "-d", "--dir", type=Path, default=None, metavar="DIR",
        help=f"Target database directory (default: {default_db_dir()})",
    )
    cmd.add_argument(
        "--url", default=None,
        help=f"Download URL for SideroDB.sqlite.gz (default: {DEFAULT_DB_URL})",
    )
    cmd.add_argument(
        "--from-file", type=Path, default=None, metavar="PATH",
        help="Install offline from a local SideroDB.sqlite[.gz] file or directory",
    )
    cmd.add_argument("--sha256", default=None, help="Expected SHA-256 digest of the archive")
    cmd.add_argument(
        "--build-diamond", action="store_true",
        help="Also build SideroDB.dmnd index when 'diamond' is installed on PATH",
    )
    cmd.add_argument("--force", action="store_true", help="Overwrite an existing database in target directory")
    cmd.add_argument("--json", action="store_true", help="Emit JSON output")


def _add_biological_options(cmd: argparse.ArgumentParser) -> None:
    cmd.add_argument("--gff", type=Path, help="GFF3 or RefSeq feature_table.txt paired with a single .faa input")
    cmd.add_argument("--fna", type=Path, help="Nucleotide FASTA paired with .faa + --gff (enables Fur-box scan)")
    cmd.add_argument("--genome-id", help="Explicit genome/organism identifier for a single input file")
    cmd.add_argument("--completeness", type=float, help="Override estimated genome completeness in (0, 1]")
    cmd.add_argument(
        "-d", "--db", "--database", dest="db", type=Path, default=None, metavar="PATH",
        help="Path to SideroDB.sqlite or its directory (auto-detects configured DB by default)",
    )
    cmd.add_argument(
        "--no-db", action="store_true",
        help="Skip external SQLite lookup and use only bundled recognizer + canonical 26-family index",
    )
    cmd.add_argument(
        "--all-congeners", action="store_true",
        help="Include all curated SideroDB structural congeners per detected family in compounds.tsv",
    )
    cmd.add_argument(
        "--orf-caller", choices=("auto", "builtin", "prodigal"), default="auto",
        help="ORF prediction backend for raw nucleotide FASTA inputs (default: auto)",
    )
    cmd.add_argument(
        "--genome-mode", choices=("auto", "standalone", "profile"), default="auto",
        help="Recognition mode: standalone/SideroDB hybrid (default) or profile (--hmm-tbl)",
    )
    cmd.add_argument("--hmm-tbl", type=Path, help="Optional precomputed HMMER3 --tblout profile hits")
    cmd.add_argument(
        "--min-confidence", type=float, default=0.45,
        help="Minimum active-role posterior confidence threshold (default: 0.45)",
    )
    cmd.add_argument(
        "--active-only", action="store_true",
        help="Write only active siderophore genes (exclude background/confounders) in genes.tsv",
    )


def parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="sideroscope",
        description=(
            "Annotate siderophore genes, biosynthetic/uptake gene clusters, and candidate chemical compounds "
            "from microbial genomes, MAGs, contigs, and protein sequences."
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""Typical workflow
  1. Download or configure SideroDB reference database:
     sideroscope download-db
     sideroscope doctor

  2. Annotate genomes, MAGs, contigs, or proteins -> genes, clusters & compounds:
     sideroscope annotate genome.gbk -o out_genome
     sideroscope annotate mag_contigs.fna.gz -o out_mag
     sideroscope annotate proteins.faa -o out_proteome
     sideroscope annotate proteins.faa --gff annotations.gff3 -o out_paired
     sideroscope annotate genomes_dir/ -o out_batch

  3. Optional community division-of-labor projection & database queries:
     sideroscope project --abundances abundances.tsv --weights out_batch/weights.tsv -o samples.tsv
     sideroscope db search ferrioxamine --limit 5
     sideroscope match queries.tsv -o matches.tsv""",
    )
    p.add_argument("--version", action="version", version=f"sideroscope {__version__}")
    commands = p.add_subparsers(dest="command", required=True, metavar="COMMAND")

    # 1. Primary biological annotation command
    ann = commands.add_parser(
        "annotate",
        help="Annotate genomes, MAGs, contigs, or proteins into siderophore genes, clusters, and compounds",
        description=(
            "Accepts one or more GenBank (.gbk/.gbff), nucleotide FASTA (.fna/.fa/.fasta), or protein FASTA (.faa/.pep) "
            "files or directories (.gz supported). Writes qc.tsv, genes.tsv, clusters.tsv, compounds.tsv, systems.tsv, "
            "weights.tsv, siderophore_genes.faa, siderophore_genes.gff3, report.html, and SHA256SUMS."
        ),
    )
    ann.add_argument(
        "genomes", nargs="+", type=Path, metavar="INPUT",
        help="Biological input file(s) (.gbk/.gbff/.fna/.fa/.fasta/.faa/.pep[.gz]) or directory",
    )
    _add_biological_options(ann)
    ann.add_argument("--abundances", type=Path, help="Optional community abundance table (sample_id, species_id, abundance)")
    ann.add_argument("--pairs", type=Path, help="Optional paired sample comparison table (pair_id, first, second)")
    ann.add_argument("--min-score", default=0.08, type=float, help="Minimum role weight for community projection (default: 0.08)")
    ann.add_argument("--min-contribution", default=1e-5, type=float, help="Minimum role contribution per sample (default: 1e-5)")
    ann.add_argument("-o", "--output", required=True, type=Path, metavar="DIR", help="New output directory")
    ann.add_argument("--title", help="Custom report title")
    ann.add_argument("--json", action="store_true", help="Emit run summary as JSON")

    # 2. Dedicated database download shortcut
    dl = commands.add_parser(
        "download-db",
        help="Download, verify, and configure the SideroDB reference database",
        description="Downloads SideroDB.sqlite.gz (or imports --from-file), verifies SQLite integrity, and registers the path.",
    )
    _add_db_download_args(dl)

    # 3. Full database management subcommand group (`db download|set|info|search`)
    db_cmd = commands.add_parser("db", help="Manage or search the SideroDB reference database (download, set, info, search)")
    db_sub = db_cmd.add_subparsers(dest="db_action", required=True, metavar="ACTION")

    db_dl = db_sub.add_parser("download", help="Download or import SideroDB.sqlite")
    _add_db_download_args(db_dl)

    db_set = db_sub.add_parser("set", help="Register an existing local SideroDB.sqlite path without copying")
    db_set.add_argument("path", type=Path, help="Existing SideroDB.sqlite file or directory containing it")
    db_set.add_argument("--json", action="store_true", help="Emit JSON output")

    db_info = db_sub.add_parser("info", help="Show active SideroDB database path, version, and table counts")
    db_info.add_argument("-d", "--db", type=Path, default=None, help="Inspect a specific SideroDB.sqlite path")
    db_info.add_argument("--json", action="store_true", help="Emit JSON output")

    db_search = db_sub.add_parser("search", help="Search compounds and siderophore families in SideroDB")
    db_search.add_argument("query", nargs="?", default="", help="Name, word, compound ID (SD2-...), family, formula, or InChIKey")
    db_search.add_argument("-d", "--db", type=Path, default=None, help="SideroDB.sqlite path (default: configured database)")
    db_search.add_argument("--source", choices=("S4", "S23", "SD"), help="Filter by upstream source")
    db_search.add_argument("--family", help="Filter by canonical siderophore family")
    db_search.add_argument("--exact", action="store_true", help="Require exact normalized index term match")
    db_search.add_argument("--limit", type=int, default=25, help="Maximum rows (1..5000, default: 25)")
    sel = db_search.add_mutually_exclusive_group()
    sel.add_argument("--families", action="store_true", help="List all 26 canonical siderophore families")
    sel.add_argument("--details", metavar="SD2-ID", help="Show full compound evidence record as JSON")
    sel.add_argument("--sources", action="store_true", help="List upstream chemical sources and licensing terms")
    db_search.add_argument("-o", "--output", type=Path, metavar="FILE", help="Write results to a new file (default: stdout)")
    db_search.add_argument("--json", action="store_true", help="Emit JSON output")

    # 4. Batch chemical table matching
    m = commands.add_parser(
        "match",
        help="Match a table of compound names, InChIKeys, or IDs against SideroDB",
        description="Input TSV/CSV columns: query_id, query, and optional kind (auto, name, compound_id, inchikey, entry_id, source_key, connectivity) and source (S4, S23, SD).",
    )
    m.add_argument("compounds", type=Path, help="Query TSV or CSV file (.gz supported)")
    m.add_argument("-d", "--db", "--database", dest="db", type=Path, default=None, help="SideroDB.sqlite path (default: configured database)")
    m.add_argument("-o", "--output", type=Path, metavar="FILE", help="Write TSV/JSON to a new file (default: stdout)")
    m.add_argument("--json", action="store_true", help="Emit JSON output")

    # 5. Community division-of-labor projection
    proj = commands.add_parser(
        "project",
        help="Project species siderophore weights across community abundance tables (D = Hu - Hs)",
    )
    proj.add_argument("--abundances", required=True, type=Path, help="TSV[.gz] with sample_id, species_id, abundance")
    proj.add_argument("--weights", required=True, type=Path, help="TSV[.gz] with species_id, system, synthesis, uptake (e.g. weights.tsv)")
    proj.add_argument("--pairs", type=Path, help="Optional TSV[.gz] with pair_id, first, second")
    proj.add_argument("--min-score", default=0.08, type=float, help="Minimum role weight threshold (default: 0.08)")
    proj.add_argument("--min-contribution", default=1e-5, type=float, help="Minimum role contribution threshold (default: 1e-5)")
    proj.add_argument("-o", "--output", type=Path, metavar="FILE", help="Write output to a new file (default: stdout)")
    proj.add_argument("--json", action="store_true", help="Emit JSON output")

    # 6. Built-in biological demo, doctor, and output verifier
    demo = commands.add_parser("demo", help="Run an end-to-end test annotation on bundled example genomes")
    demo.add_argument("-o", "--output", required=True, type=Path, metavar="DIR", help="New output directory")
    demo.add_argument("-d", "--db", "--database", dest="db", type=Path, default=None, help="Optional SideroDB.sqlite path")
    demo.add_argument("--no-db", action="store_true", help="Ignore configured external database during demo")
    demo.add_argument("--title", help="Custom report title")
    demo.add_argument("--json", action="store_true", help="Emit JSON summary")

    check = commands.add_parser("doctor", help="Check Python, NumPy, bundled models, SideroDB status, and external tools")
    check.add_argument("-d", "--db", "--database", dest="db", type=Path, default=None, help="Optional SideroDB.sqlite path to check")
    check.add_argument("--no-db", action="store_true", help="Skip external database check")
    check.add_argument("--json", action="store_true", help="Emit JSON output")

    confirm = commands.add_parser("verify", help="Verify all files in an output directory against SHA256SUMS")
    confirm.add_argument("directory", type=Path, help="SideroScope output directory")
    confirm.add_argument("--json", action="store_true", help="Emit JSON output")

    return p


def _browse_db(args: argparse.Namespace):
    from .catalog import connect, details, search
    db_path = resolve_database(args.db, require=True)
    assert db_path is not None
    with connect(db_path) as db:
        if args.families or args.sources or args.details:
            if args.query or args.family or args.source or args.exact:
                raise ValueError("Select either a summary/detail flag (--families/--sources/--details) or a search query")
        if args.families:
            return [dict(r) for r in db.execute("SELECT * FROM family ORDER BY family")]
        if args.sources:
            return [dict(r) for r in db.execute("SELECT * FROM chemical_source ORDER BY source_id")]
        if args.details:
            args.json = True
            return details(db, args.details)
        return search(db, args.query, source=args.source, family=args.family, exact=args.exact, limit=args.limit)


def _format_db_summary(info: dict) -> str:
    lines = [
        f"SideroDB {info['release']} (built {info['built']})",
        f"Path: {info['path']} ({info['bytes'] / (1 << 20):.1f} MB)",
        f"Records: {info['compounds']:,} compounds · {info['families']} families"
        + (f" · {info['proteins']:,} proteins ({info['screened_proteins']:,} screened)" if info["proteins"] else "")
        + (f" · {info['bgc_loci']:,} BGC loci" if info["bgc_loci"] else ""),
        f"SHA-256: {info['sha256']}",
    ]
    if info.get("diamond_index"):
        lines.append(f"DIAMOND index: {info['diamond_index']}")
    if info.get("config_file"):
        lines.append(f"Saved config: {info['config_file']}")
    return "\n".join(lines)


def main(argv: list[str] | None = None) -> int:
    argv = sys.argv[1:] if argv is None else list(argv)
    p = parser()
    try:
        args = p.parse_args(argv)

        if args.command == "download-db" or (args.command == "db" and args.db_action == "download"):
            info = download_database(
                args.dir,
                url=args.url,
                from_file=args.from_file,
                expected_sha256=args.sha256,
                force=args.force,
                build_diamond=args.build_diamond,
                quiet=args.json,
            )
            if args.json:
                show(info, True)
            else:
                print(_format_db_summary(info))
            return 0

        if args.command == "db":
            if args.db_action == "set":
                info = set_database_path(args.path)
                if args.json:
                    show(info, True)
                else:
                    print(_format_db_summary(info))
                return 0
            if args.db_action == "info":
                db_path = resolve_database(args.db, require=True)
                assert db_path is not None
                info = inspect_database(db_path)
                if args.json:
                    show(info, True)
                else:
                    print(_format_db_summary(info))
                return 0
            if args.db_action == "search":
                rows = _browse_db(args)
                show(rows, args.json, args.output)
                return 0

        if args.command == "doctor":
            info = doctor(args.db, no_db=args.no_db)
            if args.json:
                show(info, True)
            else:
                msg = (
                    f"SideroScope {__version__} · Python {info['python']} · NumPy {info['numpy']}\n"
                    f"Bundled recognizer: {info['genome_model']['tier']} · "
                    f"Canonical families: {info['canonical_compounds']['families']} · "
                    f"Demo files verified: {info['demo']['verified_files']}"
                )
                if info["database"]:
                    d = info["database"]
                    prot_note = f", {d['proteins']:,} proteins" if d["proteins"] else ""
                    msg += f"\nSideroDB: v{d['release']} at {d['path']} ({d['compounds']:,} compounds{prot_note})"
                else:
                    msg += "\nSideroDB: not configured (run 'sideroscope download-db' for full 1,212-compound & 22,225-protein database)"
                tools = [k for k, v in info["external_tools"].items() if v]
                msg += f"\nOptional external tools on PATH: {', '.join(tools) if tools else 'none (using built-in engines)'}"
                print(msg)
            return 0

        if args.command == "verify":
            info = verify(args.directory)
            if args.json:
                show(info, True)
            else:
                print(f"Verified {info['verified_files']} files in {args.directory}")
            return 0

        if args.command in ("annotate", "demo"):
            if args.command == "demo":
                info = run_annotation_workflow(
                    args.output,
                    demo=True,
                    db=args.db,
                    no_db=args.no_db,
                    title=args.title,
                )
            else:
                info = run_annotation_workflow(
                    args.output,
                    genomes=args.genomes,
                    gff=args.gff,
                    fna=args.fna,
                    genome_id=args.genome_id,
                    completeness=args.completeness,
                    genome_mode=args.genome_mode,
                    hmm_tbl=args.hmm_tbl,
                    db=args.db,
                    no_db=args.no_db,
                    all_congeners=args.all_congeners,
                    orf_caller=args.orf_caller,
                    min_confidence=args.min_confidence,
                    active_only=args.active_only,
                    abundances=args.abundances,
                    pairs=args.pairs,
                    min_score=args.min_score,
                    min_contribution=args.min_contribution,
                    title=args.title,
                )
            if args.json:
                show(info, True)
            else:
                counts = " · ".join(f"{k} {n:,}" for k, n in info["tables"].items())
                print(
                    f"Report: {args.output / 'report.html'}\n"
                    f"Tables: {counts}\n"
                    f"Tracks: {', '.join(info['tracks'])}\n"
                    f"Verify: sideroscope verify \"{args.output}\""
                )
            return 0

        if args.command == "match":
            from .matching import annotate as match_batch, reference
            db_path = resolve_database(args.db, require=True)
            assert db_path is not None
            rows = list(match_batch(args.compounds, reference(db_path)))
            show(rows, args.json, args.output)
            return 0

        if args.command == "project":
            from .tabular import project
            rows = clean(
                list(
                    project(
                        args.abundances,
                        args.weights,
                        pairs=args.pairs,
                        min_score=args.min_score,
                        min_contribution=args.min_contribution,
                    )
                )
            )
            show(rows, args.json, args.output)
            return 0

        return 0
    except BrokenPipeError:
        return 1
    except (ValueError, OSError, csv.Error, sqlite3.Error, EOFError, OverflowError, RuntimeError, ImportError) as exc:
        p.error(str(exc))
