"""Workflow orchestration, runtime diagnostics, and SHA-256 output verification."""
from __future__ import annotations

from collections import Counter, defaultdict
import csv
from datetime import datetime, timezone
import hashlib
import json
import math
from pathlib import Path
import platform
import re
import shutil
import sqlite3
from statistics import fmean, median
from tempfile import TemporaryDirectory

from . import __version__
from .compounds import CANONICAL_COMPOUNDS_PATH
from .db import inspect_database, resolve_database
from .matching import annotate as match_compounds, reference as load_chemical_reference

EXAMPLES = Path(__file__).with_name("example_data")
DEMO_GENOME_FILES = (
    "ecoli_enterobactin_locus.gbk.gz",
    "fragmented_yersiniabactin_mag.fna.gz",
    "commensal_xenosiderophore.faa",
    "commensal_xenosiderophore.gff",
)
DEMO_ALL_FILES = set(DEMO_GENOME_FILES) | {"abundances.tsv", "pairs.tsv"}


def sha256(path: Path | str) -> str:
    h = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def verify(directory: Path | str, *, example: bool = False) -> dict:
    """Validate all files listed in an output directory's SHA256SUMS manifest."""
    directory = Path(directory)
    manifest = directory / "SHA256SUMS"
    if manifest.is_symlink() or not manifest.is_file():
        raise ValueError(f"Missing or linked manifest in {directory}")
    names: set[str] = set()
    for line in manifest.read_text(encoding="utf-8").splitlines():
        digest, _, name = line.partition("  ")
        if not re.fullmatch(r"[0-9a-f]{64}", digest) or not re.fullmatch(r"(inputs/)?[\w.-]+", name):
            raise ValueError("Malformed SHA256SUMS or unsafe file path")
        path = directory / name
        if name in names or path.is_symlink() or path.parent.is_symlink() or not path.is_file():
            raise ValueError(f"Missing, linked or repeated file in manifest: {name}")
        if sha256(path) != digest:
            raise ValueError(f"SHA-256 mismatch: {name}")
        names.add(name)
    if example:
        required = DEMO_ALL_FILES
    else:
        required = {"run.json", "report.html"}
        if required <= names:
            info = json.loads((directory / "run.json").read_text(encoding="utf-8"))
            if not isinstance(info, dict) or not isinstance(info.get("tables"), dict) or not info["tables"]:
                raise ValueError("Incomplete run.json")
            required.update(k + ".tsv" for k in info["tables"])
            for track in info.get("tracks", ()):
                required.add(track)
            if info.get("mode") == "demo":
                required.update("inputs/" + k for k in DEMO_ALL_FILES | {"SHA256SUMS"})
    if required - names:
        raise ValueError("Files absent from manifest: " + ", ".join(sorted(required - names)))
    return {"verified_files": len(names), "manifest_sha256": sha256(manifest)}


def runtime() -> dict:
    import numpy as np
    return {
        "sideroscope": __version__,
        "python": platform.python_version(),
        "numpy": np.__version__,
        "sqlite": sqlite3.sqlite_version,
    }


def external_tools_status() -> dict:
    return {
        tool: shutil.which(tool)
        for tool in ("prodigal", "diamond", "hmmsearch")
    }


def doctor(database: Path | None = None, *, no_db: bool = False) -> dict:
    """Check Python, NumPy, bundled models/examples, configured SideroDB, and optional external binaries."""
    from .genome import MODEL_PATH
    info: dict = {
        **runtime(),
        "demo": verify(EXAMPLES, example=True),
        "external_tools": external_tools_status(),
    }
    if MODEL_PATH.is_file():
        info["genome_model"] = {
            "tier": "standalone_numpy_v2",
            "bytes": MODEL_PATH.stat().st_size,
            "sha256": sha256(MODEL_PATH),
        }
    if CANONICAL_COMPOUNDS_PATH.is_file():
        info["canonical_compounds"] = {
            "families": 26,
            "bytes": CANONICAL_COMPOUNDS_PATH.stat().st_size,
            "sha256": sha256(CANONICAL_COMPOUNDS_PATH),
        }
    resolved_db = resolve_database(database, no_db=no_db, require=database is not None)
    if resolved_db is not None:
        info["database"] = inspect_database(resolved_db)
    else:
        info["database"] = None
    return info


def clean(rows: list[dict]) -> list[dict]:
    return [{k: None if isinstance(v, float) and math.isnan(v) else v for k, v in r.items()} for r in rows]


def write_table(stream, rows: list[dict], default_fields: tuple[str, ...] | None = None) -> None:
    fields = list(rows[0]) if rows else list(default_fields or ("status",))
    writer = csv.DictWriter(stream, fieldnames=fields, delimiter="\t", lineterminator="\n")
    writer.writeheader()
    if rows:
        writer.writerows(rows)


DEFAULT_HEADERS: dict[str, tuple[str, ...]] = {
    "qc": ("genome_id", "status", "inference_tier", "database_used", "n_contigs", "total_bp", "n50_bp", "n_cds", "n_siderophore_genes", "n_clusters", "n_compounds"),
    "genes": ("genome_id", "contig_id", "gene_id", "start", "end", "strand", "predicted_role", "role_confidence", "predicted_family", "gene_name", "product", "ref_protein_id", "ref_identity"),
    "clusters": ("genome_id", "locus_id", "contig_id", "start", "end", "system_class", "predicted_family", "completeness", "predicted_compound_id", "predicted_compound_name"),
    "compounds": ("genome_id", "family", "biological_activity", "compound_id", "compound_name", "match_level", "chelator_class", "biosynthetic_route", "molecular_formula", "average_mass", "inchikey", "smiles"),
    "systems": ("genome_id", "family", "naive_role", "corrected_role", "decision_confidence"),
    "weights": ("species_id", "system", "synthesis", "uptake"),
}


def summarize(tables: dict[str, list[dict]]) -> dict:
    result: dict = {}
    if "qc" in tables:
        qc = tables["qc"]
        clusters = tables.get("clusters", [])
        systems = tables.get("systems", [])
        compounds = tables.get("compounds", [])
        result["genomes"] = {
            "genomes": len(qc),
            "positive_genomes": sum(r["status"] == "positive_detected" for r in qc),
            "total_cds": sum(int(r["n_cds"]) for r in qc),
            "siderophore_genes": sum(int(r["n_siderophore_genes"]) for r in qc),
            "clusters": len(clusters),
            "truncated_clusters": sum("truncated" in r["completeness"] for r in clusters),
            "active_systems": sum(r["corrected_role"] != "absent" for r in systems),
            "compounds": len(compounds),
            "distinct_compounds": len({r["compound_id"] or r["compound_name"] for r in compounds}),
            "inference_tiers": sorted({r["inference_tier"] for r in qc}),
            "databases_used": sorted({r["database_used"] for r in qc}),
        }
    if "matches" in tables:
        status = {row["query_id"]: row["status"] for row in tables["matches"]}
        result["chemistry"] = {"queries": len(status), "by_status": dict(Counter(status.values()))}
    if "samples" in tables:
        samples = tables["samples"]
        coverage = {row["sample_id"]: row["matched"] for row in samples}
        sys_flags: dict[str, dict[str, bool]] = defaultdict(dict)
        eligible = 0
        for row in samples:
            sys_flags[row["system"]][row["sample_id"]] = row["eligible"]
            eligible += row["eligible"]
        result["community"] = dict(
            samples=len(coverage),
            systems=len(sys_flags),
            median_matched=median(coverage.values()),
            no_match=sum(v == 0 for v in coverage.values()),
            eligible=eligible,
            total=len(samples),
        )
        result["community_systems"] = []
        for name, flags in sys_flags.items():
            entry = dict(system=name, eligible=sum(flags.values()), total=len(flags))
            if "pairs" in tables:
                counts = Counter((flags[p["first"]], flags[p["second"]]) for p in tables["pairs"])
                entry.update(
                    both=counts[True, True],
                    first_only=counts[True, False],
                    second_only=counts[False, True],
                    neither=counts[False, False],
                )
            result["community_systems"].append(entry)
    if "pairs" in tables:
        pairs = tables["pairs"]
        valid = [p for p in pairs if p["n_common"]]
        result["pairs"] = dict(
            pairs=len(pairs),
            eligible=len(valid),
            single_system=sum(p["n_common"] == 1 for p in pairs),
            median_first_matched=median(r["first_matched"] for r in pairs),
            median_second_matched=median(r["second_matched"] for r in pairs),
            mean_D=fmean(r["D"] for r in valid) if valid else None,
        )
    return result


def run_annotation_workflow(
    output: Path | str,
    *,
    demo: bool = False,
    genomes: list[Path] | None = None,
    gff: Path | None = None,
    fna: Path | None = None,
    genome_id: str | None = None,
    completeness: float | None = None,
    genome_mode: str = "auto",
    hmm_tbl: Path | None = None,
    db: Path | None = None,
    no_db: bool = False,
    all_congeners: bool = False,
    orf_caller: str = "auto",
    min_confidence: float = 0.45,
    active_only: bool = False,
    abundances: Path | None = None,
    weights: Path | None = None,
    pairs: Path | None = None,
    compounds_query: Path | None = None,
    min_score: float = 0.08,
    min_contribution: float = 1e-5,
    title: str | None = None,
) -> dict:
    """Execute biological annotation (and optional community/chemical analyses) into a verified output directory."""
    output = Path(output)
    if output.exists() or output.is_symlink():
        raise ValueError(f"{output} already exists. Choose a new output directory")

    if demo:
        verify(EXAMPLES, example=True)
        genome_list = [EXAMPLES]
        abundances = EXAMPLES / "abundances.tsv"
        pairs = EXAMPLES / "pairs.tsv"
    else:
        genome_list = [Path(g) for g in genomes] if genomes else []

    files = {
        k: Path(v)
        for k, v in dict(
            abundances=abundances,
            weights=weights,
            pairs=pairs,
            compounds=compounds_query,
        ).items()
        if v is not None
    }

    if not genome_list and not files:
        raise ValueError(
            "Provide biological inputs (genomes/proteins) or community/chemical tables. "
            "Try 'sideroscope demo -o demo_out'."
        )
    if "abundances" in files and "weights" not in files and not genome_list:
        raise ValueError("Supply --weights with --abundances, or supply biological inputs to derive weights")
    if "weights" in files and "abundances" not in files:
        raise ValueError("Use --weights together with --abundances")
    if "pairs" in files and "abundances" not in files:
        raise ValueError("--pairs requires --abundances")
    if title is not None and (not title.strip() or len(title) > 160):
        raise ValueError("Use a nonempty title of at most 160 characters")

    resolved_db = resolve_database(db, no_db=no_db, require=(db is not None or "compounds" in files))
    if resolved_db is not None:
        files["database"] = resolved_db

    sources = {
        k: {"name": p.name, "bytes": p.stat().st_size, "sha256": sha256(p)}
        for k, p in files.items()
    }

    from .genome import annotate_batch, collect_genome_inputs
    if genome_list:
        specs = collect_genome_inputs(genome_list, gff=gff, fna=fna, genome_id=genome_id)
        for sp in specs:
            gp = sp["input_path"]
            sources[f"genome:{sp['genome_id']}"] = {"name": gp.name, "bytes": gp.stat().st_size, "sha256": sha256(gp)}
            if sp["gff"] is not None:
                sources[f"gff:{sp['genome_id']}"] = {
                    "name": sp["gff"].name, "bytes": sp["gff"].stat().st_size, "sha256": sha256(sp["gff"])
                }
            if sp["fna"] is not None:
                sources[f"fna:{sp['genome_id']}"] = {
                    "name": sp["fna"].name, "bytes": sp["fna"].stat().st_size, "sha256": sha256(sp["fna"])
                }

    default_title = (
        "SideroScope Biological Annotation Demo"
        if demo
        else ("Siderophore Gene, Cluster & Compound Annotation" if genome_list else "SideroScope Analysis")
    )
    mode_name = "demo" if demo else ("annotate" if genome_list and "compounds" not in files else "run")
    info: dict = dict(
        schema="sideroscope.run.v2",
        mode=mode_name,
        title=title or default_title,
        started_utc=datetime.now(timezone.utc).isoformat(timespec="seconds"),
        runtime=runtime(),
        database=inspect_database(resolved_db) if resolved_db is not None else None,
        inputs=sources,
    )

    tables: dict[str, list[dict]] = {}
    tracks: dict[str, str] = {}
    if genome_list:
        batch_out = annotate_batch(
            genome_list,
            gff_path=gff,
            fna_path=fna,
            genome_id=genome_id,
            completeness=completeness,
            mode=genome_mode,
            hmm_tbl=hmm_tbl,
            db_path=resolved_db,
            include_congeners=all_congeners,
            orf_caller=orf_caller,
            min_confidence=min_confidence,
            active_genes_only=active_only,
        )
        tables.update(batch_out["tables"])
        tracks["siderophore_genes.faa"] = batch_out["fasta"]
        tracks["siderophore_genes.gff3"] = batch_out["gff3"]

    if "compounds" in files:
        assert resolved_db is not None
        chem_ref = load_chemical_reference(resolved_db)
        tables["matches"] = list(match_compounds(files["compounds"], chem_ref))
        info["catalog"] = {k: chem_ref[k] for k in ("release", "scope", "chemical_source")}
        info["catalog"]["structure_keys"] = len(chem_ref["compound"])

    if "abundances" in files:
        from .tabular import project
        info["parameters"] = dict(
            min_score=min_score,
            min_contribution=min_contribution,
            pair_order="first - second",
            aggregation="equal weight across jointly eligible systems",
        )
        samples: list[dict] = []
        with TemporaryDirectory(prefix=".sideroscope-w-") as wtmp:
            if "weights" in files:
                w_path = files["weights"]
            else:
                w_path = Path(wtmp) / "derived_weights.tsv"
                with w_path.open("w", encoding="utf-8", newline="") as ws:
                    write_table(ws, tables["weights"], DEFAULT_HEADERS["weights"])
            records = list(
                project(
                    files["abundances"],
                    w_path,
                    pairs=files.get("pairs"),
                    min_score=min_score,
                    min_contribution=min_contribution,
                    sample_rows=samples,
                )
            )
        if "pairs" in files:
            tables["pairs"] = clean(records)
            tables["samples"] = clean(samples)
        else:
            tables["samples"] = clean(records)

    info["summary"] = summarize(tables)
    if "community_systems" in info["summary"]:
        tables["community_systems"] = info["summary"]["community_systems"]
    info["tables"] = {k: len(v) for k, v in tables.items()}
    info["tracks"] = sorted(tracks.keys())

    from .report import render
    output.parent.mkdir(exist_ok=True, parents=True)
    with TemporaryDirectory(prefix=".sideroscope-", dir=output.parent) as tmp:
        stage = Path(tmp) / "results"
        stage.mkdir()
        if demo:
            (stage / "inputs").mkdir()
            for filename in DEMO_ALL_FILES | {"SHA256SUMS"}:
                shutil.copyfile(EXAMPLES / filename, stage / "inputs" / filename)
        for k, rows in tables.items():
            with (stage / (k + ".tsv")).open("w", encoding="utf-8", newline="") as stream:
                write_table(stream, rows, DEFAULT_HEADERS.get(k))
        for track_name, track_body in tracks.items():
            (stage / track_name).write_text(track_body, encoding="utf-8")
        (stage / "run.json").write_text(
            json.dumps(info, ensure_ascii=False, indent=2, allow_nan=False) + "\n",
            encoding="utf-8",
        )
        (stage / "report.html").write_text(render(info, tables), encoding="utf-8")
        manifest = "".join(
            f"{sha256(path)}  {path.relative_to(stage).as_posix()}\n"
            for path in sorted(stage.rglob("*"))
            if path.is_file()
        )
        (stage / "SHA256SUMS").write_text(manifest, encoding="utf-8")
        verify(stage)
        if output.exists() or output.is_symlink():
            raise ValueError(f"Output {output} appeared while running. Choose a new directory")
        stage.rename(output)
    return info
