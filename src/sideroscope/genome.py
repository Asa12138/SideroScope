"""Biological input to siderophore gene, gene-cluster, organism-system, and compound annotation engine.

Accepts isolate genomes, MAGs, contigs, and protein FASTA inputs:
- Nucleotide assemblies / contigs (`.fna`, `.fa`, `.fasta`, `.gz`)
- Annotated GenBank flatfiles (`.gbk`, `.gbff`, `.gb`, `.gz`)
- Protein FASTA (`.faa`, `.pep`, `.gz`), standalone or paired with `.gff`/`.gff3`/`feature_table.txt`

Outputs linked biological and chemical annotations:
1. `qc.tsv`                  : Assembly / input quality control and detection summary
2. `genes.tsv`               : Gene/protein functional roles (6 classes), families, Fur-box scores, and SideroDB homologs
3. `clusters.tsv`            : Physical siderophore gene clusters (BGCs, uptake operons, orphan receptors) & completeness
4. `compounds.tsv`           : Predicted siderophore compounds, formulas, masses, chelator classes, InChIKeys, and SMILES
5. `systems.tsv`             : M3+ completeness-calibrated organism × siderophore system roles
6. `weights.tsv`             : Species × system synthesis/uptake weights for downstream community projection
7. `siderophore_genes.faa`   : Amino-acid sequences of predicted active siderophore proteins
8. `siderophore_genes.gff3`  : GFF3 feature track of predicted siderophore clusters and genes
"""
from __future__ import annotations

from dataclasses import asdict
import hashlib
from pathlib import Path
import textwrap
import numpy as np

from .compounds import annotate_genome_compounds
from .db import get_reference_matcher
from .features import (
    audit_fegenie_profile,
    build_hmm_feature_matrix,
    compute_context_features,
    extract_biophysical_features,
    extract_kmer_sketch,
)
from .io_parsers import load_genome_input
from .loci import assemble_loci
from .missingness import BayesianMissingnessModel, infer_organism_roles
from .schema import (
    NAMED_FAMILIES,
    ROLE_ORDER,
    ROLE_TO_IDX,
    GenePrediction,
    GeneRole,
    InputStatus,
)

MODEL_PATH = Path(__file__).with_name("models_data") / "standalone_model_v2.npz"

ACTIVE_ROLES_SET = {
    GeneRole.BIOSYNTHESIS.value,
    GeneRole.MODIFICATION.value,
    GeneRole.EXPORT.value,
    GeneRole.SPECIFIC_UPTAKE.value,
}

# Canonical 10 human-microbiome projected systems (matching SideroDB v2 family.projected == 1)
PROJECTED_SYSTEMS_10: tuple[str, ...] = (
    "acinetobactin",
    "aerobactin",
    "bacillibactin",
    "desferrioxamine",
    "enterobactin",
    "ferrichrome_hydroxamate",
    "salmochelin",
    "staphyloferrin_A",
    "staphyloferrin_B",
    "yersiniabactin",
)

GENOME_EXTENSIONS: tuple[str, ...] = (
    ".gbk.gz", ".gbff.gz", ".gb.gz", ".gbk", ".gbff", ".gb",
    ".fna.gz", ".fa.gz", ".fasta.gz", ".fna", ".fa", ".fasta",
    ".faa.gz", ".pep.gz", ".faa", ".pep",
)


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _softmax(logits: np.ndarray) -> np.ndarray:
    z = logits - logits.max(axis=1, keepdims=True)
    e = np.exp(z)
    return e / e.sum(axis=1, keepdims=True)


def _strip_genome_stem(path: Path) -> str:
    name = path.name
    for ext in GENOME_EXTENSIONS:
        if name.lower().endswith(ext):
            stem = name[: -len(ext)]
            for sfx in ("_genomic", "_protein", "_proteins", "_contigs"):
                if stem.lower().endswith(sfx) and len(stem) > len(sfx):
                    stem = stem[: -len(sfx)]
            return stem or "genome"
    return path.stem or "genome"


class StandaloneOperonModel:
    """Zero-dependency pure-NumPy two-stage Operon-Context & Prototype-Family recognizer."""

    def __init__(self, npz_path: Path = MODEL_PATH) -> None:
        if not npz_path.is_file():
            raise ValueError(f"Bundled standalone model missing at {npz_path}")
        with np.load(npz_path, allow_pickle=False) as d:
            self.version = str(d["version"])
            self.family_vocab: tuple[str, ...] = tuple(str(x) for x in d["family_vocab"])
            self.fur_pwm = d["fur_pwm"].astype(np.float32)
            self.x_mean = d["x_mean"].astype(np.float32)
            self.x_scale = d["x_scale"].astype(np.float32)
            self.w1 = d["w1"].astype(np.float32)
            self.b1 = d["b1"].astype(np.float32)
            self.w2 = d["w2"].astype(np.float32)
            self.b2 = d["b2"].astype(np.float32)
            self.w3 = d["w3"].astype(np.float32)
            self.b3 = d["b3"].astype(np.float32)
            self.wf = d["wf"].astype(np.float32)
            self.bf = d["bf"].astype(np.float32)
            self.s2_w = d["s2_w"].astype(np.float32)
            self.s2_b = d["s2_b"].astype(np.float32)
            self.prototypes = d["family_prototypes"].astype(np.float32)
            self.open_set_threshold = float(d["open_set_threshold"])
        self.sha256 = _sha256_file(npz_path)

    def predict(
        self,
        genes: list,
        X_bio: np.ndarray,
        X_kmer: np.ndarray,
    ) -> tuple[np.ndarray, list[str], np.ndarray]:
        n = len(genes)
        if n == 0:
            return np.zeros((0, len(ROLE_ORDER)), dtype=np.float64), [], np.zeros(0, dtype=np.float64)
        X_fur = np.array([float(g.fur_box_score) for g in genes], dtype=np.float32)[:, None]
        X_raw = np.concatenate([X_kmer, X_bio, X_fur], axis=1)
        X_std = (X_raw - self.x_mean) / self.x_scale

        h1 = np.maximum(0.0, X_std @ self.w1 + self.b1)
        h2 = np.maximum(0.0, h1 @ self.w2 + self.b2)
        unary_logits = h2 @ self.w3 + self.b3
        unary_probs = _softmax(unary_logits)

        has_ctx = np.array([bool(g.has_genomic_context) for g in genes], dtype=bool)
        ctx = compute_context_features(genes, unary_probs.astype(np.float32))
        ctx_mask = has_ctx[:, None].astype(np.float32)
        X_s2 = np.concatenate([unary_logits, ctx * ctx_mask, ctx_mask], axis=1)
        s2_logits = X_s2 @ self.s2_w.T + self.s2_b
        role_probs = _softmax(s2_logits).astype(np.float64)

        # Asymmetric Orphan-Receptor Gate: keep high-confidence isolated uptake receptors intact
        up_idx = ROLE_TO_IDX[GeneRole.SPECIFIC_UPTAKE.value]
        for i in range(n):
            if unary_probs[i, up_idx] >= 0.55 and role_probs[i, up_idx] < unary_probs[i, up_idx]:
                role_probs[i] = 0.75 * unary_probs[i] + 0.25 * role_probs[i]
                role_probs[i] /= role_probs[i].sum()

        # Multi-task 26-Family Classifier + Cosine-Prototype Open-Set Gate
        fam_logits = h2 @ self.wf + self.bf
        fam_probs = _softmax(fam_logits)
        emb_norm = h2 / np.maximum(np.linalg.norm(h2, axis=1, keepdims=True), 1e-6)
        sims = emb_norm @ self.prototypes.T
        fams: list[str] = ["none"] * n
        fam_confs = np.zeros(n, dtype=np.float64)
        for i in range(n):
            r_name = ROLE_ORDER[int(role_probs[i].argmax())]
            if r_name in (GeneRole.BACKGROUND.value, GeneRole.CONFOUNDER.value):
                continue
            best_fi = int(fam_probs[i].argmax())
            best_p = float(fam_probs[i, best_fi])
            best_sim = float(sims[i, best_fi])
            if best_p >= 0.35 and best_sim >= self.open_set_threshold:
                fams[i] = self.family_vocab[best_fi]
                fam_confs[i] = round(min(0.99, 0.65 * best_p + 0.35 * max(0.0, best_sim)), 4)
            else:
                fams[i] = "substrate_ambiguous" if r_name == GeneRole.SPECIFIC_UPTAKE.value else "other_family"
                fam_confs[i] = round(max(0.25, best_p), 4)
        return role_probs, fams, fam_confs


_STANDALONE_CACHE: StandaloneOperonModel | None = None


def get_standalone_model() -> StandaloneOperonModel:
    global _STANDALONE_CACHE
    if _STANDALONE_CACHE is None:
        _STANDALONE_CACHE = StandaloneOperonModel()
    return _STANDALONE_CACHE


def parse_hmmer_tblout(tbl_path: Path) -> dict[str, list[dict]]:
    """Parse a precomputed HMMER3 `--tblout` table into per-gene audited profile hits."""
    if not tbl_path.is_file():
        raise ValueError(f"HMMER tblout file not found: {tbl_path}")
    hits_by_gene: dict[str, list[dict]] = {}
    for line in tbl_path.read_text(encoding="utf-8", errors="replace").splitlines():
        if not line or line.startswith("#"):
            continue
        parts = line.split()
        if len(parts) < 6:
            continue
        target_gene, _, query_hmm, _, evalue_s, score_s = parts[:6]
        if "___" in query_hmm:
            raw_cat, stem = query_hmm.split("___", 1)
        else:
            raw_cat, stem = "iron_aquisition-siderophore_synthesis", query_hmm
        c_role, c_fam = audit_fegenie_profile(raw_cat, stem)
        hits_by_gene.setdefault(target_gene, []).append({
            "raw_category": raw_cat,
            "profile_stem": stem,
            "bitcutoff": 25.0,
            "curated_role": c_role,
            "curated_family": c_fam,
            "evalue": float(evalue_s),
            "bitscore": float(score_s),
        })
    return hits_by_gene


def _hmm_profile_posteriors(hmm_meta: list[dict]) -> np.ndarray:
    """Convert curated HMMER profile bitscore margins into 6-class role probabilities (pure NumPy)."""
    n = len(hmm_meta)
    probs = np.full((n, len(ROLE_ORDER)), 0.01, dtype=np.float64)
    bg_idx = ROLE_TO_IDX[GeneRole.BACKGROUND.value]
    for i, m in enumerate(hmm_meta):
        role = m.get("top_curated_role") or ""
        score = float(m.get("top_hmm_bitscore") or 0.0)
        cutoff = max(15.0, float(m.get("top_hmm_cutoff") or 25.0))
        if role in ROLE_TO_IDX and score >= cutoff:
            conf = min(0.95, 0.62 + 0.33 * min(1.0, (score - cutoff) / max(25.0, cutoff)))
            r_idx = ROLE_TO_IDX[role]
            rem = (1.0 - conf) / (len(ROLE_ORDER) - 1)
            probs[i] = rem
            probs[i, r_idx] = conf
        else:
            probs[i] = 0.01
            probs[i, bg_idx] = 0.95
    probs /= probs.sum(axis=1, keepdims=True)
    return probs


def collect_genome_inputs(
    inputs: list[Path],
    gff: Path | None = None,
    fna: Path | None = None,
    genome_id: str | None = None,
) -> list[dict]:
    """Resolve one or more biological files or directories into ordered job specs."""
    if not inputs:
        raise ValueError("Provide at least one genome/protein file or directory")
    if (gff is not None or fna is not None or genome_id is not None) and (len(inputs) > 1 or inputs[0].is_dir()):
        raise ValueError("--genome-id, --gff and --fna apply to a single input file; omit them for batch directories")

    specs: list[dict] = []
    seen_ids: set[str] = set()

    for item in inputs:
        p = Path(item)
        if not p.exists():
            raise ValueError(f"Input path does not exist: {p}")
        if p.is_file():
            gid = genome_id or _strip_genome_stem(p)
            auto_gff = gff
            auto_fna = fna
            if auto_gff is None and any(p.name.lower().endswith(e) for e in (".faa", ".faa.gz", ".pep", ".pep.gz")):
                for cand_ext in (".gff", ".gff3", ".gff.gz", ".gff3.gz"):
                    cand = p.with_name(_strip_genome_stem(p) + cand_ext)
                    if cand.is_file():
                        auto_gff = cand
                        break
            specs.append({"genome_id": gid, "input_path": p, "gff": auto_gff, "fna": auto_fna})
            continue

        # Directory scan: prioritize .gbk/.gbff > .faa+.gff > .fna/.fa/.fasta > standalone .faa
        candidates = sorted(f for f in p.iterdir() if f.is_file() and not f.name.startswith("."))
        by_stem: dict[str, list[Path]] = {}
        for f in candidates:
            low = f.name.lower()
            if any(low.endswith(ext) for ext in GENOME_EXTENSIONS):
                by_stem.setdefault(_strip_genome_stem(f), []).append(f)

        for stem, group in sorted(by_stem.items()):
            gbk = next((x for x in group if any(x.name.lower().endswith(e) for e in (".gbk", ".gbff", ".gb", ".gbk.gz", ".gbff.gz"))), None)
            faa = next((x for x in group if any(x.name.lower().endswith(e) for e in (".faa", ".pep", ".faa.gz", ".pep.gz"))), None)
            nt = next((x for x in group if any(x.name.lower().endswith(e) for e in (".fna", ".fa", ".fasta", ".fna.gz", ".fa.gz", ".fasta.gz"))), None)
            gff_cand = next(
                (p / (stem + ext) for ext in (".gff", ".gff3", ".gff.gz", ".gff3.gz", "_feature_table.txt", "_feature_table.txt.gz")
                 if (p / (stem + ext)).is_file()),
                None,
            )
            gid = stem if stem not in seen_ids else f"{stem}_{len(seen_ids) + 1}"
            seen_ids.add(gid)
            if gbk is not None:
                specs.append({"genome_id": gid, "input_path": gbk, "gff": None, "fna": None})
            elif faa is not None and gff_cand is not None:
                specs.append({"genome_id": gid, "input_path": faa, "gff": gff_cand, "fna": nt})
            elif nt is not None:
                specs.append({"genome_id": gid, "input_path": nt, "gff": None, "fna": None})
            elif faa is not None:
                specs.append({"genome_id": gid, "input_path": faa, "gff": None, "fna": None})

    if not specs:
        raise ValueError("No supported biological input files (.gbk, .gbff, .fna, .fa, .fasta, .faa, .pep) found")
    return specs


def _gff_escape(val: str) -> str:
    return (
        str(val)
        .replace("%", "%25")
        .replace(";", "%3B")
        .replace("=", "%3D")
        .replace("&", "%26")
        .replace(",", "%2C")
    )


def format_siderophore_fasta(active_records: list[tuple[dict, str]]) -> str:
    """Format predicted active siderophore proteins into standard multi-FASTA."""
    lines: list[str] = []
    for row, seq in active_records:
        gene_sym = row.get("gene_name") or row.get("ref_gene") or "-"
        lid = row.get("locus_id") or "-"
        header = (
            f">{row['gene_id']} genome={row['genome_id']} locus={lid} "
            f"role={row['predicted_role']} family={row['predicted_family']} "
            f"gene={gene_sym} confidence={row['role_confidence']:.4f}"
        )
        if row.get("ref_protein_id"):
            header += f" siderodb_ref={row['ref_protein_id']}({row['ref_identity']:.2f})"
        lines.append(header)
        lines.extend(textwrap.wrap(seq, width=70))
    return ("\n".join(lines) + "\n") if lines else ""


def format_siderophore_gff3(clusters: list[dict], genes: list[dict]) -> str:
    """Format positioned siderophore clusters and active genes into a GFF3 track."""
    lines = ["##gff-version 3"]
    for cl in clusters:
        if int(cl.get("start") or 0) <= 0 or str(cl.get("contig_id", "")).startswith("ISOLATED_"):
            continue
        attrs = [
            f"ID={_gff_escape(cl['locus_id'])}",
            f"genome_id={_gff_escape(cl['genome_id'])}",
            f"system_class={_gff_escape(cl['system_class'])}",
            f"siderophore_family={_gff_escape(cl['predicted_family'])}",
            f"completeness={_gff_escape(cl['completeness'])}",
        ]
        if cl.get("predicted_compound_name"):
            attrs.append(f"compound={_gff_escape(cl['predicted_compound_name'])}")
        if cl.get("predicted_compound_id"):
            attrs.append(f"compound_id={_gff_escape(cl['predicted_compound_id'])}")
        lines.append(
            f"{cl['contig_id']}\tSideroScope\tbiosynthetic_gene_cluster\t"
            f"{cl['start']}\t{cl['end']}\t{cl['mean_role_confidence']:.4f}\t.\t.\t" + ";".join(attrs)
        )

    for g in genes:
        if g["predicted_role"] not in ACTIVE_ROLES_SET:
            continue
        if int(g.get("start") or 0) <= 0 or str(g.get("contig_id", "")).startswith("ISOLATED_"):
            continue
        strand = "-" if int(g.get("strand") or 1) < 0 else "+"
        attrs = [
            f"ID={_gff_escape(g['gene_id'])}",
            f"genome_id={_gff_escape(g['genome_id'])}",
            f"role={_gff_escape(g['predicted_role'])}",
            f"siderophore_family={_gff_escape(g['predicted_family'])}",
        ]
        if g.get("locus_id"):
            attrs.append(f"Parent={_gff_escape(g['locus_id'])}")
        if g.get("gene_name"):
            attrs.append(f"Name={_gff_escape(g['gene_name'])}")
        if g.get("product"):
            attrs.append(f"product={_gff_escape(g['product'])}")
        if g.get("ref_protein_id"):
            attrs.append(f"Dbxref=SideroDB:{_gff_escape(g['ref_protein_id'])}")
        lines.append(
            f"{g['contig_id']}\tSideroScope\tCDS\t{g['start']}\t{g['end']}\t"
            f"{g['role_confidence']:.4f}\t{strand}\t0\t" + ";".join(attrs)
        )
    return "\n".join(lines) + "\n"


def annotate_single_genome(
    genome_id: str,
    input_path: Path,
    *,
    gff_path: Path | None = None,
    fna_path: Path | None = None,
    completeness: float | None = None,
    mode: str = "auto",
    hmm_tbl: Path | None = None,
    db_path: Path | None = None,
    include_congeners: bool = False,
    orf_caller: str = "auto",
    min_confidence: float = 0.45,
    metagenome_mode: bool = True,
) -> dict:
    """Run biological-to-chemical siderophore annotation on a single genome, MAG, contig set, or proteome."""
    if mode not in ("auto", "standalone", "profile"):
        raise ValueError(f"Unsupported mode {mode!r}; choose auto, standalone, or profile")
    if mode == "profile" and hmm_tbl is None:
        raise ValueError("--mode profile requires --hmm-tbl <hmmer_tblout>")
    if hmm_tbl is not None and not hmm_tbl.is_file():
        raise ValueError(f"HMMER tblout not found: {hmm_tbl}")

    resolved_mode = mode
    if resolved_mode == "auto":
        resolved_mode = "profile" if hmm_tbl is not None else "standalone"

    standalone = get_standalone_model()
    matcher = get_reference_matcher(db_path) if db_path is not None else None
    has_db_proteins = bool(matcher is not None and matcher.has_proteins)

    in_sha = _sha256_file(input_path) if input_path.is_file() else ""
    stats, genes = load_genome_input(
        genome_id=genome_id,
        input_path=input_path,
        gff_or_feature_table=gff_path,
        fna_for_proteins=fna_path,
        metagenome_mode=metagenome_mode,
        completeness_override=completeness,
        fur_pwm_fwd=standalone.fur_pwm,
        orf_caller=orf_caller,
    )

    if resolved_mode == "profile":
        tier_label = "profile_hmm_siderodb_v2" if has_db_proteins else "profile_hmm"
    else:
        tier_label = "siderodb_hybrid_v2" if has_db_proteins else "standalone_numpy_v2"

    if stats.status in (InputStatus.CORRUPT_INPUT, InputStatus.RUNTIME_ERROR, InputStatus.NO_EVALUABLE_CDS):
        qc_row = {
            "genome_id": genome_id,
            "status": stats.status.value,
            "inference_tier": tier_label,
            "database_used": matcher.release if matcher is not None else "bundled_canonical",
            "n_contigs": stats.n_contigs,
            "total_bp": stats.total_bp,
            "n50_bp": stats.n50_bp,
            "max_contig_bp": stats.max_contig_bp,
            "n_cds": stats.n_cds,
            "gc_fraction": stats.gc_fraction,
            "estimated_completeness": stats.estimated_completeness,
            "has_genomic_context": False,
            "fur_box_scored": False,
            "hmm_profiles_supplied": hmm_tbl is not None,
            "n_siderophore_genes": 0,
            "n_clusters": 0,
            "n_compounds": 0,
            "input_name": input_path.name,
            "input_sha256": in_sha,
            "notes": stats.notes,
        }
        return {
            "qc": qc_row,
            "genes": [],
            "clusters": [],
            "compounds": [],
            "systems": [],
            "weights": _empty_weights(genome_id),
            "active_proteins": [],
        }

    X_bio = np.stack([extract_biophysical_features(g.sequence) for g in genes], axis=0)
    X_kmer = np.stack([extract_kmer_sketch(g.sequence) for g in genes], axis=0)

    hmm_hits = parse_hmmer_tblout(hmm_tbl) if hmm_tbl is not None else {}
    _X_hmm, hmm_meta = build_hmm_feature_matrix([g.gene_id for g in genes], hmm_hits)
    miss_model: BayesianMissingnessModel | None = None

    role_probs, fams, fam_confs = standalone.predict(genes, X_bio, X_kmer)

    if resolved_mode == "profile":
        p_rule = _hmm_profile_posteriors(hmm_meta)
        has_hit = np.array([bool(m["top_curated_hmm"]) for m in hmm_meta], dtype=bool)[:, None]
        role_probs = np.where(has_hit, 0.72 * p_rule + 0.28 * role_probs, role_probs)
        role_probs /= role_probs.sum(axis=1, keepdims=True)
        fams = [
            (hmm_meta[i]["top_curated_family"] or fams[i]) if hmm_meta[i]["top_curated_hmm"] else fams[i]
            for i in range(len(genes))
        ]
        fam_confs = np.array([
            0.85 if hmm_meta[i]["top_curated_family"] else float(fam_confs[i]) for i in range(len(genes))
        ], dtype=np.float64)

    # SideroDB reference protein homology lookup & fusion when unified database is configured
    ref_hits: list[dict | None] = [None] * len(genes)
    if has_db_proteins and matcher is not None:
        bg_idx = ROLE_TO_IDX[GeneRole.BACKGROUND.value]
        # Screen all proteins for small inputs/proteomes, or any gene with non-background signal >= 0.10
        cand_mask = (
            np.ones(len(genes), dtype=bool)
            if len(genes) <= 400
            else ((1.0 - role_probs[:, bg_idx]) >= 0.10)
        )
        ref_hits = matcher.match_genes(genes, X_kmer, candidate_mask=cand_mask)
        for i, rh in enumerate(ref_hits):
            if rh is None:
                continue
            ident = float(rh["identity"])
            ref_role = rh["role"]
            if ident >= 0.55 and ref_role in ROLE_TO_IDX:
                # Smoothly fuse curated SideroDB homology evidence proportional to sequence identity
                alpha = min(0.85, 0.35 + 0.50 * (ident - 0.55) / 0.45)
                ref_vec = np.full(len(ROLE_ORDER), (1.0 - 0.96) / (len(ROLE_ORDER) - 1), dtype=np.float64)
                ref_vec[ROLE_TO_IDX[ref_role]] = 0.96
                role_probs[i] = (1.0 - alpha) * role_probs[i] + alpha * ref_vec
                role_probs[i] /= role_probs[i].sum()
                ref_fam = rh.get("family") or ""
                if ref_fam in NAMED_FAMILIES and ref_role in ACTIVE_ROLES_SET:
                    fams[i] = ref_fam
                    fam_confs[i] = max(float(fam_confs[i]), round(min(0.99, ident), 4))

    gene_preds: list[GenePrediction] = []
    any_positive = False
    any_ambiguous = False
    contig_lengths: dict[str, int] = {}

    for i, g in enumerate(genes):
        contig_lengths[g.contig_id] = max(contig_lengths.get(g.contig_id, 0), g.contig_length)
        p_vec = role_probs[i]
        top_idx = int(p_vec.argmax())
        top_role = ROLE_ORDER[top_idx]
        top_conf = float(p_vec[top_idx])
        abstain = ""
        if top_role not in (GeneRole.BACKGROUND.value, GeneRole.CONFOUNDER.value) and top_conf < min_confidence:
            abstain = f"role_confidence_below_{min_confidence:.2f}"
            top_role = GeneRole.BACKGROUND.value
            any_ambiguous = True
        elif top_role in ACTIVE_ROLES_SET:
            any_positive = True

        ev = [f"TIER:{tier_label}"]
        if g.fur_box_score >= 0.9:
            ev.append(f"FUR:{g.fur_box_score:.2f}")
        if hmm_meta[i]["top_curated_hmm"]:
            ev.append(f"HMM:{hmm_meta[i]['top_curated_hmm']}({hmm_meta[i]['top_hmm_bitscore']:.1f})")
        rh = ref_hits[i]
        if rh is not None:
            ev.append(f"SIDERODB:{rh['protein_id']}({rh['identity']:.2f})")

        gene_preds.append(
            GenePrediction(
                genome_id=genome_id,
                contig_id=g.contig_id,
                gene_id=g.gene_id,
                start=g.start,
                end=g.end,
                strand=g.strand,
                aa_length=g.aa_length,
                dist_to_edge_bp=g.dist_to_edge_bp,
                predicted_role=top_role,
                role_confidence=round(top_conf, 4),
                role_probabilities={r: round(float(p_vec[idx]), 4) for idx, r in enumerate(ROLE_ORDER)},
                predicted_family=fams[i] if top_role not in (GeneRole.BACKGROUND.value, GeneRole.CONFOUNDER.value) else "none",
                family_confidence=round(float(fam_confs[i]), 4) if top_role not in (GeneRole.BACKGROUND.value, GeneRole.CONFOUNDER.value) else 0.0,
                fegenie_raw_category=hmm_meta[i]["fegenie_raw_category"],
                fegenie_raw_hmm=hmm_meta[i]["fegenie_raw_hmm"],
                top_curated_hmm=hmm_meta[i]["top_curated_hmm"],
                top_hmm_bitscore=round(hmm_meta[i]["top_hmm_bitscore"], 2),
                abstention_reason=abstain,
                evidence_sources=";".join(ev),
                fur_box_score=round(float(g.fur_box_score), 4),
            )
        )

    loci = assemble_loci(genome_id, gene_preds, contig_lengths)
    if any_positive:
        stats.status = InputStatus.POSITIVE_DETECTED
    elif any_ambiguous:
        stats.status = InputStatus.INSUFFICIENT_EVIDENCE
    else:
        stats.status = InputStatus.VALIDATED_NEGATIVE

    roles = infer_organism_roles(stats, gene_preds, loci, model=miss_model)
    has_ctx_any = any(g.has_genomic_context for g in genes)
    fur_any = any(g.fur_box_score > 0.0 for g in genes)

    gene_rows: list[dict] = []
    active_proteins: list[tuple[dict, str]] = []
    for i, (gp, g) in enumerate(zip(gene_preds, genes)):
        d = asdict(gp)
        probs_map = d.pop("role_probabilities")
        rh = ref_hits[i]
        d["gene_name"] = g.gene_name or (rh["gene_symbol"] if rh and float(rh["identity"]) >= 0.70 else "")
        d["product"] = g.product or (rh["product"] if rh and float(rh["identity"]) >= 0.70 else "")
        d["ref_protein_id"] = rh["protein_id"] if rh else ""
        d["ref_gene"] = rh["gene_symbol"] if rh else ""
        d["ref_identity"] = rh["identity"] if rh else ""
        d["ref_bgc_accession"] = rh["source_unit"] if (rh and str(rh.get("source_unit", "")).startswith("BGC")) else ""
        for rk, rv in probs_map.items():
            d[f"prob_{rk}"] = rv
        gene_rows.append(d)
        if gp.predicted_role in ACTIVE_ROLES_SET:
            active_proteins.append((d, g.sequence))

    cluster_rows: list[dict] = []
    for lp in loci:
        d = asdict(lp)
        d["gene_ids"] = ",".join(lp.gene_ids)
        d["uncertainty_flags"] = ";".join(lp.uncertainty_flags)
        d["predicted_compound_id"] = ""
        d["predicted_compound_name"] = ""
        d["chelator_class"] = ""
        cluster_rows.append(d)

    system_rows: list[dict] = []
    role_by_fam = {}
    for oc in roles:
        role_by_fam[oc.family] = oc
        d = asdict(oc)
        d["supporting_loci"] = ",".join(oc.supporting_loci)
        extra = d.pop("extra", {})
        d.update(extra)
        system_rows.append(d)

    compound_rows = annotate_genome_compounds(
        genome_id,
        gene_rows,
        cluster_rows,
        system_rows,
        db_path=db_path,
        include_congeners=include_congeners,
    )

    qc_row = {
        "genome_id": genome_id,
        "status": stats.status.value,
        "inference_tier": tier_label,
        "database_used": matcher.release if matcher is not None else "bundled_canonical",
        "n_contigs": stats.n_contigs,
        "total_bp": stats.total_bp,
        "n50_bp": stats.n50_bp,
        "max_contig_bp": stats.max_contig_bp,
        "n_cds": stats.n_cds,
        "gc_fraction": stats.gc_fraction,
        "estimated_completeness": stats.estimated_completeness,
        "has_genomic_context": has_ctx_any,
        "fur_box_scored": fur_any,
        "hmm_profiles_supplied": hmm_tbl is not None,
        "n_siderophore_genes": len(active_proteins),
        "n_clusters": len(cluster_rows),
        "n_compounds": len(compound_rows),
        "input_name": input_path.name,
        "input_sha256": in_sha,
        "notes": stats.notes,
    }

    weight_rows = []
    for sys_name in PROJECTED_SYSTEMS_10:
        oc = role_by_fam.get(sys_name)
        if oc is None:
            syn_w, up_w = 0.0, 0.0
        else:
            syn_w = round(min(1.0, max(0.0, float(oc.p_both + oc.p_producer_only))), 6)
            up_w = round(min(1.0, max(0.0, float(oc.p_both + oc.p_uptake_only))), 6)
            if oc.observed_biosyn_genes == 0 and oc.biosyn_prob_mass < 0.25:
                syn_w = 0.0
            if oc.observed_uptake_genes == 0 and oc.uptake_prob_mass < 0.25:
                up_w = 0.0
        weight_rows.append({
            "species_id": genome_id,
            "system": sys_name,
            "synthesis": syn_w,
            "uptake": up_w,
        })

    return {
        "qc": qc_row,
        "genes": gene_rows,
        "clusters": cluster_rows,
        "compounds": compound_rows,
        "systems": system_rows,
        "weights": weight_rows,
        "active_proteins": active_proteins,
    }


def _empty_weights(genome_id: str) -> list[dict]:
    return [{"species_id": genome_id, "system": s, "synthesis": 0.0, "uptake": 0.0} for s in PROJECTED_SYSTEMS_10]


def annotate_batch(
    inputs: list[Path],
    *,
    gff_path: Path | None = None,
    fna_path: Path | None = None,
    genome_id: str | None = None,
    completeness: float | None = None,
    mode: str = "auto",
    hmm_tbl: Path | None = None,
    db_path: Path | None = None,
    include_congeners: bool = False,
    orf_caller: str = "auto",
    min_confidence: float = 0.45,
    metagenome_mode: bool = True,
    active_genes_only: bool = False,
) -> dict:
    """Annotate one or more biological files or directories and return merged tables and sequence tracks."""
    specs = collect_genome_inputs(inputs, gff=gff_path, fna=fna_path, genome_id=genome_id)
    qc_rows: list[dict] = []
    gene_rows: list[dict] = []
    cluster_rows: list[dict] = []
    compound_rows: list[dict] = []
    system_rows: list[dict] = []
    weight_rows: list[dict] = []
    active_proteins: list[tuple[dict, str]] = []

    for sp in specs:
        res = annotate_single_genome(
            genome_id=sp["genome_id"],
            input_path=sp["input_path"],
            gff_path=sp["gff"],
            fna_path=sp["fna"],
            completeness=completeness,
            mode=mode,
            hmm_tbl=hmm_tbl,
            db_path=db_path,
            include_congeners=include_congeners,
            orf_caller=orf_caller,
            min_confidence=min_confidence,
            metagenome_mode=metagenome_mode,
        )
        qc_rows.append(res["qc"])
        if active_genes_only:
            gene_rows.extend(r for r in res["genes"] if r["predicted_role"] in ACTIVE_ROLES_SET)
        else:
            gene_rows.extend(res["genes"])
        cluster_rows.extend(res["clusters"])
        compound_rows.extend(res["compounds"])
        system_rows.extend(res["systems"])
        weight_rows.extend(res["weights"])
        active_proteins.extend(res["active_proteins"])

    return {
        "tables": {
            "qc": qc_rows,
            "genes": gene_rows,
            "clusters": cluster_rows,
            "compounds": compound_rows,
            "systems": system_rows,
            "weights": weight_rows,
        },
        "fasta": format_siderophore_fasta(active_proteins),
        "gff3": format_siderophore_gff3(cluster_rows, gene_rows),
    }
