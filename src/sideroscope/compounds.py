"""Resolve predicted siderophore genes, clusters, and organism systems into candidate compounds.

Bridges biological sequence annotations (`genes.tsv`, `clusters.tsv`, `systems.tsv`) with chemical
structures from SideroDB v2 (`compounds.tsv`):
- Uses the bundled 26-family canonical dictionary (`canonical_compounds_v2.json`) when running offline
  without an external SQLite database.
- Queries full `SideroDB.sqlite` (1,212 canonical chemical structures + MIBiG `product_link` exact BGC
  products + family structural congeners) when a local database is configured.
"""
from __future__ import annotations

from collections import Counter
import json
from pathlib import Path

from .catalog import connect
from .schema import NAMED_FAMILIES, SIDEROPHORE_FAMILIES

CANONICAL_COMPOUNDS_PATH = Path(__file__).with_name("models_data") / "canonical_compounds_v2.json"

_CANONICAL_CACHE: dict[str, dict] | None = None


def load_canonical_compounds() -> dict[str, dict]:
    global _CANONICAL_CACHE
    if _CANONICAL_CACHE is None:
        if not CANONICAL_COMPOUNDS_PATH.is_file():
            raise ValueError(f"Bundled canonical compounds table missing at {CANONICAL_COMPOUNDS_PATH}")
        _CANONICAL_CACHE = json.loads(CANONICAL_COMPOUNDS_PATH.read_text(encoding="utf-8"))
    return _CANONICAL_CACHE


def _activity_from_role(sys_call: dict) -> str:
    corrected_role = sys_call["corrected_role"]
    mapping = {
        "producer_and_uptake": "biosynthesis_and_uptake",
        "producer_only": "biosynthesis_only",
        "uptake_only": "specific_uptake_only",
        "uptake_supported_biosynthesis_unknown": "uptake_observed_biosynthesis_uncertain",
    }
    if corrected_role in mapping:
        return mapping[corrected_role]
    obs_syn = int(sys_call.get("observed_biosyn_genes") or 0)
    obs_up = int(sys_call.get("observed_uptake_genes") or 0)
    if obs_syn > 0 and obs_up > 0:
        return "biosynthesis_and_uptake_partial_assembly"
    if obs_syn > 0:
        return "biosynthesis_fragment_observed"
    if obs_up > 0:
        return "uptake_observed_assembly_incomplete"
    return corrected_role


def _query_db_bgc_products(db_path: Path, bgc_accessions: set[str]) -> dict[str, list[dict]]:
    if not bgc_accessions:
        return {}
    out: dict[str, list[dict]] = {}
    with connect(db_path) as db:
        placeholders = ",".join("?" for _ in bgc_accessions)
        rows = db.execute(
            f"""
            SELECT pl.accession, c.compound_id, c.preferred_name, c.isomeric_smiles, c.inchikey,
                   c.molecular_formula, round(c.average_mass, 3) AS average_mass,
                   c.preferred_ligand, c.preferred_route
            FROM product_link pl
            JOIN compound c USING(compound_id)
            WHERE pl.match_type = 'exact' AND pl.accession IN ({placeholders})
            ORDER BY pl.accession, pl.product_number
            """,
            sorted(bgc_accessions),
        ).fetchall()
        for r in rows:
            out.setdefault(r["accession"], []).append(dict(r))
    return out


def _query_db_family_congeners(db_path: Path, families: set[str], max_per_family: int = 12) -> dict[str, list[dict]]:
    if not families:
        return {}
    out: dict[str, list[dict]] = {}
    with connect(db_path) as db:
        for fam in sorted(families):
            rows = db.execute(
                """
                SELECT c.compound_id, c.preferred_name, c.isomeric_smiles, c.inchikey,
                       c.molecular_formula, round(c.average_mass, 3) AS average_mass,
                       c.preferred_ligand, c.preferred_route,
                       MAX(CASE WHEN cw.strength='exact' THEN 2 ELSE 1 END) AS str_rank
                FROM crosswalk cw
                JOIN entry e USING(entry_id)
                JOIN compound c USING(compound_id)
                WHERE cw.family = ?
                GROUP BY c.compound_id
                ORDER BY str_rank DESC, c.n_products DESC, c.n_reports DESC, c.preferred_name
                LIMIT ?
                """,
                (fam, max_per_family),
            ).fetchall()
            out[fam] = [dict(r) for r in rows]
    return out


def annotate_genome_compounds(
    genome_id: str,
    gene_rows: list[dict],
    cluster_rows: list[dict],
    system_rows: list[dict],
    *,
    db_path: Path | None = None,
    include_congeners: bool = False,
) -> list[dict]:
    """Produce predicted siderophore compound annotations for a single genome or proteome."""
    canonical = load_canonical_compounds()
    active_systems = [
        r for r in system_rows
        if r["corrected_role"] != "absent"
        and (r["corrected_role"] != "insufficient_evidence" or r.get("naive_role", "absent") != "absent")
    ]
    compounds_out: list[dict] = []
    seen_keys: set[tuple[str, str]] = set()

    # Collect active genes and clusters per family
    genes_by_fam: dict[str, list[dict]] = {}
    bgc_votes_by_cluster: dict[str, Counter[str]] = {}
    for g in gene_rows:
        if g["predicted_role"] in ("biosynthesis", "modification", "export", "specific_uptake"):
            genes_by_fam.setdefault(g["predicted_family"], []).append(g)
            bgc_acc = g.get("ref_bgc_accession") or ""
            lid = g.get("locus_id") or ""
            if bgc_acc.startswith("BGC") and lid and float(g.get("ref_identity") or 0.0) >= 0.50:
                bgc_votes_by_cluster.setdefault(lid, Counter())[bgc_acc] += 1

    clusters_by_fam: dict[str, list[dict]] = {}
    for cl in cluster_rows:
        clusters_by_fam.setdefault(cl["predicted_family"], []).append(cl)

    db_congeners: dict[str, list[dict]] = {}
    if db_path is not None and include_congeners:
        fams_needed = {s["family"] for s in active_systems if s["family"] in NAMED_FAMILIES}
        db_congeners = _query_db_family_congeners(db_path, fams_needed)

    # 1. Named siderophore families resolved via Tier-3 system calls
    for sys_call in active_systems:
        fam = sys_call["family"]
        if fam not in canonical:
            continue
        rep = canonical[fam]
        spec = SIDEROPHORE_FAMILIES.get(fam)
        f_genes = genes_by_fam.get(fam, [])
        f_clusters = clusters_by_fam.get(fam, [])
        gene_labels = [
            g["gene_name"] or g.get("ref_gene") or g["gene_id"]
            for g in f_genes
        ]
        cluster_ids = ",".join(cl["locus_id"] for cl in f_clusters) or sys_call.get("supporting_loci", "")
        activity = _activity_from_role(sys_call)

        row = {
            "genome_id": genome_id,
            "family": fam,
            "biological_activity": activity,
            "compound_id": rep["compound_id"],
            "compound_name": rep["compound_name"],
            "match_level": "canonical_representative",
            "chelator_class": rep["chelator_ligand"] or (spec.chelator_ligand_class if spec else ""),
            "biosynthetic_route": rep["biosynthetic_route"] or (spec.biosynthetic_route if spec else ""),
            "molecular_formula": rep["molecular_formula"],
            "average_mass": rep["average_mass"],
            "inchikey": rep["inchikey"],
            "smiles": rep["smiles"],
            "n_family_structures": rep["n_siderodb_structures"],
            "confidence": sys_call["decision_confidence"],
            "cluster_ids": cluster_ids,
            "supporting_genes": ",".join(gene_labels[:16]),
            "evidence_source": "SideroDB_v2_SQLite" if db_path is not None else "SideroDB_v2_canonical_index",
        }
        compounds_out.append(row)
        seen_keys.add((fam, rep["compound_id"]))

        # Annotate cluster rows with primary representative compound metadata
        for cl in f_clusters:
            cl["predicted_compound_id"] = rep["compound_id"]
            cl["predicted_compound_name"] = rep["compound_name"]
            cl["chelator_class"] = row["chelator_class"]

        if include_congeners:
            congener_list = db_congeners.get(fam) or rep.get("top_congeners", [])
            for cg in congener_list:
                cid = cg["compound_id"]
                if (fam, cid) in seen_keys:
                    continue
                seen_keys.add((fam, cid))
                compounds_out.append({
                    "genome_id": genome_id,
                    "family": fam,
                    "biological_activity": activity,
                    "compound_id": cid,
                    "compound_name": cg.get("preferred_name") or cg.get("compound_name", ""),
                    "match_level": "family_congener",
                    "chelator_class": cg.get("preferred_ligand") or row["chelator_class"],
                    "biosynthetic_route": cg.get("preferred_route") or row["biosynthetic_route"],
                    "molecular_formula": cg.get("molecular_formula", ""),
                    "average_mass": cg.get("average_mass", ""),
                    "inchikey": cg.get("inchikey", ""),
                    "smiles": cg.get("isomeric_smiles", ""),
                    "n_family_structures": rep["n_siderodb_structures"],
                    "confidence": round(float(sys_call["decision_confidence"]) * 0.85, 4),
                    "cluster_ids": cluster_ids,
                    "supporting_genes": ",".join(gene_labels[:16]),
                    "evidence_source": "SideroDB_v2_SQLite" if db_path is not None else "SideroDB_v2_canonical_index",
                })

    # 2. Direct MIBiG BGC exact product linkage (especially valuable for rare / other_family clusters)
    if db_path is not None and bgc_votes_by_cluster:
        candidate_bgcs = {cnt.most_common(1)[0][0] for cnt in bgc_votes_by_cluster.values()}
        bgc_products = _query_db_bgc_products(db_path, candidate_bgcs)
        cl_by_id = {cl["locus_id"]: cl for cl in cluster_rows}
        for lid, votes in sorted(bgc_votes_by_cluster.items()):
            top_bgc, n_votes = votes.most_common(1)[0]
            cl = cl_by_id.get(lid)
            if cl is None or (n_votes < 2 and cl["n_genes"] >= 3):
                continue
            for prod in bgc_products.get(top_bgc, []):
                cid = prod["compound_id"]
                fam = cl["predicted_family"]
                if any(existing["compound_id"] == cid for existing in compounds_out):
                    continue
                act = (
                    "biosynthesis_and_uptake" if (cl["n_biosynthesis"] > 0 and cl["n_specific_uptake"] > 0)
                    else ("biosynthesis_only" if cl["n_biosynthesis"] > 0 else "specific_uptake_only")
                )
                if not cl.get("predicted_compound_id"):
                    cl["predicted_compound_id"] = cid
                    cl["predicted_compound_name"] = prod["preferred_name"]
                    cl["chelator_class"] = prod["preferred_ligand"]
                compounds_out.append({
                    "genome_id": genome_id,
                    "family": fam,
                    "biological_activity": act,
                    "compound_id": cid,
                    "compound_name": prod["preferred_name"],
                    "match_level": f"mibig_exact_product:{top_bgc}",
                    "chelator_class": prod["preferred_ligand"],
                    "biosynthetic_route": prod["preferred_route"] or cl["system_class"],
                    "molecular_formula": prod["molecular_formula"],
                    "average_mass": prod["average_mass"],
                    "inchikey": prod["inchikey"],
                    "smiles": prod["isomeric_smiles"],
                    "n_family_structures": 1,
                    "confidence": cl["mean_role_confidence"],
                    "cluster_ids": lid,
                    "supporting_genes": cl["gene_ids"],
                    "evidence_source": f"SideroDB_v2_SQLite({top_bgc})",
                })

    # 3. Open-set / unclassified siderophore clusters (`other_family` or `substrate_ambiguous`) without exact BGC product
    for cl in cluster_rows:
        if cl.get("predicted_compound_id"):
            continue
        fam = cl["predicted_family"]
        if fam in ("other_family", "substrate_ambiguous"):
            act = (
                "biosynthesis_and_uptake" if (cl["n_biosynthesis"] > 0 and cl["n_specific_uptake"] > 0)
                else ("biosynthesis_only" if cl["n_biosynthesis"] > 0 else "specific_uptake_only")
            )
            label = (
                "Unclassified siderophore BGC product"
                if fam == "other_family"
                else "Xenosiderophore (substrate family unresolved)"
            )
            cl["predicted_compound_id"] = ""
            cl["predicted_compound_name"] = label
            cl["chelator_class"] = "unresolved"
            compounds_out.append({
                "genome_id": genome_id,
                "family": fam,
                "biological_activity": act,
                "compound_id": "",
                "compound_name": label,
                "match_level": "open_set_unresolved",
                "chelator_class": "unresolved",
                "biosynthetic_route": cl["system_class"],
                "molecular_formula": "",
                "average_mass": "",
                "inchikey": "",
                "smiles": "",
                "n_family_structures": 0,
                "confidence": cl["mean_role_confidence"],
                "cluster_ids": cl["locus_id"],
                "supporting_genes": cl["gene_ids"],
                "evidence_source": "open_set_gate",
            })

    return compounds_out
