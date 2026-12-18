"""Tier-2 candidate siderophore locus clustering, system typing, and contig-edge truncation assessment.

Explicitly decouples:
1. System biosynthetic route / structural type (NRPS, NIS, Hybrid, Uptake_Operon, Orphan_Receptor)
2. Family naming (known named family vs other_family vs substrate_ambiguous vs insufficient_evidence)
3. Structural completeness (complete vs contig_edge_truncated vs split_locus vs partial_fragment)
"""
from __future__ import annotations

from collections import Counter

from .schema import (
    NAMED_FAMILIES,
    SIDEROPHORE_FAMILIES,
    GenePrediction,
    GeneRole,
    LocusCompleteness,
    LocusPrediction,
)

ACTIVE_ROLES = {
    GeneRole.BIOSYNTHESIS.value,
    GeneRole.MODIFICATION.value,
    GeneRole.EXPORT.value,
    GeneRole.SPECIFIC_UPTAKE.value,
}


def assemble_loci(
    genome_id: str,
    gene_preds: list[GenePrediction],
    contig_lengths: dict[str, int],
    max_intervening_genes: int = 5,
    max_gap_bp: int = 15_000,
    edge_buffer_bp: int = 3_500,
) -> list[LocusPrediction]:
    """Group active siderophore-related gene calls along contigs into Tier-2 loci."""
    by_contig: dict[str, list[tuple[int, GenePrediction]]] = {}
    ordered_by_contig: dict[str, list[GenePrediction]] = {}
    for gp in gene_preds:
        ordered_by_contig.setdefault(gp.contig_id, []).append(gp)
    for cid, glist in ordered_by_contig.items():
        glist.sort(key=lambda g: (g.start, g.end))
        for idx, gp in enumerate(glist):
            if gp.predicted_role in ACTIVE_ROLES:
                by_contig.setdefault(cid, []).append((idx, gp))

    raw_clusters: list[tuple[str, list[GenePrediction]]] = []
    for cid, active_items in sorted(by_contig.items()):
        cur: list[GenePrediction] = [active_items[0][1]]
        prev_idx = active_items[0][0]
        for idx, gp in active_items[1:]:
            gap_genes = idx - prev_idx - 1
            gap_bp = max(0, gp.start - cur[-1].end)
            if gap_genes <= max_intervening_genes and gap_bp <= max_gap_bp:
                cur.append(gp)
            else:
                raw_clusters.append((cid, cur))
                cur = [gp]
            prev_idx = idx
        raw_clusters.append((cid, cur))

    # First pass: determine family assignments so we can detect split loci across contigs
    prelim: list[dict] = []
    family_contig_biosyn: Counter[str] = Counter()
    for locus_num, (cid, members) in enumerate(raw_clusters, 1):
        lid = f"{genome_id}_LOC{locus_num:03d}"
        for m in members:
            m.locus_id = lid
        role_counts = Counter(m.predicted_role for m in members)
        n_syn = role_counts[GeneRole.BIOSYNTHESIS.value]
        n_mod = role_counts[GeneRole.MODIFICATION.value]
        n_exp = role_counts[GeneRole.EXPORT.value]
        n_up = role_counts[GeneRole.SPECIFIC_UPTAKE.value]

        # Vote family weighted by family_confidence * role_confidence (excluding background/none)
        fam_scores: Counter[str] = Counter()
        for m in members:
            if m.predicted_family and m.predicted_family not in ("none", "insufficient_evidence"):
                w = max(0.05, m.family_confidence * m.role_confidence)
                # Core biosynthesis & modification & specific receptors carry higher specificity than generic export
                if m.predicted_role in (GeneRole.BIOSYNTHESIS.value, GeneRole.MODIFICATION.value, GeneRole.SPECIFIC_UPTAKE.value):
                    w *= 1.25
                fam_scores[m.predicted_family] += w

        if not fam_scores:
            fam = "insufficient_evidence"
            fam_conf = 0.0
        else:
            named_scores = Counter({k: v for k, v in fam_scores.items() if k in NAMED_FAMILIES})
            if named_scores:
                ranked = named_scores.most_common()
                top_fam, top_w = ranked[0]
                named_total = sum(named_scores.values())
                if {"enterobactin", "salmochelin"} <= set(named_scores) and n_mod + n_up > 0:
                    fam = "salmochelin" if n_syn == 0 else "enterobactin"
                else:
                    fam = top_fam
                best_member_conf = max(
                    (m.family_confidence for m in members if m.predicted_family == fam),
                    default=max(m.family_confidence for m in members),
                )
                fam_conf = float(min(1.0, (top_w / max(1e-9, named_total)) * best_member_conf))
                if fam_conf < 0.40:
                    fam = "other_family" if n_syn > 0 else "substrate_ambiguous"
            else:
                top_fam, top_w = fam_scores.most_common()[0]
                fam = top_fam
                fam_conf = float(min(1.0, (top_w / max(1e-9, sum(fam_scores.values()))) * max(m.family_confidence for m in members)))

        # Link Tier-2 operon context back to generic class-level (`other_family` / `substrate_ambiguous`) subunits in the same physical locus
        if fam in NAMED_FAMILIES:
            for m in members:
                if m.predicted_family in ("other_family", "substrate_ambiguous"):
                    m.predicted_family = fam
                    m.family_confidence = round(max(m.family_confidence, fam_conf), 4)

        if n_syn > 0 and fam in SIDEROPHORE_FAMILIES:
            family_contig_biosyn[fam] += 1

        prelim.append({
            "lid": lid,
            "cid": cid,
            "members": members,
            "n_syn": n_syn,
            "n_mod": n_mod,
            "n_exp": n_exp,
            "n_up": n_up,
            "fam": fam,
            "fam_conf": fam_conf,
        })

    loci: list[LocusPrediction] = []
    for item in prelim:
        cid = item["cid"]
        members: list[GenePrediction] = item["members"]
        c_len = contig_lengths.get(cid, 0)
        start = min(m.start for m in members)
        end = max(m.end for m in members)
        near_edge = c_len > 0 and (start - 1 <= edge_buffer_bp or (c_len - end) <= edge_buffer_bp)
        fam = item["fam"]
        n_syn, n_mod, n_exp, n_up = item["n_syn"], item["n_mod"], item["n_exp"], item["n_up"]

        spec = SIDEROPHORE_FAMILIES.get(fam, SIDEROPHORE_FAMILIES["other_family"])
        if n_syn > 0:
            sys_class = spec.biosynthetic_route if spec.biosynthetic_route in ("NRPS", "NIS", "Hybrid") else "BGC_Unclassified"
        elif n_up > 0 and len(members) == 1:
            sys_class = "Orphan_Receptor"
        elif n_up > 0:
            sys_class = "Uptake_Operon"
        else:
            sys_class = "Tailoring_Export"

        flags: list[str] = []
        if cid.startswith("ISOLATED_") and c_len == 0:
            flags.append("no_genomic_coordinates")
        if fam == "other_family":
            flags.append("unknown_family")
        if fam == "substrate_ambiguous":
            flags.append("receptor_substrate_ambiguous")

        # Determine structural completeness independently of family naming
        if n_syn == 0:
            if len(members) == 1 and not near_edge:
                comp = LocusCompleteness.SINGLE_GENE_LOCUS.value
            elif near_edge:
                comp = LocusCompleteness.CONTIG_EDGE_TRUNCATED.value
                flags.append("contig_boundary_truncation")
            else:
                comp = LocusCompleteness.COMPLETE.value
        else:
            req = spec.min_core_biosyn_genes
            if family_contig_biosyn[fam] >= 2 and n_syn < req:
                comp = LocusCompleteness.SPLIT_LOCUS.value
                flags.append("split_across_contigs")
            elif n_syn >= req and not (near_edge and n_syn < req + 1 and (end - start) < spec.characteristic_bgc_kb * 450):
                comp = LocusCompleteness.COMPLETE.value
            elif near_edge:
                comp = LocusCompleteness.CONTIG_EDGE_TRUNCATED.value
                flags.append("contig_boundary_truncation")
            else:
                comp = LocusCompleteness.PARTIAL_FRAGMENT.value
                flags.append("incomplete_core_modules")

        mean_conf = float(sum(m.role_confidence for m in members) / len(members))
        loci.append(
            LocusPrediction(
                genome_id=genome_id,
                locus_id=item["lid"],
                contig_id=cid,
                contig_length=c_len,
                start=start,
                end=end,
                n_genes=len(members),
                n_biosynthesis=n_syn,
                n_modification=n_mod,
                n_export=n_exp,
                n_specific_uptake=n_up,
                system_class=sys_class,
                predicted_family=fam,
                family_confidence=round(item["fam_conf"], 4),
                completeness=comp,
                near_contig_edge=near_edge,
                mean_role_confidence=round(mean_conf, 4),
                gene_ids=[m.gene_id for m in members],
                uncertainty_flags=flags,
            )
        )
    return loci
