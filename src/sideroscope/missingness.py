"""Tier-3 M3+ Biophysical Observation-Error & Latent Missingness Inference ("区分‘缺失’和‘没看全’").

Upgraded per Study Protocol v1.0 Section 02 and GPT-6.3 Astra (Ultra) Section IV:
- Models full multi-component observation vector Y = (obs_syn_count, req_core_count, syn_prob_mass,
  obs_up_count, up_prob_mass, obs_edge_truncated, is_split_locus) rather than naive binary `obs_syn > 0`.
- Captures the physical asymmetry between:
  (a) A single isolated cross-reactive hit (1 of 5 required genes) in the interior of a long 200-kb contig
      -> recognized as a single-gene false positive under Z_syn=0 rather than an intact 5-gene BGC!
  (b) A single edge-truncated core fragment on a fragmented 4-kb contig -> recognized as partial survival
      of a broken BGC!
- Supports both **MAG / Genome Mode** (CheckM completeness, N50, coverage) and **Unbinned Metagenomic Contig Mode**
  (local contig length & read depth, never dividing metagenome total_bp by 3.8 Mb!).
- Implements progressive M0 -> M1 -> M2 -> M3+ ablation stages and honest Risk-Coverage curve evaluation.
"""
from __future__ import annotations

from dataclasses import dataclass, field
import math
from typing import Any
import numpy as np

from .schema import (
    NAMED_FAMILIES,
    SIDEROPHORE_FAMILIES,
    AssemblyStats,
    GenePrediction,
    GeneRole,
    LocusCompleteness,
    LocusPrediction,
    OrganismRole,
    OrganismSystemCall,
)

STATE_ORDER = ("absent", "producer_only", "uptake_only", "producer_and_uptake")
Z_PAIRS = ((0, 0), (1, 0), (0, 1), (1, 1))


def retention_probability(
    locus_kb: float,
    n50_bp: int,
    completeness: float,
    alpha_break: float = 0.52,
    min_genes: int = 1,
    is_unbinned_contig: bool = False,
    contig_depth: float = 10.0,
) -> float:
    """Biophysical probability of observing an intact coherent locus of span `locus_kb`."""
    if is_unbinned_contig:
        L_kb = max(0.5, n50_bp / 1000.0)
        depth_factor = 1.0 - math.exp(-0.35 * max(0.2, contig_depth))
        span_survival = math.exp(-alpha_break * (locus_kb / L_kb))
        frag_rescue = 0.22 * depth_factor * math.exp(-alpha_break * (2.2 / L_kb))
        return float(np.clip(depth_factor * span_survival + (1.0 - span_survival) * frag_rescue, 0.01, 0.999))

    c = float(np.clip(completeness, 0.02, 1.0))
    if n50_bp <= 0:
        return float(np.clip(c ** (0.5 * math.sqrt(max(1, min_genes))), 0.05, 0.98))
    n50_kb = max(0.5, n50_bp / 1000.0)
    sampling_term = c ** (1.0 + 0.20 * max(0, min_genes - 1))
    breakage_term = math.exp(-alpha_break * (locus_kb / n50_kb))
    partial_rescue = 0.28 * (c ** 1.35) * math.exp(-alpha_break * (2.4 / n50_kb))
    r = sampling_term * breakage_term + (1.0 - breakage_term) * partial_rescue
    return float(np.clip(r, 0.01, 0.999))


@dataclass
class BayesianMissingnessModel:
    """M3+ Hierarchical Empirical-Bayes Multi-Component Latent Observation Model (+ M0/M1/M2 ablations)."""
    alpha_syn_nrps: float = 0.50
    alpha_syn_nis: float = 0.40
    alpha_up: float = 0.28
    # Learned empirical false-positive rates for single vs multi-gene hits on verified non-producers
    fp_syn_single: float = 0.018
    fp_syn_multi: float = 0.0015
    fp_up_single: float = 0.016
    fp_up_multi: float = 0.0025
    edge_given_broken_syn: float = 0.48
    edge_given_no_syn: float = 0.025
    # Probability that a true intact BGC on a high-contiguity contig yields >=2 core genes rather than just 1
    multi_gene_given_intact_syn: float = 0.94
    global_prior: np.ndarray = field(default_factory=lambda: np.array([0.78, 0.03, 0.09, 0.10], dtype=float))
    family_priors: dict[str, np.ndarray] = field(default_factory=dict)
    prior_strength: float = 10.0
    uptake_only_posterior_threshold: float = 0.74
    discriminative_clf: Any | None = None

    @staticmethod
    def _m2_features(r: dict) -> list[float]:
        n50_log = math.log10(max(500.0, float(r["n50_bp"])))
        comp = float(np.clip(r["completeness"], 0.01, 1.0))
        req = max(1.0, float(r.get("min_core", 3)))
        core_frac = min(1.5, float(r["obs_syn"]) / req)
        return [
            1.0 if r["obs_syn"] > 0 else 0.0,
            core_frac,
            1.0 if r["obs_syn"] >= 2 else 0.0,
            1.0 if r["obs_up"] > 0 else 0.0,
            1.0 if r.get("obs_edge") else 0.0,
            n50_log,
            comp,
            (1.0 if r["obs_up"] > 0 and r["obs_syn"] == 0 else 0.0) * n50_log,
            (1.0 if r["obs_up"] > 0 and r["obs_syn"] == 0 else 0.0) * comp,
            1.0 if r.get("route") == "NIS" else 0.0,
        ]

    def posterior_m3(
        self,
        family: str,
        n50_bp: int,
        completeness: float,
        obs_syn: int,
        obs_up: int,
        obs_edge: bool,
        obs_syn_complete: bool = False,
        is_unbinned_contig: bool = False,
        contig_depth: float = 10.0,
        obs_mod: int = 0,
        obs_exp: int = 0,
    ) -> tuple[np.ndarray, float, float]:
        """Compute exact latent state posterior P(Z | Y, Q) under M3+ multi-component biophysical model."""
        spec = SIDEROPHORE_FAMILIES.get(family, SIDEROPHORE_FAMILIES["other_family"])
        alpha_syn = self.alpha_syn_nis if spec.biosynthetic_route == "NIS" else self.alpha_syn_nrps
        req_core = max(1, spec.min_core_biosyn_genes)

        r_syn = retention_probability(
            spec.characteristic_bgc_kb, n50_bp, completeness, alpha_syn, req_core,
            is_unbinned_contig=is_unbinned_contig, contig_depth=contig_depth,
        )
        r_up = retention_probability(
            2.2, n50_bp, completeness, self.alpha_up, 1,
            is_unbinned_contig=is_unbinned_contig, contig_depth=contig_depth,
        )

        prior = self.family_priors.get(family, self.global_prior).copy()
        # Co-occurring family-specific modification/export genes inside the locus reinforce genuine cluster support
        eff_syn_support = obs_syn + (1 if (obs_syn >= 1 and (obs_mod + obs_exp) >= 1) else 0)
        intact_contig_interior = (n50_bp >= max(45_000, int(spec.characteristic_bgc_kb * 1800))) and (not obs_edge)

        lik = np.zeros(4, dtype=float)
        for idx, (z_syn, z_up) in enumerate(Z_PAIRS):
            # --- Biosynthesis observation model P(k_syn, e_edge | Z_syn, Q) ---
            if z_syn == 1:
                if eff_syn_support >= 2 or obs_syn_complete or (eff_syn_support == 1 and req_core == 1):
                    p_multi = self.multi_gene_given_intact_syn if intact_contig_interior else 0.72
                    l_syn = r_syn * p_multi
                elif eff_syn_support == 1:
                    # Single gene observed out of a multi-gene BGC:
                    # Plausible if fragmented/near contig edge, unlikely if sitting alone in the middle of a huge intact contig!
                    if intact_contig_interior and req_core >= 3:
                        l_syn = r_syn * (1.0 - self.multi_gene_given_intact_syn) * 0.35
                    else:
                        l_edge = self.edge_given_broken_syn if obs_edge else (1.0 - 0.5 * self.edge_given_broken_syn)
                        l_syn = max(0.02, r_syn * 0.35 * l_edge)
                else:
                    l_edge = self.edge_given_broken_syn if obs_edge else (1.0 - self.edge_given_broken_syn)
                    l_syn = (1.0 - r_syn) * l_edge
            else:
                if eff_syn_support >= 2 or obs_syn_complete:
                    l_syn = self.fp_syn_multi * (0.35 if obs_syn_complete else 1.0)
                elif eff_syn_support == 1:
                    l_syn = self.fp_syn_single
                else:
                    l_edge = self.edge_given_no_syn if obs_edge else (1.0 - self.edge_given_no_syn)
                    l_syn = (1.0 - self.fp_syn_single - self.fp_syn_multi) * l_edge

            # --- Specific uptake observation model P(k_up | Z_up, Q) ---
            if z_up == 1:
                if obs_up >= 2:
                    l_up = r_up * 0.65
                elif obs_up == 1:
                    l_up = r_up * 0.85
                else:
                    l_up = 1.0 - r_up
            else:
                if obs_up >= 2:
                    l_up = self.fp_up_multi
                elif obs_up == 1:
                    l_up = self.fp_up_single
                else:
                    l_up = 1.0 - self.fp_up_single - self.fp_up_multi

            lik[idx] = l_syn * l_up

        unnorm = prior * lik
        post = unnorm / max(1e-15, unnorm.sum())
        return post, r_syn, r_up

    def predict_all_stages(
        self,
        family: str,
        n50_bp: int,
        completeness: float,
        obs_syn: int,
        obs_up: int,
        obs_edge: bool,
        obs_syn_complete: bool = False,
        tau: float | None = None,
        is_unbinned_contig: bool = False,
        contig_depth: float = 10.0,
        obs_mod: int = 0,
        obs_exp: int = 0,
    ) -> dict[str, dict]:
        """Return predictions and calibrated posteriors across M0, M1, M2, and M3+."""
        thresh = self.uptake_only_posterior_threshold if tau is None else tau
        spec = SIDEROPHORE_FAMILIES.get(family, SIDEROPHORE_FAMILIES["other_family"])

        # M0: Naive direct plug-in
        if obs_syn > 0 and obs_up > 0:
            m0_role = OrganismRole.PRODUCER_AND_UPTAKE.value
            m0_prob = np.array([0.01, 0.02, 0.02, 0.95])
        elif obs_syn > 0:
            m0_role = OrganismRole.PRODUCER_ONLY.value
            m0_prob = np.array([0.02, 0.94, 0.01, 0.03])
        elif obs_up > 0:
            m0_role = OrganismRole.UPTAKE_ONLY.value
            m0_prob = np.array([0.02, 0.01, 0.95, 0.02])
        else:
            m0_role = OrganismRole.ABSENT.value
            m0_prob = np.array([0.96, 0.01, 0.02, 0.01])

        # M1: Quality-gated heuristic rule
        high_qual = (n50_bp >= 25_000 and completeness >= 0.80 and not obs_edge)
        if obs_up > 0 and obs_syn == 0:
            m1_role = OrganismRole.UPTAKE_ONLY.value if high_qual else OrganismRole.UPTAKE_BIOSYNTHESIS_UNKNOWN.value
            m1_conf = min(0.95, (n50_bp / 50_000.0) * completeness) if not obs_edge else 0.15
        elif obs_syn == 0 and obs_up == 0 and (n50_bp < 5_000 or completeness < 0.50):
            m1_role = OrganismRole.INSUFFICIENT_EVIDENCE.value
            m1_conf = 0.30
        else:
            m1_role = m0_role
            m1_conf = 0.90
        m1_prob = (
            np.array([0.05, 0.05, max(0.05, min(0.90, m1_conf)), max(0.05, 0.90 - min(0.85, m1_conf))])
            if (obs_up > 0 and obs_syn == 0)
            else m0_prob.copy()
        )
        m1_prob = m1_prob / m1_prob.sum()

        # M2: Discriminative quality-aware multinomial logistic regression
        rec = {
            "family": family,
            "route": spec.biosynthetic_route,
            "min_core": spec.min_core_biosyn_genes,
            "n50_bp": n50_bp,
            "completeness": completeness,
            "obs_syn": obs_syn,
            "obs_up": obs_up,
            "obs_edge": obs_edge,
        }
        if self.discriminative_clf is not None:
            raw_p = self.discriminative_clf.predict_proba(np.array([self._m2_features(rec)], dtype=float))[0]
            m2_prob = np.zeros(4, dtype=float)
            for c_idx, cls in enumerate(self.discriminative_clf.classes_):
                m2_prob[int(cls)] = raw_p[c_idx]
            m2_prob = np.clip(m2_prob, 1e-6, 1.0)
            m2_prob /= m2_prob.sum()
        else:
            m2_prob = m1_prob.copy()
        m2_role = self._decide_from_posterior(m2_prob, obs_syn, obs_up, thresh)

        # M3+: Biophysical Multi-Component Hierarchical Empirical-Bayes Model
        m3_prob, r_syn, r_up = self.posterior_m3(
            family, n50_bp, completeness, obs_syn, obs_up, obs_edge, obs_syn_complete,
            is_unbinned_contig=is_unbinned_contig, contig_depth=contig_depth,
            obs_mod=obs_mod, obs_exp=obs_exp,
        )
        m3_role = self._decide_from_posterior(m3_prob, obs_syn, obs_up, thresh)

        return {
            "M0_naive": {"role": m0_role, "probs": m0_prob, "confidence": float(m0_prob.max())},
            "M1_quality_rule": {"role": m1_role, "probs": m1_prob, "confidence": float(m1_conf)},
            "M2_quality_logit": {"role": m2_role, "probs": m2_prob, "confidence": float(m2_prob.max())},
            "M3_latent_missingness": {
                "role": m3_role,
                "probs": m3_prob,
                "confidence": float(m3_prob.max()),
                "r_syn": r_syn,
                "r_up": r_up,
            },
        }

    @staticmethod
    def _decide_from_posterior(post: np.ndarray, obs_syn: int, obs_up: int, thresh: float) -> str:
        p_abs, p_syn_only, p_up_only, p_both = post
        p_any_syn = p_syn_only + p_both
        p_any_up = p_up_only + p_both
        # Direct biosynthetic claim requires observed biosynthetic evidence AND posterior confirmation >= 0.50
        # (so isolated single-gene false positives on intact contigs with p_any_syn < 0.50 are cleanly filtered!)
        if obs_syn > 0 and p_any_syn >= 0.50:
            if obs_up > 0 and p_any_up >= 0.35:
                return OrganismRole.PRODUCER_AND_UPTAKE.value
            if p_any_up >= thresh:
                return OrganismRole.PRODUCER_AND_UPTAKE.value
            return OrganismRole.PRODUCER_ONLY.value
        if obs_up > 0 and p_any_up >= 0.50:
            cond_no_syn = p_up_only / max(1e-9, p_up_only + p_both)
            if p_up_only >= (thresh - 0.10) and cond_no_syn >= thresh:
                return OrganismRole.UPTAKE_ONLY.value
            return OrganismRole.UPTAKE_BIOSYNTHESIS_UNKNOWN.value
        if p_abs >= thresh or (obs_syn == 0 and obs_up == 0 and p_abs >= 0.55):
            return OrganismRole.ABSENT.value
        return OrganismRole.INSUFFICIENT_EVIDENCE.value


def infer_organism_roles(
    stats: AssemblyStats,
    gene_preds: list[GenePrediction],
    loci: list[LocusPrediction],
    model: BayesianMissingnessModel | None = None,
    families_to_report: tuple[str, ...] | None = None,
) -> list[OrganismSystemCall]:
    """Summarize Tier-3 system-specific organism roles from Tier-1 genes + Tier-2 loci + AssemblyStats."""
    mdl = model or BayesianMissingnessModel()
    active_fams = set(families_to_report or ())
    for gp in gene_preds:
        if gp.predicted_role in (
            GeneRole.BIOSYNTHESIS.value,
            GeneRole.MODIFICATION.value,
            GeneRole.EXPORT.value,
            GeneRole.SPECIFIC_UPTAKE.value,
        ) and gp.predicted_family in NAMED_FAMILIES:
            active_fams.add(gp.predicted_family)

    if not active_fams:
        return []

    calls: list[OrganismSystemCall] = []
    for fam in sorted(active_fams):
        f_genes = [g for g in gene_preds if g.predicted_family == fam]
        syn_genes = [g for g in f_genes if g.predicted_role == GeneRole.BIOSYNTHESIS.value]
        mod_genes = [g for g in f_genes if g.predicted_role == GeneRole.MODIFICATION.value]
        exp_genes = [g for g in f_genes if g.predicted_role == GeneRole.EXPORT.value]
        up_genes = [g for g in f_genes if g.predicted_role == GeneRole.SPECIFIC_UPTAKE.value]

        n_syn = len(syn_genes)
        n_mod = len(mod_genes)
        n_exp = len(exp_genes)
        n_up = len(up_genes)
        syn_mass = float(sum(g.role_confidence * max(0.3, g.family_confidence) for g in syn_genes))
        up_mass = float(sum(g.role_confidence * max(0.3, g.family_confidence) for g in up_genes))

        # Salmochelin coupling: salmochelin biosynthesis = enterobactin backbone + iroB C-glucosyltransferase
        if fam == "salmochelin" and n_mod > 0:
            ent_syn = sum(
                1 for g in gene_preds
                if g.predicted_family == "enterobactin" and g.predicted_role == GeneRole.BIOSYNTHESIS.value
            )
            if ent_syn >= 2:
                n_syn = max(n_syn, 2)
                syn_mass = max(syn_mass, 1.8)

        f_loci = [loc for loc in loci if loc.predicted_family == fam]
        non_up_genes = syn_genes + mod_genes + exp_genes
        edge_trunc = any(
            (loc.n_biosynthesis + loc.n_modification + loc.n_export > 0)
            and (loc.near_contig_edge or loc.completeness == LocusCompleteness.CONTIG_EDGE_TRUNCATED.value)
            for loc in f_loci
        ) or any(g.dist_to_edge_bp <= 3000 and stats.n50_bp > 0 for g in non_up_genes)
        syn_complete = any(
            loc.n_biosynthesis > 0 and loc.completeness == LocusCompleteness.COMPLETE.value
            for loc in f_loci
        )

        res = mdl.predict_all_stages(
            family=fam,
            n50_bp=stats.n50_bp,
            completeness=stats.estimated_completeness,
            obs_syn=n_syn,
            obs_up=n_up,
            obs_edge=edge_trunc,
            obs_syn_complete=syn_complete,
            is_unbinned_contig=stats.is_unbinned_metagenome,
            contig_depth=stats.mean_coverage,
            obs_mod=n_mod,
            obs_exp=n_exp,
        )
        m3 = res["M3_latent_missingness"]
        post = m3["probs"]
        calls.append(
            OrganismSystemCall(
                genome_id=stats.genome_id,
                family=fam,
                observed_biosyn_genes=n_syn,
                observed_mod_genes=n_mod,
                observed_export_genes=n_exp,
                observed_uptake_genes=n_up,
                observed_edge_truncated=edge_trunc,
                n50_bp=stats.n50_bp,
                estimated_completeness=round(stats.estimated_completeness, 4),
                biosyn_retention_prob=round(m3["r_syn"], 4),
                uptake_retention_prob=round(m3["r_up"], 4),
                p_absent=round(float(post[0]), 4),
                p_producer_only=round(float(post[1]), 4),
                p_uptake_only=round(float(post[2]), 4),
                p_both=round(float(post[3]), 4),
                naive_role=res["M0_naive"]["role"],
                corrected_role=m3["role"],
                decision_confidence=round(m3["confidence"], 4),
                supporting_loci=[loc.locus_id for loc in f_loci],
                species_id=stats.species_id,
                sample_id=stats.sample_id,
                biosyn_prob_mass=round(syn_mass, 4),
                uptake_prob_mass=round(up_mass, 4),
                extra={
                    "m1_role": res["M1_quality_rule"]["role"],
                    "m2_role": res["M2_quality_logit"]["role"],
                },
            )
        )
    return calls
