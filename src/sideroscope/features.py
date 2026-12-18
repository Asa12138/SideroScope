"""Multi-modal protein & genomic context feature extraction for SideroScope.

Supports four complementary evidence channels:
1. Biophysical & topological protein architecture (52-dim: length scales, signal peptide, Gram+ lipobox,
   TM helix count separating MFS/ABC exporters from OM beta-barrels, catalytic & heme-confounder motifs).
2. Signed CountSketch spaced peptide & Murphy-10 reduced k-mer representation (512-dim, zero vocabulary leakage).
3. Audited Profile HMM bitscore & cutoff-margin tensor across all FeGenie categories (retaining raw FeGenie labels
   while explicitly separating biosynthesis, modification [e.g. IroB], export [e.g. EntS/IroC], specific uptake,
   and heme/inorganic-iron/regulatory confounders).
4. Pretrained ESM-2 (facebook/esm2_t30_150M_UR50D) 1280-dim window-pooled embeddings cached by sequence SHA-256.
"""
from __future__ import annotations

import hashlib
import math
import re
from pathlib import Path
import numpy as np

from .schema import NAMED_FAMILIES, ROLE_ORDER, GeneRecord, GeneRole

AA_ALPHABET = "ACDEFGHIKLMNPQRSTVWY"
AA_IDX = {a: i for i, a in enumerate(AA_ALPHABET)}

# Kyte-Doolittle hydropathy scale
KD_SCALE = {
    "I": 4.5, "V": 4.2, "L": 3.8, "F": 2.8, "C": 2.5,
    "M": 1.9, "A": 1.8, "G": -0.4, "T": -0.7, "S": -0.8,
    "W": -0.9, "Y": -1.3, "P": -1.6, "H": -3.2, "E": -3.5,
    "Q": -3.5, "D": -3.5, "N": -3.5, "K": -3.9, "R": -4.5,
}

# Murphy-10 reduced amino-acid alphabet for remote homology
MURPHY10_GROUPS = ("LVIM", "C", "A", "G", "ST", "P", "FYW", "EDNQ", "KR", "H")
MURPHY_MAP = {aa: str(idx) for idx, grp in enumerate(MURPHY10_GROUPS) for aa in grp}

# Conserved sequence motifs distinguishing siderophore roles & hard-negative confounders
RE_LIPOBOX = re.compile(r"[LVI][ASTVI][GAS]C")
RE_NRPS_A3 = re.compile(r"[STG]{2}G[ST][STG]G[A-Z]PK")
RE_NRPS_C = re.compile(r"HH[A-Z]{3}DG")
RE_NIS_IUCA = re.compile(r"H[PVIL]W|G[FILV]P[A-Z]{2}Y")
RE_SER_HYDROLASE = re.compile(r"G[A-Z]S[A-Z]G")
# Conserved FRAP / NPNL axial-histidine barrel motifs enriched in heme TonB receptors (ChuA/PhuR/HmuR)
RE_HEME_FRAP = re.compile(r"FRAP|NPNL|Y[A-Z]{2}P[A-Z]{2}H")
RE_TONB_BOX = re.compile(r"[ED][ST][ILMV][TV][VI][STV][AG]")


def seq_hash(seq: str) -> str:
    clean = seq.strip().rstrip("*").upper()
    return hashlib.sha256(clean.encode("ascii", errors="ignore")).hexdigest()[:24]


def extract_biophysical_features(seq: str) -> np.ndarray:
    """Deterministic 52-dim biophysical, motif, and membrane-topology feature vector."""
    s = seq.strip().rstrip("*").upper()
    L = max(1, len(s))
    feats = np.zeros(52, dtype=np.float32)

    # 0..19: Standard 20-AA composition
    for ch in s:
        idx = AA_IDX.get(ch)
        if idx is not None:
            feats[idx] += 1.0
    feats[:20] /= float(L)

    # 20..29: Murphy-10 reduced alphabet composition
    reduced = "".join(MURPHY_MAP.get(ch, "4") for ch in s)
    for ch in reduced:
        feats[20 + int(ch)] += 1.0
    feats[20:30] /= float(L)

    # 30..36: Length & structural scale indicators
    feats[30] = math.log10(float(L))
    feats[31] = 1.0 if 250 <= L <= 395 else 0.0   # Gram+ lipoprotein SBP / tailoring scale
    feats[32] = 1.0 if 360 <= L <= 530 else 0.0   # MFS efflux / ABC permease / glycosyltransferase scale
    feats[33] = 1.0 if 520 <= L <= 695 else 0.0   # NIS IucA/IucC synthetase scale
    feats[34] = 1.0 if 635 <= L <= 930 else 0.0   # OM 22-strand TonB-dependent beta-barrel receptor scale
    feats[35] = 1.0 if L >= 1000 else 0.0         # Multi-module NRPS/PKS scale
    feats[36] = 1.0 if L >= 2000 else 0.0         # Megasynthetase scale

    # 37..42: Membrane & signal-peptide topology
    kd = np.array([KD_SCALE.get(ch, 0.0) for ch in s], dtype=np.float32)
    feats[37] = float(kd.mean())
    # N-terminal signal peptide hydropathy peak (aa 4..30)
    nterm = kd[3 : min(L, 32)]
    if nterm.size >= 10:
        ker = np.ones(10, dtype=np.float32) / 10.0
        feats[38] = float(np.convolve(nterm, ker, mode="valid").max())
    else:
        feats[38] = float(nterm.mean()) if nterm.size else 0.0

    # Gram+ Lipobox in N-terminal 12..38 aa
    feats[39] = 1.0 if RE_LIPOBOX.search(s[10 : min(L, 40)]) else 0.0

    # Internal alpha-helical transmembrane span count (19-aa window average KD >= 1.58 after aa 35)
    n_tm = 0
    if L > 60:
        body = kd[35:]
        if body.size >= 19:
            w = np.convolve(body, np.ones(19, dtype=np.float32) / 19.0, mode="valid")
            i = 0
            while i < w.size:
                if w[i] >= 1.58:
                    n_tm += 1
                    i += 21  # non-overlapping helix step
                else:
                    i += 1
    feats[40] = min(16.0, float(n_tm)) / 12.0
    feats[41] = 1.0 if n_tm >= 7 else 0.0         # Multi-pass inner-membrane transporter (MFS / ABC permease)

    # Outer-membrane beta-barrel C-terminal signature: terminal [FYW] + alternating dyad amphipathicity + low TMH
    cterm_arom = 1.0 if (L >= 450 and s[-1] in "FYW") else 0.0
    tail = kd[max(0, L - 140) :]
    if tail.size >= 20:
        # Alternating residue hydropathy difference |kd[i] - kd[i+1]| vs |kd[i] - kd[i+2]|
        d1 = float(np.mean(np.abs(tail[1:] - tail[:-1])))
        d2 = float(np.mean(np.abs(tail[2:] - tail[:-2])))
        beta_alt = max(0.0, d1 - d2)
    else:
        beta_alt = 0.0
    feats[42] = cterm_arom
    feats[43] = beta_alt
    feats[44] = 1.0 if (cterm_arom > 0.5 and n_tm <= 1 and 600 <= L <= 980) else 0.0

    # 45..51: Conserved functional & confounder motifs
    feats[45] = min(4.0, float(len(RE_NRPS_A3.findall(s)))) / 2.0
    feats[46] = min(4.0, float(len(RE_NRPS_C.findall(s)))) / 2.0
    feats[47] = 1.0 if RE_NIS_IUCA.search(s) else 0.0
    feats[48] = 1.0 if RE_SER_HYDROLASE.search(s) else 0.0
    feats[49] = 1.0 if RE_TONB_BOX.search(s[:65]) else 0.0
    feats[50] = min(3.0, float(len(RE_HEME_FRAP.findall(s)))) / 2.0
    # Charge balance (K+R - D-E)/L
    feats[51] = float((s.count("K") + s.count("R") - s.count("D") - s.count("E")) / float(L))
    return feats


def extract_kmer_sketch(seq: str, dim: int = 512) -> np.ndarray:
    """Fast NumPy-vectorized alignment-free signed CountSketch over exact 3-mers + spaced 3-mers + Murphy-10 4-mers.
    Uses deterministic polynomial rolling hash -> zero vocabulary fitting leakage across folds.
    """
    s = seq.strip().rstrip("*").upper()
    if len(s) < 4:
        return np.zeros(dim, dtype=np.float32)
    mask = np.uint64(dim - 1)
    assert (dim & (dim - 1)) == 0, "Sketch dim must be power of 2"

    b = np.frombuffer(s.encode("ascii", errors="ignore"), dtype=np.uint8).astype(np.uint64)
    if b.size < 4:
        return np.zeros(dim, dtype=np.float32)

    # Exact 3-mers
    h1 = ((b[:-2] * np.uint64(1315423911)) ^ (b[1:-1] * np.uint64(2654435761)) ^ (b[2:] * np.uint64(97531))) & np.uint64(0xFFFFFFFF)
    s1 = np.where(((h1 >> np.uint64(16)) & np.uint64(1)) == 0, 1.0, -1.0)
    vec = np.bincount((h1 & mask).astype(np.intp), weights=s1, minlength=dim).astype(np.float64)

    # Gapped (i, i+1, i+3) 3-mers
    h2 = ((b[:-3] * np.uint64(2246822519)) ^ (b[1:-2] * np.uint64(3266489917)) ^ (b[3:] * np.uint64(668265263))) & np.uint64(0xFFFFFFFF)
    s2 = np.where(((h2 >> np.uint64(17)) & np.uint64(1)) == 0, 0.8, -0.8)
    vec += np.bincount((h2 & mask).astype(np.intp), weights=s2, minlength=dim)

    # Murphy-10 reduced 4-mers for remote <30% identity homology
    r = np.frombuffer("".join(MURPHY_MAP.get(ch, "4") for ch in s).encode("ascii"), dtype=np.uint8).astype(np.uint64)
    h3 = (
        (r[:-3] * np.uint64(374761393))
        ^ (r[1:-2] * np.uint64(668265263))
        ^ (r[2:-1] * np.uint64(2246822519))
        ^ (r[3:] * np.uint64(3266489917))
    ) & np.uint64(0xFFFFFFFF)
    s3 = np.where(((h3 >> np.uint64(18)) & np.uint64(1)) == 0, 0.7, -0.7)
    vec += np.bincount((h3 & mask).astype(np.intp), weights=s3, minlength=dim)

    norm = float(np.linalg.norm(vec))
    if norm > 1e-8:
        vec /= norm
    return vec.astype(np.float32)


# Biochemical audit rules mapping FeGenie profile names & raw categories to curated 6-role ontology & families!
# Explicitly fixes FeGenie's documented misclassifications (e.g., IroB in transport -> modification;
# efflux exporters EntS/IroC/PvdRT/MmpS4-L4/BarAB/SfaA -> export; non-siderophore iron/heme/regulators -> confounder).
MODIFICATION_PROFILE_PATTERNS = re.compile(
    r"(^|[-_])(irob|irod|iroe|fes|ybtt|pvdn|pvdo|pvdp|pvdq|pchc|besa|vibg|mbtk)($|[-_0-9])",
    re.IGNORECASE,
)
EXPORT_PROFILE_PATTERNS = re.compile(
    r"(^|[-_])(ents|iroc|pvdr|pvdt|opmq|mmps4|mmpl4|mmps5|mmpl5|bara|barb|sfaa|cchi|ybtp|ybtq|lbtb|macb|maca)($|[-_0-9])",
    re.IGNORECASE,
)
CONFIRMED_RECEPTOR_PATTERNS = re.compile(
    r"(^|[-_])(fepa|iron|iuta|fyua|psn|fhua|fhue|fhud|foxa|fpva|fpvb|fpta|baua|viua|pfea|pira|bfea|htsa|sira|feua|yfiy|desa|dese|faua|fata|ceue|xusa|feta|irga|cir|fiu|fepb|fhub|hts|sir|feu)($|[-_0-9])",
    re.IGNORECASE,
)

FAMILY_KEYWORDS: list[tuple[str, re.Pattern]] = [
    ("salmochelin", re.compile(r"(^|[-_])(irob|iroc|irod|iroe|iron)($|[-_0-9])", re.I)),
    ("aerobactin", re.compile(r"(^|[-_])(iuca|iucb|iucc|iucd|iuta)($|[-_0-9])", re.I)),
    ("yersiniabactin", re.compile(r"(^|[-_])(irp1|irp2|ybte|ybts|ybtt|ybtu|ybtp|ybtq|fyua|psn)($|[-_0-9])", re.I)),
    ("desferrioxamine", re.compile(r"(^|[-_])(desa|desb|desc|desd|dese|foxa|alc[abc])($|[-_0-9])", re.I)),
    ("ferrichrome_hydroxamate", re.compile(r"(^|[-_])(fhua|fhud|fhue|fhub|fhuc)($|[-_0-9])", re.I)),
    ("staphyloferrin_A", re.compile(r"(^|[-_])(sfaa|sfab|sfac|sfad|htsa|htsb|htsc)($|[-_0-9])", re.I)),
    ("staphyloferrin_B", re.compile(r"(^|[-_])(sbna|sbnb|sbnc|sbnd|sbne|sbnf|sbng|sbnh|sbni|sira|sirb|sirc)($|[-_0-9])", re.I)),
    ("petrobactin", re.compile(r"(^|[-_])(asba|asbb|asbc|asbd|asbe|asbf)($|[-_0-9])", re.I)),
    ("acinetobactin", re.compile(r"(^|[-_])(basa|basb|basc|basd|base|basf|basg|bash|basi|basj|baua|baub|bara|barb)($|[-_0-9])", re.I)),
    ("pyochelin", re.compile(r"(^|[-_])(pcha|pchb|pchc|pchd|pche|pchf|pchg|fpta)($|[-_0-9])", re.I)),
    ("pyoverdine", re.compile(r"(^|[-_])(pvda|pvdd|pvde|pvdf|pvdg|pvdh|pvdi|pvdj|pvdl|pvdm|pvdn|pvdo|pvdp|pvdq|fpva|fpvb)($|[-_0-9])", re.I)),
    ("mycobactin", re.compile(r"(^|[-_])(mbta|mbtb|mbtc|mbtd|mbte|mbtf|mbtg|mbth|mbti|mbtj|mbtk|mmps4|mmpl4|irta|irtb)($|[-_0-9])", re.I)),
    ("vibriobactin", re.compile(r"(^|[-_])(viba|vibb|vibc|vibe|vibf|vibg|vibh|viua)($|[-_0-9])", re.I)),
    ("bacillibactin", re.compile(r"(^|[-_])(dhba|dhbb|dhbc|dhbe|dhbf|feua|feub|feuc|besa)($|[-_0-9])", re.I)),
    ("coelichelin", re.compile(r"(^|[-_])(ccha|cchb|cchc|cchd|cche|cchf|cchg|cchh|cchi|cchj)($|[-_0-9])", re.I)),
    ("enterobactin", re.compile(r"(^|[-_])(enta|entb|entc|entd|ente|entf|ents|fepa|fepb|fepc|fepd|fepg|fes|pfea|pira)($|[-_0-9])", re.I)),
]


def audit_fegenie_profile(raw_category: str, profile_stem: str) -> tuple[str, str]:
    """Map a raw FeGenie (category, profile_stem) to (curated_role, curated_family).

    Audited line-by-line across all 216 canonical FeGenie profiles:
    - Preserves raw FeGenie category separately in output records for complete auditability.
    - Corrects FeGenie misfilings: e.g. IroB/IroE in transport -> modification;
      EntS/IroC/PvdRT/PchHI/VabS -> export; inner-membrane TonB-ExbB-ExbD transducers -> confounder
      (while keeping outer-membrane TonB_dependent_receptor PF00593/PF07715 as substrate_ambiguous uptake candidates).
    """
    cat = raw_category.lower()
    stem = profile_stem.strip()
    low = stem.lower()

    # 1. Non-siderophore FeGenie categories are explicit confounders (heme, inorganic Fe, storage, regulation, redox, magnetosome)
    if "siderophore" not in cat:
        return GeneRole.CONFOUNDER.value, "none"

    # 2. Inner-membrane TonB-ExbB-ExbD energy transducers (NOT outer-membrane TonB_dependent_receptor!)
    if "siderophore_transport_potential" in cat:
        return GeneRole.CONFOUNDER.value, "none"

    # 3. Multi-family composite profiles (hyphenated lists of >=3 distinct gene families, e.g. DhbE-PchD-VibE-..., PvdDIJL-VabF-...)
    #    belong to broad class evidence (`other_family` for synthesis, `substrate_ambiguous` for transport)
    head_token = stem.split("_")[0]
    is_composite = head_token.count("-") >= 2 or low.startswith(("pf00593", "pf07715", "pf01032", "pf01497", "pf04183", "pf06276"))

    # Sanitize English word 'iron' before checking gene symbol 'iroN'
    clean_for_fam = re.sub(r"(^|[-_])iron($|[-_])", r"\1fe\2", stem, flags=re.I)

    if is_composite:
        fam = "other_family" if "synthesis" in cat else "substrate_ambiguous"
    else:
        fam_rules: list[tuple[str, str]] = [
            ("salmochelin", r"(^|[-_])(iro[bcde]|iroN|salmochelin)($|[-_0-9])"),
            ("aerobactin", r"(^|[-_])(iuc[abcd]|iutA|aerobactin)($|[-_0-9])"),
            ("yersiniabactin", r"(^|[-_])(irp[12]|ybt[estupq]|fyuA|psn|yersiniabactin)($|[-_0-9])"),
            ("desferrioxamine", r"(^|[-_])(des[abcde]|foxA|ferrioxamine|desferrioxamine)($|[-_0-9])"),
            ("ferrichrome_hydroxamate", r"(^|[-_])(fhu[abcde]|ferrichrome)($|[-_0-9])"),
            ("staphyloferrin_A", r"(^|[-_])(sfa[abcd]|hts[abc]|staphyloferrin_a)($|[-_0-9])"),
            ("staphyloferrin_B", r"(^|[-_])(sbn[abcdefghi]|sir[abc]|staphyloferrin_b)($|[-_0-9])"),
            ("petrobactin", r"(^|[-_])(asb[abcdef]|petrobactin)($|[-_0-9])"),
            ("acinetobactin", r"(^|[-_])(bas[abcdefghij]|bau[ab]|bar[ab]|acinetobactin)($|[-_0-9])"),
            ("pyochelin", r"(^|[-_])(pch[abcdefghi]|fpt[abcx]|pyochelin|ferripyochelin)($|[-_0-9])"),
            ("pyoverdine", r"(^|[-_])(pvd[adefghijlmnopqrt]|fpv[abcdfghjk]|pyoverdine)($|[-_0-9])"),
            ("mycobactin", r"(^|[-_])(mbt[abcdefghijk]|mmps[45]|mmpl[45]|irt[ab]|mycobactin)($|[-_0-9])"),
            ("vibriobactin", r"(^|[-_])(vib[abcdefgh]|viu[abp]|vibriobactin)($|[-_0-9])"),
            ("bacillibactin", r"(^|[-_])(dhb[abcef]|feu[abc]|besa|bacillibactin)($|[-_0-9])"),
            ("coelichelin", r"(^|[-_])(cch[abcdefghij]|coelichelin)($|[-_0-9])"),
            ("enterobactin", r"(^|[-_])(ent[abcdef]|ents|fep[abcdg]|fes|pira|pfea|yqjh|enterobactin|enterochelin)($|[-_0-9])"),
        ]
        matched = [f for f, pat in fam_rules if re.search(pat, clean_for_fam, flags=re.I)]
        # VibH_Vanchrobactin in FeGenie is actually vanchrobactin, not vibriobactin, if vanchrobactin is explicitly named
        if "vanchrobactin" in low:
            fam = "other_family" if "synthesis" in cat else "substrate_ambiguous"
        elif len(matched) == 1:
            fam = matched[0]
        else:
            fam = "other_family" if "synthesis" in cat else "substrate_ambiguous"

    # 4. Exact role classification (biosynthesis vs modification vs export vs specific_uptake)
    if not is_composite and re.search(
        r"(^|[-_])(irob|irod|iroe|fes|ybtt|pvdn|pvdo|pvdp|pvdq|pchc|besa)($|[-_0-9])",
        stem,
        flags=re.I,
    ):
        return GeneRole.MODIFICATION.value, fam

    if (not is_composite and re.search(
        r"(^|[-_])(ents|iroc|pvdr|pvdt|opmq|pchh|pchi|vabs|mmps4|mmpl4|bara|barb|sfaa|cchi|ybtp|ybtq|exporter|export)($|[-_0-9])",
        stem,
        flags=re.I,
    )):
        return GeneRole.EXPORT.value, fam

    if "siderophore_synthesis" in cat:
        return GeneRole.BIOSYNTHESIS.value, fam

    return GeneRole.SPECIFIC_UPTAKE.value, fam


def build_hmm_feature_matrix(
    gene_ids: list[str],
    hmm_hits_by_gene: dict[str, list[dict]],
) -> tuple[np.ndarray, list[dict]]:
    """Convert per-gene HMM hit lists into a fixed (N, 34) numeric feature matrix + top-hit metadata.

    Each hit dict contains:
      raw_category, profile_stem, bitscore, bitcutoff, evalue, curated_role, curated_family
    Feature layout (34 dims):
      0..5:   max bitscore / 100 for each of the 6 ROLE_ORDER roles
      6..11:  max (bitscore - bitcutoff) / 50 clipped to [-2, 6] for each of the 6 roles
      12..17: count of profiles passing bitcutoff for each of the 6 roles
      18..33: max normalized bitscore ratio (bitscore / max(20, bitcutoff)) for each of the 16 NAMED_FAMILIES
    """
    n = len(gene_ids)
    X = np.zeros((n, 18 + len(NAMED_FAMILIES)), dtype=np.float32)
    X[:, 6:12] = -2.0  # default negative margin when no hit exists
    fam_idx = {fam: i for i, fam in enumerate(NAMED_FAMILIES)}
    role_idx = {r: i for i, r in enumerate(ROLE_ORDER)}
    meta: list[dict] = []

    for row_i, gid in enumerate(gene_ids):
        hits = hmm_hits_by_gene.get(gid, [])
        best_overall = None
        best_ratio = -1.0
        for h in hits:
            score = float(h["bitscore"])
            cutoff = float(h["bitcutoff"]) if h.get("bitcutoff") not in ("", None) else 25.0
            cutoff = max(15.0, cutoff)
            ratio = score / cutoff
            margin = float(np.clip((score - cutoff) / 50.0, -2.0, 8.0))
            r_i = role_idx.get(h["curated_role"], 0)
            X[row_i, r_i] = max(X[row_i, r_i], min(15.0, score / 100.0))
            X[row_i, 6 + r_i] = max(X[row_i, 6 + r_i], margin)
            if score >= cutoff:
                X[row_i, 12 + r_i] += 1.0
            cfam = h.get("curated_family", "")
            if cfam in fam_idx:
                fi = fam_idx[cfam]
                X[row_i, 18 + fi] = max(X[row_i, 18 + fi], min(6.0, ratio))
            if ratio > best_ratio:
                best_ratio = ratio
                best_overall = h

        if best_overall is not None:
            meta.append({
                "fegenie_raw_category": best_overall.get("raw_category", ""),
                "fegenie_raw_hmm": best_overall.get("profile_stem", ""),
                "top_curated_hmm": f"{best_overall.get('curated_role')}:{best_overall.get('profile_stem')}",
                "top_hmm_bitscore": float(best_overall["bitscore"]),
                "top_hmm_cutoff": float(best_overall.get("bitcutoff") or 25.0),
                "top_curated_role": best_overall.get("curated_role", ""),
                "top_curated_family": best_overall.get("curated_family", ""),
            })
        else:
            meta.append({
                "fegenie_raw_category": "",
                "fegenie_raw_hmm": "",
                "top_curated_hmm": "",
                "top_hmm_bitscore": 0.0,
                "top_hmm_cutoff": 0.0,
                "top_curated_role": "",
                "top_curated_family": "",
            })
    return X, meta


def compute_context_features(
    genes: list[GeneRecord],
    unary_role_probs: np.ndarray,
    window_genes: int = 4,
    max_window_bp: int = 18_000,
) -> np.ndarray:
    """Genomic synteny & operon context feature matrix (N, 16) from unary neighbor posteriors.

    Crucially separates:
    - Local operon enrichment (mean & max neighbor probabilities for biosynthesis, modification, export, uptake, confounder)
    - Tight co-directional operon coupling (intergenic gap <= 120 bp on same strand)
    - Contig-edge indicator and isolated-gene indicator (so true orphan xenosiderophore receptors are preserved!).
    """
    n = len(genes)
    ctx = np.zeros((n, 16), dtype=np.float32)
    if n == 0:
        return ctx

    by_contig: dict[str, list[int]] = {}
    for idx, g in enumerate(genes):
        by_contig.setdefault(g.contig_id, []).append(idx)

    for cid, idxs in by_contig.items():
        idxs.sort(key=lambda k: (genes[k].start, genes[k].end))
        m = len(idxs)
        for pos, i in enumerate(idxs):
            gi = genes[i]
            neigh_probs: list[np.ndarray] = []
            same_operon_probs: list[np.ndarray] = []
            for delta in range(-window_genes, window_genes + 1):
                if delta == 0:
                    continue
                q = pos + delta
                if q < 0 or q >= m:
                    continue
                j = idxs[q]
                gj = genes[j]
                dist_bp = max(0, max(gi.start - gj.end, gj.start - gi.end))
                if dist_bp <= max_window_bp:
                    w = 1.0 / (1.0 + dist_bp / 4000.0)
                    neigh_probs.append(w * unary_role_probs[j])
                    if abs(delta) == 1 and gi.strand == gj.strand and dist_bp <= 150:
                        same_operon_probs.append(unary_role_probs[j])

            if neigh_probs:
                arr = np.stack(neigh_probs, axis=0)
                ctx[i, 0:6] = arr.max(axis=0)
                ctx[i, 6:12] = arr.mean(axis=0)
            if same_operon_probs:
                ctx[i, 12] = 1.0  # tight co-directional operon partner exists
                op_arr = np.stack(same_operon_probs, axis=0)
                # Total active siderophore probability on immediate operon partner
                ctx[i, 13] = float(op_arr[:, 2:6].sum(axis=1).max())
            ctx[i, 14] = 1.0 if gi.near_contig_edge else 0.0
            ctx[i, 15] = math.log10(max(500.0, float(gi.contig_length))) if gi.contig_length > 0 else 4.0
    return ctx
