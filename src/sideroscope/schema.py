"""Unified three-tier ontology, status codes, and relational evidence records for SideroScope v1.0 & SideroDB v1.0.

Implements the exact methodological specifications of:
- Study Protocol v1.0 (Section 02–08: three-tier linked records, missingness vs absence, D = H_uptake - H_syn,
  Kitagawa-Oaxaca & Shapley counterfactual load decomposition)
- Genome Siderophore Audit & GPT-6.3 Astra (Ultra) Architectural Blueprint:
  * Four-tier evidence grading (A: direct experimental, B: curated locus/Swiss-Prot reviewed,
    C: curated domain/ortholog supervision, U: unverified/conflicting)
  * Multi-axis biochemical sub-roles (separating tailoring/maturation, editing/acylation, and
    hydrolysis/iron-release within `modification`; and diderm TBDR, Bacteroidota XusABC, monoderm SBP,
    and mycolate importers within `specific_uptake`)
  * 26 canonical siderophore systems aligned to SIDERITE v4.0.0 (2025-12-31) + 3 open-set exits
  * Explicit `has_genomic_context` mask and `(sample_id, species_id, family)` ecological unit keys.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from enum import Enum
from typing import Any


class InputStatus(str, Enum):
    """Distinct genome/sample evaluation states (never conflated)."""
    POSITIVE_DETECTED = "positive_detected"
    VALIDATED_NEGATIVE = "validated_negative"       # Valid CDS evaluated, evidence supports absence
    INSUFFICIENT_EVIDENCE = "insufficient_evidence" # Ambiguous / low-confidence / fragmented assembly
    NO_EVALUABLE_CDS = "no_evaluable_cds"           # Valid file format, 0 evaluable ORFs/CDS
    CORRUPT_INPUT = "corrupt_input"                 # Malformed FASTA/GenBank/GFF or invalid coordinates
    RUNTIME_ERROR = "runtime_error"                 # External dependency or execution failure


class EvidenceGrade(str, Enum):
    """Four-level evidence provenance hierarchy for SideroDB v1.0."""
    GRADE_A = "A_direct_experimental"     # ECO:0000269 / direct biochemical, genetic, or structural validation
    GRADE_B = "B_curated_system_reviewed" # Swiss-Prot reviewed or experimentally validated MIBiG locus with explicit gene function
    GRADE_C = "C_ortholog_family_model"   # Curated EC/GO/InterPro/RefSeq complete-operon homolog (training & secondary eval)
    GRADE_U = "U_unverified_or_conflict"  # Uncharacterized flanking ORF or conflicting annotation (excluded from truth)


class GeneRole(str, Enum):
    """Canonical six-class single-gene functional ontology."""
    BIOSYNTHESIS = "biosynthesis"
    MODIFICATION = "modification"
    EXPORT = "export"
    SPECIFIC_UPTAKE = "specific_uptake"
    CONFOUNDER = "confounder_non_siderophore"
    BACKGROUND = "background"


ROLE_ORDER: tuple[str, ...] = (
    GeneRole.BACKGROUND.value,
    GeneRole.CONFOUNDER.value,
    GeneRole.BIOSYNTHESIS.value,
    GeneRole.MODIFICATION.value,
    GeneRole.EXPORT.value,
    GeneRole.SPECIFIC_UPTAKE.value,
)
ROLE_TO_IDX: dict[str, int] = {r: i for i, r in enumerate(ROLE_ORDER)}


class LocusCompleteness(str, Enum):
    """Tier-2 locus structural integrity (decoupled from compound/family naming)."""
    COMPLETE = "complete"
    CONTIG_EDGE_TRUNCATED = "contig_edge_truncated"
    SPLIT_LOCUS = "split_locus"
    PARTIAL_FRAGMENT = "partial_fragment"
    SINGLE_GENE_LOCUS = "single_gene_locus"


class OrganismRole(str, Enum):
    """Tier-3 system-specific organism role distinguishing absence from incomplete observation."""
    PRODUCER_AND_UPTAKE = "producer_and_uptake"
    PRODUCER_ONLY = "producer_only"
    UPTAKE_ONLY = "uptake_only"  # Requires specific uptake AND sufficient power to rule out missed biosynthesis
    UPTAKE_BIOSYNTHESIS_UNKNOWN = "uptake_supported_biosynthesis_unknown"
    ABSENT = "absent"
    INSUFFICIENT_EVIDENCE = "insufficient_evidence"


@dataclass(frozen=True)
class FamilySpec:
    """Canonical siderophore system specification aligned with SIDERITE v4.0.0 (2025-12-31) chemical ontology."""
    family_id: str
    siderite_canonical_name: str
    biosynthetic_route: str          # NRPS | NIS | Hybrid | Xenosiderophore
    chelator_ligand_class: str       # catecholate | hydroxamate | carboxylate | phenolate_thiazoline | mixed
    characteristic_bgc_kb: float     # Typical complete biosynthetic locus span in kb (for truncation survival physics)
    min_core_biosyn_genes: int       # Expected minimum distinct biosynthetic ORFs in complete locus
    aliases: tuple[str, ...] = ()


SIDEROPHORE_FAMILIES: dict[str, FamilySpec] = {
    "enterobactin": FamilySpec(
        "enterobactin", "Enterobactin", "NRPS", "catecholate", 22.0, 4,
        ("enterochelin", "entA", "entB", "entC", "entD", "entE", "entF", "fepA", "pfeA", "pirA", "xusA"),
    ),
    "salmochelin": FamilySpec(
        "salmochelin", "Salmochelin S4", "NRPS", "catecholate", 11.0, 2,
        ("iroB", "iroC", "iroD", "iroE", "iroN", "glucosyl-enterobactin"),
    ),
    "aerobactin": FamilySpec(
        "aerobactin", "Aerobactin", "NIS", "hydroxamate", 11.5, 3,
        ("iucA", "iucB", "iucC", "iucD", "iutA", "chtA"),
    ),
    "yersiniabactin": FamilySpec(
        "yersiniabactin", "Yersiniabactin", "Hybrid", "phenolate_thiazoline", 32.0, 4,
        ("irp1", "irp2", "ybtE", "ybtS", "ybtT", "ybtU", "fyuA", "psn"),
    ),
    "desferrioxamine": FamilySpec(
        "desferrioxamine", "Desferrioxamine B", "NIS", "hydroxamate", 8.5, 3,
        ("deferoxamine", "ferrioxamine", "desA", "desB", "desC", "desD", "desE", "foxA", "fegA"),
    ),
    "ferrichrome_hydroxamate": FamilySpec(
        "ferrichrome_hydroxamate", "Ferrichrome", "NIS", "hydroxamate", 14.0, 3,
        ("coprogen", "rhodotorulic acid", "fhuA", "fhuB", "fhuC", "fhuD", "fhuE", "fcuA", "fitA"),
    ),
    "staphyloferrin_A": FamilySpec(
        "staphyloferrin_A", "Staphyloferrin A", "NIS", "carboxylate", 7.5, 3,
        ("sfaA", "sfaB", "sfaC", "sfaD", "htsA", "htsB", "htsC"),
    ),
    "staphyloferrin_B": FamilySpec(
        "staphyloferrin_B", "Staphyloferrin B", "NIS", "carboxylate", 11.5, 5,
        ("sbnA", "sbnB", "sbnC", "sbnD", "sbnE", "sbnF", "sbnG", "sbnH", "sbnI", "sirA", "sirB", "sirC"),
    ),
    "bacillibactin": FamilySpec(
        "bacillibactin", "Bacillibactin", "NRPS", "catecholate", 13.5, 4,
        ("dhbA", "dhbB", "dhbC", "dhbE", "dhbF", "feuA", "feuB", "feuC", "besA"),
    ),
    "petrobactin": FamilySpec(
        "petrobactin", "Petrobactin", "NIS", "mixed", 9.5, 4,
        ("anthrachelin", "asbA", "asbB", "asbC", "asbD", "asbE", "asbF", "fpuA", "fatB"),
    ),
    "pyoverdine": FamilySpec(
        "pyoverdine", "Pyoverdine", "NRPS", "mixed", 48.0, 5,
        ("pseudobactin", "pvdA", "pvdD", "pvdF", "pvdH", "pvdI", "pvdJ", "pvdL", "fpvA", "fpvB"),
    ),
    "pyochelin": FamilySpec(
        "pyochelin", "Pyochelin", "NRPS", "phenolate_thiazoline", 14.0, 4,
        ("pchA", "pchB", "pchC", "pchD", "pchE", "pchF", "pchG", "fptA"),
    ),
    "acinetobactin": FamilySpec(
        "acinetobactin", "Acinetobactin", "NRPS", "mixed", 20.0, 4,
        ("preacinetobactin", "basA", "basB", "basC", "basD", "basE", "basF", "basG", "bauA"),
    ),
    "vibriobactin": FamilySpec(
        "vibriobactin", "Vibriobactin", "NRPS", "catecholate", 18.0, 4,
        ("vibA", "vibB", "vibC", "vibE", "vibF", "vibH", "viuA", "fvbA"),
    ),
    "mycobactin": FamilySpec(
        "mycobactin", "Mycobactin", "Hybrid", "mixed", 36.0, 5,
        ("carboxymycobactin", "mbtA", "mbtB", "mbtC", "mbtD", "mbtE", "mbtF", "mbtG", "mbtI", "mbtJ", "irtA", "irtB"),
    ),
    "coelichelin": FamilySpec(
        "coelichelin", "Coelichelin", "NRPS", "hydroxamate", 24.0, 3,
        ("cchA", "cchB", "cchF", "cchH", "cchI", "cchJ"),
    ),
    "alcaligin": FamilySpec(
        "alcaligin", "Alcaligin", "NIS", "hydroxamate", 9.0, 3,
        ("alcA", "alcB", "alcC", "alcS", "fauA"),
    ),
    "rhizobactin_schizokinen": FamilySpec(
        "rhizobactin_schizokinen", "Rhizobactin 1021", "NIS", "hydroxamate", 11.0, 3,
        ("schizokinen", "rhbA", "rhbB", "rhbC", "rhbD", "rhbE", "rhbF", "rhtA"),
    ),
    "achromobactin": FamilySpec(
        "achromobactin", "Achromobactin", "NIS", "carboxylate", 12.0, 3,
        ("acsA", "acsB", "acsC", "acsD", "acsE", "acsF", "cbrA", "acr"),
    ),
    "ornibactin": FamilySpec(
        "ornibactin", "Ornibactin", "NRPS", "hydroxamate", 26.0, 4,
        ("malleobactin", "orbA", "orbE", "orbI", "orbJ", "fmtA"),
    ),
    "vibrioferrin": FamilySpec(
        "vibrioferrin", "Vibrioferrin", "NIS", "carboxylate", 8.5, 3,
        ("pvsA", "pvsB", "pvsC", "pvsD", "pvsE", "pvuA"),
    ),
    "anguibactin": FamilySpec(
        "anguibactin", "Anguibactin", "NRPS", "mixed", 18.0, 3,
        ("piscibactin", "vanchrobactin", "angB", "angG", "angM", "angR", "fatA"),
    ),
    "vulnibactin": FamilySpec(
        "vulnibactin", "Vulnibactin", "NRPS", "catecholate", 16.0, 3,
        ("vvsA", "vvsB", "vvuA"),
    ),
    "chrysobactin": FamilySpec(
        "chrysobactin", "Chrysobactin", "NRPS", "catecholate", 15.0, 3,
        ("cbsA", "cbsB", "cbsC", "cbsE", "cbsF", "fctA"),
    ),
    "putrebactin_bisucaberin": FamilySpec(
        "putrebactin_bisucaberin", "Putrebactin", "NIS", "hydroxamate", 7.5, 3,
        ("bisucaberin", "pubA", "pubB", "pubC", "bibA", "bibB", "bibC", "putA"),
    ),
    "fimsbactin": FamilySpec(
        "fimsbactin", "Fimsbactin A", "NRPS", "mixed", 21.0, 4,
        ("baumanoferrin", "fbsA", "fbsB", "fbsE", "fbsH", "fbsN"),
    ),
    "other_family": FamilySpec(
        "other_family", "Unclassified_Siderophore", "Unknown", "unknown", 18.0, 3, ()
    ),
    "substrate_ambiguous": FamilySpec(
        "substrate_ambiguous", "Ambiguous_Siderophore_Substrate", "Unknown", "unknown", 18.0, 2, ()
    ),
}

NAMED_FAMILIES: tuple[str, ...] = tuple(
    k for k in SIDEROPHORE_FAMILIES if k not in ("other_family", "substrate_ambiguous")
)


@dataclass
class GeneRecord:
    """Input gene/CDS coordinate, sequence, and optional promoter/coverage metadata."""
    genome_id: str
    contig_id: str
    contig_length: int
    gene_id: str
    start: int          # 1-based inclusive nucleotide coordinate (0 if isolated protein without genomic context)
    end: int            # 1-based inclusive nucleotide coordinate
    strand: int         # +1 or -1
    sequence: str       # Upper-case amino-acid sequence without trailing '*'
    gene_name: str = ""
    product: str = ""
    locus_index: int = 0
    has_genomic_context: bool = True
    fur_box_score: float = 0.0
    contig_coverage: float = 1.0
    sub_role: str = ""
    evidence_grade: str = ""

    @property
    def aa_length(self) -> int:
        return len(self.sequence)

    @property
    def dist_to_edge_bp(self) -> int:
        if not self.has_genomic_context or self.contig_length <= 0:
            return 999_999
        left = max(0, self.start - 1)
        right = max(0, self.contig_length - self.end)
        return min(left, right)

    @property
    def near_contig_edge(self) -> bool:
        return self.has_genomic_context and self.contig_length > 0 and self.dist_to_edge_bp <= 3000


@dataclass
class AssemblyStats:
    """Genome/MAG/Contig-bin assembly quality statistics used by M3+ missingness inference."""
    genome_id: str
    status: InputStatus
    n_contigs: int
    total_bp: int
    n50_bp: int
    max_contig_bp: int
    n_cds: int
    gc_fraction: float
    estimated_completeness: float  # CheckM completeness or total_bp proxy in (0, 1]
    contamination: float = 0.0
    mean_coverage: float = 1.0
    is_unbinned_metagenome: bool = False
    species_id: str = ""
    sample_id: str = ""
    notes: str = ""


@dataclass
class GenePrediction:
    """Tier-1 gene-level prediction linked to evidence provenance and uncertainty."""
    genome_id: str
    contig_id: str
    gene_id: str
    start: int
    end: int
    strand: int
    aa_length: int
    dist_to_edge_bp: int
    predicted_role: str
    role_confidence: float
    role_probabilities: dict[str, float]
    predicted_family: str
    family_confidence: float
    fegenie_raw_category: str = ""
    fegenie_raw_hmm: str = ""
    top_curated_hmm: str = ""
    top_hmm_bitscore: float = 0.0
    locus_id: str = ""
    abstention_reason: str = ""
    evidence_sources: str = ""
    predicted_sub_role: str = ""
    fur_box_score: float = 0.0


@dataclass
class LocusPrediction:
    """Tier-2 candidate siderophore locus / BGC system and structural completeness."""
    genome_id: str
    locus_id: str
    contig_id: str
    contig_length: int
    start: int
    end: int
    n_genes: int
    n_biosynthesis: int
    n_modification: int
    n_export: int
    n_specific_uptake: int
    system_class: str                 # NRPS | NIS | Hybrid | Uptake_Operon | Orphan_Receptor | Tailoring_Export
    predicted_family: str             # Named family | other_family | substrate_ambiguous | insufficient_evidence
    family_confidence: float
    completeness: str                 # LocusCompleteness value
    near_contig_edge: bool
    mean_role_confidence: float
    gene_ids: list[str] = field(default_factory=list)
    uncertainty_flags: list[str] = field(default_factory=list)


@dataclass
class OrganismSystemCall:
    """Tier-3 system-specific organism/species role with M3+ latent observation-error correction."""
    genome_id: str
    family: str
    observed_biosyn_genes: int
    observed_mod_genes: int
    observed_export_genes: int
    observed_uptake_genes: int
    observed_edge_truncated: bool
    n50_bp: int
    estimated_completeness: float
    biosyn_retention_prob: float      # Estimated P(observe biosyn | true biosyn=1, quality)
    uptake_retention_prob: float      # Estimated P(observe uptake | true uptake=1, quality)
    p_both: float                     # Posterior P(Z_syn=1, Z_up=1 | Y, Q)
    p_producer_only: float            # Posterior P(Z_syn=1, Z_up=0 | Y, Q)
    p_uptake_only: float              # Posterior P(Z_syn=0, Z_up=1 | Y, Q)
    p_absent: float                   # Posterior P(Z_syn=0, Z_up=0 | Y, Q)
    naive_role: str                   # M0 call without missingness correction
    corrected_role: str               # M3+ call distinguishing uptake_only vs uptake_supported_biosynthesis_unknown
    decision_confidence: float
    supporting_loci: list[str] = field(default_factory=list)
    species_id: str = ""
    sample_id: str = ""
    biosyn_prob_mass: float = 0.0
    uptake_prob_mass: float = 0.0
    extra: dict[str, Any] = field(default_factory=dict)
