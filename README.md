# SideroScope

**Annotate siderophore genes, biosynthetic/uptake gene clusters, and candidate chemical compounds from microbial genomes, MAGs, contigs, and protein sequences.**

SideroScope takes biological sequence inputs (`.gbk`/`.gbff`, `.fna`/`.fa`/`.fasta`, or `.faa` with optional `.gff`/`.gff3`, gzipped or uncompressed) and produces linked functional and chemical annotations:

1. **Siderophore Genes (`genes.tsv`, `siderophore_genes.faa`, `siderophore_genes.gff3`)** — separates four active biochemical roles (`biosynthesis`, `modification`, `export`, `specific_uptake`) from non-siderophore outer-membrane/ABC confounders (vitamin B12 `BtuB`, heme `ChuA`/`HasR`/`PhuR`, transferrin/lactoferrin `TbpA`/`LbpA`, free-metal transporters) and general background, incorporating 51-bp upstream `Fur-box` iron-box promoter scanning and curated [SideroDB](https://github.com/Asa12138/SideroDB) protein homology.
2. **Siderophore Gene Clusters (`clusters.tsv`)** — assembles physical biosynthetic gene clusters (`NRPS`, `NIS`, `Hybrid`), uptake operons (`Uptake_Operon`), and standalone xenosiderophore receptors (`Orphan_Receptor`), explicitly flagging contig-edge truncation and split loci in draft assemblies.
3. **Organism System Roles (`systems.tsv`)** — applies `M3+` assembly-completeness calibration to distinguish genuine biosynthetic absence (`uptake_only`) from draft-MAG fragmentation (`uptake_supported_biosynthesis_unknown`).
4. **Candidate Siderophore Compounds (`compounds.tsv`)** — resolves detected clusters and systems to canonical SideroDB v2 chemical structures (`SD2-...`), molecular formulas, masses, chelator classes (`catecholate`, `hydroxamate`, `carboxylate`, `phenolate_thiazoline`, `mixed`), biosynthetic routes, Standard InChIKeys, and isomeric SMILES.
5. **Interactive Report & Community Projection (`report.html`, `weights.tsv`)** — generates a zero-network standalone HTML report and species-by-system weights ready for microbial community division-of-labor projection (`sideroscope project`).

[中文完整使用手册](docs/cli.md) · [Example inputs](examples/README.md) · [MIT License](LICENSE)

---

## Table of Contents

- [1. Installation](#1-installation)
- [2. Database Setup (`sideroscope download-db`)](#2-database-setup-sideroscope-download-db)
- [3. Quickstart](#3-quickstart)
- [4. Biological Input Formats](#4-biological-input-formats)
- [5. Annotation Usage & Options](#5-annotation-usage--options)
- [6. Output Files & Column Reference](#6-output-files--column-reference)
- [7. Database Search, Chemical Matching & Community Projection](#7-database-search-chemical-matching--community-projection)
- [8. Full Command Reference](#8-full-command-reference)
- [9. License & Data Terms](#9-license--data-terms)

---

## 1. Installation

SideroScope requires **Python ≥ 3.10** and **NumPy ≥ 1.24**. Its core ORF caller, Fur-box scanner, two-stage operon recognizer, and SQLite reference matcher run out of the box with zero compiled binary dependencies; optional external tools (`prodigal`, `diamond`, `hmmer`) are detected automatically when installed.

### Option A: `pip` / `uv` / `pipx` (Lightweight Python install)

```sh
# Install from PyPI (once published) or directly from GitHub / local checkout
pip install sideroscope

# Or isolated CLI tool installation via uv / pipx
uv tool install sideroscope
# pipx install sideroscope

# Install from a local repository clone
git clone https://github.com/Asa12138/SideroScope.git
cd SideroScope
python -m pip install .
```

### Option B: `conda` / `mamba` (Includes optional `prodigal`, `diamond`, and `hmmer` binaries)

```sh
# Install via Bioconda + Conda-Forge (once published to bioconda)
mamba install -c conda-forge -c bioconda sideroscope

# Or create a complete environment from the repository's environment.yml
git clone https://github.com/Asa12138/SideroScope.git
cd SideroScope
mamba env create -f environment.yml
conda activate sideroscope
```

Verify your installation:

```sh
sideroscope --version
sideroscope doctor
```

---

## 2. Database Setup (`sideroscope download-db`)

Software code and reference database assets are distributed separately so package upgrades remain fast (< 300 KB). Downloading **SideroDB v2** (~20 MB compressed, ~62 MB SQLite) unlocks:

- Sequence homology matching against **22,225 curated reference proteins** (18,618 screened siderophore biosynthesis, uptake, export, modification, confounder, and background proteins across UniProt/Swiss-Prot, MIBiG 5.0, and RefSeq).
- Chemical resolution across **1,212 canonical siderophore structures**, **244 MIBiG BGC product links**, and **26 canonical siderophore families**.

### Standard online download

Downloads `SideroDB.sqlite.gz`, verifies SQLite schema and `PRAGMA quick_check` integrity, unpacks to `~/.sideroscope/db/SideroDB.sqlite`, and saves the location in `~/.sideroscope/config.json`:

```sh
sideroscope download-db
```

Download to a custom shared directory (for example on a lab server or HPC cluster):

```sh
sideroscope download-db -d /data/db/sideroscope
```

### Offline / air-gapped HPC setup

If compute or login nodes lack internet access, transfer `SideroDB.sqlite.gz` (or `SideroDB.sqlite`, optionally alongside `SHA256SUMS.txt`) and import it locally:

```sh
# Copy/unpack and verify from a local archive into ~/.sideroscope/db (or -d /custom/dir)
sideroscope download-db --from-file /path/to/SideroDB.sqlite.gz

# Or register an existing unpacked SideroDB.sqlite in place without copying
sideroscope db set /shared/databases/SideroDB.sqlite
```

### Database lookup priority

Whenever you run `sideroscope annotate`, `sideroscope db`, or `sideroscope match`, SideroScope locates `SideroDB.sqlite` in this order:

1. Explicit CLI flag: `-d / --db / --database <PATH>` (file path or directory containing `SideroDB.sqlite`)
2. Environment variable: `export SIDEROSCOPE_DB=/path/to/SideroDB.sqlite`
3. Saved user configuration: `~/.sideroscope/config.json` (written automatically by `download-db` or `db set`)
4. Default user directory: `~/.sideroscope/db/SideroDB.sqlite` (or `$SIDEROSCOPE_HOME/db/SideroDB.sqlite`)

Check active database status at any time:

```sh
sideroscope db info
sideroscope doctor
```

> **Note:** If you need a quick dry run before downloading SideroDB (or pass `--no-db`), `sideroscope annotate` falls back to its bundled two-stage NumPy operon recognizer (`standalone_model_v2.npz`) and canonical 26-family compound index (`canonical_compounds_v2.json`), recording `database_used = bundled_canonical` in `qc.tsv` and `run.json`.

---

## 3. Quickstart

### Run the built-in verification demo

```sh
sideroscope demo -o demo_out
sideroscope verify demo_out
```

Open `demo_out/report.html` in any browser (`open demo_out/report.html` on macOS). The demo annotates three bundled test inputs (an *Escherichia coli* enterobactin GenBank locus, a fragmented yersiniabactin draft MAG `.fna.gz`, and a commensal xenosiderophore consumer `.faa` + `.gff`), resolves candidate compounds, projects paired oral-versus-gut community division of labor, and verifies every output file's SHA-256 digest.

### Annotate your own genomes, MAGs, or proteins

```sh
# 1. Annotated GenBank genome (.gbk / .gbff / .gbk.gz)
sideroscope annotate my_isolate.gbk -o out_isolate

# 2. Raw nucleotide assembly, draft MAG, or contigs (.fna / .fa / .fasta / .gz)
sideroscope annotate my_mag.fna.gz -o out_mag

# 3. Standalone protein FASTA (.faa / .faa.gz — isolated proteins, proteome, or gene catalog)
sideroscope annotate my_proteins.faa -o out_proteins

# 4. Protein FASTA paired with GFF3 or NCBI RefSeq feature_table.txt (+ optional .fna for Fur-box scan)
sideroscope annotate GCF_000005845.2_protein.faa.gz \
  --gff GCF_000005845.2_genomic.gff.gz \
  --fna GCF_000005845.2_genomic.fna.gz \
  --genome-id E_coli_K12 \
  -o out_k12

# 5. Batch directory of multiple genomes / MAGs / proteomes
sideroscope annotate genomes_folder/ -o out_batch
```

---

## 4. Biological Input Formats

`sideroscope annotate` accepts single files, multiple file paths, or directories (all formats support transparent `.gz` decompression):

| Input format | Extensions | Gene / ORF coordinates | Upstream `Fur-box` scan | Operon / cluster assembly |
| --- | --- | --- | --- | --- |
| **GenBank** | `.gbk`, `.gbff`, `.gb` (`.gz`) | Uses annotated `CDS` features; auto-translates DNA via bacterial Table 11 (`GTG`/`TTG` start codons handled) if `/translation` is absent | Yes (when `ORIGIN` DNA is present) | Full physical cluster & edge-truncation analysis |
| **Nucleotide FASTA** | `.fna`, `.fa`, `.fasta` (`.gz`) | Predicts prokaryotic ORFs automatically (`prodigal` if on `PATH`, or built-in RBS-aware six-frame Table-11 ORF caller; control via `--orf-caller`) | Yes (51-bp upstream region) | Full physical cluster & edge-truncation analysis |
| **Protein FASTA + Coordinates** | `.faa`, `.pep` (`.gz`) + `--gff <gff3\|feature_table>` | Pairs protein IDs / `locus_tag` with GFF3 or RefSeq `feature_table.txt` coordinates | Yes when `--fna <nt.fna>` is also given | Full physical cluster & edge-truncation analysis |
| **Standalone Protein FASTA** | `.faa`, `.pep` (`.gz`) *(no GFF)* | Evaluates every protein sequence with `has_genomic_context = False` | Not applicable | Reports single-protein calls (`no_genomic_coordinates`), proteome-wide system roles, and candidate compounds |

### Batch directory auto-pairing rules

When an input argument is a directory (`sideroscope annotate my_genomes_dir/ -o out_dir`), SideroScope groups files sharing the same genome stem (automatically stripping `_genomic`, `_protein`, `_proteins`, `_contigs`) and avoids double-counting the same genome:

1. `.gbk` / `.gbff` (preferred when present)
2. `.faa` paired automatically with same-stem `.gff` / `.gff3` / `_feature_table.txt` (and optional same-stem `.fna`)
3. `.fna` / `.fa` / `.fasta`
4. Standalone `.faa`

---

## 5. Annotation Usage & Options

```sh
sideroscope annotate INPUT [INPUT ...] -o OUTPUT_DIR [options]
```

| Option | Default | Description |
| --- | --- | --- |
| `-o, --output DIR` | *(required)* | New output directory (never overwrites an existing directory; failed runs leave no partial folder) |
| `-d, --db PATH` | auto-detected | Explicit `SideroDB.sqlite` file or directory |
| `--no-db` | `False` | Ignore external SQLite database; run bundled standalone recognizer + canonical 26-family compound index |
| `--all-congeners` | `False` | Expand all curated structural congeners per detected siderophore family in `compounds.tsv` (default reports canonical representative + any exact MIBiG BGC product) |
| `--gff FILE` | `None` | GFF3 or RefSeq `feature_table.txt` paired with a single `.faa` input |
| `--fna FILE` | `None` | Nucleotide FASTA paired with `.faa` + `--gff` to enable upstream `Fur-box` scanning |
| `--genome-id STR` | file stem | Explicit genome/organism identifier for a single input file |
| `--completeness FLOAT` | estimated | Override estimated genome completeness in `(0, 1]` (e.g. CheckM2 completeness for draft MAGs) |
| `--orf-caller {auto,builtin,prodigal}` | `auto` | Prokaryotic ORF caller for nucleotide FASTA inputs (`auto` uses `prodigal` if installed, else built-in Table-11 caller) |
| `--hmm-tbl FILE` | `None` | Optional precomputed HMMER3 `--tblout` profile hits (`--genome-mode profile`) |
| `--min-confidence FLOAT` | `0.45` | Minimum active-role posterior probability required to emit a positive gene call |
| `--active-only` | `False` | Write only active siderophore genes (`biosynthesis`, `modification`, `export`, `specific_uptake`) to `genes.tsv` |
| `--abundances FILE` | `None` | Optional community abundance table (`sample_id`, `species_id`, `abundance`) to project community `D` in the same run |
| `--pairs FILE` | `None` | Optional paired sample comparison table (`pair_id`, `first`, `second`) used with `--abundances` |
| `--title STR` | auto | Custom heading for `report.html` |
| `--json` | `False` | Print machine-readable run metadata JSON to `stdout` |

---

## 6. Output Files & Column Reference

Every `sideroscope annotate` run creates a self-contained, checksummed directory:

```text
out_dir/
├── report.html              # Standalone interactive HTML report (zero network requests)
├── qc.tsv                   # Per-genome/proteome assembly metrics, inference tier & detection counts
├── genes.tsv                # Gene/protein-level 6-role & 26-family predictions + SideroDB homologs
├── clusters.tsv             # Assembled siderophore gene clusters (BGCs, uptake operons, orphan receptors)
├── compounds.tsv            # Predicted siderophore compounds, formulas, masses, InChIKeys & SMILES
├── systems.tsv              # M3+ completeness-calibrated organism × siderophore system roles
├── weights.tsv              # Species × system synthesis/uptake weights for `sideroscope project`
├── siderophore_genes.faa    # Protein FASTA of all predicted active siderophore genes
├── siderophore_genes.gff3   # GFF3 annotation track of predicted gene clusters and active CDSs
├── run.json                 # Provenance record (versions, input SHA-256 digests, database release)
└── SHA256SUMS               # SHA-256 manifest verified by `sideroscope verify out_dir`
```

### Key tables and biological ontology

#### 1. `genes.tsv` — Six-class gene role ontology

| `predicted_role` | Biological meaning |
| --- | --- |
| `biosynthesis` | Core siderophore scaffold assembly enzymes (NRPS adenylation/condensation modules, NIS aerobactin/desferrioxamine/staphyloferrin synthetases, salicylate/2,3-DHB/salicyl-AMP enzymes) |
| `modification` | Pathway-specific tailoring, acylation, C-glucosylation (`IroB`), and intracellular ferric-siderophore esterase/hydrolase iron-release enzymes (`Fes`, `IroD`, `IroE`, `BesA`) |
| `export` | Siderophore secretion and efflux pumps (`EntS`, `IroC`, `PvdRT-OpmQ`, `MmpS4/S5`) |
| `specific_uptake` | Siderophore-specific outer-membrane receptors and importers (diderm TonB-dependent receptors `FepA`/`FhuA`/`FyuA`/`IutA`/`FpvA`, Bacteroidota `XusABC`, monoderm substrate-binding proteins `FeuA`/`SirA`/`HtsA`, mycolate `IrtAB`) |
| `confounder_non_siderophore` | Non-siderophore iron/metal/cobalamin transporters explicitly rejected as confounders (vitamin B12 `BtuB`, heme/hemophore `ChuA`/`HasR`/`PhuR`, transferrin/lactoferrin `TbpA`/`LbpA`, generic `FeoB`/`SitABCD`/`ZnuABC`) |
| `background` | Non-siderophore cellular proteins (or calls below `--min-confidence`, with `abstention_reason` recorded) |

Key columns: `genome_id`, `contig_id`, `gene_id`, `locus_id`, `start`, `end`, `strand`, `aa_length`, `dist_to_edge_bp`, `fur_box_score`, `predicted_role`, `role_confidence`, `predicted_family`, `family_confidence`, `gene_name`, `product`, `ref_protein_id`, `ref_gene`, `ref_identity`, `ref_bgc_accession`, `prob_background`..`prob_specific_uptake`.

#### 2. `clusters.tsv` — Physical gene clusters & completeness

- **`system_class`**: `NRPS`, `NIS`, `Hybrid`, `Uptake_Operon`, `Orphan_Receptor`, or `Tailoring_Export`.
- **`completeness`**:
  - `complete` — meets minimum core biosynthetic gene requirement away from contig edges;
  - `contig_edge_truncated` — cluster abuts a contig boundary (`≤ 3.5 kb`);
  - `split_locus` — biosynthetic modules for the same family are fragmented across multiple contigs;
  - `partial_fragment` — internal incomplete biosynthetic locus;
  - `single_gene_locus` — isolated receptor or single unpositioned protein (`no_genomic_coordinates` in `uncertainty_flags`).
- Links directly to `predicted_compound_id` (`SD2-...`), `predicted_compound_name`, and `chelator_class`.

#### 3. `systems.tsv` — `M3+` assembly-completeness-calibrated organism roles

| `corrected_role` | Biological interpretation |
| --- | --- |
| `producer_and_uptake` | Genome encodes both biosynthesis and specific uptake for this siderophore family |
| `producer_only` | Biosynthetic pathway detected without a cognate uptake receptor in the assembly |
| `uptake_only` | Specific uptake receptor detected **and** assembly contiguity/completeness has sufficient statistical power to rule out an unobserved biosynthetic locus (xenosiderophore consumer / cheater potential) |
| `uptake_supported_biosynthesis_unknown` | Specific uptake receptor detected, **but** assembly is too fragmented or truncated to exclude a missing biosynthetic gene cluster |
| `insufficient_evidence` | Low-confidence or severely fragmented signal withheld from definitive guild calls |

#### 4. `compounds.tsv` — Candidate siderophore compounds & structures

| Column | Description |
| --- | --- |
| `genome_id`, `cluster_ids`, `family` | Source genome/proteome, supporting cluster IDs, and canonical siderophore family |
| `biological_activity` | `biosynthesis_and_uptake`, `biosynthesis_only`, `specific_uptake_only`, or `uptake_observed_biosynthesis_uncertain` |
| `compound_id`, `compound_name` | SideroDB v2 canonical structure identifier (`SD2-...`) and preferred chemical name |
| `match_level` | `canonical_representative`, `mibig_exact_product:<BGC_ID>`, `family_congener` (with `--all-congeners`), or `open_set_unresolved` |
| `chelator_class` | Iron-coordinating ligand type (`Catecholate`, `Hydroxamate`, `Carboxylate`, `Hydroxyphenylthiazoline`, mixed ligands) |
| `biosynthetic_route` | `NRPS`, `NIS`, or `Hybrid NRPS/PKS` |
| `molecular_formula`, `average_mass` | Molecular formula and average molecular mass (Da) |
| `inchikey`, `smiles` | Standard InChIKey and canonical isomeric SMILES |
| `supporting_genes` | Detected gene symbols / locus tags supporting the compound call |

---

## 7. Database Search, Chemical Matching & Community Projection

### Search SideroDB directly from the terminal

```sh
# Prefix or keyword search across names, formulas, families, and InChIKeys
sideroscope db search ferrioxamine --limit 10

# Filter by canonical family or upstream source (S4, S23, SD)
sideroscope db search --family enterobactin
sideroscope db search --families
sideroscope db search --sources

# Inspect full JSON provenance, literature occurrences, and MIBiG links for one compound
sideroscope db search --details SD2-4A7775CDC3624818
```

### Batch-match a chemical table (`sideroscope match`)

Prepare a TSV or CSV (`.gz` supported) with `query_id` and `query` (plus optional `kind` and `source` columns):

```tsv
query_id	query	kind
Q1	Enterobactin	name
Q2	UBQYURCVBFRUQT-UHFFFAOYSA-N	inchikey
Q3	SD2-5D4C1D930C32B550	compound_id
```

```sh
sideroscope match queries.tsv -o matched_compounds.tsv
```

All candidate structures (including stereoisomers and shared synonyms) are preserved explicitly with resolution status (`unique`, `ambiguous`, `graph_only`, `excluded`, `unmatched`).

### Project community division of labor (`sideroscope project`)

Given species relative abundances (`sample_id`, `species_id`, `abundance`) and `weights.tsv` from `sideroscope annotate` (`species_id`, `system`, `synthesis`, `uptake`), compute within-sample Gini–Simpson dispersion `H = 1 − Σpᵢ²`, division-of-labor index `D = H(uptake) − H(synthesis)`, log effective-species ratio `L`, role overlap, and analytic unmapped-abundance bounds (`[lower, upper]`):

```sh
# Sample-level projection
sideroscope project \
  --abundances examples/community/abundances.tsv \
  --weights out_batch/weights.tsv \
  -o community_samples.tsv

# Paired sample differences (first minus second across jointly evaluable systems)
sideroscope project \
  --abundances examples/community/abundances.tsv \
  --weights out_batch/weights.tsv \
  --pairs examples/community/pairs.tsv \
  -o community_pairs.tsv
```

You can also run genome annotation and community projection in a single step by passing `--abundances` (and optional `--pairs`) directly to `sideroscope annotate`.

---

## 8. Full Command Reference

| Command | Summary |
| --- | --- |
| `sideroscope annotate <INPUT ...> -o <DIR>` | Annotate genomes, MAGs, contigs, or proteins into genes, clusters, systems, compounds, FASTA/GFF3 tracks, and HTML report |
| `sideroscope download-db` | Download, verify, and register `SideroDB.sqlite` (supports `-d`, `--url`, `--from-file`, `--build-diamond`, `--force`) |
| `sideroscope db {download,set,info,search}` | Manage or query the local SideroDB SQLite reference database |
| `sideroscope match <QUERIES.tsv>` | Resolve compound names, InChIKeys, connectivity IDs, and source keys against SideroDB |
| `sideroscope project` | Compute community `Hs`, `Hu`, `D`, `L`, `overlap`, and unmapped bounds from `--abundances` and `--weights` |
| `sideroscope demo -o <DIR>` | Run an end-to-end verification annotation on bundled example genomes and community tables |
| `sideroscope verify <DIR>` | Verify all files in an output directory against its `SHA256SUMS` manifest |
| `sideroscope doctor` | Report Python, NumPy, bundled model checksums, SideroDB configuration, and optional external tools |

### Development & Testing

```sh
# Run the unit and CLI integration test suite
python -m unittest discover -s tests -p 'test_*.py' -v

# Build clean wheel and source distribution
python -m pip install build
python -m build
```

---

## 9. License & Data Terms

SideroScope software source code is released under the [MIT License](LICENSE). Full SideroDB v2 database files integrate records from UniProt, MIBiG, NCBI RefSeq, SIDERITE (CC BY 4.0), and Siderophore_DB (`SD`, which carries an upstream CC BY-NC 4.0 non-commercial clause); inspect upstream source terms via `sideroscope db search --sources` before redistributing external database files.
