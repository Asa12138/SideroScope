# SideroScope Example Dataset

This directory contains self-contained biological and community inputs that exercise all biological input formats, gene/cluster/compound annotation, `M3+` assembly-completeness calibration, confounder rejection, and community division-of-labor projection (`D = H(uptake) - H(synthesis)`).

## Contents

| Path | Format | Biological scenario | Expected SideroScope output |
| --- | --- | --- | --- |
| `genomes/ecoli_enterobactin_locus.gbk` | Multi-feature GenBank (nucleotide + `CDS` features + upstream promoters) | *Escherichia coli* enterobactin biosynthetic/transport island (`entC`, `entE`, `entB`, `entA`, `entS`, `fes`, `fepA`) flanked by Fur boxes and vitamin B12 receptor `btuB` | Assembles complete `NRPS` enterobactin cluster; resolves **Enterobactin** (`SD2-4A7775CDC3624818`, `C30H27N3O15`, catecholate) with `biosynthesis_and_uptake`; rejects `btuB` as `confounder_non_siderophore` |
| `genomes/fragmented_yersiniabactin_mag.fna` | Two-contig nucleotide FASTA (`.fna`, also works compressed as `.fna.gz`) | Fragmented draft MAG (`N50 < 10 kb`, low completeness) carrying outer-membrane yersiniabactin receptor `fyuA` | Predicts ORFs de novo; calls `fyuA` (`specific_uptake`) and **Yersiniabactin** (`SD2-5D4C1D930C32B550`) while `M3+` completeness guard withholds any false complete-producer call (`uptake_supported_biosynthesis_unknown`) |
| `genomes/commensal_xenosiderophore.faa` + `.gff` | Protein FASTA paired with GFF3 genomic coordinates | Commensal gut bacterium encoding standalone xenosiderophore receptors (`xusA` for enterobactin, `fhuA` for ferrichrome) and heme receptor `chuA`, with zero biosynthetic genes | Filters `chuA` as `confounder_non_siderophore`; calls `Orphan_Receptor` uptake-only systems for **Enterobactin** and **Ferrichrome** (`SD2-3836F73FB092B05F`) |
| `community/abundances.tsv` & `pairs.tsv` | Sample-by-genome abundance & pair tables | Paired oral (`Oral_S1`) vs. gut (`Gut_S1`) profiles across the three genomes | Projects negative paired `ΔD` (`Oral_S1` producer-dominated vs. `Gut_S1` shared xenosiderophore uptake) |

## Quick Commands

```sh
# 1. Annotate a single GenBank genome -> genes, clusters, compounds, FASTA, GFF3, HTML report
sideroscope annotate examples/genomes/ecoli_enterobactin_locus.gbk -o /tmp/sidero_ecoli

# 2. Annotate a protein FASTA with explicit GFF3 coordinates
sideroscope annotate examples/genomes/commensal_xenosiderophore.faa \
  --gff examples/genomes/commensal_xenosiderophore.gff \
  -o /tmp/sidero_commensal

# 3. Batch-annotate the entire genomes/ directory
sideroscope annotate examples/genomes -o /tmp/sidero_batch
sideroscope verify /tmp/sidero_batch

# 4. End-to-end genome annotation + paired community ΔD projection
sideroscope annotate examples/genomes \
  --abundances examples/community/abundances.tsv \
  --pairs examples/community/pairs.tsv \
  --title "Example Genome-to-Community Run" \
  -o /tmp/sidero_e2e
sideroscope verify /tmp/sidero_e2e
```
