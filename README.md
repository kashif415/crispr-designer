# ✂️ CRISPR Guide Designer

[![Python](https://img.shields.io/badge/python-3.10+-blue.svg)](https://www.python.org/)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)
[![Tests](https://img.shields.io/badge/tests-passing-brightgreen.svg)](#)

A comprehensive CRISPR guide RNA design tool with off-target prediction, efficiency scoring, and support for multiple Cas variants (SpCas9, SaCas9, Cas12a/Cpf1, Cas13). Scores guides using published on-target and off-target models and integrates genome-wide off-target search.

## ✨ Features

- **Guide design** for SpCas9, SaCas9, Cas12a, Cas13
- **On-target scoring**: Doench 2016 (Rule Set 2), DeepCRISPR, Azimuth
- **Off-target search**: Bowtie-based mismatch search + CFD scoring
- **Specificity scoring**: MIT score, CFD score, Hsu-Zhang matrix
- **Batch design**: Genes, exons, variants, or arbitrary regions
- **Tiling design**: Saturation mutagenesis and functional screens
- **PAM variants**: NGG, NAG, NNGRRT, TTTV, etc.
- **Visualization**: Guide position on gene model, off-target heatmap

## 🔧 Installation

```bash
git clone https://github.com/kashif415/crispr-designer.git
cd crispr-designer
mamba env create -f environment.yml
mamba activate crispr-designer
pip install -e .
```

## 🚀 Quick Start

```python
from crispr_designer import GuideDesigner

designer = GuideDesigner(
    genome="GRCh38",
    cas_variant="SpCas9",
    pam="NGG",
)

# Design guides for a gene
guides = designer.design_for_gene("BRCA1", exons=[2, 3, 4])

# Score and rank
ranked = designer.rank(guides, on_target_model="doench2016")

# Search genome-wide off-targets
for guide in ranked.top(10):
    offtargets = designer.find_off_targets(guide, max_mismatches=4)
    print(f"{guide.sequence}: score={guide.on_target_score:.2f}, "
          f"off-targets={len(offtargets)}")
```

### CLI

```bash
# Design guides for a region
crispr-design \
  --genome GRCh38 \
  --region chr17:43044295-43125483 \
  --cas SpCas9 \
  --top 20 \
  --output guides.tsv

# Batch design from a BED file
crispr-design --bed regions.bed --output guides/ --parallel 8
```

## 📊 Scoring Methods

### On-target efficiency
- **Doench 2016 (Rule Set 2)**: Logistic regression on 1,841 guides
- **DeepCRISPR**: Deep CNN trained on high-throughput data
- **Azimuth**: Gradient boosting from Microsoft Research

### Off-target specificity
- **CFD score**: Cutting Frequency Determination (Doench 2016)
- **MIT score**: Hsu-Zhang positional mismatch matrix
- **Aggregate specificity**: Sum of off-target scores, weighted by exon/CDS

## 📁 Structure

```
crispr-designer/
├── crispr_designer/
│   ├── designer.py              # Main GuideDesigner class
│   ├── scoring/
│   │   ├── doench2016.py
│   │   ├── cfd.py
│   │   ├── mit_score.py
│   │   └── deepcrispr.py
│   ├── off_targets/
│   │   ├── bowtie_search.py
│   │   └── seed_search.py
│   ├── cas_variants.py          # Cas9/Cas12a/Cas13 parameters
│   ├── visualization.py
│   └── cli.py
├── data/
│   ├── models/                  # Pretrained scoring models
│   └── pam_variants.yaml
├── notebooks/
└── tests/
```

## 🧬 Example: BRCA1 knockout library

```python
from crispr_designer import GuideDesigner, LibraryBuilder

designer = GuideDesigner(genome="GRCh38", cas_variant="SpCas9")

# Design 6 guides per gene for a 100-gene library
library = LibraryBuilder(designer).build(
    genes=["BRCA1", "BRCA2", "TP53", "MYC", ...],
    guides_per_gene=6,
    on_target_min=0.6,
    specificity_min=50,
    exclude_polyT=True,
    gc_range=(40, 70),
)

library.export("library.tsv")
library.plot_distribution("distribution.html")
```

## 📝 Citation

```bibtex
@software{crispr_designer_2024,
  author = {Kashif Saleem},
  title  = {CRISPR Guide Designer},
  year   = {2024}
}
```

## 📄 License

MIT
