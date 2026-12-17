# CARVE ASO Benchmark & Evaluation Suite

**Open Benchmark, Leakage Audits, Comparator Protocols, and Reproducibility Scripts** accompanying:

> *CARVE: A Chemistry- and Accessibility-Resolved Virtual Evaluator Outperforms 650M-Parameter RNA Foundation Models for Antisense Oligonucleotide Prioritization*

This repository provides all benchmark split manifests, exact-sequence overlap audits, OligoGym curation scripts, comparator execution protocols, row-level model predictions across every evaluated track, and statistical/plotting scripts needed to independently recompute **all benchmark accuracy metrics and paired statistics in Tables 1–2 and Figures 1–5** reported in the manuscript (with Track 4 reading supplied hardware profiling metadata).

> **Proprietary Model Scope:** CARVE's trained model weights, internal featurization pipelines, and training code are retained by Neiges Biotechnologies. For non-commercial academic blinded evaluation requests, see [PORTAL.md](PORTAL.md).

---

## Repository Structure

```text
carve-aso-benchmark/
├── README.md                              # Overview and reproduction quickstart
├── CITATION.cff                           # Citation metadata for GitHub / reference managers
├── LICENSE                                # Apache-2.0 license for code/scripts
├── LICENSE-DATA                           # CC-BY-4.0 license for manifests & predictions
├── PORTAL.md                              # Controlled blinded evaluation access workflow
├── requirements.txt                       # Minimal Python dependencies (CPU-only)
├── CHECKSUMS.sha256                       # SHA-256 checksums for benchmark data files (manifests/ & predictions/)
├── .github/workflows/verify-benchmark.yml # Automated CPU checksum & reproduction CI
├── manifests/
│   ├── track1_patent_split.parquet        # ASO Atlas 1.0 deterministic seed-1 patent split (178,624 rows)
│   ├── track2_disjoint_manifest.parquet   # Strictly sequence- & patent-disjoint Atlas 2.0 (1,930 rows)
│   ├── track3_hwang2024_manifest.parquet  # Index-only Track 3 manifest (source_row_idx, groups; 4,026 rows)
│   └── dataset_audit_summary.json         # Track 1-3 counts & aggregates, Atlas 2.0 inventory, Track 4 metadata
├── predictions/
│   ├── track1_all_models.csv.gz           # Track 1 held-out test predictions (25,367 rows, 5 models)
│   ├── track2_all_models.csv.gz           # Track 2 disjoint holdout predictions (1,930 rows, 5 models)
│   └── track3_all_models.csv.gz           # Track 3 predictions & source_row_idx (4,026 rows; no copied y_true)
├── comparators/
│   ├── README.md                          # Comparator alignment, split & hardware overview
│   ├── oligoai_eval_protocol.md           # OligoAI (ckpt) evaluation & attention shim protocol
│   ├── asoformer_train_protocol.md        # ASOFormer (full & seq+struct) training & LNA proxy protocol
│   ├── asocompass_train_protocol.md       # ASOCompass training & --learn_missing_cvcl protocol
│   └── asocompass_finetune_config.yaml    # ASOCompass gradual-unfreezing schedule
├── scripts/
│   ├── audit_atlas2_dedup.py              # Reproduces 98.20% overlap & 57,015 exact-sequence overlaps
│   ├── curate_track3_oligogym.py          # Reproduces Hwang_2024_1 filtering (32,602 -> 4,026 rows)
│   ├── evaluate_h2h_stats.py              # Recomputes Tables 1-2 & Track 4 summary -> outputs/reproduced_tables.{json,md}
│   └── plot_figures.py                    # Regenerates Figures 1-5 -> outputs/figures/fig{1,2,3,4,5}.{png,svg}
└── outputs/                               # Generated tables and figures
```

---

## Quickstart Reproduction

Create a clean Python environment (>= 3.10) with the five required packages:

```bash
pip install -r requirements.txt
```

Run from inside the `carve-aso-benchmark/` root directory:

```bash
# 0. Optional: verify benchmark data SHA-256 checksums (Linux/macOS/Git Bash)
sha256sum -c CHECKSUMS.sha256

# 1. Recompute all benchmark tables, paired Wilcoxon + Holm tests, and 5,000-rep cluster CIs
python scripts/evaluate_h2h_stats.py

# 2. Regenerate publication Figures 1-5 (300-DPI PNG + vector SVG)
python scripts/plot_figures.py

# 3. Inspect verified ASO Atlas 2.0 exact-sequence overlap audit (offline summary)
python scripts/audit_atlas2_dedup.py --summary-only

# 4. Inspect verified OligoGym Hwang_2024_1 exclusion accounting (offline summary)
python scripts/curate_track3_oligogym.py --summary-only
```

The CPU workflow checks the regenerated Markdown exactly and compares JSON structure and values exactly, except for floating-point values, which use a relative tolerance of `1e-12` (and no absolute tolerance) to accommodate numerical roundoff.

To re-run raw dataset audits or recompute Track 3 directly from upstream files:
- **Track 2 deduplication audit:** Download `aso_atlas.pkl` from `github.com/barneyhill/aso_atlas` and `in_vitro_inhibition.parquet` from `huggingface.co/datasets/barneyhill/aso-atlas-2`, then run:
  `python scripts/audit_atlas2_dedup.py --atlas1 <aso_atlas.pkl> --atlas2 <in_vitro_inhibition.parquet>` (CSV/Parquet inputs are also supported).
- **Track 3 curation & live evaluation:** Obtain `hwang_2024_1.csv.gz` from `huggingface.co/datasets/CollageBio/oligogym` and pass `--input <hwang_2024_1.csv.gz> --atlas1 manifests/track1_patent_split.parquet` to `scripts/curate_track3_oligogym.py`, or `--track3-source <hwang_2024_1.csv.gz>` to `scripts/evaluate_h2h_stats.py`.

---

## Benchmark Summary

| Benchmark Track | Cohort Description | Test Rows | Screens (`>= 8` ASOs) | CARVE Result |
|---|---|---:|---:|---:|
| **Track 1** | ASO Atlas 1.0 patent-ID-held-out test (38 disjoint patents) | 25,367 | 299 | **0.5272** med $\rho$ |
| **Track 2** | Disjoint ASO Atlas 2.0 (All / GRCh38-mapped) | 1,930 / 1,674 | 30 / 25 | **0.4146 / 0.4505** med $\rho$ |
| **Track 3** | OligoGym `Hwang_2024_1` (All / LNA / cEt-MOE) | 4,026 / 3,380 / 637 | 22 / 9 / 13 | **0.4801 / 0.3910 / 0.5207** med $\rho$ |
| **Track 4** | Serialized CPU estimator (`125.40 MiB` weights, cached-feature latency) | — | — | **8.44 s / 1k ASOs** |

---

## Licensing

- **Scripts and comparator protocol specifications** (`scripts/`, `comparators/`): licensed under the **Apache License, Version 2.0** ([LICENSE](LICENSE)).
- **Benchmark manifests, audit summaries, and model prediction tables** (`manifests/`, `predictions/`): licensed under **Creative Commons Attribution 4.0 International (CC-BY-4.0)** ([LICENSE-DATA](LICENSE-DATA)); third-party `Hwang_2024_1` sequences and outcomes are omitted from Track 3 and referenced solely by 0-based `source_row_idx` (see [LICENSE-DATA](LICENSE-DATA) for upstream terms).
- **CARVE model weights and internal inference software**: proprietary to **Neiges Biotechnologies Inc.** All rights reserved.
