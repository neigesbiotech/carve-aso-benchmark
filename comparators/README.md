# Comparator Benchmark Protocols (`comparators/`)

This directory documents the exact upstream repositories, pinned commit SHAs, model configurations, chemical modification mappings, and inference/training protocols used to evaluate every published baseline against CARVE across Tracks 1–4.

---

## 1. Pinned Upstream Repositories & Assets

| Comparator | Upstream Source | Pinned Commit / Artifact | Parameters | Full Ckpt / Weights (MiB) | Hardware | License Posture |
|---|---|---|---:|---:|---|---|
| **OligoAI (`ckpt`)** | `barneyhill/OligoAI` | Commit [`487e961`](https://github.com/barneyhill/OligoAI/commit/487e96177e8e2d736654de5b52b39a34401fd0a5); HF ckpt `OligoAI_11_09_25.ckpt` | 651,431,690 | 2,938.20 / 2,485.01 | GPU | Code Apache-2.0 / weights unstated |
| **ASOFormer (`full` / `seq+struct`)** | `nicholascdove/asoformer-model` | Commit [`62e3cb9`](https://github.com/nicholascdove/asoformer-model/commit/62e3cb96b7f13fb7519548da22a19608366b3a05) | 754,626 | 2.94 / 2.90 | GPU / CPU | Academic (no repository `LICENSE`) |
| **ASOCompass** | `MAGIC-AI4Med/ASOCompass` | Commit [`2f71b97`](https://github.com/MAGIC-AI4Med/ASOCompass/commit/2f71b9767d06d4f731baaee415fad0eea3504f4c); unsupervised `RiNALMo-giga` + `Uni-Mol2 1.1B` | 653,820,166 | 3,118.20 / 2,494.13 | GPU | Paper CC-BY-NC 4.0 (no repo `LICENSE`) |

*(Note: Both GPU `.ckpt` archives retain serialized optimizer states [`451.80 MiB` in OligoAI; `622.65 MiB` in ASOCompass] alongside model `state_dict` weights [`2,485.01 MiB` and `2,494.13 MiB`].)*

---

## 2. Shared Data Alignment & Split Rules

All models were evaluated on the identical benchmark partitions in `manifests/`:

1. **Track 1 (`manifests/track1_patent_split.parquet`, 178,624 rows):** Deterministic `random_state=1` patent-grouped 80/10/10 split (`134,948` train / `18,309` val / `25,367` test across 38 disjoint patents). All retrained models (`ASOFormer`, `ASOCompass`) and the frozen CARVE benchmark build (`carve-benchmark-track1-v1`) were fit on `split == "train"` and calibrated or checkpoint-selected on `split == "val"`.
2. **Track 2 (`manifests/track2_disjoint_manifest.parquet`, 1,930 rows):** Sequence- and patent-disjoint gapmers from `barneyhill/aso-atlas-2` (43 new patents). For GRCh38-mapped sequences (`1,674/1,930`), $\pm 50\,\mathrm{nt}$ target RNA flanks were reconstructed from GENCODE v47 / GRCh38; unmapped sequences fall back to the reverse-complement binding site.
3. **Track 3 (`manifests/track3_hwang2024_manifest.parquet`, 4,026 rows):** Non-Atlas-1.0 human-cell gapmers from `CollageBio/oligogym` `Hwang_2024_1` referenced by `source_row_idx`. Dose/delivery-aware comparators received nanomolar-scaled dosage (`concentration * 1000.0`), a uniform `Gymnosis` delivery placeholder (the source table has no delivery column), and GRCh38-reconstructed $\pm 50\,\mathrm{nt}$ flanks where mapped (`84.77%`).

---

## 3. Protocol Index

- [oligoai_eval_protocol.md](oligoai_eval_protocol.md) — Released `OligoAI_11_09_25.ckpt` PyTorch attention shim and Track 1–3 scoring wrapper.
- [asoformer_train_protocol.md](asoformer_train_protocol.md) — `ASOFormer` `full` and `seq_and_struct` training hyperparameters, early stopping, and Track 3 `LNA -> cEt` proxy mapping.
- [asocompass_train_protocol.md](asocompass_train_protocol.md) — `ASOCompass` zero-leakage initialization from unsupervised `RiNALMo-giga`, offline `Uni-Mol2 1.1B` monomer embeddings, auxiliary targets, and `--learn_missing_cvcl` execution.
- [asocompass_finetune_config.yaml](asocompass_finetune_config.yaml) — Exact gradual-unfreezing YAML schedule used for `ASOCompass`.
