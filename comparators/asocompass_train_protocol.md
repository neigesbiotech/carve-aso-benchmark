# ASOCompass Training & Evaluation Protocol

**Repository:** `MAGIC-AI4Med/ASOCompass` (commit [`2f71b97`](https://github.com/MAGIC-AI4Med/ASOCompass/commit/2f71b9767d06d4f731baaee415fad0eea3504f4c), paper CC-BY-NC 4.0)  
**Parameter Count:** `653,820,166`  
**Serialized Checkpoint Footprint:** `3,118.20 MiB` full checkpoint archive (`2,494.13 MiB` model `state_dict` tensors + `622.65 MiB` optimizer state; `regression-epoch=5-step=5580.ckpt`, best validation epoch `5` of `12`)

---

## 1. Zero-Leakage Weight Initialization

To guarantee zero data leakage from Track 1 test patents into the foundation backbone:

- **RNA Language Model Backbone:** Initialized strictly from **unsupervised** pretrained `RiNALMo-giga` weights (`rinalmo_giga_pretrained.pt`, `650,901,793` parameters, SHA-256 `cd93c3f21eb3e767373c9491192686b5846247bd1110693e453c1dd0f321c0db`), **never** from any fine-tuned `OligoAI` checkpoint.
- **Offline Chemical Encoder (`--chem_offline`):** Precomputed CLS embeddings from `Uni-Mol2 1.1B` (`dptech/Uni-Mol2/modelzoo/1.1B/checkpoint.pt`, SHA-256 `48e1ba230119a5f286b81dd71bec4889aebebffa03e66d9241f3ceb7bede9a5e`) across all unique `(sugar, base, linkage)` monomer SMILES.

---

## 2. Auxiliary Thermodynamic Targets & Missing-Expression Fallback

- **20 ViennaRNA Auxiliary Supervision Targets (`--vienna_loss_weight 0.2`):** Precomputed with `ViennaRNA` (`RNA.fold_compound`, `RNA.duplexfold`) over `(aso_sequence_5_to_3, rna_context)` pairs (`dg_duplex`, `dg_target_mfe`, `tm_hybrid`, `ssp_*` unpaired probabilities, `dg_opening`, `ensemble_diversity`, `dg_aso_*`, `dg_overall_*`).
- **Missing Cell-Line Expression Fallback (`--learn_missing_cvcl`):** Because external BulkFormer cellular-expression reference tables are omitted from the public `MAGIC-AI4Med/ASOCompass` repository, training and evaluation used ASOCompass's documented `--learn_missing_cvcl` learnable fallback embedding flag.
- **Empty Context Handling:** Track 1 rows lacking `rna_context` (`<= 15` nt) were padded with `N` mask tokens so zero external reference sequences leaked into ASOCompass inputs.

---

## 3. Exact Training Hyperparameters & Gradual Unfreezing

Executed in PyTorch (`bf16-mixed` precision, `seed = 1`) using the gradual-unfreezing schedule in [asocompass_finetune_config.yaml](asocompass_finetune_config.yaml):

- `lm_config: giga`, `max_epochs: 12`, `lr: 2e-4`, `gradient_clip_val: 0.5`, `dropout: 0.3`
- `hidden_dim: 128`, `num_layers: 3`, `chem_proj_dim: 128`, `aso_proj_dim: 128`
- `pooling_projection_dim: 64`, `pooling_num_queries: 4`, `pooling_num_heads: 4`
- `gene_cellline_mask_prob: 0.2`, `gene_embed_dim: 16`, `cellline_embed_dim: 16`, `celline_gene_bottleneck_dim: 16`
- `num_gene_prototypes: 32`, `num_cellline_prototypes: 16`, `prototype_num_heads: 1`
- Gradual unfreezing schedule:
  - Epoch 0: projection/prediction heads, embeddings, and `vienna_feature_head`
  - Epoch 3: `lm.transformer.final_layer_norm` and transformer blocks `31–32`
  - Epoch 5: transformer blocks `29–30`
  - Epoch 8: transformer blocks `25–28`

Checkpoint selection strictly maximized Track 1 `val` non-empty-context median per-screen Spearman $\rho$ (`epoch 5`, $\rho = 0.4642$).

---

## 4. Track 4 Hardware & Latency Profiling

- **Training:** `9.687` GPU-hours (`34,873.6 s` on NVIDIA RTX 5060 Ti).
- **Inference Latency (`1,000 ASOs`):** `12,921.1 ms` on GPU (`batch_size = 128`, `bfloat16` autocast).
