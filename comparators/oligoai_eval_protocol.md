# OligoAI Evaluation Protocol (`OligoAI_11_09_25.ckpt`)

**Repository:** `barneyhill/OligoAI` (commit [`487e961`](https://github.com/barneyhill/OligoAI/commit/487e96177e8e2d736654de5b52b39a34401fd0a5), Apache-2.0 code)  
**Released Checkpoint:** `barneyhill/OligoAI/OligoAI_11_09_25.ckpt` (`3,080,931,104` bytes / `2,938.20 MiB`, `651,431,690` parameters, SHA-256 `a7f01653d3a2fb3f9dc59e5305642865aa54e06ce029dbb14d7a637a45ce04d9`)

---

## 1. Pure-PyTorch Attention Compatibility Shim

Upstream `OligoAI` imports `flash_attn` inside its `RiNALMo-giga` multihead attention layers. On platforms or CUDA toolkits without compiled `flash_attn` wheels (including Windows / PyTorch 2.x environments), `flash_attn` is replaced by a drop-in pure-PyTorch shim routing `flash_attn_varlen_qkvpacked_func` and `flash_attn_qkvpacked_func` to `torch.nn.functional.scaled_dot_product_attention` with exact padding-mask and rotary-embedding parity.

To verify zero numerical drift from the shim, the checkpoint was evaluated directly on the canonical Track 1 test partition (`N = 299` screens $\ge 8$ ASOs) and matched the published OligoAI benchmark score (`median Spearman rho = 0.4192`, `pooled Spearman rho = 0.4455`).

---

## 2. Input Formatting & Inference Configuration

- **Track 1 Test (`25,367` rows):**
  - Source rows selected via `barneyhill/OligoAI` deterministic `split(df, random_state=1)` (`split == "test"`).
  - Loaded with `ASODataset(pad_to_max_len=True)` and `Alphabet()`.
- **Track 2 (`1,930` rows) & Track 3 (`4,026` rows):**
  - Formatted into the identical `ASODataset` CSV schema: `aso_sequence_5_to_3`, `rna_context` ($\pm 50\,\mathrm{nt}$ target RNA flank around the reverse-complement site where mapped on GRCh38, or bare target site otherwise), `sugar_mods`, `backbone_mods`, `inhibition_percent`, `dosage` (nM), `transfection_method` (`Electroporation`, `Gymnosis`, `Lipofection`, `Other`), and `custom_id` (`screen_id`).
- **Model Execution:**
  - Loaded via `ASOInhibitionPredictionWrapper.load_from_checkpoint(..., weights_only=True, map_location="cpu")` with `StandardScaler` registered in `torch.serialization.safe_globals`.
  - Evaluated with `model.eval()` in `torch.autocast(device_type="cuda", dtype=torch.float16)`, `batch_size=128`, `num_workers=0`, inverse-transforming outputs through `model.scaler.inverse_transform`.
- **Track 4 Profiling:**
  - Serialized checkpoint disk footprint: `2,938.20 MiB` (`2,485.01 MiB` model `state_dict` tensors + `451.80 MiB` optimizer state).
  - Measured GPU inference latency on Track 1 test: `13,496.5 ms / 1,000 ASOs`.
