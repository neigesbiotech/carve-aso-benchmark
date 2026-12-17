# ASOFormer Training & Evaluation Protocol (`full` and `seq+struct`)

**Repository:** `nicholascdove/asoformer-model` (commit [`62e3cb9`](https://github.com/nicholascdove/asoformer-model/commit/62e3cb96b7f13fb7519548da22a19608366b3a05), academic release with no repository `LICENSE`)  
**Parameter Count:** `754,626` (`full` variant) / `754,050` (`seq_and_struct` chemistry-free ablation)  
**Serialized Checkpoint Footprint:** `2.94 MiB` (`2.90 MiB` model `state_dict` weights, `0.00 MiB` optimizer state)

---

## 1. Evaluated Configurations

Two feature-set configurations from `asoformer.model.FEATURE_SETS` were trained from scratch strictly on Track 1 `train` (`134,948` rows) with early stopping strictly on Track 1 `val` (`18,309` rows):

1. **`ASOFormer (full)`** (`FEATURE_SETS['full']`): Encodes nucleotide identity (`seqs1`, `seqs2`), predicted dot-bracket secondary structures (`ss1`, `ss2`), per-position sugar modifications (`sugar_mods1`), and internucleotide backbone linkages (`backbone_mods1`). Trained across seeds `{1, 2, 3}`; seed 1 (`best_epoch = 8`) is used in Tables 1–2 and Track 4 profiling.
2. **`ASOFormer (seq+struct)`** (`FEATURE_SETS['seq_and_struct']`): Chemistry-free ablation retaining nucleotide sequence and dot-bracket secondary structure while omitting sugar and backbone streams (seed 1, `best_epoch = 5`).

---

## 2. Architecture Hyperparameters & Optimization

- **Model constructor (`ASOFormer.from_features`):**
  - `dim_model = 64`, `num_layers = 3`, `dim_feedforward = 512`, `num_heads = 2`
  - `pe_dropout = 0.0`, `transformer_dropout = 0.1`, `head = "mlp"`, `pad_amount = 30`, `pooling = "mean"`
- **Loss & Optimizer:**
  - Targets scaled to `[0, 1]` (`inhibition_percent / 100.0`).
  - Weighted MSE loss: $w_i = 1 + \alpha |y_i - \mathrm{median}(y_{\mathrm{train}})|$ with $\alpha = 1.0$, normalized by $\bar{w}$.
  - Optimizer: PyTorch `Adam(lr=1e-4)`, `batch_size = 256`, gradient norm clipping at `0.5`.
- **Early Stopping:**
  - `max_epochs = 80`, `patience = 10` (minimum improvement `1e-4` on Track 1 `val` median per-screen Spearman $\rho$).

---

## 3. Chemical Modification Vocabulary & Track 3 `LNA -> cEt` Proxy Mapping

ASOFormer's discrete `SUGAR_VOCAB` supports five sugar tokens: `{'MOE', 'DNA', 'cEt', 'OMe', 'F'}`. Because `LNA` is absent from its discrete vocabulary, LNA nucleotides in Track 3 (`Hwang_2024_1`) were mapped to their closest bridged bicyclic nucleic acid proxy (`cEt`), and terminal `<PAD>` backbone tokens were forward-filled with the preceding valid `PS` or `PO` linkage token:

| Canonical Sugar / Backbone Token | Mapped `ASOFormer` Token |
|---|---|
| `MOE` | `MOE` |
| `DNA` | `DNA` |
| `CET` / `cEt` | `cEt` |
| `OME` / `OMe` / `M` | `OMe` |
| `F` | `F` |
| `LNA` (Track 3 out-of-chemistry) | `cEt` (bicyclic proxy) |
| Terminal `<PAD>` backbone | Preceding valid `PS` / `PO` |

---

## 4. Track 4 Hardware & Latency Profiling

- **Training:** `0.1156` GPU-hours (`416.3 s` for seed 1 `full` on NVIDIA RTX 4060 Ti; peak VRAM `1,037.2 MB`).
- **Inference Latency (`1,000 ASOs`):** `76.1 ms` on GPU; `370.4 ms` on CPU (`28`-core Intel CPU).
