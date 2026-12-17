# Reproduced Head-to-Head Benchmark Tables (CARVE vs. SOTA Baselines)

Benchmark model build: `carve-benchmark-track1-v1`.

## Table 1. Track 1 Patent-ID-Held-Out Benchmark (`N = 299` Screens, `25,367` Gapmers)

| Model | Track 1 All Med rho (IQR) | Non-empty Ctx (N=289) | Unseen Gene (N=223) | Unseen Seq vs Train (N=298) | Strict Unseen vs Train+Val (N=298) | Pooled rho | EF10 (>=60%) | EF10 (>=75%) | Recall@10% (Enr) | RMSE (%) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| ASOFormer (seq+struct) | 0.2416 (0.161-0.337) | 0.2430 | 0.2475 | 0.2478 | 0.2571 | 0.2576 | 1.47x | 1.74x | 0.1942 (1.90x) | 28.01 |
| ASOFormer (full) | 0.3308 (0.233-0.446) | 0.3317 | 0.3308 | 0.3348 | 0.3465 | 0.3357 | 1.61x | 1.95x | 0.2306 (2.27x) | 27.42 |
| OligoAI (ckpt) | 0.4192 (0.291-0.533) | 0.4235 | 0.4411 | 0.4194 | 0.4225 | 0.4455 | 1.96x | 2.61x | 0.2790 (2.75x) | 26.26 |
| ASOCompass | 0.4142 (0.324-0.507) | 0.4273 | 0.4313 | 0.4250 | 0.4273 | 0.3753 | 1.81x | 2.33x | 0.2960 (2.91x) | 27.97 |
| CARVE | 0.5272 (0.396-0.610) | 0.5374 | 0.5466 | 0.5237 | 0.5272 | 0.4757 | 1.98x | 2.56x | 0.3812 (3.74x) | 25.96 |

### Track 1 Paired Statistical Contrasts (Screen-Level + Patent-Level Cluster Sensitivity)

| Contrast | Shared Screens | Clusters | Wins | Median Delta rho | 95% Cluster CI | Screen Wilcoxon p (Holm) | Patent-Mean Wilcoxon p (Holm) | Patent Sign-Flip p (Holm) |
|---|---:|---:|---:|---:|---|---:|---:|---:|
| `carve_vs_oligoai` | 299 | 38 | 236/299 (78.9%) | +0.0891 | [+0.0525, +0.1103] | 5.23e-29 (5.23e-29) | 4.63e-07 (7.35e-07) | 1.00e-04 (3.00e-04) |
| `carve_vs_asocompass` | 299 | 38 | 235/299 (78.6%) | +0.0901 | [+0.0547, +0.1420] | 1.14e-30 (2.27e-30) | 3.67e-07 (7.35e-07) | 1.00e-04 (3.00e-04) |
| `carve_vs_asoformer` | 299 | 38 | 267/299 (89.3%) | +0.1605 | [+0.1090, +0.2396] | 1.62e-43 (4.86e-43) | 2.28e-07 (6.85e-07) | 1.00e-04 (3.00e-04) |

### Domain-Gate Sensitivity (Verified mRNA Biotype & Single-Modified-Sugar Chemistry)

| Model | T1 Excl MALAT1/HBV (N=263) | T1 Single-Sugar Supported (N=227) | T1 Strict Verified mRNA+Chem (N=220) | T2 Single-Sugar Supported (N=18) | T2 Strict Verified mRNA+Chem (N=16) | T2 Strict Mapped (N=15) |
|---|---:|---:|---:|---:|---:|---:|
| ASOFormer (seq+struct) | 0.2431 | 0.2602 | 0.2631 | 0.1392 | 0.1392 | 0.1380 |
| ASOFormer (full) | 0.3339 | 0.3556 | 0.3598 | 0.2300 | 0.2300 | 0.2310 |
| OligoAI (ckpt) | 0.4421 | 0.4574 | 0.4621 | 0.2450 | 0.2450 | 0.2783 |
| ASOCompass | 0.4313 | 0.4313 | 0.4347 | 0.2663 | 0.2663 | 0.2603 |
| CARVE | 0.5466 | 0.5493 | 0.5541 | 0.4204 | 0.4417 | 0.4505 |

## Table 2. Retrospective External Generalization on Track 2 (Atlas 2.0 Disjoint) & Track 3 (OligoGym `Hwang_2024_1`)

| Model | T2 All (N=30) | T2 Mapped (N=25) | T2 Pooled | T2 EF10 (>=60%) | T3 All (N=22) | T3 LNA Med (N=9) | T3 LNA Mean | T3 LNA Row-Wt | T3 LNA mRNA-Only (N=5) | T3 cEt/MOE (N=13) | T3 Pooled |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| ASOFormer (seq+struct) | 0.1258 | 0.1380 | 0.1801 | 1.26x | 0.1740 | 0.1707 | 0.1579 | 0.0838 | 0.2916 | 0.2032 | -0.0204 |
| ASOFormer (full) | 0.2702 | 0.2874 | 0.1990 | 1.36x | 0.2101 | 0.1884 | 0.1762 | 0.1832 | 0.2241 | 0.2482 | 0.0476 |
| OligoAI (ckpt) | 0.2450 | 0.2783 | 0.1896 | 1.42x | 0.2934 | 0.2924 | 0.1753 | 0.1717 | 0.2924 | 0.4620 | 0.2863 |
| ASOCompass | 0.2317 | 0.2603 | 0.1983 | 1.24x | 0.3163 | 0.2828 | 0.2872 | 0.2983 | 0.2828 | 0.4787 | 0.2859 |
| CARVE | 0.4146 | 0.4505 | 0.3523 | 1.66x | 0.4801 | 0.3910 | 0.3410 | 0.3849 | 0.3910 | 0.5207 | 0.3535 |

### Track 2 & Track 3 Paired Statistical Contrasts (Screen-Level + Target/Patent Cluster Sensitivity)

| Stratum / Contrast | Shared Screens | Clusters | Cluster Wins | Median Delta rho | 95% Cluster CI | Screen Wilcoxon p (Holm) | Cluster Wilcoxon p (Holm) | Cluster Sign-Flip p (Holm) |
|---|---:|---:|---:|---:|---|---:|---:|---:|
| Track 2 Mapped: `carve_vs_oligoai` | 25 | 18 | 14/18 | +0.2563 | [+0.0812, +0.3384] | 8.08e-04 (0.0008) | 1.39e-02 (0.0139) | 7.39e-02 (0.0739) |
| Track 2 Mapped: `carve_vs_asocompass` | 25 | 18 | 14/18 | +0.1867 | [+0.1380, +0.3108] | 2.17e-04 (0.0007) | 4.75e-03 (0.0095) | 1.27e-02 (0.0254) |
| Track 2 Mapped: `carve_vs_asoformer` | 25 | 18 | 16/18 | +0.2019 | [+0.1126, +0.2472] | 2.50e-04 (0.0007) | 1.05e-03 (0.0031) | 1.10e-03 (0.0033) |
| Track 3 All: `carve_vs_oligoai` | 22 | 8 | 8/8 | +0.1040 | [+0.0622, +0.2155] | 2.50e-03 (0.0038) | 7.81e-03 (0.0234) | 7.81e-03 (0.0234) |
| Track 3 All: `carve_vs_asocompass` | 22 | 8 | 7/8 | +0.0778 | [+0.0530, +0.1118] | 8.09e-04 (0.0024) | 1.48e-01 (0.2969) | 6.25e-02 (0.1250) |
| Track 3 All: `carve_vs_asoformer` | 22 | 8 | 6/8 | +0.2554 | [+0.0487, +0.3129] | 1.92e-03 (0.0038) | 1.48e-01 (0.2969) | 1.25e-01 (0.1250) |
| Track 3 LNA: `carve_vs_oligoai` | 9 | 5 | 5/5 | +0.1085 | [+0.0622, +0.4873] | 3.91e-02 (0.1172) | 6.25e-02 (0.1875) | 6.25e-02 (0.1875) |
| Track 3 LNA: `carve_vs_asocompass` | 9 | 5 | 4/5 | +0.0905 | [-0.0243, +0.1082] | 1.29e-01 (0.2578) | 6.25e-01 (0.8750) | 3.75e-01 (0.6250) |
| Track 3 LNA: `carve_vs_asoformer` | 9 | 5 | 4/5 | +0.2792 | [-0.0778, +0.3262] | 1.29e-01 (0.2578) | 4.38e-01 (0.8750) | 3.12e-01 (0.6250) |

Track 3 LNA (`N=9`, `5` clusters): CARVE pooled `EF10 (>=75%)` = 6.15x (`96/338` top-10% hits; `91/96` in `HTRA1`/`ANGPTL2`), within-screen top-10% enrichment = 2.53x (vs. ASOCompass `2.22x`, ASOFormer `1.77x`, OligoAI `1.65x`), pooled rho = 0.4582, RMSE = 21.35%.

*(Track 3 notes: `hwang_2024_1` omits delivery method [uniform `Gymnosis` placeholder for delivery-aware comparators] and records `100 nM` cytotoxicity concentration on the `5 uM` `HIF1A` knockdown screen. Pass `--track3-source <hwang_2024_1.csv.gz>` to recompute Track 3 directly from upstream outcomes.)*

### Track 3 LNA Per-Screen Breakdown

| Screen ID | Target (Biotype) | N | GRCh38 Mapped (%) | CARVE | OligoAI | ASOCompass | ASOFormer (full) |
|---|---|---:|---:|---:|---:|---:|---:|
| `hwang__ANGPTL2__Angptl2/Actin__25.0` | ANGPTL2 (mRNA) | 186 | 98.4 | +0.5099 | +0.2944 | +0.3887 | +0.2241 |
| `hwang__ANGPTL2__Angptl2/Actin__5.0` | ANGPTL2 (mRNA) | 190 | 98.4 | +0.5063 | +0.3273 | +0.4425 | +0.2271 |
| `hwang__HIF1A__Hela__0.1` | HIF1A (mRNA) | 128 | 100.0 | -0.0782 | -0.5199 | +0.0342 | +0.2863 |
| `hwang__HTRA1__U251__5.0` | HTRA1 (mRNA) | 138 | 96.4 | +0.3546 | +0.2924 | +0.2641 | -0.0120 |
| `hwang__MYH7__CC-2580__5.0` | MYH7 (mRNA) | 910 | 35.8 | +0.3910 | -0.1418 | +0.2828 | +0.1821 |
| `hwang__SNHG14__Human Neuronal Cell__0.2` | SNHG14 (lncRNA) | 477 | 100.0 | +0.5537 | +0.4649 | +0.4301 | +0.2175 |
| `hwang__SNHG14__Human Neuronal Cell__1.0` | SNHG14 (lncRNA) | 477 | 100.0 | +0.4539 | +0.3454 | +0.3407 | +0.1443 |
| `hwang__SNHG14__Human Neuronal Cell__5.0` | SNHG14 (lncRNA) | 56 | 100.0 | +0.0982 | +0.2479 | +0.1872 | +0.1278 |
| `hwang__SNHG14__Human Neuronal Cell__7.5` | SNHG14 (lncRNA) | 818 | 100.0 | +0.2799 | +0.2668 | +0.2147 | +0.1884 |

## Track 4. Computational Footprint & Deployment Posture

*(Sizes in binary MiB; latency reflects cached-feature scoring excluding upstream preprocessing.)*

| Model | Full Checkpoint (MiB) | Model Weights / Optimizer (MiB) | Hardware | Estimator Latency CPU / GPU (ms / 1k ASOs, cached features) | Track 1 Med rho | License Posture |
|---|---:|---:|---|---:|---:|---|
| CARVE | 125.40 | 125.40 / 0.00 | CPU | 8439.7 / - | 0.5272 | Proprietary model (Neiges Biotechnologies); Open Evaluation Suite (Apache-2.0) |
| ASOFormer (full) | 2.94 | 2.90 / 0.00 | GPU | 370.4 / 76.1 | 0.3308 | Academic (no repository LICENSE) |
| OligoAI (ckpt) | 2938.20 | 2485.01 / 451.80 | GPU | - / 13496.5 | 0.4192 | Code Apache-2.0 / weights unstated |
| ASOCompass | 3118.20 | 2494.13 / 622.65 | GPU | - / 12921.1 | 0.4142 | Paper CC-BY-NC 4.0 (no repo LICENSE) |
