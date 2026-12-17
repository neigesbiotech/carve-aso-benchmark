# Controlled Blinded Evaluation Access (`PORTAL.md`)

CARVE model weights, feature-extraction pipelines, and inference binaries are proprietary to **Neiges Biotechnologies Inc.** (Montreal, QC, Canada) and are not distributed in this open benchmark repository.

To support independent peer review and non-commercial academic benchmarking on prospective or unpublished antisense oligonucleotide (ASO) screens without releasing proprietary weights, Neiges Biotechnologies can provide, on a case-by-case basis, a **controlled blinded evaluation workflow**.

---

## 1. Eligibility & Scope

- **Eligible requesters:** Peer reviewers, academic researchers, and non-profit collaborators conducting non-commercial validation or prospective benchmarking of RNase H1-recruiting gapmer ASOs.
- **Supported modality:** RNase H1 gapmers targeting human protein-coding mRNA transcripts.
- **Benchmark model build:** All benchmark predictions published in `predictions/track{1,2,3}_all_models.csv.gz` were generated from the frozen Track-1-trained CARVE benchmark build (`carve-benchmark-track1-v1`), distinct from full-corpus production deployments.

---

## 2. Blinded Submission Schema

Requesters submit a blinded candidate CSV (without ground-truth inhibition measurements) containing:

| Column | Required | Description | Example |
|---|---|---|---|
| `candidate_id` | Yes | Unique opaque candidate identifier | `cand_0001` |
| `screen_id` | Yes | Screen / assay group identifier for within-screen ranking | `scr_targetA_5nM` |
| `target_gene` | Yes | HGNC gene symbol (or Ensembl gene ID) | `SOD1` |
| `aso_sequence_5_to_3` | Yes | Antisense DNA/RNA base sequence (`5' -> 3'`) | `GCTATTATTAGTAGTAGTAG` |
| `sugar_mods` | Yes | Per-position sugar list (`MOE`, `cEt`, `LNA`, `OMe`, `F`, `DNA`) | `["MOE", ..., "DNA", ..., "MOE"]` |
| `backbone_mods` | Yes | Per-linkage backbone list (`PS`, `PO`) | `["PS", ..., "PS"]` |
| `dosage_nm` | Optional | Nominal assay concentration (nM; recorded for screen auditing) | `100.0` |
| `transfection_method` | Optional | `Lipofection`, `Electroporation`, `Gymnosis`, or `Other` (recorded for auditing only) | `Gymnosis` |

---

## 3. Returned Outputs & Rate Limits

For each submitted row, the blinded evaluation response returns:

- `candidate_id` and `screen_id`
- `carve_pred_pct`: Calibrated predicted knockdown percentage (`[0, 100]%`)
- `carve_within_screen_rank`: Priority rank within each `screen_id`
- `domain_status`: Cohort and target eligibility flag (e.g., `in_domain_rnaseh1_mrna` or out-of-scope cohort indicator)
- `model_version`: Frozen release version identifier confirming the exact model build used for scoring

Academic evaluation access is rate-limited per request and subject to a non-commercial academic evaluation agreement.

---

## 4. How to Request Access

Send a brief request to the corresponding author listed in the manuscript (`alex.paun@neigesbiotech.com`) with:

1. Institutional affiliation and academic/reviewer role.
2. Purpose of evaluation (e.g., manuscript peer review, prospective academic screen benchmarking).
3. Approximate candidate count and target/chemistry scope.
