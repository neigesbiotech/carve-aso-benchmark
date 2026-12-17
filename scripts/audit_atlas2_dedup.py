#!/usr/bin/env python3
"""Reproduce the ASO Atlas 2.0 vs. Atlas 1.0 exact-sequence overlap audit
and Track 2 HELM monomer sugar inventory.

Supports:
  - `--summary-only` (default when `--atlas1` / `--atlas2` are omitted): prints
    the verified breakdown from `manifests/dataset_audit_summary.json`.
  - Live mode (`--atlas1 <path> --atlas2 <path>`): recomputes exact-sequence overlap
    across new patent IDs and sugar monomer inventory directly from downloaded
    public Atlas 1.0 and Atlas 2.0 files.
"""

from __future__ import annotations

import argparse
from collections import Counter
import hashlib
import io
import json
from pathlib import Path
import pickle
import re
import sys
from typing import Any

import pandas as pd

BENCHMARK_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_MANIFEST = BENCHMARK_ROOT / "manifests" / "dataset_audit_summary.json"
EXPECTED_ATLAS1_PKL_SHA256 = "bc3a0d2e85119accdad49193669818bf400c3cd3afb25385bc59d5895bf643a8"

SUGAR_TOKEN_MAP = {
    "[moe]": "MOE",
    "d": "DNA",
    "[cet]": "CET",
    "[lna]": "LNA",
    "[ome]": "OME",
    "m": "OME",
    "[m]": "OME",
    "[f]": "F",
    "[fl]": "F",
    "[2f]": "F",
}


def to_dna(seq: str) -> str:
    return str(seq).upper().replace("U", "T")


def parse_helm_monomers(helm_str: str) -> tuple[list[str], list[str], list[str]] | None:
    """Parse HELM RNA1 annotation into canonical (sugars, bases, backbones)."""
    m_body = re.search(r"RNA1\{\{?([^}]+)\}?", str(helm_str))
    if not m_body:
        return None
    body = m_body.group(1).strip()
    tokens = list(re.finditer(r"(\[[^\]]+\]|[a-zA-Z0-9]+)\(([^)]+)\)(\[[^\]]+\]|p)?", body))
    if not tokens:
        return None
    sugars: list[str] = []
    bases: list[str] = []
    backbones: list[str] = []
    n = len(tokens)
    for idx, tok in enumerate(tokens):
        s_tok, b_tok, bb_tok = tok.group(1), tok.group(2), tok.group(3)
        s_norm = SUGAR_TOKEN_MAP.get(s_tok.lower())
        if s_norm is None:
            return None
        b_clean = (
            b_tok.replace("[", "")
            .replace("]", "")
            .replace("5meC", "C")
            .replace("m5C", "C")
            .replace("U", "T")
        )
        if b_clean not in ("A", "C", "G", "T"):
            return None
        if idx == n - 1 and not bb_tok:
            bb_norm = "<PAD>"
        elif bb_tok and "sp" in bb_tok.lower():
            bb_norm = "PS"
        elif bb_tok is None or bb_tok == "p" or "po" in bb_tok.lower():
            bb_norm = "PO"
        else:
            return None
        sugars.append(s_norm)
        bases.append(b_clean)
        backbones.append(bb_norm)
    return sugars, bases, backbones


class _StubObj:
    def __init__(self, *args: Any, **kwargs: Any) -> None:
        pass

    def __setstate__(self, state: Any) -> None:
        self._state = state


class _Atlas1Unpickler(pickle.Unpickler):
    """Load barneyhill/aso_atlas aso_atlas.pkl without requiring upstream src.formats."""

    def find_class(self, module: str, name: str) -> Any:
        if module == "src.formats" or module.startswith("pydantic"):
            return _StubObj
        return super().find_class(module, name)


def _read_table(path: Path) -> pd.DataFrame:
    suf = "".join(path.suffixes).lower()
    if suf.endswith(".parquet"):
        return pd.read_parquet(path)
    if suf.endswith(".pkl") or suf.endswith(".pickle"):
        raw_bytes = path.read_bytes()
        digest = hashlib.sha256(raw_bytes).hexdigest()
        if digest != EXPECTED_ATLAS1_PKL_SHA256:
            raise ValueError(
                f"Refusing to unpickle {path}: SHA-256 mismatch "
                f"(expected {EXPECTED_ATLAS1_PKL_SHA256}, got {digest}). "
                "Supply the verified barneyhill/aso_atlas aso_atlas.pkl release or convert custom inputs to CSV/Parquet."
            )
        obj = _Atlas1Unpickler(io.BytesIO(raw_bytes)).load()
        if not isinstance(obj, pd.DataFrame):
            raise TypeError(f"Expected DataFrame in {path}, got {type(obj).__name__}")
        return obj
    return pd.read_csv(path, low_memory=False)


def run_live_audit(atlas1_path: Path, atlas2_path: Path) -> dict[str, Any]:
    """Recompute Atlas 2.0 deduplication and monomer inventory from raw files."""
    a1 = _read_table(atlas1_path)
    if len(a1) == 178624:
        print(
            "Warning: supplied --atlas1 table has 178,624 rows (the human-only OligoAI flank subset, "
            "which yields 3,174 disjoint rows across 61 patents). To reproduce the full 1,930-row "
            "Atlas 2.0 audit, supply the 190,927-row aso_atlas.pkl from github.com/barneyhill/aso_atlas "
            "(or a 2-column export containing aso_sequence_5_to_3 and custom_id/patent_id).",
            file=sys.stderr,
        )
    a1_seqs = set(a1["aso_sequence_5_to_3"].astype(str).map(to_dna))
    pat_col = "patent_id" if "patent_id" in a1.columns else "custom_id"
    pat_re = r"(US[0-9A-Z]+|WO[0-9A-Z]+|EP[0-9A-Z]+)"
    a1_pats = set(a1[pat_col].astype(str).str.extract(pat_re, expand=False).dropna())

    a2 = _read_table(atlas2_path)
    sug_counts: Counter[str] = Counter()
    seqs2_raw: list[str | None] = []
    for h in a2["HELM Annotation"].fillna("").astype(str):
        m = re.search(r"RNA1\{\{?([^}]+)\}?", h)
        if not m:
            seqs2_raw.append(None)
            continue
        toks = list(re.finditer(r"(\[[^\]]+\]|[a-zA-Z0-9]+)\(([^)]+)\)(\[[^\]]+\]|p)?", m.group(1)))
        for t in toks:
            sug_counts[t.group(1)] += 1
        bs = [
            t.group(2)
            .replace("[", "")
            .replace("]", "")
            .replace("5meC", "C")
            .replace("m5C", "C")
            .replace("U", "T")
            for t in toks
        ]
        seqs2_raw.append("".join(bs))
    a2["_seq"] = seqs2_raw
    a2_u_all = {s for s in seqs2_raw if s}

    a2_h = a2[(a2["cell_line_species"] == "human") & (a2["model_eligible"] == True)].copy()  # noqa: E712
    a2_u_human = {s for s in a2_h["_seq"] if s}
    new_human_seqs = a2_u_human - a1_seqs
    new_human_rows = int((~a2_h["_seq"].isin(a1_seqs)).sum())
    a2_pats = set(a2["USPTO ID"].dropna().astype(str))

    # Track 2 disjoint curation breakdown
    df2 = a2_h.copy()
    df2["patent_id"] = df2["USPTO ID"].astype(str)
    df2["_parsed"] = [parse_helm_monomers(h) for h in df2["HELM Annotation"]]
    df2 = df2[df2["_parsed"].notna()].copy()
    df2["aso_sequence_5_to_3"] = ["".join(p[1]) for p in df2["_parsed"]]
    df2 = df2[df2["aso_sequence_5_to_3"].str.len().between(12, 25)].copy()
    df2["inhibition_percent"] = pd.to_numeric(df2["Inhibition_pct"], errors="coerce")
    df2 = df2[df2["inhibition_percent"].between(0.0, 100.0)].copy()

    df2_new_pat = df2[~df2["patent_id"].isin(a1_pats)].copy()
    n_dup_new_pat = int(df2_new_pat["aso_sequence_5_to_3"].isin(a1_seqs).sum())
    df2_disjoint = df2_new_pat[~df2_new_pat["aso_sequence_5_to_3"].isin(a1_seqs)].reset_index(drop=True)

    return {
        "atlas2_expansion_audit": {
            "atlas1_raw_rows": int(len(a1)),
            "atlas1_unique_seqs": int(len(a1_seqs)),
            "atlas1_unique_patents": int(len(a1_pats)),
            "atlas2_raw_rows": int(len(a2)),
            "atlas2_unique_patents": int(len(a2_pats)),
            "atlas2_new_patents": int(len(a2_pats - a1_pats)),
            "atlas2_unique_seqs_all": int(len(a2_u_all)),
            "atlas2_new_unique_seqs_all": int(len(a2_u_all - a1_seqs)),
            "atlas2_human_eligible_rows": int(len(a2_h)),
            "atlas2_human_unique_seqs": int(len(a2_u_human)),
            "atlas2_human_overlap_rows_pct": round(100.0 * (len(a2_h) - new_human_rows) / len(a2_h), 2),
            "atlas2_human_new_seq_rows": new_human_rows,
            "atlas2_human_new_unique_seqs": int(len(new_human_seqs)),
            "atlas2_human_pct_expansion_over_atlas1_seqs": round(100.0 * len(new_human_seqs) / len(a1_seqs), 2),
            "atlas2_helm_sugar_monomer_counts": dict(sug_counts.most_common()),
            "atlas2_lna_or_2f_monomers": int(
                sum(v for k, v in sug_counts.items() if k.lower() in ("[lna]", "[f]", "[fl]", "[2f]", "[pmo]"))
            ),
        },
        "track2": {
            "atlas2_raw_rows": int(len(a2)),
            "atlas2_human_eligible": int(len(a2_h)),
            "valid_parsed_in_0_100": int(len(df2)),
            "new_patent_rows": int(len(df2_new_pat)),
            "new_patent_eligible_patents": int(df2_new_pat["patent_id"].nunique()),
            "dropped_atlas1_seq_duplicates_in_new_patents": n_dup_new_pat,
            "strict_disjoint_rows": int(len(df2_disjoint)),
            "strict_disjoint_patents": int(df2_disjoint["patent_id"].nunique()),
        },
    }


def print_audit_report(payload: dict[str, Any], source_label: str) -> None:
    exp = payload["atlas2_expansion_audit"]
    t2 = payload["track2"]
    print(f"=== ASO Atlas 2.0 Exact-Sequence Overlap Audit ({source_label}) ===")
    print(f"Atlas 1.0 raw rows                  : {exp['atlas1_raw_rows']:,}")
    print(f"Atlas 1.0 unique sequences          : {exp['atlas1_unique_seqs']:,}")
    print(f"Atlas 1.0 unique patents            : {exp['atlas1_unique_patents']:,}")
    print(f"Atlas 2.0 raw rows                  : {exp['atlas2_raw_rows']:,}")
    print(f"Atlas 2.0 unique patents            : {exp['atlas2_unique_patents']:,}")
    print(f"Atlas 2.0 new patents vs Atlas 1.0  : {exp['atlas2_new_patents']:,}")
    print(f"Atlas 2.0 human model-eligible rows : {exp['atlas2_human_eligible_rows']:,}")
    print(f"Atlas 2.0 human unique sequences    : {exp['atlas2_human_unique_seqs']:,}")
    print(f"Human eligible overlap w/ Atlas 1.0 : {exp['atlas2_human_overlap_rows_pct']:.2f}%")
    print(
        f"Net novel human rows / unique seqs  : {exp['atlas2_human_new_seq_rows']:,} / "
        f"{exp['atlas2_human_new_unique_seqs']:,} (+{exp['atlas2_human_pct_expansion_over_atlas1_seqs']:.2f}%)"
    )
    print("")
    print("=== Track 2 Strict Disjoint Holdout Filtering ===")
    print(f"Valid parsed human rows (12-25 nt, 0-100%) : {t2['valid_parsed_in_0_100']:,}")
    if "new_patent_eligible_patents" in t2:
        print(
            f"Rows in new patents absent from Atlas 1.0  : {t2['new_patent_rows']:,} "
            f"({t2['new_patent_eligible_patents']:,} unique eligible patents)"
        )
    else:
        print(f"Rows in new patents absent from Atlas 1.0  : {t2['new_patent_rows']:,}")
    print(f"Dropped Atlas 1.0 exact-sequence overlaps  : {t2['dropped_atlas1_seq_duplicates_in_new_patents']:,}")
    print(f"Retained strictly disjoint Track 2 rows    : {t2['strict_disjoint_rows']:,}")
    print(f"Retained Track 2 patents                   : {t2['strict_disjoint_patents']:,}")
    if "strict_disjoint_genes" in t2:
        print(
            f"Retained Track 2 genes / screens (>=8)     : {t2['strict_disjoint_genes']:,} genes / "
            f"{t2['screens_ge8_all']} all ({t2['screens_ge8_mapped']} GRCh38-mapped, {t2['mapped_grch38_pct']:.2f}%)"
        )
    print("")
    print("=== Atlas 2.0 HELM Sugar Monomer Inventory ===")
    for tok, cnt in exp["atlas2_helm_sugar_monomer_counts"].items():
        print(f"  {tok:8s} : {cnt:,}")
    print(f"  LNA / 2'-F / PMO monomers : {exp['atlas2_lna_or_2f_monomers']}")


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--atlas1", type=Path, default=None, help="Path to Atlas 1.0 parquet or CSV.GZ")
    ap.add_argument("--atlas2", type=Path, default=None, help="Path to Atlas 2.0 in_vitro_inhibition.parquet")
    ap.add_argument("--manifest", type=Path, default=DEFAULT_MANIFEST, help="Path to dataset_audit_summary.json")
    ap.add_argument(
        "--summary-only",
        action="store_true",
        help="Print verified deduplication breakdown from manifests/dataset_audit_summary.json",
    )
    ap.add_argument("--json", action="store_true", help="Emit machine-readable JSON instead of formatted text")
    args = ap.parse_args(argv)

    use_summary = args.summary_only or (args.atlas1 is None and args.atlas2 is None)
    if use_summary:
        if not args.manifest.exists():
            print(f"Error: manifest not found at {args.manifest}", file=sys.stderr)
            return 1
        data = json.loads(args.manifest.read_text(encoding="utf-8"))
        payload = {
            "atlas2_expansion_audit": data["atlas2_expansion_audit"],
            "track2": data["track2"],
        }
        if args.json:
            print(json.dumps(payload, indent=2))
        else:
            print_audit_report(payload, source_label="verified manifest summary")
        return 0

    if args.atlas1 is None or args.atlas2 is None:
        print("Error: live mode requires both --atlas1 and --atlas2 (or pass --summary-only).", file=sys.stderr)
        return 2

    payload = run_live_audit(args.atlas1, args.atlas2)
    if args.json:
        print(json.dumps(payload, indent=2))
    else:
        print_audit_report(payload, source_label="live source audit")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
