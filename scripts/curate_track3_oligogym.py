#!/usr/bin/env python3
"""Reproduce OligoGym `Hwang_2024_1` Track 3 filtering and exclusion accounting
(32,602 raw rows -> 4,026 human-cell knockdown gapmers: 2,183 protein-coding mRNA, 1,834 lncRNA, 9 viral HBV).

Supports:
  - `--summary-only` (default when `--input` / `--atlas1` are omitted): prints
    the verified exclusion breakdown from `manifests/dataset_audit_summary.json`.
  - Live mode (`--input <hwang_2024_1.csv.gz> --atlas1 <track1_or_atlas1.parquet>`):
    re-executes all deterministic filters and writes optional curated CSV/Parquet.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import re
import sys
from typing import Any

import pandas as pd

BENCHMARK_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_MANIFEST = BENCHMARK_ROOT / "manifests" / "dataset_audit_summary.json"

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


def _read_table(path: Path) -> pd.DataFrame:
    suf = "".join(path.suffixes).lower()
    if suf.endswith(".parquet"):
        return pd.read_parquet(path)
    return pd.read_csv(path, low_memory=False)


def run_live_curation(input_path: Path, atlas1_path: Path, out_path: Path | None = None) -> dict[str, Any]:
    """Apply deterministic OligoGym Hwang_2024_1 exclusions and return counts."""
    a1 = _read_table(atlas1_path)
    a1_seqs = set(a1["aso_sequence_5_to_3"].astype(str).map(to_dna))

    hw = _read_table(input_path)
    n_raw = int(len(hw))
    hw = hw.copy()
    hw["source_row_idx"] = list(range(len(hw)))
    hw["aso_sequence_5_to_3"] = hw["fasta"].astype(str).map(to_dna)
    in_a1_mask = hw["aso_sequence_5_to_3"].isin(a1_seqs)
    df3 = hw[~in_a1_mask].copy()
    n_not_a1 = int(len(df3))

    excl_counts: dict[str, int] = {
        "in_atlas1_seq": int(in_a1_mask.sum()),
        "negative_control": int((df3["targets"] == "negative_control").sum()),
        "mouse_cell_line": int((df3["cell_line"] == "Mouse Primary Neuronal Cell").sum()),
        "oscillation_neurotox": int((df3["cell_line"] == "Oscillation").sum()),
        "tubulin_ceiling": int((df3["cell_line"] == "Tubulin").sum()),
    }
    keep = (
        (df3["targets"] != "negative_control")
        & (df3["cell_line"] != "Mouse Primary Neuronal Cell")
        & (df3["cell_line"] != "Oscillation")
        & (df3["cell_line"] != "Tubulin")
    )
    df3 = df3[keep].copy()
    parsed = [parse_helm_monomers(h) for h in df3["x"]]
    df3["_parsed"] = parsed
    excl_counts["unparsed_helm"] = int(df3["_parsed"].isna().sum())
    df3 = df3[df3["_parsed"].notna()].copy()
    df3["inhibition_percent"] = pd.to_numeric(df3["y"], errors="coerce")
    df3 = df3[df3["inhibition_percent"].between(0.0, 100.0)].reset_index(drop=True)

    df3["sugar_mods"] = [p[0] for p in df3["_parsed"]]
    df3["backbone_mods"] = [p[2] for p in df3["_parsed"]]
    df3["chemistry_group"] = [
        "lna" if "LNA" in sg else ("cet_moe" if ("CET" in sg or "MOE" in sg) else "other")
        for sg in df3["sugar_mods"]
    ]
    df3["screen_id"] = [
        f"hwang__{g}__{cl}__{c}"
        for g, cl, c in zip(df3["targets"], df3["cell_line"], df3["concentration"])
    ]
    df3 = df3.drop(columns=["_parsed"])

    if out_path is not None:
        out_path.parent.mkdir(parents=True, exist_ok=True)
        if str(out_path).endswith(".parquet"):
            df3.to_parquet(out_path, index=False)
        else:
            df3.to_csv(out_path, index=False)

    scr_counts = df3.groupby("screen_id").size()
    return {
        "hwang_raw_rows": n_raw,
        "not_in_atlas1_rows": n_not_a1,
        "exclusions": excl_counts,
        "retained_rows": int(len(df3)),
        "chemistry_group_counts": df3["chemistry_group"].value_counts().to_dict(),
        "screens_ge8_all": int((scr_counts >= 8).sum()),
    }


def print_curation_report(t3: dict[str, Any], source_label: str) -> None:
    excl = t3["exclusions"]
    chem = t3["chemistry_group_counts"]
    print(f"=== Track 3 OligoGym Hwang_2024_1 Curation Audit ({source_label}) ===")
    print(f"Raw Hwang_2024_1 rows              : {t3['hwang_raw_rows']:,}")
    print(f"  - In Atlas 1.0 exact sequences   : -{excl['in_atlas1_seq']:,}")
    print(f"Non-Atlas-1.0 rows                 : {t3['not_in_atlas1_rows']:,}")
    print(f"  - Negative controls              : -{excl['negative_control']:,}")
    print(f"  - Mouse primary neuronal rows    : -{excl['mouse_cell_line']:,}")
    print(f"  - Oscillation neurotoxicity rows : -{excl['oscillation_neurotox']:,}")
    print(f"  - Tubulin ceiling-control rows   : -{excl['tubulin_ceiling']:,}")
    print(f"  - Unparsed HELM annotations      : -{excl['unparsed_helm']:,}")
    print(f"Retained human-cell gapmer rows    : {t3['retained_rows']:,}")
    print(
        f"Chemistry groups                   : LNA={chem.get('lna', 0):,}, "
        f"cEt/MOE={chem.get('cet_moe', 0):,}, other={chem.get('other', 0):,}"
    )
    print(f"Screens with >= 8 compounds        : {t3['screens_ge8_all']}")
    if "mapped_grch38_rows" in t3:
        print(f"GRCh38-mapped rows                 : {t3['mapped_grch38_rows']:,} ({t3['mapped_grch38_pct']:.2f}%)")
    print(
        "Source caveats                     : Hwang_2024_1 lacks a delivery column (comparators received uniform 'Gymnosis'); "
        "HIF1A knockdown was measured at 5 uM in PMC6965521 while Hwang_2024_1 records 0.1 uM (100 nM) from cytotoxicity."
    )


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--input", type=Path, default=None, help="Path to raw OligoGym hwang_2024_1.csv.gz")
    ap.add_argument("--atlas1", type=Path, default=None, help="Path to Atlas 1.0 parquet or CSV.GZ")
    ap.add_argument("--out", type=Path, default=None, help="Optional output path for curated rows (live mode)")
    ap.add_argument("--manifest", type=Path, default=DEFAULT_MANIFEST, help="Path to dataset_audit_summary.json")
    ap.add_argument(
        "--summary-only",
        action="store_true",
        help="Print verified exclusion accounting from manifests/dataset_audit_summary.json",
    )
    ap.add_argument("--json", action="store_true", help="Emit machine-readable JSON instead of formatted text")
    args = ap.parse_args(argv)

    use_summary = args.summary_only or (args.input is None and args.atlas1 is None)
    if use_summary:
        if not args.manifest.exists():
            print(f"Error: manifest not found at {args.manifest}", file=sys.stderr)
            return 1
        data = json.loads(args.manifest.read_text(encoding="utf-8"))
        t3 = data["track3"]
        if args.json:
            print(json.dumps(t3, indent=2))
        else:
            print_curation_report(t3, source_label="verified manifest summary")
        return 0

    if args.input is None or args.atlas1 is None:
        print("Error: live mode requires both --input and --atlas1 (or pass --summary-only).", file=sys.stderr)
        return 2

    t3 = run_live_curation(args.input, args.atlas1, out_path=args.out)
    if args.json:
        print(json.dumps(t3, indent=2))
    else:
        print_curation_report(t3, source_label="live source curation")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
