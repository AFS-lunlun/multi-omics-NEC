#!/usr/bin/env python3
# -*- coding: utf-8 -*-

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import os
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Tuple

import numpy as np
import pandas as pd


@dataclass(frozen=True)
class DatasetSpec:
    project: str
    asv_table: str
    metadata: str
    sequences_fasta: Optional[str] = None
    prefer_group_col: Optional[str] = None
    filter_expr: Optional[Tuple[str, str]] = None  # keep rows where col == value


DATASETS: List[DatasetSpec] = [
    DatasetSpec("PRJEB6345", "ASV_table_PRJEB6345.tsv", "metadata_PRJEB6345.csv", "ASV_seqs_PRJEB6345.fasta", "Group"),
    DatasetSpec("PRJNA241129", "ASV_table_PRJNA241129.tsv", "metadata_PRJNA241129.tsv", "ASV_seqs_PRJNA241129.fasta", "group"),
    DatasetSpec("PRJNA264177", "ASV_table_PRJNA264177.tsv", "metadata_PRJNA264177.tsv", "ASV_seqs_PRJNA264177.fasta", "group"),
    DatasetSpec("PRJNA339264", "ASV_table_PRJNA339264.tsv", "metadata_PRJNA339264.tsv", "ASV_seqs_PRJNA339264.fasta", "group"),
    DatasetSpec("PRJNA448455", "ASV_table_PRJNA448455.tsv", "metadata_PRJNA448455.csv", "ASV_seqs_PRJNA448455.fasta", "Group"),
    # PRJNA470548：ASV 表以“序列字符串”作为特征名，优先用 csv 版本（列更多）
    DatasetSpec("PRJNA470548", "ASV_table_PRJNA470548.csv", "metadata_PRJNA470548.csv", "ASV_seqs_PRJNA470548.fasta", "Group"),
    # PRJNA495604：混有 tissue 与 stool；做 16S 时只保留 stool
    DatasetSpec("PRJNA495604", "ASV_table_PRJNA495604.csv", "metadata_PRJNA495604.csv", "ASV_seqs_PRJNA495604.fasta", "Group", ("env_material", "stool")),
    DatasetSpec("PRJNA889687", "ASV_table_PRJNA889687.tsv", "metadata_PRJNA889687.csv", "ASV_seqs_PRJNA889687.fasta", "Group"),
    DatasetSpec("PRJNA901061", "ASV_table_PRJNA901061.tsv", "metadata_PRJNA901061.tsv", "ASV_seqs_PRJNA901061.fasta", "group"),
]


def _read_table(path: Path) -> pd.DataFrame:
    if path.suffix.lower() == ".tsv":
        return pd.read_csv(path, sep="\t", dtype=str, engine="python")
    return pd.read_csv(path, sep=",", dtype=str, engine="python")


def _coerce_numeric(df: pd.DataFrame) -> pd.DataFrame:
    x = df.apply(pd.to_numeric, errors="coerce").fillna(0.0)
    return x


def _md5_seq(seq: str) -> str:
    s = str(seq).strip().upper().replace("U", "T")
    return hashlib.md5(s.encode("utf-8")).hexdigest()


def _read_fasta(path: Path) -> Dict[str, str]:
    seqs: Dict[str, str] = {}
    cur_id: Optional[str] = None
    cur: List[str] = []
    with path.open("r") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if cur_id is not None:
                    seqs[cur_id] = "".join(cur).upper()
                cur_id = line[1:].split()[0]
                cur = []
            else:
                cur.append(line)
    if cur_id is not None:
        seqs[cur_id] = "".join(cur).upper()
    return seqs


def _detect_metadata_sample_col(df: pd.DataFrame) -> str:
    # common columns
    candidates = [c for c in df.columns if c.lower() in {"sampleid", "sample_id", "sample", "run", "runid", "library.name", "sample.name"}]
    if candidates:
        return candidates[0]
    # fallback: first column
    return df.columns[0]


def _normalize_group_binary(val: str) -> Optional[str]:
    if val is None:
        return None
    s = str(val).strip().lower()
    if s in {"", "na", "nan", "none"}:
        return None
    if "nec" in s:
        return "case"
    if s in {"control", "healthy", "hc"}:
        return "control"
    # some datasets use week1/week4, FPIAP etc; we treat non-NEC as control-like for within-dataset centroid
    return "control"


def _load_metadata(path: Path, prefer_group_col: Optional[str]) -> Tuple[pd.DataFrame, str, Optional[str]]:
    df = _read_table(path)
    # qiime2 style types row
    if len(df) and str(df.iloc[0, 0]).startswith("#q2:types"):
        df = df.iloc[1:].copy()

    sample_col = _detect_metadata_sample_col(df)

    group_col = None
    if prefer_group_col and prefer_group_col in df.columns:
        group_col = prefer_group_col
    else:
        # heuristic
        for c in df.columns:
            if c.lower() in {"group", "nec.stage", "stage", "diagnosis"}:
                group_col = c
                break

    if group_col is not None:
        df["group_raw"] = df[group_col].astype(str)
        df["group_binary"] = df[group_col].map(_normalize_group_binary)
    else:
        df["group_raw"] = "NA"
        df["group_binary"] = None

    df = df.rename(columns={sample_col: "sample_id"})
    df["sample_id"] = df["sample_id"].astype(str)
    return df, "sample_id", group_col


def _load_asv_table_counts(path: Path) -> Tuple[pd.DataFrame, Dict[str, str], Dict[str, str]]:
    """
    Return:
      - counts: samples x features (float)
      - feature_to_original: feature_id -> original feature identifier (from table columns/rows)
      - feature_to_sequence: feature_id -> DNA sequence if available from table identifiers (e.g., PRJNA470548)
    """
    raw = _read_table(path)
    if raw.shape[1] < 2:
        raise ValueError(f"ASV table has too few columns: {path}")

    first_col = raw.columns[0]

    # Case A: features are rows (ASV_ID in first column)
    if str(first_col).strip().lower() in {"asv_id", "featureid", "feature_id"}:
        raw = raw.rename(columns={first_col: "feature_original"})
        raw = raw.set_index("feature_original")
        counts = _coerce_numeric(raw).T
        counts.index = counts.index.astype(str)
        counts.index.name = "sample_id"
        feature_to_original = {str(c): str(c) for c in counts.columns}
        return counts, feature_to_original, {}

    # Case B: samples are rows, features are columns
    counts = raw.copy()
    # sample id column may be empty header or 'Unnamed: 0'
    idx_col = first_col
    counts = counts.rename(columns={idx_col: "sample_id"}).set_index("sample_id")
    counts.index = counts.index.astype(str)
    counts = _coerce_numeric(counts)

    # Special: PRJNA470548 uses sequences as column names (very long A/C/G/T strings)
    feature_to_sequence: Dict[str, str] = {}
    feature_to_original: Dict[str, str] = {}
    new_cols: List[str] = []
    for c in counts.columns:
        oc = str(c)
        # If it looks like a DNA sequence, hash it
        if len(oc) >= 50 and set(oc.upper()) <= set("ACGTN"):
            fid = _md5_seq(oc)
            feature_to_sequence[fid] = oc.upper()
            feature_to_original[fid] = oc
            new_cols.append(fid)
        else:
            fid = oc
            feature_to_original[fid] = oc
            new_cols.append(fid)
    counts.columns = new_cols
    return counts, feature_to_original, feature_to_sequence


def _filter_counts(counts: pd.DataFrame, min_library_size: int, min_feature_total: int, min_feature_prevalence: int) -> Tuple[pd.DataFrame, Dict[str, int]]:
    info: Dict[str, int] = {}
    # library size filter
    lib = counts.sum(axis=1)
    keep_samples = lib >= float(min_library_size)
    info["n_samples_before"] = int(counts.shape[0])
    info["n_samples_after_lib_filter"] = int(keep_samples.sum())
    counts = counts.loc[keep_samples].copy()

    # feature total & prevalence
    info["n_features_before"] = int(counts.shape[1])
    feat_total = counts.sum(axis=0)
    feat_prev = (counts > 0).sum(axis=0)
    keep_feat = (feat_total >= float(min_feature_total)) & (feat_prev >= int(min_feature_prevalence))
    counts_filt = counts.loc[:, keep_feat].copy()

    # If filters are too strict for a sparse dataset, relax to keep any observed feature.
    # Downstream differential testing can still apply prevalence cuts.
    if counts_filt.shape[1] == 0 and counts.shape[1] > 0:
        keep_feat2 = (feat_total > 0) & (feat_prev >= 1)
        counts_filt = counts.loc[:, keep_feat2].copy()
        info["feature_filter_relaxed"] = 1
        info["n_features_after"] = int(counts_filt.shape[1])
    else:
        info["feature_filter_relaxed"] = 0
        info["n_features_after"] = int(counts_filt.shape[1])

    counts = counts_filt
    return counts, info


def _shannon(counts_row: np.ndarray) -> float:
    s = float(counts_row.sum())
    if s <= 0:
        return 0.0
    p = counts_row / s
    p = p[p > 0]
    return float(-(p * np.log(p)).sum())


def _bray_curtis(a: np.ndarray, b: np.ndarray) -> float:
    denom = float(a.sum() + b.sum())
    if denom <= 0:
        return 0.0
    return float(np.abs(a - b).sum() / denom)


def _compute_alpha_and_dysbiosis(counts: pd.DataFrame, meta: pd.DataFrame) -> pd.DataFrame:
    if counts.shape[0] == 0:
        return pd.DataFrame(columns=["sample_id", "library_size", "richness", "shannon", "dominance", "dysbiosis_bc_to_control_centroid"])

    # alpha diversity
    arr = counts.to_numpy(dtype=float)
    lib = arr.sum(axis=1)
    richness = (arr > 0).sum(axis=1)
    shannon = np.array([_shannon(arr[i]) for i in range(arr.shape[0])], dtype=float)
    if counts.shape[1] == 0:
        dominance = np.zeros(arr.shape[0], dtype=float)
    else:
        dominance = (arr.max(axis=1) / np.maximum(lib, 1.0)).astype(float)

    out = pd.DataFrame(
        {
            "sample_id": counts.index.astype(str),
            "library_size": lib.astype(float),
            "richness": richness.astype(int),
            "shannon": shannon.astype(float),
            "dominance": dominance.astype(float),
        }
    ).set_index("sample_id")

    # dysbiosis: distance to "control/healthy" centroid in compositional space (relative abundance)
    meta2 = meta.set_index("sample_id", drop=False)
    common = counts.index.intersection(meta2.index)
    if len(common) >= 3 and "group_binary" in meta2.columns:
        rel = counts.loc[common].div(counts.loc[common].sum(axis=1), axis=0).fillna(0.0)
        ctrl = meta2.loc[common]["group_binary"].fillna("").astype(str) == "control"
        if int(ctrl.sum()) >= 2:
            centroid = rel.loc[ctrl].mean(axis=0).to_numpy(dtype=float)
            dys = []
            for sid in common:
                dys.append(_bray_curtis(rel.loc[sid].to_numpy(dtype=float), centroid))
            out.loc[common, "dysbiosis_bc_to_control_centroid"] = np.array(dys, dtype=float)
        else:
            out.loc[common, "dysbiosis_bc_to_control_centroid"] = np.nan
    else:
        out["dysbiosis_bc_to_control_centroid"] = np.nan

    return out.reset_index()


def _write_fasta(path: Path, seqs: Dict[str, str]) -> None:
    with path.open("w") as f:
        for fid, seq in seqs.items():
            f.write(f">{fid}\n")
            # wrap 80
            for i in range(0, len(seq), 80):
                f.write(seq[i : i + 80] + "\n")


def process_one(spec: DatasetSpec, asv_group: Path, out_dir: Path, min_library_size: int, min_feature_total: int, min_feature_prevalence: int) -> None:
    in_asv = asv_group / spec.asv_table
    in_meta = asv_group / spec.metadata
    if not in_asv.exists():
        raise FileNotFoundError(str(in_asv))
    if not in_meta.exists():
        raise FileNotFoundError(str(in_meta))

    meta, _, _ = _load_metadata(in_meta, spec.prefer_group_col)
    if spec.filter_expr is not None:
        col, val = spec.filter_expr
        if col in meta.columns:
            meta = meta.loc[meta[col].astype(str) == str(val)].copy()

    counts, feature_to_original, feature_to_sequence_from_table = _load_asv_table_counts(in_asv)

    # Align samples by intersection
    meta_ids = set(meta["sample_id"].astype(str))
    counts = counts.loc[[i for i in counts.index if i in meta_ids]].copy()
    meta = meta.loc[meta["sample_id"].isin(counts.index)].copy()
    meta = meta.drop_duplicates(subset=["sample_id"]).copy()
    meta = meta.set_index("sample_id", drop=False).loc[counts.index].reset_index(drop=True)

    counts, qc = _filter_counts(counts, min_library_size, min_feature_total, min_feature_prevalence)
    # Re-align metadata after filtering
    meta = meta.set_index("sample_id", drop=False).loc[counts.index].reset_index(drop=True)

    proj_out = out_dir / spec.project
    proj_out.mkdir(parents=True, exist_ok=True)

    # Build features.fasta
    feature_seqs: Dict[str, str] = {}
    # Prefer sequences derived from table (PRJNA470548)
    feature_seqs.update({fid: seq for fid, seq in feature_to_sequence_from_table.items() if fid in counts.columns})
    # Otherwise load provided fasta and subset
    if spec.sequences_fasta:
        fasta_path = asv_group / spec.sequences_fasta
        if fasta_path.exists():
            fasta = _read_fasta(fasta_path)
            for fid in counts.columns:
                if fid in feature_seqs:
                    continue
                if fid in fasta:
                    feature_seqs[fid] = fasta[fid]
    # If still missing sequences, leave them out (PICRUSt2 will be skipped for that dataset)

    # feature_map.tsv
    feature_map = pd.DataFrame(
        {
            "feature_id": list(counts.columns.astype(str)),
            "original_feature": [feature_to_original.get(str(fid), str(fid)) for fid in counts.columns.astype(str)],
            "has_sequence": [str(fid) in feature_seqs for fid in counts.columns.astype(str)],
        }
    )

    # Write outputs
    counts_out = proj_out / "counts.tsv"
    counts_reset = counts.copy()
    counts_reset.insert(0, "sample_id", counts_reset.index.astype(str))
    counts_reset.to_csv(counts_out, sep="\t", index=False)

    meta_out = proj_out / "metadata.tsv"
    meta.to_csv(meta_out, sep="\t", index=False)

    fmap_out = proj_out / "feature_map.tsv"
    feature_map.to_csv(fmap_out, sep="\t", index=False)

    fasta_out = proj_out / "features.fasta"
    if feature_seqs:
        _write_fasta(fasta_out, feature_seqs)
    else:
        fasta_out.write_text("")

    # alpha + dysbiosis (safe for sparse/empty feature sets)
    dys = _compute_alpha_and_dysbiosis(counts, meta)
    dys.to_csv(proj_out / "dysbiosis.tsv", sep="\t", index=False)

    # QC summary
    summary = {
        "project": spec.project,
        "asv_table": spec.asv_table,
        "metadata": spec.metadata,
        "n_samples": int(counts.shape[0]),
        "n_features": int(counts.shape[1]),
        "n_features_with_sequence": int(sum(1 for fid in counts.columns.astype(str) if fid in feature_seqs)),
        "filters": {
            "min_library_size": int(min_library_size),
            "min_feature_total": int(min_feature_total),
            "min_feature_prevalence": int(min_feature_prevalence),
            "metadata_filter_expr": list(spec.filter_expr) if spec.filter_expr else None,
        },
        "qc": qc,
    }
    (proj_out / "summary.json").write_text(json.dumps(summary, indent=2))


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--asv-group", required=True, help="ASV_group directory")
    ap.add_argument("--out", required=True, help="Output directory for processed datasets")
    ap.add_argument("--min-library-size", type=int, default=1000)
    ap.add_argument("--min-feature-total", type=int, default=10)
    ap.add_argument("--min-feature-prevalence", type=int, default=2)
    args = ap.parse_args()

    asv_group = Path(args.asv_group)
    out_dir = Path(args.out)
    out_dir.mkdir(parents=True, exist_ok=True)

    for spec in DATASETS:
        try:
            process_one(
                spec=spec,
                asv_group=asv_group,
                out_dir=out_dir,
                min_library_size=args.min_library_size,
                min_feature_total=args.min_feature_total,
                min_feature_prevalence=args.min_feature_prevalence,
            )
            print(f"[OK] {spec.project}")
        except Exception as e:
            print(f"[FAIL] {spec.project}: {e}")


if __name__ == "__main__":
    main()

