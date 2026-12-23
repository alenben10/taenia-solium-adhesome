"""Phase B4: Independent within-study Taenia solium RNA-seq expression atlas.

Ingests Salmon quantification outputs (``quant.sf`` and ``aux_info/meta_info.json``)
alongside ``data/rnaseq_manifest.json`` and performs:

1. Fail-closed per-run Salmon mapping-rate QC (flagging missing runs, absent
   ``aux_info/meta_info.json``, or low-mapping/host-contaminated runs below
   ``--min-mapping-rate``; excluding failed QC runs by default unless
   ``--include-failed-qc`` is passed).
2. Gene-level TPM, count, and abundance-weighted ``EffectiveLength`` matrix
   aggregation (via ``--tx2gene`` or WormBase ParaSite WBPS18 transcript-to-gene
   ID normalization).
3. Strictly **within-study** differential expression (cross-BioProject DE is
   explicitly prohibited):
   - Primary inference engine (``--engine auto``, default): R/DESeq2 with exact
     Soneson/Love ``EffectiveLength`` normalization factors (no external
     ``tximport`` R package required), ``alpha = fdr_threshold``, a single
     shared-dispersion model (``~ condition``) across all included runs of a
     multi-group study for unpaired contrasts, and ``~ pair_id + condition`` for
     paired contrasts. ``DE_Tested`` requires non-NA ``padj`` so DESeq2
     independent-filtering exclusions are omitted from enrichment denominators.
   - Automatic fallback (or ``--engine python``): size-factor-normalized
     ``log2(CPM + prior_count)`` empirical Bayes variance-moderated paired or
     unpaired t-test with exact Student-t survival probabilities (Lentz's
     regularized incomplete beta continued fraction) + Benjamini-Hochberg FDR,
     with zero dependency on ``scipy`` or ``statsmodels``.
   - Pairing sensitivity analysis for small paired designs (``n_pairs <= 4``):
     evaluates the unpaired contrast and all ``n_pairs!`` pairing permutations
     and writes ``pairing_sensitivity_<project>_<contrast>.csv``.
4. Strictly **descriptive** presence/TPM/percentile-rank summaries for
   ``descriptive_only`` studies (``PRJNA733169`` single-egg RNA-seq) — no
   differential expression p-values or fold changes are generated.
5. Exact one-sided and two-sided Fisher's exact enrichment tests (pure Python
   log-hypergeometric math + BH-FDR) assessing non-degenerate curated adhesome
   foregrounds (``Curated_Surface_Adhesin_Tier1``,
   ``Curated_Adhesome_Tier1_Plus_Tier2_Linker``, ``Legacy_Homology_Positive``),
   ``Evidence_Tier``, adhesin families, and topology classes against the
   complementary tested proteome.
"""

from __future__ import annotations

import argparse
import itertools
import json
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile
import warnings
from pathlib import Path
from typing import Any, Sequence

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

import numpy as np
import pandas as pd


# ---------------------------------------------------------------------------
# Pure-Python exact statistical functions (zero scipy/statsmodels dependency)
# ---------------------------------------------------------------------------


def _betacf(a: float, b: float, x: float, max_iter: int = 300, eps: float = 3.0e-14) -> float:
    """Evaluate continued fraction for regularized incomplete beta via Lentz's method."""
    fpmin = 1.0e-300
    qab = a + b
    qap = a + 1.0
    qam = a - 1.0
    c = 1.0
    d = 1.0 - qab * x / qap
    if abs(d) < fpmin:
        d = fpmin
    d = 1.0 / d
    h = d
    for m in range(1, max_iter + 1):
        m2 = 2 * m
        aa = m * (b - m) * x / ((qam + m2) * (a + m2))
        d = 1.0 + aa * d
        if abs(d) < fpmin:
            d = fpmin
        c = 1.0 + aa / c
        if abs(c) < fpmin:
            c = fpmin
        d = 1.0 / d
        h *= d * c

        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
        d = 1.0 + aa * d
        if abs(d) < fpmin:
            d = fpmin
        c = 1.0 + aa / c
        if abs(c) < fpmin:
            c = fpmin
        d = 1.0 / d
        delta = d * c
        h *= delta
        if abs(delta - 1.0) < eps:
            break
    return h


def regularized_incomplete_beta(a: float, b: float, x: float) -> float:
    """Compute exact regularized incomplete beta function I_x(a, b)."""
    if x <= 0.0:
        return 0.0
    if x >= 1.0:
        return 1.0
    if a <= 0.0 or b <= 0.0:
        return float("nan")
    log_bt = (
        math.lgamma(a + b)
        - math.lgamma(a)
        - math.lgamma(b)
        + a * math.log(x)
        + b * math.log(1.0 - x)
    )
    bt = math.exp(log_bt) if log_bt > -745.0 else 0.0
    if x < (a + 1.0) / (a + b + 2.0):
        val = bt * _betacf(a, b, x) / a
    else:
        val = 1.0 - bt * _betacf(b, a, 1.0 - x) / b
    return min(max(val, 0.0), 1.0)


def student_t_two_sided_pvalue(t_stat: float, df: float) -> float:
    """Compute exact two-sided Student-t p-value for statistic ``t_stat`` and ``df``."""
    if not math.isfinite(df) or df <= 0.0 or math.isnan(t_stat):
        return float("nan")
    if math.isinf(t_stat):
        return 0.0
    if t_stat == 0.0:
        return 1.0
    x = df / (df + t_stat * t_stat)
    return regularized_incomplete_beta(0.5 * df, 0.5, x)


def benjamini_hochberg(pvalues: Sequence[float] | np.ndarray) -> np.ndarray:
    """Compute Benjamini-Hochberg FDR adjusted p-values preserving NaN entries."""
    p = np.asarray(pvalues, dtype=float)
    out = np.full(p.shape, np.nan, dtype=float)
    valid_mask = np.isfinite(p)
    n_valid = int(valid_mask.sum())
    if n_valid == 0:
        return out
    valid_p = np.clip(p[valid_mask], 0.0, 1.0)
    order = np.argsort(valid_p, kind="mergesort")
    ranked_p = valid_p[order]
    ranks = np.arange(1, n_valid + 1, dtype=float)
    raw_q = ranked_p * (n_valid / ranks)
    monotone_q = np.minimum.accumulate(raw_q[::-1])[::-1]
    monotone_q = np.clip(monotone_q, 0.0, 1.0)
    adj_valid = np.empty(n_valid, dtype=float)
    adj_valid[order] = monotone_q
    out[valid_mask] = adj_valid
    return out


def _log_choose(n: int, k: int) -> float:
    if k < 0 or k > n:
        return float("-inf")
    return math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1)


def fisher_exact_2x2(a: int, b: int, c: int, d: int) -> tuple[float, float, float, float]:
    """Exact 2x2 Fisher's exact test via log-hypergeometric probabilities.

    Contingency table::

        [[a, b],
         [c, d]]

    Returns ``(odds_ratio, p_greater, p_less, p_two_sided)`` where ``p_greater``
    tests enrichment of ``a`` (right tail) and ``p_two_sided`` sums all tables
    with hypergeometric probability ``<= P(X = a) * (1 + 1e-12)``.

    If ANY marginal sum (``a + b``, ``c + d``, ``a + c``, or ``b + d``) is zero,
    the odds ratio is undefined and ``float("nan")`` is returned (never ``0.0``).
    """
    a, b, c, d = int(a), int(b), int(c), int(d)
    if min(a, b, c, d) < 0:
        raise ValueError(f"Contingency table entries must be non-negative: {(a, b, c, d)}")

    row1 = a + b
    row2 = c + d
    col1 = a + c
    col2 = b + d
    total = row1 + row2
    if row1 == 0 or row2 == 0 or col1 == 0 or col2 == 0 or total == 0:
        return float("nan"), 1.0, 1.0, 1.0

    if b == 0 or c == 0:
        odds_ratio = float("inf")
    else:
        odds_ratio = (a * d) / (b * c)

    k_min = max(0, col1 - row2)
    k_max = min(row1, col1)
    denom = _log_choose(total, col1)

    probs: list[tuple[int, float]] = []
    obs_prob = 0.0
    for k in range(k_min, k_max + 1):
        lp = _log_choose(row1, k) + _log_choose(row2, col1 - k) - denom
        pk = math.exp(lp) if lp > -745.0 else 0.0
        probs.append((k, pk))
        if k == a:
            obs_prob = pk

    p_greater = min(1.0, sum(pk for k, pk in probs if k >= a))
    p_less = min(1.0, sum(pk for k, pk in probs if k <= a))
    thresh = obs_prob * (1.0 + 1.0e-12)
    p_two_sided = min(1.0, sum(pk for _, pk in probs if pk <= thresh))
    return odds_ratio, p_greater, p_less, p_two_sided


# ---------------------------------------------------------------------------
# ID normalization, manifest loading, and Salmon ingestion
# ---------------------------------------------------------------------------


_ISOFORM_SUFFIX_RE = re.compile(r"(\.\d+|-T\d+|_T\d+)$")


def normalize_wbps_gene_id(raw_id: str) -> str:
    """Normalize WBPS18 transcript/protein IDs to gene IDs (e.g. TsM_000000100.1 -> TsM_000000100)."""
    token = str(raw_id).strip().split()[0]
    if token.startswith("transcript:"):
        token = token[len("transcript:") :]
    if token.startswith("gene:"):
        token = token[len("gene:") :]
    if token.startswith("protein:"):
        token = token[len("protein:") :]
    return _ISOFORM_SUFFIX_RE.sub("", token)


def load_tx2gene(path: Path | None) -> dict[str, str]:
    """Load optional transcript-to-gene mapping TSV/CSV."""
    if path is None:
        return {}
    sep = "\t" if path.suffix.lower() in {".tsv", ".txt"} else ","
    df = pd.read_csv(path, sep=sep, dtype=str)
    if df.shape[1] < 2:
        raise ValueError(f"--tx2gene file must have at least 2 columns: {path}")
    cols_lower = {c.lower(): c for c in df.columns}
    tx_col = cols_lower.get("transcript_id") or cols_lower.get("tx_id") or df.columns[0]
    gene_col = cols_lower.get("gene_id") or df.columns[1]
    return dict(zip(df[tx_col].astype(str).str.strip(), df[gene_col].astype(str).str.strip()))


def load_manifest(path: Path) -> dict[str, Any]:
    """Load and validate ``data/rnaseq_manifest.json``."""
    data = json.loads(path.read_text(encoding="utf-8"))
    if "runs" not in data or "studies" not in data:
        raise ValueError(f"Invalid RNA-seq manifest (missing 'runs' or 'studies'): {path}")
    return data


def locate_salmon_run_dir(salmon_dir: Path, run_accession: str) -> Path | None:
    """Locate ``<run_accession>/quant.sf`` under ``salmon_dir`` or ``salmon_dir/quant``."""
    candidates = [
        salmon_dir / run_accession,
        salmon_dir / "quant" / run_accession,
    ]
    for cand in candidates:
        if (cand / "quant.sf").is_file():
            return cand
    return None


def read_salmon_meta_info(run_dir: Path) -> dict[str, Any]:
    """Read Salmon ``aux_info/meta_info.json`` when present and valid JSON."""
    meta_path = run_dir / "aux_info" / "meta_info.json"
    if not meta_path.is_file():
        return {}
    try:
        return json.loads(meta_path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError):
        return {}


def read_salmon_quant(
    run_dir: Path,
    tx2gene: dict[str, str],
) -> tuple[pd.Series, pd.Series, pd.Series]:
    """Read a Salmon ``quant.sf`` file and aggregate TPM, NumReads, and EffectiveLength to Gene_ID.

    Gene-level ``EffectiveLength`` uses the Soneson/Love (``tximport``)
    abundance-weighted mean across isoforms (falling back to the arithmetic mean
    when gene TPM == 0, and defaulting to ``1000.0`` when ``EffectiveLength`` is
    absent in synthetic fixtures).
    """
    quant_path = run_dir / "quant.sf"
    df = pd.read_csv(quant_path, sep="\t")
    required = {"Name", "TPM", "NumReads"}
    missing = required - set(df.columns)
    if missing:
        raise ValueError(f"Missing columns {sorted(missing)} in {quant_path}")

    names = df["Name"].astype(str).str.strip()
    if tx2gene:
        gene_ids = names.map(lambda x: tx2gene.get(x, normalize_wbps_gene_id(x)))
    else:
        gene_ids = names.map(normalize_wbps_gene_id)

    tpm_vals = pd.to_numeric(df["TPM"], errors="coerce").fillna(0.0)
    cnt_vals = pd.to_numeric(df["NumReads"], errors="coerce").fillna(0.0)

    if "EffectiveLength" in df.columns:
        efflen_vals = pd.to_numeric(df["EffectiveLength"], errors="coerce").fillna(1000.0)
    else:
        efflen_vals = pd.Series(1000.0, index=df.index, dtype=float)

    work = pd.DataFrame(
        {
            "Gene_ID": gene_ids,
            "TPM": tpm_vals,
            "NumReads": cnt_vals,
            "EffectiveLength": efflen_vals,
        }
    )
    work["TPM_x_EffLen"] = work["TPM"] * work["EffectiveLength"]
    grp = work.groupby("Gene_ID", sort=True)
    agg = grp[["TPM", "NumReads", "TPM_x_EffLen"]].sum()
    mean_efflen = grp["EffectiveLength"].mean()
    weighted_efflen = np.where(
        agg["TPM"].to_numpy(dtype=float) > 0.0,
        agg["TPM_x_EffLen"].to_numpy(dtype=float) / np.where(agg["TPM"] > 0.0, agg["TPM"], 1.0),
        mean_efflen.to_numpy(dtype=float),
    )
    efflen_series = pd.Series(weighted_efflen, index=agg.index, name="EffectiveLength", dtype=float)
    return agg["TPM"], agg["NumReads"], efflen_series


def load_gene_catalog(path: Path) -> tuple[pd.DataFrame, str]:
    """Load optional adhesome gene catalog CSV/TSV and normalize ``Gene_ID``."""
    sep = "\t" if path.suffix.lower() in {".tsv", ".txt"} else ","
    df = pd.read_csv(path, sep=sep, dtype=str)
    id_candidates = ["Gene_ID", "WBPS_Gene_ID", "Protein_ID", "Transcript_ID", "gene_id", "protein_id"]
    id_col = None
    for cand in id_candidates:
        if cand in df.columns:
            id_col = cand
            break
    if id_col is None:
        id_col = df.columns[0]
    df = df.copy()
    df["Gene_ID"] = df[id_col].astype(str).map(normalize_wbps_gene_id)
    # Collapse duplicate transcript rows per Gene_ID deterministically
    if df["Gene_ID"].duplicated().any():
        agg_cols: dict[str, Any] = {}
        for col in df.columns:
            if col == "Gene_ID":
                continue
            agg_cols[col] = lambda s: ";".join(
                dict.fromkeys(v.strip() for v in s.dropna().astype(str) if v.strip())
            )
        df = df.groupby("Gene_ID", as_index=False).agg(agg_cols)
    return df, id_col


# ---------------------------------------------------------------------------
# Normalization, pairing validation, and within-study differential expression
# ---------------------------------------------------------------------------


def validate_within_study_runs(
    case_runs: list[dict[str, Any]],
    ctrl_runs: list[dict[str, Any]],
    bioproject: str,
    study_meta: dict[str, Any],
) -> None:
    """Enforce strict within-study DE guard and block descriptive-only studies."""
    if study_meta.get("analysis_role") == "descriptive_only":
        raise ValueError(
            f"Differential expression is prohibited for descriptive-only BioProject '{bioproject}'."
        )
    all_projects = {r["bioproject"] for r in case_runs + ctrl_runs}
    if all_projects != {bioproject}:
        raise ValueError(
            f"Cross-BioProject differential expression is strictly prohibited! "
            f"Expected only '{bioproject}', got {sorted(all_projects)}."
        )


def match_paired_runs(
    case_runs: list[dict[str, Any]],
    ctrl_runs: list[dict[str, Any]],
    bioproject: str,
    contrast: dict[str, Any],
) -> tuple[list[str], list[dict[str, Any]], list[dict[str, Any]]]:
    """Validate unique ``sample_pair_id`` per condition and return sorted matched pairs."""
    pair_col = contrast.get("pair_column") or "sample_pair_id"

    case_by_pair: dict[str, dict[str, Any]] = {}
    for r in case_runs:
        pid = r.get(pair_col)
        if not pid:
            continue
        pid_str = str(pid).strip()
        if not pid_str:
            continue
        if pid_str in case_by_pair:
            raise ValueError(
                f"Duplicate {pair_col}='{pid_str}' within case condition "
                f"'{contrast['case_condition']}' for paired contrast '{contrast['name']}' in {bioproject}."
            )
        case_by_pair[pid_str] = r

    ctrl_by_pair: dict[str, dict[str, Any]] = {}
    for r in ctrl_runs:
        pid = r.get(pair_col)
        if not pid:
            continue
        pid_str = str(pid).strip()
        if not pid_str:
            continue
        if pid_str in ctrl_by_pair:
            raise ValueError(
                f"Duplicate {pair_col}='{pid_str}' within control condition "
                f"'{contrast['control_condition']}' for paired contrast '{contrast['name']}' in {bioproject}."
            )
        ctrl_by_pair[pid_str] = r

    shared_pairs = sorted(set(case_by_pair) & set(ctrl_by_pair))
    if len(shared_pairs) < 2:
        raise ValueError(
            f"Paired contrast '{contrast['name']}' in {bioproject} requires >= 2 matched pairs "
            f"(found {len(shared_pairs)})."
        )
    return (
        shared_pairs,
        [case_by_pair[p] for p in shared_pairs],
        [ctrl_by_pair[p] for p in shared_pairs],
    )


def compute_size_factors(counts_df: pd.DataFrame) -> np.ndarray:
    """Compute DESeq2 median-of-ratios size factors (fallback to library-size scaling)."""
    mat = counts_df.to_numpy(dtype=float)
    positive_all = np.all(mat > 0.0, axis=1)
    if int(positive_all.sum()) >= 10:
        sub = mat[positive_all]
        geo_means = np.exp(np.mean(np.log(sub), axis=1, keepdims=True))
        ratios = sub / geo_means
        sf = np.median(ratios, axis=0)
        if np.all(np.isfinite(sf)) and np.all(sf > 0.0):
            return sf / np.exp(np.mean(np.log(sf)))

    lib_sizes = np.sum(mat, axis=0)
    pos_libs = lib_sizes[lib_sizes > 0.0]
    if len(pos_libs) == 0:
        return np.ones(mat.shape[1], dtype=float)
    median_lib = float(np.median(pos_libs))
    sf = np.where(lib_sizes > 0.0, lib_sizes / median_lib, 1.0)
    return sf


def run_within_study_de_python(
    counts_df: pd.DataFrame,
    tpm_df: pd.DataFrame,
    case_runs: list[dict[str, Any]],
    ctrl_runs: list[dict[str, Any]],
    bioproject: str,
    study_meta: dict[str, Any],
    contrast: dict[str, Any],
    min_total_counts: float = 10.0,
    prior_count: float = 1.0,
    prior_df: float = 3.0,
    lfc_threshold: float = 1.0,
    fdr_threshold: float = 0.05,
) -> pd.DataFrame:
    """Run size-factor-normalized empirical Bayes moderated paired or unpaired within-study DE."""
    validate_within_study_runs(case_runs, ctrl_runs, bioproject, study_meta)

    paired_requested = bool(contrast.get("paired", False))
    if paired_requested:
        _, matched_case, matched_ctrl = match_paired_runs(case_runs, ctrl_runs, bioproject, contrast)
        case_ids = [r["run_accession"] for r in matched_case]
        ctrl_ids = [r["run_accession"] for r in matched_ctrl]
        is_paired = True
    else:
        case_ids = [r["run_accession"] for r in case_runs]
        ctrl_ids = [r["run_accession"] for r in ctrl_runs]
        if len(case_ids) < 2 or len(ctrl_ids) < 2:
            raise ValueError(
                f"Unpaired contrast '{contrast['name']}' in {bioproject} requires >= 2 runs per group "
                f"(found case={len(case_ids)}, control={len(ctrl_ids)})."
            )
        is_paired = False

    sample_ids = case_ids + ctrl_ids
    sub_counts = counts_df[sample_ids].copy()
    sub_tpm = tpm_df[sample_ids].copy()

    # Exact median-of-ratios size-factor normalization -> scalar-scaled CPM -> log2(CPM + prior_count)
    sf = compute_size_factors(sub_counts)
    norm_counts = sub_counts.div(sf, axis=1)
    mean_norm_lib = float(norm_counts.sum(axis=0).mean())
    if not math.isfinite(mean_norm_lib) or mean_norm_lib <= 0.0:
        mean_norm_lib = 1.0
    cpm = norm_counts / mean_norm_lib * 1.0e6
    log_expr = np.log2(cpm + prior_count)

    total_counts = sub_counts.sum(axis=1).to_numpy(dtype=float)
    tested_mask = total_counts >= min_total_counts

    y_case = log_expr[case_ids].to_numpy(dtype=float)
    y_ctrl = log_expr[ctrl_ids].to_numpy(dtype=float)
    mean_tpm_case = sub_tpm[case_ids].mean(axis=1).to_numpy(dtype=float)
    mean_tpm_ctrl = sub_tpm[ctrl_ids].mean(axis=1).to_numpy(dtype=float)
    mean_nc_case = norm_counts[case_ids].mean(axis=1).to_numpy(dtype=float)
    mean_nc_ctrl = norm_counts[ctrl_ids].mean(axis=1).to_numpy(dtype=float)

    n_genes = len(sub_counts)
    log2fc = np.full(n_genes, np.nan, dtype=float)
    s2_raw = np.full(n_genes, np.nan, dtype=float)
    t_mod = np.full(n_genes, np.nan, dtype=float)
    p_mod = np.full(n_genes, np.nan, dtype=float)
    p_std = np.full(n_genes, np.nan, dtype=float)

    if is_paired:
        n_pairs = len(case_ids)
        diffs = y_case - y_ctrl
        log2fc = np.mean(diffs, axis=1)
        df_resid = float(n_pairs - 1)
        s2_raw = np.var(diffs, axis=1, ddof=1)
        scale_v = 1.0 / n_pairs
        stat_label = "moderated_paired_t_test"
    else:
        n1, n2 = len(case_ids), len(ctrl_ids)
        log2fc = np.mean(y_case, axis=1) - np.mean(y_ctrl, axis=1)
        df_resid = float(n1 + n2 - 2)
        v1 = np.var(y_case, axis=1, ddof=1)
        v2 = np.var(y_ctrl, axis=1, ddof=1)
        s2_raw = ((n1 - 1) * v1 + (n2 - 1) * v2) / df_resid
        scale_v = (1.0 / n1) + (1.0 / n2)
        stat_label = "moderated_unpaired_t_test"

    tested_vars = s2_raw[tested_mask & np.isfinite(s2_raw)]
    positive_vars = tested_vars[tested_vars > 0.0]
    s0_sq = float(np.median(positive_vars)) if len(positive_vars) > 0 else 1.0e-4
    s0_sq = max(s0_sq, 1.0e-6)
    d0 = max(float(prior_df), 0.0)
    df_mod = df_resid + d0

    for i in range(n_genes):
        if not tested_mask[i]:
            continue
        var_i = float(s2_raw[i])
        mod_var = (d0 * s0_sq + df_resid * var_i) / df_mod if df_mod > 0.0 else var_i
        se_mod = math.sqrt(max(mod_var * scale_v, 1.0e-15))
        t_val = float(log2fc[i]) / se_mod
        t_mod[i] = t_val
        p_mod[i] = student_t_two_sided_pvalue(t_val, df_mod)

        if var_i > 0.0:
            se_std = math.sqrt(var_i * scale_v)
            p_std[i] = student_t_two_sided_pvalue(float(log2fc[i]) / se_std, df_resid)
        else:
            p_std[i] = 1.0 if abs(float(log2fc[i])) < 1.0e-12 else 0.0

    padj = benjamini_hochberg(p_mod)
    de_tested = tested_mask & np.isfinite(padj)

    status = []
    for i in range(n_genes):
        if not de_tested[i]:
            status.append("Low_Count")
        elif padj[i] <= fdr_threshold and log2fc[i] >= lfc_threshold:
            status.append("Up")
        elif padj[i] <= fdr_threshold and log2fc[i] <= -lfc_threshold:
            status.append("Down")
        else:
            status.append("Not_Sig")

    return pd.DataFrame(
        {
            "Gene_ID": sub_counts.index.astype(str),
            "BioProject": bioproject,
            "Contrast": contrast["name"],
            "Case_Condition": contrast["case_condition"],
            "Control_Condition": contrast["control_condition"],
            "Statistical_Test": stat_label,
            "Paired": is_paired,
            "Host_Confounding_Flag": bool(contrast.get("host_confounding_flag", False)),
            "N_Case": len(case_ids),
            "N_Control": len(ctrl_ids),
            "Mean_TPM_Case": mean_tpm_case,
            "Mean_TPM_Control": mean_tpm_ctrl,
            "Mean_NormCount_Case": mean_nc_case,
            "Mean_NormCount_Control": mean_nc_ctrl,
            "log2FC": log2fc,
            "t_stat": t_mod,
            "df": df_mod,
            "PValue": p_mod,
            "Standard_PValue": p_std,
            "padj": padj,
            "DE_Tested": de_tested,
            "DE_Status": status,
        }
    )


def _rscript_has_deseq2(rscript_bin: str) -> bool:
    """Return True iff ``rscript_bin`` can load the DESeq2 R namespace."""
    try:
        proc = subprocess.run(
            [rscript_bin, "-e", 'cat(requireNamespace("DESeq2", quietly=TRUE))'],
            capture_output=True,
            text=True,
            timeout=30,
            check=False,
        )
    except (OSError, subprocess.SubprocessError):
        return False
    return proc.returncode == 0 and proc.stdout.strip().upper().endswith("TRUE")


def _candidate_rscript_paths() -> list[str]:
    """Return candidate Rscript paths in strict auto-detection priority order."""
    candidates: list[str] = []
    env_bin = os.environ.get("RSCRIPT_BIN")
    if env_bin and Path(env_bin).is_file():
        candidates.append(env_bin)
    in_path = shutil.which("Rscript")
    if in_path:
        candidates.append(in_path)
    for cand in (
        Path.home() / "anaconda3/envs/rnaseq-r/bin/Rscript",
        Path.home() / "anaconda3/envs/adhesome-quant/bin/Rscript",
        Path.home() / "miniconda3/envs/rnaseq-r/bin/Rscript",
        Path.home() / "miniconda3/envs/adhesome-quant/bin/Rscript",
    ):
        if cand.is_file():
            candidates.append(str(cand))

    deduped: list[str] = []
    seen: set[str] = set()
    for c in candidates:
        resolved = str(Path(c).resolve())
        if resolved not in seen:
            seen.add(resolved)
            deduped.append(c)
    return deduped


def resolve_rscript_binary(require_deseq2: bool = True) -> str | None:
    """Locate Rscript (preferring an executable where DESeq2 is installed)."""
    candidates = _candidate_rscript_paths()
    if not candidates:
        return None
    if not require_deseq2:
        return candidates[0]
    for cand in candidates:
        if _rscript_has_deseq2(cand):
            return cand
    return None


def _default_efflen_df(counts_df: pd.DataFrame) -> pd.DataFrame:
    """Construct default EffectiveLength=1000.0 DataFrame matching ``counts_df``."""
    return pd.DataFrame(
        1000.0,
        index=counts_df.index,
        columns=counts_df.columns,
        dtype=float,
    )


def _assemble_deseq2_result_table(
    counts_df: pd.DataFrame,
    tpm_df: pd.DataFrame,
    norm_counts_df: pd.DataFrame,
    res_df: pd.DataFrame,
    case_ids: list[str],
    ctrl_ids: list[str],
    bioproject: str,
    contrast: dict[str, Any],
    stat_label: str,
    is_paired: bool,
    df_resid: float,
    lfc_threshold: float,
    fdr_threshold: float,
) -> pd.DataFrame:
    """Merge DESeq2 results with expression summaries and set ``DE_Tested = padj.notna()``."""
    gene_ids = counts_df.index.astype(str)
    sub_tpm = tpm_df[case_ids + ctrl_ids]

    nc_aligned = norm_counts_df.reindex(counts_df.index).fillna(0.0)
    base = pd.DataFrame(
        {
            "Gene_ID": gene_ids,
            "BioProject": bioproject,
            "Contrast": contrast["name"],
            "Case_Condition": contrast["case_condition"],
            "Control_Condition": contrast["control_condition"],
            "Statistical_Test": stat_label,
            "Paired": is_paired,
            "Host_Confounding_Flag": bool(contrast.get("host_confounding_flag", False)),
            "N_Case": len(case_ids),
            "N_Control": len(ctrl_ids),
            "Mean_TPM_Case": sub_tpm[case_ids].mean(axis=1).to_numpy(dtype=float),
            "Mean_TPM_Control": sub_tpm[ctrl_ids].mean(axis=1).to_numpy(dtype=float),
            "Mean_NormCount_Case": nc_aligned[case_ids].mean(axis=1).to_numpy(dtype=float),
            "Mean_NormCount_Control": nc_aligned[ctrl_ids].mean(axis=1).to_numpy(dtype=float),
        }
    )
    res_renamed = res_df.rename(
        columns={"log2FoldChange": "log2FC", "stat": "t_stat", "pvalue": "PValue"}
    )[["Gene_ID", "log2FC", "t_stat", "PValue", "padj"]].copy()
    res_renamed["Gene_ID"] = res_renamed["Gene_ID"].astype(str)

    merged = base.merge(res_renamed, on="Gene_ID", how="left")
    merged["df"] = float(df_resid)
    merged["Standard_PValue"] = merged["PValue"]
    # Strictly exclude DESeq2 independent-filtering / Cook's-outlier NA padj genes from tested denominator
    merged["DE_Tested"] = merged["padj"].notna()

    def _classify(row: pd.Series) -> str:
        if not bool(row["DE_Tested"]):
            if pd.notna(row["PValue"]):
                return "Filtered_NA"
            return "Low_Count"
        if row["padj"] <= fdr_threshold and row["log2FC"] >= lfc_threshold:
            return "Up"
        if row["padj"] <= fdr_threshold and row["log2FC"] <= -lfc_threshold:
            return "Down"
        return "Not_Sig"

    merged["DE_Status"] = merged.apply(_classify, axis=1)
    return merged


def _build_deseq2_fit_r_block(counts_var: str, efflen_csv: Path) -> str:
    """Use the same normalization, fit and provenance record for both R wrappers."""
    return f"""efflen_df <- read.csv("{efflen_csv}", row.names=1, check.names=FALSE)
effLen <- as.matrix(efflen_df[rownames({counts_var}), colnames({counts_var}), drop=FALSE])
effLen[is.na(effLen) | effLen <= 0] <- 1.0
normMat <- effLen / exp(rowMeans(log(effLen)))
normCts <- {counts_var} / normMat
size_factor_method <- "default"
effLib <- tryCatch(
  DESeq2::estimateSizeFactorsForMatrix(normCts),
  error = function(e) {{
    size_factor_method <<- "poscounts_fallback"
    DESeq2::estimateSizeFactorsForMatrix(normCts, type="poscounts")
  }}
)
normFactors <- sweep(normMat, 2, effLib, "*")
normFactors <- normFactors / exp(rowMeans(log(normFactors)))
DESeq2::normalizationFactors(dds) <- normFactors
dispersion_fit <- "standard"
dds <- tryCatch(
  DESeq2::DESeq(dds, quiet=TRUE),
  error = function(e) {{
    dispersion_fit <<- "gene_wise_fallback"
    dds2 <- DESeq2::estimateDispersionsGeneEst(dds)
    DESeq2::dispersions(dds2) <- S4Vectors::mcols(dds2)$dispGeneEst
    DESeq2::nbinomWaldTest(dds2, quiet=TRUE)
  }}
)
writeLines(c(size_factor_method, dispersion_fit), fit_record)
"""


def _read_deseq2_fit(path: Path) -> dict[str, str]:
    """Require an explicit R record, including when the count filter leaves no genes."""
    fields = path.read_text(encoding="utf-8").splitlines()
    if fields == ["not_fitted_no_genes"]:
        return {"size_factor_method": fields[0], "dispersion_fit": fields[0]}
    if (
        len(fields) != 2
        or fields[0] not in {"default", "poscounts_fallback"}
        or fields[1] not in {"standard", "gene_wise_fallback"}
    ):
        raise ValueError(f"Invalid DESeq2 fit record: {fields!r}")
    return {"size_factor_method": fields[0], "dispersion_fit": fields[1]}


def run_within_study_de_deseq2(
    counts_df: pd.DataFrame,
    tpm_df: pd.DataFrame,
    case_runs: list[dict[str, Any]],
    ctrl_runs: list[dict[str, Any]],
    bioproject: str,
    study_meta: dict[str, Any],
    contrast: dict[str, Any],
    efflen_df: pd.DataFrame | None = None,
    min_total_counts: float = 10.0,
    lfc_threshold: float = 1.0,
    fdr_threshold: float = 0.05,
    rscript_bin: str | None = None,
) -> pd.DataFrame:
    """Run single-contrast within-study DESeq2 (e.g., paired ``~ pair_id + condition``) with EffectiveLength offsets."""
    validate_within_study_runs(case_runs, ctrl_runs, bioproject, study_meta)
    rscript = rscript_bin or resolve_rscript_binary(require_deseq2=True)
    if rscript is None:
        raise RuntimeError(
            "DESeq2 requested but no Rscript with DESeq2 was found "
            "(checked RSCRIPT_BIN, PATH, ~/anaconda3/envs/rnaseq-r/bin/Rscript, "
            "and ~/anaconda3/envs/adhesome-quant/bin/Rscript)."
        )

    paired_requested = bool(contrast.get("paired", False))
    pair_col = contrast.get("pair_column") or "sample_pair_id"
    if paired_requested:
        shared_pairs, matched_case, matched_ctrl = match_paired_runs(
            case_runs, ctrl_runs, bioproject, contrast
        )
        sel_runs = matched_case + matched_ctrl
        case_ids = [r["run_accession"] for r in matched_case]
        ctrl_ids = [r["run_accession"] for r in matched_ctrl]
        is_paired = True
        df_resid = float(len(shared_pairs) - 1)
    else:
        sel_runs = list(case_runs) + list(ctrl_runs)
        case_ids = [r["run_accession"] for r in case_runs]
        ctrl_ids = [r["run_accession"] for r in ctrl_runs]
        if len(case_ids) < 2 or len(ctrl_ids) < 2:
            raise ValueError(
                f"Unpaired DESeq2 contrast '{contrast['name']}' in {bioproject} requires >= 2 runs per group."
            )
        is_paired = False
        df_resid = float(len(case_ids) + len(ctrl_ids) - 2)

    sample_ids = case_ids + ctrl_ids
    sub_counts = counts_df[sample_ids].round().astype(int)
    eff_source = efflen_df if efflen_df is not None else _default_efflen_df(counts_df)
    sub_efflen = eff_source.reindex(index=counts_df.index, columns=sample_ids).fillna(1000.0)

    with tempfile.TemporaryDirectory(prefix="tsolium_deseq2_") as tmp:
        tmp_dir = Path(tmp)
        counts_csv = tmp_dir / "counts.csv"
        efflen_csv = tmp_dir / "efflen.csv"
        coldata_csv = tmp_dir / "coldata.csv"
        out_csv = tmp_dir / "deseq2_out.csv"
        norm_csv = tmp_dir / "deseq2_norm_counts.csv"
        r_file = tmp_dir / "run_deseq2.R"

        sub_counts.to_csv(counts_csv)
        sub_efflen.to_csv(efflen_csv)

        col_rows = []
        for r in sel_runs:
            col_rows.append(
                {
                    "sample": r["run_accession"],
                    "condition": "case" if r["condition"] == contrast["case_condition"] else "control",
                    "pair_id": r.get(pair_col) or "unpaired",
                }
            )
        pd.DataFrame(col_rows).set_index("sample").loc[sample_ids].to_csv(coldata_csv)

        design_formula = "~ pair_id + condition" if is_paired else "~ condition"
        fit_record = tmp_dir / "deseq2_fit.txt"
        r_file.write_text(
            f"""suppressPackageStartupMessages(library(DESeq2))
fit_record <- "{fit_record}"
counts_raw <- as.matrix(read.csv("{counts_csv}", row.names=1, check.names=FALSE))
coldata <- read.csv("{coldata_csv}", row.names=1, check.names=FALSE)
coldata$condition <- factor(coldata$condition, levels=c("control", "case"))
if ("pair_id" %in% colnames(coldata)) coldata$pair_id <- factor(coldata$pair_id)
keep <- rowSums(counts_raw) >= {int(round(min_total_counts))}
if (sum(keep) == 0) {{
  writeLines("not_fitted_no_genes", fit_record)
  empty_res <- data.frame(Gene_ID=character(0), log2FoldChange=numeric(0), stat=numeric(0), pvalue=numeric(0), padj=numeric(0))
  write.csv(empty_res, "{out_csv}", row.names=FALSE)
  empty_nc <- as.data.frame(counts_raw[0, , drop=FALSE])
  empty_nc$Gene_ID <- character(0)
  write.csv(empty_nc, "{norm_csv}", row.names=FALSE)
  quit(save="no", status=0)
}}
counts_mat <- counts_raw[keep, , drop=FALSE]
dds <- DESeq2::DESeqDataSetFromMatrix(countData=counts_mat, colData=coldata, design={design_formula})
{_build_deseq2_fit_r_block("counts_mat", efflen_csv)}
res <- as.data.frame(DESeq2::results(dds, contrast=c("condition", "case", "control"), alpha={float(fdr_threshold)}))
res$Gene_ID <- rownames(res)
write.csv(res, "{out_csv}", row.names=FALSE)
nc <- as.data.frame(DESeq2::counts(dds, normalized=TRUE))
nc$Gene_ID <- rownames(nc)
write.csv(nc, "{norm_csv}", row.names=FALSE)
""",
            encoding="utf-8",
        )
        proc = subprocess.run([rscript, str(r_file)], capture_output=True, text=True, check=False)
        if proc.returncode != 0:
            raise RuntimeError(f"DESeq2 Rscript failed (exit {proc.returncode}):\n{proc.stderr}")
        res_df = pd.read_csv(out_csv)
        norm_df = pd.read_csv(norm_csv).set_index("Gene_ID")
        fit_info = _read_deseq2_fit(fit_record)

    result = _assemble_deseq2_result_table(
        counts_df=counts_df,
        tpm_df=tpm_df,
        norm_counts_df=norm_df,
        res_df=res_df,
        case_ids=case_ids,
        ctrl_ids=ctrl_ids,
        bioproject=bioproject,
        contrast=contrast,
        stat_label="DESeq2_paired" if is_paired else "DESeq2_unpaired",
        is_paired=is_paired,
        df_resid=df_resid,
        lfc_threshold=lfc_threshold,
        fdr_threshold=fdr_threshold,
    )
    result.attrs["deseq2_fit"] = fit_info
    return result


def run_within_study_de_deseq2_study_model(
    counts_df: pd.DataFrame,
    tpm_df: pd.DataFrame,
    proj_runs: list[dict[str, Any]],
    bioproject: str,
    study_meta: dict[str, Any],
    contrasts: list[dict[str, Any]],
    efflen_df: pd.DataFrame | None = None,
    min_total_counts: float = 10.0,
    lfc_threshold: float = 1.0,
    fdr_threshold: float = 0.05,
    rscript_bin: str | None = None,
) -> tuple[dict[str, pd.DataFrame], dict[str, Any]]:
    """Fit a single shared-dispersion DESeq2 model (``~ condition``) across independent unpaired runs of a study.

    Applies exact Soneson/Love ``EffectiveLength`` normalization factors once across
    the independent runs participating in unpaired contrasts of ``bioproject`` (e.g.
    all 21 runs / 7 conditions -> 14 residual df in ``PRJNA1218421``, or the 6
    independent wall runs / 2 conditions -> 4 residual df in ``PRJNA1108604``) and
    extracts every prespecified unpaired contrast via
    ``DESeq2::results(dds, contrast = c("condition", case, ctrl), alpha = fdr_threshold)``.
    """
    validate_within_study_runs(proj_runs, [], bioproject, study_meta)

    pair_id_runs: dict[str, list[str]] = {}
    for r in proj_runs:
        pid = r.get("sample_pair_id")
        if pid is None or (isinstance(pid, float) and math.isnan(pid)):
            continue
        pid_str = str(pid).strip()
        if not pid_str:
            continue
        pair_id_runs.setdefault(pid_str, []).append(str(r.get("run_accession", "")))
    repeated_pairs = {pid: runs for pid, runs in pair_id_runs.items() if len(runs) > 1}
    if repeated_pairs:
        details = ", ".join(f"{pid} ({runs})" for pid, runs in sorted(repeated_pairs.items()))
        raise ValueError(
            f"Refusing to fit unpaired shared-dispersion DESeq2 model (~ condition) for {bioproject}: "
            f"repeated sample_pair_id values detected across included runs ({details}), "
            f"violating observation independence for dispersion estimation."
        )

    rscript = rscript_bin or resolve_rscript_binary(require_deseq2=True)
    if rscript is None:
        raise RuntimeError("DESeq2 requested but no Rscript with DESeq2 was found.")

    sample_ids = [r["run_accession"] for r in proj_runs]
    conditions = sorted({str(r["condition"]) for r in proj_runs})
    if len(conditions) < 2:
        raise ValueError(f"Shared-dispersion DESeq2 model for {bioproject} requires >= 2 conditions.")

    df_resid = float(len(sample_ids) - len(conditions))
    sub_counts = counts_df[sample_ids].round().astype(int)
    eff_source = efflen_df if efflen_df is not None else _default_efflen_df(counts_df)
    sub_efflen = eff_source.reindex(index=counts_df.index, columns=sample_ids).fillna(1000.0)

    with tempfile.TemporaryDirectory(prefix="tsolium_deseq2_study_") as tmp:
        tmp_dir = Path(tmp)
        counts_csv = tmp_dir / "counts.csv"
        efflen_csv = tmp_dir / "efflen.csv"
        coldata_csv = tmp_dir / "coldata.csv"
        norm_csv = tmp_dir / "deseq2_norm_counts.csv"
        r_file = tmp_dir / "run_deseq2_study.R"

        sub_counts.to_csv(counts_csv)
        sub_efflen.to_csv(efflen_csv)
        pd.DataFrame(
            [{"sample": r["run_accession"], "condition": str(r["condition"])} for r in proj_runs]
        ).set_index("sample").loc[sample_ids].to_csv(coldata_csv)

        contrast_r_blocks: list[str] = []
        contrast_out_paths: dict[str, Path] = {}
        for idx, contrast in enumerate(contrasts):
            c_name = contrast["name"]
            out_csv = tmp_dir / f"contrast_{idx}.csv"
            contrast_out_paths[c_name] = out_csv
            case_c = str(contrast["case_condition"]).replace('"', '\\"')
            ctrl_c = str(contrast["control_condition"]).replace('"', '\\"')
            contrast_r_blocks.append(
                f"""res_{idx} <- as.data.frame(DESeq2::results(dds, contrast=c("condition", "{case_c}", "{ctrl_c}"), alpha={float(fdr_threshold)}))
res_{idx}$Gene_ID <- rownames(res_{idx})
write.csv(res_{idx}, "{out_csv}", row.names=FALSE)
"""
            )

        empty_blocks = "\n".join(
            f'write.csv(empty_res, "{p}", row.names=FALSE)' for p in contrast_out_paths.values()
        )
        fit_record = tmp_dir / "deseq2_fit.txt"
        r_file.write_text(
            f"""suppressPackageStartupMessages(library(DESeq2))
fit_record <- "{fit_record}"
counts_raw <- as.matrix(read.csv("{counts_csv}", row.names=1, check.names=FALSE))
coldata <- read.csv("{coldata_csv}", row.names=1, check.names=FALSE)
coldata$condition <- factor(coldata$condition)
keep <- rowSums(counts_raw) >= {int(round(min_total_counts))}
if (sum(keep) == 0) {{
  writeLines("not_fitted_no_genes", fit_record)
  empty_res <- data.frame(Gene_ID=character(0), log2FoldChange=numeric(0), stat=numeric(0), pvalue=numeric(0), padj=numeric(0))
  {empty_blocks}
  empty_nc <- as.data.frame(counts_raw[0, , drop=FALSE])
  empty_nc$Gene_ID <- character(0)
  write.csv(empty_nc, "{norm_csv}", row.names=FALSE)
  quit(save="no", status=0)
}}
counts_mat <- counts_raw[keep, , drop=FALSE]
dds <- DESeq2::DESeqDataSetFromMatrix(countData=counts_mat, colData=coldata, design=~ condition)
{_build_deseq2_fit_r_block("counts_mat", efflen_csv)}
nc <- as.data.frame(DESeq2::counts(dds, normalized=TRUE))
nc$Gene_ID <- rownames(nc)
write.csv(nc, "{norm_csv}", row.names=FALSE)
{"".join(contrast_r_blocks)}
""",
            encoding="utf-8",
        )
        proc = subprocess.run([rscript, str(r_file)], capture_output=True, text=True, check=False)
        if proc.returncode != 0:
            raise RuntimeError(
                f"Shared-dispersion DESeq2 Rscript failed for {bioproject} (exit {proc.returncode}):\n{proc.stderr}"
            )
        norm_df = pd.read_csv(norm_csv).set_index("Gene_ID")
        fit_info = _read_deseq2_fit(fit_record)

        results_map: dict[str, pd.DataFrame] = {}
        for contrast in contrasts:
            c_name = contrast["name"]
            res_df = pd.read_csv(contrast_out_paths[c_name])
            case_ids = [r["run_accession"] for r in proj_runs if r["condition"] == contrast["case_condition"]]
            ctrl_ids = [r["run_accession"] for r in proj_runs if r["condition"] == contrast["control_condition"]]
            results_map[c_name] = _assemble_deseq2_result_table(
                counts_df=counts_df,
                tpm_df=tpm_df,
                norm_counts_df=norm_df,
                res_df=res_df,
                case_ids=case_ids,
                ctrl_ids=ctrl_ids,
                bioproject=bioproject,
                contrast=contrast,
                stat_label="DESeq2_shared_dispersion_unpaired",
                is_paired=False,
                df_resid=df_resid,
                lfc_threshold=lfc_threshold,
                fdr_threshold=fdr_threshold,
            )
            results_map[c_name].attrs["deseq2_fit"] = fit_info

    model_info = {
        "design": "~ condition",
        "deseq2_fit": fit_info,
        "n_runs_in_shared_model": len(sample_ids),
        "n_conditions_in_shared_model": len(conditions),
        "conditions": conditions,
        "residual_df": int(df_resid),
        "effective_length_normalization": "Soneson_Love_EffectiveLength_normFactors",
    }
    return results_map, model_info


# ---------------------------------------------------------------------------
# Pairing sensitivity analysis (small paired designs, e.g., PRJNA1108604 3x3)
# ---------------------------------------------------------------------------


def run_pairing_sensitivity(
    counts_df: pd.DataFrame,
    tpm_df: pd.DataFrame,
    case_runs: list[dict[str, Any]],
    ctrl_runs: list[dict[str, Any]],
    bioproject: str,
    study_meta: dict[str, Any],
    contrast: dict[str, Any],
    min_total_counts: float = 10.0,
    prior_df: float = 3.0,
    lfc_threshold: float = 1.0,
    fdr_threshold: float = 0.05,
    primary_de_df: pd.DataFrame | None = None,
) -> tuple[pd.DataFrame, dict[str, Any]]:
    """Run unpaired + all ``n_pairs!`` pairing permutations using the fast fixed Python engine."""
    shared_pairs, matched_case, matched_ctrl = match_paired_runs(
        case_runs, ctrl_runs, bioproject, contrast
    )
    n_pairs = len(shared_pairs)
    if n_pairs > 4:
        raise ValueError(f"Pairing sensitivity supports n_pairs <= 4 (got {n_pairs}).")

    pair_col = contrast.get("pair_column") or "sample_pair_id"

    # 1. Unpaired sensitivity contrast on the exact matched runs
    unpaired_contrast = dict(contrast)
    unpaired_contrast["paired"] = False
    unpaired_df = run_within_study_de_python(
        counts_df=counts_df,
        tpm_df=tpm_df,
        case_runs=matched_case,
        ctrl_runs=matched_ctrl,
        bioproject=bioproject,
        study_meta=study_meta,
        contrast=unpaired_contrast,
        min_total_counts=min_total_counts,
        prior_df=prior_df,
        lfc_threshold=lfc_threshold,
        fdr_threshold=fdr_threshold,
    )
    unpaired_de = set(unpaired_df.loc[unpaired_df["DE_Status"].isin(["Up", "Down"]), "Gene_ID"])
    unpaired_up = set(unpaired_df.loc[unpaired_df["DE_Status"] == "Up", "Gene_ID"])
    unpaired_down = set(unpaired_df.loc[unpaired_df["DE_Status"] == "Down", "Gene_ID"])

    # 2. All n_pairs! pairing permutations
    perm_records: list[dict[str, Any]] = []
    perm_de_sets: list[set[str]] = []
    perm_up_sets: list[set[str]] = []
    perm_down_sets: list[set[str]] = []
    nominal_de: set[str] = set()
    nominal_up: set[str] = set()
    nominal_down: set[str] = set()

    for perm_idx, perm in enumerate(itertools.permutations(range(n_pairs))):
        is_nominal = perm == tuple(range(n_pairs))
        syn_case: list[dict[str, Any]] = []
        syn_ctrl: list[dict[str, Any]] = []
        pair_labels: list[str] = []
        for k, ctrl_i in enumerate(perm):
            c_run = dict(matched_case[k])
            t_run = dict(matched_ctrl[ctrl_i])
            syn_pid = f"perm_pair_{k + 1}"
            c_run[pair_col] = syn_pid
            t_run[pair_col] = syn_pid
            syn_case.append(c_run)
            syn_ctrl.append(t_run)
            pair_labels.append(f"{c_run['run_accession']}:{t_run['run_accession']}")

        perm_df = run_within_study_de_python(
            counts_df=counts_df,
            tpm_df=tpm_df,
            case_runs=syn_case,
            ctrl_runs=syn_ctrl,
            bioproject=bioproject,
            study_meta=study_meta,
            contrast=contrast,
            min_total_counts=min_total_counts,
            prior_df=prior_df,
            lfc_threshold=lfc_threshold,
            fdr_threshold=fdr_threshold,
        )
        up_set = set(perm_df.loc[perm_df["DE_Status"] == "Up", "Gene_ID"])
        down_set = set(perm_df.loc[perm_df["DE_Status"] == "Down", "Gene_ID"])
        de_set = up_set | down_set

        perm_de_sets.append(de_set)
        perm_up_sets.append(up_set)
        perm_down_sets.append(down_set)
        if is_nominal:
            nominal_de = de_set
            nominal_up = up_set
            nominal_down = down_set

        perm_records.append(
            {
                "perm_idx": perm_idx,
                "is_nominal": is_nominal,
                "pairing_map": "|".join(pair_labels),
                "n_tested": int(perm_df["DE_Tested"].sum()),
                "up_set": up_set,
                "down_set": down_set,
                "de_set": de_set,
            }
        )

    robust_all_de = set.intersection(*perm_de_sets) if perm_de_sets else set()
    robust_all_up = set.intersection(*perm_up_sets) if perm_up_sets else set()
    robust_all_down = set.intersection(*perm_down_sets) if perm_down_sets else set()

    primary_de: set[str] | None = None
    if primary_de_df is not None:
        primary_de = set(primary_de_df.loc[primary_de_df["DE_Status"].isin(["Up", "Down"]), "Gene_ID"])

    perm_counts = [len(rec["de_set"]) for rec in perm_records]
    min_perm_de = min(perm_counts) if perm_counts else 0
    max_perm_de = max(perm_counts) if perm_counts else 0
    unpaired_overlap = len(nominal_de & unpaired_de)
    unpaired_jaccard = (
        unpaired_overlap / len(nominal_de | unpaired_de)
        if (nominal_de | unpaired_de)
        else 1.0
    )
    nominal_concordant = (
        (min_perm_de <= len(nominal_de) <= max_perm_de)
        and (
            (len(nominal_de) == 0 and len(unpaired_de) == 0)
            or (unpaired_jaccard >= 0.5)
        )
    )

    rows: list[dict[str, Any]] = []
    for rec in perm_records:
        de_set = rec["de_set"]
        overlap_nom = len(de_set & nominal_de)
        union_nom = len(de_set | nominal_de)
        jaccard_nom = overlap_nom / union_nom if union_nom > 0 else 1.0
        row: dict[str, Any] = {
            "BioProject": bioproject,
            "Contrast": contrast["name"],
            "Mode": "Nominal_Paired" if rec["is_nominal"] else "Permuted_Paired",
            "Permutation_Index": rec["perm_idx"],
            "Is_Nominal_Pairing": rec["is_nominal"],
            "Pairing_Map": rec["pairing_map"],
            "N_Tested": rec["n_tested"],
            "N_Up": len(rec["up_set"]),
            "N_Down": len(rec["down_set"]),
            "N_Total_DE": len(de_set),
            "Nominal_DE_Retained_Count": overlap_nom,
            "Jaccard_Vs_Nominal": round(jaccard_nom, 4),
            "Robust_DE_All_Pairings_Count": len(robust_all_de),
            "Robust_Up_All_Pairings_Count": len(robust_all_up),
            "Robust_Down_All_Pairings_Count": len(robust_all_down),
        }
        if primary_de is not None:
            row["Primary_Engine_DE_Overlap"] = len(de_set & primary_de)
        rows.append(row)

    # Append Unpaired sensitivity row
    unpaired_row: dict[str, Any] = {
        "BioProject": bioproject,
        "Contrast": contrast["name"],
        "Mode": "Unpaired_Sensitivity",
        "Permutation_Index": -1,
        "Is_Nominal_Pairing": False,
        "Pairing_Map": "unpaired",
        "N_Tested": int(unpaired_df["DE_Tested"].sum()),
        "N_Up": len(unpaired_up),
        "N_Down": len(unpaired_down),
        "N_Total_DE": len(unpaired_de),
        "Nominal_DE_Retained_Count": unpaired_overlap,
        "Jaccard_Vs_Nominal": round(unpaired_jaccard, 4),
        "Robust_DE_All_Pairings_Count": len(robust_all_de),
        "Robust_Up_All_Pairings_Count": len(robust_all_up),
        "Robust_Down_All_Pairings_Count": len(robust_all_down),
    }
    if primary_de is not None:
        unpaired_row["Primary_Engine_DE_Overlap"] = len(unpaired_de & primary_de)
    rows.append(unpaired_row)

    sens_df = pd.DataFrame(rows)
    summary = {
        "n_pairs": n_pairs,
        "n_permutations": len(perm_records),
        "nominal_paired_python_n_de": len(nominal_de),
        "unpaired_python_n_de": len(unpaired_de),
        "permuted_n_de_min": min_perm_de,
        "permuted_n_de_max": max_perm_de,
        "robust_de_across_all_pairings": len(robust_all_de),
        "nominal_vs_unpaired_overlap": unpaired_overlap,
        "nominal_vs_unpaired_jaccard": round(unpaired_jaccard, 4),
        "nominal_concordant_with_unpaired_and_permuted_bounds": bool(nominal_concordant),
        "note": (
            "Pairing sensitivity evaluated with fixed size-factor Python moderated t-test "
            "across unpaired model and all n_pairs! pairing permutations; confirm biological "
            "cyst pairing independently via expressed-SNP genotype concordance."
        ),
    }
    return sens_df, summary


# ---------------------------------------------------------------------------
# Descriptive summary (PRJNA733169) and adhesome Fisher enrichment
# ---------------------------------------------------------------------------


def build_descriptive_summary(
    tpm_df: pd.DataFrame,
    run_ids: list[str],
    bioproject: str,
    min_tpm: float,
) -> pd.DataFrame:
    """Build strictly descriptive expression presence & percentile rank table."""
    sub = tpm_df[run_ids]
    mean_tpm = sub.mean(axis=1)
    median_tpm = sub.median(axis=1)
    min_val = sub.min(axis=1)
    max_val = sub.max(axis=1)
    detected_runs = (sub >= min_tpm).sum(axis=1).astype(int)
    detected_any = mean_tpm >= min_tpm
    pct_rank = mean_tpm.rank(pct=True, method="average") * 100.0

    return pd.DataFrame(
        {
            "Gene_ID": sub.index.astype(str),
            "BioProject": bioproject,
            "N_Runs": len(run_ids),
            "Mean_TPM": mean_tpm.to_numpy(dtype=float),
            "Median_TPM": median_tpm.to_numpy(dtype=float),
            "Min_TPM": min_val.to_numpy(dtype=float),
            "Max_TPM": max_val.to_numpy(dtype=float),
            "Detected_Runs": detected_runs.to_numpy(dtype=int),
            "Detected_Ge_MinTPM": detected_any.to_numpy(dtype=bool),
            "Expression_Percentile_Rank": pct_rank.to_numpy(dtype=float),
            "Analysis_Note": (
                "Descriptive presence/rank summary only (single-condition study); "
                "no differential expression testing performed."
            ),
        }
    ).sort_values("Mean_TPM", ascending=False, kind="mergesort").reset_index(drop=True)


def _parse_multi_values(raw: Any) -> list[str]:
    if raw is None or (isinstance(raw, float) and math.isnan(raw)):
        return []
    text = str(raw).strip()
    if not text or text.lower() in {"nan", "none", "na", "unassigned"}:
        return []
    parts = [p.strip() for p in re.split(r"[;|,]", text) if p.strip()]
    return list(dict.fromkeys(parts))


def compute_adhesome_enrichment(
    de_df: pd.DataFrame,
    catalog_df: pd.DataFrame,
    bioproject: str,
    contrast_name: str,
    host_confounding_flag: bool,
    lfc_threshold: float,
    fdr_threshold: float,
) -> pd.DataFrame:
    """Run exact Fisher's exact enrichment tests for non-degenerate curated adhesome foregrounds,
    ``Evidence_Tier``, adhesin families, and topology classes against the complementary tested proteome.

    ``Non_Adhesin`` genes are NEVER included in overall adhesome foregrounds, and any
    degenerate contingency table (zero-member, zero-nonmember, or zero-DE marginal) is
    explicitly flagged with ``Degenerate_Table = True`` and ``Odds_Ratio = NaN``.
    """
    tested = de_df[de_df["DE_Tested"]].copy()
    if tested.empty:
        return pd.DataFrame()

    tested_genes = set(tested["Gene_ID"].astype(str))
    up_genes = set(
        tested.loc[
            (tested["padj"].notna())
            & (tested["padj"] <= fdr_threshold)
            & (tested["log2FC"] >= lfc_threshold),
            "Gene_ID",
        ].astype(str)
    )
    down_genes = set(
        tested.loc[
            (tested["padj"].notna())
            & (tested["padj"] <= fdr_threshold)
            & (tested["log2FC"] <= -lfc_threshold),
            "Gene_ID",
        ].astype(str)
    )
    any_de_genes = up_genes | down_genes

    cat = catalog_df[catalog_df["Gene_ID"].isin(tested_genes)].copy()
    category_maps: list[tuple[str, dict[str, set[str]], bool]] = []

    # 1. Explicit non-degenerate curated adhesome foregrounds (NEVER include Non_Adhesin!)
    tier_map: dict[str, set[str]] = {}
    if "Evidence_Tier" in cat.columns:
        for gid, val in zip(cat["Gene_ID"], cat["Evidence_Tier"]):
            for tok in _parse_multi_values(val):
                tier_map.setdefault(tok, set()).add(str(gid))

    fam_col = None
    for cand in ("Legacy_Regex_Families", "Protein_Family", "Adhesin_Families", "Families"):
        if cand in cat.columns:
            fam_col = cand
            break
    fam_map: dict[str, set[str]] = {}
    legacy_homology_positive: set[str] = set()
    if fam_col is not None:
        for gid, val in zip(cat["Gene_ID"], cat[fam_col]):
            toks = _parse_multi_values(val)
            if toks:
                legacy_homology_positive.add(str(gid))
            for tok in toks:
                fam_map.setdefault(tok, set()).add(str(gid))

    curated_foregrounds: dict[str, set[str]] = {}
    if "Evidence_Tier" in cat.columns:
        tier1_genes = set(tier_map.get("Tier1_Surface_Secreted_Adhesin", set()))
        tier2_linker_genes = set(tier_map.get("Tier2_Intracellular_Adhesome_Linker", set()))
        curated_foregrounds["Curated_Surface_Adhesin_Tier1"] = tier1_genes
        curated_foregrounds["Curated_Adhesome_Tier1_Plus_Tier2_Linker"] = (
            tier1_genes | tier2_linker_genes
        )
    if fam_col is not None:
        curated_foregrounds["Legacy_Homology_Positive"] = legacy_homology_positive

    if curated_foregrounds:
        # keep_empty=True so explicit foregrounds are always reported (flagged Degenerate_Table if 0 members)
        category_maps.append(("Curated_Foreground", curated_foregrounds, True))

    if tier_map:
        category_maps.append(("Evidence_Tier", tier_map, False))

    if fam_map:
        category_maps.append(("Adhesin_Family", fam_map, False))

    if "Topology_Class" in cat.columns:
        topo_map: dict[str, set[str]] = {}
        for gid, val in zip(cat["Gene_ID"], cat["Topology_Class"]):
            for tok in _parse_multi_values(val):
                topo_map.setdefault(tok, set()).add(str(gid))
        if topo_map:
            category_maps.append(("Topology_Class", topo_map, False))

    rows: list[dict[str, Any]] = []
    n_bg = len(tested_genes)

    for direction, de_set in (("Up", up_genes), ("Down", down_genes), ("Any_DE", any_de_genes)):
        for cat_type, mapping, keep_empty in category_maps:
            for cat_val, members in sorted(mapping.items()):
                members_tested = members & tested_genes
                if not members_tested and not keep_empty:
                    continue
                a = len(members_tested & de_set)
                b = len(members_tested - de_set)
                c = len(de_set - members_tested)
                d = n_bg - a - b - c
                cat_total = a + b
                nonmember_total = c + d
                degenerate = bool(
                    cat_total == 0 or nonmember_total == 0 or (a + c) == 0 or (b + d) == 0
                )
                odds_ratio, p_gt, _, p_two = fisher_exact_2x2(a, b, c, d)
                rows.append(
                    {
                        "BioProject": bioproject,
                        "Contrast": contrast_name,
                        "Host_Confounding_Flag": host_confounding_flag,
                        "Category_Type": cat_type,
                        "Category_Value": cat_val,
                        "Direction": direction,
                        "In_Category_And_DE": a,
                        "In_Category_Not_DE": b,
                        "Not_Category_And_DE": c,
                        "Not_Category_Not_DE": d,
                        "Category_Total_Tested": cat_total,
                        "Background_Total_Tested": n_bg,
                        "DE_Rate_Category": a / cat_total if cat_total > 0 else float("nan"),
                        "DE_Rate_Background": len(de_set) / n_bg if n_bg > 0 else float("nan"),
                        "Degenerate_Table": degenerate,
                        "Odds_Ratio": odds_ratio,
                        "Fisher_P_Greater": p_gt,
                        "Fisher_P_TwoSided": p_two,
                    }
                )

    if not rows:
        return pd.DataFrame()

    out_df = pd.DataFrame(rows)
    out_df["BH_FDR_Greater"] = np.nan
    out_df["BH_FDR_TwoSided"] = np.nan
    for (_, _), idx in out_df.groupby(["Category_Type", "Direction"]).groups.items():
        out_df.loc[idx, "BH_FDR_Greater"] = benjamini_hochberg(
            out_df.loc[idx, "Fisher_P_Greater"].to_numpy(dtype=float)
        )
        out_df.loc[idx, "BH_FDR_TwoSided"] = benjamini_hochberg(
            out_df.loc[idx, "Fisher_P_TwoSided"].to_numpy(dtype=float)
        )
    return out_df


# ---------------------------------------------------------------------------
# End-to-end pipeline driver & CLI
# ---------------------------------------------------------------------------


def _resolve_de_engine(engine: str, use_deseq2: bool) -> tuple[str, str | None, str | None]:
    """Resolve requested DE engine to ``(active_engine, rscript_bin, fallback_warning)``."""
    requested = "deseq2" if use_deseq2 else str(engine).strip().lower()
    if requested not in {"auto", "deseq2", "python"}:
        raise ValueError(f"Unsupported --engine '{engine}'; choose from auto, deseq2, python.")

    if requested == "python":
        return "python", None, None

    rscript = resolve_rscript_binary(require_deseq2=True)
    if rscript is not None:
        return "deseq2", rscript, None

    msg = (
        "R/DESeq2 was not found in RSCRIPT_BIN, PATH, "
        "~/anaconda3/envs/rnaseq-r/bin/Rscript, or ~/anaconda3/envs/adhesome-quant/bin/Rscript."
    )
    if requested == "deseq2":
        raise RuntimeError(f"--engine deseq2 (or --use-deseq2) requested, but {msg}")

    warn_msg = f"Falling back to pure-Python size-factor moderated t-test because {msg}"
    warnings.warn(warn_msg, UserWarning, stacklevel=2)
    return "python", None, warn_msg


def run_rnaseq_analysis(
    salmon_dir: Path,
    manifest_path: Path,
    output_dir: Path,
    gene_catalog_path: Path | None = None,
    tx2gene_path: Path | None = None,
    min_mapping_rate: float = 30.0,
    exclude_failed_qc: bool = True,
    min_tpm: float = 1.0,
    min_total_counts: float = 10.0,
    lfc_threshold: float = 1.0,
    fdr_threshold: float = 0.05,
    prior_df: float = 3.0,
    engine: str = "auto",
    use_deseq2: bool = False,
    projects_filter: set[str] | None = None,
) -> dict[str, Any]:
    """Execute Phase B4 fail-closed QC, matrix assembly, within-study DE, and enrichment."""
    manifest = load_manifest(manifest_path)
    tx2gene = load_tx2gene(tx2gene_path)
    catalog_df: pd.DataFrame | None = None
    catalog_id_col: str | None = None
    if gene_catalog_path is not None:
        catalog_df, catalog_id_col = load_gene_catalog(gene_catalog_path)

    active_engine, rscript_bin, engine_fallback_warning = _resolve_de_engine(engine, use_deseq2)

    output_dir.mkdir(parents=True, exist_ok=True)

    qc_rows: list[dict[str, Any]] = []
    tpm_series_map: dict[str, pd.Series] = {}
    cnt_series_map: dict[str, pd.Series] = {}
    efflen_series_map: dict[str, pd.Series] = {}
    available_runs: dict[str, dict[str, Any]] = {}

    for run in manifest["runs"]:
        bioproject = run["bioproject"]
        if projects_filter is not None and bioproject not in projects_filter:
            continue
        srr = run["run_accession"]
        run_dir = locate_salmon_run_dir(salmon_dir, srr)
        if run_dir is None:
            qc_rows.append(
                {
                    "Run_Accession": srr,
                    "BioProject": bioproject,
                    "Sample_Accession": run.get("sample_accession", ""),
                    "Sample_Alias": run.get("sample_alias", ""),
                    "Sample_Title": run.get("sample_title", ""),
                    "Condition": run.get("condition", ""),
                    "Sample_Pair_ID": run.get("sample_pair_id") or "",
                    "Host_Species": run.get("host_species", ""),
                    "Host_Confounding_Flag": bool(run.get("host_confounding_flag", False)),
                    "Analysis_Role": run.get("analysis_role", ""),
                    "Run_Status": "Missing",
                    "Num_Processed": np.nan,
                    "Num_Mapped": np.nan,
                    "Percent_Mapped": np.nan,
                    "Library_Type": "",
                    "QC_Pass": False,
                    "Included_In_Analysis": False,
                    "QC_Note": "Salmon quant.sf missing under --salmon-dir; fail-closed QC_Pass=False",
                }
            )
            continue

        meta = read_salmon_meta_info(run_dir)
        num_processed = meta.get("num_processed")
        num_mapped = meta.get("num_mapped")
        pct_mapped = meta.get("percent_mapped")
        if pct_mapped is None and num_processed and num_mapped is not None:
            pct_mapped = 100.0 * float(num_mapped) / float(num_processed)
        lib_types = meta.get("library_types", [])
        lib_type_str = ";".join(lib_types) if isinstance(lib_types, list) else str(lib_types)

        if pct_mapped is not None and math.isfinite(float(pct_mapped)):
            pct_mapped_f = float(pct_mapped)
            qc_pass = pct_mapped_f >= min_mapping_rate
            qc_note = (
                "Pass"
                if qc_pass
                else f"Low mapping rate ({pct_mapped_f:.2f}% < {min_mapping_rate:.1f}%); possible host RNA contamination"
            )
        else:
            pct_mapped_f = float("nan")
            qc_pass = False
            qc_note = "aux_info/meta_info.json absent or lacks percent_mapped; fail-closed QC_Pass=False"

        included = qc_pass or (not exclude_failed_qc)
        qc_rows.append(
            {
                "Run_Accession": srr,
                "BioProject": bioproject,
                "Sample_Accession": run.get("sample_accession", ""),
                "Sample_Alias": run.get("sample_alias", ""),
                "Sample_Title": run.get("sample_title", ""),
                "Condition": run.get("condition", ""),
                "Sample_Pair_ID": run.get("sample_pair_id") or "",
                "Host_Species": run.get("host_species", ""),
                "Host_Confounding_Flag": bool(run.get("host_confounding_flag", False)),
                "Analysis_Role": run.get("analysis_role", ""),
                "Run_Status": "Found",
                "Num_Processed": num_processed if num_processed is not None else np.nan,
                "Num_Mapped": num_mapped if num_mapped is not None else np.nan,
                "Percent_Mapped": pct_mapped_f,
                "Library_Type": lib_type_str,
                "QC_Pass": qc_pass,
                "Included_In_Analysis": included,
                "QC_Note": qc_note,
            }
        )

        tpm_s, cnt_s, efflen_s = read_salmon_quant(run_dir, tx2gene)
        tpm_series_map[srr] = tpm_s
        cnt_series_map[srr] = cnt_s
        efflen_series_map[srr] = efflen_s
        if included:
            available_runs[srr] = run

    qc_df = pd.DataFrame(qc_rows)
    qc_path = output_dir / "rnaseq_qc_summary.csv"
    if not qc_df.empty:
        qc_df.to_csv(qc_path, index=False)

    if not tpm_series_map:
        raise FileNotFoundError(
            f"No Salmon quant.sf files matching manifest runs were found under: {salmon_dir}"
        )

    tpm_df = pd.DataFrame(tpm_series_map).fillna(0.0)
    tpm_df.index.name = "Gene_ID"
    counts_df = pd.DataFrame(cnt_series_map).fillna(0.0)
    counts_df.index.name = "Gene_ID"
    efflen_df = pd.DataFrame(efflen_series_map).fillna(1000.0)
    efflen_df.index.name = "Gene_ID"

    tpm_df.to_csv(output_dir / "expression_tpm_matrix.csv")
    counts_df.to_csv(output_dir / "expression_counts_matrix.csv")

    # Exact column names emitted by analysis/deconvolve_adhesome.py
    catalog_merge_cols: list[str] = []
    if catalog_df is not None:
        preferred = [
            "Evidence_Tier",
            "Legacy_Regex_Families",
            "Adhesion_Pfam_Class",
            "Domain_Architecture",
            "Pfam_Names",
            "Topology_Class",
            "Signal_Peptide",
            "TM_Helix_Count",
            "TM_Beta_Count",
            "Model_Completeness",
            # Backward-compatible fallback for custom catalogs
            "Protein_Family",
        ]
        catalog_merge_cols = ["Gene_ID"] + [c for c in preferred if c in catalog_df.columns]
        if len(catalog_merge_cols) == 1:
            catalog_merge_cols = list(catalog_df.columns)

    study_reports: dict[str, Any] = {}
    enrichment_frames: list[pd.DataFrame] = []

    for bioproject, study_meta in manifest["studies"].items():
        if projects_filter is not None and bioproject not in projects_filter:
            continue
        proj_runs = [r for r in available_runs.values() if r["bioproject"] == bioproject]
        if not proj_runs:
            continue

        role = study_meta.get("analysis_role", "within_study_de")
        study_entry: dict[str, Any] = {
            "bioproject": bioproject,
            "citation": study_meta.get("citation", ""),
            "analysis_role": role,
            "n_runs_included": len(proj_runs),
            "Study_Design_Note": study_meta.get("study_design_note", ""),
            "Confounding_Warning": study_meta.get("confounding_note", ""),
            "outputs": [],
        }

        if role == "descriptive_only":
            run_ids = [r["run_accession"] for r in proj_runs]
            desc_df = build_descriptive_summary(tpm_df, run_ids, bioproject, min_tpm=min_tpm)
            if catalog_df is not None:
                desc_df = desc_df.merge(
                    catalog_df[catalog_merge_cols], on="Gene_ID", how="left"
                )
            out_name = (
                "descriptive_PRJNA733169_egg.csv"
                if bioproject == "PRJNA733169"
                else f"descriptive_{bioproject}.csv"
            )
            desc_path = output_dir / out_name
            desc_df.to_csv(desc_path, index=False)
            study_entry["outputs"].append(
                {
                    "type": "descriptive_presence_rank",
                    "file": out_name,
                    "n_genes": int(len(desc_df)),
                    "n_detected_ge_min_tpm": int(desc_df["Detected_Ge_MinTPM"].sum()),
                }
            )
            study_reports[bioproject] = study_entry
            continue

        # Pre-fit a single shared-dispersion DESeq2 model (~ condition) strictly across
        # runs whose condition participates in eligible unpaired contrasts (excluding
        # paired-only conditions that share biological subjects/cysts).
        all_contrasts = list(study_meta.get("contrasts", []))
        eligible_unpaired_contrasts: list[dict[str, Any]] = []
        for contrast in all_contrasts:
            if bool(contrast.get("paired", False)):
                continue
            c_runs = [r for r in proj_runs if r["condition"] == contrast["case_condition"]]
            t_runs = [r for r in proj_runs if r["condition"] == contrast["control_condition"]]
            if len(c_runs) >= 2 and len(t_runs) >= 2:
                eligible_unpaired_contrasts.append(contrast)

        shared_deseq2_results: dict[str, pd.DataFrame] = {}
        if active_engine == "deseq2" and eligible_unpaired_contrasts:
            unpaired_conditions = {
                c["case_condition"] for c in eligible_unpaired_contrasts
            } | {
                c["control_condition"] for c in eligible_unpaired_contrasts
            }
            unpaired_model_runs = [
                r for r in proj_runs if r["condition"] in unpaired_conditions
            ]
            shared_deseq2_results, shared_model_info = run_within_study_de_deseq2_study_model(
                counts_df=counts_df,
                tpm_df=tpm_df,
                proj_runs=unpaired_model_runs,
                bioproject=bioproject,
                study_meta=study_meta,
                contrasts=eligible_unpaired_contrasts,
                efflen_df=efflen_df,
                min_total_counts=min_total_counts,
                lfc_threshold=lfc_threshold,
                fdr_threshold=fdr_threshold,
                rscript_bin=rscript_bin,
            )
            study_entry["shared_dispersion_deseq2_model"] = shared_model_info

        # Within-study differential expression contrasts
        contrasts_meta = []
        for contrast in all_contrasts:
            case_runs = [r for r in proj_runs if r["condition"] == contrast["case_condition"]]
            ctrl_runs = [r for r in proj_runs if r["condition"] == contrast["control_condition"]]
            if len(case_runs) < 2 or len(ctrl_runs) < 2:
                contrasts_meta.append(
                    {
                        "contrast": contrast["name"],
                        "status": "skipped_insufficient_replicates",
                        "n_case_available": len(case_runs),
                        "n_control_available": len(ctrl_runs),
                    }
                )
                continue

            is_paired_contrast = bool(contrast.get("paired", False))
            if active_engine == "deseq2":
                if not is_paired_contrast and contrast["name"] in shared_deseq2_results:
                    de_df = shared_deseq2_results[contrast["name"]]
                else:
                    de_df = run_within_study_de_deseq2(
                        counts_df=counts_df,
                        tpm_df=tpm_df,
                        case_runs=case_runs,
                        ctrl_runs=ctrl_runs,
                        bioproject=bioproject,
                        study_meta=study_meta,
                        contrast=contrast,
                        efflen_df=efflen_df,
                        min_total_counts=min_total_counts,
                        lfc_threshold=lfc_threshold,
                        fdr_threshold=fdr_threshold,
                        rscript_bin=rscript_bin,
                    )
            else:
                de_df = run_within_study_de_python(
                    counts_df=counts_df,
                    tpm_df=tpm_df,
                    case_runs=case_runs,
                    ctrl_runs=ctrl_runs,
                    bioproject=bioproject,
                    study_meta=study_meta,
                    contrast=contrast,
                    min_total_counts=min_total_counts,
                    prior_df=prior_df,
                    lfc_threshold=lfc_threshold,
                    fdr_threshold=fdr_threshold,
                )

            # Capture fit metadata before any catalog merge drops DataFrame attrs.
            fit_info = de_df.attrs["deseq2_fit"] if active_engine == "deseq2" else None

            # Pairing sensitivity analysis for small paired contrasts (n_pairs <= 4)
            pairing_sens_file: str | None = None
            pairing_sens_summary: dict[str, Any] | None = None
            if is_paired_contrast:
                shared_pairs, _, _ = match_paired_runs(case_runs, ctrl_runs, bioproject, contrast)
                if len(shared_pairs) <= 4:
                    sens_df, pairing_sens_summary = run_pairing_sensitivity(
                        counts_df=counts_df,
                        tpm_df=tpm_df,
                        case_runs=case_runs,
                        ctrl_runs=ctrl_runs,
                        bioproject=bioproject,
                        study_meta=study_meta,
                        contrast=contrast,
                        min_total_counts=min_total_counts,
                        prior_df=prior_df,
                        lfc_threshold=lfc_threshold,
                        fdr_threshold=fdr_threshold,
                        primary_de_df=de_df,
                    )
                    pairing_sens_file = f"pairing_sensitivity_{bioproject}_{contrast['name']}.csv"
                    sens_df.to_csv(output_dir / pairing_sens_file, index=False)

            if catalog_df is not None:
                enr_df = compute_adhesome_enrichment(
                    de_df=de_df,
                    catalog_df=catalog_df,
                    bioproject=bioproject,
                    contrast_name=contrast["name"],
                    host_confounding_flag=bool(contrast.get("host_confounding_flag", False)),
                    lfc_threshold=lfc_threshold,
                    fdr_threshold=fdr_threshold,
                )
                if not enr_df.empty:
                    enrichment_frames.append(enr_df)
                de_df = de_df.merge(catalog_df[catalog_merge_cols], on="Gene_ID", how="left")

            de_df = de_df.sort_values(
                by=["padj", "PValue", "Gene_ID"],
                ascending=[True, True, True],
                na_position="last",
                kind="mergesort",
            ).reset_index(drop=True)

            out_name = f"de_{bioproject}_{contrast['name']}.csv"
            de_df.to_csv(output_dir / out_name, index=False)
            contrast_entry: dict[str, Any] = {
                "contrast": contrast["name"],
                "role": contrast.get("role", ""),
                "status": "completed",
                "file": out_name,
                "statistical_test": str(de_df["Statistical_Test"].iloc[0]) if len(de_df) else "",
                "paired": bool(de_df["Paired"].iloc[0]) if len(de_df) else False,
                "host_confounding_flag": bool(contrast.get("host_confounding_flag", False)),
                "Study_Design_Note": contrast.get("design_note", ""),
                "Confounding_Warning": contrast.get("confounding_warning", ""),
                "n_tested": int(de_df["DE_Tested"].sum()),
                "n_up": int((de_df["DE_Status"] == "Up").sum()),
                "n_down": int((de_df["DE_Status"] == "Down").sum()),
            }
            if fit_info is not None:
                contrast_entry["deseq2_fit"] = fit_info
            if pairing_sens_file is not None and pairing_sens_summary is not None:
                contrast_entry["pairing_sensitivity_file"] = pairing_sens_file
                contrast_entry["pairing_sensitivity_summary"] = pairing_sens_summary
            contrasts_meta.append(contrast_entry)

        study_entry["outputs"] = contrasts_meta
        study_reports[bioproject] = study_entry

    enrichment_file: str | None = None
    if enrichment_frames:
        all_enr = pd.concat(enrichment_frames, ignore_index=True)
        enrichment_file = "adhesome_expression_enrichment.csv"
        all_enr.to_csv(output_dir / enrichment_file, index=False)

    found_mask = qc_df["Run_Status"] == "Found"
    missing_mask = qc_df["Run_Status"] == "Missing"

    analysis_manifest = {
        "phase": "B4_within_study_rnaseq_expression_atlas",
        "cross_study_de_performed": False,
        "within_study_only_enforced": True,
        "parameters": {
            "salmon_dir": str(salmon_dir),
            "manifest_path": str(manifest_path),
            "gene_catalog_path": str(gene_catalog_path) if gene_catalog_path else None,
            "gene_catalog_id_column": catalog_id_col,
            "tx2gene_path": str(tx2gene_path) if tx2gene_path else None,
            "min_mapping_rate_percent": min_mapping_rate,
            "exclude_failed_qc": exclude_failed_qc,
            "min_tpm": min_tpm,
            "min_total_counts": min_total_counts,
            "lfc_threshold": lfc_threshold,
            "fdr_threshold": fdr_threshold,
            "prior_df": prior_df,
            "engine_requested": "deseq2" if use_deseq2 else engine,
            "backend": "DESeq2" if active_engine == "deseq2" else "pure_python_moderated_t_test",
            "rscript_binary": rscript_bin,
            "engine_fallback_warning": engine_fallback_warning,
        },
        "qc_summary": {
            "total_manifest_runs": int(len(qc_df)),
            "total_runs_found": int(found_mask.sum()),
            "runs_missing": int(missing_mask.sum()),
            "missing_run_accessions": qc_df.loc[missing_mask, "Run_Accession"].tolist(),
            "runs_passed_qc": int(qc_df["QC_Pass"].sum()),
            "runs_failed_qc": int((~qc_df["QC_Pass"]).sum()),
            "failed_qc_run_accessions": qc_df.loc[~qc_df["QC_Pass"], "Run_Accession"].tolist(),
            "excluded_run_accessions": qc_df.loc[~qc_df["Included_In_Analysis"], "Run_Accession"].tolist(),
        },
        "outputs": {
            "qc_summary": "rnaseq_qc_summary.csv",
            "tpm_matrix": "expression_tpm_matrix.csv",
            "counts_matrix": "expression_counts_matrix.csv",
            "adhesome_enrichment": enrichment_file,
        },
        "studies": study_reports,
    }
    (output_dir / "rnaseq_analysis_manifest.json").write_text(
        json.dumps(analysis_manifest, indent=2, ensure_ascii=False) + "\n",
        encoding="utf-8",
    )
    return analysis_manifest


def build_arg_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "Phase B4: Independent within-study Taenia solium RNA-seq QC, "
            "differential expression (DESeq2 primary with EffectiveLength offsets; "
            "size-factor moderated t-test fallback), descriptive egg atlas, "
            "pairing sensitivity, and adhesome Fisher enrichment analysis."
        )
    )
    parser.add_argument(
        "--salmon-dir",
        type=Path,
        required=True,
        help=(
            "Directory containing <run_accession>/quant.sf (or quant/<run_accession>/quant.sf) "
            "and aux_info/meta_info.json files."
        ),
    )
    parser.add_argument(
        "--manifest",
        type=Path,
        default=Path("data/rnaseq_manifest.json"),
        help="Path to verified RNA-seq manifest JSON (default: data/rnaseq_manifest.json).",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        required=True,
        help="Directory where QC tables, matrices, DE tables, enrichment CSV, and manifest JSON are written.",
    )
    parser.add_argument(
        "--gene-catalog",
        type=Path,
        default=None,
        help=(
            "Optional adhesome gene catalog CSV/TSV (e.g. from analysis/deconvolve_adhesome.py) "
            "containing Gene_ID/Protein_ID, Evidence_Tier, Legacy_Regex_Families, and Topology_Class."
        ),
    )
    parser.add_argument(
        "--tx2gene",
        type=Path,
        default=None,
        help=(
            "Optional 2-column TSV/CSV mapping transcript_id to gene_id. "
            "When omitted, WBPS18 isoform suffixes (e.g. .1) are stripped automatically."
        ),
    )
    parser.add_argument(
        "--min-mapping-rate",
        type=float,
        default=30.0,
        help=(
            "Minimum Salmon mapping rate threshold in %% (default: 30.0%%). "
            "Runs below this threshold or missing aux_info/meta_info.json are flagged QC_Pass=False."
        ),
    )
    qc_group = parser.add_mutually_exclusive_group()
    qc_group.add_argument(
        "--include-failed-qc",
        action="store_true",
        help=(
            "Include runs failing --min-mapping-rate or missing aux_info/meta_info.json "
            "(overrides default fail-closed QC exclusion)."
        ),
    )
    qc_group.add_argument(
        "--exclude-failed-qc",
        action="store_true",
        help="Exclude runs failing QC (default fail-closed behavior; retained for CLI compatibility).",
    )
    parser.add_argument(
        "--min-tpm",
        type=float,
        default=1.0,
        help="Minimum TPM threshold for descriptive transcript detection (default: 1.0).",
    )
    parser.add_argument(
        "--min-total-counts",
        type=float,
        default=10.0,
        help="Minimum summed raw counts across samples to test a gene for DE (default: 10.0).",
    )
    parser.add_argument(
        "--lfc-threshold",
        type=float,
        default=1.0,
        help="Absolute log2FC cutoff for calling Up/Down DE genes and enrichment tests (default: 1.0).",
    )
    parser.add_argument(
        "--fdr-threshold",
        type=float,
        default=0.05,
        help="Benjamini-Hochberg adjusted p-value cutoff (and DESeq2 alpha) for DE calling (default: 0.05).",
    )
    parser.add_argument(
        "--prior-df",
        type=float,
        default=3.0,
        help="Prior degrees of freedom for Python empirical Bayes variance moderation (default: 3.0; 0 disables moderation).",
    )
    parser.add_argument(
        "--engine",
        choices=("auto", "deseq2", "python"),
        default="auto",
        help=(
            "Differential expression engine: 'auto' (default; uses R/DESeq2 with EffectiveLength "
            "normalization when available, falling back to Python moderated t-test with a warning), "
            "'deseq2' (require R/DESeq2), or 'python' (pure-Python moderated t-test)."
        ),
    )
    parser.add_argument(
        "--use-deseq2",
        action="store_true",
        help="Backward-compatible alias for --engine deseq2.",
    )
    parser.add_argument(
        "--projects",
        type=str,
        default=None,
        help="Optional comma-separated list of BioProjects to analyze (e.g. PRJNA1108604,PRJNA1218421).",
    )
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    parser = build_arg_parser()
    args = parser.parse_args(argv)
    projects_filter = (
        {p.strip() for p in args.projects.split(",") if p.strip()}
        if args.projects
        else None
    )
    summary = run_rnaseq_analysis(
        salmon_dir=args.salmon_dir,
        manifest_path=args.manifest,
        output_dir=args.output_dir,
        gene_catalog_path=args.gene_catalog,
        tx2gene_path=args.tx2gene,
        min_mapping_rate=args.min_mapping_rate,
        exclude_failed_qc=not args.include_failed_qc,
        min_tpm=args.min_tpm,
        min_total_counts=args.min_total_counts,
        lfc_threshold=args.lfc_threshold,
        fdr_threshold=args.fdr_threshold,
        prior_df=args.prior_df,
        engine=args.engine,
        use_deseq2=args.use_deseq2,
        projects_filter=projects_filter,
    )
    print(
        f"[analyze_rnaseq_expression] Found {summary['qc_summary']['total_runs_found']}/"
        f"{summary['qc_summary']['total_manifest_runs']} manifest runs "
        f"({summary['qc_summary']['runs_passed_qc']} passed QC; backend={summary['parameters']['backend']}) "
        f"across {len(summary['studies'])} BioProject(s) -> {args.output_dir}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
