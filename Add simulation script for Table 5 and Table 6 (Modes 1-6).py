"""
Two-stage difference vs. residual reliability pipeline for the composite face task
(Modes 1-6): trial-level scores, Guttman's lambda-2 component reliabilities, and
Monte Carlo estimates of difference-score vs. residual-score reliability.
"""
from collections import defaultdict
from datetime import datetime
import argparse
import csv
import math
import os
import numpy as np


NEEDED_R_PAIRS = [
    ('Mode1_CCF_dprime_FirstStage_Ali', 'CCF_ali_con_d', 'CCF_ali_inc_d'),
    ('Mode1_CCF_dprime_FirstStage_Mis', 'CCF_mis_con_d', 'CCF_mis_inc_d'),
    ('Mode1_CCF_dprime_SecondStage', 'CCF_ali_score_d', 'CCF_mis_score_d'),
    ('Mode2_CCF_rawRT_FirstStage_Ali', 'CCF_ali_con_rt', 'CCF_ali_inc_rt'),
    ('Mode2_CCF_rawRT_FirstStage_Mis', 'CCF_mis_con_rt', 'CCF_mis_inc_rt'),
    ('Mode2_CCF_rawRT_SecondStage', 'CCF_ali_HE_rt', 'CCF_mis_HE_rt'),
    ('Mode3_CCF_logRT_FirstStage_Ali', 'CCF_ali_con_logrt', 'CCF_ali_inc_logrt'),
    ('Mode3_CCF_logRT_FirstStage_Mis', 'CCF_mis_con_logrt', 'CCF_mis_inc_logrt'),
    ('Mode3_CCF_logRT_SecondStage', 'CCF_ali_HE_logrt', 'CCF_mis_HE_logrt'),
    ('Mode4_SCF_same_acc', 'SCF_ali_same_acc', 'SCF_mis_same_acc'),
    ('Mode5_SCF_same_rt', 'SCF_ali_same_rt', 'SCF_mis_same_rt'),
    ('Mode6_SCF_same_logRT', 'SCF_ali_same_logrt', 'SCF_mis_same_logrt'),
]

SCORE_COLS = [
    'CCF_ali_con_d', 'CCF_ali_inc_d', 'CCF_mis_con_d', 'CCF_mis_inc_d',
    'CCF_ali_con_rt', 'CCF_ali_inc_rt', 'CCF_mis_con_rt', 'CCF_mis_inc_rt',
    'CCF_ali_con_logrt', 'CCF_ali_inc_logrt', 'CCF_mis_con_logrt', 'CCF_mis_inc_logrt',
    'CCF_ali_score_d', 'CCF_mis_score_d',
    'CCF_ali_HE_rt', 'CCF_mis_HE_rt',
    'CCF_ali_HE_logrt', 'CCF_mis_HE_logrt',
    'SCF_ali_same_acc', 'SCF_mis_same_acc',
    'SCF_ali_same_rt', 'SCF_mis_same_rt',
    'SCF_ali_same_logrt', 'SCF_mis_same_logrt',
]


def norm_ppf(p: float) -> float:
    """Inverse standard normal CDF, Phi^{-1}(p) (Acklam's rational approximation)."""
    if not (0.0 < p < 1.0):
        raise ValueError(f"p must be in (0, 1), got {p}")
    a = [
        -3.969683028665376e+01,
        2.209460984245205e+02,
        -2.759285104469687e+02,
        1.383577518672690e+02,
        -3.066479806614716e+01,
        2.506628277459239e+00,
    ]
    b = [
        -5.447609879822406e+01,
        1.615858368580409e+02,
        -1.556989798598866e+02,
        6.680131188771972e+01,
        -1.328068155288572e+01,
    ]
    c = [
        -7.784894002430293e-03,
        -3.223964580411365e-01,
        -2.400758277161838e+00,
        -2.549732539343734e+00,
        4.374664141464968e+00,
        2.938163982698783e+00,
    ]
    d = [
        7.784695709041462e-03,
        3.224671290700398e-01,
        2.445134137142996e+00,
        3.754408661907416e+00,
    ]
    plow = 0.02425
    phigh = 1.0 - plow

    if p < plow:
        q = math.sqrt(-2.0 * math.log(p))
        return (((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5]) / (
            (((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1.0
        )
    if p > phigh:
        q = math.sqrt(-2.0 * math.log(1.0 - p))
        return -(((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5]) / (
            (((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1.0
        )
    q = p - 0.5
    r = q * q
    return (((((a[0] * r + a[1]) * r + a[2]) * r + a[3]) * r + a[4]) * r + a[5]) * q / (
        (((((b[0] * r + b[1]) * r + b[2]) * r + b[3]) * r + b[4]) * r + 1.0)
    )


def bisect_root(fn, low: float, high: float, tol: float = 1e-13, max_iter: int = 120) -> float:
    """Solve fn(x) = 0 for a monotone function on [low, high] by bisection."""
    f_low = fn(low)
    f_high = fn(high)
    if abs(f_low) == 0.0:
        return float(low)
    if abs(f_high) == 0.0:
        return float(high)
    if f_low * f_high > 0:
        raise ValueError(f"Root not bracketed on [{low}, {high}]: f(low)={f_low}, f(high)={f_high}")
    a, b = float(low), float(high)
    for _ in range(max_iter):
        mid = 0.5 * (a + b)
        f_mid = fn(mid)
        if abs(f_mid) < tol or 0.5 * (b - a) < tol:
            return float(mid)
        if f_low * f_mid <= 0:
            b = mid
            f_high = f_mid
        else:
            a = mid
            f_low = f_mid
    return float(0.5 * (a + b))


def unbiased_skewness(arr: np.ndarray) -> float:
    """Sample skewness; equivalent to scipy.stats.skew(..., bias=False)."""
    x = np.asarray(arr, dtype=float)
    n = len(x)
    if n < 3:
        return np.nan
    sd = np.std(x, ddof=1)
    if sd == 0:
        return np.nan
    z = (x - np.mean(x)) / sd
    return float((n / ((n - 1) * (n - 2))) * np.sum(z ** 3))


def unbiased_excess_kurtosis(arr: np.ndarray) -> float:
    """Sample excess kurtosis; equivalent to scipy.stats.kurtosis(..., bias=False)."""
    x = np.asarray(arr, dtype=float)
    n = len(x)
    if n < 4:
        return np.nan
    sd = np.std(x, ddof=1)
    if sd == 0:
        return np.nan
    m2 = np.mean((x - np.mean(x)) ** 2)
    m4 = np.mean((x - np.mean(x)) ** 4)
    g2 = (m4 / (m2 ** 2)) - 3.0
    return float(((n - 1) / ((n - 2) * (n - 3))) * ((n + 1) * g2 + 6.0))


def pearson_r_and_approx_p(x: np.ndarray, y: np.ndarray):
    """Pearson r and a two-tailed asymptotic p value (Fisher z normal approximation; avoids a scipy dependency)."""
    n = len(x)
    if n < 3:
        return np.nan, np.nan
    r_val = float(np.corrcoef(x, y)[0, 1])
    if not np.isfinite(r_val):
        return np.nan, np.nan
    r_clipped = float(np.clip(r_val, -0.999999999999, 0.999999999999))
    if abs(r_clipped) >= 1.0 - 1e-12 or n <= 3:
        return r_val, 0.0
    z_stat = math.sqrt(n - 3) * math.atanh(r_clipped)
    p_val = math.erfc(abs(z_stat) / math.sqrt(2.0))
    return r_val, float(np.clip(p_val, 0.0, 1.0))


def _parse_bool(val) -> bool:
    if isinstance(val, bool):
        return val
    return str(val).strip().lower() in ('true', '1', 't', 'yes')


def _parse_float(val) -> float:
    try:
        out = float(val)
        return out if np.isfinite(out) else np.nan
    except (TypeError, ValueError):
        return np.nan


def load_trials_csv(csv_path: str) -> list[dict]:
    """Read trial-level data with the standard-library csv module."""
    rows = []
    with open(csv_path, mode='r', encoding='utf-8-sig', newline='') as f:
        reader = csv.DictReader(f)
        for r in reader:
            rows.append({
                'Subject': r['Subject'],
                'Task': r['Task'],
                'Alignment': r['Alignment'],
                'Congruency': r['Congruency'],
                'SD': r['SD'],
                'StimGroup': r['StimGroup'],
                'Correct': _parse_bool(r['Correct']),
                'RT': _parse_float(r['RT']),
            })
    return rows


def calc_dprime_clip05(hit_correct: np.ndarray, fa_correct: np.ndarray) -> float:
    """Sensitivity d' with 0.5/N edge clipping of the hit and false-alarm rates."""
    n_h_tot, n_f_tot = len(hit_correct), len(fa_correct)
    if n_h_tot == 0 or n_f_tot == 0:
        return np.nan
    n_h = int(np.sum(hit_correct))
    n_cr = int(np.sum(fa_correct))
    n_fa = n_f_tot - n_cr
    h = float(np.clip(n_h / n_h_tot, 0.5 / n_h_tot, 1.0 - 0.5 / n_h_tot))
    fa = float(np.clip(n_fa / n_f_tot, 0.5 / n_f_tot, 1.0 - 0.5 / n_f_tot))
    return float(norm_ppf(h) - norm_ppf(fa))


def _metric_from_trials(trials: list[dict], metric: str) -> float:
    if not trials:
        return np.nan
    if metric == 'acc':
        vals = np.array([1.0 if t['Correct'] else 0.0 for t in trials], dtype=float)
        return float(np.mean(vals)) if len(vals) else np.nan
    if metric == 'rt':
        rts = np.array([t['RT'] for t in trials if t['Correct'] and np.isfinite(t['RT'])], dtype=float)
        return float(np.mean(rts)) if len(rts) else np.nan
    if metric == 'log_rt':
        rts = np.array([t['RT'] for t in trials if t['Correct'] and np.isfinite(t['RT']) and t['RT'] > 0], dtype=float)
        return float(np.mean(np.log(rts))) if len(rts) else np.nan
    if metric == 'dprime':
        h = np.array([t['Correct'] for t in trials if t['SD'] == 'same'], dtype=bool)
        fa = np.array([t['Correct'] for t in trials if t['SD'] == 'diff'], dtype=bool)
        return calc_dprime_clip05(h, fa)
    raise ValueError(f"Unsupported metric: {metric}")


def guttman_lambda2_from_matrix(mat: np.ndarray) -> float:
    """Guttman's lambda-2 from a pairwise-complete covariance matrix."""
    if mat.ndim != 2 or mat.shape[1] < 2 or mat.shape[0] < 2:
        return np.nan
    k = mat.shape[1]
    cov = np.full((k, k), np.nan, dtype=float)
    for i in range(k):
        for j in range(i, k):
            mask = np.isfinite(mat[:, i]) & np.isfinite(mat[:, j])
            if np.sum(mask) < 2:
                return np.nan
            c_ij = float(np.cov(mat[mask, i], mat[mask, j], ddof=1)[0, 1])
            cov[i, j] = cov[j, i] = c_ij

    if np.isnan(cov).any():
        return np.nan
    vt = float(np.sum(cov))
    if vt <= 0:
        return np.nan
    ve = float(np.trace(cov))
    off_diag = cov.copy()
    np.fill_diagonal(off_diag, 0.0)
    c2 = float(np.sum(off_diag ** 2))
    return float(1.0 - (ve - np.sqrt((k / (k - 1)) * c2)) / vt)


def build_subset_matrix(
    trial_rows: list[dict],
    metric: str,
    split_by: str = 'StimGroup',
) -> np.ndarray:
    """Build the Subject x k_subsets matrix of parallel sub-scores."""
    by_sub = defaultdict(list)
    split_keys = set()
    for r in trial_rows:
        by_sub[r['Subject']].append(r)

    sub_splits = {}
    for sub in sorted(by_sub.keys()):
        g_sub = by_sub[sub]
        grouped = defaultdict(list)
        for idx, r in enumerate(g_sub):
            sp = r['StimGroup'] if split_by == 'StimGroup' else (idx % 2 if split_by == 'OddEven' else None)
            if sp is None:
                raise ValueError(f"Unsupported split_by: {split_by}")
            grouped[sp].append(r)
            split_keys.add(sp)
        sub_splits[sub] = grouped

    cols = sorted(split_keys)
    mat = np.full((len(sub_splits), len(cols)), np.nan, dtype=float)
    for r_idx, sub in enumerate(sorted(sub_splits.keys())):
        for c_idx, sp in enumerate(cols):
            mat[r_idx, c_idx] = _metric_from_trials(sub_splits[sub].get(sp, []), metric)

    valid_cols = ~np.all(np.isnan(mat), axis=0)
    return mat[:, valid_cols]


def ols_residuals(y: np.ndarray, x: np.ndarray) -> np.ndarray:
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    if np.var(x, ddof=1) == 0:
        return y - np.mean(y)
    slope, intercept = np.polyfit(x, y, deg=1)
    return y - (intercept + slope * x)


def safe_pearson_r(a: np.ndarray, b: np.ndarray) -> float:
    a = np.asarray(a, dtype=float)
    b = np.asarray(b, dtype=float)
    if len(a) < 3 or np.std(a, ddof=1) == 0 or np.std(b, ddof=1) == 0:
        return np.nan
    return float(np.corrcoef(a, b)[0, 1])


def calc_diff_and_res(
    x: np.ndarray,
    y: np.ndarray,
    r_xx: float,
    r_yy: float,
    r_xy_override: float = None,
):
    vx = np.var(x, ddof=1)
    vy = np.var(y, ddof=1)
    sdx = np.sqrt(vx)
    sdy = np.sqrt(vy)
    rxy_xy = float(np.corrcoef(x, y)[0, 1])

    den = vx + vy - 2.0 * sdx * sdy * rxy_xy
    num = vx * r_xx + vy * r_yy - 2.0 * sdx * sdy * rxy_xy
    rho_diff = float(num / den) if den > 0 else np.nan

    rxy_res = rxy_xy if r_xy_override is None else float(r_xy_override)
    if np.isnan(rxy_res):
        rho_res = np.nan
    else:
        rxy_sq = rxy_res ** 2
        rho_res = (
            float((r_yy + r_xx * rxy_sq - 2.0 * rxy_sq) / (1.0 - rxy_sq))
            if (1.0 - rxy_sq) > 0
            else np.nan
        )
    return rho_diff, rho_res, rxy_xy, rxy_res


def check_ctt_admissible(r_xy: float, r_xx: float, r_yy: float) -> bool:
    if np.isnan(r_xy) or np.isnan(r_xx) or np.isnan(r_yy):
        return False
    if r_xx <= 0 or r_yy <= 0:
        return False
    return bool(abs(r_xy) <= np.sqrt(r_xx * r_yy))


def build_subject_scores(rows: list[dict]) -> dict[str, np.ndarray]:
    by_sub = defaultdict(list)
    for r in rows:
        by_sub[r['Subject']].append(r)

    arrays = {col: [] for col in SCORE_COLS}
    for sub in sorted(by_sub.keys()):
        g = by_sub[sub]
        g_ccf = [t for t in g if t['Task'] == 'CCF' and t['Alignment'] != 'iso']
        sub_vals = {}
        for ali in ['ali', 'mis']:
            for cong in ['con', 'inc']:
                cg = [t for t in g_ccf if t['Alignment'] == ali and t['Congruency'] == cong]
                h = np.array([t['Correct'] for t in cg if t['SD'] == 'same'], dtype=bool)
                fa = np.array([t['Correct'] for t in cg if t['SD'] == 'diff'], dtype=bool)
                sub_vals[f'CCF_{ali}_{cong}_d'] = calc_dprime_clip05(h, fa)

                crt = np.array([t['RT'] for t in cg if t['Correct'] and np.isfinite(t['RT'])], dtype=float)
                sub_vals[f'CCF_{ali}_{cong}_rt'] = float(np.mean(crt)) if len(crt) else np.nan
                crt_pos = crt[crt > 0]
                sub_vals[f'CCF_{ali}_{cong}_logrt'] = float(np.mean(np.log(crt_pos))) if len(crt_pos) else np.nan

        sub_vals['CCF_ali_score_d'] = sub_vals['CCF_ali_con_d'] - sub_vals['CCF_ali_inc_d']
        sub_vals['CCF_mis_score_d'] = sub_vals['CCF_mis_con_d'] - sub_vals['CCF_mis_inc_d']
        sub_vals['CCF_ali_HE_rt'] = sub_vals['CCF_ali_inc_rt'] - sub_vals['CCF_ali_con_rt']
        sub_vals['CCF_mis_HE_rt'] = sub_vals['CCF_mis_inc_rt'] - sub_vals['CCF_mis_con_rt']
        sub_vals['CCF_ali_HE_logrt'] = sub_vals['CCF_ali_inc_logrt'] - sub_vals['CCF_ali_con_logrt']
        sub_vals['CCF_mis_HE_logrt'] = sub_vals['CCF_mis_inc_logrt'] - sub_vals['CCF_mis_con_logrt']

        g_scf_same = [t for t in g if t['Task'] == 'SCF' and t['SD'] == 'same']
        for ali in ['ali', 'mis']:
            sg = [t for t in g_scf_same if t['Alignment'] == ali]
            acc_vals = np.array([1.0 if t['Correct'] else 0.0 for t in sg], dtype=float)
            sub_vals[f'SCF_{ali}_same_acc'] = float(np.mean(acc_vals)) if len(acc_vals) else np.nan
            crt = np.array([t['RT'] for t in sg if t['Correct'] and np.isfinite(t['RT'])], dtype=float)
            sub_vals[f'SCF_{ali}_same_rt'] = float(np.mean(crt)) if len(crt) else np.nan
            crt_pos = crt[crt > 0]
            sub_vals[f'SCF_{ali}_same_logrt'] = float(np.mean(np.log(crt_pos))) if len(crt_pos) else np.nan

        for col in SCORE_COLS:
            arrays[col].append(sub_vals[col])

    return {col: np.asarray(vals, dtype=float) for col, vals in arrays.items()}


def _pairwise_valid(a: np.ndarray, b: np.ndarray):
    mask = np.isfinite(a) & np.isfinite(b)
    return a[mask], b[mask]


def compute_table5_needed_r(sub_scores: dict[str, np.ndarray]) -> list[dict]:
    out = []
    for grp, v1, v2 in NEEDED_R_PAIRS:
        x, y = _pairwise_valid(sub_scores[v1], sub_scores[v2])
        r_val, p_val = pearson_r_and_approx_p(x, y)
        out.append({
            'Pair_Group': grp,
            'Var_1': v1,
            'Var_2': v2,
            'N': int(len(x)),
            'r': r_val,
            'p': p_val,
        })
    return out


def compute_table5(sub_scores: dict[str, np.ndarray], needed_r_rows: list[dict]) -> list[dict]:
    var_to_r = {}
    for pr in needed_r_rows:
        var_to_r[pr['Var_1']] = pr['r']
        var_to_r[pr['Var_2']] = pr['r']

    t5_rows = []
    for col in SCORE_COLS:
        s = sub_scores[col]
        s = s[np.isfinite(s)]
        m = float(np.mean(s))
        sd = float(np.std(s, ddof=1))
        t5_rows.append({
            'Variable': col,
            'N': int(len(s)),
            'M': m,
            'SD': sd,
            'CV': float(sd / m) if m != 0 else np.nan,
            'Skewness': unbiased_skewness(s),
            'Kurtosis': unbiased_excess_kurtosis(s),
            'r': var_to_r.get(col, np.nan),
        })
    return t5_rows


def compute_lambda2_dict(rows: list[dict], split_by: str = 'StimGroup') -> dict:
    ccf = [r for r in rows if r['Task'] == 'CCF' and r['Alignment'] != 'iso']
    scf_same = [r for r in rows if r['Task'] == 'SCF' and r['SD'] == 'same']
    lam = {}
    for ali in ['ali', 'mis']:
        for cong in ['con', 'inc']:
            sub_c = [r for r in ccf if r['Alignment'] == ali and r['Congruency'] == cong]
            lam[f'CCF_{ali}_{cong}_d'] = guttman_lambda2_from_matrix(build_subset_matrix(sub_c, 'dprime', split_by))
            lam[f'CCF_{ali}_{cong}_rt'] = guttman_lambda2_from_matrix(build_subset_matrix(sub_c, 'rt', split_by))
            lam[f'CCF_{ali}_{cong}_logrt'] = guttman_lambda2_from_matrix(build_subset_matrix(sub_c, 'log_rt', split_by))
        sub_s = [r for r in scf_same if r['Alignment'] == ali]
        lam[f'SCF_{ali}_same_acc'] = guttman_lambda2_from_matrix(build_subset_matrix(sub_s, 'acc', split_by))
        lam[f'SCF_{ali}_same_rt'] = guttman_lambda2_from_matrix(build_subset_matrix(sub_s, 'rt', split_by))
        lam[f'SCF_{ali}_same_logrt'] = guttman_lambda2_from_matrix(build_subset_matrix(sub_s, 'log_rt', split_by))
    return lam


def gamma_from_skew(sk: float) -> float:
    target = abs(float(sk))
    if target < 1e-6:
        return 1e-3
    fn = lambda g: (math.exp(g * g) + 2.0) * math.sqrt(max(0.0, math.exp(g * g) - 1.0)) - target
    return bisect_root(fn, 1e-4, 5.0)


def _exp_moments(gamma: float):
    mu = math.exp(gamma ** 2 / 2.0)
    sd = math.sqrt((math.exp(gamma ** 2) - 1.0) * math.exp(gamma ** 2))
    return float(mu), float(sd)


def _calibrated_latent_corr(R_target: np.ndarray, gammas: np.ndarray, signs: np.ndarray) -> np.ndarray:
    p = len(gammas)
    R = np.eye(p)
    for i in range(p):
        for j in range(i + 1, p):
            gi, gj = gammas[i], gammas[j]
            denom = math.sqrt((math.exp(gi ** 2) - 1.0) * (math.exp(gj ** 2) - 1.0))
            arg = 1.0 + signs[i] * signs[j] * R_target[i, j] * denom
            rho = math.log(arg) / (gi * gj) if arg > 0 else -0.999
            R[i, j] = R[j, i] = float(np.clip(rho, -0.999, 0.999))
    w, v = np.linalg.eigh(R)
    if w.min() < 1e-8:
        w = np.clip(w, 1e-6, None)
        R = v @ np.diag(w) @ v.T
        d = np.sqrt(np.diag(R))
        R = R / np.outer(d, d)
    return R


def _extract_complete_matrix(sub_scores: dict[str, np.ndarray], cols: list[str]) -> np.ndarray:
    mat = np.column_stack([sub_scores[c] for c in cols])
    return mat[np.all(np.isfinite(mat), axis=1)]


def make_generator(emp_mat: np.ndarray, dist: str = 'normal', gammas=None, calibrate_corr: bool = False):
    means = np.mean(emp_mat, axis=0)
    cov = np.cov(emp_mat, rowvar=False, ddof=1)
    sds = np.sqrt(np.diag(cov))
    if dist == 'normal':
        return (lambda rng, n: rng.multivariate_normal(means, cov, size=n)), {'dist': 'normal', 'gammas': None}
    if dist not in ('exp', 'reflect'):
        raise ValueError(f"Unsupported dist: {dist}")

    R_emp = cov / np.outer(sds, sds)
    if gammas is None:
        sk = np.array([unbiased_skewness(emp_mat[:, j]) for j in range(emp_mat.shape[1])], dtype=float)
        gam = np.array([gamma_from_skew(s) for s in sk])
    else:
        gam = np.asarray(gammas, dtype=float)
    sign = np.full(len(gam), 1.0 if dist == 'exp' else -1.0)
    mom = [_exp_moments(g) for g in gam]
    mu_e = np.array([m[0] for m in mom])
    sd_e = np.array([m[1] for m in mom])
    R_lat = _calibrated_latent_corr(R_emp, gam, sign) if calibrate_corr else R_emp

    def draw(rng, n):
        Z = rng.multivariate_normal(np.zeros(len(gam)), R_lat, size=n)
        E = np.exp(Z * gam)
        X = sign * (E - mu_e) / sd_e
        return X * sds + means

    return draw, {'dist': dist, 'gammas': np.round(gam, 4).tolist(), 'calibrate_corr': calibrate_corr}


def simulate_ccf_mode_relaxed(
    mode_label: str,
    split_by: str,
    sub_scores: dict[str, np.ndarray],
    cols_4: list,
    lam_4: list,
    direction: str,
    n_subj: int = 50,
    n_iter: int = 1000,
    seed: int = 2026,
    dist: str = 'normal',
    gammas=None,
    calibrate_corr: bool = False,
) -> dict:
    emp_mat = _extract_complete_matrix(sub_scores, cols_4)
    draw, gen_info = make_generator(emp_mat, dist, gammas, calibrate_corr)
    r_ac, r_ai, r_mc, r_mi = lam_4

    r_ai_ac = safe_pearson_r(emp_mat[:, 1], emp_mat[:, 0])
    r_mi_mc = safe_pearson_r(emp_mat[:, 3], emp_mat[:, 2])
    ctt_ali_ok = check_ctt_admissible(r_ai_ac, r_ai, r_ac)
    ctt_mis_ok = check_ctt_admissible(r_mi_mc, r_mi, r_mc)
    emp_status = (
        'OK'
        if (ctt_ali_ok and ctt_mis_ok)
        else f'Relaxed_Empirical_Exception(ali={ctt_ali_ok},mis={ctt_mis_ok})'
    )

    rng = np.random.default_rng(seed)
    l1_diff_p, l1_diff_c = [], []
    l1_res_p, l1_res_c = [], []
    l1_res_corr_list = []
    l2_diffs, l2_ress = [], []
    both_valid_count = 0
    n_diff_valid = 0
    n_res_valid = 0
    paired = []

    for _ in range(n_iter):
        sim = draw(rng, n_subj)
        ac, ai, mc, mi = sim[:, 0], sim[:, 1], sim[:, 2], sim[:, 3]

        if direction == 'con_minus_inc':
            rd_ali, rr_ali, rxy_ali, _ = calc_diff_and_res(ai, ac, r_ai, r_ac)
            rd_mis, rr_mis, rxy_mis, _ = calc_diff_and_res(mi, mc, r_mi, r_mc)
            eff_ali, eff_mis = ac - ai, mc - mi
            res_ali = ols_residuals(ac, ai)
            res_mis = ols_residuals(mc, mi)
            ok_ali = check_ctt_admissible(rxy_ali, r_ai, r_ac)
            ok_mis = check_ctt_admissible(rxy_mis, r_mi, r_mc)
        elif direction == 'inc_minus_con':
            rd_ali, rr_ali, rxy_ali, _ = calc_diff_and_res(ac, ai, r_ac, r_ai)
            rd_mis, rr_mis, rxy_mis, _ = calc_diff_and_res(mc, mi, r_mc, r_mi)
            eff_ali, eff_mis = ai - ac, mi - mc
            res_ali = ols_residuals(ai, ac)
            res_mis = ols_residuals(mi, mc)
            ok_ali = check_ctt_admissible(rxy_ali, r_ac, r_ai)
            ok_mis = check_ctt_admissible(rxy_mis, r_mc, r_mi)
        else:
            raise ValueError(f"Unsupported direction: {direction}")

        if ok_ali and ok_mis:
            l1_diff_p.append(rd_ali)
            l1_diff_c.append(rd_mis)
            l1_res_p.append(rr_ali)
            l1_res_c.append(rr_mis)

            r_l1_res = safe_pearson_r(res_mis, res_ali)
            l1_res_corr_list.append(r_l1_res)

            rd_l2, _, rxy_l2_diff, _ = calc_diff_and_res(eff_mis, eff_ali, rd_mis, rd_ali)
            ok_l2_diff = check_ctt_admissible(rxy_l2_diff, rd_mis, rd_ali)

            _, rr_l2, _, rxy_l2_res = calc_diff_and_res(
                eff_mis, eff_ali, rr_mis, rr_ali, r_xy_override=r_l1_res
            )
            ok_l2_res = check_ctt_admissible(rxy_l2_res, rr_mis, rr_ali)

            n_diff_valid += int(ok_l2_diff)
            n_res_valid += int(ok_l2_res)
            if ok_l2_diff and ok_l2_res:
                both_valid_count += 1
                paired.append((rd_ali, rd_mis, rr_ali, rr_mis, rd_l2, rr_l2, rxy_l2_diff, r_l1_res))

    P = np.array(paired, dtype=float) if paired else np.empty((0, 8))
    l1_diff_p, l1_diff_c = list(P[:, 0]), list(P[:, 1])
    l1_res_p, l1_res_c = list(P[:, 2]), list(P[:, 3])
    l2_diffs, l2_ress = P[:, 4], P[:, 5]
    l1_res_corr_arr = P[:, 7]

    if len(l2_diffs) and len(l2_ress):
        n_pair = min(len(l2_diffs), len(l2_ress))
        pct_win = float(np.nanmean(l2_ress[:n_pair] > l2_diffs[:n_pair]) * 100.0)
        gain = float(np.nanmean(l2_ress) - np.nanmean(l2_diffs))
    else:
        pct_win = np.nan
        gain = np.nan

    return {
        'Mode': mode_label,
        'Split_Method': split_by,
        'Distribution': gen_info['dist'],
        'Gammas': str(gen_info['gammas']),
        'Status': emp_status,
        'N_subj': n_subj,
        'N_iter': n_iter,
        'N_valid_iter': int(both_valid_count),
        'N_valid_iter_diff': int(n_diff_valid),
        'N_valid_iter_res': int(n_res_valid),
        'FirstStage_lambda2': str({cols_4[i]: round(lam_4[i], 4) for i in range(4)}),
        'SecondStage_Mean_rhodiff_primary': float(np.nanmean(l1_diff_p)) if len(l1_diff_p) else np.nan,
        'SecondStage_Mean_rhodiff_control': float(np.nanmean(l1_diff_c)) if len(l1_diff_c) else np.nan,
        'SecondStage_Mean_rhores_primary': float(np.nanmean(l1_res_p)) if len(l1_res_p) else np.nan,
        'SecondStage_Mean_rhores_control': float(np.nanmean(l1_res_c)) if len(l1_res_c) else np.nan,
        'SecondStage_Mean_r_L1_res': float(np.nanmean(l1_res_corr_arr)) if len(l1_res_corr_arr) else np.nan,
        'M_rhodiff': float(np.nanmean(l2_diffs)) if len(l2_diffs) else np.nan,
        'M_rhores': float(np.nanmean(l2_ress)) if len(l2_ress) else np.nan,
        'SD_rhodiff': float(np.nanstd(l2_diffs, ddof=1)) if len(l2_diffs) > 1 else np.nan,
        'SD_rhores': float(np.nanstd(l2_ress, ddof=1)) if len(l2_ress) > 1 else np.nan,
        'Gain_Mres_minus_Mdiff': gain,
        'Pct_rhores_gt_rhodiff': pct_win,
    }


def simulate_scf_mode_relaxed(
    mode_label: str,
    split_by: str,
    sub_scores: dict[str, np.ndarray],
    col_x: str,
    col_y: str,
    r_xx: float,
    r_yy: float,
    n_subj: int = 50,
    n_iter: int = 1000,
    seed: int = 2026,
    dist: str = 'normal',
    gammas=None,
    calibrate_corr: bool = False,
) -> dict:
    emp_mat = _extract_complete_matrix(sub_scores, [col_x, col_y])
    draw, gen_info = make_generator(emp_mat, dist, gammas, calibrate_corr)
    r_xy_emp = safe_pearson_r(emp_mat[:, 0], emp_mat[:, 1])
    emp_status = 'OK' if check_ctt_admissible(r_xy_emp, r_xx, r_yy) else 'Relaxed_Empirical_Exception'

    rng = np.random.default_rng(seed)
    diffs, ress = [], []
    for _ in range(n_iter):
        sim = draw(rng, n_subj)
        rd, rr, rxy, _ = calc_diff_and_res(sim[:, 0], sim[:, 1], r_xx, r_yy)
        if check_ctt_admissible(rxy, r_xx, r_yy):
            diffs.append(rd)
            ress.append(rr)

    diffs = np.array(diffs, dtype=float)
    ress = np.array(ress, dtype=float)
    return {
        'Mode': mode_label,
        'Split_Method': split_by,
        'Distribution': gen_info['dist'],
        'Gammas': str(gen_info['gammas']),
        'Status': emp_status,
        'N_subj': n_subj,
        'N_iter': n_iter,
        'N_valid_iter': int(len(diffs)),
        'N_valid_iter_diff': int(len(diffs)),
        'N_valid_iter_res': int(len(ress)),
        'FirstStage_lambda2': str({col_x: round(r_xx, 4), col_y: round(r_yy, 4)}),
        'SecondStage_Mean_rhodiff_primary': np.nan,
        'SecondStage_Mean_rhodiff_control': np.nan,
        'SecondStage_Mean_rhores_primary': np.nan,
        'SecondStage_Mean_rhores_control': np.nan,
        'SecondStage_Mean_r_L1_res': np.nan,
        'M_rhodiff': float(np.nanmean(diffs)) if len(diffs) else np.nan,
        'M_rhores': float(np.nanmean(ress)) if len(ress) else np.nan,
        'SD_rhodiff': float(np.nanstd(diffs, ddof=1)) if len(diffs) > 1 else np.nan,
        'SD_rhores': float(np.nanstd(ress, ddof=1)) if len(ress) > 1 else np.nan,
        'Gain_Mres_minus_Mdiff': float(np.nanmean(ress) - np.nanmean(diffs)) if len(diffs) else np.nan,
        'Pct_rhores_gt_rhodiff': float(np.nanmean(ress > diffs) * 100.0) if len(diffs) else np.nan,
    }


def write_dicts_to_csv(filepath: str, rows: list[dict]) -> None:
    if not rows:
        return
    fieldnames = list(rows[0].keys())
    with open(filepath, mode='w', encoding='utf-8-sig', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def run_full_pipeline(
    csv_path: str = 'data_2faces_correlation.csv',
    n_subj: int = 50,
    n_iter: int = 1000,
    seed: int = 2026,
    calibrate_corr: bool = False,
    splits=('StimGroup', 'OddEven'),
):
    rows = load_trials_csv(csv_path)
    sub_scores = build_subject_scores(rows)
    needed_r_rows = compute_table5_needed_r(sub_scores)
    table5_rows = compute_table5(sub_scores, needed_r_rows)

    all_t6 = []
    for split_by in splits:
        lam = compute_lambda2_dict(rows, split_by=split_by)
        all_t6.extend([
            simulate_ccf_mode_relaxed(
                'Mode1_CCF_dprime', split_by, sub_scores,
                ['CCF_ali_con_d', 'CCF_ali_inc_d', 'CCF_mis_con_d', 'CCF_mis_inc_d'],
                [lam['CCF_ali_con_d'], lam['CCF_ali_inc_d'], lam['CCF_mis_con_d'], lam['CCF_mis_inc_d']],
                direction='con_minus_inc', n_subj=n_subj, n_iter=n_iter, seed=seed,
                dist='normal', calibrate_corr=calibrate_corr,
            ),
            simulate_ccf_mode_relaxed(
                'Mode2_CCF_rawRT', split_by, sub_scores,
                ['CCF_ali_con_rt', 'CCF_ali_inc_rt', 'CCF_mis_con_rt', 'CCF_mis_inc_rt'],
                [lam['CCF_ali_con_rt'], lam['CCF_ali_inc_rt'], lam['CCF_mis_con_rt'], lam['CCF_mis_inc_rt']],
                direction='inc_minus_con', n_subj=n_subj, n_iter=n_iter, seed=seed,
                dist='exp', calibrate_corr=calibrate_corr,
            ),
            simulate_ccf_mode_relaxed(
                'Mode3_CCF_logRT', split_by, sub_scores,
                ['CCF_ali_con_logrt', 'CCF_ali_inc_logrt', 'CCF_mis_con_logrt', 'CCF_mis_inc_logrt'],
                [lam['CCF_ali_con_logrt'], lam['CCF_ali_inc_logrt'], lam['CCF_mis_con_logrt'], lam['CCF_mis_inc_logrt']],
                direction='inc_minus_con', n_subj=n_subj, n_iter=n_iter, seed=seed,
                dist='normal', calibrate_corr=calibrate_corr,
            ),
            # Mode 4: CFE = Misaligned (ACC) - Aligned (ACC); primary = mis (Y), control = ali (X)
            # Note: calc_diff_and_res treats col_y / r_yy as the regressed variable (Y), so the primary condition goes in col_y
            simulate_scf_mode_relaxed(
                'Mode4_SCF_same_acc', split_by, sub_scores,
                'SCF_ali_same_acc', 'SCF_mis_same_acc',
                r_xx=lam['SCF_ali_same_acc'], r_yy=lam['SCF_mis_same_acc'],
                n_subj=n_subj, n_iter=n_iter, seed=seed,
                dist='reflect', calibrate_corr=calibrate_corr,
            ),
            # Mode 5: CFE = Aligned (raw RT) - Misaligned (raw RT); primary = ali (Y), control = mis (X)
            simulate_scf_mode_relaxed(
                'Mode5_SCF_same_rt', split_by, sub_scores,
                'SCF_mis_same_rt', 'SCF_ali_same_rt',
                r_xx=lam['SCF_mis_same_rt'], r_yy=lam['SCF_ali_same_rt'],
                n_subj=n_subj, n_iter=n_iter, seed=seed,
                dist='exp', calibrate_corr=calibrate_corr,
            ),
            # Mode 6: CFE = Aligned (log RT) - Misaligned (log RT); primary = ali (Y), control = mis (X)
            simulate_scf_mode_relaxed(
                'Mode6_SCF_same_logRT', split_by, sub_scores,
                'SCF_mis_same_logrt', 'SCF_ali_same_logrt',
                r_xx=lam['SCF_mis_same_logrt'], r_yy=lam['SCF_ali_same_logrt'],
                n_subj=n_subj, n_iter=n_iter, seed=seed,
                dist='normal', calibrate_corr=calibrate_corr,
            ),
        ])

    return table5_rows, needed_r_rows, all_t6


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--csv', default='data_2faces_correlation.csv')
    ap.add_argument('--n_subj', type=int, default=50)
    ap.add_argument('--n_iter', type=int, default=1000)
    ap.add_argument('--seed', type=int, default=2026)
    ap.add_argument('--calibrate', action='store_true',
                    help='calibrate the latent correlation so that the transformed correlation approximates the empirical one')
    ap.add_argument('--splits', default='StimGroup,OddEven')
    args = ap.parse_args()

    csv_path = args.csv
    ts = datetime.now().strftime('%Y%m%d_%H%M%S')
    tag = ('_cal' if args.calibrate else '') + f'_N{args.n_subj}'
    t5_file = f'Complete_Table5_N480_{ts}.csv'
    t5_r_file = f'Complete_Table5_Needed_r_{ts}.csv'
    t6_file = f'Complete_Table6_MC_Skewed{tag}_{ts}.csv'

    if os.path.exists(csv_path):
        table5_rows, needed_r_rows, table6_rows = run_full_pipeline(
            csv_path=csv_path,
            n_subj=args.n_subj,
            n_iter=args.n_iter,
            seed=args.seed,
            calibrate_corr=args.calibrate,
            splits=tuple(args.splits.split(',')),
        )
        write_dicts_to_csv(t5_file, table5_rows)
        write_dicts_to_csv(t5_r_file, needed_r_rows)
        write_dicts_to_csv(t6_file, table6_rows)
        print(f"Files written: {t5_file}, {t5_r_file}, {t6_file}")
    else:
        print(f"Trial-level data file {csv_path} not found. Place it in the current working directory and run again.")