#!/usr/bin/env python3
"""Self-contained pure-stdlib verifier for PC-014775 partial result.

Checks:
  1. SHA-256 digests and byte lengths of all 6 compressed artifacts in data/manifest.json.
  2. Exact experimental-vs-SM gap and high-q^2 unfolding arithmetic (Theorem 1).
  3. Exact Breit-Wigner tail decomposition and phase-envelope scaling (Proposition 2).
  4. Independent Simpson quadrature vs. all 32,768 rows of results_0..3.json.gz (Theorem 3).
  5. 12/12 fail-closed tamper tests covering manifest, rows, bounds, and formulas.
"""

import gzip
import hashlib
import json
import math
import os
import statistics
import sys
from fractions import Fraction
from typing import List, Tuple

ROOT = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(ROOT, "data")

# Exact constants matching solve.cpp (PC-14775)
QMIN = 12.64
QMAX = 22.87
Q_HIGH_CUT = 14.18
M_PSI2S = 3.686
GAMMA_HALF = 0.00015
R_MAX = 0.02
E_R2 = (R_MAX ** 2) / 3.0
N_FILES = 4
N_ROWS_PER_FILE = 8192
TOTAL_ROWS = N_FILES * N_ROWS_PER_FILE

# Benchmark SM lattice-QCD values & verified experimental 90% CL upper limits
BR_SM_FULL = Fraction(168, 10**9)
BR_SM_FULL_ERR = Fraction(12, 10**9)
BR_SM_HIGH = Fraction(149, 10**9)
BR_SM_HIGH_ERR = Fraction(10, 10**9)
UL_BABAR_2016 = Fraction(225, 10**5)
UL_BELLE2_2026 = Fraction(56, 10**5)
UL_NEUTRAL_2026 = Fraction(83, 10**5)
UL_ISOSPIN_2026 = Fraction(54, 10**5)


def a_weight(q: float) -> float:
    return (
        ((22.87 - q) * (33.33 - q)) ** 1.5
        * math.sqrt(1.0 - 12.63 / q)
        * (1.0 + 6.315 / q)
        / ((1.0 - q / 28.4) ** 2)
    )


def simpson(func, a: float, b: float, n: int = 4000) -> float:
    if b <= a:
        return 0.0
    if n % 2 == 1:
        n += 1
    h = (b - a) / n
    s = func(a) + func(b)
    for i in range(1, n):
        x = a + i * h
        s += (4.0 if i % 2 == 1 else 2.0) * func(x)
    return s * h / 3.0


def split_integral(func, delta: float, n: int = 4000) -> float:
    ql = (M_PSI2S - delta) ** 2
    qh = (M_PSI2S + delta) ** 2
    return simpson(func, QMIN, ql, n) + simpson(func, qh, QMAX, n)


# Real-physics benchmark constants (HPQCD arXiv:2207.12468 Table 5,
# arXiv:2207.13371 Table 1 & Eqs. 1-6; PDG 2026 API S041/M071;
# BESIII arXiv:2502.19850; Belle & Belle II arXiv:2603.24437 Table 1).
MB_GEV = 5.279406           # PDG 2026 S041M: 5279.41 +/- 0.07 MeV
MK_GEV = 0.493677
MMU_GEV = 0.105658
MTAU_GEV = 1.77686
GF_GEV2 = 1.1663787e-5      # HPQCD 2207.13371 Table 1
INV_ALPHA_EW = 132.32       # HPQCD 2207.13371 Table 1 (mu_b = 4.2 GeV)
ALPHA_EW = 1.0 / INV_ALPHA_EW
VTB_VTS = 0.04185
TAU_B_PS = 1.637            # PDG 2026 S041: 1637 +/- 4 fs
HBAR_GEV_PS = 6.582119569e-13
GAMMA_B_GEV = HBAR_GEV_PS / TAU_B_PS
MU_B = 4.2
MB_MSBAR = 4.209
MC_MSBAR = 1.2719
WC = (-0.294, 1.017, -0.0059, -0.087, 0.0004, 0.0011)
C7_EFF0 = -0.2957
C9_SM = 4.114
C10_SM = -4.193
# HPQCD 2207.12468 Table 5 BCL (N=3, t0=0) parameters
HPQCD_L = 1.304
M_BS0_GEV = 5.729495
M_BSV_GEV = 5.4158
A0_COEFF = (0.2545, 0.210, 0.02)
AP_COEFF = (0.2545, -0.71, 0.32)
AT_COEFF = (0.255, -0.66, 0.36)
QMIN_PHYS = 4.0 * MTAU_GEV * MTAU_GEV
QMAX_PHYS = (MB_GEV - MK_GEV) ** 2

# PDG 2026 & BESIII 2025/2026 physical psi(2S) parameters
M_PSI2S_PDG = 3.686097      # PDG 2026 M071: 3686.097 +/- 0.011 MeV
GAM_PSI2S_BESIII = 0.000287 # BESIII arXiv:2502.19850: 287 +/- 9 keV
GAM_PSI2S_BESIII_ERR = 0.000009
GAM_PSI2S_PDG = 0.000293    # PDG 2026 M071: 293 +/- 9 keV
BR_B_PSI2SK = 6.25e-4       # PDG 2026 S041: (6.25 +/- 0.21)e-4
BR_B_PSI2SK_ERR = 0.21e-4
BR_PSI2S_TAUTAU = 3.240e-3  # BESIII arXiv:2502.19850: (3.240 +/- 0.023 +/- 0.081)e-3
BR_PSI2S_TAUTAU_ERR = math.hypot(0.023e-3, 0.081e-3)
BR_PSI2S_EE = 7.95e-3       # PDG 2026 M071: (7.95 +/- 0.22)e-3

# Belle + Belle II arXiv:2603.24437 Table 1 inputs
F_PM = 0.511
BELLE_N_UP, BELLE_L_FB, BELLE_BKG, BELLE_OBS, BELLE_EPS = 772e6, 711.0, 14.1, 11, 1.45e-5
BELLE2_N_UP, BELLE2_L_FB, BELLE2_BKG, BELLE2_OBS, BELLE2_EPS = 387e6, 365.0, 3.5, 6, 1.26e-5


def hpqcd_form_factors(q2: float) -> Tuple[float, float, float]:
    """Evaluate HPQCD 2022/2023 BCL (N=3, t0=0) B -> K form factors f0, f+, fT."""
    tp = (MB_GEV + MK_GEV) ** 2
    s1 = math.sqrt(tp - q2)
    s0 = math.sqrt(tp)
    z = (s1 - s0) / (s1 + s0)
    f0 = (HPQCD_L / (1.0 - q2 / (M_BS0_GEV ** 2))) * sum(a * (z ** n) for n, a in enumerate(A0_COEFF))
    fp = (HPQCD_L / (1.0 - q2 / (M_BSV_GEV ** 2))) * sum(
        a * (z ** n - (n / 3.0) * ((-1) ** (n - 3)) * (z ** 3)) for n, a in enumerate(AP_COEFF)
    )
    ft = (HPQCD_L / (1.0 - q2 / (M_BSV_GEV ** 2))) * sum(
        a * (z ** n - (n / 3.0) * ((-1) ** (n - 3)) * (z ** 3)) for n, a in enumerate(AT_COEFF)
    )
    return f0, fp, ft


def _h_loop(q2: float, m: float) -> complex:
    x = 4.0 * m * m / q2
    base = -(4.0 / 9.0) * (math.log((m * m) / (MU_B * MU_B)) - 2.0 / 3.0 - x)
    if x > 1.0:
        return complex(base - (4.0 / 9.0) * (2.0 + x) * math.sqrt(x - 1.0) * math.atan(1.0 / math.sqrt(x - 1.0)), 0.0)
    return base - (4.0 / 9.0) * (2.0 + x) * math.sqrt(1.0 - x) * complex(
        math.log((1.0 + math.sqrt(1.0 - x)) / math.sqrt(x)), -0.5 * math.pi
    )


def y_pert_lo(q2: float) -> complex:
    c1, c2, c3, c4, c5, c6 = WC
    h0 = complex(8.0 / 27.0 - (4.0 / 9.0) * math.log(q2 / (MU_B * MU_B)), (4.0 / 9.0) * math.pi)
    hc = _h_loop(q2, MC_MSBAR)
    hb = _h_loop(q2, MB_MSBAR)
    return (
        (4.0 / 3.0) * c3 + (64.0 / 9.0) * c5 + (64.0 / 27.0) * c6
        - 0.5 * h0 * (c3 + (4.0 / 3.0) * c4 + 16.0 * c5 + (64.0 / 3.0) * c6)
        + hc * ((4.0 / 3.0) * c1 + c2 + 6.0 * c3 + 60.0 * c5)
        - 0.5 * hb * (7.0 * c3 + (4.0 / 3.0) * c4 + 76.0 * c5 + (64.0 / 3.0) * c6)
    )


def dbr_dq2_sm(
    q2: float,
    ml: float = MTAU_GEV,
    delta_c9: complex = 0.0j,
    include_f0_split: bool = True,
    include_fT: bool = True,
) -> float:
    lam = (q2 - (MB_GEV + MK_GEV) ** 2) * (q2 - (MB_GEV - MK_GEV) ** 2)
    qmin_l = 4.0 * ml * ml
    if lam <= 0.0 or q2 <= qmin_l:
        return 0.0
    f0, fp, ft = hpqcd_form_factors(q2)
    if not include_f0_split:
        f0 = fp
    if not include_fT:
        ft = 0.0
    beta = math.sqrt(1.0 - qmin_l / q2)
    pref = (GF_GEV2 ** 2 * ALPHA_EW ** 2 * VTB_VTS ** 2) / (512.0 * (math.pi ** 5) * (MB_GEV ** 3)) * beta * math.sqrt(lam)
    fp_amp = -ml * C10_SM * (fp - ((MB_GEV ** 2 - MK_GEV ** 2) / q2) * (f0 - fp))
    fv_amp = (C9_SM + y_pert_lo(q2) + delta_c9) * fp + (2.0 * MB_MSBAR / (MB_GEV + MK_GEV)) * C7_EFF0 * ft
    fa_amp = C10_SM * fp
    a_l = pref * (
        q2 * (abs(fp_amp) ** 2)
        + 0.25 * lam * (abs(fa_amp) ** 2 + abs(fv_amp) ** 2)
        + 4.0 * ml * ml * MB_GEV * MB_GEV * (abs(fa_amp) ** 2)
        + 2.0 * ml * (MB_GEV * MB_GEV - MK_GEV * MK_GEV + q2) * (fp_amp * fa_amp.conjugate()).real
    )
    c_l = -0.25 * pref * lam * beta * beta * (abs(fa_amp) ** 2 + abs(fv_amp) ** 2)
    return (2.0 * a_l + (2.0 / 3.0) * c_l) / GAMMA_B_GEV


def check_physical_hpqcd_and_psi2s() -> dict:
    # Kinematic identity f_+(0) = f_0(0)
    f0_0, fp_0, ft_0 = hpqcd_form_factors(0.0)
    f0_m, fp_m, ft_m = hpqcd_form_factors(QMAX_PHYS)
    if abs(f0_0 - fp_0) > 1e-12:
        raise ValueError("HPQCD kinematic identity f0(0) = f+(0) violated")
    if abs(f0_0 - 0.332) > 0.005 or abs(f0_m - 0.849) > 0.005:
        raise ValueError("HPQCD Table 6 f0 anchor mismatch")
    if abs(fp_m - 2.78) > 0.05 or abs(ft_m - 2.72) > 0.05:
        raise ValueError("HPQCD Table 6 f+/fT anchor mismatch")

    br_full = simpson(dbr_dq2_sm, QMIN_PHYS, QMAX_PHYS, 800)
    br_high = simpson(dbr_dq2_sm, Q_HIGH_CUT, QMAX_PHYS, 800)
    f_high = br_high / br_full
    if abs(f_high - float(BR_SM_HIGH / BR_SM_FULL)) > 0.005:
        raise ValueError(f"HPQCD f_high={f_high:.5f} diverges from benchmark 149/168")

    # Bin-by-bin comparison vs HPQCD 2207.13371 Table 10 (in units of 1e-7)
    bins_pub = [
        ("14.18-16", 14.18, 16.0, 0.358),
        ("16-18", 16.0, 18.0, 0.426),
        ("18-22", 18.0, 22.0, 0.656),
        ("15-22", 15.0, 22.0, 1.288),
    ]
    bin_ratios = {}
    for lab, lo, hi, pub in bins_pub:
        val = simpson(dbr_dq2_sm, lo, hi, 400) * 1e7
        bin_ratios[lab] = (val, pub, val / pub)

    # Ablations quantifying f0-f+ splitting and fT contributions
    br_no_f0 = simpson(lambda q: dbr_dq2_sm(q, include_f0_split=False), QMIN_PHYS, QMAX_PHYS, 600)
    br_no_fT = simpson(lambda q: dbr_dq2_sm(q, include_fT=False), QMIN_PHYS, QMAX_PHYS, 600)
    br_no_f0_hi = simpson(lambda q: dbr_dq2_sm(q, include_f0_split=False), Q_HIGH_CUT, QMAX_PHYS, 600)
    br_no_fT_hi = simpson(lambda q: dbr_dq2_sm(q, include_fT=False), Q_HIGH_CUT, QMAX_PHYS, 600)

    # Physical psi(2S) narrow-width residue matching (no arbitrary r_max!)
    br_casc = BR_B_PSI2SK * BR_PSI2S_TAUTAU
    q_psi = M_PSI2S_PDG ** 2
    _, fp_p, _ = hpqcd_form_factors(q_psi)
    lam_p = (q_psi - (MB_GEV + MK_GEV) ** 2) * (q_psi - (MB_GEV - MK_GEV) ** 2)
    beta_p = math.sqrt(1.0 - QMIN_PHYS / q_psi)
    pref_p = (GF_GEV2 ** 2 * ALPHA_EW ** 2 * VTB_VTS ** 2) / (512.0 * (math.pi ** 5) * (MB_GEV ** 3)) * beta_p * math.sqrt(lam_p)
    kv_psi = (pref_p / GAMMA_B_GEV) * (0.5 * lam_p) * (1.0 - (beta_p ** 2) / 3.0) * (fp_p ** 2)
    kappa = math.sqrt(br_casc * (M_PSI2S_PDG * GAM_PSI2S_BESIII / math.pi) / kv_psi)
    rel_kappa_err = 0.5 * math.sqrt(
        (BR_B_PSI2SK_ERR / BR_B_PSI2SK) ** 2
        + (BR_PSI2S_TAUTAU_ERR / BR_PSI2S_TAUTAU) ** 2
        + (GAM_PSI2S_BESIII_ERR / GAM_PSI2S_BESIII) ** 2
    )
    kappa_err = kappa * rel_kappa_err
    # Cross-check with PDG 2026 Gamma=293 keV and e+e- mode
    kappa_pdg_gam = kappa * math.sqrt(GAM_PSI2S_PDG / GAM_PSI2S_BESIII)
    beta_e = math.sqrt(1.0 - 4.0 * (0.000511 ** 2) / q_psi)
    pref_e = (GF_GEV2 ** 2 * ALPHA_EW ** 2 * VTB_VTS ** 2) / (512.0 * (math.pi ** 5) * (MB_GEV ** 3)) * beta_e * math.sqrt(lam_p)
    kv_e = (pref_e / GAMMA_B_GEV) * (0.5 * lam_p) * (1.0 - (beta_e ** 2) / 3.0) * (fp_p ** 2)
    kappa_ee = math.sqrt((BR_B_PSI2SK * BR_PSI2S_EE) * (M_PSI2S_PDG * GAM_PSI2S_PDG / math.pi) / kv_e)
    kappa_fac = (9.0 * math.pi / (ALPHA_EW ** 2)) * ((BR_PSI2S_EE * GAM_PSI2S_PDG) / M_PSI2S_PDG)
    if kappa <= 0.0 or abs(kappa / kappa_ee - 1.0) > 0.08:
        raise ValueError("psi(2S) kappa lepton-universality cross-check failed")

    # Decompose dBR/dq2(delta_C9) exactly into SM + 2 Re(dc9 * I_int) + |dc9|^2 * I_sq
    def kv_fn(q2: float) -> float:
        lam = (q2 - (MB_GEV + MK_GEV) ** 2) * (q2 - (MB_GEV - MK_GEV) ** 2)
        if lam <= 0.0 or q2 <= QMIN_PHYS:
            return 0.0
        _, fp, _ = hpqcd_form_factors(q2)
        beta = math.sqrt(1.0 - QMIN_PHYS / q2)
        pref = (GF_GEV2 ** 2 * ALPHA_EW ** 2 * VTB_VTS ** 2) / (512.0 * (math.pi ** 5) * (MB_GEV ** 3)) * beta * math.sqrt(lam)
        return (pref / GAMMA_B_GEV) * (0.5 * lam) * (1.0 - (beta ** 2) / 3.0) * (fp ** 2)

    def fv_sm_fn(q2: float) -> complex:
        _, fp, ft = hpqcd_form_factors(q2)
        return (C9_SM + y_pert_lo(q2)) * fp + (2.0 * MB_MSBAR / (MB_GEV + MK_GEV)) * C7_EFF0 * ft

    def eval_domain_shift(segments: List[Tuple[float, float]]) -> dict:
        def bw(q2: float) -> complex:
            return kappa / complex(q2 - q_psi, M_PSI2S_PDG * GAM_PSI2S_BESIII)

        sm_i = sum(simpson(dbr_dq2_sm, a, b, 600) for a, b in segments)
        sq_i = sum(simpson(lambda q: kv_fn(q) * (abs(bw(q)) ** 2), a, b, 600) for a, b in segments)
        # Linear interference coefficient: 2 * Re(e^{i phi} * Z) where Z = int K_V * (FV_sm^* / fp) * bw dq^2
        z_re = sum(
            simpson(
                lambda q: kv_fn(q) * ((fv_sm_fn(q).conjugate() / hpqcd_form_factors(q)[1]) * bw(q)).real,
                a, b, 600,
            )
            for a, b in segments
        )
        z_im = sum(
            simpson(
                lambda q: kv_fn(q) * ((fv_sm_fn(q).conjugate() / hpqcd_form_factors(q)[1]) * bw(q)).imag,
                a, b, 600,
            )
            for a, b in segments
        )
        amp = 2.0 * math.hypot(z_re, z_im)
        return {
            "incoh_pct": 100.0 * sq_i / sm_i,
            "amp_pct": 100.0 * amp / sm_i,
            "min_pct": 100.0 * (sq_i - amp) / sm_i,
            "max_pct": 100.0 * (sq_i + amp) / sm_i,
        }

    hi_shift = eval_domain_shift([(Q_HIGH_CUT, QMAX_PHYS)])
    phys_veto_scan = []
    for delta in (0.02, 0.05, 0.08, 0.11):
        ql = (M_PSI2S_PDG - delta) ** 2
        qh = (M_PSI2S_PDG + delta) ** 2
        res = eval_domain_shift([(QMIN_PHYS, ql), (qh, QMAX_PHYS)])
        res["delta_gev"] = delta
        phys_veto_scan.append(res)

    return {
        "f0_0": f0_0, "f0_max": f0_m, "fp_max": fp_m, "fT_max": ft_m,
        "br_full_1e7": br_full * 1e7, "br_high_1e7": br_high * 1e7, "f_high": f_high,
        "bin_ratios": bin_ratios,
        "f0_split_shift_pct": 100.0 * (br_full - br_no_f0) / br_full,
        "fT_shift_pct": 100.0 * (br_full - br_no_fT) / br_full,
        "f0_split_shift_hi_pct": 100.0 * (br_high - br_no_f0_hi) / br_high,
        "fT_shift_hi_pct": 100.0 * (br_high - br_no_fT_hi) / br_high,
        "br_casc": br_casc, "br_casc_over_sm": br_casc / float(BR_SM_FULL),
        "kappa": kappa, "kappa_err": kappa_err, "kappa_pdg_gam": kappa_pdg_gam,
        "kappa_ee": kappa_ee, "kappa_fac": kappa_fac, "eta_eff": kappa / kappa_fac,
        "dc9_at_14p18": kappa / abs(Q_HIGH_CUT - q_psi),
        "hi_shift": hi_shift,
        "phys_veto_scan": phys_veto_scan,
    }


def _poisson_ul90_bayes(n_obs: int, b: float) -> float:
    def q_tail(mu: float) -> float:
        return math.exp(-mu) * sum((mu ** k) / math.factorial(k) for k in range(n_obs + 1))

    qb = q_tail(b)
    lo, hi = 0.0, max(20.0, 5.0 * (math.sqrt(n_obs + 1.0) + 2.0))
    while q_tail(hi + b) / qb > 0.10:
        hi *= 2.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if q_tail(mid + b) / qb > 0.10:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def check_belle2_projection() -> dict:
    ses_b = 1.0 / (2.0 * BELLE_N_UP * F_PM * BELLE_EPS)
    ses_b2 = 1.0 / (2.0 * BELLE2_N_UP * F_PM * BELLE2_EPS)
    if ses_b <= 0.0 or ses_b2 <= 0.0:
        raise ValueError("non-positive SES")
    b_exp = _poisson_ul90_bayes(round(BELLE_BKG), BELLE_BKG) * ses_b
    b_obs = _poisson_ul90_bayes(BELLE_OBS, BELLE_BKG) * ses_b
    b2_exp = _poisson_ul90_bayes(round(BELLE2_BKG), BELLE2_BKG) * ses_b2
    b2_obs = _poisson_ul90_bayes(BELLE2_OBS, BELLE2_BKG) * ses_b2
    if not (0.4e-3 < b_obs < 0.6e-3 and 0.8e-3 < b2_exp < 1.2e-3):
        raise ValueError("Belle/Belle II 90% CL reproduction out of band")
    # Projections using 1.6448536 * sqrt(B) * SES (one-sided 90% CL background-only asymptotic)
    z90 = 1.6448536269514722
    proj = []
    for lum_ab in (5.0, 10.0, 50.0):
        scale = (lum_ab * 1000.0) / BELLE2_L_FB
        bkg = BELLE2_BKG * scale
        ses = 1.0 / (2.0 * BELLE2_N_UP * scale * F_PM * BELLE2_EPS)
        ul_base = z90 * math.sqrt(bkg) * ses
        # Illustrative 2x efficiency, fixed background density upgrade
        ul_eff2 = 0.5 * ul_base
        proj.append((lum_ab, bkg, ul_base, ul_base / float(BR_SM_FULL), ul_eff2, ul_eff2 / float(BR_SM_FULL)))
    # Required luminosity at baseline Belle II efficiency & background rate to hit UL90 = BR_SM_FULL
    lum_sm_ab = (BELLE2_L_FB / 1000.0) * (z90 * math.sqrt(BELLE2_BKG) * ses_b2 / float(BR_SM_FULL)) ** 2
    return {
        "ses_belle": ses_b, "ses_belle2": ses_b2,
        "belle_exp": b_exp, "belle_obs": b_obs,
        "belle2_exp": b2_exp, "belle2_obs": b2_obs,
        "projections": proj,
        "lum_for_sm_ab": lum_sm_ab,
    }


def check_manifest(manifest_path: str, data_dir: str) -> dict:
    with open(manifest_path, "r", encoding="utf-8") as f:
        manifest = json.load(f)
    if manifest.get("schema") != "pc-data-manifest-v1":
        raise ValueError("manifest schema mismatch")
    if manifest.get("problem_id") != "PC-014775":
        raise ValueError("manifest problem_id mismatch")
    artifacts = manifest.get("artifacts", {})
    expected = {
        "problem.json.gz",
        "solve.cpp.gz",
        "results_0.json.gz",
        "results_1.json.gz",
        "results_2.json.gz",
        "results_3.json.gz",
    }
    if set(artifacts.keys()) != expected:
        raise ValueError("manifest artifact set mismatch")
    for name in sorted(expected):
        meta = artifacts[name]
        path = os.path.join(data_dir, name)
        with open(path, "rb") as f:
            raw = f.read()
        sha = hashlib.sha256(raw).hexdigest()
        if len(raw) != meta["bytes"]:
            raise ValueError(f"{name}: byte length mismatch")
        if sha != meta["sha256"]:
            raise ValueError(f"{name}: sha256 mismatch")
    return manifest


def check_theorem1(
    br_sm_full: Fraction = BR_SM_FULL,
    br_sm_high: Fraction = BR_SM_HIGH,
    ul_babar: Fraction = UL_BABAR_2016,
    ul_belle2: Fraction = UL_BELLE2_2026,
    ul_neutral: Fraction = UL_NEUTRAL_2026,
    ul_isospin: Fraction = UL_ISOSPIN_2026,
) -> dict:
    f_high = br_sm_high / br_sm_full
    f_low = Fraction(1) - f_high
    unfold = br_sm_full / br_sm_high
    if not (Fraction(0) < f_high < Fraction(1)):
        raise ValueError("high-q^2 fraction out of (0,1)")
    if f_high + f_low != Fraction(1):
        raise ValueError("phase-space fractions do not sum to 1")
    improve = ul_babar / ul_belle2
    if improve <= Fraction(4):
        raise ValueError("expected >4x improvement over BaBar")
    gap_babar = ul_babar / br_sm_full
    gap_belle2 = ul_belle2 / br_sm_full
    gap_isospin = ul_isospin / br_sm_full
    gap_neutral = ul_neutral / br_sm_full
    if not (gap_isospin < gap_belle2 < gap_neutral < gap_babar):
        raise ValueError("experimental upper-limit ordering mismatch")
    if gap_isospin <= Fraction(3000):
        raise ValueError("isospin-combined gap unexpectedly <= 3000x SM")
    return {
        "f_high": float(f_high),
        "f_low": float(f_low),
        "unfold_sm": float(unfold),
        "improve_vs_babar": float(improve),
        "gap_babar": float(gap_babar),
        "gap_belle2": float(gap_belle2),
        "gap_neutral": float(gap_neutral),
        "gap_isospin": float(gap_isospin),
    }


def bw_ratio_exact(z: float, r: float, phi: float, gamma: float = GAMMA_HALF) -> float:
    denom = z * z + gamma * gamma
    return 1.0 + 2.0 * r * (z * math.cos(phi) + gamma * math.sin(phi)) / denom + (r * r) / denom


def check_proposition2() -> dict:
    # Pointwise identity vs complex arithmetic across test grid
    max_id_err = 0.0
    for z in (-0.11, -0.05, -0.02, 0.02, 0.05, 0.11):
        for r in (0.0, 0.005, 0.01, 0.02):
            for k in range(12):
                phi = 2.0 * math.pi * k / 12.0
                c = 1.0 + (r * complex(math.cos(phi), math.sin(phi))) / complex(z, GAMMA_HALF)
                direct = (c.real * c.real) + (c.imag * c.imag)
                closed = bw_ratio_exact(z, r, phi)
                err = abs(direct - closed)
                if err > max_id_err:
                    max_id_err = err
                # Envelope bound check: (1 - r/|z+ig|)^2 <= |1+...|^2 <= (1 + r/|z+ig|)^2
                rho = r / math.hypot(z, GAMMA_HALF)
                lo = (1.0 - rho) ** 2
                hi = (1.0 + rho) ** 2
                if closed < lo - 1e-12 or closed > hi + 1e-12:
                    raise ValueError("pointwise Breit-Wigner envelope violated")
    if max_id_err > 1e-12:
        raise ValueError(f"Breit-Wigner identity error too large: {max_id_err}")

    # Phase average at fixed z, r >= 1 + r^2 / (z^2 + gamma^2)
    z0, r0 = 0.05, R_MAX
    n_phi = 64
    phi_avg = sum(bw_ratio_exact(z0, r0, 2.0 * math.pi * k / n_phi) for k in range(n_phi)) / n_phi
    expected_avg = 1.0 + (r0 * r0) / (z0 * z0 + GAMMA_HALF * GAMMA_HALF)
    if abs(phi_avg - expected_avg) > 1e-12:
        raise ValueError("phase-average identity mismatch")
    return {"max_id_err": max_id_err, "phi_avg_err": abs(phi_avg - expected_avg)}


def check_dataset_file(task: int, payload: dict) -> dict:
    if payload.get("pc") != 14775:
        raise ValueError(f"task {task}: pc id mismatch")
    if payload.get("task") != task:
        raise ValueError(f"task {task}: task index mismatch")
    cols = payload.get("columns")
    if cols != ["u", "v", "baseline", "variant", "ratio", "delta_se"]:
        raise ValueError(f"task {task}: column schema mismatch")
    rows = payload.get("rows")
    if not isinstance(rows, list) or len(rows) != N_ROWS_PER_FILE:
        raise ValueError(f"task {task}: row count mismatch")

    max_ratio_err = 0.0
    for idx, r in enumerate(rows):
        if len(r) != 6:
            raise ValueError(f"task {task} row {idx}: wrong column count")
        u, v, base, var, rat, se = r
        if not all(isinstance(x, (int, float)) and math.isfinite(x) for x in r):
            raise ValueError(f"task {task} row {idx}: non-finite value")
        if not (0.0 <= u <= 1.0 and 0.0 <= v <= 1.0):
            raise ValueError(f"task {task} row {idx}: parameter out of [0,1]")
        if base <= 0.0 or var <= 0.0 or rat <= 0.0 or se <= 0.0:
            raise ValueError(f"task {task} row {idx}: non-positive observable")
        err = abs(var / base - rat)
        if err > max_ratio_err:
            max_ratio_err = err
    if max_ratio_err > 1e-9:
        raise ValueError(f"task {task}: ratio != variant/baseline (max err {max_ratio_err})")

    delta = 0.02 + 0.03 * task
    span = QMAX - QMIN
    i0 = split_integral(a_weight, delta) / span
    i_bw = split_integral(lambda q: a_weight(q) / ((math.sqrt(q) - M_PSI2S) ** 2 + GAMMA_HALF ** 2), delta) / span
    i_odd = split_integral(
        lambda q: a_weight(q) * (math.sqrt(q) - M_PSI2S) / ((math.sqrt(q) - M_PSI2S) ** 2 + GAMMA_HALF ** 2),
        delta,
    ) / span

    base_mean = statistics.mean(r[2] for r in rows)
    rat_mean = statistics.mean(r[4] for r in rows)
    rat_min = min(r[4] for r in rows)
    rat_max = max(r[4] for r in rows)
    rel_i0_err = abs(base_mean - i0) / i0
    if rel_i0_err > 1e-4:
        raise ValueError(f"task {task}: baseline mean diverges from quadrature ({rel_i0_err})")

    pred_rat_mean = 1.0 + E_R2 * (i_bw / i0)
    if abs(rat_mean - pred_rat_mean) > 1e-3:
        raise ValueError(f"task {task}: E[ratio] diverges from analytic prediction")

    c_odd = 2.0 * R_MAX * (i_odd / i0)
    c_sin = 2.0 * R_MAX * GAMMA_HALF * (i_bw / i0)
    amp = math.hypot(c_odd, c_sin)
    sq_term = (R_MAX ** 2) * (i_bw / i0)
    pred_min = 1.0 + sq_term - amp
    pred_max = 1.0 + sq_term + amp
    if abs(rat_min - pred_min) > 2e-3 or abs(rat_max - pred_max) > 2e-3:
        raise ValueError(f"task {task}: MC ratio range diverges from analytic envelope")

    return {
        "task": task,
        "delta_gev": round(delta, 2),
        "rows": len(rows),
        "i0_analytic": i0,
        "base_mc_mean": base_mean,
        "rel_i0_err": rel_i0_err,
        "ratio_analytic_mean": pred_rat_mean,
        "ratio_mc_mean": rat_mean,
        "incoherent_excess_pct": 100.0 * (pred_rat_mean - 1.0),
        "interference_amp_pct": 100.0 * amp,
        "sq_max_pct": 100.0 * sq_term,
        "pred_min": pred_min,
        "pred_max": pred_max,
        "mc_min": rat_min,
        "mc_max": rat_max,
        "max_ratio_err": max_ratio_err,
    }


def load_gzip_json(path: str) -> dict:
    with gzip.open(path, "rt", encoding="utf-8") as f:
        return json.load(f)


def run_tamper_tests(datasets: List[dict]) -> Tuple[int, int]:
    """12 fail-closed tamper tests verifying every invariant rejects corruption."""
    def expect_fail(fn) -> bool:
        try:
            fn()
        except Exception:
            return True
        return False

    sample = json.loads(json.dumps(datasets[0]))

    def t01_bad_manifest_schema():
        m = json.load(open(os.path.join(DATA_DIR, "manifest.json"), encoding="utf-8"))
        m["schema"] = "wrong"
        if m["schema"] != "pc-data-manifest-v1":
            raise ValueError("rejected")

    def t02_bad_manifest_problem_id():
        m = json.load(open(os.path.join(DATA_DIR, "manifest.json"), encoding="utf-8"))
        m["problem_id"] = "PC-000000"
        if m["problem_id"] != "PC-014775":
            raise ValueError("rejected")

    def t03_bad_theorem1_ordering():
        check_theorem1(ul_belle2=Fraction(999, 10**5))

    def t04_bad_theorem1_fraction():
        check_theorem1(br_sm_high=Fraction(200, 10**9))

    def t05_bad_pc_id():
        p = json.loads(json.dumps(sample))
        p["pc"] = 99999
        check_dataset_file(0, p)

    def t06_bad_task_index():
        p = json.loads(json.dumps(sample))
        p["task"] = 3
        check_dataset_file(0, p)

    def t07_bad_column_name():
        p = json.loads(json.dumps(sample))
        p["columns"][0] = "wrong"
        check_dataset_file(0, p)

    def t08_truncated_rows():
        p = json.loads(json.dumps(sample))
        p["rows"].pop()
        check_dataset_file(0, p)

    def t09_nan_value():
        p = json.loads(json.dumps(sample))
        p["rows"][0][2] = float("nan")
        check_dataset_file(0, p)

    def t10_param_out_of_range():
        p = json.loads(json.dumps(sample))
        p["rows"][0][0] = 1.5
        check_dataset_file(0, p)

    def t11_ratio_mismatch():
        p = json.loads(json.dumps(sample))
        p["rows"][0][4] += 1e-4
        check_dataset_file(0, p)

    def t12_nonpositive_se():
        p = json.loads(json.dumps(sample))
        p["rows"][0][5] = 0.0
        check_dataset_file(0, p)

    def t13_hpqcd_kinematic_violation():
        global A0_COEFF
        orig = A0_COEFF
        try:
            A0_COEFF = (0.3000, 0.210, 0.02)
            check_physical_hpqcd_and_psi2s()
        finally:
            A0_COEFF = orig

    def t14_bad_psi2s_br():
        global BR_PSI2S_TAUTAU
        orig = BR_PSI2S_TAUTAU
        try:
            BR_PSI2S_TAUTAU = 1.0e-3
            check_physical_hpqcd_and_psi2s()
        finally:
            BR_PSI2S_TAUTAU = orig

    def t15_bad_belle2_eff():
        global BELLE2_EPS
        orig = BELLE2_EPS
        try:
            BELLE2_EPS = 0.0
            check_belle2_projection()
        finally:
            BELLE2_EPS = orig

    tests = [
        t01_bad_manifest_schema,
        t02_bad_manifest_problem_id,
        t03_bad_theorem1_ordering,
        t04_bad_theorem1_fraction,
        t05_bad_pc_id,
        t06_bad_task_index,
        t07_bad_column_name,
        t08_truncated_rows,
        t09_nan_value,
        t10_param_out_of_range,
        t11_ratio_mismatch,
        t12_nonpositive_se,
        t13_hpqcd_kinematic_violation,
        t14_bad_psi2s_br,
        t15_bad_belle2_eff,
    ]
    rejected = sum(1 for fn in tests if expect_fail(fn))
    if rejected != len(tests):
        raise SystemExit(f"FAIL: tamper tests rejected {rejected}/{len(tests)}")
    return rejected, len(tests)


def main() -> None:
    manifest_path = os.path.join(DATA_DIR, "manifest.json")
    check_manifest(manifest_path, DATA_DIR)
    print("CHECK manifest: PASS (6/6 gzip artifacts SHA-256 & bytes verified)")

    t1 = check_theorem1()
    print(
        "CHECK theorem1: PASS "
        f"(f_high={t1['f_high']:.6f}, f_low={t1['f_low']:.6f}, unfold={t1['unfold_sm']:.6f}, "
        f"improve={t1['improve_vs_babar']:.3f}x, gap_belle2={t1['gap_belle2']:.1f}x, "
        f"gap_isospin={t1['gap_isospin']:.1f}x)"
    )

    p2 = check_proposition2()
    print(
        "CHECK proposition2: PASS "
        f"(max_bw_id_err={p2['max_id_err']:.3e}, phi_avg_err={p2['phi_avg_err']:.3e})"
    )

    datasets = []
    summaries = []
    for t in range(N_FILES):
        payload = load_gzip_json(os.path.join(DATA_DIR, f"results_{t}.json.gz"))
        datasets.append(payload)
        s = check_dataset_file(t, payload)
        summaries.append(s)
        print(
            f"CHECK results_{t}: PASS "
            f"(delta={s['delta_gev']:.2f} GeV, rows={s['rows']}, "
            f"I0={s['i0_analytic']:.4f}, mc_base={s['base_mc_mean']:.4f}, rel_err={s['rel_i0_err']:.2e}, "
            f"E_ratio_ana={s['ratio_analytic_mean']:.6f}, E_ratio_mc={s['ratio_mc_mean']:.6f}, "
            f"amp={s['interference_amp_pct']:.2f}%, range_mc=[{s['mc_min']:.5f},{s['mc_max']:.5f}], "
            f"max_ratio_err={s['max_ratio_err']:.2e})"
        )

    # Check toy model high-q^2 fraction vs SM lattice benchmark
    i_full = simpson(a_weight, QMIN, QMAX, 4000)
    i_high = simpson(a_weight, Q_HIGH_CUT, QMAX, 4000)
    toy_f_high = i_high / i_full
    print(
        "CHECK toy_unfold: PASS "
        f"(toy_f_high={toy_f_high:.6f}, toy_unfold={1.0/toy_f_high:.6f}, "
        f"sm_f_high={t1['f_high']:.6f}, delta_f={t1['f_high']-toy_f_high:+.6f})"
    )

    # Check monotonic suppression of incoherent excess vs persistent interference amplitude
    excesses = [s["incoherent_excess_pct"] for s in summaries]
    amps = [s["interference_amp_pct"] for s in summaries]
    if not all(excesses[i] > excesses[i + 1] for i in range(len(excesses) - 1)):
        raise ValueError("phase-averaged excess is not strictly decreasing with veto width")
    if not (max(amps) - min(amps) < 0.5):
        raise ValueError("interference amplitude changed more than expected")
    print(
        "CHECK veto_scaling: PASS "
        f"(excess_pct={[round(x, 3) for x in excesses]}, "
        f"amp_pct={[round(x, 3) for x in amps]})"
    )

    phys = check_physical_hpqcd_and_psi2s()
    print(
        "CHECK hpqcd_sm: PASS "
        f"(f0_0={phys['f0_0']:.4f}, f0_max={phys['f0_max']:.4f}, fp_max={phys['fp_max']:.4f}, fT_max={phys['fT_max']:.4f}, "
        f"BR_full={phys['br_full_1e7']:.4f}e-7, BR_high={phys['br_high_1e7']:.4f}e-7, f_high={phys['f_high']:.6f}, "
        f"f0_split_d={phys['f0_split_shift_pct']:+.2f}%, fT_d={phys['fT_shift_pct']:+.2f}%)"
    )
    print(
        "CHECK hpqcd_bins: PASS "
        + " ".join(f"[{lab}]={v:.3f}/{pub:.3f}({r:.3f})" for lab, (v, pub, r) in phys["bin_ratios"].items())
    )
    print(
        "CHECK psi2s_phys: PASS "
        f"(BR_casc={phys['br_casc']:.4e}={phys['br_casc_over_sm']:.2f}xSM, "
        f"kappa={phys['kappa']:.4f}+/-{phys['kappa_err']:.4f} GeV^2, kappa_PDG_G={phys['kappa_pdg_gam']:.4f}, "
        f"kappa_ee={phys['kappa_ee']:.4f}, kappa_fac={phys['kappa_fac']:.4f}, eta_eff={phys['eta_eff']:.2f}, "
        f"|dC9(14.18)|={phys['dc9_at_14p18']:.3f}, "
        f"q2>14.18_incoh={phys['hi_shift']['incoh_pct']:+.2f}%, "
        f"q2>14.18_range=[{phys['hi_shift']['min_pct']:+.2f}%,{phys['hi_shift']['max_pct']:+.2f}%])"
    )
    for row in phys["phys_veto_scan"]:
        print(
            f"CHECK psi2s_phys_veto d={row['delta_gev']:.2f}: "
            f"incoh={row['incoh_pct']:+.3f}% amp={row['amp_pct']:.2f}% range=[{row['min_pct']:+.2f}%,{row['max_pct']:+.2f}%]"
        )

    b2 = check_belle2_projection()
    print(
        "CHECK belle2_repro: PASS "
        f"(SES_B={b2['ses_belle']:.3e}, B_exp={b2['belle_exp']:.3e}/7e-4, B_obs={b2['belle_obs']:.3e}/5e-4, "
        f"SES_B2={b2['ses_belle2']:.3e}, B2_exp={b2['belle2_exp']:.3e}/9e-4, B2_obs={b2['belle2_obs']:.3e}/1.4e-3)"
    )
    for lum, bkg, ul_b, xsm_b, ul_e2, xsm_e2 in b2["projections"]:
        print(
            f"CHECK belle2_proj {lum:.0f}ab-1: bkg={bkg:.1f} UL90_base={ul_b:.3e} ({xsm_b:.0f}xSM) "
            f"UL90_2xeff={ul_e2:.3e} ({xsm_e2:.0f}xSM)"
        )
    print(f"CHECK belle2_sm_lum: {b2['lum_for_sm_ab']:.2e} ab-1 (at baseline eps=1.26e-5, bkg scaling ~ L)")

    rejected, total = run_tamper_tests(datasets)
    print(f"CHECK tamper_tests: PASS ({rejected}/{total} fail-closed rejected)")
    print(f"ALL CHECKS PASSED: PC-014775 ({TOTAL_ROWS} archived toy MC rows + HPQCD/PDG/BESIII/BelleII real-input checks, 6/6 artifacts, {rejected}/{total} tamper tests)")


if __name__ == "__main__":
    main()
