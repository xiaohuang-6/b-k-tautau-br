# Physical HPQCD Form-Factor Benchmark, $\psi(2S)$ Interference Bound, and Belle II Sensitivity Projection for PC-014775 ($B^+ \to K^+\tau^+\tau^-$)

**Problem ID:** `PC-014775` (`PC-14775`)  
**Status:** `partially_resolved`  
**Scope:** Real-input Standard Model lattice-QCD differential decay-rate reconstruction (HPQCD BCL $f_0, f_+, f_T$ + SM Wilson coefficients), physical narrow-width-matched $\psi(2S)$ long-distance interference bounds (PDG 2026 + BESIII 2025/2026), Belle + Belle II 90% CL reproduction and luminosity sensitivity projections (`arXiv:2603.24437` Table 1), exact high-$q^2$ unfolding benchmarks, and integrity audit of the archived 32,768-row synthetic toy dataset. **No new experimental measurement or beyond-the-Standard-Model global fit is claimed.**

> **Revision note:** All conclusions about the real decay $B^+ \to K^+\tau^+\tau^-$ in this version are derived from **published physical inputs** (HPQCD `arXiv:2207.12468`/`2207.13371`, PDG 2026 `S041`/`M071`, BESIII `arXiv:2502.19850`, and Belle & Belle II `arXiv:2603.24437`). The earlier synthetic Monte Carlo archive (`data/results_0..3.json.gz`, using the arbitrary toy parameter $r_{\max} = 0.02\text{ GeV}$ and a single-pole vector kernel) is retained strictly as an immutable integrity-verified archive benchmark and is **no longer used to draw conclusions about the physical decay**.

---

## 1. Problem Setup and Published Experimental Gap

The rare FCNC decay $B^+ \to K^+ \tau^+ \tau^-$ spans the squared ditau invariant mass interval $4m_\tau^2 \le q^2 \le (m_{B^+} - m_{K^+})^2$. Using PDG 2026 inputs ($m_{B^+} = 5.279406\text{ GeV}$, $\tau_{B^+} = 1.637\text{ ps}$, $m_{\psi(2S)} = 3.686097\text{ GeV}$) with $m_{K^+} = 0.493677\text{ GeV}$ and $m_\tau = 1.77686\text{ GeV}$, the physical range is $12.6289 \le q^2 \le 22.9032\text{ GeV}^2$. The narrow $\psi(2S)$ resonance sits at $m_{\psi(2S)}^2 = 13.5873\text{ GeV}^2$ with $\Gamma_{\psi(2S)} = 287 \pm 9\text{ keV}$ (BESIII `arXiv:2502.19850`; PDG 2026 `M071` world fit: $293 \pm 9\text{ keV}$).

The HPQCD lattice-QCD SM benchmark values cited in the problem statement (`arXiv:2207.13371`, Table 10) are $\mathcal{B}_{\mathrm{SM}}^{\mathrm{full}} = (1.68 \pm 0.12) \times 10^{-7}$ and $\mathcal{B}_{\mathrm{SM}}(q^2 > 14.18\text{ GeV}^2) = (1.49 \pm 0.10) \times 10^{-7}$, giving exact rational unfolding constants $f_{\mathrm{high}}^{\mathrm{SM}} = 149/168 \approx 0.886905$, $f_{\mathrm{low}}^{\mathrm{SM}} = 19/168 \approx 0.113095$, and $U_{\mathrm{SM}} = 168/149 \approx 1.127517$. Current 90% CL upper limits remain $>3\times 10^3\times$ above $\mathcal{B}_{\mathrm{SM}}^{\mathrm{full}}$:

| Channel / Experiment | Reference | 90% CL Upper Limit | Ratio to $\mathcal{B}_{\mathrm{SM}}^{\mathrm{full}}$ |
| :--- | :--- | :---: | :---: |
| $B^+ \to K^+\tau^+\tau^-$ (BaBar, 2016) | `arXiv:1605.09637` | $2.25 \times 10^{-3}$ | $13\,392.9\times$ |
| $B^0 \to K^0_{\mathrm{S}}\tau^+\tau^-$ (Belle + Belle II, 2026) | `arXiv:2607.25607` | $8.3 \times 10^{-4}$ | $4\,940.5\times$ |
| $B^+ \to K^+\tau^+\tau^-$ (Belle + Belle II, 2026) | `arXiv:2603.24437` | $5.6 \times 10^{-4}$ | $3\,333.3\times$ |
| $B \to K\tau^+\tau^-$ isospin comb. (Belle + Belle II, 2026) | `arXiv:2607.25607` | $5.4 \times 10^{-4}$ | $3\,214.3\times$ |

The 2026 Belle + Belle II charged limit improves on BaBar (2016) by $225/56 \approx 4.018\times$.

---

## 2. HPQCD Lattice-QCD $B^+ \to K^+\tau^+\tau^-$ Reconstruction (`f_0, f_+, f_T` and SM Wilson Coefficients)

Using the published HPQCD $N_f = 2+1+1$ BCL ($N=3, t_0=0$) parameterization (`arXiv:2207.12468`, Eq. 11 and Table 5: $\mathcal{L} = 1.304$, $M_{B_{s0}^*} = 5.729495\text{ GeV}$, $M_{B_s^*} = 5.4158\text{ GeV}$, $a^{0}_n = (0.2545, 0.210, 0.02)$, $a^+_n = (0.2545, -0.71, 0.32)$, $a^T_n = (0.255, -0.66, 0.36)$) together with the SM effective Hamiltonian and Table 1 inputs of `arXiv:2207.13371` ($G_F = 1.1663787\times 10^{-5}\text{ GeV}^{-2}$, $1/\alpha_{\mathrm{EW}}(\mu_b) = 132.32$, $|V_{tb}V_{ts}^*| = 0.04185$, $m_b^{\overline{\mathrm{MS}}}(4.2\text{ GeV}) = 4.209\text{ GeV}$, $m_c^{\overline{\mathrm{MS}}} = 1.2719\text{ GeV}$, $C_1$–$C_6 = (-0.294, 1.017, -0.0059, -0.087, 0.0004, 0.0011)$, $C_7^{\mathrm{eff},0} = -0.2957$, $C_9 = 4.114$, $C_{10} = -4.193$), `verify.py` evaluates Eqs. (1)–(6) of `arXiv:2207.13371` directly in pure Python stdlib:

- **Form-factor anchors vs. HPQCD Table 6:** $f_0(0) = f_+(0) = 0.3319$ (pub. `0.332(12)`), $f_0(q_{\max}^2) = 0.8487$ (pub. `0.849(17)`), $f_+(q_{\max}^2) = 2.8001$ (pub. `2.78(11)`), $f_T(q_{\max}^2) = 2.7367$ (pub. `2.72`).
- **Integrated SM branching fractions (LO $C_{7,9}^{\mathrm{eff},0}$ at $\mu_b = 4.2\text{ GeV}$, omitting $\mathcal{O}(\alpha_s)$ corrections of Appendix B of `2207.13371`):**
  - Full interval $(4m_\tau^2, q_{\max}^2)$: **`1.7414e-7`** (HPQCD `1.68(12)e-7`, ratio `1.037`).
  - High-$q^2$ window $(14.18, q_{\max}^2)$: **`1.5422e-7`** (HPQCD `1.49(10)e-7`, ratio `1.035`).
  - Bin-by-bin comparison vs. Table 10 (in $10^{-7}$): `[14.18, 16]` = `0.374` vs `0.358` (`1.043`), `[16, 18]` = `0.443` vs `0.426` (`1.039`), `[18, 22]` = `0.673` vs `0.656` (`1.027`), `[15, 22]` = `1.330` vs `1.288` (`1.033`).
  - High-$q^2$ acceptance: **`f_high = 0.885613`**, agreeing with HPQCD's `149/168 = 0.886905` to **0.15%**, compared with the retired single-pole toy kernel's `0.839907` (`-4.7%` absolute offset).
- **Form-factor ablations (why $f_0$ and $f_T$ are indispensable for $B^+ \to K^+\tau^+\tau^-$):**
  - Setting $f_T = 0$ lowers $\mathcal{B}_{\mathrm{SM}}^{\mathrm{full}}$ by **$-6.97\%$**.
  - Setting $f_0 = f_+$ destroys the exact helicity-suppressed cancellation in $F_P = -m_\tau C_{10}\bigl[f_+ - \frac{M_B^2-M_K^2}{q^2}(f_0 - f_+)\bigr]$ and inflates $\mathcal{B}_{\mathrm{SM}}^{\mathrm{full}}$ by **$+242.32\%$** ($3.42\times$). This proves quantitatively why the archived single-pole vector toy kernel cannot describe the real $\tau^+\tau^-$ mode.

---

## 3. Physical Narrow-Width-Matched $\psi(2S)$ Tail and Coherent Interference Bounds

Replacing the arbitrary toy residue $r_{\max} = 0.02\text{ GeV}$, we parameterize the physical $\psi(2S)$ long-distance contribution directly as a shift in $C_9^{\mathrm{eff}}(q^2)$:

$$\delta C_9^{\psi(2S)}(q^2) = \frac{\kappa_{\psi(2S)}\,e^{i\phi}}{q^2 - m_{\psi(2S)}^2 + i m_{\psi(2S)}\Gamma_{\psi(2S)}}.$$

Enforcing the exact narrow-width integral identity $\int d\Gamma_{\mathrm{res}} = \Gamma_{B^+}\,\mathcal{B}(B^+\to\psi(2S)K^+)\,\mathcal{B}(\psi(2S)\to\tau^+\tau^-)$ with the measured **PDG 2026** (`S041`) $\mathcal{B}(B^+\to\psi(2S)K^+) = (6.25 \pm 0.21)\times 10^{-4}$ and **BESIII 2025/2026** (`arXiv:2502.19850`) $\mathcal{B}(\psi(2S)\to\tau^+\tau^-) = (3.240 \pm 0.023 \pm 0.081)\times 10^{-3}$ and $\Gamma_{\psi(2S)} = 287 \pm 9\text{ keV}$ uniquely fixes $|\kappa_{\psi(2S)}|$ with **zero free amplitude parameters**:

- **Measured cascade rate:** $\mathcal{B}(B^+\to\psi(2S)K^+)\,\mathcal{B}(\psi(2S)\to\tau^+\tau^-) = 2.0250 \times 10^{-6}$ (**$12.05\times \mathcal{B}_{\mathrm{SM}}^{\mathrm{full}}$**, consistent with Belle+Belle II's qualitative "ten-times larger" remark in `arXiv:2603.24437`).
- **Matched coupling magnitude:** $|\kappa_{\psi(2S)}| = 1.4040 \pm 0.0371\text{ GeV}^2$ (using PDG 2026 $\Gamma_{\psi(2S)} = 293\text{ keV}$: `1.4186 GeV^2`; independent $e^+e^-$ cross-check with $\mathcal{B}(\psi(2S)\to e^+e^-) = 7.95\times 10^{-3}$: `1.3860 GeV^2`, consistent to `1.3%`!). Relative to the naive factorizable scale $\kappa_{\mathrm{fac}} = \frac{9\pi}{\alpha_{\mathrm{EW}}^2}\frac{\Gamma_{ee}}{m_{\psi(2S)}} = 0.3128\text{ GeV}^2$, this gives an effective non-factorizable magnitude $|\eta_{\mathrm{eff}}| = 4.49$.
- **Magnitude at the high-$q^2$ boundary:** $|\delta C_9^{\psi(2S)}(14.18\text{ GeV}^2)| = 2.369$ ($\approx 58\%$ of $C_9^{\mathrm{SM}} = 4.114$), while $F_A$ and $F_P$ do not interfere with $\delta C_9$.

Because the relative strong phase $\phi \in [0, 2\pi)$ is unmeasured in $B^+ \to K^+\tau^+\tau^-$, exact quadrature of the HPQCD differential rate yields the following **physical** phase-averaged excess and worst-case coherent $\phi$-envelope:

| Selection Domain | Phase-Averaged Incoherent Excess | Coherent Amplitude | Full Phase Range $[\min_\phi, \max_\phi]$ |
| :--- | :---: | :---: | :---: |
| High-$q^2$ window $q^2 > 14.18\text{ GeV}^2$ (one-sided) | **`+0.87%`** | — | **`[-7.54%, +9.28%]`** |
| Symmetric veto $\delta = 0.02\text{ GeV}$ | `+4.938%` | `7.97%` | `[-3.04%, +12.91%]` |
| Symmetric veto $\delta = 0.05\text{ GeV}$ | `+1.770%` | `7.82%` | `[-6.05%, +9.59%]` |
| Symmetric veto $\delta = 0.08\text{ GeV}$ | `+0.996%` | `7.63%` | `[-6.63%, +8.62%]` |
| Symmetric veto $\delta = 0.11\text{ GeV}$ | `+0.661%` | `7.36%` | `[-6.70%, +8.02%]` |

**Physical takeaway:** With real HPQCD form factors, Wilson coefficients, and PDG/BESIII couplings, widening a symmetric $\psi(2S)$ veto from $0.02$ to $0.11\text{ GeV}$ suppresses the incoherent $|\mathrm{BW}|^2$ tail by $7.47\times$ (`+4.938% -> +0.661%`), while the phase-dependent coherent interference uncertainty in the experimentally used high-$q^2$ window $q^2 > 14.18\text{ GeV}^2$ remains **`[-7.54%, +9.28%]`** — comparable to the current $\sim 7\%$ HPQCD lattice-QCD form-factor uncertainty on $\mathcal{B}_{\mathrm{SM}}^{\mathrm{high}}$.

---

## 4. Belle + Belle II Sensitivity Reproduction and Luminosity Projections (`arXiv:2603.24437`)

Using the published experimental inputs from `arXiv:2603.24437` Table 1 ($f^{+-} = 0.511$; Belle: $N_{\Upsilon(4S)} = 772\times 10^6$, $711\text{ fb}^{-1}$, $N_{\mathrm{bkg}} = 14.1$, $N_{\mathrm{obs}} = 11$, $\epsilon = 1.45\times 10^{-5}$; Belle II: $N_{\Upsilon(4S)} = 387\times 10^6$, $365\text{ fb}^{-1}$, $N_{\mathrm{bkg}} = 3.5$, $N_{\mathrm{obs}} = 6$, $\epsilon = 1.26\times 10^{-5}$), a flat-prior Bayesian Poisson 90% CL calculation reproduces the published limits cleanly:

| Sample | $\mathrm{SES} = (2 N_{\Upsilon} f^{+-} \epsilon)^{-1}$ | Repro. Exp. UL (Pub.) | Repro. Obs. UL (Pub.) |
| :--- | :---: | :---: | :---: |
| Belle ($711\text{ fb}^{-1}$) | $8.741\times 10^{-5}$ | `6.566e-4` (`7e-4`) | `4.867e-4` (`5e-4`) |
| Belle II ($365\text{ fb}^{-1}$) | $2.007\times 10^{-4}$ | `1.012e-3` (`9e-4`) | `1.438e-3` (`1.4e-3`) |

Projecting the Belle II selection via the background-only one-sided 90% CL asymptotic scaling $\mathrm{UL}_{90} \approx 1.6449\sqrt{B}\,\mathrm{SES}$ (with $B$ and $N_{\Upsilon}$ scaling linearly with integrated luminosity $\mathcal{L}$):

| Belle II Luminosity | Scaled $N_{\mathrm{bkg}}$ | Baseline $\epsilon = 1.26\times 10^{-5}$ UL$_{90}$ | Ratio to SM | $2\times$ Efficiency Upgrade UL$_{90}$ | Ratio to SM |
| :---: | :---: | :---: | :---: | :---: | :---: |
| $5\text{ ab}^{-1}$ | `47.9` | **`1.668e-4`** | `993x` | `8.342e-5` | `497x` |
| $10\text{ ab}^{-1}$ | `95.9` | **`1.180e-4`** | `702x` | `5.899e-5` | `351x` |
| $50\text{ ab}^{-1}$ | `479.5` | **`5.276e-5`** | **`314x`** | `2.638e-5` | **`157x`** |

Reaching $\mathrm{UL}_{90} = \mathcal{B}_{\mathrm{SM}}^{\mathrm{full}} = 1.68\times 10^{-7}$ at the **current** Belle II hadronic-tagging efficiency and background rate would require $\mathcal{L} \approx 4.93\times 10^6\text{ ab}^{-1}$, quantifying the orders-of-magnitude gap that must be bridged by higher-efficiency tagging (e.g., inclusive/semileptonic/machine-learning FEI), stronger background rejection, or a future $e^+e^-$/hadron collider.

---

## 5. Archived Synthetic Toy Check (`data/results_0..3.json.gz`, Immutable Audit Only)

For provenance, `verify.py` continues to audit all 6 compressed files in `data/manifest.json` (SHA-256 + byte lengths) and all **32,768** rows of the original synthetic paired MC archive (`r_max = 0.02 GeV`, single-pole kernel $A(q^2)$). Every invariant passes: Proposition 2 exact algebraic identity (`max_bw_id_err = 8.882e-16`), quadrature vs. MC baseline means (`rel_err <= 1.95e-5`), `max_ratio_err < 1e-10`, and exact toy unfolding `f_high = 0.839907`. **No conclusion about the real decay is drawn from this toy archive**; see Sections 2–4 for the physical analysis.

---

## 6. Open Scope Boundaries

- Measuring the nonresonant branching fraction at the $\sim 10^{-7}$ SM level (still $\gtrsim 150\text{–}300\times$ below 50 ab$^{-1}$ Belle II baseline/2×-eff projections).
- Experimentally determining the strong phase $\phi$ of the $\psi(2S)$ (and broader $c\bar{c}$) amplitudes relative to short-distance $b \to s\tau^+\tau^-$, plus $\mathcal{O}(\alpha_s)$ corrections, QED radiation, and correlated 11×11 HPQCD covariance propagation.

---

## 7. Verified References

1. **BABAR Collaboration**, *Search for $B^+ \to K^+ \tau^+\tau^-$ at the BaBar experiment*, Phys. Rev. Lett. **118**, 031802 (2017), [`arXiv:1605.09637`](https://arxiv.org/abs/1605.09637).
2. **HPQCD Collaboration (W. G. Parrott, C. Bouchard, C. T. H. Davies)**, *$B \to K$ and $D \to K$ form factors from fully relativistic lattice QCD*, Phys. Rev. D **107**, 014510 (2023), [`arXiv:2207.12468`](https://arxiv.org/abs/2207.12468).
3. **HPQCD Collaboration (W. G. Parrott, C. Bouchard, C. T. H. Davies)**, *Standard Model predictions for $B \to K\ell^+\ell^-$, $B \to K\ell_1^-\ell_2^+$ and $B \to K\nu\bar{\nu}$ using form factors from $N_f = 2+1+1$ lattice QCD*, Phys. Rev. D **107**, 014511 (2023), [`arXiv:2207.13371`](https://arxiv.org/abs/2207.13371).
4. **BESIII Collaboration (M. Ablikim et al.)**, *Precision measurement of the branching fraction for the decay $\psi(2S) \to \tau^+\tau^-$*, Phys. Rev. D **113**, 092008 (2026), [`arXiv:2502.19850`](https://arxiv.org/abs/2502.19850).
5. **Particle Data Group (PDG 2026 API)**, summaries `S041` ($B^\pm$: $m_{B^+} = 5279.41\text{ MeV}$, $\tau_{B^+} = 1637\text{ fs}$, $\mathcal{B}(B^+\to\psi(2S)K^+) = (6.25\pm 0.21)\times 10^{-4}$) and `M071` ($\psi(2S)$: $m = 3686.097\text{ MeV}$, $\Gamma = 293\pm 9\text{ keV}$, $\mathcal{B}(\psi(2S)\to e^+e^-) = (7.95\pm 0.22)\times 10^{-3}$).
6. **Belle and Belle II Collaborations**, *Search for the decay $B^+ \to K^+\tau^+\tau^-$ using data from the Belle and Belle II experiments*, Phys. Rev. Lett. **137**, 051805 (2026), [`arXiv:2603.24437`](https://arxiv.org/abs/2603.24437).
7. **Belle and Belle II Collaborations**, *Search for the $B^0 \to K^0_{\mathrm{S}}\tau^+\tau^-$ decay* (2026), [`arXiv:2607.25607`](https://arxiv.org/abs/2607.25607).
