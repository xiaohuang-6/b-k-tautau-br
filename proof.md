# Partial Result and Quantitative Audit for PC-014775: Nonresonant Branching Fraction for $B^+ \to K^+\tau^+\tau^-$

**Problem ID:** `PC-014775` (`PC-14775`)  
**Status:** `partially_resolved`  
**Scope:** Exact experimental-vs-Standard-Model gap arithmetic, high-$q^2$ unfolding benchmarks, analytic Breit–Wigner $\psi(2S)$ tail and phase-interference scaling outside invariant-mass vetoes, and a full machine-verified audit of the 32,768-row paired synthetic Monte Carlo dataset. **No new experimental measurement or beyond-the-Standard-Model global fit is claimed.**

---

## 1. Problem Setup and Kinematic Domain

The rare flavor-changing neutral-current decay $B^+ \to K^+ \tau^+ \tau^-$ is parameterized by the squared ditau invariant mass $q^2 = (p_{\tau^+} + p_{\tau^-})^2$ across the physical interval

$$4 m_\tau^2 \le q^2 \le (m_{B^+} - m_{K^+})^2.$$

Using standard particle masses ($m_{B^+} = 5.27934\text{ GeV}$, $m_{K^+} = 0.493677\text{ GeV}$, $m_\tau = 1.77686\text{ GeV}$), the physical range is approximately $12.63 \le q^2 \le 22.90\text{ GeV}^2$. The narrow charmonium cascade $B^+ \to \psi(2S) K^+$ followed by $\psi(2S) \to \tau^+\tau^-$ sits at $m_{\psi(2S)} = 3.686\text{ GeV}$ ($m_{\psi(2S)}^2 \approx 13.59\text{ GeV}^2$) with total width $\Gamma_{\psi(2S)} \approx 0.30\text{ MeV}$ ($\Gamma/2 = 0.00015\text{ GeV}$).

The benchmark lattice-QCD Standard Model (SM) short-distance nonresonant branching fraction cited in the problem statement is

$$\mathcal{B}_{\mathrm{SM}}^{\mathrm{full}} = (1.68 \pm 0.12) \times 10^{-7} \quad \bigl(4m_\tau^2 \le q^2 \le (m_{B^+}-m_{K^+})^2\bigr),$$

$$\mathcal{B}_{\mathrm{SM}}^{\mathrm{high}} = (1.49 \pm 0.10) \times 10^{-7} \quad \bigl(q^2 > 14.18\text{ GeV}^2\bigr).$$

---

## 2. Theorem 1: High-$q^2$ Unfolding Benchmark and Experimental-vs-SM Gap

**Statement.** From the benchmark SM branching fractions and the published 90% confidence-level (CL) experimental upper limits:

1. **Exact SM acceptance and unfolding factors:** The high-$q^2$ window $q^2 > 14.18\text{ GeV}^2$ captures
   $$f_{\mathrm{high}}^{\mathrm{SM}} = \frac{1.49}{1.68} = \frac{149}{168} \approx 0.886905 \quad (88.69\%),$$
   leaving $f_{\mathrm{low}}^{\mathrm{SM}} = 19/168 \approx 0.113095$ ($11.31\%$, or $0.19 \times 10^{-7}$) in the threshold interval $4m_\tau^2 \le q^2 \le 14.18\text{ GeV}^2$. The corresponding SM unfolding multiplier from the high-$q^2$ window to the full ditau phase space is
   $$U_{\mathrm{SM}} = \frac{168}{149} \approx 1.127517.$$

2. **Verified 90% CL experimental upper limits vs. SM prediction:**

   | Channel / Experiment | Reference | 90% CL Upper Limit | Ratio to $\mathcal{B}_{\mathrm{SM}}^{\mathrm{full}}$ |
   | :--- | :--- | :---: | :---: |
   | $B^+ \to K^+\tau^+\tau^-$ (BaBar, 2016) | arXiv:1605.09637 | $2.25 \times 10^{-3}$ | $13\,392.9\times$ |
   | $B^0 \to K^0_{\mathrm{S}}\tau^+\tau^-$ (Belle + Belle II, 2026) | arXiv:2607.25607 | $8.3 \times 10^{-4}$ | $4\,940.5\times$ |
   | $B^+ \to K^+\tau^+\tau^-$ (Belle + Belle II, 2026) | arXiv:2603.24437 | $5.6 \times 10^{-4}$ | $3\,333.3\times$ |
   | $B \to K\tau^+\tau^-$ isospin comb. (Belle + Belle II, 2026) | arXiv:2607.25607 | $5.4 \times 10^{-4}$ | $3\,214.3\times$ |

   The 2026 Belle + Belle II charged-channel limit improves upon BaBar (2016) by a factor of
   $$\frac{2.25 \times 10^{-3}}{5.6 \times 10^{-4}} = \frac{225}{56} \approx 4.018\times.$$

**Implication for `PC-014775`.** Current direct experimental sensitivity remains more than three orders of magnitude above the SM expectation ($> 3.2 \times 10^3 \times \mathcal{B}_{\mathrm{SM}}^{\mathrm{full}}$ even after isospin combination). Therefore, **whether the true nonresonant branching fraction agrees with or modestly exceeds the SM prediction cannot yet be resolved from existing data.** All arithmetic is verified in exact Python `Fraction` arithmetic by `verify.py`.

---

## 3. Proposition 2: Exact Breit–Wigner Tail and Interference Envelope Outside a $\psi(2S)$ Veto

To quantify how a narrow $\psi(2S)$ charmonium amplitude contaminates the nonresonant $q^2$ spectrum outside a symmetric invariant-mass veto $|z| > \delta$ (where $z = \sqrt{q^2} - m_{\psi(2S)}$), consider the normalized amplitude ratio in `data/solve.cpp.gz`:

$$M(z; r, \phi) = 1 + \frac{r e^{i\phi}}{z + i\gamma}, \qquad r \in [0, r_{\max}],\quad \phi \in [0, 2\pi),\quad \gamma = \frac{\Gamma_{\psi(2S)}}{2} = 0.00015\text{ GeV}.$$

**Exact algebraic identity.** Taking the squared modulus gives

$$R(z; r, \phi) \equiv |M(z; r, \phi)|^2 = 1 + \frac{2r(z\cos\phi + \gamma\sin\phi)}{z^2 + \gamma^2} + \frac{r^2}{z^2 + \gamma^2}.$$

Two exact consequences follow immediately:

1. **Pointwise phase envelope:** By Cauchy–Schwarz on $(z, \gamma) \cdot (\cos\phi, \sin\phi)$,
   $$\left(1 - \frac{r}{\sqrt{z^2 + \gamma^2}}\right)^2 \le R(z; r, \phi) \le \left(1 + \frac{r}{\sqrt{z^2 + \gamma^2}}\right)^2.$$

2. **Phase-averaged positivity (incoherent excess):** Averaging uniformly over $\phi \in [0, 2\pi)$ kills the linear interference term identically, yielding
   $$\langle R(z; r, \phi) \rangle_\phi = 1 + \frac{r^2}{z^2 + \gamma^2} \ge 1.$$
   Integrating over the vetoed domain $\Omega_\delta = [q_{\min}, q_{\max}] \setminus \{|z| \le \delta\}$ weighted by the baseline phase-space density $A(q^2)$ yields the integrated ratio

   $$\mathcal{R}(\delta; r, \phi) = 1 + 2r \frac{I_{\mathrm{odd}}(\delta)}{I_0(\delta)} \cos\phi + 2r\gamma \frac{I_{\mathrm{BW}}(\delta)}{I_0(\delta)} \sin\phi + r^2 \frac{I_{\mathrm{BW}}(\delta)}{I_0(\delta)},$$

   where
   $$I_0(\delta) = \frac{1}{\Delta q^2}\int_{\Omega_\delta} A(q^2)\,dq^2, \qquad I_{\mathrm{BW}}(\delta) = \frac{1}{\Delta q^2}\int_{\Omega_\delta} \frac{A(q^2)}{z^2 + \gamma^2}\,dq^2, \qquad I_{\mathrm{odd}}(\delta) = \frac{1}{\Delta q^2}\int_{\Omega_\delta} \frac{z\,A(q^2)}{z^2 + \gamma^2}\,dq^2.$$

   For uniform independent $(u, v) \in [0,1]^2$ with $r = r_{\max} u$ and $\phi = 2\pi v$, we have $\mathbb{E}[r^2] = r_{\max}^2 / 3$ and therefore:
   - **Expected (phase-averaged) ratio:**
     $$\mathbb{E}[\mathcal{R}(\delta)] = 1 + \frac{r_{\max}^2}{3}\,\frac{I_{\mathrm{BW}}(\delta)}{I_0(\delta)},$$
     which is dominated by the near-pole tail $|z| \sim \delta$ and therefore drops sharply as $O(1/\delta)$ when the veto half-width $\delta$ increases.
   - **Worst-case coherent interference amplitude (at $r = r_{\max}$):**
     $$\mathrm{Amp}(\delta) = 2 r_{\max} \sqrt{\left(\frac{I_{\mathrm{odd}}(\delta)}{I_0(\delta)}\right)^2 + \gamma^2 \left(\frac{I_{\mathrm{BW}}(\delta)}{I_0(\delta)}\right)^2}.$$
     Because $z / (z^2 + \gamma^2)$ decays slowly as $1/z$ across the broad high-$q^2$ region above the resonance, $I_{\mathrm{odd}}(\delta)$ receives its main weight *away* from the veto boundary and remains nearly insensitive to widening $\delta$.

---

## 4. Theorem 3: Independent Quadrature Check and Audit of the 32,768-Row Synthetic Dataset

The archived simulation `data/solve.cpp.gz` implements the single-pole vector phase-space kernel

$$A(q^2) = \bigl[(22.87 - q^2)(33.33 - q^2)\bigr]^{3/2} \sqrt{1 - \frac{12.63}{q^2}} \left(1 + \frac{6.315}{q^2}\right) \left(1 - \frac{q^2}{28.4}\right)^{-2}$$

on $q^2 \in [12.64, 22.87]\text{ GeV}^2$ with $\psi(2S)$ parameters $m_{\psi(2S)} = 3.686\text{ GeV}$, $\gamma = 0.00015\text{ GeV}$, $r_{\max} = 0.02\text{ GeV}$, and four veto half-widths $\delta_t = 0.02 + 0.03 t\text{ GeV}$ ($t = 0,1,2,3$). Each file `results_t.json.gz` contains $8\,192$ rows (32,768 total), each row being the paired Monte Carlo mean over $N = 131\,072$ generated events.

Independent pure-Python Simpson quadrature ($n = 4\,000$ subintervals per segment) matches the Monte Carlo archive across all four tasks:

| Task | Veto $\delta$ (GeV) | Analytic $I_0(\delta)$ | MC $\langle\text{baseline}\rangle$ | Rel. Diff | Analytic $\mathbb{E}[\mathcal{R}]$ | MC $\langle\text{ratio}\rangle$ | Incoherent Excess | Interference Amp. | Analytic $[\min,\max]$ | MC $[\min,\max]$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 0 | 0.02 | 2760.4396 | 2760.4934 | $1.95\times 10^{-5}$ | 1.011137 | 1.011656 | $+1.114\%$ | $11.322\%$ | $[0.9202, 1.1466]$ | $[0.9198, 1.1464]$ |
| 1 | 0.05 | 2609.2934 | 2609.3411 | $1.83\times 10^{-5}$ | 1.004034 | 1.004609 | $+0.403\%$ | $11.280\%$ | $[0.8993, 1.1249]$ | $[0.8994, 1.1248]$ |
| 2 | 0.08 | 2463.4298 | 2463.4311 | $5.52\times 10^{-7}$ | 1.002291 | 1.002399 | $+0.229\%$ | $11.180\%$ | $[0.8951, 1.1187]$ | $[0.8954, 1.1179]$ |
| 3 | 0.11 | 2327.6062 | 2327.6496 | $1.87\times 10^{-5}$ | 1.001536 | 1.001599 | $+0.154\%$ | $10.955\%$ | $[0.8951, 1.1142]$ | $[0.8952, 1.1135]$ |

**Key quantitative findings:**

1. **Differential suppression of incoherent vs. coherent $\psi(2S)$ leakage:** Widening the invariant-mass veto by a factor of $5.5\times$ (from $0.02$ to $0.11\text{ GeV}$) suppresses the phase-averaged incoherent tail excess by a factor of **$7.25\times$** (from $+1.114\%$ to $+0.154\%$), whereas the worst-case coherent interference amplitude drops by only **$0.37$ percentage points** (from $11.322\%$ to $10.955\%$). Thus, a narrow-resonance mass veto alone controls $|\mathrm{BW}|^2$ leakage but **does not suppress the phase-dependent interference uncertainty** unless the relative strong phase $\phi$ and residue $r$ are constrained independently.
2. **Comparison of toy-model and lattice-QCD high-$q^2$ unfolding factors:** The toy vector kernel gives
   $$f_{\mathrm{high}}^{\mathrm{toy}} = \frac{\int_{14.18}^{22.87} A(q^2)\,dq^2}{\int_{12.64}^{22.87} A(q^2)\,dq^2} = 0.839907 \quad (U_{\mathrm{toy}} = 1.190608),$$
   which is $0.0470$ below the SM lattice-QCD benchmark $f_{\mathrm{high}}^{\mathrm{SM}} = 0.886905$ ($U_{\mathrm{SM}} = 1.127517$). This difference reflects the physical omissions of the toy kernel: it retains only a single vector-pole factor with $m_{\mathrm{pole}}^2 = 28.4\text{ GeV}^2$ (closer to $m_{B^*}^2$ than $m_{B_s^*}^2 \approx 29.33\text{ GeV}^2$) and omits the scalar form factor $f_0(q^2)$ (which enters with $m_\tau^2/q^2$ weight through $C_{10}$), the tensor form factor $f_T(q^2)$, and the full $C_7, C_9, C_{10}$ Wilson-coefficient structure.
3. **Dataset integrity:** Across all 32,768 rows in `results_0.json.gz`–`results_3.json.gz`, there are 0 non-finite entries, 0 out-of-range parameters, 0 non-positive observables, and $\max |\text{variant}/\text{baseline} - \text{ratio}| < 10^{-10}$.

---

## 5. Open Scope Boundaries

The following remain explicitly **open** and are not claimed here:

- Measuring the nonresonant $B^+ \to K^+\tau^+\tau^-$ branching fraction at the $\sim 10^{-7}$ SM level (requiring $\gtrsim 3\times 10^3$ stronger sensitivity than current 90% CL upper limits).
- Determining the physical residue and strong phase of the $\psi(2S)$ (and broader $c\bar{c}$) long-distance amplitudes relative to the short-distance $b \to s\tau^+\tau^-$ amplitude.
- Performing a full lattice-QCD form-factor fit with correlated $f_+, f_0, f_T$ uncertainties, QED radiative corrections, and detector-level efficiency unfolding.

---

## 6. Verified References

1. **The BABAR Collaboration**, *Search for $B^+ \to K^+ \tau^+\tau^-$ at the BaBar experiment*, Phys. Rev. Lett. **118**, 031802 (2017), [arXiv:1605.09637](https://arxiv.org/abs/1605.09637). (Direct upper limit $\mathcal{B}(B^+ \to K^+\tau^+\tau^-) < 2.25 \times 10^{-3}$ at 90% CL.)
2. **The Belle and Belle II Collaborations**, *Search for the decay $B^+ \to K^+ \tau^+ \tau^-$ using data from the Belle and Belle II experiments*, Phys. Rev. Lett. **137**, 051805 (2026), [arXiv:2603.24437](https://arxiv.org/abs/2603.24437). (Direct upper limit $\mathcal{B}(B^+ \to K^+\tau^+\tau^-) < 0.56 \times 10^{-3}$ at 90% CL.)
3. **The Belle and Belle II Collaborations**, *Search for the $B^0 \to K^0_{\mathrm{S}} \tau^+ \tau^-$ decay* (2026), [arXiv:2607.25607](https://arxiv.org/abs/2607.25607). (Neutral-mode limit $< 8.3 \times 10^{-4}$ and isospin-combined limit $< 5.4 \times 10^{-4}$ at 90% CL.)
4. **L. Gärtner** (for the Belle II Collaboration), *Measurements of electroweak penguin B decays with missing energy at Belle and Belle II*, ICHEP 2026 proceedings, [arXiv:2609.37146](https://arxiv.org/abs/2609.37146).
5. **X. Shi**, *New results from electron-positron heavy-flavor factories*, ICHEP 2026 proceedings, [arXiv:2610.17653](https://arxiv.org/abs/2610.17653).
