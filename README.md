# PC-014775: HPQCD Lattice-QCD Benchmark, Physical $\psi(2S)$ Interference Bound, and Belle II Sensitivity Projection for $B^+ \to K^+\tau^+\tau^-$

Partial, machine-verified contribution to Physics Commons problem **`PC-014775`** (*Nonresonant branching fraction for $B^+ \to K^+\tau^+\tau^-$*).

## Summary of Verified Results

1. **HPQCD lattice-QCD SM reconstruction (`arXiv:2207.12468` Table 5 + `arXiv:2207.13371` Table 1 & Eqs. 1–6):**
   - Pure-stdlib BCL ($N=3, t_0=0$) evaluation reproduces HPQCD Table 6 anchors ($f_0(0)=f_+(0)=0.3319$, $f_0(q_{\max}^2)=0.8487$, $f_+(q_{\max}^2)=2.8001$, $f_T(q_{\max}^2)=2.7367$) and gives LO SM branching fractions `1.7414e-7` (full) and `1.5422e-7` ($q^2 > 14.18\text{ GeV}^2$), ratio `1.027–1.043` vs. Table 10 (omitting $\mathcal{O}(\alpha_s)$ corrections), and high-$q^2$ acceptance **`f_high = 0.885613`** (`0.15%` from `149/168 = 0.886905`, vs. retired toy kernel `0.839907`).
   - Ablations prove $f_T$ shifts $\mathcal{B}_{\mathrm{SM}}^{\mathrm{full}}$ by `-6.97%` and omitting the $f_0 - f_+$ splitting inflates it by `+242.32%` ($3.42\times$).
2. **Physical narrow-width-matched $\psi(2S)$ interference (PDG 2026 + BESIII `arXiv:2502.19850`):**
   - From $\mathcal{B}(B^+\to\psi(2S)K^+) = (6.25\pm 0.21)\times 10^{-4}$ (PDG 2026 `S041`), $\mathcal{B}(\psi(2S)\to\tau^+\tau^-) = (3.240\pm 0.023\pm 0.081)\times 10^{-3}$, and $\Gamma_{\psi(2S)} = 287\pm 9\text{ keV}$ (BESIII): cascade $\mathcal{B} = 2.025\times 10^{-6}$ (`12.05× SM`), matched coupling **$|\kappa_{\psi(2S)}| = 1.4040 \pm 0.0371\text{ GeV}^2$** ($e^+e^-$ cross-check `1.3860 GeV^2`, PDG $\Gamma=293\text{ keV}$ gives `1.4186 GeV^2`), $|\delta C_9(14.18\text{ GeV}^2)| = 2.369$.
   - Over the experimental high-$q^2$ window $q^2 > 14.18\text{ GeV}^2$: phase-averaged excess **`+0.87%`**, coherent strong-phase range **`[-7.54%, +9.28%]`**.
   - Supersedes all physical claims from the arbitrary toy choice $r_{\max} = 0.02\text{ GeV}$.
3. **Belle + Belle II sensitivity projection (`arXiv:2603.24437` Table 1):**
   - Flat-prior Bayesian 90% CL calculation reproduces Belle (`exp 6.57e-4` vs `7e-4`, `obs 4.87e-4` vs `5e-4`) and Belle II (`exp 1.01e-3` vs `9e-4`, `obs 1.44e-3` vs `1.4e-3`).
   - Background-limited projections at baseline $\epsilon = 1.26\times 10^{-5}$: **`1.668e-4` (5 ab$^{-1}$, `993× SM`)**, **`1.180e-4` (10 ab$^{-1}$, `702× SM`)**, **`5.276e-5` (50 ab$^{-1}$, `314× SM`)** (`2.638e-5`, `157× SM` with $2\times$ efficiency). Reaching $\mathcal{B}_{\mathrm{SM}}^{\mathrm{full}}$ at baseline efficiency/background requires $\approx 4.93\times 10^6\text{ ab}^{-1}$.
4. **Archived synthetic MC integrity audit (`data/results_0..3.json.gz`, immutable provenance only):**
   - Verified 6/6 SHA-256 digests and all 32,768 archived toy rows (`0` errors, `max_ratio_err < 1e-10`).

## Reproduction

Pure Python 3 standard library only:

```sh
PYTHONDONTWRITEBYTECODE=1 sh verify.sh
```

- `check_output.txt` SHA-256: `086830f84063d04d80dc3bab246a3c1d4a212d055edfd0cc4bf73145773c5c24`
- Byte-identical across two consecutive runs; **15/15 fail-closed tamper tests** rejected.
