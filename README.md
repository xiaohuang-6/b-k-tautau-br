# PC-014775: Nonresonant Branching Fraction Gap, $\psi(2S)$ Tail-Interference Scaling, and Paired MC Audit for $B^+ \to K^+\tau^+\tau^-$

Partial, machine-verified contribution to Physics Commons problem **`PC-014775`** (*Nonresonant branching fraction for $B^+ \to K^+\tau^+\tau^-$*).

## Summary of Verified Results

1. **Theorem 1 (High-$q^2$ unfolding benchmark and experimental-vs-SM gap):**
   - From the benchmark lattice-QCD Standard Model values $\mathcal{B}_{\mathrm{SM}}^{\mathrm{full}} = 1.68(12)\times 10^{-7}$ and $\mathcal{B}_{\mathrm{SM}}(q^2 > 14.18\text{ GeV}^2) = 1.49(10)\times 10^{-7}$, exact rational arithmetic gives $f_{\mathrm{high}}^{\mathrm{SM}} = 149/168 \approx 0.886905$ ($U_{\mathrm{SM}} = 168/149 \approx 1.127517$) and $f_{\mathrm{low}}^{\mathrm{SM}} = 19/168 \approx 0.113095$.
   - The 2026 Belle + Belle II charged-mode limit ($< 5.6 \times 10^{-4}$ at 90% CL, `arXiv:2603.24437`) improves on BaBar 2016 ($< 2.25 \times 10^{-3}$, `arXiv:1605.09637`) by **$4.018\times$**, while the isospin-combined limit ($< 5.4 \times 10^{-4}$, `arXiv:2607.25607`) remains **$3\,214.3\times$** above $\mathcal{B}_{\mathrm{SM}}^{\mathrm{full}}$.
2. **Proposition 2 (Exact Breit–Wigner tail and interference envelope):**
   - Closed-form expansion of $|1 + r e^{i\phi}/(z + i\gamma)|^2$ establishes the pointwise phase envelope $(1 - r/|z+i\gamma|)^2 \le R \le (1 + r/|z+i\gamma|)^2$ and strictly positive phase-averaged excess $\langle R \rangle_\phi = 1 + r^2/(z^2+\gamma^2)$.
   - Decomposing the veto-integrated ratio into $I_0(\delta)$, $I_{\mathrm{BW}}(\delta)$, and $I_{\mathrm{odd}}(\delta)$ predicts both the phase-averaged mean and the worst-case destructive/constructive envelope.
3. **Theorem 3 (Independent quadrature & 32,768-row paired MC archive audit):**
   - Verified SHA-256 digests and byte lengths for all 6 compressed artifacts in `data/manifest.json` and checked all **32,768** rows of `results_0.json.gz`–`results_3.json.gz` (0 non-finite/schema errors, $\max|\text{variant}/\text{baseline} - \text{ratio}| < 10^{-10}$).
   - Pure-Python Simpson quadrature agrees with MC baseline means to $< 2\times 10^{-5}$ relative error across all four veto half-widths $\delta \in \{0.02, 0.05, 0.08, 0.11\}\text{ GeV}$.
   - **Key finding:** Widening $\delta$ by $5.5\times$ suppresses the phase-averaged incoherent excess by **$7.25\times$** ($+1.114\% \to +0.154\%$), whereas the coherent interference amplitude remains nearly flat ($11.322\% \to 10.955\%$).
   - The toy single-pole vector kernel yields $f_{\mathrm{high}}^{\mathrm{toy}} = 0.839907$ ($U_{\mathrm{toy}} = 1.190608$), differing from $f_{\mathrm{high}}^{\mathrm{SM}} = 0.886905$ due to omitted scalar/tensor form factors and pole mass difference.

## Reproduction

Pure Python 3 standard library only (zero external packages required):

```sh
PYTHONDONTWRITEBYTECODE=1 sh verify.sh
```

- `check_output.txt` SHA-256: `5be336578eec464e746a037f5eadf76971b0514fad865967567aeee00d4ba61d`
- Verified byte-identical across two consecutive runs with **12/12 fail-closed tamper tests** rejected.

## Repository Contents

- `proof.md` — full derivations, exact tables, open scope boundaries, and verified references
- `verify.py` / `verify.sh` — self-contained pure-stdlib verifier + 12/12 fail-closed tamper tests
- `check_output.txt` — exact stdout of `PYTHONDONTWRITEBYTECODE=1 sh verify.sh`
- `candidate.json` — machine-readable summary of verified results
- `log.md` — concise verification log
- `data/` — deterministically compressed (`gzip -9 -n`, `mtime=0`) source artifacts and `data/manifest.json`
