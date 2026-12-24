# Verification Log — PC-014775

- Compressed 6 clean source artifacts (`problem.json`, `solve.cpp`, `results_0.json`–`results_3.json`) into `data/` using deterministic `gzip -9 -n` (`mtime=0`) and recorded SHA-256 digests and byte lengths in `data/manifest.json`.
- Omitted internal batch-scheduler scripts, compiled binaries, and unreferenced Slurm logs from the repository.
- Verified all 5 literature references via live web search (`arXiv:1605.09637`, `arXiv:2603.24437`, `arXiv:2607.25607`, `arXiv:2609.37146`, `arXiv:2610.17653`) — exact titles, collaborations/authors, and published upper limits confirmed.
- Derived and verified Theorem 1 (exact SM high-$q^2$ acceptance/unfolding factors and experimental-vs-SM gap), Proposition 2 (exact Breit–Wigner tail identity, pointwise envelope, and phase-averaged positivity), and Theorem 3 (independent Simpson quadrature vs. all 32,768 rows of `results_0.json.gz`–`results_3.json.gz`).
- Built pure-stdlib verifier `verify.py` and `verify.sh` with 12/12 fail-closed tamper tests and verified byte-identical output across two consecutive runs.

## Revision 2 Update (2026-12-24)
- Replaced toy-only real-decay claims with HPQCD 2022/2023 BCL form factors + SM Wilson coefficients, PDG 2026 + BESIII 2025/2026 narrow-width-matched psi(2S) interference bounds, and Belle/Belle II arXiv:2603.24437 sensitivity projections. verify.sh byte-identical twice, 15/15 tamper tests rejected, check_output.txt SHA-256 086830f84063d04d80dc3bab246a3c1d4a212d055edfd0cc4bf73145773c5c24.
