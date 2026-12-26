# Research Log — PC-001947 (partial result)

- **Preflight:** Read `PC-1947` (`PC-001947`) from `problems_index_live.json` and fetched full problem card (`data/commons_founding.json`, HTTP 200). Verified zero prior submissions for `PC-1947` on `OpenRSI-Foundation/physics-commons` (`--state all`). Noted closed challenge `#7703` on `PC-406` (`arXiv:2503.00519` Eq. (52) vs. Eq. (53) and `Im(omega)>0` qualifier) to guarantee zero overlap.
- **Primary sources inspected directly (OA arXiv LaTeX/SI):**
  1. `arXiv:2307.01423` (Zurak et al., *Sci. Adv.* 10, eadn5227, 2024) — full `main.tex` + extracted 14-page SI text (`gs -sDEVICE=txtwrite`).
  2. `arXiv:2503.00519` (Monticone, Mortensen et al., *OME* 15, 1544, 2025) — `Christensen.tex`, `Cox.tex`, `Hohenester.tex`, `roadmap.tex`, `references.bib`.
  3. `arXiv:2409.16616` (Chen et al., 2024) — `main.tex` and `si.tex` (quantum Fresnel, KK sum rules, passivity derivation).
  4. `arXiv:2103.00162` (Mortensen et al., *Nanophotonics* 10, 3647, 2021) — `main.tex` (smooth $\tanh^2$ LRA profile Eqs. (11a)–(13b)).
  5. `arXiv:2009.10821` (Rodríguez Echarri et al., *Optica* 8, 710, 2021) — `paper.tex` (Au(111) Drude and Tamm–Shockley parameters, Tables I–II, Eq. (17b)).
  6. `arXiv:1901.03988` (Yang et al., *Nature* 576, 248, 2019) — `main.tex` (mesoscopic BCs and QNM perturbation Eqs. (1)–(3)).
- **Key derivations & self-corrections:**
  - *Correction 1 (Mortensen Eq. (13a)):* Initial naive `mp.quad` on $(-\infty, 0)$ missed the near-ENZ peak and gave a spurious discrepancy; switching to exact substitution $t=\tanh[(z-z_0)/a]$ split at the ENZ coordinate confirmed Eq. (13a) to `1.100e-61`, derived the $z_0\le 0$ companion form (`0.000e+00`), and exposed the genuine printed typo in Eq. (13b) ($C_\parallel$ multiplied instead of divided by $\varepsilon_{\mathrm{m}}-\varepsilon_{\mathrm{d}}$, ratio `85.344782`).
  - *Correction 2 (Real-axis vs. complex-pole perturbation):* Initial back-of-the-envelope gave $-\gamma_b/\omega_r$; SymPy caught the exact expression $-2\omega_r\gamma_b/(2\omega_r^2+\gamma_b^2)$. Adding radiative damping $\gamma_{\mathrm{rad}}=259\text{ meV}$ revealed even lossless added electrons ($\gamma_s=0$) broaden the resonance (`-0.068116`).
  - *Correction 3 (Dimer condition number):* Unnormalized row $(1,-G)$ artificially inflated $\kappa_2(M)\sim G$; normalizing rows for equal SNR per device gave exact $\kappa_2(\hat{M})$ decreasing monotonically from $\infty$ ($G=1$) to `6.1623` ($G=2$), `2.8014` ($G=10$), and $1+\sqrt{2}$ ($G\to\infty$).
  - *Correction 4 (Au(111) Shockley $d_\parallel$):* Checking `arXiv:2009.10821` Eq. (17b) against the exact $q\to 0$ Drude 2DEG limit exposed a `4.99976×` opposite-sign discrepancy and $\omega^{-1}$ DC divergence (`-286.1` vs. `+57.25 pm` at `1.72 eV`).
  - *Formatting fixes:* Restored explicit `+` in `57.2491+0.65357j` and replaced approximate `~79.9x` with certified `85.344782x` in `theorem5_errata_audit.json`.
- **Verification:** Tuned KK sum-rule quadrature to `workdps(25)` and ENZ quadrature to `workdps(55)` (`6.372e-58` residual, preserving `60 dps` on Mortensen Eq. (13a) and `256-bit` Arb/ACB ball arithmetic). Ran `verify.py --write-data`, double-run `bash verify.sh` (`2.41 s`–`2.55 s` single-core, byte-identical), and `verify.py --tamper` (`16/16` rejected).
