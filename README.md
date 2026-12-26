# PC-001947 — Microscopic Origin and Achievable Tunability of Gated Feibelman Surface Response

**Claim:** `partial result` for [PC-1947 / PC-001947](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1947) (*Microscopic origin and achievable tunability of gated Feibelman surface response*).

See [proof.md](proof.md) for complete theorems, exact derivations, primary-source comparisons, tables, and honest scope limitations.

## Main Results

1. **Theorem 1 (Sum rules, origin-invariance obstruction, SRM/HDM passivity violation, & LRA audit):** Subtracted Persson–Apell KK sum rules (residuals `6.556e-11`, `1.111e-11`) and exact unsubtracted gated-$d_{\mathrm{eff}}$ $f$-sum rule ($\Delta d_\perp(\infty) = \Delta d_\parallel(\infty) = \Delta\eta_0/n_0$); proof that `arXiv:2409.16616` Eq. (4a)–(4b) is non-origin-invariant and strictly violated by exact causal SRM/HDM on all $\omega = i\kappa_i > 0$ and all $0 < \omega < \omega_* = 9.020519272\text{ eV}$ while $\operatorname{Im} r_p^{\mathrm{SRM}} > 0$; verification of `arXiv:2103.00162` Eq. (13a) (`1.100e-61`), spill-in $z_0\le 0$ closed form (`0.000e+00`), and printed Eq. (13b) $C_\parallel$ typo (`85.344782×`).
2. **Theorem 2 (Microscopic gating laws & narrowing ceiling):** Exact Bohren–Hunt differential passivity ($\operatorname{Im}(\omega\Delta d_\parallel\llbracket\varepsilon\rrbracket)\le 0$ even when $\operatorname{Im}\Delta d_\parallel > 0$); exact complex-pole vs. real-axis trap and passive additive Drude-2DEG narrowing bound $(-\Delta\gamma_r)/\Delta\omega_r \le 0.054678981$ (Olmon) / `0.082593323` (JC), **`10.0×–15.1×` below** Zurak et al.'s `19/23 = 0.826087` (and strictly broadening with $\gamma_{\mathrm{rad}} = 259\text{ meV}$ or Au(111) $\gamma_{\mathrm{2D}}=83.7\text{ meV}$); exact Lorentzian ENZ sign-flip integral (`6.372e-58`, $a_{\mathrm{crit}}=\alpha x_s/\Gamma$); and exact HDM density scaling exponent (`-1/6` static, `-0.185361` at `1.72 eV`).
3. **Theorem 3 (Zurak et al. inverse problem & Au(111) charge partitioning):** Rank-2 / nullspace-dim-2 constraint matrix from SI Fig. S3b, complex-linearity audit, proof that both single-channel $V=-10\text{ V}$ inversions violate differential passivity (`+7.3031` vs. $\le 0$; `-0.5648` vs. $\ge 0$), Au(111) Shockley 2DEG thermodynamic capture fraction $f_{\mathrm{SS}} = 0.53587688$ ($\varepsilon_s=1$) / `0.30533798` ($\varepsilon_s=6.9$) / `0.26944571` ($\varepsilon_s=9.8$), and exact symmetric-gap cancellation / asymmetric-dimer condition number (`2.8014` at $G=10$).
4. **Theorem 4 (Strain vs. gating on Au(111), addressing `still_open`):** Calibrated 1% biaxial strain ($\nu=0.42$, $\epsilon_V=0.00551724$) gives `0.0817153 pm` (HDM, `0.19×` of 10 V gating `0.439964 pm`), `5.45266 pm` (Shockley $q\to 0$ Drude, `12.4×` of 10 V gating, `0.42×` of $\text{Al}_2\text{O}_3$ breakdown `12.9851 pm`), and `35.8621 pm` (Bennett pole $Q_B=13$, `81.5×` of 10 V gating and `2.76×` of breakdown ceiling), with bulk-vs.-surface crossover radii $R_{\mathrm{cross}} = 0.516\text{ nm}$ (SS) and `3.391 nm` (Bennett).
5. **Theorem 5 (Primary-source errata audit):** Five line-verified errata/inconsistencies across `arXiv:2103.00162`, `arXiv:2009.10821`, `arXiv:2409.16616`, `arXiv:2503.00519`, and `arXiv:2307.01423`.

## Verification

Requires Python 3 with `sympy`, `mpmath`, and `python-flint`.

```bash
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
PYTHONDONTWRITEBYTECODE=1 python3 verify.py --tamper
```

Expected runtime: `~2.41 s` single-core for `verify.sh`, rejecting `16/16` independent tamper mutations under `--tamper`.

## Files

- `proof.md` — full theorem statements, proofs, tables, and honest scope limitations
- `log.md` — chronological research log including self-corrections
- `verify.py`, `verify.sh` — independent SymPy / `Fraction` / 60-dps `mpmath` / 256-bit `python-flint` verifier and `16/16` tamper suite
- `data/theorems_1_2_certs.json`, `data/theorem3_zurak_inverse.json`, `data/theorem4_strain_vs_gating.json`, `data/theorem5_errata_audit.json` — certified outputs
- `summary.json`, `check_output.txt`, `manifest.json` — canonical summary JSON, verifier stdout, and SHA-256 inventory
- `trace/events.jsonl` — redacted research tool trajectory for this problem
