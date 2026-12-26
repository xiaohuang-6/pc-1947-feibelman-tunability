# Exact Passivity Obstructions, Microscopic Gating Bounds, Inverse-Problem Constraints, and Strain-vs.-Gating Analysis for PC-001947

**Problem:** [PC-1947 / PC-001947](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1947) — *Microscopic origin and achievable tunability of gated Feibelman surface response*  
**Claim:** `partial result`

## 0. Scope, Honest Limitations, and Non-Overlap

This submission is a **partial result** toward **PC-1947** (`PC-001947`). It does **not** perform *ab initio* charged-slab time-dependent density functional theory (TD-DFT) with explicit Au $d$-bands, spin–orbit-split Tamm–Shockley surface states, and full self-consistent dielectric/substrate screening; it does **not** compute first-principles strain deformation potentials $\Xi_B$ or $\alpha_{\mathrm{SS}}$ for Au(111); and it does **not** resolve the microscopic origin of the measured narrowing beyond exact model-independent constraints and bounds. Those core computational and experimental parts remain open.

What this submission **proves unconditionally** (with SymPy exact algebra, Python `Fraction` arithmetic, 60-dps `mpmath` quadrature, and 256-bit / ~77-dps `python-flint` Arb/ACB ball arithmetic, verified in `verify.py` with `16/16` independent tamper rejections) is five self-contained analytical theorems directly addressing every theoretical clause of `PC-1947`:

1. **Theorem 1** — Exact subtracted Kramers–Kronig (KK) sum rules and universal high-frequency gate-differential $f$-sum rule for $d_\perp(\omega), d_\parallel(\omega)$; exact origin-invariance obstruction and strict upper-half-plane passivity violation proving that the pointwise inequalities of `arXiv:2409.16616` Eq. (4a)–(4b) and `arXiv:2503.00519` Sec. 12 are **not** origin-invariant and are **strictly violated** by the exact causal specular-reflection hydrodynamic model (SRM/HDM); plus exact verification of `arXiv:2103.00162` Eq. (13a), its spill-in ($z_0 \le 0$) companion closed form, and proof of the printed typo in Eq. (13b) ($C_\parallel$).
2. **Theorem 2** — Exact microscopic gating laws: (a) Bohren–Hunt / $d_\parallel$ equivalence and strict differential passivity ($\operatorname{Im}(\omega\Delta d_\parallel\llbracket\varepsilon\rrbracket) \le 0$ even when $\operatorname{Im}\Delta d_\parallel > 0$); (b) exact complex-pole perturbation vs. real-axis artifact trap and sharp upper bound $(-\Delta\gamma_r)/\Delta\omega_r \le 2\omega_r\gamma_b/(\omega_r^2 - \gamma_b^2/4)$ for any passive additive Drude 2DEG channel (showing a **10.0×–15.1× deficit** vs. Zurak et al., `arXiv:2307.01423`, and strict broadening once radiative damping or the tabulated Au(111) Shockley rate $\hbar\gamma_{\mathrm{2D}}=83.7\text{ meV}$ is included); (c) exact closed-form Lorentzian ENZ integral explaining the Zurak SI Fig. S1g sign-flip threshold $a_{\mathrm{crit}} = \alpha x_s / \Gamma$; and (d) exact hydrodynamic gating scaling exponent $\partial_{\ln n_0}\ln|d_\perp^{\mathrm{HDM}}(\omega)| = \frac{1}{3} - \frac{\omega_p^2}{2(\omega_p^2-\omega^2)}$ ($-\frac{1}{6}$ static, $-0.185361$ at $1.72\text{ eV}$).
3. **Theorem 3** — Exact inverse-problem analysis of Zurak et al. (`arXiv:2307.01423`) 140 nm single-crystal Au nanoresonator bias data: exact rank-2 / nullspace-dim-2 affine constraint in $(\operatorname{Re}\Delta d_\parallel,\operatorname{Im}\Delta d_\parallel,\operatorname{Re}\Delta d_\perp,\operatorname{Im}\Delta d_\perp)$, complex-linearity residual audit of Fig. S3b, proof that **both** single-channel inversions at $V=-10\text{ V}$ violate differential passivity, exact reconciliation with Zurak's own DFT simulation ($d_\perp$ shift $\approx -0.60 - 2.27i\text{ pm}$ at $+10\text{ V}$), exact thermodynamic Au(111) charge partitioning $f_{\mathrm{SS}}$ between Shockley 2DEG and bulk 3DEG ($53.6\%$ at $\varepsilon_s=1$, $30.5\%$ at $\varepsilon_s=6.9$, $26.9\%$ at $\varepsilon_s=9.8$), and exact symmetric-gap cancellation / asymmetric-dimer row-normalized condition number $\kappa_2(\hat{M})$.
4. **Theorem 4** — Calibrated apples-to-apples comparison of electrostatic gating vs. elastic mechanical strain (1% biaxial strain, Au Poisson ratio $\nu=0.42$, $\epsilon_V=0.00551724$) on Au(111) across three microscopic channels: bulk-coupled HDM $d_\perp$, $q\to 0$ Shockley 2DEG $d_\parallel^{\mathrm{Drude}}$, and Bennett-mode resonant $d_\perp$ ($Q_B=13$, `arXiv:2409.16616`), together with exact bulk-vs.-surface crossover radii $R_{\mathrm{cross}}$ and proof of the $\omega^{-1}$ / opposite-sign discrepancy in `arXiv:2009.10821` Eq. (17b).
5. **Theorem 5** — Line-verified audit table of five primary-source errata/inconsistencies discovered directly in the downloaded arXiv LaTeX sources (`arXiv:2103.00162`, `arXiv:2009.10821`, `arXiv:2409.16616`, `arXiv:2503.00519`, `arXiv:2307.01423`).

**Non-overlap check:** Zero prior submissions exist for `PC-1947` on `OpenRSI-Foundation/physics-commons` (verified across `--state all`). Earlier accepted challenge `#7703` addressed `PC-406` (Eq. (52) vs. Eq. (53) locator and `Im(omega)>0` qualifier in `arXiv:2503.00519`); our Theorem 1 and Theorem 5 are strictly disjoint from `#7703` and address origin invariance, SRM/HDM counterexamples, subtracted sum rules, and five distinct source errors.

---

## 1. Conventions and Definitions

We use harmonic time dependence $e^{-i\omega t}$ (matching `arXiv:2503.00519` Sec. 12, `arXiv:2409.16616`, `arXiv:2103.00162`, `arXiv:2009.10821`, and `arXiv:2307.01423`), outward metal-to-dielectric unit normal $\hat{\mathbf{n}} = +\hat{\mathbf{z}}$, and jump operator $\llbracket f \rrbracket \equiv f(0^+) - f(0^-) = f_{\mathrm{d}} - f_{\mathrm{m}}$. Passive linear bulk media satisfy $\operatorname{Im}\varepsilon(\omega) \ge 0$ for $\omega > 0$ and $\operatorname{Im}(\omega\varepsilon(\omega)) \ge 0$ for $\operatorname{Im}\omega > 0$. Complex eigenfrequencies follow Zurak et al.'s convention $\tilde{\omega}_r = \omega_r - i\gamma_r/2$ (so broadening is $\Delta\gamma_r > 0 \iff \operatorname{Im}\Delta\tilde{\omega}_r < 0$, and narrowing is $\Delta\gamma_r < 0 \iff \operatorname{Im}\Delta\tilde{\omega}_r > 0$).

The Feibelman surface-response lengths at a planar interface $z=0$ are:
$$d_\perp(\omega) = \frac{\int_{-\infty}^{\infty} z\,\rho(z,\omega)\,\mathrm{d}z}{\int_{-\infty}^{\infty} \rho(z,\omega)\,\mathrm{d}z}, \qquad d_\parallel(\omega) = \frac{\int_{-\infty}^{\infty} z\,\partial_z J_x(z,\omega)\,\mathrm{d}z}{\int_{-\infty}^{\infty} \partial_z J_x(z,\omega)\,\mathrm{d}z},$$
entering the mesoscopic boundary conditions of Yang et al. (`arXiv:1901.03988`, Eqs. (1a)–(1d)) via $\boldsymbol{\pi} = \varepsilon_0 d_\perp \llbracket E_\perp\rrbracket\hat{\mathbf{n}}$ and $\mathbf{K} = i\omega d_\parallel \llbracket\mathbf{D}_\parallel\rrbracket$. In the nonretarded ($c\to\infty$) limit with in-plane wavevector $Q > 0$, the $p$-polarized reflection coefficient from the dielectric side is (`arXiv:2009.10821` Eq. (2a)):
$$r_p(\omega, Q) = \frac{\varepsilon_{\mathrm{m}} - \varepsilon_{\mathrm{d}} + (\varepsilon_{\mathrm{m}} - \varepsilon_{\mathrm{d}}) Q (d_\perp + d_\parallel)}{\varepsilon_{\mathrm{m}} + \varepsilon_{\mathrm{d}} - (\varepsilon_{\mathrm{m}} - \varepsilon_{\mathrm{d}}) Q (d_\perp - d_\parallel)}.$$

All numerical reference constants used in Sections 2–5 are explicitly traceable:
- **FCC gold bulk:** lattice constant $a_{\mathrm{Au}} = 4.0782\text{ \AA}$ (4 atoms/cell, 1 conduction $e^-$/atom) $\implies n_0 = 5.8973164\times 10^{28}\text{ m}^{-3}$, $k_F = 1.2041811\times 10^{10}\text{ m}^{-1}$, $\hbar\beta = \hbar\sqrt{3/5}\,v_F = 0.7107557268\text{ eV}\cdot\text{nm}$, Poisson ratio $\nu = 0.42$.
- **Drude fits:** `arXiv:2009.10821` Table I (Johnson–Christy): $\hbar\omega_p = 9.06\text{ eV}$, $\hbar\gamma_b = 0.071\text{ eV}$. `arXiv:2307.01423` SI p. 7 (Olmon SC fit): $\hbar\omega_p = 8.3\text{ eV}$, $\tau = 14\text{ fs}$ ($\hbar\gamma_b = 0.047015\text{ eV}$), $n_0 \approx 5\times 10^{28}\text{ m}^{-3}$.
- **Au(111) Tamm–Shockley surface state:** `arXiv:2009.10821` Table II: $E_F - \varepsilon_{\mathrm{SS}}^\perp = 0.525\text{ eV}$, $m^*/m_e = 0.26$, $\hbar\gamma_{\mathrm{2D}} = 83.7\text{ meV}$, giving $v_{\mathrm{2D}}/c = 0.00281124$ (matches tabulated $2.81\times 10^{-3}$) and $n_{\mathrm{2D}} = m^*(E_F - \varepsilon_{\mathrm{SS}}^\perp)/(\pi\hbar^2) = 5.7020346\times 10^{17}\text{ m}^{-2}$.

---

## 2. Theorem 1 — Sum Rules, Origin-Invariance Obstruction, SRM/HDM Passivity Violation, and Exact LRA Profiles

**Statement.**
1. *(Origin transformation and reflection expansion.)* Under a reference-plane translation $z \to z - \delta$ ($\delta \in \mathbb{R}$), both Feibelman lengths shift rigidly as $d_\perp \to d_\perp + \delta$, $d_\parallel \to d_\parallel + \delta$. Hence:
   - $d_{\mathrm{eff}}(\omega) \equiv d_\perp(\omega) - d_\parallel(\omega)$ is **exactly origin-invariant** (SymPy residual `0`).
   - Expanding $r_p(\omega, Q)$ to first order in $Q$ yields
     $$r_p(\omega, Q) = \frac{\varepsilon_{\mathrm{m}}-\varepsilon_{\mathrm{d}}}{\varepsilon_{\mathrm{m}}+\varepsilon_{\mathrm{d}}} + \frac{2Q(\varepsilon_{\mathrm{m}}-\varepsilon_{\mathrm{d}})}{(\varepsilon_{\mathrm{m}}+\varepsilon_{\mathrm{d}})^2}\big(\varepsilon_{\mathrm{m}} d_\perp + \varepsilon_{\mathrm{d}} d_\parallel\big) + O(Q^2),$$
     which shifts under $d_{\perp,\parallel}\to d_{\perp,\parallel}+\delta$ by exactly $2Q\delta\,r_p^{\mathrm{cl}}$ (the $O(Q\delta)$ term of $e^{2Q\delta}r_p^{\mathrm{cl}}$; SymPy residual `0`).
   - By contrast, the pointwise passivity functionals of `arXiv:2409.16616` Eq. (4a)–(4b) and `arXiv:2503.00519` Sec. 12 (`Christensen.tex` line 204) transform by
     $$\operatorname{Im}\!\big(\omega d_\perp\llbracket\varepsilon^{-1}\rrbracket\big) \mapsto \operatorname{Im}\!\big(\omega d_\perp\llbracket\varepsilon^{-1}\rrbracket\big) + \delta\,\operatorname{Im}\!\big(\omega\llbracket\varepsilon^{-1}\rrbracket\big),$$
     $$\operatorname{Im}\!\big(\omega d_\parallel\llbracket\varepsilon\rrbracket\big) \mapsto \operatorname{Im}\!\big(\omega d_\parallel\llbracket\varepsilon\rrbracket\big) + \delta\,\operatorname{Im}\!\big(\omega\llbracket\varepsilon\rrbracket\big).$$
     For a trivially passive sharp Drude half-space ($\varepsilon_{\mathrm{m}} = 1 - \omega_p^2/[\omega(\omega+i\gamma)]$, $\varepsilon_{\mathrm{d}}=1$) whose boundary sits at $z = -0.1\text{ nm}$ ($d_\perp = d_\parallel = -0.1\text{ nm}$), at $\hbar\omega = 1.72 + 0.5i\text{ eV}$ ($\operatorname{Im}\omega > 0$) we obtain $\operatorname{Im}(\omega d_\perp\llbracket\varepsilon^{-1}\rrbracket) = -0.05585853332\text{ eV}\cdot\text{nm} < 0$, strictly violating Eq. (4a).

2. *(Exact counterexample at the physical hard-wall boundary: causal SRM/HDM.)* Consider a causal Drude hydrodynamic metal ($\varepsilon_L(K,\omega) = 1 - \omega_p^2/[\omega(\omega+i\gamma) - \beta^2 K^2]$, $\varepsilon_{\mathrm{d}}=1$, $\hbar\omega_p = 9.0\text{ eV}$, $\hbar\gamma = 0.071\text{ eV}$, $\hbar\beta = 0.7107557268\text{ eV}\cdot\text{nm}$) terminating at $z=0$.
   - Its **exact** nonretarded specular-reflection coefficient is
     $$r_p^{\mathrm{SRM}}(q,\omega) = \frac{\varepsilon_{\mathrm{m}} - 1 - (\varepsilon_{\mathrm{m}}-1)q/\sqrt{q^2+\kappa^2}}{\varepsilon_{\mathrm{m}} + 1 + (\varepsilon_{\mathrm{m}}-1)q/\sqrt{q^2+\kappa^2}}, \qquad \kappa = \beta^{-1}\sqrt{\omega_p^2 - \omega(\omega+i\gamma)},\ \operatorname{Re}\kappa > 0.$$
     Since $\varepsilon_s(q,\omega)^{-1} = \frac{2q}{\pi}\int_0^\infty \frac{\mathrm{d}k}{(q^2+k^2)\varepsilon_L(\sqrt{q^2+k^2},\omega)}$ and $\operatorname{Im}(-\varepsilon_L^{-1}) > 0$ for all $\omega > 0, \gamma > 0$, we have $\operatorname{Im}(-\varepsilon_s^{-1}) > 0$ and hence $\operatorname{Im} r_p^{\mathrm{SRM}}(q,\omega) = \frac{2\operatorname{Im}(-\varepsilon_s^{-1})}{|1+\varepsilon_s^{-1}|^2} > 0$ unconditionally (numerically checked across $\hbar\omega \in [0.5, 12]\text{ eV}$, $q \in [0.1, 100]\text{ nm}^{-1}$: minimum $\operatorname{Im} r_p^{\mathrm{SRM}} = 2.073950\times 10^{-8} > 0$).
   - Yet its **exact** Feibelman parameters $d_\perp^{\mathrm{HDM}}(\omega) = -\beta/\sqrt{\omega_p^2 - \omega(\omega+i\gamma)}$, $d_\parallel^{\mathrm{HDM}} = 0$ satisfy
     $$\omega d_\perp^{\mathrm{HDM}}(\omega)\llbracket\varepsilon^{-1}\rrbracket = -\frac{\omega\beta\omega_p^2}{\left[\omega_p^2 - \omega(\omega+i\gamma)\right]^{3/2}}.$$
     On the **entire positive imaginary axis** $\omega = i\kappa_i$ ($\kappa_i > 0$, strictly inside $\operatorname{Im}\omega > 0$), this evaluates to
     $$\operatorname{Im}\!\left[i\kappa_i\,d_\perp^{\mathrm{HDM}}(i\kappa_i)\llbracket\varepsilon^{-1}(i\kappa_i)\rrbracket\right] = -\frac{\kappa_i\beta\omega_p^2}{\left[\omega_p^2 + \kappa_i(\kappa_i+\gamma)\right]^{3/2}} < 0 \qquad \forall\,\kappa_i > 0.$$
     On the real axis $\omega > 0$, the imaginary part vanishes at the exact unique positive root $\arg(\omega_p^2 - \omega^2 - i\omega\gamma) = -2\pi/3$, i.e.,
     $$\hbar\omega_* = \frac{\hbar\gamma}{2\sqrt{3}} + \sqrt{(\hbar\omega_p)^2 + \frac{(\hbar\gamma)^2}{12}} = 9.020519272\text{ eV},$$
     and is strictly negative for all $0 < \omega < \omega_*$ (Arb-certified: $-0.0003371280788\text{ eV}\cdot\text{nm}$ at $1.72\text{ eV}$, vs. $+71.8501911\text{ eV}\cdot\text{nm}$ at $9.2\text{ eV}$).

3. *(Subtracted Kramers–Kronig sum rules & universal gate-differential $f$-sum rule.)* Because $d_\perp(\omega) = d_\perp(\infty) + O(\omega^{-2})$ with $d_\perp(\infty) = \int_{-\infty}^\infty [\bar{n}_0(z) - \Theta(-z)]\,\mathrm{d}z$ in general nonzero unless the reference plane coincides with the density centroid, the exact Persson–Apell sum rules require subtraction:
   $$\int_0^\infty \big[\operatorname{Re} d_\perp(\omega) - d_\perp(\infty)\big]\,\mathrm{d}\omega = 0, \qquad \int_0^\infty \frac{\operatorname{Im} d_\perp(\omega)}{\omega}\,\mathrm{d}\omega = \frac{\pi}{2}\big[d_\perp(0) - d_\perp(\infty)\big].$$
   For the Mortensen et al. (`arXiv:2103.00162` Eq. (11a)) $\tanh^2$ profile ($\varepsilon_+ = \varepsilon_{\mathrm{d}} = 1$, $d_\perp(\infty) = z_0 - a$, $d_\perp(0) = z_0$, $\Gamma = 0.1$, $a = 1$, $z_0 = 0.4$), SymPy confirms $-{\tilde\Omega}\operatorname{arctanh}(\tilde\Omega^{-1}) = -1 - \frac{1}{3}\tilde\Omega^{-2} - \frac{1}{5}\tilde\Omega^{-4} + O(\tilde\Omega^{-6})$, and 25-dps `mpmath` integration over $[0,1000]$ plus analytic tail $-a/3000$ gives residual $6.556\times 10^{-11}$ ($\operatorname{Re}$ rule) and $1.111\times 10^{-11}$ ($\operatorname{Im}$ rule vs. $\pi a/2 = 1.5707963267948966$).

   Moreover, adding an arbitrary excess surface electron density $\Delta n_0(z) = \Delta\eta_0\,p(z)$ with $\int_{-\infty}^\infty p(z)\,\mathrm{d}z = 1$ shifts the high-frequency limits universally by integration by parts (SymPy verified for Gaussian $p$):
   $$\Delta d_\parallel(\infty) = \frac{1}{n_0}\int_{-\infty}^\infty \Delta n_0(z)\,\mathrm{d}z = \frac{\Delta\eta_0}{n_0}, \qquad \Delta d_\perp(\infty) = -\frac{1}{n_0}\int_{-\infty}^\infty z\,\partial_z\Delta n_0(z)\,\mathrm{d}z = \frac{\Delta\eta_0}{n_0}.$$
   Consequently, $\Delta d_{\mathrm{eff}}(\infty) = \Delta d_\perp(\infty) - \Delta d_\parallel(\infty) = 0$ identically, so the **gated effective response obeys unsubtracted KK sum rules**:
   $$\int_0^\infty \operatorname{Re}\!\left[\frac{\partial d_{\mathrm{eff}}}{\partial V}\right]\mathrm{d}\omega = 0, \qquad \int_0^\infty \frac{1}{\omega}\operatorname{Im}\!\left[\frac{\partial d_{\mathrm{eff}}}{\partial V}\right]\mathrm{d}\omega = \frac{\pi}{2}\frac{\partial d_{\mathrm{eff}}(0)}{\partial V}.$$

4. *(Exact audit of `arXiv:2103.00162` Eq. (13a)–(13b) and spill-in extension.)* Using the substitution $t = \tanh[(z-z_0)/a]$ and splitting at the ENZ coordinate, 60-dps quadrature confirms that Eq. (13a) for $z_0 \ge 0$ is exact (residual $1.100\times 10^{-61}$ at $\varepsilon_+=4, \varepsilon_{\mathrm{d}}=2.25, \Omega=0.3, \Gamma=0.05, z_0/a=0.7$). For the spill-in regime $z_0 \le 0$, we derive the companion closed form:
   $$\frac{d_\perp}{a} = C_\perp\left[\frac{\varepsilon_{\mathrm{d}}}{\varepsilon_+}\frac{z_0}{a} - \frac{\varepsilon_{\mathrm{d}}}{\sqrt{\varepsilon_+}}\tilde\Omega\operatorname{arctanh}\!\left(\frac{\tilde\Omega^{-1}}{\sqrt{\varepsilon_+}}\right)\right], \qquad C_\perp = \frac{1}{1 + (\varepsilon_{\mathrm{d}} - \varepsilon_+)\tilde\Omega^2},$$
   verified to `0.000e+00` at $z_0/a = -0.5$. For $d_\parallel(\omega)$, however, `main.tex` line 282 prints $C_\parallel \equiv (\varepsilon_{\mathrm{m}}-\varepsilon_+)(\varepsilon_{\mathrm{m}}-\varepsilon_{\mathrm{d}})$ instead of the exact expression
   $$C_\parallel^{\mathrm{exact}} = \frac{\varepsilon_{\mathrm{m}}-\varepsilon_+}{\varepsilon_{\mathrm{m}}-\varepsilon_{\mathrm{d}}} = C_\perp,$$
   which differs by $(\varepsilon_{\mathrm{m}}-\varepsilon_{\mathrm{d}})^2$ (ratio `85.344782` at the test point: exact $-0.3557377446 - 0.0110838170i$ vs. printed $-28.4124665206 + 10.7414170928i$; $|C_\parallel^{\mathrm{exact}} - C_\perp| = 0.0$).

**Imaginary-axis certification table for SRM/HDM violation of `arXiv:2409.16616` Eq. (4a):**

| $\hbar\kappa_i$ (eV) | $\operatorname{Im}[i\kappa_i d_\perp^{\mathrm{HDM}}(i\kappa_i)\llbracket\varepsilon^{-1}(i\kappa_i)\rrbracket]$ ($\text{eV}\cdot\text{nm}$) | Sign |
| :---: | :---: | :---: |
| `0.5` | `-0.03927857908` | $< 0$ (violates) |
| `1.72` | `-0.1284371766` | $< 0$ (violates) |
| `5.0` | `-0.2624451328` | $< 0$ (violates) |
| `20.0` | `-0.108666937` | $< 0$ (violates) |

*Proof remark.* Why does `arXiv:2409.16616` Eq. (4a)–(4b) fail on SRM/HDM and shifted reference planes? Its derivation (`si.tex` Sec. S3) treats $\boldsymbol{\chi}^{\mathrm{nc}}$ as a standalone passive local dielectric slab embedded in vacuum. In reality, the Feibelman parameters measure a *difference* between the true microscopic response and an arbitrarily placed sharp piecewise-constant reference model; a difference of two passive operators need not be positive-semidefinite, and bulk spatial dispersion redistributes dissipation nonlocally between surface and bulk. The inequalities remain valid *only* as a sufficient criterion for a strictly additive passive local surface layer (such as the Drude 2DEG increment in Theorem 2a).

---

## 3. Theorem 2 — Exact Microscopic Gating Laws, Complex-Pole Narrowing Ceiling, and ENZ Sign-Flip Threshold

**Statement.**
1. *(Bohren–Hunt equivalence and differential passivity sign paradox.)* Adding excess surface electron density $\Delta\eta_0 > 0$ with relaxation rate $\gamma_s > 0$ produces
   $$\Delta d_\parallel(\omega) = \frac{1}{\varepsilon_{\mathrm{d}} - \varepsilon_{\mathrm{m}}(\omega)}\frac{\omega_p^2}{\omega(\omega + i\gamma_s)}\frac{\Delta\eta_0}{n_0}.$$
   Evaluating the differential passivity functional yields (SymPy residual `0`):
   $$\operatorname{Im}\!\big(\omega\Delta d_\parallel(\omega)\llbracket\varepsilon\rrbracket\big) = -\frac{\omega_p^2\gamma_s}{\omega^2+\gamma_s^2}\frac{\Delta\eta_0}{n_0} \le 0 \qquad (\Delta\eta_0 > 0, \gamma_s \ge 0).$$
   Subtle paradox: despite strict passivity, for Au below the interband edge ($\varepsilon_b = 5.424 > \varepsilon_{\mathrm{d}} = 1.0$, $\gamma_b = \gamma_s = 0.047015\text{ eV}$, $\hbar\omega = 1.76\text{ eV}$), $\operatorname{Im}\Delta d_\parallel = +0.008280185\text{ (per unit }\Delta\eta_0/n_0\text{)} > 0$ because $-\operatorname{Im}\varepsilon_{\mathrm{m}} < 0$ rotates the complex phase of $\Delta\sigma_s/[i\omega\varepsilon_0(\varepsilon_{\mathrm{d}}-\varepsilon_{\mathrm{m}})]$ into the upper half-plane; the negative cross-term $-\omega(\operatorname{Re}\Delta d_\parallel)\operatorname{Im}\varepsilon_{\mathrm{m}}$ dominates and preserves Eq. (4b).

2. *(Complex-pole perturbation vs. real-axis artifact trap and sharp narrowing ceiling.)* Consider a quasistatic Drude sphere $\varepsilon_{\mathrm{m}}(\tilde\omega) + 2\varepsilon_{\mathrm{d}} - \Delta\omega_p^2/[\tilde\omega(\tilde\omega + i\gamma_s)] = 0$ with $\varepsilon_{\mathrm{m}}(\tilde\omega) = \varepsilon_b - \omega_p^2/[\tilde\omega(\tilde\omega + i\gamma_b)]$.
   - At the true complex pole $\tilde\omega_0 = \omega_r - i\gamma_b/2$ (no radiative damping), differentiating yields
     $$\frac{\Delta\tilde\omega}{\Delta\omega_p^2} = \frac{1}{\tilde\omega_0(\tilde\omega_0 + i\gamma_s)\,\varepsilon_{\mathrm{m}}'(\tilde\omega_0)} \implies \left.\operatorname{Im}\frac{\Delta\tilde\omega}{\Delta\omega_p^2}\right|_{\gamma_s = \gamma_b} = 0$$
     identically (SymPy residual `0`), so adding electrons with $\gamma_s = \gamma_b$ produces **zero** linewidth change ($\Delta\gamma_r = 0$).
   - By contrast, evaluating $\varepsilon_{\mathrm{m}}'$ on the **real axis** $\omega_r$ creates a spurious narrowing ratio
     $$\left.\frac{\Delta\gamma_r}{\Delta\omega_r}\right|_{\text{real-axis trap}} = -\frac{2\omega_r\gamma_b}{2\omega_r^2 + \gamma_b^2} \simeq -\frac{\gamma_b}{\omega_r}.$$
   - For arbitrary passive $\gamma_s \ge 0$ (and $\gamma_{\mathrm{rad}} = 0$), the **exact** narrowing-to-blueshift ratio is (SymPy residual `0`):
     $$\frac{-\Delta\gamma_r}{\Delta\omega_r} = \frac{2\omega_r(\gamma_b - \gamma_s)}{\omega_r^2 + \frac{1}{4}\gamma_b(2\gamma_s - \gamma_b)}.$$
     Its derivative with respect to $\gamma_s$ is $-2\omega_r(\omega_r^2 + \gamma_b^2/4)/[\omega_r^2 + \frac{1}{4}\gamma_b(2\gamma_s-\gamma_b)]^2 < 0$ for all $\gamma_s \ge 0$, so its global supremum over all passive $\gamma_s \ge 0$ is uniquely attained at $\gamma_s = 0$ (completely lossless added electrons):
     $$\sup_{\gamma_s \ge 0}\frac{-\Delta\gamma_r}{\Delta\omega_r} = \frac{2\omega_r\gamma_b}{\omega_r^2 - \gamma_b^2/4}.$$
     Evaluated at $\hbar\omega_r = 1.72\text{ eV}$:
     - Olmon SC Drude fit ($\hbar\gamma_b = 47.015\text{ meV}$): ceiling `0.054678981`.
     - Johnson–Christy fit ($\hbar\gamma_b = 71\text{ meV}$): ceiling `0.082593323`.
     - Zurak et al. (`arXiv:2307.01423`) measured 140 nm rod at $V = -10\text{ V}$ ($\hbar\Delta\omega_r = +23\pm 2\,\mu\text{eV}$, $\hbar\Delta\gamma_r = -19\pm 1\,\mu\text{eV}$): $(-\Delta\gamma_r)/\Delta\omega_r = 19/23 = 0.826087$ (1$\sigma$ range `[0.72, 0.952381]`, 3$\sigma$ lower bound `0.551724`). **Deficit factor: `15.1079×` (Olmon) and `10.0019×` (Johnson–Christy).**
   - Adding fixed radiative loss $i\delta_{\mathrm{rad}}$ with $\hbar\gamma_{\mathrm{rad}} = 259\text{ meV}$ (matching experimental $\hbar\gamma_r = 330\text{ meV}$) makes even $\gamma_s = 0$ **strictly broaden**: $(-\Delta\gamma_r)/\Delta\omega_r = -0.068116 < 0$ (because increasing $\omega_r$ amplifies the pole's radiative share, and for physical dipole radiation $\delta_{\mathrm{rad}}\propto\omega^3$ broadening is stronger still). With the tabulated Au(111) Shockley damping $\hbar\gamma_{\mathrm{2D}} = 83.7\text{ meV} > 71\text{ meV}$ (`arXiv:2009.10821` Table II), $(-\Delta\gamma_r)/\Delta\omega_r = -0.165275 < 0$. Thus, **no constant-$\gamma_s$ additive passive Drude 2DEG channel can explain the measured narrowing**, even with $\gamma_s = 0$.

3. *(Exact Lorentzian ENZ integral and Zurak SI Fig. S1g sign-flip law.)* In Zurak et al.'s LRA integral Eq. (9), linearize $\varepsilon_{\mathrm{LRA}}(x) = (\alpha + ia)x + ib$ ($\alpha, b > 0$) around the ENZ plane $\xi_{\perp,0}$ and take a normalized Lorentzian excess density $p(x) = \Gamma/[\pi((x-x_s)^2 + \Gamma^2)]$ ($\Gamma > 0$). Because the double pole $x = -ib/(\alpha+ia)$ lies in the lower half-plane ($\operatorname{Im} x_p = -\alpha b/(\alpha^2+a^2) < 0$), closing the contour in the upper half-plane yields the **exact** result (55-dps `mpmath` residual `6.372e-58` at $\alpha=25, a=0.2, b=0.4, x_s=0.002, \Gamma=0.16$):
   $$\mathcal{I}_{\mathrm{ENZ}} = \int_{-\infty}^{\infty} \frac{\Gamma/\pi}{(x-x_s)^2+\Gamma^2}\frac{\mathrm{d}x}{[(\alpha+ia)x+ib]^2} = \frac{1}{(U + iV)^2},$$
   with $U = \alpha x_s - a\Gamma$ and $V = a x_s + \alpha\Gamma + b > 0$. Since $\operatorname{Im}\mathcal{I}_{\mathrm{ENZ}} = -2UV/(U^2+V^2)^2$ and the Zurak prefactor $\frac{\varepsilon_{\mathrm{d}}\varepsilon_{\mathrm{m}}}{\varepsilon_{\mathrm{d}}-\varepsilon_{\mathrm{m}}}\frac{\omega_p^2}{\omega^2+i\gamma\omega}\frac{C_s}{(-e)n_0}$ has positive real part, $\operatorname{Im}(\partial_V d_\perp)$ flips from negative to positive **exactly** at
   $$a_{\mathrm{crit}} = \frac{\alpha x_s}{\Gamma}.$$
   At $\alpha = 25\text{ nm}^{-1}, \Gamma = 0.16\text{ nm}, x_s = +0.002\text{ nm}$ (excess electron peak slightly on the dielectric side of $\xi_{\perp,0}$), $a_{\mathrm{crit}} = 0.3125\text{ nm}^{-1}$, reproducing Zurak SI Fig. S1g's numerical threshold $a > 0.3\text{ nm}^{-1}$.

4. *(Hydrodynamic gating logarithmic derivative.)* In the pure SRM/HDM with $\beta = \sqrt{3/5}\,v_F \propto n_0^{1/3}$ and $\omega_p \propto n_0^{1/2}$ (SymPy residual `0`):
   $$\frac{\partial\ln|d_\perp^{\mathrm{HDM}}(\omega)|}{\partial\ln n_0} = \frac{1}{3} - \frac{\omega_p^2}{2(\omega_p^2 - \omega^2)},$$
   which equals $-1/6$ in the static limit $\omega \to 0$ and $-0.185361$ at $\hbar\omega = 1.72\text{ eV}$ ($\hbar\omega_p = 9.06\text{ eV}$). Adding electrons slightly **shrinks** $|d_\perp^{\mathrm{HDM}}|$ via tighter Thomas–Fermi screening ($\lambda_{\mathrm{TF}} \propto n_0^{-1/6}$), opposing spill-out.

---

## 4. Theorem 3 — Inverse-Problem Constraints, Charge Partitioning, and Asymmetric-Dimer Disentanglement (`arXiv:2307.01423`)

**Statement & Quantitative Results.** Using Zurak et al.'s SI Fig. S3b sensitivity table (converting reported $\Delta\gamma_r/2$ to $\Delta\gamma_r$) yields the exact $2\times 4$ real Jacobian $S$ mapping $(\operatorname{Re}\Delta d_\parallel, \operatorname{Im}\Delta d_\parallel, \operatorname{Re}\Delta d_\perp, \operatorname{Im}\Delta d_\perp)^{\mathsf T}$ (in pm) to $(\hbar\Delta\omega_r, \hbar\Delta\gamma_r)^{\mathsf T}$ (in $\mu\text{eV}$):
$$S_{\mathrm{glass}} = \begin{pmatrix} 16.26 & 1.60 & -10.00 & 0.34 \\ 1.40 & -33.70 & -1.74 & 19.50 \end{pmatrix}, \qquad S_{\mathrm{air}} = \begin{pmatrix} 24.40 & 2.10 & -27.00 & 4.00 \\ 2.46 & -45.68 & -8.60 & 50.96 \end{pmatrix}.$$

1. *(Underdeterminacy & complex-linearity audit.)* Both $S_{\mathrm{glass}}$, $S_{\mathrm{air}}$, and $S_{\mathrm{sum}} = S_{\mathrm{glass}} + S_{\mathrm{air}}$ have exact **rank 2 and nullspace dimension 2**. Single-resonator bias data at one frequency therefore constrain only a 2D affine subspace of the four real surface-response perturbations—they cannot uniquely disentangle $\Delta d_\parallel$ from $\Delta d_\perp$ without additional geometries or modeling assumptions. Furthermore, exact first-order QNM perturbation theory implies complex linearity $\partial_{\operatorname{Im} d_i}\tilde\omega_r = i\,\partial_{\operatorname{Re} d_i}\tilde\omega_r$; checking Fig. S3b gives complex-linearity residuals `1.0762` (glass $d_\parallel$), `1.7862` (air $d_\parallel$), `1.2356` (glass $d_\perp$), and `8.438` $\mu\text{eV/pm}$ (air $d_\perp$, $\sim 31\%$ discrepancy, reflecting finite-step/Lorentzian-fit uncertainty on the $\pm 1\text{ pm}$ simulation).

2. *(Single-channel inversions & differential passivity violation at $V = -10\text{ V}$.)* Inverting the measured electron-addition response $(\hbar\Delta\omega_r, \hbar\Delta\gamma_r) = (+23, -19)\,\mu\text{eV}$ (equivalently $-1\times$ the $V=+10\text{ V}$ measurement):

| Assumption | $\Delta d_i$ (Au–air only, pm) | $\Delta d_i$ (equal-avg sum, pm) | Differential passivity LHS (Au–air, pm) | Verdict |
| :--- | :---: | :---: | :---: | :---: |
| Pure $\Delta d_\parallel$ ($\Delta d_\perp = 0$) | $+0.9026 + 0.4645i$ | $+0.5415 + 0.2657i$ | $+7.3031$ (req. $\le 0$) | **Violates** Eq. (4b) |
| Pure $\Delta d_\perp$ ($\Delta d_\parallel = 0$) | $-0.9303 - 0.5298i$ | $-0.6647 - 0.3672i$ | $-0.5648$ (req. $\ge 0$) | **Violates** Eq. (4a) |

   Cross-check of Zurak et al.'s own reported simulations at $V=+10\text{ V}$:
   - Classical $d_\parallel$-only $(-24.90, +0.70)\,\mu\text{eV}$ inverts under $S_{\mathrm{sum}}$ to $\Delta d_\parallel = -0.6089 - 0.0384i\text{ pm}$ (consistent with our analytical Eq. (8) value $-0.4400\text{ pm}$ at the average charge density $2.7\text{ mC/m}^2$ times a $\sim 1.4\times$ tip field-concentration weighting).
   - DFT minus classical $d_\perp$ contribution $(+12.50, -153.50)\,\mu\text{eV}$ inverts under $S_{\mathrm{sum}}$ to $\Delta d_\perp = -0.6038 - 2.2671i\text{ pm}$ ($\partial_V d_\perp \approx -0.060 - 0.227i\text{ pm/V}$, matching Zurak SI Fig. S1f) and under $S_{\mathrm{air}}$ to $-0.9325 - 3.1695i\text{ pm}$.
   - Experiment minus classical residual $(+1.90, +18.30)\,\mu\text{eV}$ inverts under $S_{\mathrm{sum}}$ to $\Delta d_\perp = -0.0213 + 0.2566i\text{ pm}$ — i.e., if $\Delta d_\parallel$ equals its classical value, explaining the experiment requires $\operatorname{Im}(\partial_V d_\perp)$ **opposite in sign and $\sim 8.8\times$ smaller** than the LRA-jellium prediction!
   *(Scope note: a negative differential passivity value does **not** violate passivity of the total interface $d^0 + \Delta d$ because $|\Delta d| \ll \operatorname{Im} d_\perp^0$; it specifically rules out explaining the narrowing by adding a separate passive Drude/surface loss channel with fixed background damping.)*

3. *(Equilibrium charge partitioning on Au(111): Shockley 2DEG vs. bulk 3DEG.)* Addressing the open question of Cox & Mortensen (`arXiv:2503.00519`, `Cox.tex` line 34), solve the 1D linearized Thomas–Fermi boundary-value problem $\phi''(z) = \lambda_{\mathrm{TF}}^{-2}\phi(z)$ ($z < 0$) coupled to an interface 2DEG sheet of DOS $D_{\mathrm{2D}} = m^*/(\pi\hbar^2)$ and bulk 3D DOS $D_{\mathrm{3D}} = m_e k_F/(\pi^2\hbar^2)$ with static core permittivity $\varepsilon_s$ and $\lambda_{\mathrm{TF}} = \sqrt{\varepsilon_0\varepsilon_s/(e^2 D_{\mathrm{3D}})}$. Exact charge continuity gives
   $$f_{\mathrm{SS}} \equiv \frac{\sigma_{\mathrm{SS}}}{\sigma_{\mathrm{tot}}} = \frac{D_{\mathrm{2D}}}{D_{\mathrm{2D}} + D_{\mathrm{3D}}\lambda_{\mathrm{TF}}} = \frac{1}{1 + \frac{k_F\lambda_{\mathrm{TF}}}{\pi}\frac{m_e}{m^*}}.$$
   For Au(111) ($m^*/m_e = 0.26$, $k_F = 1.2041811\times 10^{10}\text{ m}^{-1}$):

| Background $\varepsilon_s$ | $\lambda_{\mathrm{TF}}$ ($\text{\AA}$) | Shockley 2DEG fraction $f_{\mathrm{SS}}$ | Bulk 3DEG fraction $1 - f_{\mathrm{SS}}$ |
| :---: | :---: | :---: | :---: |
| `1.0` (unscreened jellium) | `0.58748881` | `0.53587688` (53.6%) | `0.46412312` (46.4%) |
| `6.9` (static interband) | `1.5432069` | `0.30533798` (30.5%) | `0.69466202` (69.5%) |
| `9.8` (high-$\varepsilon_b$ bound) | `1.8391309` | `0.26944571` (26.9%) | `0.73055429` (73.1%) |

   Thus, **27%–54%** of all static gate charge lands directly in the Au(111) Tamm–Shockley 2DEG (at $V = 10\text{ V}$ average $\sigma = 2.7\text{ mC/m}^2$ and $f_{\mathrm{SS}}=0.536$, shifting $E_F - \varepsilon_{\mathrm{SS}}^\perp$ by $\approx 8.3\text{ meV}$ out of $525\text{ meV}$), justifying why surface-state scattering-rate modulation $\partial_V\gamma_{\mathrm{2D}}$ is a physically viable mechanism left open for charged-slab TD-DFT.

4. *(Symmetric-gap cancellation & asymmetric-dimer conditioning.)* For a symmetric biased dimer with antisymmetric bias perturbation $\delta d(-z) = -\delta d(z)$ and symmetric optical intensity $|E_\perp(-z)|^2 = |E_\perp(z)|^2$, the overlap integral vanishes identically (SymPy exact `0`). Pairing a monomer row $(1,-1)$ with an asymmetric-gap dimer row $(1,-G)$ gives determinant $1 - G$; row-normalizing for equal SNR per device ($\hat{M}$) yields the exact spectral condition number
   $$\kappa_2(\hat{M}) = \sqrt{\frac{1+c}{1-c}}, \qquad c = \frac{1+G}{\sqrt{2(1+G^2)}},$$
   which diverges at $G=1$, falls to `6.1623` at $G=2$ and `2.8014` at $G=10$, and decreases monotonically to the asymptotic optimum $1 + \sqrt{2} \approx 2.4142$ as $G\to\infty$.

---

## 5. Theorem 4 — Calibrated Strain vs. Electrostatic Gating on Au(111) (Addressing `still_open`)

**Question (`PC-1947`, `still_open`).** *Can a specified alternative control, such as strain at a given facet and frequency, produce a larger calibrated change in the surface response?*

**Exact Comparison.** We calibrate **electrostatic gating** at both Zurak et al.'s device bias ($\langle\sigma\rangle = 2.7\text{ mC/m}^2 \implies \eta_{10\mathrm{V}} = 1.6852075\times 10^{16}\text{ m}^{-2}$) and the $\text{Al}_2\text{O}_3$ dielectric-breakdown ceiling ($\kappa=9$, $E_{\mathrm{bd}}=1\text{ GV/m} \implies \eta_{\mathrm{bd}} = 4.9737144\times 10^{17}\text{ m}^{-2}$), against **1% elastic biaxial strain** ($\epsilon_\parallel = 0.01$) on Au(111) with Poisson ratio $\nu = 0.42$:
$$\epsilon_\perp = -\frac{2\nu}{1-\nu}\epsilon_\parallel = -0.0144828, \qquad \epsilon_V = \frac{\Delta V}{V} = \frac{2(1-2\nu)}{1-\nu}\epsilon_\parallel = +0.00551724.$$
(SymPy identity verified.)

For the Au(111) Shockley 2DEG in the $q\to 0$ Drude limit, the exact parallel Feibelman length is independent of $m^*$ (verified to relative error $<10^{-70}$ in Arb):
$$d_\parallel^{\mathrm{SS,Drude}}(\omega) = \frac{1}{\varepsilon_{\mathrm{d}} - \varepsilon_{\mathrm{m}}(\omega)}\frac{e^2 (E_F - \varepsilon_{\mathrm{SS}}^\perp)}{\pi\varepsilon_0\hbar^2\,\omega(\omega + i\gamma_{\mathrm{2D}})}.$$
At $\hbar\omega = 1.72\text{ eV}$ ($\varepsilon_{\mathrm{m}} = -16.8 + 1.07i, \varepsilon_{\mathrm{d}}=1$), this gives $d_\parallel^{\mathrm{SS,Drude}} = 57.2491 + 0.65357i\text{ pm}$. By contrast, the heuristic formula in `arXiv:2009.10821` Eq. (17b) gives $-286.105 + 9.1271i\text{ pm}$ — an unphysical **4.99976× opposite-sign** discrepancy (and $\omega^{-1}$ DC divergence) because the acoustic plasmon dispersion $\omega = v_\phi q$ arises from finite-$q$ nonlocal screening, not the $q\to 0$ Drude sheet conductivity.

For a Bennett-mode pole $d_\perp(\omega) = A_B/(\omega_B - \omega - i\gamma_B/2)$ at $\hbar\omega_B = 2.5\text{ eV}$ with $Q_B = \omega_B/\gamma_B = 13$ and $|d_\perp(\omega_B)| = 500\text{ pm}$ (order of magnitude from `arXiv:2409.16616`), the exact resonant sensitivity is $|\partial_{\omega_B} d_\perp(\omega_B)| = (2Q_B/\omega_B)|d_\perp(\omega_B)|$ (SymPy verified); under the free-electron scaling $\omega_B \propto \omega_p/\sqrt{\varepsilon_+ - \varepsilon_{\mathrm{d}}} \implies |\Delta\omega_B/\omega_B| = \epsilon_V/2$, we obtain $|\Delta d_\perp^{\mathrm{Bennett}}| = Q_B |d_\perp(\omega_B)|\epsilon_V$.

| Control & Microscopic Channel (Au(111)) | Frequency (eV) | $|\Delta d|$ (pm) | Ratio vs. 10 V Gate | Ratio vs. $\text{Al}_2\text{O}_3$ Breakdown | Bulk-vs.-Surface $R_{\mathrm{cross}}$ (nm) |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **Gating ($10\text{ V}$ avg, $d_\parallel$ Eq. 8)** | 1.72 | `0.439964` | `1.00×` | `0.034×` | $\infty$ (surface-selective) |
| **Gating ($\text{Al}_2\text{O}_3$ bd, $1\text{ GV/m}, \kappa=9$)** | 1.72 | `12.9851` | `29.51×` | `1.00×` | $\infty$ (surface-selective) |
| **1% Biaxial Strain — HDM $d_\perp$** | 1.72 | `0.0817153` | `0.185732×` | `0.0063×` | — |
| **1% Biaxial Strain — Shockley 2DEG $d_\parallel^{\mathrm{Drude}}$** ($\Delta E_{\mathrm{SS}}=50\text{ meV}$) | 1.72 | `5.45266` | `12.3934×` | `0.420×` | `0.515632` |
| **1% Biaxial Strain — Bennett pole $d_\perp$** ($Q_B=13$, $500\text{ pm}$) | 2.50 | `35.8621` | `81.5114×` | `2.76179×` | `3.3913` |

**Answer to `still_open` (conditional and honest):**
- **Off-resonance in pure free-electron HDM ($1.72\text{ eV}$):** **No** — 1% biaxial strain yields only `0.0817 pm`, $5.4\times$ *smaller* than Zurak et al.'s 10 V gating (`0.440 pm`).
- **Au(111) Shockley surface-state channel ($1.72\text{ eV}$, benchmark $50\text{ meV}$ shift):** **Yes vs. 10 V gating** (`5.45 pm`, `12.4×`), **no vs. oxide breakdown** (`0.42×`).
- **Resonant Bennett-mode channel ($2.5\text{ eV}$, $Q_B = 13$):** **Yes, conditionally** — resonant amplification by $Q_B$ yields **`35.86 pm`**, **`81.5×` above Zurak 10 V gating** and **`2.76×` above even the $\text{Al}_2\text{O}_3$ breakdown-limited gating ceiling** (`12.99 pm`).
- **Crucial experimental caveat ($R_{\mathrm{cross}}$):** Unlike electrostatic gating (strictly confined within $\lambda_{\mathrm{TF}} \approx 0.6$–$1.8\text{ \AA}$), uniform strain perturbs the bulk permittivity $\varepsilon_{\mathrm{m}}$ at $O(\epsilon_V R)$, dominating over the surface $d$-parameter shift for particle radii above $R_{\mathrm{cross}} \approx \frac{6}{11.5}|\Delta d|/\epsilon_V$ (`0.52 nm` for Shockley $d_\parallel$, `3.39 nm` for Bennett $d_\perp$). Isolating pure strain-tuned Feibelman response therefore requires ultrathin gaps/films, broadband differential subtraction, or surface-localized strain.

*(Note: exact DFT values of $\alpha_{\mathrm{SS}} = \mathrm{d}(E_F - \varepsilon_{\mathrm{SS}}^\perp)/\mathrm{d}\epsilon_\parallel$ and $\Xi_B = \mathrm{d}(\hbar\omega_B)/\mathrm{d}\epsilon_V$ on Au(111) remain open; the `50 meV` and $\omega_B\propto\omega_p$ values are explicitly labeled calibrated benchmarks.)*

---

## 6. Theorem 5 — Line-Verified Primary-Source Errata Audit

All errors below were verified directly against the downloaded arXiv LaTeX sources:

| Primary Source | Exact Location | Printed Text | Exact Expression / Correction | Verified Quantitative Impact |
| :--- | :--- | :--- | :--- | :--- |
| `arXiv:2103.00162` | `main.tex` line 282, Eq. (13b) | $C_\parallel = (\varepsilon_{\mathrm{m}}-\varepsilon_+)(\varepsilon_{\mathrm{m}}-\varepsilon_{\mathrm{d}})$ | $C_\parallel = (\varepsilon_{\mathrm{m}}-\varepsilon_+)/(\varepsilon_{\mathrm{m}}-\varepsilon_{\mathrm{d}}) = C_\perp$ | Off by $(\varepsilon_{\mathrm{m}}-\varepsilon_{\mathrm{d}})^2$ (`85.344782×` at test point); fails $C_\parallel=1$ at $\varepsilon_+=\varepsilon_{\mathrm{d}}$ |
| `arXiv:2009.10821` | `paper.tex` line 406, Eq. (17b) | $d_\parallel(\omega) = -\frac{\varepsilon_{\mathrm{m}}+\varepsilon_{\mathrm{d}}}{\varepsilon_{\mathrm{m}}-\varepsilon_{\mathrm{d}}}\frac{v_\phi}{\sqrt{\omega(\omega+i\gamma_{\mathrm{2D}})}}$ | $q\to 0$ Drude 2DEG: $\frac{1}{\varepsilon_{\mathrm{d}}-\varepsilon_{\mathrm{m}}}\frac{e^2 n_{\mathrm{2D}}}{\varepsilon_0 m^*\omega(\omega+i\gamma_{\mathrm{2D}})}$ | Diverges as $\omega^{-1}$ as $\omega\to 0$; `4.99976×` opposite-sign error at Au(111), `1.72 eV` (`-286.1` vs. `+57.25 pm`) |
| `arXiv:2409.16616` | `main.tex` lines 260, 437, 473–475; `si.tex` Eq. (S13) | $\partial_x J(z)$; unsubtracted sum rule; unconditional Eq. (4a)–(4b) | $\partial_z J(z)$; subtract $d_\perp(\infty)$; non-origin-invariant & violated by SRM/HDM | Origin shift flips sign; SRM/HDM violates Eq. (4a) for all $\omega = i\kappa_i > 0$ and $0 < \omega < 9.020519272\text{ eV}$ |
| `arXiv:2503.00519` | `Christensen.tex` lines 47, 56, 63, 102, 162 | $\llbracket\mathbf{D}_\perp\rrbracket$; $\partial_y J_y(x)$; $r_p/r_p$; $I\omega$; spill-out `Re d_perp < 0` | $\llbracket\mathbf{D}_\parallel\rrbracket$; $\partial_x J_y(x)$; $r_p/r_s$; $i\omega$; `Re d_perp > 0` | Sign flip on high-frequency spill-out plus four notation typos (disjoint from `#7703`) |
| `arXiv:2307.01423` | `main.tex` line 256; SI p. 7 & Fig. S1 caption | `Fig. 2d` / `Fig. 1c`; `equation (S1.13)`; repeated `e,` omitting `g` | `Fig. 3d` / `Fig. 1e`; `equation (S1.2)`; panels `a`–`g` | Cross-reference typos only; core Eqs. (5a)–(9) & Fig. S3b agree to 1–2% |

---

## 7. Reproducibility and Verification

Run from the repository root with Python 3 (`sympy`, `mpmath`, `python-flint`):

```bash
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
PYTHONDONTWRITEBYTECODE=1 python3 verify.py --tamper
```

- `verify.sh` verifies all five theorems symbolically, rationally, at 25–60 dps in `mpmath`, and in 256-bit `python-flint` Arb/ACB ball arithmetic, cross-checks `data/*.json` and `summary.json`, and emits `check_output.txt` ending in `SUMMARY_JSON=...` (`~2.41 s` single-core; byte-identical across double-run and fresh remote `clean-clone`).
- `verify.py --tamper` runs `16` independent substantive mutations spanning Theorems 1–5 and rejects `16/16`.
