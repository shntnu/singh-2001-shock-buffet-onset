# Reproduction Targets — Singh (2001)

Reference: J. P. Singh (2001), *"Estimation of shock-induced buffet onset"*, *Acta Mechanica* 151, 245–253.  
Local copy: [paper/singh-2001-shock-buffet-onset.pdf](../paper/singh-2001-shock-buffet-onset.pdf).

---

## 1. Governing Scheme & Parameters Stated in the Paper

- **Geometry:** NACA 0012 airfoil.
- **Reynolds number:** $Re = 10^7$ (`Re=10e+6` on all figure legends).
- **Grid:** $321 \times 65$ C-grid from an algebraic grid generator conforming to Singh (1996) [12].
- **Semi-discrete equations (Eq. 1):**
  $$\frac{dW_{i,j}}{dt} + (Q_c + Q_v - D)_{i,j} = 0, \qquad W = (\rho, \rho u, \rho v, \rho E)^T$$
- **5-stage Runge-Kutta (Eq. 2):**
  $$W^{(0)} = W^n, \qquad W^{(m)} = W^{(0)} - \alpha_m \Delta t \left[ Q_c(W^{(m-1)}) - Q_v(W^{(0)}) - D^{(m-1)} \right], \qquad W^{n+1} = W^{(5)}$$
  *(Note the sign typo on $Q_v$ between Eq. 1 and Eq. 2 in the printed paper—verify sign convention directly from the flux balance.)*
  - Stage coefficients: $\alpha_1 = 1/4,\; \alpha_2 = 1/6,\; \alpha_3 = 3/8,\; \alpha_4 = 1/2,\; \alpha_5 = 1$.
  - Viscous flux $Q_v$ computed at stage 1 only.
- **JST scalar artificial dissipation blending (Eq. 3):**
  - $D_{(0)} = D_{(1)} = D(W^{(0)})$
  - $D_{(2)} = D_{(3)} = \beta D(W^{(2)}) + (1 - \beta) D_{(0)}$, with $\beta = 0.56$
  - $D_{(4)} = \gamma D(W^{(4)}) + (1 - \gamma) D_{(2)}$, with $\gamma = 0.44$
- **Acceleration:** Local time stepping, variable-coefficient implicit residual smoothing (IRS) scaled with convective Jacobian spectral radii following Martinelli (1987) [9], and multigrid (Singh [11, 13]).
- **Turbulence model:** Baldwin-Lomax algebraic model.
- **Continuation procedure (Section 3):** Start from a known steady state below buffet onset at fixed $M_\infty$ and increase $\alpha$ in small increments (e.g., $0.1^\circ$–$0.2^\circ$). Steady states converge in 20–50 multigrid cycles (~300 work units); onset cases are run up to ~200 multigrid cycles (~1500–2000 work units) to confirm sustained undamped oscillations.

---

## 2. Figure-by-Figure Target Matrix

Values below are read directly from the printed plots in `paper/singh-2001-shock-buffet-onset.pdf` (pp. 248–252).

| Figure | $M_\infty$ | $\alpha$ (deg) | Regime | Quantity | Probe $x/c$ | Reported Level / Behavior | Work Units |
| :--- | :---: | :---: | :--- | :--- | :---: | :--- | :---: |
| **Fig. 1** | 0.725 | 3.5 | Steady | $C_L$ | — | $\approx 0.543$, settles by ~300 WU | 0–2000 |
| **Fig. 1** | 0.725 | 4.5 | Steady | $C_L$ | — | $\approx 0.66$, settles by ~300 WU | 0–2000 |
| **Fig. 1** | 0.725 | 4.7 | Steady (marginal) | $C_L$ | — | $\approx 0.68$ (tiny wiggles when magnified) | 0–2000 |
| **Fig. 2** | 0.725 | 4.8 | **Onset / Buffet** | $C_L$ | — | Undamped oscillation, $\approx 0.6915 \pm 0.0015$ | 0–2000 |
| **Fig. 3a** | 0.725 | 5.0 | Buffet | $C_L$ | — | Undamped oscillation, $\approx 0.7095 \pm 0.0005$ | 0–2000 |
| **Fig. 3b** | 0.725 | 5.0 | Buffet | Local Pressure | 0.524 | Undamped oscillation, $\approx 1.1525 \pm 0.001$ | 0–2000 |
| **Fig. 3c** | 0.725 | 5.4 | Buffet | $C_L$ | — | Stronger oscillation, $\approx 0.729 \pm 0.003$ | 0–2000 |
| **Fig. 3d** | 0.725 | 5.4 | Buffet | Local Pressure | 0.63 | Undamped oscillation, $\approx 1.259 \pm 0.0015$ | 0–2000 |
| **Fig. 4a** | 0.775 | 2.5 | Steady | $C_L$ | — | $\approx 0.431$, settles by ~400 WU | 0–1500 |
| **Fig. 4b** | 0.775 | 2.5 | Steady | Local Pressure | 0.524 | $\approx 0.695$, settles by ~400 WU | 0–1500 |
| **Fig. 5a** | 0.800 | 1.4 | Steady | $C_L$ | — | $\approx 0.264$, settles by ~800 WU | 0–1500 |
| **Fig. 5b** | 0.800 | 1.4 | Steady | Local Pressure | 0.748 | $\approx 1.100$, settles by ~500 WU | 0–1500 |
| **Fig. 6a**\* | 0.775 | 2.9 | **Onset / Buffet** | $C_L$ | — | Undamped oscillation, $\approx 0.488 \pm 0.0015$ | 0–1200 |
| **Fig. 6b**\* | 0.775 | 2.9 | **Onset / Buffet** | Local Pressure | 0.524 | Undamped oscillation, $\approx 0.602 \pm 0.0015$ | 0–1200 |
| **Fig. 6c–d**\* | 0.775 | 3.5 | Buffet | $C_L$ & Local Pressure | post-shock | Cited on p. 252; omitted in journal print | — |
| **Fig. 7a** | 0.800 | 1.6 | **Onset / Buffet** | $C_L$ | — | Undamped oscillation, $\approx 0.2986 \pm 0.0005$ | 0–1500 |
| **Fig. 7b** | 0.800 | 1.6 | **Onset / Buffet** | Local Pressure | 0.63 | Undamped oscillation, $\approx 0.985 \pm 0.001$ ("just after the foot of the shock") | 0–1500 |
| **Fig. 7c** | 0.800 | 2.0 | Buffet | $C_L$ | — | Undamped oscillation, $\approx 0.3638 \pm 0.0007$ | 0–1500 |
| **Fig. 7d** | 0.800 | 2.0 | Buffet | Local Pressure | 0.63 | Undamped oscillation, $\approx 1.0965 \pm 0.0005$ | 0–1500 |
| **Fig. 7e** | 0.800 | 3.0 | Buffet | Local Pressure | 0.63 | Undamped oscillation, $\approx 1.1575 \pm 0.001$ | 0–1500 |
| **Fig. 8** | 0.70–0.81 | 0–8 | Summary map | Onset boundary | — | Overlay on McDevitt & Okuno (1985) shaded zone + Bartels (1995/1998), Girodroux-Lavigne & Le Balleur (1993), Edwards (1993) | — |

*\*Print quirk in the original Acta Mechanica scan (p. 250): the two lower panels lack printed captions, the left panel's internal text mistakenly reads `M=0.725, Alfa=2.9 deg` while the right panel reads `M=0.775, Alfa=2.9 deg`, and Figs. 6c–d ($\alpha = 3.5^\circ$) described on p. 252 are absent from the printed page.*

### Experimental Reference Onset Zone Cited on p. 248 (McDevitt & Okuno 1985 / Bartels 1998 Fig. 23)

- $M_\infty = 0.725 \rightarrow \alpha = 4.13^\circ\text{–}4.80^\circ$
- $M_\infty = 0.775 \rightarrow \alpha = 3.50^\circ\text{–}4.00^\circ$
- $M_\infty = 0.800 \rightarrow \alpha = 1.46^\circ\text{–}2.26^\circ$

---

## 3. Open Solver Details to Resolve Before Sweeping Onset

Singh (2001) is a short *Note* and defers implementation details to Singh [11, 12, 13] and Martinelli [9]. Before sweeping for buffet onset, we must investigate and pin down:

1. **Grid geometry (Singh 1996 [12]):** Exact $321 \times 65$ C-grid distribution (airfoil vs. wake point count, LE/TE clustering, normal first-cell spacing $y_1$, stretching ratio, far-field distance, and closed vs. open NACA 0012 trailing edge).
2. **Steady lift & shock location calibration:** Earlier ad-hoc implementations produced steady $C_L$ 7–13% above Singh's values and shocks too far aft. Identify which modeling choices (far-field vortex BC, viscous flux formulation, Baldwin-Lomax transition/wake/separation treatment, artificial dissipation constants, or wall/grid spacing) explain the gap.
3. **"Local Pressure" nondimensionalization:** Verify the exact scaling behind Singh's plotted local pressure values (e.g., $\approx 0.695$ at $M=0.775, \alpha=2.5^\circ, x=0.524$ vs. $\approx 1.1525$ at $M=0.725, \alpha=5.0^\circ, x=0.524$—check $p/p_\infty$, $p/(\rho_\infty a_\infty^2)$, or $\gamma$-scaled conventions).
4. **Multigrid & Work Units:** Confirm cycle type (V vs. W), number of levels, coarse-grid dissipation, and exact work-unit definition (note p. 248 equates ~200 multigrid cycles with ~2000 work units).
5. **Baldwin-Lomax details:** Transition point ($x_{\mathrm{tr}}$ vs. fully turbulent), $F_{\max}$ peak search in separated/shocked boundary layers, Klebanoff intermittency, and wake eddy-viscosity treatment.

---

## 4. Key References Cited in Singh (2001)

- **[2]** Bartels, R. E. (1998), *Flow and turbulence modeling and computation of shock buffet onset for conventional and supercritical airfoils*, NASA/TP-1998-206908.
- **[8]** McDevitt, J. B. & Okuno, A. F. (1985), *Static and dynamic pressure measurements on a NACA 0012 airfoil in the Ames High Reynolds Number Facility*, NASA TP-2485.
- **[9]** Martinelli, L. (1987), *Calculations of viscous flows with a multigrid method*, Ph.D. thesis, Princeton University.
- **[11]** Singh, J. P. (1995), *Studies in multigrid acceleration of some equations of interest in fluid dynamics*, Sadhana 20(6), 887–914.
- **[12]** Singh, J. P. (1996), *A quantitative study of grid sensitivity on transonic Navier-Stokes solutions*, Proc. 3rd Int. Symp. on Exp. and Comp. Aerothermodynamics of Internal Flows, Beijing, 1–6.
- **[13]** Singh, J. P. (1999), *Accelerated and robust finite volume Navier-Stokes solver for all speeds*, Sadhana 24(1), 121–146.
