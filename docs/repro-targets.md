# Reproduction Targets — Singh (2001)

Reference: J. P. Singh (2001), *"Estimation of shock-induced buffet onset"*, *Acta Mechanica* 151, 245–253.  
Local copy: [paper/singh-2001-shock-buffet-onset.pdf](../paper/singh-2001-shock-buffet-onset.pdf) · Archival Supplement (submitted Word manuscripts, 20 lossless figure plates, verbatim NAL Fortran 77 solver `cod1.f` & `321×65` grid `c7.inp`): [paper/supplement/README.md](../paper/supplement/README.md).

---

## 1. Governing Scheme & Parameters Stated in the Paper

- **Geometry:** NACA 0012 airfoil.
- **Reynolds number:** $Re = 10^7$ (`Re=10e+6` on all figure legends).
- **Grid:** $321 \times 65$ C-grid from an algebraic grid generator conforming to Singh (1996) [12].
- **Semi-discrete equations (Eq. 1):**

$$
\frac{dW_{i,j}}{dt} + (Q_c + Q_v - D)_{i,j} = 0, \qquad W = (\rho, \rho u, \rho v, \rho E)^T
$$

- **5-stage Runge-Kutta (Eq. 2):**

$$
W^{(0)} = W^n, \qquad W^{(m)} = W^{(0)} - \alpha_m \Delta t \left[ Q_c(W^{(m-1)}) - Q_v(W^{(0)}) - D^{(m-1)} \right], \qquad W^{n+1} = W^{(5)}
$$

  (*Note:* the author's preprint `singh2001-preprint.pdf` p. 2 prints $+ Q_v(W^{(0)})$ in Eq. 2, confirming that the minus sign in the published Acta Mechanica scan is a typesetter typo; verified consistent with Singh 1995 Eq. 31 and Singh 1999 Eq. 14.)
  - Stage coefficients: $\alpha_1 = 1/4,\; \alpha_2 = 1/6,\; \alpha_3 = 3/8,\; \alpha_4 = 1/2,\; \alpha_5 = 1$.
  - Viscous flux $Q_v$ computed at stage 1 only.
- **JST scalar artificial dissipation blending (Eq. 3):**
  - $D_{(0)} = D_{(1)} = D(W^{(0)})$
  - $D_{(2)} = D_{(3)} = \beta D(W^{(2)}) + (1 - \beta) D_{(0)}$, with $\beta = 0.56$
  - $D_{(4)} = \gamma D(W^{(4)}) + (1 - \gamma) D_{(2)}$, with $\gamma = 0.44$
- **Acceleration:** Local time stepping, variable-coefficient implicit residual smoothing (IRS) scaled with convective Jacobian spectral radii following Martinelli (1987) [9], and multigrid (Singh [11, 13]).
- **Turbulence model:** Baldwin-Lomax algebraic model.
- **Continuation procedure (Section 3):** Start from a known steady state below buffet onset at fixed $M_\infty$ and increase $\alpha$ in small increments (e.g., $0.1^\circ\text{–}0.2^\circ$). Steady states converge in 20–50 multigrid cycles (~300 work units); onset cases are run up to ~200 multigrid cycles (~1500–2000 work units) to confirm sustained undamped oscillations.

---

## 2. Figure-by-Figure Target Matrix

Values below are verified against both the published scan (`paper/singh-2001-shock-buffet-onset.pdf`, pp. 248–252) and the higher-resolution author preprint (`singh2001-preprint.pdf`, pp. 251–253, which also recovers Figs. 6c–d omitted from the journal print).

| Figure | $M_\infty$ | $\alpha$ (deg) | Regime | Quantity | Probe $x/c$ | Reported Level / Behavior | Work Units |
| :--- | :---: | :---: | :--- | :--- | :---: | :--- | :---: |
| **Fig. 1** | 0.725 | 3.5 | Steady | $C_L$ | — | $\approx 0.543$, settles by ~300 WU | 0–2000 |
| **Fig. 1** | 0.725 | 4.5 | Steady | $C_L$ | — | $\approx 0.660$, settles by ~300 WU | 0–2000 |
| **Fig. 1** | 0.725 | 4.7 | Steady (marginal) | $C_L$ | — | $\approx 0.680$ (tiny wiggles when magnified) | 0–2000 |
| **Fig. 2** | 0.725 | 4.8 | **Onset / Buffet** | $C_L$ | — | Undamped oscillation, $\approx 0.692 \pm 0.0015$ (range $0.691\text{–}0.694$) | 0–2000 |
| **Fig. 3a** | 0.725 | 5.0 | Buffet | $C_L$ | — | Undamped oscillation, $\approx 0.7095 \pm 0.0005$ | 0–2000 |
| **Fig. 3b** | 0.725 | 5.0 | Buffet | Local Pressure | 0.524 | Undamped oscillation, $\approx 1.1525 \pm 0.001$ | 0–2000 |
| **Fig. 3c** | 0.725 | 5.4 | Buffet | $C_L$ | — | Stronger oscillation, $\approx 0.729 \pm 0.0025$ | 0–2000 |
| **Fig. 3d** | 0.725 | 5.4 | Buffet | Local Pressure | 0.63 | Undamped oscillation, $\approx 1.259 \pm 0.0015$ | 0–2000 |
| **Fig. 4a** | 0.775 | 2.5 | Steady | $C_L$ | — | $\approx 0.431$, settles by ~400 WU | 0–1500 |
| **Fig. 4b** | 0.775 | 2.5 | Steady | Local Pressure | 0.524 | $\approx 0.695$, settles by ~400 WU | 0–1500 |
| **Fig. 5a** | 0.800 | 1.4 | Steady | $C_L$ | — | $\approx 0.264$, settles by ~800 WU | 0–1500 |
| **Fig. 5b** | 0.800 | 1.4 | Steady | Local Pressure | 0.748 | $\approx 1.100$, settles by ~500 WU | 0–1500 |
| **Fig. 6a**\* | 0.775 | 2.9 | **Onset / Buffet** | $C_L$ | — | Undamped oscillation, $\approx 0.488 \pm 0.0012$ | 0–1200 |
| **Fig. 6b**\* | 0.775 | 2.9 | **Onset / Buffet** | Local Pressure | 0.524 | Undamped oscillation, $\approx 0.6015 \pm 0.0015$ | 0–1200 |
| **Fig. 6c**\* | 0.775 | 3.5 | Buffet | $C_L$ | — | Undamped oscillation, $\approx 0.5590 \pm 0.0015$ (recovered from preprint) | 0–1500 |
| **Fig. 6d**\* | 0.775 | 3.5 | Buffet | Local Pressure | 0.63 | Undamped oscillation, $\approx 1.0305 \pm 0.0015$ (recovered from preprint) | 0–1500 |
| **Fig. 7a** | 0.800 | 1.6 | **Onset / Buffet** | $C_L$ | — | Undamped oscillation, $\approx 0.2986 \pm 0.0005$ | 0–1500 |
| **Fig. 7b** | 0.800 | 1.6 | **Onset / Buffet** | Local Pressure | 0.63 | Undamped oscillation, $\approx 0.985 \pm 0.001$ ("just after the foot of the shock") | 0–1500 |
| **Fig. 7c** | 0.800 | 2.0 | Buffet | $C_L$ | — | Undamped oscillation, $\approx 0.3638 \pm 0.0007$ | 0–1500 |
| **Fig. 7d** | 0.800 | 2.0 | Buffet | Local Pressure | 0.63 | Undamped oscillation, $\approx 1.0965 \pm 0.0005$ | 0–1500 |
| **Fig. 7e** | 0.800 | 3.0 | Buffet | Local Pressure | 0.63 | Undamped oscillation, $\approx 1.1575 \pm 0.001$ | 0–1500 |
| **Fig. 8** | 0.70–0.81 | 0–8 | Summary map | Onset boundary | — | Overlay on McDevitt & Okuno (1985) shaded zone + Bartels (1995/1998), Girodroux-Lavigne & Le Balleur (1993), Edwards (1993) | — |

\*Print & template quirks resolved via `singh2001-preprint.pdf` (p. 252): Figs. 6c–d ($\alpha = 3.5^\circ$) were omitted from the published Acta Mechanica print but are complete in the author preprint. In the preprint, Fig. 6a's internal legend has a typo `M=0.725` while its caption correctly states $M_\infty = 0.775$, and Fig. 6c (captioned "Lift Oscillation History", values $0.5575\text{–}0.5605$ matching the $C_L$ progression $0.431 \to 0.488 \to 0.559$) retains a copied pressure-plot y-axis/subtitle (`Local Pressure`, `x=0.63`) while Fig. 6d right next to it gives the actual $x = 0.63$ post-shock pressure ($p^{\ast} \approx 1.0305$, $C_p \approx -0.317$).

### Experimental & Literature Reference Data (McDevitt & Okuno 1985 `NASA TP-2485`; Bartels 1998 `NASA/TP-1998-206908`)

**1. Experimental Onset Zone Cited on Singh (2001) p. 248 (read off Bartels 1998 Fig. 23):**
- $M_\infty = 0.725 \rightarrow \alpha = 4.13^\circ\text{–}4.80^\circ$
- $M_\infty = 0.775 \rightarrow \alpha = 3.50^\circ\text{–}4.00^\circ$ (*note:* McDevitt & Okuno Fig. 25f onset at $Re=10^7$ is $\alpha_B \approx 2.2^\circ\text{–}2.4^\circ$, matching the lower edge of the shaded band in Bartels Fig. 23 where Singh's $2.9^\circ$ sits)
- $M_\infty = 0.800 \rightarrow \alpha = 1.46^\circ\text{–}2.26^\circ$

**2. McDevitt & Okuno (1985) `NASA TP-2485` — Verified $Re \approx 10^7$ Steady Experimental Benchmarks:**

| Dataset (`TP-2485`) | $M_\infty$ | $\alpha$ (deg) | $Re_{c,\infty}$ | Upper Shock $x_s/c$ | Peak Upper $C_p$ | Post-Shock $C_p$ (tap) | TE $C_p$ ($x=1$) | Free-Air $C_n/\alpha$ (Fig. 21) | Implied Free-Air $C_n$ at Singh $\alpha$ vs. Singh $C_L$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| **Fig. 18f** (Set 6) | 0.726 | 3.91 | $9.3\times 10^6$ | $0.30\text{–}0.35$ | $-1.522$ ($x=0.30$) | $-0.550$ ($x=0.50$) | $+0.181$ | $\approx 0.162/\text{deg}$ | $\alpha=3.5^\circ$: $\approx 0.567$ vs. Singh $0.543$ (**$-4.2\%$**) |
| **Fig. 17f** (Set 5) | 0.775 | 2.05 | $9.9\times 10^6$ | $0.45\text{–}0.50$ | $-1.182$ ($x=0.45$) | $-0.497$ ($x=0.55$) | $+0.212$ | $\approx 0.195/\text{deg}$ | $\alpha=2.5^\circ$: $\approx 0.488$ vs. Singh $0.431$ (**$-11.7\%$**) |
| **Fig. 16e** (Set 4) | 0.805 | 1.00 | $8.3\times 10^6$ | $0.50\text{–}0.55$ | $-1.056$ ($x=0.50$) | $-0.178$ ($x=0.75$) | $+0.204$ | $\approx 0.215/\text{deg}$ | $\alpha=1.4^\circ$: $\approx 0.301$ vs. Singh $0.264$ (**$-12.3\%$**) |
| **Fig. 16f** (Set 4) | 0.793 | 1.00 | $10.3\times 10^6$ | $0.55\text{–}0.60$ | $-1.117$ ($x=0.50$) | $-0.279$ ($x=0.75$) | $+0.125$ | — | (Lower shock at $x/c \approx 0.50\text{–}0.60$) |

- **Shock-base curve (`TP-2485` Fig. 34, $Re = 10^7$):** $M=0.725$: $x_s/c \approx 0.34$ ($\alpha=3.5^\circ$), $0.32$ (onset $\alpha\approx 4.1^\circ$); $M=0.775$: $x_s/c \approx 0.48\text{–}0.49$ ($\alpha=2.0^\circ\text{–}2.5^\circ$); $M=0.800$: $x_s/c \approx 0.56$ ($\alpha=1.4^\circ$).
- **Notice the monotonic Mach-dependent $C_L$ gap** ($-4.2\%$ at $M=0.725 \to -11.7\%$ at $M=0.775 \to -12.3\%$ at $M=0.800$) between Singh (2001) and McDevitt & Okuno's free-air $C_n$: this matches the exact Mach-growing lift loss caused by omitting a far-field point-vortex BC on a $12\text{–}18c$ mesh (Thomas & Salas 1986, Fig. 3).
- **Exact $Re = 10^7$ Experimental Buffet Onset (`TP-2485` Fig. 25f) & Reduced Frequencies (`Table 4`, $\bar{f} = 2\pi f c / U_\infty$):**
  - Onset $\alpha_B$: $M=0.725 \to 4.0^\circ\text{–}4.1^\circ$; $M=0.750 \to 3.3^\circ\text{–}3.6^\circ$; $M=0.775 \to 2.2^\circ\text{–}2.4^\circ$; $M=0.800 \to 0.6^\circ\text{–}1.2^\circ$; $M=0.818 \to 0.0^\circ$.
  - Buffet frequencies (Table 4): $(0.72, 6^\circ) \to \bar{f}=0.55$; $(0.75, 4^\circ) \to 0.47$; $(0.77, 4^\circ) \to 0.44$; $(0.80, 4^\circ) \to 0.38$.

**3. Bartels (1998) `NASA/TP-1998-206908` Fig. 23 — Exact Fig. 8 Overlay Points:**
(*Note:* Bartels Fig. 23's rightmost x-axis tick is misprinted `.81` at equal $0.05$ spacing after `.70, .75, .80`, i.e., geometrically $0.85$; Bartels' third $k\text{-}\omega$ column sits at $M \approx 0.81$, while Singh plotted his $M=0.800, \alpha=1.6^\circ$ point at `.80`.)
- **Bartels IBL $k\text{-}\omega$ SST steady:** $(0.725, 3.7^\circ)$, $(0.775, 2.4^\circ)$, $(0.81, 1.0^\circ)$.
- **Bartels IBL $k\text{-}\omega$ SST unsteady:** $(0.725, 4.1^\circ)$, $(0.775, 2.6^\circ)$, $(0.81, 1.3^\circ)$.
- **Bartels IBL $k\text{-}\omega$ 2-layer / 1-layer Wilcox unsteady:** $(0.725, 4.4^\circ/4.6^\circ)$, $(0.775, 2.8^\circ/3.0^\circ)$, $(0.81, 1.7^\circ/1.9^\circ)$.
- **Girodroux-Lavigne & Le Balleur (Algebraic, unsteady):** $(0.725, 4.7^\circ)$, $(0.80, 2.7^\circ)$.
- **Edwards (1993) (Green's lag, unsteady, Table 1):** $(0.725, 4.0^\circ)$, $(0.750, 3.5^\circ)$, $(0.775, 2.5^\circ)$, $(0.800, 1.75^\circ)$, $(0.835, 0.0^\circ)$.
- **Singh (2001) Present Computations:** $(0.725, 4.8^\circ)$, $(0.775, 2.9^\circ)$, $(0.800, 1.6^\circ)$.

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
