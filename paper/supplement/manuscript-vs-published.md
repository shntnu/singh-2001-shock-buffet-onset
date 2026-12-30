# Manuscript vs. Published Paper, Figure Plates & Companion Material

This note documents the relationship between the archived Word manuscripts (`SRC-NAL-MS`: `acta_buff.doc` and `buffet.doc`), the published *Acta Mechanica* paper (`SRC-PUB`), the editorial correspondence (`SRC-NAL-EMAIL`), and the companion RAE 2822 study (`SRC-NAL-RAE`).

---

## 1. Publication Timeline (`SRC-NAL-EMAIL`)

From J. P. Singh's September 14, 2000 email exchange with *Acta Mechanica* co-editor Prof. Franz Ziegler (TU Wien) (`jksrpc/acta_mech.doc`, archived externally; personal residential contact details omitted here):

- **March–April 2000:** J. P. Singh submitted **two** engineering notes to *Acta Mechanica* editor Prof. J. Zierep:
  1. *"Estimation of shock-induced buffet onset"* (published 2001, *Acta Mech.* 151, 245–253 — this repository's target paper).
  2. *"An improved Navier-Stokes flow computation of AGARD case-10 flow configuration for RAE 2822 airfoil using Baldwin-Lomax model"* (`SRC-NAL-RAE`, companion manuscript in `jksrpc/acta_rae*.doc`).
- **May 22, 2000:** Prof. Zierep acknowledged receipt of both manuscripts (matching the printed `"Received May 22, 2000"` date on page 245 of `SRC-PUB`).
- **July 4, 2000:** Prof. Zierep accepted both manuscripts as Notes and requested abstracts ("Summary") to be added.
- **September 14, 2000:** After bounced emails to Prof. Zierep's university address, Prof. Ziegler provided forwarding instructions and Springer-Verlag Wien production contact details.
- **August 17 & 28, 2001:** Local Windows PC copies `buffet.doc` and `acta_buff.doc` were saved with the added Summary and embedded figure plates.

---

## 2. Textual Comparison: `acta_buff.doc` vs. Published `SRC-PUB`

Comparing `paper/supplement/nal-manuscript/acta_buff.txt` against `paper/singh-2001-shock-buffet-onset.pdf`:

1. **Core prose & scientific claims:** Essentially identical paragraph-for-paragraph (the Summary, Introduction, Numerical Method, Results & Discussion, Conclusions, and all 13 references match in substance).
2. **Differences are strictly editorial/typesetting:**
   - **Citation format:** The manuscript uses author–year citations (`McDevitt et al. 1985`, `Bartels 1998`, `Singh 1995, 1999`), whereas Springer typeset *Acta Mechanica* with numbered bracketed references (`[1]`, `[2]`, …).
   - **Greek symbols in Word:** `M∞` and `α` were stored in legacy Symbol font (rendering as `M(` and `(` in plain-text antiword extraction `acta_buff.txt`), properly typeset as $M_\infty$ and $\alpha$ in `SRC-PUB`.
   - **Minor manuscript details clarified:** The manuscript explicitly confirms the **0.2° angle-of-attack increment** used in the buffet-onset search and the **20–50 multigrid cycle** steady convergence range (consistent with `10.25 WU/cycle` → 200–500 WU in `RD-MG-01`).
   - **`buffet.doc` vs. `acta_buff.doc`:** Identical body text and embedded figures; `buffet.doc` (Aug 17, 2001) differs only in paragraph line-wrapping and minor header formatting relative to `acta_buff.doc` (Aug 28, 2001).

---

## 3. Original High-Resolution Figure Plates (`nal-manuscript/figures/`)

Twenty original high-resolution PNG plates (mostly `2746 × 2343 px`, Tecplot/Grapher exports) were embedded inside `acta_buff.doc` and extracted losslessly to `paper/supplement/nal-manuscript/figures/`. They are substantially sharper than the halftone scans in the published PDF and reveal several notable internal annotations (including two minor label discrepancies in the original figures):

| Extracted Plate | Embedded Order | Published Figure | Condition (`Re = 10⁷`) | Quantity & Horizontal Span | Internal Annotation Notes |
|---|---:|---|---|---|---|
| `fig1_M0725_a3.5-4.7_lift.png` | `img01` | Fig. 1 | `M=0.725, α=3.5°, 4.5°, 4.7°` | `C_L` vs. WU (`0–2100`) | Explicitly prints `"321x65"`, `"Steady Lift, No Buffeting"`. |
| `fig2_M0725_a4.8_lift.png` | `img02` | Fig. 2 | `M=0.725, α=4.8°` | `C_L` (`0.688–0.694`) vs. WU (`0–2100`) | Shows sustained `0.691–0.6934` oscillation. |
| `fig3a_M0725_a5.0_lift.png` | `img03` | Fig. 3a | `M=0.725, α=5.0°` | `C_L` (`0.707–0.713`) vs. WU (`0–2100`) | Mean `~0.7096`, `ΔC_L ≈ 0.0018`. |
| `fig3b_M0725_a5.0_p_x0.524.png` | `img04` | Fig. 3b | `M=0.725, α=5.0°` | `p*` at `x=0.524` (`1.146–1.156`) | Mean `~1.153`. |
| `fig3c_M0725_a5.4_lift.png` | `img05` | Fig. 3c | `M=0.725, α=5.4°` | `C_L` (`0.724–0.734`) vs. WU (`0–2100`) | Mean `~0.7285`, `ΔC_L ≈ 0.0055`. |
| `fig3d_M0725_a5.4_p_x0.63.png` | `img06` | Fig. 3d | `M=0.725, α=5.4°` | `p*` at `x=0.63` (`1.256–1.264`) | Mean `~1.259`. |
| `fig4a_M0775_a2.5_lift.png` | `img07` | Fig. 4a | `M=0.775, α=2.5°` | `C_L` (`0.425–0.439`) vs. WU (`0–1600`) | Note internal label typo `"Lift fluctuation at x=0.524"` (plot is total `C_L ≈ 0.431`). |
| `fig4b_M0775_a2.5_p_x0.524.png` | `img08` | Fig. 4b | `M=0.775, α=2.5°` | `p*` at `x=0.524` (`0.65–0.75`) | Settles to `~0.695`. |
| `fig5a_M0800_a1.4_lift.png` | `img09` | Fig. 5a | `M=0.80, α=1.4°` | `C_L` (`0.260–0.270`) vs. WU (`0–1600`) | Settles to `~0.264`. |
| `fig5b_M0800_a1.4_p_x0.748.png` | `img10` | Fig. 5b | `M=0.80, α=1.4°` | `p*` at `x=0.748` (`1.07–1.13`) | Settles to `~1.101`. |
| `fig6a_M0775_a2.9_lift.png` | `img11` | Fig. 6a | `M=0.775, α=2.9°` | `C_L` (`0.480–0.490`) vs. WU (`0–1600`) | **Typo in plate header:** reads `"M=0.725, Alfa=2.9 deg"`, but caption and `C_L ≈ 0.488` confirm `M=0.775`. |
| `fig6b_M0775_a2.9_p_x0.524.png` | `img12` | Fig. 6b | `M=0.775, α=2.9°` | `p*` at `x=0.524` (`0.599–0.604`) | Mean `~0.602`. |
| `fig6c_M0775_a3.5_lift.png` | `img13` | Fig. 6c | `M=0.775, α=3.5°` | `C_L` (`0.556–0.562`) vs. WU (`0–1600`) | Note internal label `"Pressure fluctuation at x=0.63"` on a `C_L` axis (`~0.5593`). |
| `fig6d_M0775_a3.5_p_x0.63.png` | `img14` | Fig. 6d | `M=0.775, α=3.5°` | `p*` at `x=0.63` (`1.028–1.034`) | Mean `~1.030`. |
| `fig8_onset_boundary.png` | `img15` | Fig. 8 | `M ∈ [0.70, 0.81]` | Buffet onset `α(M∞)` boundary | Embedded between Fig. 6d and Fig. 7a in the Word file; overlaid on Bartels (1998) Fig. 23 & McDevitt & Okuno (1985). |
| `fig7a_M0800_a1.6_lift.png` | `img16` | Fig. 7a | `M=0.80, α=1.6°` | `C_L` (`0.297–0.300`) vs. WU (`0–1600`) | Mean `~0.2987`, `ΔC_L ≈ 0.0011`. |
| `fig7b_M0800_a1.6_p_x0.63.png` | `img17` | Fig. 7b | `M=0.80, α=1.6°` | `p*` at `x=0.63` (`0.983–0.987`) | Mean `~0.985` (`"Just after the foot of the shock"`). |
| `fig7c_M0800_a2.0_lift.png` | `img18` | Fig. 7c | `M=0.80, α=2.0°` | `C_L` (`0.362–0.365`) vs. WU (`0–1600`) | Mean `~0.3638`, `ΔC_L ≈ 0.0017`. |
| `fig7d_M0800_a2.0_p_x0.63.png` | `img19` | Fig. 7d | `M=0.80, α=2.0°` | `p*` (`1.0955–1.0980`) | **Suspected label carryover:** header says `x=0.63`, but `p* ≈ 1.0965` matches `cod1.f` at `x=0.748` (`1.0999`, vs. `0.9378` at `0.630`). |
| `fig7e_M0800_a3.0_p_x0.63.png` | `img20` | Fig. 7e | `M=0.80, α=3.0°` | `p*` (`1.155–1.160`) | **Suspected label carryover:** header says `x=0.63`, but `p* ≈ 1.1575` matches `cod1.f` near `x=0.877` (`1.1607`, vs. `0.8683` at `0.630`). |

---

## 4. Companion Material: RAE 2822 AGARD Case 10 & `raekleb/` (`SRC-NAL-RAE`)

Although outside the NACA 0012 buffet paper itself, the companion *Acta Mechanica* manuscript (`jksrpc/acta_rae.doc`, `acta_rae_mod.doc`, `acta_finalised.doc`) and plotting folder `jksrpc/raekleb/` provide crucial historical context for **`RD-BL-01`** (`C_kleb = 0.52`):

1. **Same solver, same submission batch:** Submitted alongside Singh (2001) to *Acta Mechanica* in spring 2000, using the same NAL cell-centered RK5 multigrid Navier–Stokes solver with Baldwin–Lomax turbulence closure (and no far-field point-vortex correction, explicitly contrasted in the text against Schwamborn 1991's EUROVAL computations with/without vortex and Granville correction).
2. **Klebanoff-constant tuning (`raekleb/`):** `jksrpc/raekleb/` contains Golden Software Grapher plots (`RAEKLEB.GRF/.OPT/.PLT`) comparing `raekleb3.dat` (`C_kleb = 0.30`) against modified Klebanoff runs (`raekleb6.dat`) on RAE 2822 Case 9/10 (`RAE9X.DAT`), demonstrating that J. P. Singh actively varied `C_kleb` in `eddys` to improve shock location and post-shock separation recovery under strong transonic SBLI.
3. **Carryover into Singh (2001):** That `C_kleb = 0.52` modification remained compiled into `cod1.f` (and `cod11.f`, `cod111.f`) when the NACA 0012 shock-buffet study was run — as confirmed quantitatively by `RUN-02`, where reverting `C_kleb` back to `0.30` suppresses the `M=0.800, α=2.0°` oscillation entirely.
