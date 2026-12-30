# Primary Source Registry (`SRC-*`)

This file catalogs all primary archival and published sources referenced by [`recovered-details.md`](recovered-details.md), [`manuscript-vs-published.md`](manuscript-vs-published.md), and [`repo-crosswalk.csv`](repo-crosswalk.csv).

## Core Source IDs

| Source ID | Description | Archive / Repo Path | Original Timestamp (Zip) | Size (bytes) | SHA-256 |
|---|---|---|---|---:|---|
| `SRC-NAL-ZIP` | Complete workstation backup uploaded to project Google Drive (`original-singh/` folder ID `1t4-WKQ6cvBIdkFoSwbFbJDOtoKx7UXEB`, file ID `1tso0bbyRHzjhpNF6DV_VFGt3eTnx5f2n`) | Drive: `original-singh/transfer from NAL PC.zip` | 2019-11-17 (pack); internal files 1994–2003 | 178,617,572 | `f8f15dd84df6af3068e9f95de73fb4e3c6056c327651f90b92d03c27f95c0c85` |
| `SRC-NAL-CODE` | Original NAL Fortran 77 Navier–Stokes multigrid solver (`ns2d_mg`, self-contained `cod1.f` + 10 `.h` headers + variant files `cod11.f`, `cod111.f`, `cod2.f`, `edd.f`, etc.; byte-identical to `conv/nsmg.zip`) | `paper/supplement/nal-code/src/cod1.f` (from `conv/cod1.f`) | 2001-08-17 09:29 | 190,330 | `11d37c1c585a13c26e6ed74524d177381063ee8d119457612d512cf14e67f9b0` |
| `SRC-NAL-EDD` | Standalone Baldwin–Lomax routine retaining standard `C_kleb = 0.30` (contrasts with `0.52` in `cod1.f`) | `paper/supplement/nal-code/src/edd.f` (from `conv/edd.f`) | 2001-08-16 09:49 | 7,101 | `af88ae412b5b69c8fa763a3b866be87981b7f726292c68d729f8cf1ecdb6536d` |
| `SRC-NAL-INP` | Validation input deck (`validation on ksrpc3 with power fortran`), block-indexing deck (`rdc7.inp`), and 321×65 NACA 0012 C-grid (`c7.inp`) | `paper/supplement/nal-code/cases/archive_validation_m080/{input,rdc7.inp,c7.inp}` (from `conv/`) | `input`: 2001-10-08 11:13; `rdc7.inp`: 2001-10-05 11:09; `c7.inp`: 2001-10-09 16:12 | `input`: 2,162; `rdc7.inp`: 2,654; `c7.inp`: 642,663 | `input`: `32356376e86c08fd76853dc75416da50cbb44b60fca284a2dca2ac4bdfbd6817`<br>`rdc7.inp`: `eb91cc5251719d097ffc2ffd1f1bdc872af44dc7e19099db0a686d2bf77b0c02`<br>`c7.inp`: `e7df31e0c93359e181322bb7d408f6dc331c5a47a30ddd85aa9a35a8d8e1bc0a` |
| `SRC-NAL-INP-SAX` | Secondary NACA 0012 input deck (`Saxena's case on NACA 0012`, `M=0.80, Re=9e6, α=2.26°, CFL=1.4, x_tr=0.05`) | `paper/supplement/nal-code/cases/archive_saxena_m080/input` (from `conv/workarea/input`) | 2001-10-15 15:32 | 2,149 | `da6e49068a7b12fc617f9e1c46175bdae9d34de895a06358e6f1b0385d31cad6` |
| `SRC-NAL-MS` | Submitted *Acta Mechanica* Word manuscript with 20 embedded high-resolution PNG figure plates (`acta_buff.doc`) and near-identical earlier copy (`buffet.doc`) | `paper/supplement/nal-manuscript/acta_buff.doc`<br>`paper/supplement/nal-manuscript/buffet.doc` | `acta_buff.doc`: 2001-08-28 14:10<br>`buffet.doc`: 2001-08-17 10:17 | 772,096<br>845,312 | `de3b8889b900c1853fc5e9a4b0db7fa17a8ff0fb4a107b252cbdf27770beacf6`<br>`f8c24f71f942aee00d4ec41a6d2d059cdc30410e3fc46541d69a58875372bc92` |
| `SRC-NAL-EMAIL` | Editorial correspondence between J. P. Singh and *Acta Mechanica* co-editor Prof. Franz Ziegler confirming receipt (May 22, 2000) and acceptance (July 4, 2000) of both *Acta Mechanica* notes | Drive archive only: `jksrpc/acta_mech.doc` (summarized in `manuscript-vs-published.md`; raw file excluded due to personal contact details) | 2000-09-14 16:35 | 37,376 | (archive internal) |
| `SRC-NAL-RAE` | Companion *Acta Mechanica* manuscript on RAE 2822 AGARD Case 10 using the Baldwin–Lomax model (`acta_rae.doc`, `acta_rae_mod.doc`, `acta_finalised.doc`) and Klebanoff-constant study (`jksrpc/raekleb/`) | Drive archive: `jksrpc/acta_rae.doc`, `jksrpc/raekleb/` (summarized in `manuscript-vs-published.md`) | 2000-07-20 to 2001-06-29 | 558,592 (`acta_rae.doc`) | (archive internal) |
| `SRC-PUB` | Published journal PDF of Singh (2001), *Acta Mechanica* 151, 245–253 | `paper/singh-2001-shock-buffet-onset.pdf` | 2001 (published) | 711,173 | `d004dd9acb9f63ab4488f8d055e22364a28ae0928e0be6dd16caba722c163996` |

## Versioning & Timestamp Notes

Several files in `conv/` carry filesystem timestamps from **August–October 2001** (for example `cod1.f` is dated `2001-08-17` and `acta_buff.doc` is dated `2001-08-28`), whereas `SRC-NAL-EMAIL` establishes that both *Acta Mechanica* manuscripts were submitted in March–April 2000, acknowledged May 22, 2000, and accepted July 4, 2000. Two factors explain these dates:
1. File copies between SGI/IRIX workstations (`ksrpc3`) and the Windows PC (`jksrpc`) commonly updated modification timestamps (`conv/cod`, `cod11.f`, `cod111.f`, and `edd.f` all share the exact timestamp `2001-08-16 09:49`, indicating a bulk transfer).
2. Internal comments inside `cod1.f` date the core algorithm edits to **1994–1997** (e.g., `27.8.94` in the header of `cod1.f`, `16 April 1997` in `cod11.f`/`cod111.f`).

Most importantly, **executable verification** (`RUN-01` and `RUN-02` in [`recovered-details.md`](recovered-details.md)) confirms that `cod1.f` as archived — specifically including `C_kleb = 0.52` rather than `edd.f`'s `0.30` — reproduces Singh's published steady lift values and post-onset oscillation bands across all three Mach numbers (`M = 0.725, 0.775, 0.800`). Where any ambiguity remains (e.g., transition location or cold-start vs. α-continuation), entries are tagged `[v?]`.

## Broad Archive Inventory (`transfer from NAL PC.zip`)

To provide full context for future researchers without bloating the Git repository with 170 MB of unrelated files, the table below summarizes the entire contents of `SRC-NAL-ZIP` (1,042 files, 396 MB uncompressed; top-level directories `conv/`, `jksrpc/`, `phd/` plus nested backups `conv.zip` and `jksrpc.zip`):

| Archive Path | Files | Uncompressed Size | Relevance to Singh (2001) | Summary of Contents |
|---|---:|---:|---|---|
| `conv/` | 41 | 4.98 MB | **Primary (committed)** | `ns2d_mg` Fortran 77 solver (`cod1.f`, variants `cod11.f`, `cod111.f`, `cod2.f`, `edd.f`, `cusp*.f`, `dismat.f`, `gran.f`, `grorg.f`, `corr_int.f`, 10 `.h` headers), `nsmg.zip` (identical source archive), 321×65 NACA 0012 grid `c7.inp`, `rdc7.inp`, `input`, and MIPS binary `cod` (excluded). |
| `conv/workarea/` | 11 | 2.21 MB | **Primary (input committed)** | Working copies of `c7.inp`, `c7.inp_ag11`, `input_257_41`, and Saxena's NACA 0012 case (`input`, `M=0.80, Re=9e6, α=2.26°`). |
| `conv/keep_data_here/` | 4 | 0.35 MB | Secondary | Older 257×41 CAST7 C-grid (`iris5, thesis, cast7, 3V-FAS study`, `M=0.70, Re=4e6`) — explains why the NACA 0012 grid inherited the filename `c7.inp`. |
| `jksrpc/` (root `.doc`/`.dat`) | ~150 | ~19 MB | **Primary (manuscripts committed)** | `acta_buff.doc` & `buffet.doc` (Singh 2001 manuscripts), `acta_mech.doc` (editorial email), `acta_rae.doc` / `acta_rae_mod.doc` / `acta_finalised.doc` (RAE 2822 companion note), `ALLCL.DAT`/`ALLRES.DAT`/`allcp.dat` (1999 airfoil polar/residual plots), plus unrelated NAL reports (`airship.doc`, `DST.doc`, `aersoc_fund.doc`). |
| `jksrpc/raekleb/` | 9 | 0.08 MB | **High (companion study)** | Golden Software Grapher plots (`RAEKLEB.GRF/.OPT/.PLT`) and data (`raekleb3.dat`, `raekleb6.dat`, `RAE9X.DAT`) testing Klebanoff intermittency constant variations on RAE 2822 Case 9/10 — contextualizes `C_kleb = 0.52` in `cod1.f`. |
| `jksrpc/5diss/` | 20 | 0.17 MB | Medium (solver lineage) | Comparison datasets (`1cf.dat`–`5cf.dat`, `1cl.dat`, `1res.dat`) comparing 5 artificial dissipation schemes (JST, Swanson–Turkel matrix dissipation, CUSP, Yoon–Kwak, etc.) referenced in Singh (1999). |
| `jksrpc/bgk/` | 27 | 0.32 MB | Medium (validation data) | BGK No. 1 supercritical airfoil validation datasets and Grapher files (`745478b.dat` etc.). |
| `jksrpc/china_96/` | 49 | 0.66 MB | Medium (prior paper) | LaTeX source (`CHINA1.TEX`) and plots for Singh (1996), *"A quantitative study of grid sensitivity on transonic Navier–Stokes solutions"* (Beijing symposium, Ref. 12 of Singh 2001). |
| `jksrpc/j_acft/` | 4 | 0.88 MB | Low (unrelated paper) | LaTeX manuscripts (`J_ACFT.TEX`, `SANDIEGO.TEX`) and data zips (`M25A30*.ZIP`) for a separate high-Mach (`M=2.5`) study. |
| `jksrpc/src1/` | 38 | 1.06 MB | Low (separate solver) | Separate year-2000 multi-scheme 2D solver (`Ns2d_4a.for`–`4c.for`, Harten–Yee / nozzle flows); not the `ns2d_mg` airfoil solver used in Singh (2001). |
| `jksrpc/scans/` | 38 | 11.73 MB | Low (companion figures) | Scanned BMP/JPG comparison plates (`6a1.jpg`, etc.) used in the RAE 2822 companion note (e.g., Schwamborn 1991 EUROVAL comparisons). |
| `jksrpc/{ardb,cascade,explosion,golu,Hyderabad_talk,iccfd_austr,jksrpc3,spline,uvc,windtunnel}/` | ~400 | ~224 MB | Out of scope | Unrelated NAL projects (cascade, explosion, ARDB forms, conference talks, wind-tunnel data, personal folders). |
| `phd/` | 151 | 57.07 MB | Out of scope | Unrelated graduate-school application documents (family archive material). |
