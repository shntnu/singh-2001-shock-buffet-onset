"""Regression gates for the independent audit of the Issue #2 Hopf extension (session CLAUDE-39175c0a).

These tests pin the audit's findings to the tracked summaries written by
`experiments/hopf_extension/run_audit_m0725_branches.py` (no CFD is re-run here):

  1. The `--mode stability` propagator eigenvalue at M = 0.725, alpha = 4.80 deg is Krylov-converged yet
     wrong at the original inner-iteration setting, and converged at the setting now used.
  2. Several converged steady states coexist at the same alpha; tracked modes pass the residual and
     Rayleigh-quotient gates; nothing in the audit tables is a placeholder.
  3. A time-accurate run started from the unstable equilibrium reproduces the eigenvalue.
  4. Campaign drivers use the converged inner setting and flag placeholders; the literature overlays in
     the figures carry the TP-2485 values checked against the primary PDF.
  5. The Lean companion no longer contains the certificate instantiated on a false premise.
"""
from __future__ import annotations

import csv
import json
import math
import re
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
HOPF_DIR = REPO_ROOT / "experiments" / "hopf_extension"
sys.path.insert(0, str(REPO_ROOT / "figures" / "extension-hopf"))
sys.path.insert(0, str(HOPF_DIR))


def _rows(name: str) -> list[dict[str, str]]:
    p = HOPF_DIR / name
    assert p.exists(), f"missing audit artifact {p}"
    return list(csv.DictReader(p.open()))


def test_audit_inner_iteration_convergence_at_alpha_480() -> None:
    conv = {r["case"]: r for r in _rows("audit_m0725_inner_convergence.csv")}
    om = lambda k: float(conv[k]["prop_omega"])  # noqa: E731
    sg = lambda k: float(conv[k]["prop_sigma"])  # noqa: E731

    # Krylov convergence at the ORIGINAL inner setting (10 two-level cycles): m = 18, 36, 60 agree to 0.5%...
    for k in ("m36", "m60"):
        assert abs(om(k) - om("base")) < 5.0e-3 * om("base")
        assert abs(sg(k) - sg("base")) < 5.0e-3 * abs(sg("base"))
    assert float(conv["m60"]["prop_res"]) < 1.0e-5
    # ...on an eigenvalue that is NOT the inner-converged one (omega off by more than 30%).
    ref_om, ref_sg = om("mg4ic60"), sg("mg4ic60")
    assert om("base") < 0.70 * ref_om
    assert sg("base") < 0.70 * ref_sg
    # The eigenvalue moves monotonically toward the reference as the inner iteration is tightened.
    assert om("base") < om("ic30") < om("ic80") < 1.01 * ref_om
    # Inner-converged values: 30 vs 60 four-level W-cycles within 1%, and 160 two-level cycles within 3%.
    assert abs(om("mg4ic30") - ref_om) < 0.01 * ref_om
    assert abs(sg("mg4ic30") - ref_sg) < 0.01 * ref_sg
    assert abs(om("ic160m14") - ref_om) < 0.03 * ref_om
    assert abs(sg("ic160m14") - ref_sg) < 0.03 * ref_sg
    # Halving the physical step moves sigma by a few percent and omega by well under 1%.
    assert abs(om("mg4ic30dt007") - om("mg4ic30")) < 0.01 * ref_om
    assert abs(sg("mg4ic30dt007") - sg("mg4ic30")) < 0.08 * ref_sg
    # With converged inner iterations the exact-Jacobian Rayleigh quotient agrees with the propagator value
    # and its residual is small; at the original setting the residual is O(1-10).
    assert float(conv["mg4ic60"]["rq_res_J"]) < 0.25
    assert float(conv["base"]["rq_res_J"]) > 1.0
    assert abs(float(conv["mg4ic60"]["rq_omega"]) - ref_om) < 0.02 * ref_om


def test_audit_branch_tracking_multiplicity_and_gates() -> None:
    track = _rows("audit_m0725_branch_tracking.csv")
    conv_states = [r for r in track if r["base_converged"] == "1"]
    assert len(conv_states) >= 10

    # Coexisting converged steady states at the same alpha with clearly different lift.
    by_alpha: dict[str, list[float]] = {}
    for r in conv_states:
        by_alpha.setdefault(r["alpha_deg"], []).append(float(r["base_CL"]))
    multi = {a: (max(v) - min(v)) for a, v in by_alpha.items() if len(v) >= 2}
    assert len([a for a, gap in multi.items() if gap > 0.008]) >= 2, f"expected coexisting states, got {multi}"
    assert {"A", "B", "C"} <= {r["branch"] for r in conv_states}

    resolved = [r for r in conv_states if r["resolved"] == "1"]
    assert len(resolved) >= 6
    for r in resolved:
        ps, po = float(r["osc_sigma"]), float(r["osc_omega"])
        assert float(r["osc_prop_res"]) <= 5.0e-2
        assert math.hypot(float(r["rq_sigma"]) - ps, float(r["rq_omega"]) - po) <= 0.10 * math.hypot(ps, po)
        assert 0.25 < po < 1.0          # low-frequency shock-buffet band, 2 pi f c / U_inf
        assert abs(ps + 0.25) > 1e-9    # never the old -0.25 placeholder

    # Unstable and stable steady states both exist inside 4.62 <= alpha <= 4.78: the onset is a band on
    # this grid, not an isolated transversal crossing.
    unstable = [float(r["alpha_deg"]) for r in resolved if float(r["osc_sigma"]) > 0.02]
    assert min(unstable) <= 4.73 and max(unstable) >= 4.90
    # every converged, resolved state at alpha >= 4.80 is unstable
    for r in resolved:
        if float(r["alpha_deg"]) >= 4.80:
            assert float(r["osc_sigma"]) > 0.10

    # Unresolved states carry empty eigenvalue fields, not numbers.
    for r in track:
        if r["resolved"] != "1":
            assert r["osc_sigma"] == "" and r["osc_omega"] == ""


def test_audit_time_domain_growth_matches_eigenvalue() -> None:
    fit = json.loads((HOPF_DIR / "audit_m0725_urans_fit.json").read_text())["eq480"]
    conv = {r["case"]: r for r in _rows("audit_m0725_inner_convergence.csv")}
    ref_sg, ref_om = float(conv["mg4ic60"]["prop_sigma"]), float(conv["mg4ic60"]["prop_omega"])
    assert abs(fit["CL_start"] - float(conv["mg4ic60"]["base_CL"])) < 2.0e-5   # started AT the equilibrium
    assert not math.isnan(fit["fit_sigma"])
    assert fit["fit_t1"] - fit["fit_t0"] >= 12.0
    assert abs(fit["fit_omega"] - ref_om) < 0.10 * ref_om
    assert abs(fit["fit_sigma"] - ref_sg) < 0.20 * ref_sg
    assert fit["tail_dCL_ptp"] > 1.0e-2                                         # saturates on a limit cycle


def test_campaign_drivers_and_figure_overlays() -> None:
    import run_stage2_hopf_naca0012 as s2

    assert s2.CONVERGED_INNER == {"prec_cycles": 40, "mg_levels": 4}
    src = (HOPF_DIR / "run_stage2_hopf_naca0012.py").read_text()
    assert "prec_cycles=10, mg_levels=2" not in src
    assert 'cert["osc_placeholder"] = 1' in src and 'cert["osc_resolved"]' in src

    # interpolate_hopf_crossing must refuse a bracket with an unresolved end point
    pts = [
        {"alpha_deg": 4.76, "osc_sigma": -0.2, "osc_omega": 0.68, "base_CL": 0.66, "osc_resolved": 0},
        {"alpha_deg": 4.80, "osc_sigma": 0.17, "osc_omega": 0.67, "base_CL": 0.64, "osc_resolved": 1},
    ]
    assert s2.interpolate_hopf_crossing(pts)["found"] == 0.0
    pts[0]["osc_resolved"] = 1
    assert s2.interpolate_hopf_crossing(pts)["found"] == 1.0

    fig_src = (REPO_ROOT / "figures" / "extension-hopf" / "plot_hopf_extension.py").read_text()
    # TP-2485 Fig. 25(f) onset values and Table 4 frequencies (checked against the primary PDF)
    assert "a_exp_lo = np.array([4.0, 3.3, 2.2, 0.6])" in fig_src
    assert "a_exp_hi = np.array([4.1, 3.6, 2.4, 1.2])" in fig_src
    assert "[0.55, 0.47, 0.44, 0.38]" in fig_src
    assert "a_exp_hi = np.array([7.60" not in fig_src

    from plot_hopf_audit import generate_audit_figure
    import tempfile

    with tempfile.TemporaryDirectory() as td:
        out = generate_audit_figure(Path(td))
        assert out.exists() and out.stat().st_size > 40_000


def test_lean_false_premise_certificate_removed_and_makefile_uses_cache() -> None:
    cert = (REPO_ROOT / "formal" / "SinghHopfFormal" / "Certificates.lean").read_text()
    stripped = re.sub(r"/-.*?-/", "", cert, flags=re.DOTALL)
    assert "theorem m0725_a476_certified_stable_81920" not in stripped
    assert "## Scope (read before citing these theorems)" in cert
    # Audit-section rationals are exactly those exported from the inner-converged run.
    aj = json.loads((HOPF_DIR / "audit_m0725_certificates.json").read_text())
    for name, key in (("sigma_audit_a480 : ℝ", "rat_sigma"), ("omega_audit_a480 : ℝ", "rat_omega"),
                      ("propRes_audit_a480 : ℝ", "rat_prop_res_upper")):
        num, den = aj[key]
        assert f"{name} := {num} / {den}" in cert, f"{name} out of sync with audit_m0725_certificates.json"
    (re_n, re_d), (im_n, im_d) = aj["rat_mu_re"], aj["rat_mu_im"]
    assert f"muProp_audit_a480 : ℂ := ⟨{re_n} / {re_d}, {im_n} / {im_d}⟩" in cert
    assert aj["prop_res"] <= aj["rat_prop_res_upper"][0] / aj["rat_prop_res_upper"][1]
    assert f"nX * nXinv ≤ {aj['kappa_bound']})" in cert
    mk = (REPO_ROOT / "Makefile").read_text()
    assert "lake\" exe cache get" in mk


def test_report_links_and_cited_lean_names_exist() -> None:
    """Every relative link in the extension docs resolves, and report Sec. 7 cites only real Lean names."""
    docs = REPO_ROOT / "docs" / "extension-hopf"
    for md in docs.glob("*.md"):
        for link in re.findall(r"\]\(([^)\s]+)\)", md.read_text()):
            if not link.startswith(("http", "#")):
                assert (md.parent / link.split("#")[0]).exists(), f"{md.name}: broken link {link}"

    lean = "".join(p.read_text() for p in (REPO_ROOT / "formal" / "SinghHopfFormal").glob("*.lean"))
    defined = set(re.findall(r"^(?:noncomputable )?(?:theorem|lemma|def|abbrev)\s+(\S+)", lean, flags=re.M))
    sec7 = (docs / "stage2-3-hopf-bifurcation-report.md").read_text().split("\n## 7.")[1].split("\n## 8.")[0]
    cited = set(re.findall(r"`([A-Za-z]\w*_\w+)`", sec7))
    assert len(cited) >= 15
    assert cited <= defined, f"report cites undefined Lean names: {sorted(cited - defined)}"
