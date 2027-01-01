---
name: empirical-result-reporting
description: >-
  Prevent numerical transcription errors, placeholder artifacts, and overclaimed convergence
  when reporting computational or scientific results. Use when summarizing simulation or
  benchmark data into Markdown tables, interpreting iterative/eigenvalue solver outputs,
  or writing quantitative audit and research reports.
---

# Empirical Result Reporting

1. **Script-generated tables:** Never re-type numerical tables by hand from terminal output into reports or issue comments. Format tables programmatically from the saved CSV/JSON results so numbers cannot drift or be confabulated.
2. **Unresolved vs. negative results:** Do not substitute sentinel numbers (such as `-0.25` or `0`) for unconverged or unresolved runs; leave them blank alongside an explicit convergence/resolution flag. Distinguish *"not resolved within tolerance/subspace"* from *"proved stable or absent."*
3. **Inner-loop invariance:** Before treating an outer solver output (e.g., linearized propagator eigenvalues or dual-time amplitudes) as physical, verify that tightening inner-iteration tolerances leaves the result unchanged.
