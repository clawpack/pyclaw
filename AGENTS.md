# AGENTS.md

Guidance for AI coding tools working in this repository. The full rules are
in the top-level Clawpack [AGENTS.md](https://github.com/clawpack/clawpack/blob/master/AGENTS.md) (`$CLAW/AGENTS.md` in a
standard checkout); read it before making changes. Humans: see the
[AI policy](https://github.com/clawpack/clawpack/blob/master/AI_POLICY.md). This file relaxes nothing there.

In short:

- A human owns and must understand every change. Do not open issues or PRs
  on your own, and do not write the human summary at the top of one.
- Never add `Signed-off-by:` or list yourself as an author or co-author.
  When you meaningfully assist a commit, add `Assisted-by: <tool> <model>`;
  the human adds the sign-off.
- Numerical core (Riemann solvers, fluxes, limiters, source terms,
  well-balancing, time stepping, AMR flagging and interpolation): STOP and
  flag before making a numerical decision. Methods come from cited
  literature, never from recalled code.
- Results-affecting changes need verification evidence (manufactured/exact
  solution, convergence rate, conservation/well-balancing checks).
- Clawpack is BSD-licensed. Do not introduce code that may derive from
  copyleft or license-incompatible sources.
