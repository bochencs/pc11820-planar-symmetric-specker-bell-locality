# AI Trajectory Summary — PC-11820

- **Model**: GPT-6 series
- **Trace file**: [`trace/session_trace.jsonl`](trace/session_trace.jsonl) (`39` desensitized events across `2` sessions, `2026-12-26T03:47:34.534Z` to `2026-12-26T04:12:13.884Z`)

## Research Workflow

1. **Literature & polytope setup**: Extracted the one-sided Bell polytope characterization (Steffinlongo & Renner, `arXiv:2612.17107`, Eqs. (31)–(33)) and reduced arbitrary finite-outcome Bob POVMs to at most 3 outcomes per setting by Carathéodory extremality in the Bloch plane.
2. **Trine distribution ($N=3$)**: Constructed an explicit 8-point polynomial distribution $q(\lambda)$ parameterized by $r$ and proved all pair and triple facet bounds analytically via elementary quadratic/quartic inequalities up to $\eta = \sqrt{3}-1$.
3. **Exact facet check**: Implemented `facets.py` using exact integer elimination to verify all 150 oriented facets (18 positivity, 36 pair, 48 triple lower, 48 upper) without external Bell databases.
4. **General $N \ge 4$ & finite model**: Extended locality to arbitrary finite planar axes up to $3(\sqrt{3}-1)/\pi$ by rotated-trine averaging, refined the regular-$N$ construction to a finite $8m$-value model ($m=N/\gcd(N,3)$) up to $\eta_m$, and proved optimality within rotated-trine simulations.
5. **Prior-work cross-check & independent audit**: Noted the $N=3$ overlap with `#7875` (`PC-11819` Theorem A at zero bias), verified all sign identities and Bernstein positivity coefficients in exact arithmetic, and verified the analytic classification of the 150 facets.
