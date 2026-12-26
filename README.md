# PC-11820 — Locality of Planar Symmetric Qubit $N$-Specker Measurements

Complete solution to OpenPhysics Commons problem **PC-11820** (*Bipartite Bell violations for planar symmetric qubit $N$-Specker measurements*).

## Main Result

No pair $(N, \eta)$ with $N \ge 3$ and $\eta$ in the prescribed Specker compatibility interval
$$\left(\frac{1}{N\sin(\pi/(2N))},\; \frac{1}{(N-2)\sin(\pi/(2N)) + \sin(\pi/N)}\right]$$
permits a bipartite Bell violation, for any shared quantum state and any finite-outcome measurements on Bob.

- **Trine ($N=3$) up to $\sqrt{3}-1$**: Explicit state-dependent polynomial distribution $q(\lambda)$ on $\{\pm 1\}^3$ verified against all 150 one-sided polytope inequalities (noting prior $N=3$ coverage in `#7875` / `PC-11819` Theorem A at zero bias via boundary joint measurements).
- **All finite planar spin-axis families**: Uniformly rotated trine averaging proves Bell locality at common sharpness $\eta \le 3(\sqrt{3}-1)/\pi \approx 0.69905 > [2\sin(\pi/8)+\sin(\pi/4)]^{-1} \approx 0.67913$, covering the full interval for all $N \ge 4$.
- **Finite shared-randomness model & optimality**: Explicit $8m$-value local hidden-variable model ($m = N/\gcd(N,3)$) up to $\eta_m = \frac{\sqrt{3}-1}{2m\sin(\pi/(6m))}$, proven optimal among mixtures of rotated planar trines at sharpness $\sqrt{3}-1$ with classical input/output processing.
- **Exact facet verification**: `facets.py` enumerates and checks all 150 oriented facets of the 3-label one-sided polytope via exact integer elimination (pure Python 3 standard library).

## Repository Contents

- `PROOF.md`: Complete proof manuscript (Markdown).
- `paper.tex`, `paper.pdf`, `paper/main.pdf`: Typeset manuscript.
- `facets.py`: Exact integer-elimination verification of the 150 oriented facets (`python3 facets.py`).
- `check_output.txt`: Recorded output of `facets.py` (verified identically on Python 3.9 and Python 3.15).
- `trace/session_trace.jsonl` and `AI_TRAJECTORY.md`: Desensitized AI research trajectory and summary.
- `CITATION.cff`, `SHA256SUMS`: Citation metadata and SHA-256 checksums.

## Verification

```bash
python3 facets.py
shasum -a 256 -c SHA256SUMS
```
