# Locality of planar symmetric Specker measurements

**Answer to PC-011820.** No pair \((N,\eta)\) in the question allows
a bipartite Bell violation. This holds for every shared state and every
choice of Bob's measurements. In fact the trine is Bell local up to the
pairwise compatibility threshold \(\sqrt3-1\). Any finite family of
planar spin axes is Bell local at common sharpness
\(\eta\le 3(\sqrt3-1)/\pi\).

For the regular \(N\)-axis family we give a finite model with at most
\(8m\) shared values, where \(m=N/\gcd(N,3)\), up to sharpness
\[
             \eta_m=\frac{\sqrt3-1}{2m\sin(\pi/(6m))}.
\]
Section 4 proves this is optimal among simulations by mixtures of rotated
planar trines at sharpness \(\sqrt3-1\) with input and output processing.
We do not claim a sharp Bell threshold outside the requested interval.

**Relation to earlier work.** The trine case \(N=3\) is already a
special case of Theorem A in sultan11th's [PC-11819, issue
7875](https://github.com/OpenRSI-Foundation/physics-commons/issues/7875)
at zero bias. Its proof uses the boundary joint measurements for the
pair marginals. Sections 1–3 give a different proof using a polynomial
distribution with state-dependent pair correlations. Either trine result
suffices for our extension to larger \(N\) and arbitrary planar axes.
We use the one-sided polytope of Steffinlongo and Renner,
*An alternative approach to nonlocality: The one-sided Bell polytope*,
arXiv:2612.17107, Eqs. (31)–(33). The appendix gives an independent
way to check the polytope conditions needed here.

## 1. Reduction to a common three-sign distribution

After reversing one output label, the three unit vectors \(n_i\) have
angles \(120^\circ\) between them and sum to zero. Put
\[
 t=(\sqrt3-1)/2,\qquad u=1-t=\sqrt3 t.
\]
It suffices to prove locality at sharpness \(2t\), since replacing an
output by an independent fair bit with some probability lowers sharpness.

Denote by \(r\) the projection of Alice's reduced Bloch vector onto the
measurement plane. For any one measurement on Bob, let \(p_b\) be his
outcome probabilities and \(s_b\) the projected conditional Bloch vectors.
They satisfy \(|s_b|\le1,\ \sum_b p_b s_b=r\), and the joint probabilities are
\[
 P(a,b|i)=p_b(1/2+t a\, n_i\cdot s_b),\qquad a=\pm1.
\]
No purity assumption is needed. Keeping the \(s_b\) fixed, the weights
with this normalization and mean form a polytope whose vertices have
at most three nonzero entries. Indeed, any four columns \((1,s_b)\)
are linearly dependent, giving an allowed two-sided variation on
positive support. Thus it suffices to handle at most three outcomes
for each Bob setting with a distribution \(q\) on
\(\lambda\in\{\pm1\}^3\) that depends only on \(r\). Mixing the
corresponding Bob responses and restoring the outcome labels then
handles the original POVM. We consider finite Bell experiments.

Require \(\mathbb E_q\lambda_i=2t n_i\cdot r\). For each setting of
Bob, the one-sided test says it suffices that, for every subset \(S\)
of the three outcomes (pad with zero weights if necessary),
every permutation \(\pi\), every choice of \(a_i=\pm1\), and \(i\ne j\),
\[
\begin{aligned}
 q(\lambda_i=a_i,\lambda_j=a_j)&\ge
    \sum_{b\in S}p_b\,t(a_i n_i+a_j n_j)\cdot s_b,\\
 q(a)&\ge \sum_{b\in S}p_b\left(-\tfrac12+t\sum_i a_i n_i\cdot s_b\right),\\
 q(a)&\le \sum_i p_{\pi(i)}(1/2+t a_i n_i\cdot s_{\pi(i)}).
\end{aligned}                                                    \tag{1}
\]
Indeed, each feasible setting gives a stochastic response of Bob
conditional on the same \(\lambda\), and Alice outputs \(\lambda_i\).

## 2. A distribution and the pair bounds

Put \(R=|r|^2,\ x_i=n_i\cdot r\). Then
\(\sum_i x_i=0,\ \sum_i x_i^2=3R/2\). Take
\[
 h_k=2t-1+u x_k^2-\tfrac14(R-x_k^2),\qquad z=x_1x_2x_3,
\]
\[
 8q(a)=1+2t\sum_i a_i x_i+\sum_{i<j}a_i a_j h_k + a_1 a_2 a_3 z,
 \qquad \{k\}=\{1,2,3\}\setminus\{i,j\}.                       \tag{2}
\]
The Fourier expansion gives normalization and all required means.
Positivity follows below with the triple bounds.

For a planar unit vector \(e\), let \(e^\perp\) be perpendicular to it.
Cauchy–Schwarz gives
\[
 \sum_{b\in S}p_b e\cdot s_b
 \le \tfrac12\left(e\cdot r+\sum_b p_b|e\cdot s_b|\right)
 \le \tfrac12\left(e\cdot r+\sqrt{1-(e^\perp\cdot r)^2}\right).
\]
Apply this along \(a_i n_i+a_j n_j\). For equal signs the vector has
length one along \(n_k\), and for opposite signs it has length \(\sqrt3\)
perpendicular to \(n_k\). Inserting the pair marginal from (2) shows
that it suffices to have
\[
 2t\sqrt{1-R+x_k^2}-1\ \le h_k\ \le 1-2u\sqrt{1-x_k^2}.
\]
Both follow from \(\sqrt{1-y}\le 1-y/2\), \(t>1/4\) and \(u=1-t\).

## 3. Triple bounds

For all signs equal the middle right side of (1) is nonpositive, and
the last right side is at least \(1/2-t\). In this case
\[
 8 q(a)=1+3(2t-1)+\tfrac32(u-\tfrac14)R\ \pm z.
\]
Writing the three projections as shifted cosines gives
\(|z|\le R^{3/2}/4\le R/4\). Thus \(0<q(a)<1/2-t\), by substitution.

Otherwise let \(i\) be the index with the exceptional sign, and write
\(m=a_i n_i,\ x=m\cdot r\). Then \(\sum_j a_j n_j=2m\) and
\(a_1a_2a_3z=x^3-3Rx/4\). From (2),
\[
 8q(a)=Q(x,R)=2u+4tx+2(u+\tfrac14)x^2
       -(\tfrac32u+\tfrac18)R+x^3-\tfrac34 Rx,\qquad x^2\le R\le1. \tag{3}
\]

**Upper bound.** Put \(d=(1+x)/2\). The three vectors \(a_j n_j\)
have projections \(1,1/2,1/2\) on \(m\). They all lie in the disk
with center \(d m\) and radius \(\sqrt{1-d+d^2}\). Hence the last
right side of (1) is at least
\[
 \tfrac12+t(dx-\sqrt{1-d+d^2})
 \ \ge\ \tfrac12-\tfrac{\sqrt3}2t+\tfrac t2 x
              +t\left(\tfrac12-\tfrac1{4\sqrt3}\right)x^2.
\]
Here we used the tangent bound on \(\sqrt{3+x^2}/2\).
Since \(Q\) decreases in \(R\), it is at most
\[
 Q(x,x^2)=2u+4tx+(u/2+3/8)x^2+x^3/4.
\]
The asserted upper bound follows using \(x^3\le x^2\),
\(2u<4-4\sqrt3 t\) and
\(u/2+5/8<8t(1/2-1/(4\sqrt3))\).

**Lower bound.** Use the planar qubit matrices
\(\rho(s)=(I+s\cdot\sigma)/2\). We have
\(0\le B=\sum_{b\in S}p_b\rho(s_b)\le\rho(r)\).
For \(A=2t m\cdot\sigma-I/2\) the middle right side of (1) is
\(\operatorname{tr}(AB)\). Writing
\(B=\sqrt{\rho(r)}\,T\sqrt{\rho(r)}\) with \(0\le T\le I\) on the
support bounds the trace by the sum of positive eigenvalues of
\(\sqrt{\rho(r)}A\sqrt{\rho(r)}\). Its trace is \(2tx-1/2\)
and determinant \(-K(1-R)/4\), with \(K=4t^2-1/4>0\). Thus the sum is
\[
 \frac{2tx-1/2+\sqrt{(2t-x/2)^2-K(R-x^2)}}2
 \ \le\ (t-1/4)(1+x)-\frac{K(R-x^2)}{4(2t-x/2)}.
\]
The formula includes singular \(\rho(r)\). Since \(2t-x/2>0\),
it suffices to prove
\[
 G=(2t-x/2)[Q(x,R)-8(t-1/4)(1+x)]+2K(R-x^2)>0.                \tag{4}
\]
This also proves positivity of \(q(a)\), as the eigenvalue sum is
nonnegative.

The polynomial \(G\) is affine in \(R\). At \(R=x^2\) the bracket
in (4) is bounded below by
\[
 (9-5\sqrt3)+(4-2\sqrt3)x+(u/2+1/8)x^2
\]
using \(x^3\ge -x^2\). This quadratic has negative discriminant
and positive leading coefficient. At \(R=1\), expansion gives
\[
 G=A_0+B_0x+C_0x^2-D_0x^3-x^4/2
\]
with
\[
 (A_0,B_0,C_0,D_0)=
 \left(\frac{55\sqrt3-95}8,\frac{118\sqrt3-201}{16},
       \frac{76\sqrt3-125}8,\frac{11-6\sqrt3}4\right).
\]
Using \(1.73205<\sqrt3<1.73206\) gives
\(A_0>.032,\ 0<B_0<.212,\ C_0>.829,\ .151<D_0<.153\).
For \(x\ge0\) use \(C_0-D_0-1/2>0\).
For \(x=-y,\ 0\le y\le1/2\), we have
\(G>.032-.212y+.704y^2>0\) by the discriminant.
For \(1/2\le y\le1\), we have
\(G>.032-.212y+.404y^2>0\) since the latter polynomial increases
from a positive value. This proves (4) and completes the trine model.

## 4. All larger numbers of axes

Choose a uniformly rotated trine in the given plane. Replace each
requested directed axis by the nearest of the six signed directions
of this trine, reversing the output if the chosen sign is negative.
This is a relabelling of a local experiment for each rotation. The
angular error for each input is uniform on \([-\pi/6,\pi/6]\).
The average effect therefore has the original direction and sharpness
\[
             (\sqrt3-1)\frac{\sin(\pi/6)}{\pi/6}
                 =\frac{3(\sqrt3-1)}\pi.
\]
The same rotation serves all inputs and Bob's measurements stay
fixed. Averaging preserves locality by closed convexity of the finite
local polytope. Further independent output noise decreases sharpness.

At \(N=3\) the prescribed upper endpoint is exactly \(\sqrt3-1\).
For \(N\ge4\), write \(w=\pi/(2N)\). The denominator in the upper
endpoint is \(N\sin w-2\sin w(1-\cos w)\). This increases with \(N\)
because \(\sin w/w\) increases as \(w\) decreases here, and the
subtracted term decreases. Hence the upper endpoint is at most
\[
 [2\sin(\pi/8)+\sin(\pi/4)]^{-1}<0.68<3(\sqrt3-1)/\pi.
\]
The last inequalities also follow from the half-angle formulas and
\(\pi<22/7\). This covers the whole interval in the question.

**Finite model and optimality within this simulation class.**
For regular axes, let \(L=\pi/3\) be the spacing between signed trine
directions. Use just \(m\) equally likely rotations with offsets
\[
 e_j=(j-(m-1)/2)L/m,\qquad j=0,\ldots,m-1 .
\]
Each requested angle \(k\pi/N\) is an integer multiple of \(L/m\).
Consequently the signed errors of the nearest directions, reduced
modulo \(L\) to \([-L/2,L/2)\), form precisely the same list \(e_j\)
for every input. The sine errors cancel and the mean cosine is
\[
 \frac1m\sum_j\cos(e_j)=\frac{\sin(L/2)}{m\sin(L/(2m))}.
\]
This proves the formula for \(\eta_m\). The shared value consists of
one rotation and the three signs drawn for it. All further private
randomness can be absorbed in the local responses.

Consider any simulation in which a trine is first selected at random,
independently of the requested input, and Alice can query one of its
three settings with arbitrary classical input and output processing.
For each fixed rotation, the Bloch coefficient of the simulated binary
observable lies in the convex hull of the six signed trine vectors
scaled by \(\sqrt3-1\). Indeed the deterministic output maps preserve
or reverse the sign, or give a constant with zero Bloch coefficient.
The projection on the requested direction is therefore at most
\((\sqrt3-1)\) times the cosine of its nearest-direction error.
Over the \(N\) inputs the phases modulo \(L\) form the equally spaced
\(m\)-point grid repeated \(\gcd(N,3)\) times. For any rotation their
reduced errors are \(e_j+\delta\) up to reordering and repetition, for
some \(|\delta|\le L/(2m)\). Thus the mean projection is bounded by
\(\eta_m\cos\delta\le\eta_m\). Averaging over the choice of rotation
preserves this bound. A common target sharpness cannot exceed it.

## Appendix. Finite verification of (1)

Here is a short way to reproduce the facet list without any Bell
inequality database. For a given \(\lambda\) put
\(v=(1,\lambda_1,\lambda_2,\lambda_3)\). Record the probability and
the three unnormalized Alice sign means for each of Bob's first two
labels. The third block is fixed by the common marginals. Locality
with given \(q\) at this setting means that the two recorded blocks
belong to the Minkowski sum over \(\lambda\) of
\[
 q(\lambda)\operatorname{conv}\{(v,0),(0,v),0\}\subset\mathbb R^8 .
\]
Indeed each simplex chooses the Bob response conditional on
\(\lambda\). All weights proved above are positive. The sum has full
dimension since the \(v\)'s span \(\mathbb R^4\).

For a facet normal \(z=(z_1,z_2)\), maximize independently in each
simplex. Its exposed face contributes the differences between the
vertices tied for largest score among \(z_1\cdot v,z_2\cdot v,0\).
These differences together span a seven-dimensional space, the
direction space of the sum face. Choose seven independent ties from
the 24 possible ties (eight strategies times three pairs). Solve the
seven homogeneous equations up to scale, retaining each orientation
for which all chosen ties are maximal. Conversely, seven independent
maximal ties for a nonzero normal guarantee a facet.

The accompanying program **facets.py** performs this enumeration by
integer elimination. In the following list, subtract the third score
from all scores to read a normal in the two-block coordinates. The
complete set consists of the following oriented rays.

* There are 18 positivity rays, assigning \(-[1+a_i\lambda_i]\) to
  one label and zero elsewhere.
* There are 36 pair rays and 48 triple lower rays. Assign
  \(2-|I|+\sum_{i\in I}a_i\lambda_i\) to the labels in a nonempty
  proper subset \(S\) and zero elsewhere, for \(|I|=2,3\).
  The maximum score is twice the indicator of matching the signs on
  \(I\). This gives the first two lines of (1).
* There are 48 upper rays, assigning \(-[1+a_i\lambda_i]\) to
  \(\pi(i)\). The maximum score is minus twice the indicator of the
  full match, giving the last line of (1).

This is also the reduction of the one-sided facet list in
Steffinlongo and Renner, Appendices A–B, to three labels and sign
coordinates. No numerical Bell optimization is used.
