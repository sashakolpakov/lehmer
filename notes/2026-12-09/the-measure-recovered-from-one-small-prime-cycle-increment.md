# The measure recovered from one small prime-cycle increment

Let \(n=\lceil\log_2p\rceil\), \(u=\ln(2-C_n(1)/C_n(0))\), and suppose \(\varphi(\operatorname{ord}_p x)\ge\kappa\ln p\) for fixed \(\kappa>0\). At every sufficiently large prime and sufficiently small \(u\), the unit polynomial \(Q\) recovered by the [last-increment construction](a-monotone-resolvent-test-for-the-last-power-in-the-prime-cycle.md) can be chosen so that each of its marked irreducible factors \(P\) satisfies
\[
 \deg P\le C n u,\qquad \ln M(P)\le u+C\exp(-c/\sqrt u).                  \tag{1}
\]
A marked factor vanishes at \(x\bmod p\). At least one exists, and the order condition makes it noncyclotomic. For the entire product with multiplicities the previous bound \(\ln M(Q)\le u+O(u^3)\) applies. At reductions of a fixed irreducible source with \(0<H=\ln M(P)<\ln2\), the limiting increment lies in \([H-CH e^{-c'/H},H]\) for small \(H\). This last statement follows from the native pressure estimate. [Pressure and endpoint comparison](how-flat-the-resolvent-count-is-at-interior-powers.md#exponential-accuracy-from-the-pressure-of-a-gaussian-sum)

## Choosing the projection scale

In the last-increment construction use \(e^{2w}=\epsilon_0/u\), where \(\epsilon_0>0\) is a sufficiently small absolute constant. The positive codimension argument there uses a heat parameter \(\lambda=K e^{2w}\), with \(K\) sufficiently large and fixed first. Its lower bound on the character integral is \(3^{-n/2}\exp(-m u-4K\epsilon_0 m)\) for \(m\le3n\). Since \(\ln\sqrt3<0.9\ln2\), choose \(\epsilon_0\), then the upper threshold on \(u\), so the lower bound exceeds \(p^{-0.9}\) for large \(p\). The zero-codimension upper bound is at most \(p^{-0.9}\). The projection therefore exists at a common width at least \(2n\), with quotient rank \(k\le(\ln p)/w\). Every rank-\(j\) sublattice of its projected congruence lattice \(\Gamma\) has determinant at least \(e^{wj}\). The proof using a signed binary relation gives the monic unit polynomial \(Q\) just as before, since the relative binary transfer error tends to zero per site at this slope. [Projection and unit boundary coefficients](a-monotone-resolvent-test-for-the-last-power-in-the-prime-cycle.md#recovering-the-full-algebraic-quotient)

## The cost of the truncated geometric digits

Take \(M\) to be a power of two in \([e^w,2e^w]\). A nonnegative geometric digit of parameter \(\alpha=2-\sqrt3\), taken modulo \(M\), has independent bits of weights \(j=1,2,4,\ldots,M/2\) and odds \(\alpha^j\). Dropping its independent high quotient changes each log collision probability for a width \(N\) by \(O(N\alpha^M)\), for both field and native returns.

For the difference of two such truncated digits, the exponential-tilt bound for a projected atom relative to zero uses one factor
\[
 B_M(s)=\prod_{j=1,2,4,\ldots,M/2}
       [1+b_j(\cosh(js)-1)],\qquad 0\le b_j\le\min(1,4\alpha^j)
\]
at each original coordinate. Indeed for a Bernoulli probability \(a=\alpha^j/(1+\alpha^j)\) the tilt factor has \(b_j=\theta/(2-\theta)\), \(\theta=4a(1-a)\). If \(|s|\le|\ln\alpha|/2\), use \(\cosh(js)-1\le (js)^2 e^{j|s|}/2\) and sum \(j^2\alpha^{j/2}\) to obtain \(\ln B_M(s)\le C s^2\). For larger \(|s|\), each logarithm is at most \(j|s|\), giving \(\ln B_M(s)\le M|s|\le CM s^2\). Thus the subgaussian parameter in the bound on the projected sum grows only linearly with \(M\). [Relative atom estimate, equation (3)](../../solved-conjectures/research/lehmer-mahler-measure/when-a-modular-binary-collision-is-already-an-algebraic-collision.md#bounding-each-projected-atom-relative-to-the-zero-atom)

In the orthogonal projection \(\Pi\), the tilt arguments have squared sum \(\sum_i\langle v,\Pi e_i\rangle^2\le\|v\|^2\). Optimizing \(-\langle v,z\rangle+CM\|v\|^2\) bounds the relative mass of \(z\) by \(\exp[-\|z\|^2/(4CM)]\). The weakly stable lattice Gaussian bound on \(\Gamma\) gives total relative mass at most \((1-\exp[-c e^{2w}/M])^{-k}\). Writing \(K_N=-\ln Z_N\) for the field and \(K_N^Q\) for the native quotient, for \(N=n,2n\) one obtains
\[
 0\le K_N^Q-K_N\le C N\alpha^M-k\ln(1-e^{-c e^{2w}/M})
                  \le C n e^{-c'/\sqrt{u}} .
\]
The last estimate uses \(M\asymp e^w\) and \(k\le n\). [Weakly stable lattice bound, Corollary 4.4](https://arxiv.org/abs/2610.29238)

Field increments after width \(n\) are at most \(u\). Native increments are decreasing, so dividing the native doubling difference by \(n\) gives \(g(Q)\le u+C e^{-c/\sqrt u}\) for its limiting rate. The original doubling argument on the rank-\(k\) torus still yields \(k\ll nu\), and the earlier fixed biased-digit lower bound still yields \(\ln M(Q)\le u+O(u^3)\). Every irreducible factor is an additive quotient, hence \(g(P)\le g(Q)\). Write \(H_P=\ln M(P)\). For \(H_P>0\) we have \(H_P=O(u)\); the sharper irreducible pressure comparison gives \(H_P-g(P)\le C H_P e^{-b/H_P}\). Absorbing this into the transfer error proves (1). The case \(H_P=0\) satisfies (1) directly.

The inequality bounds the height from above when a slow multiplier is found. The uniform positive lower bound for \(u\) at high order would settle the subset-sum question.
