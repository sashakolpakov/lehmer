# How flat the resolvent count is at interior powers

Let \(P\) be the minimal polynomial of an algebraic unit \(a\), of degree \(d\) and log Mahler measure \(H\). At any odd prime with \(P(x)=0\bmod p\), take the weighted counts \(C_N(z)\) from the [two-count test](a-monotone-resolvent-test-for-the-last-power-in-the-prime-cycle.md). For \(0\le i<N\) write
\[
 D_{N,i}=1-\frac{C_N(x^i)}{C_N(0)},\qquad m=\min(i,N-1-i).
\]
There are absolute constants \(c,C,H_0>0\) such that for \(0<H<H_0\), at every such prime and every width,
\[
 D_{N,i}\le C\left(H e^{-c/H}+\frac{d\ln(2+m)}{1+m}\right).                         \tag{1}
\]
The same estimate holds in the additive group of \(\mathbb Z[a]\) with \(a\) in place of \(x\). For a fixed source at \(N=\lceil\log_2p\rceil\), the two endpoint deficits tend to \(e^{g(P)}-1=H+O(H^2)\), where \(0\le H-g(P)\le CH e^{-c/H}\). The limsup at positions whose distance from both ends tends to infinity is at most \(C H e^{-c/H}\). These constants are independent of the source. The width for (1) to give its exponential term can depend on the degree.

## A bound on the whole frequency distribution

For a character variable \(h\) use \(t_i=h x^i/p\bmod1\) in the field, and \(t_i=h(a^i)\in\mathbb R/\mathbb Z\) on the native character torus. Put \(s(t)=\sin^2(\pi t)\), \(f(t)=(1+2s(t))^{-1}\), and \(b(t)=1-2s(t)/3\). Write \(Z_N[k]\) for the Haar mean of \(\prod_{i<N}k(t_i)\). Under Haar probability tilted by \(\prod_i f(t_i)\), denoted by \(\rho_N\), Fourier inversion gives \(D_{N,i}=2\,\mathbb E_{\rho_N}s(t_i)\).

The following exponential-moment bound holds on either group, including at a field multiplier with no specified source.
\[
 \mathbb E_{\rho_N}\exp\!\left(\frac1{256}\sum_{i<N}s(t_i)\right)
       \le \frac{Z_N[b]}{Z_N[f]}.                                         \tag{2}
\]
To prove it set \(\epsilon=1/128\) and \(G(t)=b(t)^{1-\epsilon}b(2t)^\epsilon\). For \(s=s(t)\) one has \(b(t)/f(t)=1+(4/3)s(1-s)\) and \(b(2t)=1-(8/3)s(1-s)\). Since \(\ln(1+y)\ge y/(1+y)\), one gets \(\ln(b/f)\ge s(1-s)\). Also \(\ln[b(2t)/b(t)]\ge-8s\) by the derivative bound for \(\ln\) on \([1/3,1]\). On \(s\le7/8\) it follows that \(\ln(G/f)\ge s/16\). On \(s\ge7/8\) one has \(b(2t)/b(t)\ge17/10\), so \(\ln(G/f)\ge s/256\) there as well. Multiply the pointwise inequalities. Hölder bounds \(Z_N[G]\le Z_N[b]\), since doubling the character preserves Haar in both groups. The factor at the doubled frequency supplies a strict gain even at \(t=1/2\), where \(b(t)=f(t)\).

In the native group the biased binary difference with Fourier kernel \(b\) satisfies \(Z_N[b]\le e^{-N(H-C_0H^3)}\) for all widths and small \(H\), with \(C_0\) absolute. Also \(Z_N[f]\ge e^{-NH-C_1d\ln(2N)}\). For the latter bound use \(f\) as the difference kernel of two nonnegative geometric digits. With probability at least \(1/2\) every digit in one word is \(\le C_2\ln(2N)\). The sums of such words have embeddings bounded by \(C_2N\ln(2N)r_\sigma\), with \(r_\sigma=\max(1,|\sigma a|)^N\). In each real coordinate and in both coordinates of each complex plane, partition the ranges into intervals of length \(r_\sigma e^{-NH/d}/4\). Two sums in the same box have difference of absolute norm less than one, since \(\prod_\sigma r_\sigma=e^{NH}\) with complex embeddings counted twice. Distinct algebraic integers have nonzero integral difference norm. At most \((C_3 N\ln(2N))^d e^{NH}\) boxes occur. Cauchy–Schwarz on the event gives the claimed collision lower bound. [Finite biased binary estimate, equation (1)](../../solved-conjectures/research/lehmer-mahler-measure/biased-binary-differences-and-the-largest-polynomial-residue-class.md)

Jensen in (2) now gives the native average \(N^{-1}\sum_i D_{N,i}\le C(H^3+d\ln(2N)/N)\). Under the \(f\) tilt, adding sites decreases every \(D_{N,i}\) by the cosine correlation inequality. The interval of radius \(m\) about \(i\) contains a copy of every placement of a width-\(m+1\) interval having \(i\) as one of its sites. Translate exponents using the unit \(a\). The single native \(D_{N,i}\) is therefore at most the mean of the \(m+1\) one-site deficits at width \(m+1\).

Passing to a quotient also decreases each deficit. To see it on the native torus, impose the equations of the dual subgroup using tilts by positive multiples of cosine characters from a lattice basis of the evaluation kernel. As the common multiplier tends to infinity the tilted Haar law converges to Haar on the annihilator, before applying the fixed \(f\) weights. Cosine correlation positivity at every intermediate tilt gives the comparison. This gives (1) with the weaker height term \(CH^3\). The endpoint limit follows from the fixed-source last-increment theorem and the exact identity \(D_{N,0}=D_{N,N-1}=e^{u_N}-1\). [Cosine correlation inequality](https://doi.org/10.1007/BF01646537) · [Pinning to additive quotients](the-last-resolvent-increment-at-a-cyclotomic-factor.md) · [Fixed-source endpoint limit](a-monotone-resolvent-test-for-the-last-power-in-the-prime-cycle.md)

## Exponential accuracy from the pressure of a Gaussian sum

Write \(e(t)=1-\cos(2\pi t)\), \(L=-2\ln(1-\alpha)=\ln((2+\sqrt3)/2)\) and \(\alpha=2-\sqrt3\). The exact expansion \(-\ln f(t)=\sum_{j\ge1}c_j e(jt)\), \(c_j=2\alpha^j/j\), has \(\sum c_j=L\). At any \(0\le\delta<c_1\), the function \(f(t)e^{\delta e(t)}\) is a geometric mean of \(e^{-(L-\delta)e(jt)}\) over integer dilations. Use weights \((c_1-\delta)/(L-\delta)\) at 1 and \(c_j/(L-\delta)\) elsewhere. Each dilation preserves Haar on the native torus, so Hölder gives
\[
 Z_N[f\exp(\delta e)]\le Z_N[\exp(-(L-\delta)e)] .
\]
Pass to the infinite mixture by uniform convergence, or apply Jensen to the normalized products using the common Haar integral. On an odd prime cycle the same proof works with \(L_p=\sum_{p\nmid j}c_j=L+(2/p)\ln(1-\alpha^p)\) in place of \(L\), because the omitted terms have \(e(jt)=0\).

For the native heat integral the available pressure estimate is
\[
 \frac1N\ln Z_N[\exp(-t e)]\le -H+C H\exp[-B(H)t/H],
 \qquad B(H)=\max_{r\ge1,\ r\in\mathbb Z}10rH e^{-2rH}.                 \tag{5}
\]
Indeed the bound with 8 in place of 10 is the power-subsequence and discrete-Gaussian estimate referenced below. It passes from the limiting pressure to every finite \(N\) by supermultiplicativity of zero-return probabilities for heat, which is a convolution of symmetric Poisson jumps. For the improved constant use
\[
 e(t)\ge 10\left(\tfrac45\|t\|^2+\tfrac15\|2t\|^2\right)
\]
where \(\|t\|\) denotes distance to the nearest integer. On \(0\le t\le1/4\) the right side is \(16t^2\) and \(\sin(\pi t)/t\) decreases. On \([1/4,1/2]\) the difference is concave and vanishes at both endpoints. Reflection covers the circle. In the referenced proof, after Hölder on power subsequences reduces the parameter to \(rt\) at a unit of log measure \(rH\), apply Hölder once more to this two-dilation inequality. This bounds the integral by that of \(\exp(-10rt\|y\|^2)\) per site, since doubling preserves Haar. The same discrete-Gaussian comparison now has parameter \(5rt/\pi^2\) and error exponent \(10rt e^{-2rH}\). This proves (5), with the same compact range argument for \(rH\). In particular \(B(H)\to5/\mathrm e\) and \(B(H)\ge(5/2)\ln2\) for \(0<H\le\ln2\). [Power-subsequence pressure bound, equations (6) and (7)](../../solved-conjectures/research/lehmer-mahler-measure/the-entropy-of-slow-modes-at-reductions-of-an-algebraic-unit.md)

Apply Jensen to the exponential moment under \(\rho_N\), use the packing lower bound for \(Z_N[f]\), and apply the placement and quotient arguments already proved. For every \(0<\delta<c_1\) this gives
\[
 D_{N,i}\le \frac C\delta
 \left(H\exp[-B(H)(L-\delta)/H]+\frac{d\ln(2+m)}{1+m}\right).            \tag{6}
\]
Taking \(\delta=L/2<c_1\) gives (1) with an absolute \(c>0\). Taking \(\delta=H/B(H)\) for small \(H\) gives the stronger deep-site limit \(O(\exp[-B(H)L/H])\) at each fixed source. Setting \(\delta=0\) in the partition comparison gives
\[
 0\le H-g(P)\le C H\exp[-B(H)L/H].
\]
The leading coefficient \(B(H)L\) in the exponent tends to \((5/\mathrm e)\ln((2+\sqrt3)/2)\). This is an upper bound on the error.

## Random sums of interior powers

Choose any \(k\) positions \(i_j\), repetitions allowed, each at depth at least \(m\). With independent uniform signs \(\xi_j\) and \(Y=\sum_j\xi_j x^{i_j}\), one has at every such prime
\[
 \mathbb E_\xi\!\left[1-C_N(Y)/C_N(0)\right]
 \le C k\left(H e^{-c/H}+\frac{d\ln(2+m)}{1+m}\right).                         \tag{3}
\]
Conditional on \(h\), the mean real character at \(Y\) is \(\prod_j\cos(2\pi t_{i_j})\). Telescoping gives \(1-\prod_j c_j\le\sum_j(1-c_j)\) for \(c_j\in[-1,1]\). Integrate and use (1). For independent lazy signs with probabilities \(1/6,2/3,1/6\) at \(-1,0,1\), the single characteristic function is \(b\). Since \(-\ln b(t)\le(\ln3)s(t)\), Jensen gives
\[
 \mathbb E\,[C_N(Y)/C_N(0)]\ge
 \exp\!\left[-C k\left(H e^{-c/H}+\frac{d\ln(2+m)}{1+m}\right)\right].          \tag{4}
\]

For a hypothetical sequence \(H\downarrow0\), take the prime limit at each fixed source first. Then (3) with (6) gives relative counts tending to one for typical signed sums of \(k\exp[-B(H)L/H]\to0\) interior powers. This concerns offsets of the count at a single multiplier. The number of different field multipliers with a near-one endpoint ratio is a separate quantity in the proposed contradiction.
