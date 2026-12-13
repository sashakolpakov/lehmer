# What near-invariance of one binary collision forces on the native discriminant

For a nontorsion algebraic unit \(\beta\) of degree \(d\), let \(c_m\) be the probability that two independent fair binary sums on \(1,\beta,\ldots,\beta^{m-1}\) agree, \(r_m=c_{m+1}/c_m\), and \(a=2r_m-1\). Write \(P\) for its monic minimal polynomial, \(H=\ln M(P)\), \(h=\ln\max_\sigma|\sigma\beta|\) and \(E_m=-\ln c_m\). Three constraints apply at individual widths. For \(a>0\),
\[
 a\le\exp[-(e^{2H}-1)/2],\qquad
 \frac d{2m}\le\frac{-2\ln a}{1-2\ln a}.                              \tag{1}
\]
At any sequence with \(r_m\to1\),
\[
 \frac{E_m}{m}\le
       \frac{d\ln d-\ln|\operatorname{disc}P|}{2m}+o(1).               \tag{2}
\]
In particular an almost injective prefix on the exponential scale, \(E_m/m\to\ln2\), at these same near-invariant steps requires \(d\ln d-\ln|\operatorname{disc}P|\ge(2\ln2-o(1))m\). For a sequence with discriminant deficit \(o(m)\), a near-one ratio instead forces \(c_m=e^{-o(m)}\). The discriminant is that of the power order.

## Exponential tilts at both ends

For an additive list with columns \(v_i\), write \(\mu\) for its endpoint law, \(c=\sum\mu^2\), \(f=\mu/\sqrt c\) and \(\pi=f^2\). Given the full difference tape of two words conditioned on collision, the centered common endpoint is a sum of independent signs times \(v_i/2\) on the agreement sites. Its conditional mean is zero for every such tape. Hence for every real linear test \(X\) on the group and real \(s\), the centered \(\pi\) obeys
\[
 \mathbb E_{\pi} e^{s(X-\mathbb E_\pi X)}
             \le \exp\!\left[\frac{s^2}{8}\sum_i X(v_i)^2\right].
\]
Tilting by \(sX\) on one factor of \(\sum f(z)f(z-v)\) and by \(-sX\) on the other, Cauchy–Schwarz gives the upper bound \(\exp[-sX(v)/2+s^2\sum_i X(v_i)^2/8]\) after choosing the sign of \(s\). Optimizing \(s\) gives
\[
 \langle f,T_v f\rangle\le
      \exp\!\left[-\frac{X(v)^2}{2\sum_i X(v_i)^2}\right].             \tag{3}
\]
A nonzero numerator with zero denominator forces disjoint supports. This is the [posterior-carry affinity bound](collision-loss-at-a-seam-of-the-original-binary-word.md).

In the expanding realified conjugate coordinates take \(A_i\) to be the column for \(\beta^i\). For \(m\) at least the number of these coordinates, \(G_m=\sum_{i<m}A_iA_i^{\mathsf T}\) is positive definite by Vandermonde independence. The optimal squared quotient in (3) for the terminal shift is \(\lambda=A_m^{\mathsf T}G_m^{-1}A_m\). The determinant ratio \(\det G_{m+1}/\det G_m=1+\lambda\) is at least \(e^{2H}\), by shifting all \(m\) columns once and adding \(A_0\). Since \(a=\langle f,T_{\beta^m}f\rangle\), (3) proves the first bound in (1). At shorter \(m\), independence gives \(a=0\). [Expanding Gram determinant and the fair bridge](reading-all-short-fair-collision-profiles-from-two-punctured-eigenvalues.md#a-one-step-estimate-from-all-expanding-conjugates)

For the second bound take all realified coordinates and the Gram matrix \(G\) on \(2m\) sites. The condition \(a>0\) gives a nonzero degree-\(m\) signed return and hence \(d\le m\). Each position \(i\) has \(m\) consecutive neighbors on at least one side. Adding it to those neighbors has the same ratio \(r_m\) by dilation. Put \(s_i=A_i^{\mathsf T}G^{-1}A_i\). There is a real linear test with \(X(A_i)=1\) and \(\sum_{j\ne i}X(A_j)^2=1/s_i-1\), by taking \(X(v)=A_i^{\mathsf T}G^{-1}v/s_i\). Applying (3) on just the neighbors implies \(s_i\le(-2\ln a)/(1-2\ln a)\). Sum over \(i\), using \(\sum_i s_i=d\).

At every prime this second part also bounds \(D/(2m)\), where \(D\) is the real rank of the abelian group on \(2m\) formal sites modulo all true signed returns among them. In that group every shorter binary partition agrees with the prime partition, and the real tests factor through its quotient by torsion. Projected zero columns have \(s_i=0\) and contribute nothing to the trace. [Prime relation rank and native factor recovery](a-single-terminal-collision-ratio-at-each-prime.md)

## Prefix collision and discriminant deficit

Put \(\Delta=d\ln d-\ln|\operatorname{disc}P|\). The [dyadic carry bound for fair collision entropy (5)](collision-loss-at-a-seam-of-the-original-binary-word.md#the-discriminant-estimate-also-controls-the-collision-rate) and its [explicit constant (3)](posterior-carries-across-disjoint-binary-blocks.md) give for \(m\ge d\)
\[
 E_m\le mH+\frac{\Delta}{2}+\frac d2\ln(1+m/d)+dH+Cd .               \tag{4}
\]
Indeed the limiting collision rate is at most \(H\) by the usual embedding bound on native support, and the smaller squared radius at each equal-length seam is at most \(m\). Equation (1) gives \(H=o(1)\) and \(d=o(m)\) if \(r_m\to1\). The final three terms after \(\Delta/2\) in (4) are then \(o(m)\). This proves (2), and also requires \(d\ge(2\ln2-o(1))m/\ln m\) in the almost injective case since \(|\operatorname{disc}P|\ge1\). The inequalities hold at prime prefixes with the same binary partition. If a measured prime ratio gives a marked \(P\) with native ratio differing by \(o(1)\), the upper on the native entropy also bounds the prime entropy by reduction.

For every irreducible unit radical \(P(T^b)\) its discriminant has absolute value \(b^{bd}|\operatorname{disc}P|^b\), by taking the norm of the derivative at a root. Its deficit is exactly \(b\Delta\). Thus passing to arbitrarily large full radical degree preserves the deficit per site at widths multiplied by \(b\). The hypotheses of (2) still allow growing native discriminant deficits of order \(m\) or larger.

## Refining the small-house constant at one fixed step

For every sequence of nontorsion units with \(h\to0\), uniformly in the chosen widths,
\[
               \liminf \frac{1-r_m}{h}\ \ge\ 0.5307 .                 \tag{5}
\]
The normalization uses the largest expanding modulus and takes any conjugate angle. For a Salem number \(h=H\); the same conclusion holds after taking a full radical when normalized by the seed's house and using its shorter lane width, since the terminal ratio is exactly the one on that seed lane.

Put \(\epsilon=1-r_m\). On the additive dual torus the squared Fourier product has factors \(0\le F_i\le1\). Shifting the frequency by the dual automorphism for multiplication by \(\beta\) preserves Haar measure. Therefore
\[
 c_j-2c_{j+1}+c_{j+2}
           =\int (1-F_{-1})(1-F_j)\prod_{0\le i<j}F_i\ge0 .
\]
In particular every later absolute drop is at most \(\epsilon c_m\). This is the [two-ended convexity identity](../../solved-conjectures/research/lehmer-mahler-measure/the-fair-binary-collision-at-one-physical-scattering-frequency.md#convexity-in-the-delay).

Set \(A=1/4,\ t=\lfloor A/h\rfloor,\ j=m+t\). It suffices to consider a subsequence where \(\epsilon/h\to k\le0.531\). We have \(c_j\ge (1-t\epsilon)c_m\), and \(1-r_j\le\epsilon/(1-t\epsilon)\). In the common-endpoint bridge at width \(j\), the probability \(p_s\) of agreement at site \(j-s\) satisfies, for \(1\le s\le t\),
\[
 p_s=\frac{c_{[0,j)\setminus\{j-s\}}}{2c_j}
        \le \frac{c_{j-s}}{2c_j}
        \le\frac12\left(1+\frac{s\epsilon}{1-t\epsilon}\right).
\]
The first inequality drops all bits later than the removed site. The second sums at most \(s\) later absolute drops. Choose an embedding of modulus \(e^h\) and the real coordinate \(X(v)=\Re(\sigma v/(\sigma\beta)^j)\). It increases by one at the terminal bit and has conditional variance at most \(\tfrac14\sum_{s\le j}e^{-2hs}{\bf1}_{\{\mathrm{agreement\ at}\ j-s\}}\). Conditional means coincide. Thus
\[
 4\operatorname{Var}_{\pi}X
       \le \sum_{s\le j}e^{-2hs}p_s
       \le\frac{P_A(k)+o(1)}{2h},\qquad
 P_A(k)=\frac{1+e^{-2A}}2+
             \frac{k[1-(1+2A)e^{-2A}]}{4(1-kA)} .
\]
Here \(p_s\le1\) for \(s>t\), and the two finite geometric sums converge after rescaling to the integrals of \(e^{-2x}\) and \(xe^{-2x}\) on \([0,A]\). The commutator bound from the expanding Gram proof gives \(2r_j-1\le[1+(4\operatorname{Var}_{\pi}X)^{-1}]^{-1/2}\). Hence \(1-r_j\ge h/(2P_A(k))+o(h)\), and
\[
               2k P_A(k)\ge1-kA .
\]
The left side increases and the right side decreases for \(0\le k\le0.531\). At \(A=1/4,\ k=0.5307\) the left side is strictly smaller, as follows already from \(0.60653<e^{-1/2}<0.60654\). The unique crossing is approximately \(0.53074875\). This proves (5). It improves the coefficient \(1/2\) in the one-step small-\(H\) expansion of (1) when one expanding modulus accounts for sufficiently much of the Mahler measure. It gives no absolute lower bound on \(1-r_m\) as \(H\to0\).
