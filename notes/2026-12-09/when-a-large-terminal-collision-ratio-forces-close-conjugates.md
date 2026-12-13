# When a large terminal collision ratio forces close conjugates

Let \(P\) be a monic irreducible reciprocal unit polynomial, with degree \(d\), logarithmic Mahler measure \(H\) and fair collision probability \(c_j\) on its first \(j\) power sites. Suppose \(r_n=c_{n+1}/c_n>1/2\), and put \(s=-2\ln(2r_n-1)\). Group its complex roots under \(z\mapsto1/\bar z\). Each class is one unit-circle root or one pair \(e^{\pm a+2\pi i\theta}\), \(a>0\). Each class has a direction \(\theta\in\mathbb R/\mathbb Z\); a unit-circle root has \(a=0\). Different classes may have the same direction.

There is a constant
\[
 C_* = \frac{(1+\ln2)^2}{16\ln2}=0.2584\ldots
\]
with the following implication. Given \(\epsilon>0\), there exist \(L_\epsilon,c_\epsilon>0\) such that, for all sufficiently large \(n\),
\[
       \frac{dH}{n}>(C_*+\epsilon)s^2                                    \tag{1}
\]
implies that the classes contain at least \(c_\epsilon ns\) **vertex-disjoint pairs of distinct classes**. In each pair both radial parameters are at most \(L_\epsilon/n\) and the directions differ by at most \(L_\epsilon/n\) modulo one. Thus there are close conjugates even after removing the proximity within every reciprocal pair. The constants are independent of the degree, field and measure. For a prime mark with a recovered factor, (1) and the conclusion use the ratio and degree of that native factor. Small-measure nontorsion units are reciprocal by Smyth's theorem. [Native recovery and the two-block determinant (13)](counting-almost-unchanged-binary-collisions-without-an-order-cutoff.md#a-joint-constraint-from-two-consecutive-blocks)

## The cost of separated directions

For every fixed \(A\ge1\) and \(\epsilon>0\) there is \(L=L(A,\epsilon)\) with this property. Select \(z\) singleton classes and \(r\) double classes with \(na\le A\), all their distinct selected classes having directions at mutual distance at least \(L/n\). For \(n\) sufficiently large,
\[
                       z+4r\le (1+\epsilon)n s.                          \tag{2}
\]
Indeed let \(v_j=(\beta_i^j)_{i=1}^d\), for all roots of \(P\), and \(G_n=\sum_{j<n}v_jv_j^*\), \(0\le j<n\). A terminal collision between opposite last digits gives \(d\le n\). The exponential tilt bounds \(\lambda_n=v_n^*G_n^{-1}v_n\le s\). Equivalently, for every complex linear combination \(f(j)\) of the power rows, \(|f(n)|^2\le s\sum_{j<n}|f(j)|^2\). [All-conjugate leverage and exponential tilt](what-near-invariance-of-one-binary-collision-forces-on-the-native-discriminant.md#exponential-tilts-at-both-ends)

For a double class set \(c=(n-1)/2\), \(D=(n+1)/2\), and use the envelope
\[
 h(j)=\frac12\left(\frac{\cosh((j-c)a)}{\cosh(Da)}
                 +3\frac{\sinh((j-c)a)}{\sinh(Da)}\right).
\]
Multiplication by \(e^{2\pi i(j-n)\theta}\) puts it in the span of the two power rows. It has \(h(n)=2\) and \(\sum_{j<n}|h(j)|^2\le n\). In fact the even and odd terms are orthogonal by reflection. The first ratio has modulus at most one, and convexity bounds the second by \(|j-c|/D\), of mean square \((n-1)/(3(n+1))\). For a singleton put \(h(j)=1\). These envelopes have modulus at most two and one-step changes \(O((1+A)/n)\), from \(a\coth(Da)\le a+1/D\).

For directions separated by \(\Delta\), any interval \(I\) of integer sites satisfies
\[
 \sum_{j\in I}\left|\sum_i u_i e^{2\pi i j\theta_i}\right|^2
           \le (|I|+O(1/\Delta))\sum_i|u_i|^2 .
\]
For example enlarge \(I\) by \(B=\lceil1/\Delta\rceil\) at both ends and convolve its indicator with the uniform measure on \([-B,B]\cap\mathbb Z\). This majorant has mass \(|I|+2B\); off the diagonal its Fourier transform has modulus \(O(1/(B\|\theta\|^2))\) by the two geometric sums. The off-diagonal row sum is \(O(1/\Delta)\) by separation. A single direction satisfies the same estimate directly.

Divide the \(n\) sites into \(M\) consecutive intervals with lengths \(n/M+O(1)\). On an interval starting at \(j_0\) first freeze each \(h_i\) at \(j_0\). In the direct sum of the interval norms the squared bound for the frozen synthesis is at most
\[
     \big[n+O_A(n/M+1+M/\Delta)\big]\sum_i|u_i|^2 .
\]
Here the sum of the left-endpoint quadratures for each \(|h_i|^2\) differs from its true sum by \(O_A(n/M+1)\). For the remaining variation telescope in \(j\). Each increment acts on one interval suffix with coefficients bounded by \(O_A(|u_i|/n)\). The triangle inequality and the preceding interval estimate bound its total norm on each interval by \(O_A((1/M+1/n)\sqrt{n/M+1+1/\Delta})\|u\|_2\). Sum the squares across intervals. Choosing first \(M\) sufficiently large and then \(L\gg_{A,\epsilon}M\), the full synthesis has squared norm at most \((1+\epsilon)n\sum_i|u_i|^2\) whenever \(n\Delta\ge L\). Constant phases \(e^{-2\pi i n\theta_i}\) do not affect the bound. Taking \(u_i=h_i(n)\) with those phases in the synthesis gives terminal value \(z+4r\) and coefficient square sum \(z+4r\). The leverage inequality gives (2).

## A necessary clustering condition

Let \(k\) be the number of roots off the circle and \(z=d-k\). Each omitted double class with \(na>A\) costs four units in (2), and there are at most \(nH/A\) of them. On the other classes form the graph joining directions at distance at most \(L/n\). A maximal matching of size \(J\) leaves pairwise separated classes after deletion of its endpoints, losing at most \(8J\) further units. Hence
\[
       d+k\le(1+\epsilon_0)ns+4nH/A+8J .                              \tag{3}
\]
Independently the two-block determinant gives \(2H+(d-k)\ln2/n\le\ln(1+s)\le s\): unit-circle roots contribute \(\ln2\) each, and the others contribute at least twice the total positive radial logarithm times \(n\).

Write \(x=d/(ns),\ y=k/(ns),\ h=H/s\). Then \(0\le y\le x\), \(2h+(x-y)\ln2\le1\). If \(x+y\le1\), these inequalities imply
\[
          xh\le \frac{x}{2}\bigl[1-(2x-1)_+\ln2\bigr]\le C_* .
\]
The maximum on \(x\ge1/2\) is attained at \(x=(1+\ln2)/(4\ln2)\). More generally \(x+y\le1+\delta\) gives \(xh\le(1+\delta)^2 C_*\) by rescaling all three variables. Choose \(\delta>0\) so that this last bound is below \(C_*+\epsilon\). Then choose \(\epsilon_0<\delta/4\), \(A>8/\delta\), and \(L\) from (2). Since \(h\le1/2\), (1) and (3) give \(J>\delta ns/16\). Increasing \(L\) to include the radial cutoff proves the assertion.

In particular, on any collection with \(o(ns)\) such disjoint pairs at every fixed radial and angular cutoff, the joint upper bound is \(dH/n\le(C_*+o(1))s^2\) as \(n\to\infty\). For that collection the fixed-height counting argument from (12) gives the corresponding leading upper exponent \(8C_*/\ln2=2.98\ldots\) times \(\eta^2\) as the fixed terminal deficit threshold \(\eta\) tends to zero after the prime limit. The argument leaves open how many algebraic units have the clusters in (1).

## A bound from the companion matrix modulo primes

Suppose now that \(P\) is nontorsion. The following additional constraint works at all signatures and does not require reciprocity. For each \(1\le v\le2n\) one has
\[
  \sum_\ell \ln\ell\sum_{b\mid v}
       \deg\gcd_{\mathbb F_\ell[T]}(\bar P,\bar\Phi_b)
    \ \le\ \ln|N(1-\beta^v)|
    \ \le\ \sum_i\ln(2\cosh(n\ln|\beta_i|))
    \ \le\ n\ln(1+s).                                                   \tag{4}
\]
Here \(\Phi_b\) is the cyclotomic polynomial. The sum on the left is finite and counts residual multiplicities. Multiplication by \(\Phi_b\) on the integral power order has residual nullity equal to the gcd degree, hence its nonzero determinant has at least that many factors of \(\ell\). Multiply over \(b\mid v\). The unit norm gives \(\prod_i(1+|\beta_i|^v)=\prod_i2\cosh((v/2)\ln|\beta_i|)\); the remaining bounds follow by monotonicity and (13) of the two-block theorem.

In particular fix one prime \(\ell\), a step \(t\le2n\), and set \(g=\deg\gcd(\bar P,T^t-1)\) and \(j=\lfloor\log_\ell(2n/t)\rfloor\). Then
\[
                    (j+1)g\ln\ell\le n\ln(1+s).                          \tag{5}
\]
In \(T^{t\ell^j}-1\) the factor \(T^t-1\) and each of the \(j\) factors \(\Phi_{\ell^i}(T^t)\) are divisible by \(T^t-1\) after reduction. Each integral resultant therefore contributes at least \(g\) factors of \(\ell\), at the same exponent \(v=t\ell^j\) used in (4). This deals with the full companion matrix including its unipotent part. A bound in terms of the degree and measure alone, using a Vandermonde product over multiples, is also known. [Earlier common-period bound (5)](how-large-the-odd-periods-of-one-slow-binary-multiplier-must-be.md#one-common-odd-period)

For example, if the full companion matrix modulo two has period \(t\le n\), (5) imposes the additional cost \(d\ln4\le n\ln(1+s)\). Combining it with (14) of the two-block theorem gives
\[
 \frac{dH}{n}\le \frac{\operatorname{arcosh}2}{2\ln^2 4}\ln^2(1+s).
\]
Indeed \(w=2nH/d\) has cost \(\max\{\ln4,\ln(2\cosh w)\}\). Dividing \(w\) by its squared cost gives the maximum at \(w=\operatorname{arcosh}2\), above the unconstrained optimizer \(0.74914\ldots\). The fixed-height counting argument then gives leading exponent \(3.95454\ldots\,\eta^2\) on this subcollection. More generally if a fixed prime sees residual nullity \(g\ge\delta d\) at \(t=o(n)\), (5) and \(2H\le\ln(1+s)\) give \(dH/n=o(\ln^2(1+s))\) for fixed \(\delta>0\). All these arithmetic conclusions concern the native factor recovered at the observed width.
