# How a single new power tests the expanding conjugates

Let \(S_m(x)\) be the distinct sums of binary words on \(1,x,\ldots,x^{m-1}\) and put \(Y_m=|S_m(x)|\). For a nonzero algebraic multiplier \(\alpha\), write \(h_1\ge\cdots\ge h_d>0\) for the logs of the moduli of its expanding conjugates. Define
\[
  H_\gamma=\sum_i(h_i-\gamma)_+,\qquad H=H_0,\qquad
  U_m(\gamma)=\sum_{j=1}^m e^{-2j\gamma},\qquad
  s_m=\sup_{0\le\gamma<h_1}
                   \sqrt{\frac{e^{2H_\gamma}-1}{U_m(\gamma)}} .
\]
For a nonempty expanding list, at *every* width \(m\ge1\) one new power gives
\[
 \frac{Y_{m+1}-Y_m}{Y_m}\ \ge             \frac{1}{1+\lfloor 1/s_m\rfloor},\qquad
 s_m\ge\max\left\{
     \sqrt{\frac{e^{2H}-1}{m}},\ 
     \max_{1\le k\le d}\frac{h_1+\cdots+h_k}{\sqrt{k}}
                   \right\}.                                            \tag{1}
\]
In particular a gain smaller than \(\varepsilon Y_m\) forces both \(H\le\tfrac12\ln[1+m(\varepsilon/(1-\varepsilon))^2]\) and \(\sum_{i\le k}h_i\le\sqrt{k}\,\varepsilon/(1-\varepsilon)\) for \(0<\varepsilon<1\). The individual run bound underlying (1) applies to every odd prime with the indicated common end relation below. The case \(s_m>1\) gives exact doubling. The same lower bounds can be computed using the contracting conjugates and their negative log moduli, by reversing the words and replacing \(\alpha\) by \(1/\alpha\).

## A polynomial from the two ends of a run

At a prime suppose \(S_m(x)\) is proper. Its components in the cyclic ordering with step \(x^m\) are consecutive runs. Each contributes exactly one new value when the next bit is allowed. The same is true on infinite lines in characteristic zero. Consider a run \(y,y+x^m,\ldots,y+Lx^m\), and choose binary representatives \(P_0,\ldots,P_L\) of degree less than \(m\). Each polynomial
\[
                      T^m+P_i(T)-P_{i+1}(T)
\]
is a signed return of exact degree \(m\), with leading coefficient one. If the returns of this form share an algebraic root \(\alpha\ne0\), subtraction along this run gives \(L\alpha^m=(P_L-P_0)(\alpha)\). For a native word the equality holds immediately. Define \(Q(z)=L-z^m(P_L-P_0)(1/z)\). It has constant coefficient \(L\), all other coefficients bounded in modulus by one, and a zero at the inverse of every expanding conjugate of \(\alpha\) when \(L>0\).

On the circle of radius \(r=e^{-\gamma}\), Jensen's formula gives \(\int\ln|Q(re^{it})|\,dt/(2\pi)\ge\ln L+H_\gamma\). The inequality includes the circle \(r=1\), by continuity of the logarithmic mean in the radius. Parseval and the arithmetic-geometric mean bound now give
\[
                   L^2 e^{2H_\gamma}\le L^2+U_m(\gamma).
\]
Hence every run contains at most \(1+\lfloor1/s_m\rfloor\) sites. Summing their lengths proves (1). For the second estimate in (1), \(\gamma=0\) gives the first term. For \(\gamma>0\), \(1/U_m(\gamma)\ge e^{2\gamma}-1\). Use \((e^{2\gamma}-1)(e^{2H_\gamma}-1)\ge4\gamma H_\gamma\), together with
\[
 \max_{\gamma\ge0}4\gamma H_\gamma
    =\max_{1\le k\le d}\max_{\gamma\ge0}
            4\gamma(h_1+\cdots+h_k-k\gamma)
    =\max_{1\le k\le d}(h_1+\cdots+h_k)^2/k .
\]
Here \(H_\gamma\) is the maximum of the sorted partial sums minus \(k\gamma\), allowing also \(k=0\). The inverse inequalities follow from \(1/(1+\lfloor1/s\rfloor)\ge s/(1+s)\).

For a physical prime one can use the nonzero roots of the monic integer gcd of **all degree-\(m\) signed returns with leading coefficient one**. All of its nonzero roots, including multiplicity, occur in the reversed polynomial of every positive-length run. Thus one may use their combined exterior log moduli in (1). If there is no such return, the two translates are disjoint and the support doubles. If a common root exists, a complete cyclic run is impossible: traversing the full circle and using the same initial and final representative would give \(p\alpha^m=0\) in characteristic zero. A common root for the end relations alone suffices even if other modular equalities do not lift. [Runs at the next power](../../solved-conjectures/research/lehmer-mahler-measure/how-many-intervals-can-contain-a-small-binary-power-sumset.md) · [Earlier individual-increment bound](../../solved-conjectures/research/lehmer-mahler-measure/what-one-increment-of-binary-power-sums-forces.md)

For any mask of earlier sites the proof uses the smaller sum of \(e^{-2(m-i)\gamma}\) over the allowed positions \(i\). The extra digit can also run from \(0\) to \(k\) instead of two choices. Natively any fiber of addition of this digit has at most \(1+\lfloor1/s_m\rfloor\) members: for two members at distance \(L\) in the new digit the endpoint difference directly gives the same \(Q\). Thus the enlarged support has at least \((k+1)Y_m/(1+\lfloor1/s_m\rfloor)\) elements. This latter bound transfers to a prime if equalities for the enlarged digit lift.

## Prime windows and the original logarithmic width

Write \(f(m)=(\ln\ln(5m)/\ln(2m))^3\). There is an absolute \(c>0\) such that for every sufficiently large prime and every \(x\) of order greater than \(\sqrt p\), **simultaneously at every \(m\ge1\) with \((m+1)^{3m/2}<p\)**,
\[
                   Y_{m+1}\ge Y_m\left(1+c\sqrt{f(m)/m}\right).        \tag{2}
\]
Indeed if there is an end relation, take one, remove its initial power of \(T\), and choose a monic irreducible factor \(P\) vanishing at \(x\bmod p\). Its constant term is a unit and its degree \(D\le m\). Jensen and Parseval give \(M(P)\le\sqrt{m+1}\). For any signed return \(W\) of degree at most \(m\), a nonzero value at a root of \(P\) would have an integer norm divisible by \(p\) and bounded by
\[
                    (m+1)^D M(P)^m\le(m+1)^{3m/2}<p .
\]
Thus every such return lifts. The factor is nontorsion: a root of unity of order \(j\) and degree at most \(m\) either has \(p\mid j\) and degree at least \(p-1\), or reduces to a root of the same order. In the latter case \(\varphi(j)\ge\sqrt{j/2}\) excludes \(j>\sqrt p\) for all the specified widths at large \(p\). Dobrowolski's estimate gives \(H=\ln M(P)\gg f(m)\), including bounded degrees by finiteness at bounded measure. Apply (1). [Dobrowolski's theorem](https://doi.org/10.4064/aa-34-4-391-401)

At \(n=\lceil\log_2p\rceil\), a common density-one set of primes gives the following alternative at every \(x\) of order greater than \(\sqrt p\). Either the fair collision entropy is at least \(c_0n\), hence \(Y_n\ge e^{c_0n}\), or (2) holds for **every individual step** \(1\le m\le n\). To see this, choose \(c_0\) small enough in the full-partition sieve that the protected width is at least \(n+1\). Indeed the sieve gives \(B\sim\ln p\) up to \(O(c_0^2 n+\ln^2 n)\), and \(\ln V_n\ll c_0 n\ln(2+1/c_0)\) for the difference-set size \(V_n\); the floor in its original-width term can be made at least two. At a step with an end relation the marked unit has degree at most \(m\), so the same bound with \(f(m)\) applies. For the remaining steps the support doubles. The common prime set can be chosen with at most \(O(X\exp[-c(\ln\ln X)^2])\) exceptions per sufficiently large dyadic interval. [Uniform full-partition sieve, (1)–(2)](../../solved-conjectures/research/lehmer-mahler-measure/how-long-the-full-binary-partition-lifts-at-a-slow-prime-multiplier.md)

There is also an all-prime original-width criterion. At \(n=\lceil\log_2 p\rceil\) let \(u\) be the fair collision entropy divided by \(n\). For a small absolute \(c_1>0\), suppose
\[
 u\le c_1\frac{(\ln\ln n)^{3/2}}{\ln n\,\sqrt{\ln\ln\ln n}}
\]
at \(\operatorname{ord}_p(x)>\sqrt p\), for \(p\) sufficiently large. Then (2) holds simultaneously for every \(1\le m\le n\), including the last increment to \(n+1\), at every such prime. In fact the same proof works for every \(m+1\le c_2\ln p/H\), where \(H\) is the log measure of the marked factor and \(c_2>0\) is absolute. Put \(L=\ln(1/u)\). The all-prime inverse and the degree estimate from several prime directions give a marked nontorsion unit with \(H\ll u\) and degree \(D\ll nu\sqrt{\ln L}/L^{3/2}\). Thus \(D\ln(n+1)\le O(c_1)n\). Dobrowolski gives \(\ln(1/H)=O(\ln\ln n)\) since \(D\le n\). A signed word of width \(j\le c_2\ln p/H\) has either zero resultant with that factor or absolute resultant at most \(j^D e^{(j-1)H}<p\), by taking \(c_1,c_2\) small. Here \(\ln j\le(1+o(1))\ln n\). All modular returns through that width lift. At each step with a return of exact degree \(m\) the marked factor has degree at most \(m\), so (1) again gives (2). [Degree at the original prime, (6)](fair-binary-growth-from-several-prime-directions-at-common-precision.md)

## A small Salem number tested by one bit at a time

At a positive Salem source \(\alpha=e^h\) the positive real interval containing \(S_m/\alpha^m\) has length strictly less than \(1/(e^h-1)\). Hence every run has at most \(\lceil1/(e^h-1)\rceil\) members, uniformly in \(m\). If \(0<h\le\ln2\), writing \(g_m=\ln(Y_{m+1}/Y_m)\) gives
\[
             g_m\ge \ln\left(1+1/\lceil1/(e^h-1)\rceil\right)
                      \ge h-O(h^2).
\]
The native full support has \(\ln Y_N\le Nh+O_\alpha(\ln(N+1))\) by counting embedding boxes. Therefore
\[
   \limsup_{N\to\infty}\frac1N\sum_{m=0}^{N-1}|g_m-h|
                          \le 2\left[h-\ln(1+1/\lceil1/(e^h-1)\rceil)\right]
                          =O(h^2).                                      \tag{3}
\]
At a full radical \(\beta^q=\alpha\), \([\mathbb Q(\beta):\mathbb Q(\alpha)]=q\), the single step at \(m\) changes precisely one lane from length \(\lfloor m/q\rfloor\) to that length plus one. The ratio is exactly the corresponding ratio at \(\alpha\). This preserves the uniform lower bound even for growing \(q\); it also preserves the limiting mean in (3) at each fixed \(q\). At fixed small source and fixed radical the full prefix partitions through the natural width and its successor agree at all sufficiently large degree-one prime reductions by the same norm bound, since \(\ln M(\beta)=h<\ln2\). These individual increments still allow \(h\to0\); a source-independent positive rate is open.
