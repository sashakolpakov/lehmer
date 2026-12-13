# How far the stride can be lowered in the two-lane expansion bound

Let \(S_m(y)=\{\sum_{i=0}^{m-1} e_i y^i:e_i\in\{0,1\}\}\), let \(\lambda=2+\sqrt2\), and write
\[
       b(m)=\left(\frac{\ln(2m)}{\ln\ln(3m)}\right)^3 .
\]
Take a prime \(X\le p\le 2X\), a stride \(r\ge3\), width \(m=\lfloor (\log_2 p)/r\rfloor\ge1\), and \(x\in\mathbb F_p^\times\) of order \(>2(rm)^2\). Write \(A=S_m(x^r)\). For any lower cutoff \(R\ge3\), exclude at most
\[
              (\ln(2X))^{C}\exp\big(C\ln(2X)/R\big)                     \tag{1}
\]
primes from the dyad, with an absolute constant \(C\). For all remaining primes and all such marks and strides \(r\ge R\) simultaneously, the following hold.

* If \(r>C b(m)\ln(2m)\), then either \(|A+xA|=|A|^2\), or \(|A|=2^m\) and \(|A+xA|\ge\lambda^m\). In particular the exponent of \(|A|\) is at least \(\log_2\lambda=1.77155\ldots\).
* For every \(0<\varepsilon<1\) there is \(C_\varepsilon\) such that if \(r\ge C_\varepsilon b(m)\), then \(|A+xA|\ge |A|^{\log_2(\lambda-\varepsilon)}\). In the branch where two genuinely distinct rational descriptions agree, the absolute lower bound is \((\lambda-\varepsilon)^m\).

One can take \(R\) to be a sufficiently large constant times \((\ln\ln X)^4/(\ln\ln\ln X)^3\) for the first assertion and \(C'_\varepsilon(\ln\ln X/\ln\ln\ln X)^3\) for the second. Both then exclude only \(X^{o(1)}\) primes per dyad. For each fixed stride \(r\ge4\) the same exponent occurs on a positive proportion of primes. It is also sharp for every prescribed \(r=r(X)\to\infty\) with \(r=o(\ln X/\ln\ln X)\), including both thresholds above. The target in the Lehmer criterion requires a stride independent of \(p\). [Fixed-stride criterion](a-two-dilate-expansion-test-on-the-original-prime-cycle.md)

## The cost of two different rational descriptions

If the quadratic maximum fails, there exist signed polynomials \(P,V\) of degree \(<m\), with coefficients in \(\{0,\pm1\}\), for which \(P(x^r)=xV(x^r)\) and \(V(x^r)\ne0\). Strip the initial monomial from \(P(T^r)-T V(T^r)\). Since the two sets of exponents are disjoint, both end coefficients are units. Choose an irreducible monic factor marked at \(x\), with root \(\alpha\). For a further signed test \(G(T)=P_1(T^r)-T V_1(T^r)\) vanishing at \(x\), either the factor divides \(G\) or its nonzero resultant with \(G\) is divisible by \(p\). There are at most \(3^{4m}\) host/test pairs, \(O(rm)\) factors per host and \(O(rm\ln(2m))\) prime divisors of each nonzero resultant, by the usual Mahler bound. For each stride there are at most two widths on the dyad, and \(rm\le\log_2(2X)\). Summing gives (1). Outside this set all signed tests agree at \(x\) and \(\alpha\). Divisibility by the primitive factor gives the implication from a characteristic-zero equality to its reduction even at ramified primes. [Resultant bound and exact transfer](the-sharp-expansion-of-two-binary-lanes-at-square-root-strides.md#transfer-from-a-prime-to-the-two-counts)

Put \(\gamma=\alpha^r\). Then \(V(\gamma)\ne0\), and \(\alpha=P(\gamma)/V(\gamma)\), so the two units generate the same field of degree \(d\). If \(\alpha\) had order \(k\), then \(k\le2\varphi(k)^2\le2(rm)^2\) and its reduction would have order at most \(k\). Thus \(H=\ln M(\alpha)>0\) and \(\ln M(\gamma)=rH\).

First suppose every signed relation \(P_1(\gamma)=\alpha V_1(\gamma)\) satisfies the polynomial identity \(P_1 V-PV_1=0\). The two-lane equality partition is exactly the partition for \(S_m(Y)+(P/V)S_m(Y)\) over \(\mathbb Q(Y)\), since any formal relation evaluates at \(\gamma\). In particular there is no pure one-lane collision and \(|A|=2^m\). The function \(P/V\) cannot be a signed monomial since \(\alpha=\pm\alpha^{rj}\) for an integer \(j\) would give torsion. The delayed-digit count over the rational function field gives at least \(\lambda^m\) outputs. [Rational-function count](the-sharp-expansion-of-two-binary-lanes-at-square-root-strides.md#an-indeterminate-and-one-rational-function)

Otherwise take a nonzero \(D=P_1V-PV_1\) vanishing at \(\gamma\). Now \(d\le2m-2\). On the unit circle with normalized measure each signed polynomial has \(L^2\) norm at most \(\sqrt m\). Jensen's inequality and two applications of Cauchy–Schwarz give
\[
 rH\le\ln M(D)\le\ln\int_0^1 |D(e^{2\pi i t})|\,dt\le\ln(2m).         \tag{2}
\]
The first inequality uses the monic minimal polynomial of \(\gamma\), Gauss's lemma and \(M(Q)\ge1\) for a nonzero integral factor \(Q\). Dobrowolski's theorem in degree \(d\le 2m-2\) gives \(H\ge c/b(m)\) with an absolute constant \(c>0\), adjusting it for bounded degree. Equation (2) therefore excludes this branch at \(r>C b(m)\ln(2m)\). [Dobrowolski's theorem](https://doi.org/10.4064/aa-34-4-391-401)

At the lower threshold \(r\ge C_\varepsilon b(m)\) the same degree bound gives \(\ln M(\gamma)\ge c C_\varepsilon\). Since \(\alpha\ne\pm\gamma^j\) for all integers \(j\), the paired relation lattice gives
\[
 \frac1m\ln |S_m(\gamma)+\alpha S_m(\gamma)|
       \ge \ln\lambda-(\pi \mathrm e s+4)e^{-s},\qquad s=rH>2 .
\]
Indeed the small-covolume part of the lattice supports at most one independent rational relation over \(\mathbb Q(T)\). Two independent relations could be shifted to span nearly all of the lattice at arbitrarily long widths, contradicting the lower determinant growth coming from the minimal polynomial of \(\gamma\). The other lattice directions identify at most \(\exp(m(\pi \mathrm e s+4)e^{-s})\) formal outputs per native value. Take \(C_\varepsilon\) sufficiently large and transfer the inequality to the prime. The quadratic maximum or the exact formal bound applies in the other branches. With the restriction on the multiplier dropped, direct Brunn–Minkowski counting gives the sharp limiting base three for arbitrary nonzero scalars. [Paired lattice and the finite error](sharp-two-lane-growth-from-the-mahler-measure-of-the-decimated-base.md) · [Brunn–Minkowski bound for every scalar](mixed-sums-of-a-binary-power-cube-at-large-mahler-measure.md)

## Sharp examples even at a fixed stride

For every integer \(r\ge4\), take \(\alpha\) to be the real root in \((0,1)\) of \(T^r+T-1\), and put \(q=\alpha^r=1-\alpha\). This is a nontorsion unit of degree at most \(r\), and \(H=\ln M(\alpha)\le(\ln3)/2<\ln2\) by multiplicativity, Parseval and Jensen. Let \(t=1-1/\sqrt2\). As \((1-t)^r\le1/4<t\) and \((1-q)^r=q\), we have \(0<q<t\).

A signed two-lane difference has the form \(D(Y)=P(Y)+(1-Y)V(Y)\), with signed coefficients \(p_i,v_i\). We show that \(D(q)=0\) exactly when \(D\) is the zero polynomial. Otherwise let \(k\) be the first nonzero coefficient \(c_k=p_k+v_k-v_{k-1}\), taking coefficients outside each word as zero. Summing the remaining terms gives
\[
 \left|q^{-k}D(q)-c_k\right|
 =\left|-q v_k+\sum_{j>k}q^{j-k}\big(p_j+(1-q)v_j\big)\right|
 \le q+\frac{(2-q)q}{1-q}<1 .
\]
The last inequality is equivalent in \((0,1)\) to \(q<1-1/\sqrt2\). Since \(c_k\) is a nonzero integer, this proves the assertion for **all widths**. In particular \(|S_m(q)|=2^m\). The formal two-lane cardinality for \(1-Y\) is that for \(1+Y\) by substituting \(-Y\) and complementing bits at odd exponents in both inputs, which translates each formal lane. The two-state carry matrix gives \(\ln |S_m(q)+\alpha S_m(q)|=m\ln\lambda+O(1)\) with an absolute constant. [Transition matrix and prime transfer](the-sharp-expansion-of-two-binary-lanes-at-square-root-strides.md#sharpness-on-the-natural-prime-width)

For fixed \(r\), the prime ideal theorem on \(K=\mathbb Q(\alpha)\) gives \((1+o(1))X/\ln X\) degree-one prime ideals on the dyad. At most \(r\) lie above each rational prime. More generally for a prescribed \(r=r(X)\to\infty\) with \(r=o(\ln X/\ln\ln X)\), the discriminant bound \(\ln |\operatorname{disc}K|=O(r\ln r)\) and the prime ideal estimate used in the linked proof give \(X^{1-o(1)}\) distinct degree-one rational primes. For both statements remove all primes where a reducing root has order \(\le p^{1/3}\), using the product of the nonzero norms of \(\alpha^j-1\), \(1\le j\le(2X)^{1/3}\). Its log absolute value is \(O(r X^{1/3}+H X^{2/3})\). Finally every nonzero signed two-lane difference at \(\alpha\) has absolute norm at most \((2m)^r e^{(rm-1)H}<p\) because \(r\ln(2m)=o(\ln X)\) and \(H\le(\ln3)/2\). Thus on these primes all signed tests are faithful at their natural width. The resulting lower proportion is at least \(1/r-o(1)\) for fixed \(r\); at growing strides the count \(X^{1-o(1)}\) allows the proportion to tend to zero. [Thorner and Zaman, Theorem 1.1 and (1.4)](https://arxiv.org/pdf/1803.02823#page=2)

At stride five the proportion can be made explicit. The factorization
\[
 T^5+T-1=(T^2-T+1)(T^3+T^2-1)
\]
places the real root in the cubic factor. The cubic has no rational root and has discriminant \(-23\), so its Galois group is \(S_3\). Exactly four of the six group elements fix a root. Chebotarev and the same norm exclusions therefore give a set of primes of density \(2/3\) carrying a root of this cubic of order \(>p^{1/3}\) with the stated equality partition. At every one of these marks the mixed count is the integer \(u_m\) determined by \(u_0=1\), \(u_1=4\), \(u_{m+2}=4u_{m+1}-2u_m\), by the characteristic polynomial of the carry matrix. The density here refers to the primes with a root of this particular cubic; other marks can have the same count. [Chebotarev and fixed points](https://arxiv.org/pdf/1803.02823#page=1)
