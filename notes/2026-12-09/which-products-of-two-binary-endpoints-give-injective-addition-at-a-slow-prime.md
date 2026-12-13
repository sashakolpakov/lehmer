# Which products of two binary endpoints give injective addition at a slow prime?

Let \(m=\lfloor(\log_2 p)/5\rfloor\), \(x\in\mathbb F_p^\times\) of order \(>p^{1/3}\), \(A=S_m(x^5)\), and \(C=S_{5m}(x)\). These sets use ordinary binary coefficients. Put \(a=|A|\) and \(v=\ln(|A+xA|/a)\). At every sufficiently large prime satisfying
\[
                         v\le\frac{\ln a}{100\ln(2m)},                   \tag{1}
\]
let \(D=C-C\) and \(D^\times=D\setminus\{0\}\). There is \(E=\exp(O(\ln a/\ln\ln(3m)))=a^{o(1)}\), with an absolute implied constant, with the following properties.

* Every nonzero element of the prime field has at most \(E\) ordered representations as a product of \(j\) elements of \(D^\times\), for each \(1\le j\le4\). In particular the four-fold product set of the nonzero ordinary endpoints in \(C\) has size at least \((|C|-1)^4/E\).
* With at most \(|D|E=a^{1+o(1)}\) exceptions among the ordered pairs \((u,w)\in(C\setminus\{0\})^2\), one has the exact equality
\[
                             |C+uwC|=|C|^2 .                              \tag{2}
\]
* Each single \(u\in C\setminus\{0\}\) gives a collision in \(C+uC\). Nevertheless for every fixed \(\delta>0\), all but an \(O(E|C|^{-\delta})\) fraction of those \(u\) satisfy \(|C+uC|>|C|^{2-\delta}\).

The same conclusions about addition hold with \(A\) in place of \(C\). The original multiplier \(x\) in (1) is prescribed. Equation (2) gives new expanding multipliers at the same prime without asserting growth at that prescribed one.

## A product bound in a varying number field

Let \(K\) be a number field of degree \(d\). For each embedding fix a real \(b_\sigma\ge1\), the same on conjugate pairs, and let \(L=\sum_\sigma\ln b_\sigma\ge d\). Consider integral elements with \(|\sigma z|\le b_\sigma\) at every embedding. For fixed \(j\), every nonzero product \(n\) of \(j\) such elements has at most
\[
                        \exp\!\left(O_j\!\left(
                              \frac{L}{\ln(2+L/d)}\right)\right)         \tag{3}
\]
ordered factorizations with all factors in the box. The constant is independent of the field and its discriminant. We use the ideal-divisor method and keep the degree dependence in both parts of the count. [Chang's factorization method](https://doi.org/10.1007/s00039-003-0428-5)

First bound the number of ideal divisors of \((n)\) in the maximal order, writing \(z=L/d\ge1\) and \(Q=\max(2,\sqrt z)\). The logarithm of the absolute norm of \(n\) is at most \(jL\). The prime ideals of norm below \(Q\) number at most \(dQ\), since at most \(d\) lie above a rational prime. Their exponents in \((n)\) sum to at most \(jL/\ln2\). By arithmetic-geometric mean, their contribution to the logarithm of the divisor count is at most \(dQ\ln(1+jL/(dQ\ln2))\), using monotonicity in the number of slots. At norms at least \(Q\), the same log count is at most \(jL\ln2/\ln Q\) by \(e+1\le2^e\) on prime exponents. Together these are \(O_j(L/\ln(2+z))\).

For each fixed principal ideal, classify its possible generators \(t\) inside the box by the nonnegative integers \(\lfloor\ln(b_\sigma/|\sigma t|)\rfloor\). They sum to at most \(L\), since \(|N(t)|\ge1\). There are at most \(\binom{\lfloor L\rfloor+d}{d}\) such lists. In one list choose any generator \(t_0\). Every ratio \(t/t_0\) is a unit with all conjugate moduli at most \(\mathrm e\). In the real embedding space partition the bounded coordinate intervals into a fixed number of subintervals of length less than \(1/2\), also for the real and imaginary parts of each complex place. Two ratios in the same cell have difference of absolute norm less than one, so they coincide. This bounds the number per list by an absolute constant to the power \(d\). The logarithm of the generator count is at most \(O(d(1+\ln(1+z)))=O(L/\ln(2+z))\). Each of the first \(j-1\) factors generates an ideal divisor, and the last factor is determined. This proves (3).

## Keeping products separate modulo the original prime

Cauchy–Davenport gives \(a\ge m+1\). For sufficiently large \(m\), (1) gives \(v\le(\ln a)/5000\). The stride-five inverse then supplies a nontorsion unit \(\alpha\) reducing to \(x\), with \(d=[\mathbb Q(\alpha):\mathbb Q]\le3v\) and \(H=\ln M(\alpha)<\ln(23/20)\). Further \(\mathbb Q(\alpha)=\mathbb Q(\alpha^5)\). The lifting parameter \(m/(100v)\) exceeds \(\ln(2m)/\ln2\) by (1) and \(\ln a\le m\ln2\), hence the two-lane counts agree exactly. [Individual-prime inverse](what-a-failure-on-every-fifth-position-forces-at-the-same-prime.md)

Use \(b_\sigma=5m\max(1,|\sigma\alpha|)^{5m-1}\), which contains all native signed words of width \(5m\), and take \(L=d\ln(5m)+(5m-1)H\). In this setting
\[
 L/d\ge\ln(5m),\qquad L=O(\ln a),\qquad d\ln2+4L<\ln p .             \tag{4}
\]
For the middle bound use \(s=5H\), the logarithmic Mahler measure of \(\alpha^5\), and the finite binary estimate \(\ln a\ge m I(s)\) at the exact lift. The function \(I(s)=q\operatorname{arctanh}(q)-s\), \(q=\sqrt{1-e^{-2s}}\), has \(I(s)/s\) bounded below by a positive absolute constant on \(0<s\le5\ln(23/20)\), with limit one at zero. Also \(d\ln(5m)\le (3/100)(\ln a)\ln(5m)/\ln(2m)\). For the last inequality divide by \(m\): the upper limit is at most \(20\ln(23/20)+(12/100)\ln2<5\ln2\), and \(\ln p\ge5m\ln2\). [Finite binary estimate](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

The norm of a nonzero difference of two native \(j\)-fold products of signed words is at most \(2^d e^{jL}<p\) for \(j\le4\). Thus modular equality is exactly native equality, including for single signed words, and zero has no nonzero lift among the products. Use (3) and (4) to get the claimed \(E\). The set \(C\) is symmetric up to translation, so \(|D|=|2C|\le|3C|\). The large-digit bound on the full list gives \(|3C|\le a e^{33v}\). In particular both \(|C|\) and \(|D|\) are \(a^{1+o(1)}\). [Large-digit bound, (2)](what-a-failure-on-every-fifth-position-forces-at-the-same-prime.md#controlling-larger-digits-on-consecutive-powers)

## Injective and nearly injective additions

If \(|C+uwC|<|C|^2\) for \(u,w\ne0\), some \(d_1,d_2\in D^\times\) satisfy \(uwd_1=d_2\). There are at most \(|D|E\) ordered triples on the left as \(d_2\) varies, since \(C\subset D\). Every exceptional ordered pair occurs in at least one such triple. This proves (2).

For single nonzero \(u\in C\), the distinct pairs \((u,0)\) and \((0,1)\) in \(C^2\) give the same output. To bound other collisions, let \(r(d)\) count representations \(d=c-c'\) with \(c,c'\in C\). In the sum over \(u\) of the numbers of ordered collisions, identical inputs contribute \((|C|-1)|C|^2\). The others contribute at most \(E|C|^3\): for each \(d_2\ne0\) there are at most \(E\) pairs \((u,d_1)\) satisfying \(u d_1=d_2\), each weighted by \(r(d_1)r(d_2)\le|C|r(d_2)\), and \(\sum r(d_2)=|C|^2\). Cauchy–Schwarz bounds the collision count at a mark with \(|C+uC|\le |C|^{2-\delta}\) below by \(|C|^{2+\delta}\). Division proves the fraction bound. With \(A\) in place of \(C\), apply the same argument to its smaller difference set.

## Higher products up to saturation

There is a further conclusion along every sequence of stride-five marks with
\[
                         v\ln(2m)=o(\ln a).
\]
For each fixed \(j\ge1\), writing \(r_j(t)\) for the number of ordered products of \(j\) nonzero elements of \(D\) equal to \(t\), one has
\[
 \max_{t\ne0}r_j(t)\le a^{o(1)}\max(1,a^j/p),\qquad
 |(C\setminus\{0\})^{\cdot j}|\ge a^{-o(1)}\min(a^j,p).               \tag{5}
\]
Here the dot denotes a product set. The same lower bound holds for \(A\setminus\{0\}\).

Indeed the finer measure bound gives \(5mH\le(1+o(1))\ln a\), since \(\kappa=v/\ln a\to0\) and \(\kappa\ln\ln(10/\kappa)\to0\). Also \(d\ln(5m)=o(\ln a)\). Consequently \(L\le(1+o(1))\ln a\) and \(d=o(\ln a)\). All native products lie in the embedding box with radii \(b_\sigma^j\). Two different native products reducing to the same residue have difference of norm at least \(p\). Subdivide each normalized real coordinate interval into \(O(1+\max(1,(e^{jL}/p)^{1/d}))\) equal cells, with an absolute factor sufficient for complex moduli as well. Two points in a product cell have difference of norm less than \(p\). Hence there are at most \(O(1)^d\max(1,e^{jL}/p)\) native values in one residue, each with at most the number of factorizations in (3). This proves the first assertion. The nonzero binary endpoints supply at least \((a-1)^j\) ordered products in total, proving the second. [Relative measure estimate, (5)](what-a-failure-on-every-fifth-position-forces-at-the-same-prime.md)

## Restricting the Lehmer criterion to multipliers with few factorizations

Fix **any** integer \(J\ge3\). For a fixed stride \(r\ge3\) and \(m=\lfloor(\log_2 p)/r\rfloor\), put \(A=S_m(x^r)\), \(C=S_{rm}(x)\), \(D=C-C\), \(a=|A|\). The following assertion is equivalent to Lehmer's conjecture:

> For some fixed \(r\) and \(\kappa>0\), on a density-one set of primes, every \(x\) of order \(>p^{1/3}\) satisfying
> \[
> \max_{1\le j\le J,\ t\ne0}\#\{(d_1,\ldots,d_j)\in(D^\times)^j:
>                d_1\cdots d_j=t\}\ \le\ a^{1/\sqrt{\ln\ln p}}
> \]
> obeys \(|A+xA|>a^{1+\kappa}\).

The unrestricted two-lane criterion gives the forward implication. If Lehmer fails, take the proposed \(r,\kappa,J\) as fixed. The small-unit construction gives a fixed nontorsion unit \(\alpha\), all of whose powers generate its field, with \(H=\ln M(\alpha)\) as small as needed. In particular choose \(JH<\ln2\), and choose \(rH\) so small that the growth of the full binary list satisfies \(|S_{rm}(\alpha)|<|S_m(\alpha^r)|^{1+\kappa}\) at all sufficiently large widths. The last claim follows from the embedding box for the upper bound and \(I(rH)/(rH)\to1\) for the lower bound. A positive proportion of primes in every sufficiently large dyad have a reducing root of order \(>p^{1/3}\). At these primes every difference between two products of at most \(J\) signed words of one fixed arity has norm bounded by \(2^d(rm)^{Jd}\exp(J(rm-1)H)<p\). All the counts in the test therefore agree with the native ones. For this fixed source \(L=d\ln(rm)+(rm-1)H=O_{\alpha,r}(\ln a)\) and \(\ln(2+L/d)\sim\ln m\sim\ln\ln p\). Equation (3) bounds every required product multiplicity by \(a^{O_{\alpha,r,J}(1/\ln\ln p)}\), which obeys the displayed restriction for sufficiently large primes. Thus the restricted test still fails on a positive proportion in every large dyad. [Unrestricted criterion and small-unit prime construction](a-two-dilate-expansion-test-on-the-original-prime-cycle.md)
