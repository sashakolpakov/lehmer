# Short order-preserving powers that separate all slow binary multipliers at one prime

Let \(n=\lceil\log_2 p\rceil\), and let \(E_n(x)\) be minus the natural logarithm of the probability that two independent fair binary words of width \(n\) have the same value at \(x\in\mathbb F_p^\times\). Write \(B_p(h)\) for the elements of order greater than \(\sqrt p\) with \(E_n(x)\le hn\). The logarithm of the binary support is at least \(E_n(x)\). There are absolute constants \(h_0,C>0\) such that, for \(0<h<h_0\) and \(L=\ln(1/h)\), at every sufficiently large prime,

\[
   |B_p(h)|\le M:=\exp\!\left[C\left(1+
                 n h^2\frac{\sqrt{\ln L}}{L^{3/2}}\right)\right].       \tag{1}
\]

The threshold \(h\) may vary with the prime. In particular the exponent for a small fixed \(h\) saves a factor of order \(\sqrt{L/\ln L}\) over the earlier \(O(nh^2/L)\) catalogue, and applies to the fair collision on all primes. The following consequences keep the multiplicative order exactly.

* If \(2T<\sqrt p\), among the primes in \([T,2T]\) at most \(M^2+\ln p/\ln T\) fail the following test. Raising to that power is an automorphism of \(\mathbb F_p^\times\), and sends **every** member of \(B_p(h)\) outside \(B_p(h)\).
* For \(4T^2<\sqrt p\), one can select the exponent \(1\) and all but at most \(M^2+\ln p/\ln T\) of the primes in that interval so that **each** high-order \(x\) has at most one slow image \(x^a\in B_p(h)\) in the entire selection. The choice is common to every \(x\) at this prime.
* Fix sufficiently small \(0<\gamma<1/4\) and put
\[
 h=c\sqrt\gamma\,\frac{(\ln(1/\gamma))^{3/4}}{(\ln\ln(1/\gamma))^{1/4}}
\]
with \(c>0\) an absolute sufficiently small constant. On each sufficiently large dyad \(X<p\le2X\), **one list of at most \(\lceil4/\gamma\rceil\) prime exponents** between \(X^\gamma\) and \(2X^\gamma\) suffices for all primes. For each \(p\) there is a single exponent on the list that works simultaneously for every slow \(x\) at that prime. In particular either \(x\) itself or its selected power has at least \(e^{hn}\) binary endpoints, for every high-order multiplier of every such prime.

## The count from the original fair collision

At an observed \(x\in B_p(h)\), the full-window lifting theorem gives a monic unit polynomial \(D\), with \(D(x)=0\bmod p\), \(\ln M(D)\ll h\), \(\deg D\ll hn\), and native collision exponent at most \((1+C_0\exp(-c_0\exp(c_1/h)))hn\). Any marked irreducible factor \(P\mid D\) has \(H=\ln M(P)\ll h\). It is nontorsion, since the order of any reduced cyclotomic factor of degree at most \(n\) is at most \(2n^2\). Its own native collision exponent is bounded above by that of \(D\). The several-prime-direction fair entropy lower bound at degree \(d=\deg P\) is \(\gg d(\ln(n/d))^{3/2}/\sqrt{\ln\ln(n/d)}\). Since \(d\ll hn\), comparison gives \(d\ll hn\sqrt{\ln L}/L^{3/2}\), uniformly after choosing \(h_0\) small. [Full-window comparison, (1)–(2)](../../solved-conjectures/research/lehmer-mahler-measure/what-many-simultaneous-power-relations-cost-in-one-binary-word.md) · [Several-prime-direction estimate, (1) and (6)](fair-binary-growth-from-several-prime-directions-at-common-precision.md)

In each degree \(j\) the uniform Dubickas–Konyagin bound gives at most \(\exp(O(jh+\sqrt j))\) candidate polynomials. In any occupied degree the Dobrowolski lower bound implies \(jh\gg\sqrt j\) after adjusting an absolute constant for bounded \(j\). Sum over occupied degrees up to their maximum \(d_{\max}\), and count at most \(j\) residues per polynomial. The additional factor \(d_{\max}^2\) is absorbed in \(\exp(O(1+h d_{\max}))\). If there is no occupied degree, the count is zero. This proves (1). [Uniform polynomial count and degree threshold](dissociated-original-sites-from-several-prime-directions.md#counting-small-rank-multipliers-at-a-prime-and-across-a-dyad) · [Earlier support count](../../solved-conjectures/research/lehmer-mahler-measure/coupling-degree-and-shannon-entropy-in-the-count-of-small-binary-supports.md)

## Simultaneously separating the marks

Discard the at most \(\ln p/\ln T\) prime divisors of \(p-1\) in the interval, for \(T\ge2\). For a fixed \(u,v\in B_p(h)\), at most one remaining exponent \(a\le2T\) can solve \(u^a=v\), since \(2T<\operatorname{ord}(u)\). Summing over ordered pairs proves the first assertion.

For the second, take the surviving primes together with \(1\) as vertices. Join distinct \(a,b\), oriented by \(a<b\), if some high-order \(x\) satisfies \(u=x^a\in B_p(h)\) and \(v=x^b\in B_p(h)\). The pair obeys \(u^b=v^a\). If the same ordered pair arose from two edges, \(\operatorname{ord}(u)\) would divide \(ab'-a'b\). This integer has magnitude less than \(4T^2<\operatorname{ord}(u)\), so the two ratios are equal over the rationals. They are reduced since any two vertices are coprime. Thus there are at most \(M^2\) edges. Delete one endpoint of each remaining edge, always keeping \(1\). The surviving exponents have the claimed property.

For the dyadic assertion, (1) gives \(M^2\le X^{\gamma/3}\) throughout the dyad by taking the absolute \(c\) small enough. There are \(\gg X^\gamma/\ln X\) primes in the trial interval. For each \(p\), a uniform trial has probability at most \(X^{-\gamma/2}\) of failing for **some** \(x\in B_p(h)\), including failure to preserve orders. Sample \(\lceil4/\gamma\rceil\) independent trials. The probability of failure of the entire list at any prime in the dyad is \(O(X^{-1})\) by the union bound. This proves existence of a common list, from which repeated entries can be discarded. The selection is finite and can also be made deterministically by enumerating lists.

The sites used at \(x^a\) are \(0,a,2a,\ldots,(n-1)a\) when written as powers of \(x\). The result leaves open a positive rate on the \(n\) consecutive original sites at that same \(x\). Under failure of Lehmer even the pointwise choice of a bounded exponent from \([1,A]\), for fixed \(A\), cannot work uniformly at any fixed \(h>0\). Choose a nontorsion unit of measure in logarithms less than \(h/(2A)\). At each fixed \(1\le a\le A\), the native support of its \(a\)-th power is at most \(\exp(naH+O_{A,\alpha}(\ln n))\) by the conjugate box count. Reduction only decreases support. The unit has reductions of order \(>\sqrt p\) on a positive proportion of every sufficiently large dyad, and any exponent among these that preserves the order still gives a slow original-width word there. [Fixed-source high-order reductions](../../solved-conjectures/research/lehmer-mahler-measure/isospectral-binary-affine-walks-with-different-logarithmic-growth.md#a-positive-proportion-at-orders-above-the-square-root)

## A random return with an unknown high-order multiplier

The separating exponent also controls the probability of a simultaneous return without specifying the multiplier in advance. Fix a prime \(p\) and any surviving \(a\) from the first assertion. Form one word of \(n\) independent differences of fair bits. Split off the first \(m=\lfloor n/2\rfloor\) coefficients as \(U\) and the remaining coefficients as \(V\), starting each polynomial at degree zero. Then

\[
 \Pr\bigl(\exists\,x,\ \operatorname{ord}_p(x)>\sqrt p:
                 U(x)=V(x^a)=0\bigr)
       \le (2n+4)\exp(-hn/2).                                          \tag{2}
\]

In fact \(E_{k+l}(z)\le E_k(z)+E_l(z)\), since zero differences on two disjoint blocks suffice for zero on their concatenation. Also \(E_{m+1}(z)\le E_m(z)+\ln2\). At a fast multiplier both half-length collision exponents therefore exceed \((hn-\ln2)/2\). For an \(x\) whose image is fast, expose \(U\). If it is nonzero, at most \(m-1\) roots can be tried in the independent \(V\). For the other \(x\), expose \(V\); each of its roots has only one preimage under the power automorphism. The two candidate counts together are at most \(n\). The possibility of an identically zero exposed half has probability at most \(2^{-m}+2^{-(n-m)}\). These estimates give (2) for \(h\le\ln2\). There is no union loss over the order or the prime-field residues.

For the unsplit difference word \(W\), require roots at all four values \(x,x^{-1},x^a,x^{-a}\) for at least one such unknown \(x\). This has probability \(O(n)\exp(-c_0 hn)\) with an absolute \(c_0>0\). The four zeros include some inverse pair \(y,y^{-1}\) with \(E_n(y)>hn\). Apply the folded-pair upper bound to the full set of those fast \(y\). This statement uses the same coefficients in all four evaluations. [Single-word folded-pair bound, (5)](../../solved-conjectures/research/lehmer-mahler-measure/what-a-double-root-in-the-original-prime-cycle-says-about-binary-growth.md#a-root-and-its-inverse-in-the-same-word)
