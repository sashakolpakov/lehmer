# How the first projection controls the degree at every prime

Let \(p\) be an odd prime, \(q=\ln p\), \(n=2\lceil(\log_2p)/2\rceil\), and \(S_j(x)=\{\sum_{i<j}\epsilon_i x^i:\epsilon_i\in\{0,1\}\}\), with indices starting at zero. For \(x\in\mathbb F_p^\times\) take the two projections of the same square
\[
 A=S_{n/2}(x^2),\qquad U=A+xA=S_n(x),\qquad V=A+x^nA=S_n(x^2).
\]
Fix \(0<\eta<1/8,\ 0<\kappa<1\). A step has \(|U|\le p^\eta\) and \(|V|\ge |U|^{2-\kappa}\). Let \(R_l(p)\) count the initial marks of \(l\ge1\) consecutive steps under squaring, at every multiplicative order. Set \(\theta=\eta(2-\kappa)^{1-l}\) and \(\Psi(z)=(\ln(e+z))^{3/2}/\sqrt{\ln(e+\ln(e+z))}\). At every prime, uniformly in these parameters,
\[
 \ln(1+R_l(p))\ll 1+\theta^2q
       \min\{\kappa,1/\Psi(1/\theta)\}.                                      \tag{1}
\]
The \(\kappa\) factor measures how close the second projection comes to squaring the cardinality of the first. For fixed parameters the upper bound still has positive exponent in \(p\). [The two projections and their converse](two-projections-of-the-same-binary-square-in-the-prime-field.md)

More precisely, write \(u=\ln|U|/q\). There are absolute \(a,c,C>0\) such that if \(\kappa u\le a\), some marked monic irreducible unit polynomial \(P(x)=0\bmod p\), with complex root \(\alpha\), satisfies
\[
 d=\deg P\le C\kappa u q,\qquad
 \ln|S_n(\alpha)|\le uq+Cn e^{-c/(\kappa u)}.                               \tag{2}
\]
In this argument each modular fiber has at most \(\exp(Cn e^{-c/(\kappa u)})\) distinct native endpoints. If \(\kappa\le1/2\), the recovered root is nontorsion and \(\mathbb Q(\alpha^2)=\mathbb Q(\alpha)\). More generally these two exclusions hold whenever \(Cn e^{-c/(\kappa u)}<(1-\kappa)u q\), with the constants of (2). Every recovered nontorsion factor satisfies \(\ln M(P)\ll u\).

## Polynomial growth of the observed binary set

Write \(a_0=|A|\), \(v=\ln(|U|/a_0)\), \(K=e^v\). The gain and \(|V|\le a_0^2\) give \(v\le\kappa uq/2\). Cauchy–Davenport gives \(|U|\ge2a_0-1\), as \(U\ne\mathbb F_p\), so \(v\ge\ln(3/2)\). The set \(A\) is symmetric up to translation. The mixed-doubling triangle estimate thus gives \(|2U|\le K^8a_0\). Put \(K_U=|2U|/|U|\) and \(R=\max(1,\lceil7\log_2 K_U\rceil)\). In particular \(1\le R\le C_0 v\). The box growth estimate gives \(|hU|\le h^R|U|\) for *every integer* \(h\ge1\). Indeed its dyadic bound is \(K_U^{1+6\lfloor\log_2 h\rfloor}|U|\), and for \(h\ge2\) the exponent is at most \(7\log_2 h\). At \(h=1\) use equality. Here \(hU\) is repeated addition of the entire support. [Mixed doubling of two images](what-one-slow-doubling-determines-about-all-binary-collisions.md#chaining-consecutive-blocks) · [Growth at dyadic scales](../../solved-conjectures/research/lehmer-mahler-measure/polynomial-growth-and-rectification-of-binary-subset-sums.md#growth-at-dyadic-scales)

## Bounding the number of native endpoints in one modular fiber

Take \(w=q/(64R)\), \(b=\lfloor q/w\rfloor=64R\). Decrease the absolute \(a\) in (2) to ensure \(b+2<n\) and \(w\) is larger than any of the absolute constants below. At each \(n\le t\le n+b+1\) use the lattice \(L_t\subset\mathbb Z^t\) of integer words vanishing at \(x\) modulo \(p\). Among primitive sublattices \(M\subset L_t\) minimize \(\ln\det M-w\operatorname{rank} M\), breaking ties by largest rank. The projection of \(L_t\) off \(M\) has rank at most \(b\), and all its nonzero rank-\(j\) sublattices have covolume greater than \(e^{wj}\). These conclusions use \(\det L_t=p,\ \det M\ge1\) and comparison with the saturated preimage. [Stationary lattice construction and Euclidean covering estimate](../../solved-conjectures/research/lehmer-mahler-measure/binary-growth-from-the-order-or-a-moving-rational-return.md#lifting-with-the-observed-atom)

Suppose at one of these widths the minimizing lattice had full rank. The cited cube covering estimate bounds the largest atom with independent uniform digits from \(0,\ldots,M_0-1\) by
\[
 p^{-1}\exp(2t\sqrt{2A_0 e^w/M_0}),
 \qquad M_0=\lceil C_1 e^w\rceil ,
\]
where \(A_0\) is absolute. Indeed the weakly stable dual supplies all coset representatives of one-norm at most \(A_0te^w\), and the disjoint translated fibers lie in the enlarged digit cube. Choose \(C_1\) so large that the displayed bound is at most \(p^{-3/4}\), using \(t\le2n\le 4q\) for large \(p\). The Shannon entropy is then at least \(3q/4\). At width \(n\) it is at most
\[
 \ln|(M_0-1)U|\le uq+R\ln M_0
 \le q/8+q/64+R\ln(2C_1)< q/4.
\]
The final inequality follows from \(R/q\le C_0\kappa u/2\). It remains valid at bounded \(R\), where \(M_0\) can be exponential in \(q\). At \(t\le2n\) the entropy is at most twice its width-\(n\) value, by independence of consecutive blocks and monotonicity under addition of the unused independent digits in the shorter block. This rules out full rank at every tested width.

Padding by a zero at either end gives the nested rational spans in the cited construction. Their positive codimensions are nonincreasing and at most \(b\), so two consecutive codimensions agree. At such a pair the earlier span is the space of bounded-degree multiples of one primitive integral \(D\), with \(\deg D\le b\) and \(D(x)=0\bmod p\). The padded original binary words in any modular fiber project to one lattice translate inside a radius-\(\sqrt n/2\) ball. The translated Gaussian estimate there bounds the number of projections by \(\exp(C n(1+w)e^{-2w})\). Two words with equal projection agree modulo \(D\). Since \(n\ln2-\ln|U|>3q/4\), and the displayed error is smaller than this, some distinct pair agrees modulo \(D\). It follows that, after removing a monomial, every factor of \(D\) divides a signed word with both end coefficients \(\pm1\). At least one marked factor \(P\) survives since \(x\ne0\); take its monic associate. For every marked factor both the individual-fiber and the total-support bounds in (2) now follow from \(w\gg1/(\kappa u)\).

Decrease \(a\) once more so that \(Cn e^{-c/(\kappa u)}\le u q/4\) for all \(\kappa u\le a\). The uniform native support bound gives
\(\ln|S_n(\alpha)|\ge0.44n\min(\ln M(P),\ln2)\) for nontorsion \(P\), so \(\ln M(P)\ll u\). For a root of unity, native support cannot increase upon squaring: at odd order squaring acts by a field automorphism; writing an even order as \(2^a s\) with \(s\) odd, the case \(a=1\) reduces to odd order by replacing \(\alpha\) by \(-\alpha\) and complementing all odd-position bits, which translates the support. At \(a\ge2\) the quadratic lane calculation below applies. Consequently \(|V|\le |S_n(\alpha^2)|\le |S_n(\alpha)|\). The same inequality holds if \([\mathbb Q(\alpha):\mathbb Q(\alpha^2)]=2\), because the odd and even exponent lanes are independent over \(\mathbb Q(\alpha^2)\), giving \(|S_n(\alpha)|=|S_{n/2}(\alpha^2)|^2\ge |S_n(\alpha^2)|\). Either inequality contradicts the step when the error in (2) is less than \((1-\kappa)u q\). [Cyclotomic comparison under squaring](when-one-square-increases-the-original-binary-support-past-a-fixed-power-of-the-prime.md) · [Native support lower bound, Theorem 1](https://arxiv.org/pdf/1810.13363#page=1)

## Counting the run starts

Every run start has \(u\le\theta\). If \(\kappa u>a\), then \(\theta,\kappa\) are bounded below by absolute constants and (1) follows from \(R_l(p)<p\). Otherwise apply (2). For a nontorsion label the native fair collision entropy is at most \(\ln |S_n(\alpha)|\ll uq\); the independent initial powers give \(d\ll uq\). The common-precision entropy bound gives \(d\Psi(n/d)\ll uq\) (bounded \(n/d\) follows from the same independent powers). Thus \(d\ll uq\min\{\kappa,1/\Psi(1/u)\}\). The degreewise Dubickas–Konyagin count for log measure \(O(\theta)\) costs \(\exp(O(d\theta+\sqrt d))\) at each occupied degree. Dobrowolski gives \(\sqrt d\ll d\ln M(P)\ll d\theta\) there, with bounded degrees covered by finiteness. The number of possible degrees and the factor \(d\) for roots per label are absorbed in the exponent at the largest occupied degree. This gives (1) for the nontorsion labels. [Common-precision fair entropy](fair-binary-growth-from-several-prime-directions-at-common-precision.md) · [Degreewise count](https://matwbn.icm.edu.pl/ksiazki/aa/aa86/aa8643.pdf#page=4) · [Dobrowolski's lower bound](https://doi.org/10.4064/aa-34-4-391-401)

For a cyclotomic label only \(\kappa>1/2\) remains. If \(u\) exceeds an absolute small constant, the field size suffices again. Otherwise a native root of order \(s\) has log support \(\gg\min(n,s)\) by the finite cyclotomic prefix estimate, whence \(s\ll u q\). The modular order \(r\) divides \(s\). For \(r\le q/(2\ln(2n))\) the norm bound \(n^{\varphi(r)}<p\) lifts the entire ordinary binary partition from \(x\) to a primitive \(r\)-th root, which excludes any upward step. The remaining cyclotomic marks require \(\theta\gg1/\ln(2n)\) and number at most \(\sum_{r\ll\theta q}\varphi(r)\ll(1+\theta q)^2\). The logarithm of this bound is absorbed by \(\theta^2q/\Psi(1/\theta)\) in that range. This completes the all-prime estimate. [Finite cyclotomic prefix estimate](../../solved-conjectures/research/lehmer-mahler-measure/near-full-binary-entropy-for-prefixes-of-high-order-roots-of-unity.md) · [Small-order norm cutoff](two-projections-of-the-same-binary-square-in-the-prime-field.md#an-unconditional-upper-bound-for-the-runs)
