# The powers with small binary support at the plastic number threshold

Write \(Y_n(w)=|\{\sum_{i<n}b_iw^i:b_i\in\{0,1\}\}|\), \(n=\lceil\log_2p\rceil\), and let \(\rho=1.324717\ldots\) be the real root of \(T^3-T-1\). Put \(\theta=\log_2\rho\). Fix \(A,\epsilon>0\) and any positive cutoff \(J(p)=p^{o(1)}\). On a proportion tending to one of the primes in each dyad \(X<p\le2X\), more than \(A\ln p\) **distinct** multipliers \(y\) have the following power profile. Each has its own odd integer \(r\ll_\epsilon\ln p\). Simultaneously for all \(1\le j\le J(p)\),
\[
 \begin{array}{c|c}
   \text{condition}&\log_p Y_n(y^j)\\ \hline
   j\mid r&\theta+O(\epsilon)\\
   j=2e,\ e\mid r&2\theta+O(\epsilon)\\
   j\nmid 2r&1-o(1).
 \end{array}                                                        \tag{1}
\]
The constants in the two errors \(O(\epsilon)\) can be taken to be one. All the \(y\) and \(y^2\) have order greater than \(\sqrt p\). The term \(o(1)\) in the last row tends uniformly to zero on the constructed sets, with the cutoff and accuracy fixed in advance. The same assertions hold at the least even width at least \(\log_2p\).

In particular the squaring gain approaches the universal relative exponent two on more than any fixed multiple of \(\ln p\) starts at density-one primes. At every diagnostic exponent strictly between \(2\theta\) and one, with \(\epsilon\) taken below the gap, the short powers having binary support below the diagnostic threshold are exactly the divisors of \(2r\) in the observed range. The conclusion is unconditional at this particular source exponent. The prime mean for Coxeter sources counted slow marks without the observation at their squares. Earlier power-profile examples have one prime radical degree from a fixed unit on a positive proportion of primes. [Coxeter counts and the degree-uniform support bound](../../solved-conjectures/research/lehmer-mahler-measure/when-the-mean-number-of-small-binary-supports-exceeds-log-p.md) · [Powers of a single prime-degree radical](which-powers-of-one-slow-binary-multiplier-reveal-a-second-edge-mode.md)

## Irreducible lanes with a uniform sieve cost

Use the Salem units \(\lambda_d<\rho\) in the Coxeter family \(d=2\ell\), \(\ell\equiv11\bmod30\) prime. Their degrees are \(d\), they tend to \(\rho\), and \(\lambda_d^3>2\) after discarding finitely many degrees. For every \(u\ge1\), \(K_d=\mathbb Q(\lambda_d^u)=\mathbb Q(\lambda_d)\). The unique expanding conjugate of \(\lambda_d\) is the only one mapping to \(\lambda_d^u\), so the relative degree is one. If \(\lambda_d\) is an \(a\)-th power in \(K_d\) for a prime \(a\), the root is an algebraic unit of degree \(d\) and log Mahler measure \((\ln\lambda_d)/a\). Dobrowolski's bound therefore gives \(a\le C\ln^3(2d)\) with an absolute \(C\), enlarged to include two. Fix \(z_0\ge3\) and set \(H_d=\max(z_0,C\ln^3(2d))\). If \(v\) has no prime divisor at most \(H_d\) and \((u,v)=1\), then
\[
                  P_{\lambda_d^u}(T^v)\text{ is irreducible}.         \tag{2}
\]
Indeed an \(a\)-th root of \(\lambda_d^u\) in \(K_d\) for a prime \(a\mid v\) would give an \(a\)-th root of \(\lambda_d\) there by Bézout. The binomial irreducibility criterion applies since \(v\) is odd. This proof includes \(v=1\). [Dobrowolski's theorem](https://doi.org/10.4064/aa-34-4-391-401) · [Coxeter polynomial irreducibility](https://people.math.harvard.edu/~ctm/papers/home/text/papers/en/en.pdf#page=3)

For fixed \(\epsilon\) choose \(M\) sufficiently large, uniformly in the degree. Take \(r\le B_d=\lfloor(\log_2 X)/(2Md)\rfloor\) with \((r,p-1)=1\) and all prime factors \(>H_d\). For a reduced root \(z_d\) there is a unique \(y\) with \(y^r=z_d\). The value \(y^j\) is a root modulo \(p\) of (2) with \(u=j/(j,r)\), \(v=r/(j,r)\). At any native root \(\xi\) of (2), the ordinary word splits exactly into \(v\) independent lanes over \(K_d\), each with multiplier conjugate to \(\lambda_d^u\).

When \(u=1,2\), the interval with endpoints \(0\) and \(1/(\lambda_d^u-1)\) is covered by its two inverse-digit images because \(1<\lambda_d^u<2\). Iteration gives \(Y_i(\lambda_d^u)\ge\lambda_d^{ui}\) at every length. For the upper bound, the Coxeter discriminant and zonotope estimate gives \(Y_i(\lambda_d)\le[D(1+i/d)]^d\rho^i\), with \(D\) absolute. Also \(Y_i(\lambda_d^2)\le Y_{2i}(\lambda_d)\) by using the even sites. Each lane length is at least \(Md\) for large \(X\) whenever \(r\ge1\). By choosing \(M\) sufficiently large and then restricting to sufficiently large degrees so that \(\lambda_d\) approaches \(\rho\), the entire native list satisfies
\[
       \left|n^{-1}\log_2Y_n(\xi)-u\theta\right|<\epsilon/4
                              \qquad(u=1,2).                           \tag{3}
\]
For every \(u\ge3\), \(\lambda_d^u>2\), and the leading bit dominates every possible change at earlier sites. The \(v\) independent lanes then give \(Y_n(\xi)=2^n\) at all widths. [Uniform Coxeter zonotope estimate (2)](../../solved-conjectures/research/lehmer-mahler-measure/when-the-mean-number-of-small-binary-supports-exceeds-log-p.md)

## Transferring all the powers at the same primes

Hold a finite set of allowed degrees fixed for the moment. Write \(Q=\ln X\), and choose \(J_X\ge2\) dominating every \(J(p)\) on the dyad, with \(J_X=X^{o(1)}\). For each \(d,r,j\) and either physical word length, choose one word per distinct native endpoint at \(\xi\). Sample two representatives independently and uniformly. If they differ, their signed difference \(W\) has nonzero integral resultant with (2), and
\[
 \ln|\operatorname{Res}(P_{\lambda_d^u}(T^v),W)|
               \le dv\ln(2n)+nu\ln\lambda_d .
\]
Distinct common roots at a prime each cost their own factor of \(p\) in the resultant. This follows from the nullity of multiplication by \(W\) modulo \(p\) on the power basis of the monic polynomial. Thus, summed over all dyadic primes and their marked roots, the extra collision probability for these representatives has total \(O((dv\ln(2n)+nu)/Q)\). For different \((d,r,j)\) the samples need not be coupled. Summing the estimates for every \(r\le B_d,\ j\le J_X\) occurring above gives a total \(O_{\mathcal D}(QJ_X[J_X+\ln(2Q)])=X^{o(1)}\), where \(\mathcal D\) is the fixed degree family.

Outside a vanishing dyadic fraction of primes, at every one of these marked roots simultaneously the extra collision probability is at most \(X^{-1+o(1)}\). More explicitly one can take \(O_{\mathcal D}(Q^4 J_X[J_X+\ln(2Q)]/X)\) and lose \(O(Q^{-2})\) of the primes. The equal-representative contribution is \(1/Y_n(\xi)\). Cauchy–Schwarz bounds \(Y_n(y^j)\) below by the reciprocal of the total probability, and reduction bounds it above by \(Y_n(\xi)\). Since \(2\theta<1\), (3) transfers for \(u=1,2\), after first reducing \(\epsilon\) if necessary. The injective case gives \(Y_n(y^j)\ge X^{1-o(1)}\). Since \(r\) is odd, the reduced numerators 1 and 2 correspond precisely to the first two rows of (1).

## Enough such multipliers on almost every prime

The finite omission of all the small prime factors of each denominator depends on \(d\). Brun–Titchmarsh gives, uniformly at dyadic levels \(t\ge z_0/2\) with \(t\le O(Q)\),
\[
 \mathbb E_{X<p\le2X}\sum_{\substack{t<a\le O(Q)\\a\ {\rm prime},\ a\mid p-1}}1/a\ll 1/t .
\]
By Markov and summation on the dyadic grid, outside a proportion \(O(\ln(2z_0)/z_0)\), the tail above **every** \(H\ge z_0\) is at most \(c/\ln(2H)\), for a prescribed sufficiently small absolute \(c>0\). The implied constant can depend on \(c\). For each fixed \(d\), remove first all primes up to \(H_d\) from the denominators. Their surviving density is \(\prod_{a\le H_d}(1-1/a)\gg1/\ln(2H_d)\) by Mertens' bound, with \(O_{d,z_0}(1)\) error in the count through \(B_d\). Removal of the large shared factors of \(p-1\) costs at most \(B_d c/\ln(2H_d)\). Consequently each root of the degree-\(d\) seed gives \(\gg B_d/\ln(2H_d)\) eligible denominators, simultaneously for the fixed finite family.

Let \(Z_{d,p}\) count the roots of the \(d\)-th seed. For any finite set of distinct degrees on this progression, its squarefree mixed moment satisfies \(\mathbb E_X\prod_d Z_{d,p}\to1\). Indeed the trace fields have coprime prime degrees and adjoining the Salem roots uses independent quadratic extensions, as seen from the signs of the conjugate discriminants. The degree of their compositum is the product of the degrees, giving a single orbit on embedding tuples. Choose weights \(w_d=1/[d\ln(2H_d)]\). The bound \(w_d Z_{d,p}\le1\) gives \(2^{-w_dZ_{d,p}}\le1-w_dZ_{d,p}/2\). Hence
\[
 \limsup_X\Pr_X\left(\sum_{d\in\mathcal D}w_dZ_{d,p}
                    \le\tfrac12\sum_{d\in\mathcal D}w_d\right)
 \le\exp[-(1-\ln2)\textstyle\sum_{d\in\mathcal D}w_d/2].
\]
For each fixed \(z_0\), \(\sum_d w_d\) diverges by the prime number theorem in the progression \(11\bmod30\), since \(w_{2\ell}\gg 1/(\ell\ln\ln\ell)\) for large \(\ell\). [Mixed first moments over these degrees](../../solved-conjectures/research/lehmer-mahler-measure/when-the-mean-number-of-small-binary-supports-exceeds-log-p.md#divergence-on-a-set-of-primes-of-density-one)

The counted starts are distinct after removing a vanishing proportion of primes for each fixed family. A coincidence would force \(z_d^{r'}=z_{d'}^r\). For different degrees every native difference of this form is nonzero by power stability. For equal degrees, equal powers of possibly different conjugates force \(r=r'\) by equality of the two positive heights, and then equality of the conjugates by power stability. The distinct residues \(y\) for equal \(r\) are in bijection with the distinct residue roots \(z_d\). All the remaining differences have norm of log size \(O_{\mathcal D}(Q)\) in a fixed normal compositum. The \(O_{\mathcal D}(Q^2)\) pairs of exponents therefore cost only \(O_{\mathcal D}(Q^2)\) dyadic primes. The fixed-unit norm and shifted-prime divisor sieve also removes a vanishing proportion for each fixed family to ensure that every surviving reduction has order \(>2\sqrt p\). Each available denominator is coprime to \(p-1\), so its root has the same order. [High orders at fixed sources](the-directed-squaring-boundary-at-the-natural-digit-cap.md#counting-the-edge-sources)

Given any desired exceptional fraction, first fix \(z_0\) sufficiently large, then choose a finite family with \(\sum_d w_d\) large enough for that fraction and for the desired multiple of \(\ln p\). Let \(X\) tend to infinity before decreasing the exceptional fraction. The uniform \(o(1)\) in the last row of (1) may be chosen independently of the degree family, for example by bounding \(1/Y_n(y^j)\) by \(Q^5J_X[J_X+\ln(2Q)]/X\) there for sufficiently large \(X\) for each fixed family. This proves (1).

## Two consequences at the original prime width

For every fixed \(\theta<\delta<1\), the number of \(x\) satisfying \(Y_n(x)<p^\delta\le Y_n(x^2)\), divided by \(\ln p\), tends to infinity in prime density. This holds with the order of both endpoints greater than \(\sqrt p\). Choose \(\epsilon<(\delta-\theta)/2\) and \(J\ge4\). As \(r\) is odd, (1) makes \(y,y^2,y^4\) a path from a support below \(p^\delta\) to one of size \(p^{1-o(1)}\). The first crossing on each path has at most three possible starts, so arbitrarily large multiples of \(\ln p\) survive. In this application discard the density-zero order exceptions through \(4\sqrt p\) for each fixed seed family in the same sieve. No choice of side at \(\delta=2\theta\) is needed. [The directed binary boundary](when-one-square-increases-the-original-binary-support-past-a-fixed-power-of-the-prime.md)

One may instead investigate all \(j\le p^\gamma\) for fixed \(0<\gamma<1/2\). The last row of (1) then has \(\log_pY_n(y^j)\ge1-2\gamma-o(1)\) because the summed extra probability in the norm sieve is \(X^{2\gamma+o(1)}\). The first two rows retain their original accuracies by applying the sieve separately there, since \(j\mid2r\) implies \(j=O(Q)\). Thus if \(2\theta<\sigma<1-2\gamma\), with \(\epsilon<\sigma-2\theta\), the powers in this polynomial-length interval with \(Y_n(y^j)<p^\sigma\) are exactly the divisors of \(2r\) in the interval. Both conclusions use the same order of limits in the prime proportion as (1).
