# A random set of power sites at high-order prime multipliers

At \(x\in\mathbb F_p^\times\) of order \(t\), choose a uniform \(m\)-subset \(J\) of the \(n=\lceil\log_2 p\rceil\) **labeled** power sites. Let \(F_x(m)\) be the probability that two distinct binary words on \(J\) have the same sum. Write \(b\) for the largest size of a dissociated sublist of the original \(n\) sites. Put
\[
 N=\min(n,t),\qquad k=\left\lfloor c_0(\ln N/\ln\ln N)^{1/4}\right\rfloor .
\]
Asymptotic statements using \(k\) assume \(N\to\infty\). Let \(B_t(m)\) be the probability that \(J\) includes two sites with equal or opposite powers. At **every prime**, uniformly for \(m\le c_1\sqrt{bk}\),
\[
 0\le F_x(m)-B_t(m)
   \le N^{-1/2+o(1)}+
        \left(\frac{C m^2}{bk}\right)^{k/2}=o(1).                    \tag{1}
\]
Take the absolute constants \(c_0,c_1\) sufficiently small. Thus every multiplier of order \(>2(n-1)\) and rank at least \(\delta n\) admits a random dissociated mask of size \(c_\delta\sqrt n(\ln n/\ln\ln n)^{1/8}\) with probability tending to one. These are uniform individual probabilities. A single common mask need not work for all multipliers. By the binary Sauer bound below, a fixed positive **support exponent** suffices for this conclusion.

## Removing the low arities from the partition sum

A nonzero signed return contains a primitive return, one with no proper zero subsum of its specified signs. Outside the pair event, its occupied powers remain distinct up to sign on reduction of indices modulo \(t\). For any \(s\) specified distinct residue sites in \([0,N)\), the probability they are all represented in \(J\) is at most \(u^s\), where \(u=2m/N\). Indeed each has at most \(\lceil n/N\rceil\) preimages, and prescribed distinct labeled sites cost \((m)_s/(n)_s\le(m/n)^s\). The rank on \([0,N)\) is exactly \(b\), since duplicate powers never enlarge a dissociated set.

For \(3\le s\le k\) there are at most \(2N\exp(C s^5\ln(2s))\) positioned primitive signings on these \(N\) powers. Fix the first site and its sign, then apply the finite-field nondegenerate completion bound to its nonzero target. Its constant is uniform since \(N\le n=O(\ln p)\) and \(t\ge N\). The term at three costs \(O(Nu^3)\). For \(4\le s\le k\) choose \(c_0\) so the exponential is at most \(N^{s/12}\). Since \(u\le C\sqrt{k/N}\), their sum is \(N^{-2/3+o(1)}\). [Nondegenerate completion bound (1)](../../solved-conjectures/research/lehmer-mahler-measure/how-much-two-minimal-signed-relations-can-overlap.md)

For sizes greater than \(k\) bound the sum over all returns, including decomposable ones. The nonnegative partition sum \(Z(v)=\sum_W v^{|\operatorname{supp}W|}\) over signed returns satisfies \(Z(v)\le\exp(CN^2v^2/b)\) at \(0\le v\le1/2\), by covering the sites by translates of a dissociated set and using Hölder. Majorize the tail at \(u\) by \(z^{-k} Z(zu)\), with \(z=\sqrt{bk/(2C)}/(Nu)\ge1\). We have \(zu=O(\sqrt{k/N})\). This proves (1). The square-root rank bound alone follows by using the partition sum at \(u\) without separating arities. The extra diverging factor comes from combining it with the uniform primitive estimate. An earlier cyclic construction gives much longer windows using an ordering chosen separately for the multiplier. [Rank partition sum (3)](how-closely-one-algebraic-source-matches-the-doubling-deficit-at-every-sampling-density.md#counting-two-kinds-of-support-loss) · [Cyclic ordering chosen for one multiplier](a-cyclic-order-with-long-injective-windows-at-one-multiplier.md)

## The order range and the exact pair obstruction

Uniformly at the original natural width one has
\[
             b\gg \min\{N, n^2/(n+t)\}.                                \tag{2}
\]
Indeed if \(b\le c n\) and \(t>Kb\), the rank inverse gives a marked monic irreducible nontorsion unit of degree \(d\ll b\), log measure \(H\ll b/n\). Its root \(\alpha\) gives \(\ln p\le\ln|N_{\mathbb Q(\alpha)/\mathbb Q}(\alpha^t-1)|\le d\ln2+tH\). The other cases already give \(b\gg N\). For the support-exponent conclusion, the binary Sauer inequality gives \(|S_n|\le\sum_{j\le b}\binom nj\), so \(\ln|S_n|\ge\delta n\) forces \(b\ge c_\delta n\). [Every-prime rank inverse and its catalogue](dissociated-original-sites-from-several-prime-directions.md#counting-small-rank-multipliers-at-a-prime-and-across-a-dyad) · [Binary Sauer bound on the actual sites](../../solved-conjectures/research/lehmer-mahler-measure/growth-between-consecutive-layers-of-prime-cycle-subset-sums.md)

In particular for \(t\le C_0 n\) the effective rank is \(\gg_{C_0} N\). Throughout \(m\le c(C_0)\sqrt{Nk}\), (1) determines the probability from the pair event alone. Write \(T=t/\gcd(t,2)\) and \(r_j=\#\{i<n:i\equiv j\pmod T\}\). The exact no-pair probability is
\[
 1-B_t(m)=\frac{[z^m]\prod_{j<T}(1+r_j z)}{\binom nm}.                 \tag{3}
\]
For \(m\to\infty\), \(m=O(\sqrt N)\), put
\[
 \Lambda=\frac{m(m-1)}{n(n-1)}\sum_{j<T}\binom{r_j}2 .
\]
Then \(F_x(m)=1-e^{-\Lambda}+o(1)\) uniformly at \(t\le C_0 n\). To see the Poisson approximation, view the pairs as edges of disjoint cliques of sizes \(r_j\le1+2n/t\). For a fixed factorial moment of the number of selected edges, collections with \(v\) distinct vertices in \(h\) connected components have total contribution \(O_j(m^v/N^{v-h})\): first choose one root per component in at most \(n\) ways and each additional vertex in \(O(n/N)\) ways. Each nonsingle-edge component costs an extra \(O(N^{-1/2})\) at this scale. The disjoint edges contribute \(\Lambda^j+o(1)\), by the same overlap estimate in the product of first moments, including repeated edges there, and \((m)_{2j}/m^{2j}\to1\). The factorial moments therefore give the claim along every subsequence where the bounded \(\Lambda\) converges.

When \(t=o(n)\) and \(m\asymp\sqrt t\), the parameter is \((1+o(1))\gcd(t,2)m^2/(2t)\). At \(t\asymp n\), (3) retains the finite-population correction, including identically zero when \(T\ge n\). Thus the birthday transition at the shorter orders is sharp on the actual prime field. In the other direction, for \(t>2(n-1)\) a failure probability bounded away from zero with \(m\asymp\sqrt n\) forces \(b\ll n/k\) by (1), and then \(t\gg nk\) by (2).

## A low-degree source permits masks beyond the square-root range

Write \(H=\ln M(P)\) for a marked monic irreducible nontorsion unit polynomial, \(d=\deg P\). For a complex root \(\alpha\) let \(d_0\) be the least degree of a power \(\alpha^g\) such that \([\mathbb Q(\alpha):\mathbb Q(\alpha^g)]=g\). It includes \(g=1\) among its choices. Suppose the shortest signed arity at \(\alpha\) is at least a fixed \(h\ge3\), including the case of no signed return. There is \(\kappa_h>0\) such that, uniformly if \(d_0\le n^{\kappa_h}\), a random \(m=o(n^{1-1/h})\) mask has a native signed return with probability \(o(1)\). For the proof let \(T_s\) count primitive signed templates with their first occupied exponent at zero and first sign positive. The all-arity estimate gives \(T_s\le(2d_0)^{C(s-1)}\) for an absolute \(C\). Indeed the uniform bound for nondegenerate representations of a prescribed nonzero target is exponential in the number of terms, with base polynomial in \(d(1+H)(1+H^{-1})\). At a full radical a primitive return occupies just one residue lane, so the template counts are those of the smaller source. House at least two precludes any signed return; otherwise \(H\le d_0\ln2\) at that source, and Dobrowolski bounds \(H^{-1}\ll(1+\ln(2d_0))^3\). This is the reduced-degree conclusion following (6) in the cited proof. For each fixed \(s\), one also has \(T_s\le\exp(C s^5\ln(2s))\) independently of the source. Choose \(\kappa_h\) so \((2d_0)^C m/n\le n^{-1/(2h)}\) for large \(n\). Summing \(nT_s(m/n)^s\) through \(s=4h\) using the fixed-arity bound gives \(o(1)\); the remaining geometric tail is \(O(1/n)\). [All-arity bound, including the reduced degree after (6)](how-many-primitive-signed-sums-a-fixed-algebraic-unit-can-have.md)

This gives the same conclusion at **every** marked prime satisfying
\[
                      d\ln m+(n-1)H<\ln p.                              \tag{4}
\]
For each nonzero native value of a candidate signed word the left side bounds the log of its absolute norm; a vanished reduction would make that norm divisible by \(p\). For \(m\asymp\sqrt n\), any failure probability bounded below at \(t>2(n-1)\) thus requires, in the rank inverse, a near-gap marked factor of degree \(>n^{\kappa_6}\) for all sufficiently large \(n\). Indeed (1) forces \(b\ll n/k\), whence \(H\ll1/k\), and any such factor of degree \(\le n^{\kappa_6}\) satisfies (4). The established gap for five signed terms gives \(h\ge6\) as soon as \(H<\ln(1+31/840000)\). In particular the same low-degree argument in that height range works up to \(m=o(n^{5/6})\), and without a small-height arity hypothesis it works up to \(m=o(n^{2/3})\) subject to (4). [Five-term factor gap](../../solved-conjectures/research/lehmer-mahler-measure/a-uniform-gap-for-factors-of-signed-five-term-polynomials.md)

## Averaging the sparse eliminants before testing the prime

Fix \(h\) and a height ceiling \(H_0\). On a bit-length interval, include all marked sources with \(d\le n\), \(H\le H_0\) and \(d_0\le n^{\kappa_h}\). Decrease \(\kappa_h<1/4\) if necessary. Every such polynomial is \(P_0(T^g)\) for the minimal polynomial of the corresponding power, with \(g\le n\), \(\deg P_0=d_0\) and \(\ln M(P_0)=H\). Its coefficients have modulus at most \(2^{d_0}e^{H_0}\) by the embedding product. Thus there are at most \(n\exp(O_{H_0}(n^{2\kappa_h}))\) labels.

Fix a sampled mask for the moment. It supports at most \(3^m\) signed words. For each label and each word with nonzero native value, its absolute norm has logarithm at most \(n\ln m+nH_0\), so only \(O(1+\ln m)\) primes of the bit interval can divide it. Sum these upper bounds **before averaging over the choices of sites**. If \(E_p\) denotes the probability of any mismatch for any such source and any of its actual marked roots at that prime, this proves
\[
             \sum_p E_p\le \exp[O_{h,H_0}(m+n^{2\kappa_h}+\ln n)].
                                                                         \tag{5}
\]
Outside at most this many primes with an increased constant in the exponent, \(E_p\le e^{-m}\). Consequently throughout \(\sqrt n\le m=o(n^{1-1/h})\) only \(\exp(O_{h,H_0}(m))\) primes need be discarded to replace the degree requirement (4) by the **reduced** degree bound for this family. All primes and marks in this statement are ordinary prime-field reductions. The mismatch probability is simultaneous over this family at each retained prime. The native failure probabilities are individual probabilities uniform in the source; many different sources can fail on different masks. Enumerating every possible set of \(m\) physical sites before the sieve would add \(\ln\binom nm\) to the logarithmic cost. The high-order case with both large degree and large reduced degree remains open at the square-root sample size.
