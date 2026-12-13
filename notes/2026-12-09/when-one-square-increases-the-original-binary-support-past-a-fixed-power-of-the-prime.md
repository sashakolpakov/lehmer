# When one square increases the original binary support past a fixed power of the prime

For an odd prime \(p\) put \(n=\lceil\log_2 p\rceil\) and
\[
 S_n(y)=\{\epsilon_0+\epsilon_1y+\cdots+\epsilon_{n-1}y^{n-1}:
                       \epsilon_i\in\{0,1\}\}\subset\mathbb F_p .
\]
The same \(n\) original sites are used at each of the two multipliers. Write \(Y_n(y)=|S_n(y)|\) and count
\[
 b_\delta(p)=\#\{y\in\mathbb F_p^\times:Y_n(y)<p^\delta
                                      \le Y_n(y^2)\}.
\]
The count uses every multiplicative order.

For \(0<\delta<1\), suppose a fixed nontorsion algebraic unit \(\beta\) has native binary support growth rate
\[
           s(\beta)=\inf_{l\ge1}\frac{\ln Y_l(\beta)}{l}<\delta\ln2 .
\]
Then for **every** fixed \(A>0\), a positive fraction of primes in every sufficiently large dyad satisfies
\[
                    b_\delta(p)>A\ln p .                               \tag{1}
\]
The sources and images of all the counted edges can be required to have order greater than \(\sqrt p\). The condition holds in particular if \(0<\ln M(\beta)<\delta\ln2\), by the characteristic-zero support upper bound. The prime fraction may depend on the unit, \(\delta\) and \(A\).

Conversely, under Lehmer's conjecture some fixed \(0<\delta<1\) has \(b_\delta(p)=0\) outside \(O(X^{1/2})\) primes in each dyad \(X<p<2X\). In particular Lehmer's conjecture is equivalent to the existence of fixed \(0<\delta<1\) and \(B<\infty\) such that \(b_\delta(p)\le B\ln p\) on a density-one set of ordinary primes. This is a directed boundary count for ordinary binary subset sums. The criterion with a larger digit alphabet detects entry of one specified field residue. [Breuillard–Varjú, Theorems 1 and 4](https://arxiv.org/pdf/1810.13363#page=2) · [Single-residue boundary with a growing digit cap](the-directed-squaring-boundary-at-the-natural-digit-cap.md)

## A fixed path from small support to nearly full support

Put \(Q=\ln X\). Choose a fixed length \(m\) with \(s_m=m^{-1}\ln Y_m(\beta)<\delta\ln2\). Submultiplicativity, obtained by splitting a word into consecutive blocks, gives \(\ln Y_l(\beta)\le l s_m+m\ln2\) at every \(l\ge0\) and identifies the infimum in \(s(\beta)\) with the limit. Let \(z\) be any reduction of \(\beta\), and \(y^r=z\). Splitting an \(n\)-site word into its residue classes modulo \(r\) gives
\[
                    \ln Y_n(y)\le n s_m+rm\ln2.
\]
Indeed one may select a single representative per native endpoint in each lane even if the relative radical degree drops. There exists a fixed \(a>0\) such that \(Y_n(y)<p^\delta\) at every such \(y\) whenever \(r\le R=\lfloor aQ\rfloor\), at every sufficiently large prime. This includes all available residue branches.

Choose \(k=2^j\) so that some conjugate of \(\gamma=\beta^k\) has modulus greater than two. A nontorsion unit has a conjugate of modulus greater than one. The strict slow-growth condition excludes \(j=0\) if this modulus already exceeds two, since the original binary sums would then all be distinct. Write \(P_\gamma\) for the monic minimal polynomial of \(\gamma\). There is a fixed integer \(m_0\), divisible by two, such that \(P_\gamma(T^r)\) is irreducible whenever \((r,m_0)=1\). Include in \(m_0\) the finitely many primes for which \(\gamma\) is a prime power within the units of \(\mathbb Q(\gamma)\); apply the binomial irreducibility criterion and the degree tower. At a native root of this composition the first \(r\) powers are independent over the field of its \(r\)-th power. Within every lane the binary sums are distinct by the conjugate of modulus greater than two: the highest differing coefficient dominates all earlier ones. Hence every binary word, at **every length**, has a distinct native value. [Irreducible radical exponents for a fixed seed](the-prime-count-of-radicals-that-miss-one-prescribed-residue.md)

Let \(l=\lceil\log_2 X\rceil\). For a mark \(w\) let \(c_l(w)\) be the probability of equality for two independent uniform \(l\)-bit words. At each admissible \(r\le R\) take \(F_r=P_\gamma(T^r)\). For a difference \(V\) of two distinct words, the integer \(\operatorname{Res}(F_r,V)\) is nonzero by the preceding injectivity. Its log absolute value is at most
\[
           r\deg(P_\gamma)\ln(2l)+l\ln M(\gamma).
\]
Each distinct common root modulo \(p\) supplies its own factor of \(p\) to this resultant: multiplication by \(V\) on \(\mathbb Z[T]/F_r\) has at least that nullity modulo \(p\). Averaging over the two independent words, then summing \(r\), yields
\[
 \sum_{X<p<2X}\ \sum_{\substack{r\le R\\(r,m_0)=1}}\ 
       \sum_{F_r(w)=0\bmod p}\left(c_l(w)-2^{-l}\right)
                    \ll_{\beta,k,a} Q\ln(2Q).                          \tag{2}
\]
The subtracted term is exactly the probability of identical bit tapes. Thus outside an \(O_{\beta,k,a}(Q^{-2}\ln(2Q))\) fraction of dyadic primes, every listed root satisfies \(p c_l(w)\le Q^4+2\), by Markov and \(p2^{-l}\le2\). The physical length \(n\) is at least \(l\); adding independent digits decreases the collision probability. Cauchy–Schwarz therefore gives \(Y_n(y^k)\ge p/(Q^4+2)>p^\delta\) simultaneously at all the indicated preimages, since \(F_r(y^k)=0\).

## Counting distinct edges

Take any fixed squarefree \(D\) coprime to \(m_0\). On a positive fraction of primes in every large dyad there is a reduction \(z\) of \(\beta\) for which \(D\) divides its residual index, \(\operatorname{ord}_p(z)>k\sqrt p\), and at least
\[
                     c_{\beta,m_0}\,R\,\tau(D)/\ln(2D)
\]
distinct \(y\)'s satisfy \(y^r=z\) at some \(r\le R\) coprime to \(m_0\). The constant is independent of \(D\). Indeed split the fixed normal compositum of the \(D\)-th roots of the conjugates and \(\mu_D\), of degree \(O_\beta(D^{\deg\beta+1})\). For \(r=ev\) with \(e\mid D\) and \(v\) coprime to \(m_0(p-1)\), the power equation has exactly \(e\) roots. The fixed-small-prime and Brun–Titchmarsh tail sieve gives \(\gg_{\beta,m_0}R/(e\ln(2D))\) choices of \(v\) at every \(e\mid D\) on a positive fraction of the split primes. Different exponents have disjoint root sets since \(\operatorname{ord}_p(z)>R\). The fixed-unit norm product and Ford's shifted-prime divisor interval bound remove only a vanishing fraction of primes for the higher threshold \(k\sqrt p\), since \(k\) is fixed before the dyad grows. [Fixed-index splitting, common coprime-exponent count and order cutoff](the-directed-squaring-boundary-at-the-natural-digit-cap.md#counting-the-edge-sources)

After the exclusion in (2), every path \(y,y^2,\ldots,y^k\) from this collection begins with support less than \(p^\delta\) and ends above it. Choose its first upward crossing. Each crossing source has at most \(\sum_{i=0}^{j-1}2^i=k-1\) possible path starts, by the root bound for \(T^{2^i}-w\) in \(\mathbb F_p\). The orders of all vertices exceed \(\sqrt p\) since \(\operatorname{ord}_p(y)\ge\operatorname{ord}_p(z)>k\sqrt p\). Taking products of sufficiently many successive primes outside \(m_0\) makes \(\tau(D)/\ln(2D)\) arbitrarily large and proves (1).

## Removing the order screen at ordinary primes

For **every** \(n,r\ge1\), at a primitive complex \(r\)-th root \(\zeta\),
\[
                          Y_n(\zeta^2)\le Y_n(\zeta).                   \tag{3}
\]
If \(r\) is odd the two lists are conjugate. For \(r=2u\) with \(u\) odd, \(-\zeta\) is primitive of order \(u\); complementing the odd-position digits translates its support to that at \(\zeta\), and its square is conjugate to it. For \(4\mid r\) the field degree over \(\mathbb Q(\zeta^2)\) is two. Even and odd positions therefore give
\[
      Y_n(\zeta)=Y_{\lceil n/2\rceil}(\zeta^2)
                  Y_{\lfloor n/2\rfloor}(\zeta^2)\ge Y_n(\zeta^2).
\]
The last inequality follows by splitting a word into consecutive blocks of those lengths.

For \(0<\delta<1/2\) and \(U\ge1\) at most \(X^{2\delta+o(1)}U^2\) dyadic primes can have an upward crossing with source of order \(r\le U\), uniformly for polynomial-in-\(X\) cutoffs. For each such \(r\) and each of the at most two physical word lengths in the dyad, keep one binary word per distinct native value at \(\zeta_r\), stopping at \(\lceil(2X)^\delta\rceil\) representatives. Every pairwise difference has nonzero resultant with \(\Phi_r\) and logarithmic norm at most \(\varphi(r)\ln(2n)\). Summing possible dyadic prime divisors over all pairs, both lengths and all orders costs the stated bound, since \(\sum_{r\le U}\varphi(r)\le U^2\). At every remaining prime a mark \(y\) of order \(r\le U\) with \(Y_n(y)<p^\delta\) must have retained **all** its native values: otherwise the retained distinct values alone reach the threshold. Hence \(Y_n(y)=Y_n(\zeta_r)\). At its square, reduction can only decrease \(Y_n(\zeta_r^2)\), so (3) rules out a crossing. In particular the statement holds through \(U=X^\gamma\) on density-one primes if \(2\delta+2\gamma<1\).

For the gap implication use the actual assertion (c) of Breuillard–Varjú Theorem 4: **for every** \(\epsilon>0\) there exists \(\delta_0>0\) such that the number of \(\delta_0\)-bad primes through \(2X\) is \(O_\epsilon(X^\epsilon)\). A bad prime in that definition admits a multiplier of order at least \((\log_2 p)\log_2\log_2\log_2 p\) at which every binary list through degree \(\lfloor\log_2p\rfloor\) has support size at most \(p^{\delta_0}\). The final degree equals \(n-1\) for odd primes and the smaller supports are nested in it. Take \(\epsilon=1/2\) and \(0<\delta<\min(\delta_0,1/4)\). Above \(U=Q^2\) the source of a counted edge makes the prime bad; below that order the count from (3) costs \(O(X^{1/2})\) primes as well. Thus \(b_\delta=0\) outside the asserted exceptional set. If there is no Mahler gap, every fixed \(\delta>0\) admits a nontorsion unit with \(\ln M(\beta)<\delta\ln2\), so (1) contradicts even the proposed bounded coefficient on density-one primes. This proves the equivalence without evaluating multiplicative orders in the boundary test.

## The exact support exponent measured by the boundary

Set \(\delta_*=\inf_\beta s(\beta)/\ln2\) over all nontorsion algebraic units. For **every** fixed \(0<\delta\le\delta_*\), the whole-field boundary vanishes outside \(X^{3\delta+o(1)}\) primes on a dyad. For every fixed \(\delta_*<\delta<1\), (1) holds. In particular \(\delta_*\) is exactly the supremum of the thresholds in \([0,1)\) at which the boundary is \(O(\ln p)\) on a density-one set, with threshold zero included. The endpoint on the vanishing side uses the strict inequality in the definition of \(b_\delta\).

Indeed the degree-ten Lehmer unit gives \(\delta_*\le\ln(1.177)/\ln2<1/3\). The exact support classification at an exponent \(\delta<1/3\), with its width parameter \(C=1/\ln2\), shows that away from \(X^{3\delta+o(1)}\) dyadic primes every mark of order at least \((\log_2p)^2\) with \(Y_n(y)\le p^\delta\) has its entire binary equality partition at a nontorsion unit. Every such native support has size at least \(\exp(n\delta_*\ln2)\ge p^{\delta_*}\). The remaining orders are covered by (3), taking \(U=(\log_2(2X))^2\). Conversely every threshold above the infimum admits a fixed unit satisfying the hypothesis of (1). The earlier exact classification identifies the critical exponent for **counting the slow high-order marks**. Here the same value is recovered by **counting only the directed exits under one square, over all orders**. [Exact support classification, (2), and dyadic exception counts](../../solved-conjectures/research/lehmer-mahler-measure/counting-small-binary-supports-at-a-fixed-positive-exponent.md#exact-partitions-and-a-disjoint-union-of-reduced-root-sets) · [The degree-ten example](when-every-short-period-fails-to-remove-disjoint-binary-representations.md#the-order-after-removing-small-divisors)
