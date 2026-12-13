# The mean number of full-width multipliers from one algebraic unit

Let \(P\) be the monic irreducible polynomial of a fixed nontorsion unit \(\beta\). Write \(A_P\) for the positive integers \(k\) for which \(P(T^k)\) is irreducible, and \(a(P)>0\) for their natural density. This set is periodic. The binomial criterion excludes multiples of finitely many primes and possibly multiples of four. Let \(p\) be uniform on the primes in \((2^{n-1},2^n)\). For a multiplier \(y\), let \(c_j(y)\) be the probability that two independent fair binary sums on its first \(j\) powers agree.

Count the distinct \(y\) that occur as roots of some \(P(T^k)\bmod p\), \(1\le k\le n\), \(k\in A_P\), and satisfy
\[
   \operatorname{ord}_p(y)>\sqrt p,\qquad c_n(y)\ge p^{-1/3},
         \qquad c_{n+1}(y)>\tau c_n(y)
\]
for fixed \(1/2<\tau<1\). Denote this number by \(J_{n,P}(p,\tau)\). Its limiting dyadic prime mean divided by \(n\) is
\[
       \lim_{n\to\infty}\frac{\mathbb E_p J_{n,P}(p,\tau)}{n}
                           =a(P)|B_{P,\tau}|                            \tag{1}
\]
whenever \(\tau\) differs from every native ratio \(r_u=c_{u+1}(\beta)/c_u(\beta)\). Every irrational threshold qualifies. Here \(|B|\) denotes ordinary length in \([0,1]\). To compute it, put \(D_u=-\ln c_u(\beta)\). On \(1/(u+1)<t\le1/u\), \(u\ge1\), retain the points satisfying
\[
 r_u>\tau,\qquad
 L_u(t)=((u+1)t-1)D_u+(1-ut)D_{u+1}<(\ln2)/3.                       \tag{2}
\]
Their union is \(B_{P,\tau}\). For all thresholds the lower and upper limits in (1) are bounded respectively below and above by the lengths with \(r_u>\tau\) and \(r_u\ge\tau\), times \(a(P)\). The contribution to either length from \(u>U\) is at most \(1/(U+1)\). If \(M(\beta)<\min(2^{1/3},1/\tau)\), the strict length is positive. Indeed for arbitrarily large \(u\) one has \(r_u>\tau\), while \(D_j/j< (\ln2)/3\) for every sufficiently large \(j\) by the native embedding bound. [Native ratios, binomial criterion and radical lanes](a-single-terminal-collision-ratio-at-each-prime.md)

## Prime divisors of the index throughout the word length

At a prime-field root \(z\) of \(P\) let \(I(z)=(p-1)/\operatorname{ord}_p z\). For each fixed \(L\), the dyadic probability that some \(z\) has a prime divisor \(\ell\mid I(z)\) in \((L,n]\) is \(O_\beta(1/L)+o_\beta(1)\) for sufficiently large \(L\).

Indeed put \(K=\mathbb Q(\beta)\), \(F=K(\zeta_\ell)\), \(E=F(\beta^{1/\ell})\). For all sufficiently large primes \(\ell\), \([F:K]=\ell-1\) and \([E:F]=\ell\). The first claim follows from disjointness at a prime unramified in the normal closure of \(K\). For the second, \(\beta\) is an \(\ell\)-th power in \(K\) for only finitely many \(\ell\) by the unit lattice. Taking norms over the coprime degree \([F:K]\) would descend an \(\ell\)-th power in \(F\) to one in \(K\). A reduction with \(\ell\mid I(z)\) gives a degree-one prime of \(K\) splitting completely in \(E/K\), away from the fixed index and ramification primes and \(p=\ell\).

Use Thorner–Zaman's Theorem 1.4 for the identity class in \(E/K\), with the cyclic subgroup \(\operatorname{Gal}(E/F)\). The relative discriminant of \(E/F\) divides \((\ell)^\ell\) since \(\beta\) is a unit. All nontrivial characters of this group of prime order have the same conductor. The conductor-discriminant formula bounds the log of its absolute norm by \(O_\beta(\ell\ln\ell)\). The log discriminant of \(F\) and \([F:\mathbb Q]\ln[F:\mathbb Q]\) obey the same bound. Thus for \(\ell\le c_\beta n/\ln n\) with a sufficiently small constant, the theorem gives an upper bound \(O_\beta(1/[\ell(\ell-1)])\) for the mean number of these reductions, counting cumulatively up to \(2^n\) and normalizing by dyadic prime count. The possible exceptional-zero term subtracts at the identity. Above this cutoff and through \(n\), Brun–Titchmarsh alone bounds the probability of any \(\ell\mid p-1\) by \(O_\beta(\ln\ln n/\ln n)\), using the sum of reciprocals of primes in that interval. Summing the two ranges proves the claim. [Thorner and Zaman, Theorem 1.4](https://arxiv.org/pdf/1803.02823#page=3)

## The distribution over radical degrees

Let \(\nu_{p,n}\) be a finite measure on \([0,1]\). At \(k/n\), \(1\le k\le n\), \(k\in A_P\), give it mass
\[
          n^{-1}\sum_{z:P(z)=0\bmod p}\#\{y:y^k=z\}.
\]
It converges in law to the random measure \(V_P\,dt\), with convergence of all fixed positive integer moments of the mass on each interval, and \(\mathbb E V_P=a(P)\).

Here is a description of \(V_P\). Take a Haar-random \(\sigma\in\operatorname{Gal}(\overline{\mathbb Q}/\mathbb Q)\). For each root \(z\) of \(P\) fixed by \(\sigma\), let \(f_{\sigma,z}(h)\) be the number of \(h\)-th roots of \(z\) fixed by \(\sigma\). This function is multiplicative, by the bijection between roots at relatively prime levels and pairs of such roots using Bézout. Its prime-power values are the fixed-point counts of the affine Kummer action. Write \(A_P(h)\) for the admissibility indicator. Then
\[
 V_P=\sum_{\sigma z=z}\prod_\ell
        \left((1-1/\ell)\sum_{v\ge0}
             \frac{A_P(\ell^v)f_{\sigma,z}(\ell^v)}{\ell^v}\right).    \tag{3}
\]
The product converges almost surely. Almost surely the cyclotomic character \(\chi\) has finite valuation of \(\chi-1\) at every prime. The set of primes dividing \(\chi-1\) has finite reciprocal sum in expectation. Among these, the ones at which \(\sigma\) fixes an \(\ell\)-th root of \(z\) are almost surely finite, by the degree \(\ell(\ell-1)\) just proved and summation over the finitely many roots. Outside these finitely many and the admissibility exclusions the local factor equals either one or \(1-1/\ell\). For a fixed \(\sigma,z\), the multiplicities at all powers of the exceptional primes are bounded by the finite \(\ell\)-parts of \(\chi-1\). Truncating the remaining excluded primes costs at most a constant times the tail of their sum of reciprocals in the Cesàro mean over \(k\). Finite periodic averaging proves (3) and convergence of the characteristic-zero measures to \(V_P\,dt\).

For the transfer to primes, in the cyclic group the multiplicity at \(k\) is \(g{\bf1}_{g\mid I(z)}\) with \(g=\gcd(k,p-1)\). First fix a tolerance. Discard a proportion as small as desired using the preceding index bound with a sufficiently large fixed cutoff \(L_0\). On the other primes, only the primes through \(L_0\) can produce a local multiplicity larger than one. Truncate their valuations in \(p-1\) at a sufficiently large fixed \(v_0\), again discarding a small proportion by Brun–Titchmarsh. The remaining weights are bounded by a constant \(C(L_0,v_0,P)\). For a second cutoff \(L_1>L_0\), ignoring primes between \(L_1\) and \(n\) now changes the mass by at most
\[
             C(L_0,v_0,P)\sum_{L_1<\ell\le n,\ \ell\mid p-1}1/\ell .
\]
Its dyadic mean bound before the fixed prefactor is \(O(1/L_1)\). For the finitely many primes between the cutoffs, only divisibility by \(\ell\) matters on the retained event, as \(\ell\nmid I(z)\). Thus one can use finite local levels testing just \(\chi\equiv1\bmod\ell\) and whether a fixed \(\ell\)-th root exists, and arbitrary values on the discarded exceptional configurations. The weights in this finite approximation are periodic in \(k\); their local data on the roots are read on one fixed Galois extension by adjoining the relevant roots of unity and radicals. Finite Chebotarev and periodic averaging on every interval give the identical limiting approximation in the Haar model. The same two cutoff errors there follow from the local Haar probabilities. Taking cutoffs in this order proves convergence in law. Joint convergence on any finite list of intervals follows from the same argument. Total mass tightness then gives weak convergence of the random measures.

The fixed-seed prime index bounds give uniformly bounded dyadic moments of every fixed order for the total mass. Indeed it is bounded by the sum over roots \(z\) of \(\sum_{d\mid I(z),\ d\le n}\varphi(d)/d\), and the cited small- and large-divisor estimates bound every moment of the larger truncated divisor count. This yields convergence of moments on intervals. To identify the mean in (3) directly, on the Haar side the total mass for any \(n\) is bounded by the sum over all fixed roots \(z\) and all \(d\) of \(\varphi(d)/d\) times the indicator that \(\sigma\) fixes \(\mu_d\) pointwise and at least one \(d\)-th root of \(z\). Indeed at a multiplicity \(g>0\) all \(g\)-th roots of \(z\) are fixed, as are all lower divisor levels. The expectation of the sum is finite by \([K(\mu_d,\beta^{1/d}):K]\gg_\beta d\varphi(d)\). For each admissible \(k\) the roots of \(P(T^k)\) form one transitive orbit, of expected fixed-point count one. Dominated convergence gives \(\mathbb EV_P=a(P)\). [Kummer degrees and uniform prime moments](the-sharp-prime-tail-for-all-short-power-preimages-of-a-fixed-unit.md#small-divisors-of-the-index)

## Applying the actual collision and order tests

For an admissible \(k\) take a native radical \(\alpha^k=\beta\). The independent power lanes give \(c_{n+1}(\alpha)/c_n(\alpha)=r_u\) and \(-\ln c_n(\alpha)=nL_u(k/n)\) with \(u=\lfloor n/k\rfloor\). For \(j=n,n+1\) the excess \(c_j(y)-c_j(\alpha)\ge0\) summed over all prime-root pairs in the dyad is \(O_\beta(\ln(2n))\) per radical polynomial. Freeze one signed difference tape. Any nonzero evaluation has log absolute norm at most \(k\deg(P)\ln(n+2)+(n+1)\ln M(P)\). Each degree-one evaluation ideal at which it vanishes costs \(\ln p\), including distinct evaluations over the same prime. The estimate uses the determinant of multiplication in the monic polynomial order, so distinct residue roots are counted even at index primes. Average over tapes. Summing over \(k\le n\) and applying Markov removes at most \(O_\beta(n\ln(2n)2^{n/2})\) primes to make both excesses at most \(2^{-n/2}\) simultaneously at every labelled root.

For each fixed finite list of lane lengths \(u\), these errors identify the strict prefix and ratio tests uniformly away from the boundary in (2). The function \(L_u\) cannot be identically \((\ln2)/3\) on a lane interval, since that would require both \(c_u=2^{-u/3}\) and \(c_{u+1}=2^{-(u+1)/3}\). They are dyadic rationals, and two consecutive integers cannot both be divisible by three. Only finitely many boundary points occur on a finite list. The weak measure limit gives negligible mass to shrinking neighborhoods of these points and, as \(U\to\infty\), to the remaining interval \([0,1/(U+1)]\). The fixed-seed order estimate gives \(\operatorname{ord}_p z>\sqrt p\) simultaneously for all its reductions outside density-zero primes. Every preimage then has at least this order. Finally the different admissible labels are distinct irreducible polynomials of degree \(O_\beta(n)\) with root modulus bounded uniformly. Their pairwise nonzero resultants have logarithm \(O_\beta(n^2)\), excluding at most polynomially many dyadic primes for all pairs. Thus the multiplicity sum counts distinct measured points outside the discarded sets. The moment bounds control their contribution to means, completing the proof of (1). In fact \(J_{n,P}/n\) converges in law and all positive integer moments to \(|B_{P,\tau}|V_P\) at the same continuity thresholds. [Fixed-seed order estimate](which-primes-can-detect-powers-and-radicals-of-one-small-unit.md#orders-at-all-residue-degrees)

For any fixed finite list of distinct polynomials with exponent gcd one, all these limits hold jointly and the limiting contributions add, with one common Haar \(\sigma\) in (3). Distinct cores have disjoint lists of irreducible compositions, so the same resultant exclusion handles crossings between cores. For the unrestricted high-order count this gives a lower bound on its normalized prime mean by the sum of the strict coefficients \(a(P)|B_{P,\tau}|\) over any number of such cores. A uniform upper bound over all cores remains unproved.

## A numerical lower bound at the 0.85 threshold

For Lehmer's degree-ten polynomial
\[
 P(T)=T^{10}+T^9-T^7-T^6-T^5-T^4-T^3+T+1
\]
one has \(a(P)=1\), and the strict set in (2) at \(\tau=17/20\) has length greater than \(10^{-10}\). Thus \(\liminf_{n\to\infty}n^{-1}\mathbb E_p J_{n,P}(p,17/20)>10^{-10}\) with both the prefix and high-order conditions.

For admissibility write \(\lambda\) for its real root in \((1.17628,1.17629)\). It is a Salem unit. If \(\lambda=w^\ell\) in its own field for a prime \(\ell\), then \(w\) is an algebraic unit of degree ten and house \(\lambda^{1/\ell}\). Dimitrov's house bound gives \(\ell\le40\ln\lambda/\ln2<10\). For the four possible primes the table gives an unramified reduction \(z\) of \(\lambda\) that is not an \(\ell\)-th power. All four reductions are at primes avoiding \(\operatorname{disc}P=1332031009\).

| \(\ell\) | \(p\) | \(z\) | \(z^{(p-1)/\ell}\bmod p\) |
|---|---|---|---|
| 2 | 23 | 17 | 22 |
| 3 | 67 | 16 | 37 |
| 5 | 71 | 8 | 57 |
| 7 | 71 | 8 | 20 |

Positivity at the real embedding excludes \(\lambda\in-4K^4\). The binomial criterion now gives every positive \(k\). [Lehmer's Salem unit](https://www.math.fsu.edu/~hironaka/papers/salem.pdf#page=3) · [Dimitrov's house bound](https://arxiv.org/abs/1912.12545)

For each \(j\ge1\) the two real embeddings of a binary sum range over intervals of lengths at most \(\lambda^j/(\lambda-1)\) and \(1/(1-1/\lambda)\). Real and imaginary parts at the four remaining conjugate pairs lie in \([-j,j]\). Boxes of side \(1/2\) contain at most one sum, because the norm of a nonzero integral difference inside a box would have absolute value less than one. Counting boxes and using Cauchy–Schwarz gives
\[
 D_j\le U(j):=j\ln(1.17629)+\ln225+8\ln(4j+1).
\]
The real box counts have product at most \(225\lambda^j\). Here \(U(j)/j\) is decreasing and \(U(1200)/1200<0.224<(\ln2)/3\). For every \(u\ge1200\) the entire interval in (2) passes the prefix test whenever \(r_u>17/20\), by its endpoint values. Among \(1200\le u<T\) the number passing the strict ratio test is at least
\[
     T-1200-U(T)/\ln(20/17).
\]
Indeed every failed ratio contributes at least \(\ln(20/17)\) to \(D_T\). At \(T=4{,}000{,}000\) the displayed lower bound exceeds 1,727. Each retained interval has length at least \(1/[T(T+1)]\). This proves the claimed bound without evaluating collision counts at four million sites.
