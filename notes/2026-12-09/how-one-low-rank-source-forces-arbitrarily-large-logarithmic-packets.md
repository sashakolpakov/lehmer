# How one low-rank source forces arbitrarily large logarithmic packets

Write \(n=\lceil\log_2p\rceil\) and \(b_n(y)\) for the largest number of the first \(n\) powers of \(y\) with distinct binary subset sums in \(\mathbb F_p\). Let \(N_\delta(p)\) count **all** \(y\) of order greater than \(\sqrt p\) with \(|S_n(y)|\le p^\delta\), where \(S_n\) uses the binary digits. If there is a fixed nontorsion algebraic unit \(\alpha\) with \(\ln M(\alpha)<\delta\ln2\), then for every fixed \(T>0\)
\[
 \liminf_{X\to\infty}
  \frac{\#\{X<p\le2X:N_\delta(p)>Tn\}}{\#\{X<p\le2X\}}>0.             \tag{1}
\]
As \(T\to\infty\) this lower proportion is at least
\[
 \exp\!\left[-\left(\frac{2}{\ln2}+o(1)\right)
                   \ln T\,\ln\ln T\right].                              \tag{2}
\]
The threshold in \(X\) can depend on \(T,\delta,\alpha\). The seed \(\alpha\) stays fixed as \(T\) increases. In particular, (1) holds unconditionally whenever \(\delta>\log_2(1.176280818\ldots)\), using Lehmer's degree-ten unit.

The qualitative unboundedness of the normalized packet for primitive seeds also follows from the [earlier prime-mean limit law](../../solved-conjectures/research/lehmer-mahler-measure/the-exact-prime-mean-of-binary-power-preimages.md). The coefficient in (2) is sharp even for the full family of roots of a single fixed seed. [Matching upper tail and raw moments](the-sharp-prime-tail-for-all-short-power-preimages-of-a-fixed-unit.md)

Consequently Lehmer is equivalent to the existence of \(\delta>0,C<\infty\) and a density-one set of primes such that \(N_\delta(p)\le C\lceil\log_2p\rceil\) on that set. There is also a sufficient condition in terms of averaged truncated moments below. Under Lehmer the finite-field growth theorem gives \(N_\delta=0\) on density-one primes for sufficiently small \(\delta\). Under its failure, for every \(\delta>0\) a fixed unit meets the hypothesis of (1), contradicting any such logarithmic upper bound. [Finite-field equivalence and prime quantifiers](https://arxiv.org/abs/1810.13363)

## All power preimages in one cyclic group

Fix a prime \(p\) and one mark \(z\) of order \(q\). Write \(P=p-1\) and \(I=P/q\). Take \(1\le B<q\). The sets \(\{y:y^b=z\}\) for \(1\le b\le B\) are pairwise disjoint, since every such \(y\) has order at least \(q\). For each \(e\mid I\), their union contains exactly
\[
    \frac{\varphi(qe)}{\varphi(q)}
       \#\{1\le k\le B/e:\gcd(k,q)=1\}                                  \tag{3}
\]
elements of order \(qe\), and these are all the orders that occur. Indeed if \(\operatorname{ord}(y)=qe\) one needs \(\gcd(b,qe)=e\), equivalently \(b=ek,\ (k,q)=1\). For each such \(b\) the map from generators of the order-\(qe\) group to generators of the order-\(q\) group by raising to \(b\) is onto, with this constant fiber size. This follows by reducing unit exponents modulo \(q\), a surjective map on units for divisors of a modulus.

Formula (3) is at most \(B\) for each exact order, since \(\varphi(qe)/\varphi(q)\le e\). For a large total one therefore needs many different orders in this single-seed construction. Equivalently the total equals
\[
                 \sum_{b\le B}\gcd(b,P)\,
                          {\bf1}_{\gcd(b,P)\mid I}.
\]
If \(D\mid I\), every \(d\mid D\) and \(m\le B/d\) with \((m,P)=1\) gives \(d\) different roots at \(b=dm\). These contributions are all disjoint because \(\gcd(dm,P)=d\). In particular if a proportion at least \(\gamma\) of the integers through each \(B/d\) are coprime to \(P\), the count is at least \((1-o(1))\gamma B\,\tau(D)\) for fixed \(D\) and \(B\to\infty\). Here \(\tau(D)\) denotes the number of positive divisors.

## Supplying the required primes and the binary bound

Let \(d_\alpha=[\mathbb Q(\alpha):\mathbb Q]\). For fixed \(D\), on lower dyadic proportion at least \(1/(d_\alpha D\varphi(D))\) of the rational primes, some prime-field reduction \(z\) of \(\alpha\) has \(D\mid I\). Use \(K=\mathbb Q(\alpha)\) and the splitting field \(E=K(\zeta_D,\alpha^{1/D})\) over \(K\), of relative degree at most \(D\varphi(D)\). By Chebotarev the prime ideals of \(K\) splitting in \(E/K\) have asymptotic dyadic proportion \(1/[E:K]\) among the prime ideals of \(K\). Ideals of absolute residue degree above one contribute \(o(X/\ln X)\); each rational prime contributes at most \(d_\alpha\) ideals of degree one. At such an unramified degree-one place all \(D\)-th roots of unity and one \(D\)-th root of \(z\) lie in \(\mathbb F_p\). The group is cyclic, so \(D\mid I\). Outside a zero-density set every degree-one reduction of this fixed nontorsion seed has order \(>\sqrt p\), by the fixed-source norm estimate and the divisor-interval bound for \(p-1\). [Order estimate for fixed sources](which-primes-can-detect-powers-and-radicals-of-one-small-unit.md#orders-at-all-residue-degrees)

Put \(L=d_\alpha D\varphi(D)\). On lower dyadic proportion \(\ge 1/(2L)\) one can additionally take \(\gamma\ge c/\ln(2L)\) in the preceding divisor count for every fixed family of cutoffs \(B/d\to\infty\), \(B\le n\). Here is a sieve with absolute \(c>0\). Put \(V=C(2L)^3\) and \(a_V=\prod_{\ell\le V}(1-1/\ell)\gg1/\ln(2L)\), over primes. By periodicity at least \(a_V M-O_V(1)\) integers through \(M\) avoid those small primes. The dyadic prime mean of \(\sum_{\ell\mid p-1,\,V<\ell\le n}1/\ell\) is \(O(1/V)\) by Brun–Titchmarsh, since \(n=O(\ln X)\). Markov's inequality and a large absolute \(C\) ensure that the set where this exceeds \(a_V/2\) has upper proportion \(<1/(2L)\). Elsewhere larger prime divisors cost at most \(M a_V/2\) candidates at every \(M\le n\). This proves the assertion after absorbing the periodicity error. No independence between the sieve and the split-prime condition is used.

For the support assertion choose an integer \(m_0\) and \(\epsilon>0\) so that every \(j\ge m_0\) has \(\ln |S_j(\alpha)|\le j(\delta\ln2-\epsilon)\), by the fixed-unit embedding bound \(j\ln M(\alpha)+O_\alpha(\ln(2j))\). Take \(B=\lfloor n/(2m_0)\rfloor\). On the \(b\) lanes of a root \(y^b=z\), each lane has at least \(m_0\) sites and its native \(\alpha\) subset sums reduce to those of the lane, up to a common scale. Hence \(\ln |S_n(y)|\le n(\delta\ln2-\epsilon)<\delta\ln p\) eventually. Combining the estimates, for every fixed \(D\), on lower proportion \(\ge 1/(2L)\) there are at least \(c B\tau(D)/\ln(2L)\) such high-order roots. Among them one may also require separately all the orders \(qe\), \(e\mid D\): by (3) each such order has at least \(c B\,(\varphi(D)/D)/\ln(2L)\) roots, up to the vanishing relative floor error. Indeed \(\varphi(qe)/(e\varphi(q))\ge\varphi(D)/D\).

Choose \(D\) as the product of the first \(k\) primes. Then \(\tau(D)=2^k\) and \(\ln D=(1+o(1))k\ln k\). For \(T\) large one can take \(k=\lceil(\ln T+3\ln\ln T)/\ln2\rceil\), which makes the count strictly exceed \(Tn\). The fixed \(m_0,d_\alpha\) affect only lower-order terms. The lower proportion \(1/(2L)\) now gives (2). Taking a larger fixed \(k\) covers every smaller \(T\).

## Starting with a finite rank witness

For any width \(U\), let a particular nontorsion algebraic unit \(\alpha\) have \(b_U(\alpha)=r\). For \(0<\varepsilon\le1\) take \(B=\lfloor\varepsilon n/U\rfloor\). Every preimage counted above obeys
\[
                         b_n(y)\le (1+\varepsilon)n r/U.                \tag{4}
\]
In fact its \(b\) lanes break into at most \(n/U+b\) consecutive blocks of size at most \(U\), and a dissociated submask uses at most \(r\) sites per block. Thus (1)–(2) apply with this rank bound in place of the support bound. This includes every finite split-prime minimum \(r=b_*(U)<U\), by taking its native witness. In fact the [shared-endpoint rank inequality](a-quadratic-count-of-slow-multipliers-in-one-split-cyclic-group.md#finite-width-certificates-without-an-asymptotic-unit-estimate) allows \(B=\lfloor n/(2rU)\rfloor\) and gives every root rank at most \(\frac n2 [(r-1)/(U-1)+r/U]\), strictly below \(nr/U\) whenever \(r<U\). The same fixed unit controls arbitrarily many distinct logarithmic multiples on positive proportions of primes. The earlier linear packet at a single order comes with a stronger density bound when only one multiple is requested. [Finite rank witness and single-order bound (7)](what-one-split-prime-certifies-about-dissociation-at-every-other-prime.md#one-finite-small-rank-forces-packets-at-every-later-prime-scale)

## A weaker sufficient bound using moments over primes

Write \(Y_p=N_\delta(p)/n\), and for integers \(j\ge1\) define
\[
  M_j(\delta)=\sup_{Z\ge1}\liminf_{X\to\infty}
     \frac{\sum_{X<p\le2X}(1+\min(Y_p,Z))^j}{\#\{X<p\le2X\}}.
\]
Under the hypothesis of (1),
\[
         \liminf_{j\to\infty}
              \frac{\ln\ln(\mathrm e+M_j(\delta))}{j}\ge\frac{\ln2}{2}. \tag{5}
\]
Indeed for every \(\kappa<(\ln2)/2\) take \(T=\exp(\exp(\kappa j))\), then \(Z\ge T\). At each fixed \(j\) use (2) before letting \(j\) grow. The logarithm of the lower bound for the moment is at least \([1-2\kappa/\ln2-o(1)]j\exp(\kappa j)\). Let \(\kappa\) increase to the endpoint. Under Lehmer, \(M_j(\delta)=1\) for some \(\delta>0\) and all \(j\), by the finite-field growth theorem and the fixed truncation before the prime limit. Hence an upper bound with liminf in (5) strictly below \((\ln2)/2\) for even one positive \(\delta\) suffices to prove Lehmer. A uniform upper bound on the truncated prime mean of \(\exp(Y_p^a)\), for any fixed \(a>0\) and one such \(\delta\), would suffice as well. These bounds remain open over all high-order multipliers.
