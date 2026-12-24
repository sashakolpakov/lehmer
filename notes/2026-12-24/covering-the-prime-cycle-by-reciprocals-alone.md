# Covering the prime cycle by reciprocals alone

## A transition between one and two times the counting bound

At an $n$-bit prime $p$ take $x$ of order at least $n$. Write

~~~math
 A=\sum_{i=0}^{n-1}\{0,x^i\},\qquad B=A\setminus\{0\},\qquad
 S=\ln|A|,\quad N=|B|,\quad s=S/n,\quad g=\frac{\ln p}{S}.
~~~

Use $n=2^j$ and let $`s_j`$ be the minimum of $s$ over these inputs. Take [retained indices](../2026-12-23/an-upper-bound-on-doubling-at-the-retained-lengths.md#the-bounds), so $`i^3s_i\ge j^3s_j`$ for $`j<i\le 2j`$, with $`s_j\to0`$. At each index consider all inputs satisfying $`s\le(1+C/j)s_j`$ for a fixed $C\ge0$. This includes the case $C=0$ of exact minimizers.

**Theorem.** Apart from at most $`2^n\exp(-\omega_n)`$ primes, with $`\omega_n/\ln n\to\infty`$, the following holds simultaneously for these inputs. The exceptional set is negligible even relative to the primes admitting an exact minimizer, as proved below.

At each remaining input one can choose an integer $h\sim g$ such that, after deleting **any** at most $N^{1-\epsilon}$ elements from $B$ for fixed $\epsilon>0$, the remaining set $B'$ satisfies

~~~math
 \boxed{\begin{aligned}
       |h(B')^{-1}|&=(1-o(1))p,
              \\ 2h(B')^{-1}&=\mathbb F_p .
 \end{aligned}}                                                         \tag{1}
~~~

Here the notation means sums of individual reciprocals. Each summand is exactly $1/y$ for an ordinary nonzero binary reading $y$. The two conclusions hold even if all denominators must be distinct. For the second, uniformly for every target $`a\in\mathbb F_p`$,

~~~math
  \#\left\{(y_1,\ldots,y_{2h})\in(B')^{2h}:
          y_i\text{ distinct},\quad\sum_i 1/y_i=a\right\}
                       \ \ge\ \frac{N^{2h}}p\,e^{-o(\ln p)} .         \tag{2}
~~~

Thus the log count is within $o(\ln p)$ of the log average before imposing any restrictions. A cover with $r$ terms necessarily satisfies $r\ln N\ge\ln p$. In particular (1) gives the limiting threshold for reaching almost all residues.

Here is a sufficient condition for uniform exponential growth entirely in terms of the prime group. It suffices to find a fixed $\delta>0$ such that at every sufficiently late dyadic length, for every exact minimizing input of sufficiently small rate, some residue is missing from

~~~math
                 \left\lceil(2+\delta)g\right\rceil B^{-1}.           \tag{3}
~~~

Indeed [failure of uniform growth gives arbitrarily late retained indices with vanishing minimum rate](../2026-12-23/doubling-near-the-smallest-ordinary-binary-count.md#lifting-a-choice-near-the-minimum). Then (1) applies to some exact minimizer. Full coverage persists on adding further terms. This does not establish the missing residue in (3).

## A multiplication table inside the binary set

The following construction works at **every** input in the theorem, before discarding primes. We construct sets of algebraic integers $U,V$ with

~~~math
      \ln|U|,\ \ln|V|=(1/2+o(1))S,\qquad
                 UV\subseteq A_n(\alpha)\setminus\{0\},              \tag{4}
~~~

where the size assertion applies to each factor. Here $\alpha$ is the [retained lift](../2026-12-23/retained-ordinary-minima-at-arbitrarily-slow-rates.md#which-minima-satisfy-the-test), a nontorsion algebraic unit in $K=\mathbb Q(\alpha)$ with minimal polynomial $P$, degree $d$ and log Mahler measure $H$. Write $`A_t(\alpha)`$ for its binary readings at width $t$. We have

~~~math
             nH\sim S,\qquad d\ln n=o(S),\qquad
             g=O((\ln n)^3),\qquad \ln S\sim\ln n .
~~~

The last two bounds use the [degree floor](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution). All binary equalities, including equality to zero, agree upstairs and modulo $p$ by the norm bound $`nH+d\ln(2n)<\ln p`$.

Use the [stable multiple and rounding construction before (12)](../2026-12-23/retained-ordinary-minima-at-arbitrarily-slow-rates.md#the-same-error-for-all-alphabets-and-additive-images). It gives a monic multiple $G$ of $P$, degree $D$ with $D\ln n=o(S)$, and the following two facts in the ring $R=\mathbb Z[X]/(G)$, using real coefficients in its real scalar extension. The degree bound follows from $D\ll d+(S-nH)s/\ln(1/s)$ and $S-nH\ll S/\ln n$.

* At length $m=n/2$ the image of the coefficient box $[-\omega,\omega]^m$, $\omega=o(1)$, contains a fundamental cell of $R$. Subtract a cell representative from the element with every coefficient $1/2$. This gives $`v_0\in R`$ represented by a real polynomial with $m$ coefficients in $[1/2-\omega,1/2+\omega]$.
* At length $n$ every integral element represented by real coefficients in $[1/2-1/100,1/2+1/100]$ has a binary representation. Indeed these coefficients obey both the interior and the reserved interval requirements there.

We also need a nonzero change on a much smaller scale. Put

~~~math
              b=\left\lceil 20D\ln n/H\right\rceil=o(n).
~~~

The [binary lower bound (1)](../2026-12-19/an-additive-gain-over-the-full-measure-term-at-every-later-binary-width.md) gives $`|A_b(\alpha)|\ge e^{bH}>n^{10D}`$ since $b/d\to\infty$. Take one polynomial per reading and compare them in $R/n^{10}R$. Two coincide there. Their difference divided by $n^{10}$ defines $w\in R$ nonzero at $\alpha$, with a real representative supported on the first $b$ positions and coefficients of modulus at most $n^{-10}$.

Take the following two sets in $R$, evaluate them at $\alpha$ and remove any zero values to obtain $U,V$ respectively,

~~~math
       1+X^m+w\,\mathcal A_{m-b},\qquad v_0+w\,\mathcal A_{m-b},
~~~

where $`\mathcal A_t`$ is the set of all binary polynomials of length $t$. The unperturbed product repeats the half block twice. Each perturbation has coefficients of size at most $n^{-9}$, supported on the first $m$ positions. Thus each product has a real representative of length $n$ differing from the half vector by at most $\omega+O(n^{-8})$ in every position. The second rounding fact proves the inclusion in (4) without any translation of the final product.

The changes are injective on distinct readings because $w(\alpha)\ne0$. The lower bound at $m-b$ and the usual embedding packing upper bound give (4). In fact each factor is bounded at each embedding $\sigma$ by

~~~math
     2n\max(1,|\sigma\alpha|)^m,\qquad
     T_1=mH+d\ln(2n)\sim S/2
~~~

where $`T_1`$ is the sum of the logs of these bounds. Write $`T_0=nH+d\ln n\sim S`$ for the analogous bound on $`A_n(\alpha)`$.

The reductions of $U,V$ preserve all their elements and products at every $n$-bit prime with a root of $P$, by the norm bounds on differences. Each nonzero product has at most $\exp(o(S))$ representations. Indeed $(u)$ divides the fixed product ideal in the maximal order and has at most $\exp(o(S))$ choices by the [ideal divisor and generator bounds](high-moments-of-reciprocals-of-ordinary-sums.md#bookkeeping-for-ideals-and-generators) with two factors and log budget $O(S)$. The generator estimate gives at most $\exp(o(S))$ choices for $u$ within its bounds and $v$ is determined.

## Averaging at the original prime size

Put $`P_0=n\ln2`$ and $`S_*=n s_j`$, so $`S\sim S_*`$. All little-oh bounds below are uniform over the inputs under consideration. There are only $`\exp(o(S_*))`$ possible minimal polynomials $P$. Indeed $`d\ln n=o(S_*)`$ uniformly. At length $b'=\lceil 10 d\ln n\rceil$ the packing bound

~~~math
             |A_{b'}(\alpha)|\le e^{b'H}(1+2b')^d<2^{b'}
~~~

holds eventually. To see the first inequality, normalize the embedding coordinates by $`\max(1,|\sigma\alpha|)^{b'}`$. The points lie in a ball of radius $b'$ in the maximum norm with separation at least $e^{-b'H/d}$ by integrality of the norm. Therefore $P$ divides a nonzero polynomial with coefficients $0,\pm1$ of length $`o(S_*)`$. Counting all these words and their irreducible factors proves the assertion. For each $P$ fix one choice of the construction in (4).

There are at least $`\exp(P_0-o(S_*))`$ rational primes in this dyadic interval admitting an exact minimizer. To see this take just one lift from an exact minimizer. Its field $K$ has

~~~math
           \ln(|\Delta_K|d^d)=O(d\ln(2d))=o(S_*)
~~~

by the Vandermonde bound. Apply the [degree-one prime argument](../2026-12-23/one-prescribed-width-for-the-tauberian-rank-test.md#realizing-a-competitor-at-many-primes) directly to $K$. In detail, [Thorner and Zaman, Corollary 1.2 and (1.4)](https://arxiv.org/pdf/1803.02823#page=3) for $K/K$ give relative errors tending to zero at $2^n$ and $2^{n-1}$. The prime ideal main term at $2^n$ is at least $`\exp(P_0-O(d\ln(2d)+\ln n))`$ even with an exceptional zero, and the main term at half the argument is smaller by a fixed factor. Discard at most $d2^{n/2}$ higher-degree prime ideals and divide the count by $d$. For these reductions the order is at least $n$ eventually since $\alpha^j-1$ for $`1\le j<n`$ is nonzero with log absolute norm at most $`d\ln 2+nH<\ln p`$. The binary partition is preserved by the same norm test. Thus every resulting prime admits the same minimum.

For either of the two sets $`D_0=A_n(\alpha)\setminus\{0\}`$ and $`D_1=U`$ let $`L_i=\ln |D_i|`$, so $`L_i\sim T_i`$ for $i=0,1$. There are integers

~~~math
                   k_i\sim P_0/L_i
~~~

such that two independent sums of $`k_i`$ reciprocals drawn uniformly with replacement from $`D_i`$ agree in $K$ with probability at most $`e^{-P_0}`$. Indeed the [ideal count for high moments](high-moments-of-reciprocals-of-ordinary-sums.md#recording-the-common-prime-factors-only-once) gives an upper bound

~~~math
      \exp\left(-2k_i L_i+k_i T_i+
            O\left(k_i d\ln(2+T_i/d)
              +k_i T_i\frac{\ln(4k_i)}{\ln T_i}\right)\right)
                           =\exp(-(1-o(1))k_i L_i).
~~~

Here the relation is already in the number field with coefficients $\pm1$. There is no lifting restriction on the moment order. The proof only uses the embedding bounds, so it applies equally to $U$. The error is uniform for $`P_0/L_i\le k_i\le2P_0/L_i`$, since $`k_i=O((\ln n)^3)`$. Taking a relative excess tending to zero sufficiently slowly and rounding up gives the claim.

If the two sums differ in $K$, clear the $`2k_i`$ denominators. The resulting nonzero algebraic integer has log absolute norm at most

~~~math
                     (2k_i-1)T_i+d\ln(2k_i)=O(P_0).
~~~

Consequently it can vanish at reductions over only $O(1)$ different $n$-bit rational primes. For a prime $p$ let $`C_i(p)`$ be the maximum collision probability for the reduced sums over all roots of $P$ modulo $p$, zero if there is none. We may bound the maximum by counting tuple pairs agreeing at **any** root. The probabilities at all primes therefore satisfy

~~~math
                     \sum_{2^{n-1}\lt p<2^n} C_i(p)\ll1.                \tag{5}
~~~

Choose $`E=o(S_*)`$ tending to infinity fast enough that the logarithm of the number of labels $P$, the loss in the log lower bound for primes realizing one exact minimizer, and $\ln n$ are all $o(E)$. Remove primes where any $`C_i(p)>e^E/p`$. By (5) this costs at most $`\exp(P_0-E+o(E))`$ primes in total. We may thus take $`\omega_n=E/2`$ in the theorem. Even among the minimizing primes the fraction removed tends to zero.

## A second distribution on the same denominators

Work at any remaining input. Write $\mu,\nu$ for the uniform laws of reciprocals on the reductions of $`D_0,D_1`$ respectively. For a law $\lambda$ on $`\mathbb F_p`$ write $`\widehat\lambda(t)=\mathbb E_{a\sim\lambda}e^{2\pi\mathrm i ta/p}`$. Orthogonality and the collision bounds above give

~~~math
            \sum_t|\widehat\mu(t)|^{2k_0}\le e^E,\qquad
            \sum_t|\widehat\nu(t)|^{2k_1}\le e^E.                    \tag{6}
~~~

For independent uniform $u\in U,v\in V$ let $\rho$ be the law of $1/(uv)$ after reduction. By (4) this too uses only $B^{-1}$. Its largest atom is at most $e^{-S+o(S)}$ by the product multiplicity bound. At $t\ne0$ convexity gives

~~~math
      |\widehat\rho(t)|^{2k_1}
          \le\frac1{|V|}\sum_{v\in V}|\widehat\nu(t/v)|^{2k_1}
          \le\frac{e^E}{|V|}\le e^{-S/3}.                           \tag{7}
~~~

The distinct arguments $t/v$ turn the global bound in (6) into a bound at every nonzero frequency.

Choose $r\ge2$ an integer such that

~~~math
               r=o(g),\qquad (r-1) S/(3k_1)\ge 3E .
~~~

For instance take $`r=2+\lceil 9E k_1/S\rceil`$, using $`k_1\sim2g`$. Put $`h=k_0+1+r\sim g`$. Form a sum of $`k_0+1`$ independent draws from $\mu$ and $r$ from $\rho$. If $\lambda$ is its law, (6) and (7) give

~~~math
                  \sum_{t\ne0}|\widehat\lambda(t)|^2
                           \le e^{E-r S/(3k_1)}\le e^{-2E}.         \tag{8}
~~~

By Parseval this is the chi-squared divergence from uniform. The total probability lost by forbidding a set of at most $N^{1-\epsilon}$ denominators and all repetitions is at most

~~~math
            (h N^{1-\epsilon}+h^2)e^{-S+o(S)}=o(1).
~~~

Thus the allowed outputs occupy $(1-o(1))p$ residues. This proves the first line of (1).

## Every residue with distinct denominators

Use two independent copies of the sum in (8). Fourier inversion gives probability $(1+O(e^{-2E}))/p$ at each residue. Even after deleting any one or two draws, the remaining sum has the same pointwise estimate. Indeed at least $`2k_0`$ draws from $\mu$ and $2r-2$ from $\rho$ remain. The absolute sum of the nonzero Fourier coefficients is therefore at most $`\exp(E-(r-1)S/(3k_1))\le e^{-2E}`$ by (6) and (7).

Condition on a specified draw landing in the forbidden set, or two specified draws having the same denominator. The remaining independent draws put probability at most $(1+e^{-2E})/p$ on any prescribed residual target. A union bound as above shows that the forbidden outcomes contribute $o(1/p)$ at each residue. This proves the second line of (1). Each ordered tuple has probability at most

~~~math
               N^{-2(k_0+1)}e^{-2r S+o(rS)}
                         \le N^{-2h}e^{o(\ln p)} .
~~~

Dividing the allowed probability by this upper bound proves (2).

## A transition within one summand for typical multisets

In the same range, outside an exceptional set of primes as above, take **any** $`C_0\subseteq B`$ with $`|C_0|\ge N/2`$ and no opposite pair. Such sets exist by keeping just one member of each opposite pair, together with all unpaired elements. Fix $\delta>0$.

* For every positive integer $l\le g-\delta$, a uniform multiset of $l$ elements of $`C_0`$ is determined by the sum of its reciprocals with probability $1-o(1)$.
* For every integer $l\ge g+\delta$, that probability is $o(1)$.

Thus for any fixed $`\delta<1/2`$ at most one integer can be in the undecided interval. The lower statement about uniqueness allows collisions on a vanishing fraction of multisets. In particular it is compatible with the [constructed identities](constructing-reciprocal-relations-in-the-binary-set.md#the-exponents-for-three-and-four-entries).

For the second assertion, at most $p$ multisets can be unique. Already at $l=\lceil g+\delta\rceil$ there are at least $(N/2)^l/l!$ multisets, exceeding $p$ by a factor tending to infinity since $l\ln(2l)=o(S)$. The multiset count is nondecreasing in $l$.

For the first assertion, work first in the number field. Every pair of distinct multisets with equal reciprocal sums reduces, after deleting their common entries, to a relation on $2a$ entries without any canceling pair, for some $2\le a\le l$. The [valuation ordering bound (1)](the-third-power-saving-for-unpaired-reciprocal-relations.md#counting-relations-without-canceling-pairs) now applies without any restriction involving $p$, since the relation already holds upstairs. It costs at most $\exp((2/3+o(1))aS)$ choices, uniformly through $l=O((\ln n)^3)$. At $a=2$ use instead the [four-entry bound](constructing-reciprocal-relations-in-the-binary-set.md#counting-four-entries-in-varying-fields). The common entries and placements cost at most $N^{l-a}\exp(O(l\ln(2l)))$. Hence at most $N^{l-1+o(1)}$ ordered pairs of tuples give such collisions upstairs. This bound is uniform over $`C_0`$.

To count new collisions modulo $p$, repeat (5) with $l$ reciprocals from $`D_0`$ on each side, counting **only** pairs not equal in value upstairs. Their collision probabilities summed over primes are $O(1)$, since $l=O(g)$ and the nonzero cleared norms have log size $`O(P_0)`$. We may include every such $l$ in the exceptional-prime removal, at a factor $O((\ln n)^3)$ absorbed into $\exp(o(E))$. Off this set there are at most $e^E N^{2l}/p$ such ordered pairs on the entire set $B$. Divide both bounds by $(N/2)^l/l!$. The fraction of multisets that can fail uniqueness is at most

~~~math
                    N^{-1+o(1)}+N^{-\delta+o(1)} ,
~~~

as required.
