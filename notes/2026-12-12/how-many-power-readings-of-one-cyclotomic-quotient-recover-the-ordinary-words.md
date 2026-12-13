# How many power readings of one cyclotomic quotient recover the ordinary words?

At a marked minimizing multiplier let $\alpha$ be its native algebraic unit, $d$ its degree and $H=\log M(\alpha)$. Ordinary $n$-bit sums have the same labeled partition at the marked prime and at $\alpha$. Take an odd prime half-period $n+\sqrt n<q<n+O(n^{0.525})$ and the primitive quotient of the native order at $\Phi_{2q}(\alpha)$, discarding its additive primary parts at primes dividing $2q$. Denote its cardinality by $D$ and put $\eta=-\alpha$. The image $\xi$ of $\eta$ in this quotient has order $q$ in every residue field, and $\log D=(q-1)H+O(d^3\log(2d)\log q)$. At the marked degrees this error is $o(qH)$. The same statements apply with constants depending on the field for each fixed nontorsion unit. The quotient map distinguishes all different native $n$-bit endpoints for the stated choice of $q$. [Primitive quotient and faithful observation](how-many-full-period-orbits-the-ordinary-binary-words-hit.md#exact-recording-by-one-primitive-orbit-after-a-short-extension)

Represent a binary word by $V(T)=\sum_{j<n}e_jT^j$. Reading it at $\eta$ gives the ordinary partition after complementing the bits in odd positions and translating by a fixed value. For $r\in\mathbb F_q^\times$ another reading is $V(\xi^r)$. At full width $q$, multiplication by $r$ permutes the positions, so each reading has exactly the same set of possible values. Write $K_n$ for the original native support size.

* Any set of more than $d(q-1)\log(q^2/(q-1))/(2\log D)$ distinct readings recovers the entire labeled $n$-bit tape. The bound is $O(d\log q/H)$. A random list of $(1/2+o(1))\log q/H$ readings suffices with probability tending to one, uniformly at the marked degrees.
* For a native signed relation of width $w$, a random list of $t\le (\log q)/(4\log(2w))$ readings fails, with probability tending to one, to identify even the original *endpoint*. There are two words giving different native endpoints and equal values at all selected readings. For every fixed source with a signed relation, the number of random readings needed to reconstruct all tapes is therefore of order $\log n$, up to constants depending on the source.
* There is an inverse statement for arbitrary choices. If $tH\le\log 2-\varepsilon$, a list recovering all original endpoints must satisfy a bounded additive congruence among the inverses of its exponents, specified below. Without that congruence, one joint fiber contains a multiplicative translate followed by an additive translation of an ordinary subset-sum set on a positive fraction of the sites for fixed $t,d,H,\varepsilon$.

The upper and lower statements refer to the worst pair of words for a given list. The choice $r=1$ already distinguishes native endpoint values. Reconstructing the tape also separates distinct representations of a single native endpoint.

## Bounding agreements by a cyclotomic norm

Let $\zeta$ be a complex primitive $q$-th root, $O=\mathbb Z[\zeta]$, and $G$ the minimal polynomial of $\eta$. The quotient used here is $O/I$, where $I$ is the factor of $(G(\zeta))$ prime to $2q$. This follows from the presentation $\mathbb Z[T]/(G,\Phi_q)$ and the Chinese remainder theorem. For two distinct tapes let $U$ be their signed polynomial difference and $s$ its number of nonzero coefficients. Its degree is less than $q-1$ for all sufficiently large $n$, so $U(\zeta)\ne0$. Put $`Z=\#\{r:U(\xi^r)=0\}`$. Then
```math
 Z\log D\le d\log |N(U(\zeta))|
 \le \frac{d(q-1)}2\log\!\left(\frac{qs-|U(1)|^2}{q-1}\right).
```
For the first inequality, write $\sigma_r(\zeta)=\zeta^r$. At each agreeing $r$ the principal ideal $(U(\zeta))$ is contained in $\sigma_r^{-1}I$. Each prime ideal $\mathfrak p$ occurs in at most $d$ of these conjugate ideals even when all $q-1$ exponents are used. Indeed its occurrence requires $G(\zeta^{1/r})=0$ in its residue field. The reduced powers are distinct because the residue characteristic is prime to $q$, and a monic polynomial of degree $d$ has at most $d$ roots. Thus the sum of local valuations for these ideals is at most $d$ times the valuation of $U(\zeta)$, which proves the bound including arbitrary multiplicities. For the second inequality, orthogonality of the $q$-th roots gives $\sum_{r\ne0}|U(\zeta^r)|^2=qs-|U(1)|^2$. Apply the arithmetic-geometric mean inequality. At width exactly $q$ the same proof applies except for the all-zero and all-one tapes, which always agree.

A random list removes the factor $d$ from the sufficient number of readings. Let
```math
 B_q=\tfrac12(q-1)\log(q^2/(q-1)),\qquad
 t=\lceil(1+\varepsilon)B_q/\log D\rceil
```
for fixed $\varepsilon>0$. With probability tending to one this list separates all labeled $n$-bit words simultaneously. Write $I_i=\sigma_{r_i}^{-1}I$. If a difference vanishes at all the selected directions then its norm is at least $N(\bigcap_i I_i)$. For a fixed $I_i$, each prime ideal dividing it occurs in a new random conjugate with probability at most $d/(q-1)$ by the root count above. The expected log norm of the common ideal divisor of a pair is therefore at most $d\log D/(q-1)$, by summing the local minimum valuations. At each prime the maximum of the $t$ valuations is at least their sum minus the sum of the pairwise minima. Consequently
```math
 \mathbb E\!\left[t\log D-\log N\Big(\bigcap_i I_i\Big)\right]
    \le \binom t2\frac{d\log D}{q-1}.
```
Here $td/q=o(1)$ uniformly at the marked widths. Markov's inequality gives $\log N(\bigcap_i I_i)> B_q$ with probability tending to one. The norm bound then forces injectivity. In particular, random sampling requires at most $(1/2+o(1))\log q/H$ readings with probability tending to one, choosing $\varepsilon$ to decrease slowly enough. The constants in this upper bound are independent of the degree.

## A collision for random directions that changes the original endpoint

Let $F$ be a nonzero signed polynomial of degree less than $w$ annihilating $\eta$. A signed host for $\alpha$ gives one for $\eta$ by substitution. Take $t$ independent uniform $r_i\in\mathbb F_q^\times$ and $s_i=r_i^{-1}$. Put $L=\max(1,\lceil d\log2/H\rceil)$. In the integer group algebra of the exponent cycle form
```math
                 U(T)=\prod_{i=1}^t F(T^{s_i})\pmod{T^q-1}.
```
It has value zero at every $\xi^{r_i}$. For any nonzero vector $b$ of $t$ integers with $|b_i|<w$, condition on every inverse except one with nonzero coefficient. If $w<q$, the probability that $\sum_i b_i s_i$ is within circular distance less than $L$ of zero is at most $(2L+1)/(q-1)$. Thus except with probability $ (2w)^t(2L+1)/(q-1)$`, the monomials of the formal product have distinct exponents at circular distances at least $L`$. The result is a nonempty signed tape on $s\le w^t$ sites.

There are at least $q-s(q-n)$ cyclic translates of its support lying in the initial $n$ positions, by excluding each site that hits the missing arc. If $s(q-n)\le q/2$, at least half the translations qualify. Every such translate evaluates nontrivially at $\eta$. In an expanding embedding with $\log|\sigma\eta|\ge H/d$ its largest occupied power strictly dominates the sum of all smaller ones, by the gap $L$. Taking the positive and negative parts of the translated signed tape gives two ordinary binary words in the $\eta$ convention. Their original native values differ and the $t$ readings all coincide, since a cyclic shift multiplies each reading of the difference by a unit. At the stated upper bound on $t$ one has $ (2w)^t\le q^{1/4}$`, $q-n=O(q^{0.525})`$, and $L=q^{o(1)}$ by the marked degree and house bounds, so both estimates apply. The same conclusion holds for sampling without replacement because the chance of a repeated exponent is $O(t^2/q)$.

## An inverse congruence from the ordinary runs in a progression

Suppose $tH\le\log 2-\varepsilon$ and define
```math
 \delta=(\varepsilon/(4dt))^2,\qquad
 M=\lceil(6t/\delta)^2\rceil,\qquad B=(2M+1)^t.
```
Assume $B<q$ and $B(q-n)\le q/2$. These hypotheses hold at each fixed $t,\varepsilon$ along the marked sequence for all sufficiently large $n$ since $d\le\log n$. For fixed inverse exponents $s_i$ put $`P_b=\{\sum c_i s_i:|c_i|\le b\}\subseteq\mathbb F_q`$. Some $0\le b<M$ satisfies $|P_{b+1}|\le(1+\delta)|P_b|$. Otherwise $|P_M|>(1+\delta)^M>(2M+1)^t$, using $\log(1+\delta)\ge\delta/2$ and $\log(2M+1)\le2\sqrt M$.

Separate $P_b$ into maximal consecutive runs in the cyclic order with step $s_i$. Since $P_b$ is proper and nonempty, the number of runs is $|(P_b+s_i)\setminus P_b|\le\delta|P_b|$. In the reading at $\xi^{r_i}$, each run of length $h$ contributes at most $e^{hH}(1+2h)^d$ independent choices of value. Its powers advance by $\xi$, and this is the usual archimedean box upper bound for $h$ native binary positions before reduction. For completeness, distinct native values are at least one apart in the maximum conjugate-coordinate norm because their difference has nonzero integral norm. Their coordinates lie in disks of radii $h\max(1,|\sigma\eta|)^{h-1}$. Packing balls of radius $1/2$ in this product of disks and real intervals gives the bound. Summing over runs using concavity shows that the log number of outputs of this reading is at most
```math
 |P_b|[H+d\delta\log(1+2/\delta)].
```
Taking all $t$ readings leaves a total below $2^{|P_b|}$, since $\delta\log(1+2/\delta)\le3\sqrt\delta$. Hence two different binary words on $P_b$ give the same joint reading. Their signed difference is supported on at most $B$ sites. This argument uses only single-coordinate ordinary run counts and works for every choice of directions.

If the list determines the native endpoint for every $n$-bit word, there must now be integers $c_i,j$ with
```math
 |c_i|\le2M,\qquad 0<|j|\lt L,\qquad
                      \sum_{i=1}^t c_i r_i^{-1}\equiv j\pmod q.
```
Indeed, without such a congruence all distinct sites of $P_b$ have circular gaps at least $L$. Rotate the nonzero collision difference into the initial $n$ sites as above. Dominance at the expanding embedding distinguishes its native endpoints, which contradicts determination. The requirement $j\ne0$ is important because relations internal to the parametrization of $P_b$ can persist without creating any close distinct sites.

## Counting genuine endpoint values in one joint fiber

Let a nonzero signed collision from either construction have support $W$ of size $s$, gap at least $L$, and $s(q-n)\le q/2$. At least $q/2$ shifts of $W$ avoid the omitted coordinates. Partition these shifts according to which sites cross the origin during the shift. There are at most $s+1$ parts in the ordering of shifts from $0$ to $q-1$. Within a part the native signed values at shifts $h$ have the form $c\eta^h$ for the same $c\ne0$. Indeed the sites crossing the origin acquire the same factor $\eta^{-q}$ in that part and the gap gives nonvanishing. Greedy selection in the largest part gives a set $J$ of at least $q/[2(s+1)s^2]$ disjoint translates, since each chosen translate excludes at most $|W-W|\le s^2$ shifts. At each selected shift choose either the positive or the negative part of the signed tape. These choices fit in the original width, have a fixed joint reading, and their native values form an additive translate of
```math
                 c\left\{\sum_{h\in J}e_h\eta^h:e_h\in\{0,1\}\right\}.
```

That one fiber consequently contains at least $K_n^{1/(2(s+1)s^2)}$ distinct native endpoints. To see this, let $Q$ be the number of binary values on all $q$ sites in the primitive quotient. The faithful first $n$ sites give $Q\ge K_n$. Choose the lexicographically least representative of each full value. Its restriction to a subset is the least representative of its partial value on those sites, since a smaller replacement would reduce the full representative. Sample the full representatives uniformly and apply the entropy chain rule on the $q$ cyclic translates of $J$. Each coordinate occurs $|J|$ times and extra conditioning reduces entropy, so the sum of the restriction entropies is at least $|J|\log Q$. Each restriction has at most as many possibilities as the native sums on $J$, because the modular sums on its shift are a unit multiple of those on $J$. This proves the bound. [Related cyclic projection estimate for intervals](how-many-full-period-orbits-the-ordinary-binary-words-hit.md#counting-short-periods-inside-the-ordinary-support)

These estimates locate the loss of endpoint information in power readings of a single finite ring. The positive power of $K_n$ in one fiber still depends on the source or the number of probes. The positive absolute lower bound for $n^{-1}\log K_n$ remains open.
