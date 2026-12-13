# Which zero-sum subsets determine the moments of a sparse prime word?

Let $`p`$ be prime, $`n\le C\ln p`$, and $`x\in\mathbb F_p^\times`$ have order greater than $`2n`$. Let $`R_k(y)`$ count the $`k`$-element subsets of $`\{0,\ldots,n-1\}`$ whose powers of $`x`$ sum to $`y`$. Write $`N_j`$ for the number of $`j`$-element subsets summing to zero with no proper nonempty zero subsum. These count subsets in their actual positions. Define

```math
 A_h=[z^{k-h}]\exp\!\left(\sum_{j=3}^k N_j z^j\right),\qquad 0\le h\le k.
```

For every fixed integer $`k\ge1`$ and real $`1<s<\infty`$, as $`n\to\infty`$,

```math
 \sum_{y\in\mathbb F_p} R_k(y)^s
   =(1+O_{C,k,s}(n^{-\eta}))\sum_{h=0}^k\binom nh A_h^s,
 \qquad \eta=\frac{\min(1/2,s-1)}s.                                      \qquad (1)
```

The error is uniform in the prime and multiplier. In particular, all-positive zero subsets determine even the leading coefficient when a rare high-multiplicity endpoint contributes as much as the ordinary endpoints. At the natural width $`n=\lceil\log_2p\rceil`$, the orders through six also constrain a genuinely slow full binary word. If its fair peak has negative logarithm $`o(n)`$, the Rényi entropy of the uniform $`k`$-subset endpoint is $`\ln\binom nk+o(1)`$ for each fixed $`1\le s<6`$. At order six its limiting deficit is determined by the span of at most one six-term pattern.

## Bounded incidence at each site and each target

The logarithmic-window unit-equation estimate gives at most $`B_j=\exp(O_C(j^5\ln(2j)))`$ nondegenerate ordered representations of a prescribed nonzero target by $`j`$ powers with prescribed signs. Nondegenerate means that no nonempty subsum vanishes. It permits different target and signs in each application. Deleting a specified site of a minimal zero subset gives such a representation of the negative of that site's power. Hence each site lies in at most $`B_{j-1}`$ minimal positive $`j`$-subsets. This also gives $`N_j\le n B_{j-1}`$. There are no one- or two-term signed zero sums on distinct sites by the order hypothesis. [Prescribed sum of powers, bound (4)](../../solved-conjectures/research/lehmer-mahler-measure/how-much-two-minimal-signed-relations-can-overlap.md#a-prescribed-sum-of-powers)

Let $`U_h(y)`$ count $`h`$-subsets of sum $`y`$ with no nonempty zero subsum. Set $`U_0=\mathbf1_{\{0\}}`$. Then $`U_h\ll_{C,k}1`$ for $`h\le k`$. For each fixed $`h\ge1`$ at most $`O_{C,k}(n^{h-1})`$ ordered pairs of distinct $`h`$-subsets have the same sum. Indeed, remove their common $`h-i`$ sites. Partition the remaining $`2i`$ signed terms into minimal vanishing subsums. A signed part of size $`j`$ has $`O_{C,k}(n)`$ possible placements, by anchoring one site and using the same unit-equation bound for each sign pattern. Each part has size at least three. The total count for this $`i\ge1`$ is $`O_{C,k}(n^{h-i+\lfloor2i/3\rfloor})`$. Also at most $`O_{C,k}(n^{h-2})`$ of the $`h`$-subsets contain a minimal zero subset, by summing $`N_j\binom{n-j}{h-j}`$ over $`3\le j\le h`$. Consequently, for fixed $`1<s<\infty`$,

```math
 \sum_y U_h(y)^s=\binom nh+O_{C,k,s}(n^{h-1}) \quad(h\ge1),
 \qquad \sum_y U_0(y)^s=1.                                                   \qquad (2)
```

Here one uses the uniform bound on $`U_h`$ to charge $`U_h^s-U_h`$ to colliding ordered pairs. [Related estimates for sparse subsets of growing size](../../solved-conjectures/research/lehmer-mahler-measure/sparse-subsets-in-the-original-prime-cycle-window.md)

## Counting the extensions of a zero-free subset

A type consists of integers $`t_j\ge0`$ with $`h+\sum_j jt_j=k`$. Its weight is $`a=\prod_j N_j^{t_j}/t_j!`$, so the weights with the same $`h`$ add to $`A_h`$. Every $`k`$-subset splits into disjoint minimal zero subsets and a zero-free residual $`h`$-subset. Given its type and residual, there are at most $`a`$ such choices. In particular $`R_k(y)\le\sum_h A_h U_h(y)`$.

Put $`\delta=1/(2s)`$. First consider types using only sizes for which $`N_j\ge n^\delta`$, including the empty collection. For **every** fixed zero-free residual $`B`$ the number of extensions of such a type in which the selected blocks are the only minimal zero subsets is at least $`(1-O_{C,k}(n^{-\delta}))a`$.

To see this, give the sites an auxiliary graph joining two distinct sites whenever they belong to a common minimal positive zero subset of size at most $`k`$. Its maximum degree is bounded in terms of $`C,k`$ by the site incidence bound. Choose the zero blocks in a fixed order of sizes. Require that every selected block lies outside the closed neighborhoods of $`B`$ and of all previously chosen blocks. At most $`O_{C,k}(1)`$ sites and hence $`O_{C,k}(1)`$ possible blocks of the requested size are forbidden at each step. After dividing by the factorials for permuting equal sizes the claimed lower count follows. Any further minimal zero subset in the resulting word would lie wholly inside the residual or one chosen block, since its sites form a clique. The residual is zero-free and each block is minimal. The constructed word therefore determines its collection of blocks and its residual uniquely, even across different types.

Write $`A_h^+`$ for the sum over these types, and $`D^s=\sum_h\binom nh A_h^s`$. For an omitted type of nonzero weight choose a used size with $`N_j<n^\delta`$. Removing one such block gives a valid type with residual size $`h+j`$ and weight $`a'=a t_j/N_j`$. Thus

```math
 n^{h/s}a\ll_k n^{\delta-j/s}\binom n{h+j}^{1/s}a'\le O_k(n^{-\delta})D
```

for large $`n`$, since $`j\ge3`$. This deals also with counts growing arbitrarily slowly between a constant and $`n^\delta`$. There are only boundedly many types. By (2), the norm of $`\sum_h(A_h-A_h^+)U_h`$ in $`\ell^s`$ is $`O_{C,k,s}(n^{-\delta})D`$. The pointwise upper bound and the unique lower constructions give

```math
 (1-O_{C,k}(n^{-\delta}))\sum_h A_h^+U_h(y)
       \le R_k(y)\le\sum_h A_hU_h(y).                                       \qquad (3)
```

## Different residual sizes in the same moment

Put $`f_h=A_hU_h`$. For $`h<b`$ the support intersection of $`f_h,f_b`$ has $`O_k(n^h)`$ elements. Also $`A_i\ll_k D n^{-i/s}`$ and $`U_i\ll_{C,k}1`$. The two possible mixed terms satisfy

```math
 \sum_y f_h(y)^{s-1}f_b(y)\ll_{C,k,s}D^s n^{-(b-h)/s},\qquad
 \sum_y f_h(y)f_b(y)^{s-1}\ll_{C,k,s}D^s n^{-(b-h)(s-1)/s}.
```

For nonnegative entries $`u_i`$ the difference $`(\sum_i u_i)^s-\sum_i u_i^s`$ is bounded by $`O_{k,s}(\sum_{i\ne j}u_i^{s-1}u_j)`$ for at most $`k+1`$ entries. This follows by singling out the largest entry and applying the mean-value theorem. Together with (2) the two bounds give $`\|\sum_h f_h\|_s^s=D^s(1+O_{C,k,s}(n^{-\min(1,s-1)/s}))`$. Taking norms in (3) proves (1).

The endpoint peak has the uniform comparison

```math
 \max_y R_k(y)\asymp_{C,k}\max_{h} A_h.                                    \qquad (4)
```

The preceding pointwise upper bound applies. For the lower bound take a type of largest weight. Drop all its blocks of sizes with $`N_j`$ at most twice the constant bounding the number of forbidden choices in the neighborhood argument. This loses only a bounded factor in weight. For the larger residual size that results, a zero-free subset exists for sufficiently large $`n`$ by (2) or by the positive zero-subset count. Extend this one residual with at least a fixed fraction of the remaining type's weight. The largest type weight and largest $`A_h`$ differ by at most the number of types.

## When a slow full binary word has almost maximal sparse moments

Suppose no positive zero subset has size less than an integer $`d\ge3`$. For $`1<s<d`$, (1) yields $`\sum R_k(y)^s\sim\binom nk`$. Every nonempty type in $`n^h A_h^s`$ has exponent at most $`k-(d-s)`$ using $`N_j=O_{C,k}(n)`$ and bounding the sum of type weights by a constant times the largest. At $`s=d`$, put $`\tau_n=N_d/n`$, interpreted as zero when $`d>k`$. Only types containing exclusively size-$`d`$ blocks can contribute at order $`n^k`$. Hence

```math
 n^{-k}\sum_y R_k(y)^d
   =\sum_{t=0}^{\lfloor k/d\rfloor}
      \frac{\tau_n^{dt}}{(k-dt)!(t!)^d}+o_{C,k,d}(1).                         \qquad (5)
```

At a given $`h`$ the pure size-$`d`$ type, when present, is unique. Every other type there loses a positive power of $`n`$ in the scaled $`\ell^d`$ norm, so mixed terms do not alter (5).

In particular take $`n=\lceil\log_2p\rceil`$ and let $`J`$ be the negative logarithm of the largest atom of the ordinary fair binary sum. If $`J<cn`$ for a sufficiently small absolute $`c>0`$, then $`N_3=N_4=N_5=0`$. Indeed even one nonzero vanishing polynomial of coefficient cost at most five at this span and order implies $`J\gg n`$. For fixed $`1<s<6`$ the definition of the Rényi entropy therefore yields $`H_s=\ln\binom nk+o(1)`$. The case $`s=1`$ follows by $`H_2\le H_1\le\ln\binom nk`$. [Every-prime classification up to cost six](../../solved-conjectures/research/lehmer-mahler-measure/which-relations-of-cost-six-can-occur-at-a-slow-multiplier.md)

There is also a growing-weight consequence. If $`N_3=N_4=N_5=0`$, the pointwise decomposition and the unit-equation bounds give

```math
 \|R_k\|_6\le\exp(O_C(k^5\ln(2k)))\,n^{k/6}.
```

Indeed a type's norm is at most $`n^{h/6}\exp(O_C(h^5\ln(2h+2)))\prod_j(nB_{j-1})^{t_j}`$, since $`U_h`$ has at most $`n^h`$ targets and uniformly bounded height as above. The powers of $`n`$ add to at most $`k/6`$ and $`\sum_j t_jj^5+h^5\le k^5`$. There are at most $`2^k`$ types. Consequently $`H_6\ge \ln\binom nk-O_C(k^5\ln(2k))`$ when $`k\le n/2`$, using $`\ln\binom nk\ge k\ln(n/k)`$. For $`k=o((\ln n/\ln\ln n)^{1/4})`$ the entropy is $`(1-o(1))\ln\binom nk`$, simultaneously at all orders from one through six. These weights occupy a vanishing fraction of the sites. Conditional on failure of Lehmer one can even find slow words with every relation of any prescribed bounded arity excluded on the full window, making each such sparse layer injective. A uniform exponential lower bound for the unrestricted binary support remains open. [Slow prime words with excluded sparse relations](../2026-12-09/slow-binary-multipliers-without-sparse-relations-of-any-native-width.md)

## The sixth moment measures the span of one positive return

For the same natural width and sufficiently small $`J/n`$, every vanishing positive six-set has, after removing its least exponent, the form

```math
 F(T)=A(T)+T^m A^*(T),\qquad A(T)=1+T^a+T^B,
 \qquad A^*(T)=T^B A(1/T),\quad 0\lt a\lt B\lt m.
```

All six sites are distinct, excluding the four-site exceptional polynomial with repeated coefficients. Positivity fixes the three signs in $`A`$ and the sign between the packets. One needs $`2a\ne B`$, $`m>40B`$, and at least two exterior roots of $`A^*`$. Moreover, **at most one normalized positive pattern occurs**. Indeed the coexistence theorem permits two normalized hosts only in the degree-three/degree-five doublet. In its first identity the smaller packet is $`1+qz-qz^3`$ and in the second it is $`1-z^2+qz^3`$, for $`q=\pm1`$ and $`z`$ a positive power of $`T`$. Each has a negative coefficient. The larger packet can be positive only for $`q=-1`$ in the first identity, with packet $`1+z^4+z^5`$, or $`q=1`$ in the second, with packet $`1+z+z^5`$. The signed lower bound applies simultaneously at the given prime and at every sufficiently small fixed threshold $`J/n`$. [Coexisting six-term returns and the doublet identities](../2026-12-09/which-six-term-returns-can-coexist-at-one-prime.md#how-many-packets-can-have-the-same-rational-function)

If the unique positive pattern is present, put $`L=m+B`$, its span. Otherwise put $`L=n`$. Every translate in the window vanishes and is minimal because no smaller positive set vanishes. Consequently $`N_6=n-L`$ exactly, including the absent case. Formula (5) for $`d=6`$ reads

```math
 n^{-k}\sum_y R_k(y)^6
   =\sum_{t=0}^{\lfloor k/6\rfloor}
     \frac{(1-L/n)^{6t}}{(k-6t)!(t!)^6}+o_k(1).
```

For $`k=6`$ this gives the entropy deficit $`\ln\binom n6-H_6=\tfrac15\ln(1+720(1-L/n)^6)+o(1)`$. Along a sequence with $`J=O(n/F_n)`$, $`F_n=(\ln n/\ln\ln n)^3`$, this deficit is $`o(1)`$ in the absent case and $`(\ln721)/5+o(1)`$ whenever the pattern occurs. To check the latter, the observed-atom inverse provides a marked nontorsion unit $`\alpha`$ of degree $`d\ll J/\ln(2+n/J)=O(n/(F_n\ln F_n))`$ and logarithmic measure $`H=O(J/n)=o(1)`$. Every such six-term return lifts to it by the norm estimate. Dobrowolski's degree bound gives $`H\gg1/F_n`$ since $`d\le n`$ eventually, with bounded degrees absorbed separately. The packet height estimate $`(m-B)H\le d\ln3`$ and $`m>40B`$ now give $`L=O(n/\ln F_n)`$. Thus $`N_6/n\to1`$ on the indicated subsequence. These alternatives do not assert that multipliers exist at that small rate. [Packet height estimate](../../solved-conjectures/research/lehmer-mahler-measure/a-factor-gap-for-six-signed-terms-outside-reciprocal-trinomial-pairs.md#the-dominant-trinomial-in-the-reciprocal-case) · [Dobrowolski's lower bound](https://doi.org/10.4064/aa-34-4-391-401)

The presence of a positive pattern also makes all unordered three-term sums on the original sites distinct, even allowing repeated sites. Any collision between different multisets would give a nonzero polynomial of cost at most six taking value zero at $`T=1`$. The positive host takes value six there. Its only possible companion differs from it by a factor $`1\pm T^v+T^{2v}`$, whose value at one is nonzero. Thus a three-term collision in a slow word forces $`N_6=0`$.

In the other direction, if $`L+a<n`$, the polynomial $`(1-T^a)F`$ gives two disjoint four-element subsets with equal sum in the same window. The two translates of each packet have exactly one coincident site, since $`2a\ne B`$, and the separation $`m>40B`$ excludes cross-packet coincidences. Thus exactly two sites cancel and four remain on each side. The indicated span condition always holds on the small-rate scale above for sufficiently large $`n`$. In this case the original list has unique three-term multiset sums and colliding four-term subset sums.

At weight six the error can be sharpened directly. There is an absolute $`C_0>1`$ such that for $`s\ge1`$ under the same slow-mark threshold,

```math
 0\le \sum_y R_6(y)^s-\left[\binom n6-N_6+N_6^s\right]
       \ll C_0^s n^4.
```

If $`N_6>0`$ the upper bound improves to $`O(C_0^s n^3)`$. Indeed $`R_6(0)=N_6`$ exactly, and every six-set at a nonzero target is zero-free. Its target multiplicity is bounded by an absolute constant. For two distinct six-sets with equal sum, remove $`6-i`$ common sites. Now every signed zero component of the resulting difference has size at least six. The number of ordered pairs with that intersection size is $`O(n^{6-i+\lfloor 2i/6\rfloor})`$ by anchoring the signed components as in (2). One needs $`i\ge3`$, and in the presence of a positive pattern, uniqueness of three-term sums forces $`i\ge4`$. At each nonzero target charge $`R_6(y)^s-R_6(y)`$ to its ordered colliding pairs with cost at most $`C_0^s`$. In particular, the displayed two terms give a relative $`1+o(1)`$ asymptotic simultaneously for $`1\le s=o(\ln n)`$. When $`N_6`$ exceeds the uniform bound on zero-free six-set multiplicities, zero is exactly the unique peak.

The power $`n^3`$ in the positive-pattern remainder at $`s=2`$ is attained if $`n-L-a\gg n`$. Translate the four-versus-four collision above to each admissible start and append the same two sites, outside the eight sites, to both words. The two common sites and the signed difference recover the choice. This gives $`\gg n^3`$ colliding pairs, of which at most $`N_6^2=O(n^2)`$ have endpoint zero.

There is a congruence for every fixed coefficient cost $`K`$ as $`J/n\to0`$. With the positive packet present, the fixed-cost divisibility theorem makes every return $`G`$ of cost at most $`K`$ on this window a multiple of $`F/Q`$ in the rational Laurent ring, where $`Q=\gcd(A,A^*)`$ is monic. After a shift of $`G`$, monicity and Gauss's lemma give divisibility over the integers. Thus $`G(1)`$ is a multiple of $`6/Q(1)`$. For $`g=\gcd(a,B)`$, the common roots are precisely $`\zeta`$ with $`\zeta^{B-2a}=1`$ and $`\zeta^a`$ a primitive cube root. Since $`a/g`$ and $`(B-2a)/g`$ are coprime, these exist exactly when $`3\mid (a+B)/g`$, and then they are exactly the roots of $`1+T^g+T^{2g}`$. The difference $`A-A^*=T^a-T^{B-a}`$ has simple nonzero roots. Hence $`Q=1+T^g+T^{2g}`$ in this case and $`Q=1`$ otherwise. Two bounded-weight subsets giving the same endpoint therefore have congruent cardinalities modulo two in the first case and modulo six in the second. The required slowness threshold can depend on the fixed total cost. [Divisibility at every fixed cost and prime transfer](../2026-12-09/which-six-term-returns-can-coexist-at-one-prime.md#divisibility-for-returns-of-any-fixed-cost)

## Keeping a slow prime multiplier and changing the signs

The proof of (1) and (4) also applies to any prescribed subset of the original sites and either sign prescribed independently at each site. In those formulas replace $`n`$ by the number of retained sites and compute $`N_j`$ for that signed list. The window hypothesis still uses the original width. In the unit-equation estimate one can sum over at most $`2^j`$ patterns of coefficients. The order assumption still excludes two-term signed relations, which suffices in (2).

In fact at every sequence of original marks of order greater than $`\sqrt p`$ with full fair collision exponent $`o(n)`$, one can sign **all** sites so that the full fair law is translated and for each fixed $`k`$ the signed $`k`$-subset law has min-entropy $`\ln\binom nk-O_k(1)`$. The same signing works for every fixed $`k`$ eventually along the sequence. The all-prime collision inverse gives a marked nontorsion unit $`\alpha`$ of degree $`D=o(n)`$ and $`\ln M(\alpha)=o(1)`$. Choose a real linear functional on one complex embedding nonzero on all the finitely many powers. Orient each site so that its value under the functional is positive. Every nonempty signed positive subset has nonzero native value. For each fixed $`k`$ a subset of size at most $`k`$ has native absolute norm at most $`k^D M(\alpha)^{n-1}<p`$ eventually; its modular value is then nonzero. Therefore all actual $`N_j`$ through $`k`$ vanish on this signing, and (4) bounds the largest $`k`$-set multiplicity by $`O_k(1)`$. Flipping fair binary digits only translates their total reading. Keeping the larger of the two sign classes also gives the same sparse conclusion on at least half of the original, unsigned sites, since all signs there agree. [Marked-unit and half-plane norm estimates](../2026-12-09/when-disjoint-positive-representations-can-have-nonzero-sum-at-the-original-prime.md#excluding-short-zero-subsums-at-a-slow-high-order-multiplier)

## A positive proportion of primes with an explicit third-moment transition

Let $`\alpha`$ be a root of the irreducible cubic $`1+T+T^3`$. Its unique real root is $`-u`$ with $`1/2<u<3/4`$ and $`u+u^3=1`$. The other two roots have absolute value $`u^{-1/2}`$, so $`M(\alpha)=1/u<2`$. The only normalized positive trinomial vanishing at $`\alpha`$ is $`1+T+T^3`$. Indeed $`1+(-u)^i+(-u)^j=0`$, $`0<i<j`$, forces both exponents odd, and $`2u^3<1`$ forces $`i=1`$. Then $`j=3`$.

Take any sufficiently large prime with a degree-one reduction $`x`$. A positive trinomial $`W`$ on the natural window satisfies $`|N(W(\alpha))|\le27M(\alpha)^{n-1}<p`$. Thus every modular triple is a translate of this same native triple. At a mark of order greater than $`\sqrt p`$ all such triples are minimal and $`N_3=n-3`$. These marks occur at a positive lower proportion of primes in every sufficiently large dyad. Indeed the prime ideal theorem gives $`(1+o(1))X/\ln X`$ degree-one prime ideals above $`X<p\le2X`$. All those at which the order is at most $`\sqrt p`$ divide some $`\alpha^m-1`$ with $`m\le\sqrt{2X}`$. The sum of their logarithmic norms is at most $`\sum_{m\le\sqrt{2X}}(m\ln M(\alpha)+3\ln2)=(\ln M(\alpha)+o(1))X`$. Since $`\ln M(\alpha)<1`$ and at most three ideals lie over each prime, a positive proportion remains. [Degree-one order count in a dyad](../2026-12-09/disjoint-nonzero-binary-representations-at-minus-lehmers-number.md#the-number-of-endpoints-at-one-cardinality)

For these actual prime marks, (5) has $`d=3`$ and $`\tau_n\to1`$. Below order three the moment is asymptotic to $`\binom nk`$. At every fixed order $`s>3`$, writing $`t=\lfloor k/3\rfloor`$, (1) gives

```math
 \sum_y R_k(y)^s\sim\frac{n^{k+(s-3)t}}{(k-3t)!(t!)^s}.
```

The type with $`t`$ triples is the unique one attaining that exponent. Replacing a triple by a larger block costs at least one free residual site, and using fewer blocks loses at least $`s-3`$ in the exponent. For $`k=3`$ the normalized third moment tends to $`7/6``, with $`1/6`$ from ordinary endpoints and $`1`$ from the zero endpoint.
