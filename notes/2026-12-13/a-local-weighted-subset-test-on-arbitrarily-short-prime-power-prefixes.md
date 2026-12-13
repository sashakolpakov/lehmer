# A local weighted subset test on arbitrarily short prime power prefixes

Let $n=\lceil\log_2p\rceil$. Choose any integer schedule $a=a(n)$ tending to infinity with $a=o(n)$, however slowly, and fix $L\ge1$. For a multiplier $x\in\mathbb F_p^\times$, keep some of the first $a$ powers of $x$. On the retained positions $J$ compute
```math
 U_{J,y}(L)=\sum_{\substack{\varnothing\ne S\subseteq J
                      \\ \sum_{i\in S}x^i=y}}L^{-|S|}.
```
Let $D_a(x,L)$ be the largest $|J|$ for which $U_{J,y}(L)\le1$ at every residue $y$, including zero. Only one prefix of length $a$ is needed. For $L=2$ the summands are exact dyadic rationals.

The supremum of the fractions $\delta$ for which, outside a relative-density-zero set of primes, **every** $x$ of order at least $n$ satisfies $D_a(x,L)\ge\delta a$ is exactly
```math
                         \inf_\alpha b_L(\alpha).                              \tag{1}
```
Here $\alpha$ runs over nontorsion algebraic units. The number $b_L(\alpha)$ is the limiting maximum density of positions on which every weighted fiber, **including the empty word**, has mass at most one. In particular, Lehmer’s conjecture is equivalent to a positive uniform fraction for this local test with $L=2$, for any one prescribed unbounded schedule as above. Equality (1) leaves the uniform positivity open. [Definition and the full-width, single-cardinality criterion](the-exact-density-of-masks-with-exponentially-bounded-ordinary-subset-fibers.md)

The exponential in the original question already appears in this short test. A passing mask of size $m$ puts total weight $(1+1/L)^m-1$ on nonempty subsets and at most one on each endpoint. It therefore reaches at least $(1+1/L)^m-1$ different residues. For $L=2$ and $m$ a fixed fraction of $a$, this is exponential in the number of tested positions. Passing from that conclusion on the short prefix to the full Mahler gap uses the limiting density identity above.

## Recovering the limiting density when the empty word is omitted

Write $B_m(\alpha,L)$ for the corresponding maximum with the empty word included in width $m$. Its limiting density is the infimum of $B_m/m$ over $m$. Fix $m$ and $\alpha$, and partition the length-$`a`$ prefix into $m$-site intervals and a remainder. At the native powers, if a tile's retained sites violate the full weighted bound, some endpoint has mass at least $1+\epsilon$. A single $\epsilon>0$ works for all such tiles since rescaling a tile to the first $m$ sites leaves only finitely many patterns and fibers. If none can violate it, no exceptional tiles are needed.

Choose an integer $r$ with $(1+\epsilon)^r>2$. Any $r$ disjoint violating tiles give one endpoint with full weighted mass greater than two on their union. Take a witness fiber on each tile and multiply their weighted masses. Every combination has the sum of the chosen endpoints, and their disjoint positions distinguish the combined subsets. Omitting the empty word costs at most one. Thus any mask passing the test $U\le1$ contains fewer than $r$ violating tiles. In particular
```math
 B_a(\alpha,L)\le D_a(\alpha,L)\le
       \lfloor a/m\rfloor B_m(\alpha,L)+rm+m.
```
Taking the limit in $a$ and then the infimum in $m$ gives $D_a(\alpha,L)/a\to b_L(\alpha)$.

For the prime lower estimate, on the original $n$ sites all signed equalities of weight at most $2a=o(n)$ lift simultaneously to a single nontorsion unit at the given multiplier, outside a relative-density-zero set of primes, whenever such a nonzero signed relation exists. Without a relation, all subset sums on the prefix are distinct. In the lift case a native mask attaining $B_a$ passes the modular test, since equality of any two subset sums on that mask involves at most $2a$ sites. Consequently $D_a(x,L)\ge a\inf_\alpha b_L(\alpha)$ uniformly at eligible multipliers on the retained primes. For the prime upper estimate fix $\alpha$ first. On a positive lower relative density of splitting primes a reduction $x$ has order at least $n$. Every native equality reduces, so a modular mask passing the test passes it natively. Any fraction above $b_L(\alpha)$ therefore fails on that set of primes for all sufficiently large widths. [Sparse lifting and order cutoff](testing-ordinary-subset-sums-at-one-arbitrarily-slowly-growing-cardinality.md#all-sparse-equalities-lift-at-the-same-mark) · [Large-order splitting reductions](the-worst-primitive-relation-count-at-high-order-prime-multipliers.md#why-the-sieve-threshold-disappears-from-the-final-equality)

## A choice of prefix that works at every prime

When $a\to\infty$ and $a\le n/(4\log_2 n)$ eventually, the **ordinary lower limit over all primes** agrees with (1):
```math
       \liminf_{p\to\infty}\ \min_{\mathop{\mathrm{ord}}_p(x)\ge n}
                  \frac{D_a(x,L)}a=\inf_\alpha b_L(\alpha).                    \tag{2}
```
In this range every sufficiently large prime satisfies the lower bound by the right side, with no deletion of primes. For example one can take $a=\lfloor\log_2 n\rfloor$, about $\log_2\log_2 p$ original positions. At $L=2$ all the endpoint tests on a proposed mask at this width can be performed by enumerating at most $2^a\le n$ subsets. Even testing all masks costs at most $3^a$ mask-and-subset pairs; both bounds count combinatorial operations, with integer weights after multiplication by $2^a$.

To prove the lower bound, suppose there is a nonzero signed relation $W(x)=0$ on the first $a$ powers. Divide out its first power of $T$ and adjust its sign to make it monic. Its constant term is a unit. Choose an irreducible monic factor $P$ over the integers with $P(x)=0$ modulo $p$. Its Mahler measure is at most that of $W$, which by Jensen and Parseval is at most $\sqrt a$. For every signed word $V$ on these same positions, degree at most $a-1$, the root product gives
```math
 |\mathop{\mathrm{Res}}(P,V)|\le a^{\deg P}M(P)^{a-1}\le a^{3a/2}\lt p
```
for all large $n$ in the stated range. If $V(x)=0$, the resultant must consequently vanish. Conversely every multiple of $P$ vanishes at $x$. All binary equalities are therefore exactly the native equalities of a root of $P$.

Such a root cannot be torsion. If $P=\Phi_m$, then $\varphi(m)<a$ and the order of $x$ divides $m$ because $\Phi_m$ divides $T^m-1$. The product formula for $\varphi$ gives $m\le2\varphi(m)^2$ (each prime-power factor of $\varphi(m)^2/m$ is at least one except for $2^1$, with factor $1/2$). Also $m/\varphi(m)\le 1+\log_2 m$: for the $`j`$th distinct prime divisor use $p_j\ge j+1$ in the product of $p_j/(p_j-1)$. Consequently $m\le a(2+2\log_2 a)<n$ for the prescribed prefix, contrary to the order hypothesis. A nontrivial relation thus produces a nontorsion unit at every prime. In its absence one may keep all the positions. The splitting-prime argument above gives the opposite inequality for the lower limit. The question remaining in (2) is whether a fixed positive fraction passes the dyadic test at all these multipliers.

There is an unconditional lower bound at every one of these primes,
```math
       \min_{\mathop{\mathrm{ord}}_p(x)\ge n}\frac{D_a(x,2)}a
            \ \gg\ \left(\frac{\ln\ln(3a)}{\ln(3a)}\right)^3 .
```
In the lift case write $d=\deg P<a$ and $H=\ln M(P)>0$. Keeping the first $d$ powers gives distinct subset sums by linear independence. The native dissociation bound also gives a mask with distinct sums of size at least $(a/10)\min(1,H/(2\ln64))$ at every width. Both masks pass the weighted test, and both transfer exactly. Applying Dobrowolski's lower bound to $H$ and using $d<a$ gives the estimate after adjusting the absolute constant for bounded degrees. The bound tends to zero with $a$. [Uniform dissociation at a fixed Mahler measure](../../research/lehmer-mahler-measure/periodic-dissociated-powers-and-the-mahler-gap.md) · [Dobrowolski's degree estimate](https://doi.org/10.4064/aa-34-4-391-401)

This also locates a concrete algebraic witness from a prime measurement. In the every-prime range, if $D_a(x,2)=r<a/10$, a marked irreducible factor as above has degree at most $r$ and $0<\ln M(P)\le20(\ln64)r/a$. Indeed $r\ge d$ and the capped dissociation bound just proved cannot be on its constant branch. Consequently a sequence of measured fractions tending to zero would produce explicit nontorsion units of Mahler measure tending to one.

## Testing all the multipliers at one prime

At $a=\lfloor\log_2 n\rfloor$ one can compute the **exact worst mask size at a given prime**, including every eligible multiplier, in deterministic time polynomial in $\log p$. Enumerate the nonzero signed difference polynomials of degree below $a$. There are at most $3^a$. Away from all their roots every subset sum is distinct, so the answer is $a$. The exceptional roots form a set of at most $a3^a$ elements. One does not need to extract the individual roots in $\mathbb F_p$.

For each word $W$ use $\gcd(W,T^p-T)$ to obtain the product of its distinct linear factors. Refine their union into pairwise coprime factors according to which words vanish, repeatedly taking polynomial gcds and exact quotients. Remove the roots of order below $n$ by tests against $T^j-1$ for $1\le j<n$, and exclude zero. On each surviving class two subset sums agree at one root precisely when they agree at every root, since their difference is one of the signed words (up to an invertible monomial or sign). Compute the common endpoint partition by taking polynomial remainders modulo the class factor. Its degree counts the multipliers in that class. The total number of eligible scalars is $`p-1-\sum_{j\mid p-1,\,j<n}\varphi(j)`$ by cyclicity; this can be found by enumerating only the integers below $n$.

Testing the candidate masks against each resulting partition gives the exact answer. All root computations can be done using polynomials of degree polynomial in $n$ and coefficients of $O(n)$ bits. Binary modular powering uses $O(\log p)$ squarings and products for the $`p`$th-power test. The enumeration of all masks and their subsets adds a factor of at most $3^a$. This gives a finite computation per prime while (2) still asks for one lower bound valid at all sufficiently large primes. [Exact census program](verify_local_weighted_prime_prefix.py)

One can also compute an upper bound for the **limiting** worst density using rational polynomial arithmetic alone. Put $u_a=\inf_\alpha D_a(\alpha,2)/a$. Form the common-root classes of the signed words over $\mathbb Q$, using squarefree parts and gcds, and remove roots of unity using $T^j-1$ for $j\le 2a^2$. All remaining roots are nontorsion units since the normalized signed words are monic up to sign with constant term a unit. Every source outside these classes has distinct subset sums on the prefix. Thus the minimum over the computed classes and the generic value one gives $u_a$ exactly. Normalized minima along doubling widths decrease:
```math
                  u_{2a}\le u_a,\qquad
                  \lim_{j\to\infty}u_{2^j}=\inf_\alpha b_2(\alpha).
```
Indeed the local condition is hereditary and the second half of a power list rescales to the first, so $D_{2a}(\alpha,2)\le 2D_a(\alpha,2)$. At each width $D_a(\alpha,2)/a\ge b_2(\alpha)$. Conversely fixing any one source before taking widths to infinity bounds the upper limit by its $b_2$. These rational upper bounds can certify a decrease of the uniform constant; a lower bound valid at every width remains necessary to prove its positivity.

At width six, the native census checks 732 colliding nontorsion algebraic roots. Exactly six require dropping a site, the roots of $T^3-T-1$ and its reciprocal. At a root of the first cubic the subsets $`\{5\}`$, $`\{0,4\}`$, $`\{2,3\}`$ and $`\{0,1,2\}`$ all represent the fifth power, giving weight $9/8$. At width eight the exact minimum mask size is seven among all nontorsion algebraic units. The census finds 18 roots requiring a deletion out of 10,176 with any binary collision.

For the prime $p=2^{127}-1$, the prescribed prefix has six positions. The census finds exactly two eligible multipliers for which the largest passing mask has size five. All other eligible multipliers pass with all six positions. The two exceptional multipliers satisfy $T^3-T-1=0$ and its reciprocal equation, respectively. The following commands reproduce the census and a smaller exhaustive cross-check.

```sh
uv run notes/2026-12-13/verify_local_weighted_prime_prefix.py 170141183460469231731687303715884105727
uv run notes/2026-12-13/verify_local_weighted_prime_prefix.py 271 --width 9 --cross-check
uv run notes/2026-12-13/verify_local_weighted_prime_prefix.py --native --width 8
```

For a benchmark from the potential small-measure sources, let $\lambda=1.176280818\ldots$ be Lehmer's degree-ten Salem number. Its native limiting density at $L=2$ satisfies
```math
                 \frac13\ \le\ b_2(\lambda)
                     \ \le\ \frac{\ln\lambda}{\ln(3/2)}<0.401 .
```
For the upper bound a feasible mask has $(3/2)^{|J|}$ total weighted mass, while the embedding box gives $O_\lambda((1+a)^{10}\lambda^a)$ possible endpoints. For the lower bound keep every third power. For any ratio $\beta\ge(1+\sqrt5)/2$, consider a represented positive target $Y$ with $\beta^j\le Y<\beta^{j+1}$. Every representation must contain $j$ or $j-1$: all finitely many available smaller powers sum to strictly less than $\beta^{j-1}/(\beta-1)\le\beta^j$. Branch on using $j$ or, if it is absent, on using $j-1$. Each branch contributes at most $1/2$ by induction on the size of the available mask, including the empty representation for the residual target zero. The full weighted bound holds at every width. Apply this to $\beta=\lambda^3>1.627>(1+\sqrt5)/2$. At the golden ratio the threshold $L=2$ is itself sharp. [Lehmer's degree-ten polynomial](../../research/lehmer-mahler-measure/the-exact-digit-cutoff-from-lehmers-degree-ten-polynomial.md) · [Golden-ratio threshold](when-the-empty-word-has-maximal-mass-in-a-biased-power-sum.md)

The same argument gives a two-sided estimate for **every** Salem number $\beta>1$. Write $H=\ln\beta$ and $\varphi=(1+\sqrt5)/2$. Retain every $`g`$th position with $g=\lceil(\ln\varphi)/H\rceil$, and use the embedding estimate on the full list for the upper bound. Then
```math
    \frac{1}{\lceil(\ln\varphi)/H\rceil}
       \le b_2(\beta)\le \min\!\left(1,\frac{H}{\ln(3/2)}\right).
```
In particular if Salem numbers approach one, the density in this finite-group test decays linearly in $H$ when the prime tends to infinity for each fixed source first. More precisely, when $H<\ln2$ all binary partitions agree at every sufficiently large reducing prime of the fixed source, by the bound $a^d\exp(aH)<p$ for the norms of nonzero differences at this prefix, so $D_a(x,2)/a\to b_2(\beta)$ along its reductions. The threshold on the prime can depend on the source.

## A finite estimate on arbitrary scattered packets

There is also a pointwise conversion on **every** finite list in an abelian group, even when the group and the list vary. Suppose each sum of exactly $t$ distinct terms of a given mask has at most $K^t$ representations. Take $1\le K<L$ and $1\le a\le t$ such that
```math
                            L^{t-a+1}>atK^t.                                   \tag{3}
```
Removing fewer than $2at$ sites makes **every** packet of at most $a$ remaining sites satisfy $U_{B,y}(L)\le1$ at every endpoint. For fixed $K,L$ one may take $a=\lfloor c t\rfloor$ for any $0<c<1-\ln K/\ln L$ and all large $t$. In particular, if $t=o(\sqrt n)$ the loss is $o(n)$ on an $n$-site list.

Take a maximal family of disjoint violating packets. If it contains $2t$ packets, reserve the last $t$. In each of the first $t$ choose an endpoint with nonempty mass $Z_i>1$. Independently sample a nonempty word in that fiber with probabilities $L^{-|S|}/Z_i$. Stop as soon as the accumulated cardinality reaches $t-a+1$. Each increment is between one and $a$, so the stopped size $s$ is between $t-a+1$ and $t$. There are at most $at$ possible pairs of stopping index and size. One pair has probability at least $1/(at)$. For that pair every stopped prefix gives the same group element, and each specific prefix has probability $L^{-s}/\prod_i Z_i\le L^{-s}$, with the product over used packets. Distinct prefixes are distinct subsets. Padding all these subsets with the same $t-s$ sites from the reserve gives more than $K^t$ representations at size $t$ by (3). This contradiction bounds the maximal family by $2t-1$ packets. Deleting its union meets every violating packet.

## Why the empty word changes the pointwise conversion

Fix $K>1$ and $0<c<\ln K$. For increasing odd primes $b$, put $k=\lfloor cb/\ln b\rfloor$, $n=b^k$, $q=n/b$ and $t=b^2$. There exist primes $2^{n-1}<p<2^n$ and multipliers $x$ of exact order $n$ with both of the following properties.

* On the full list every cardinality-$`t`$ fiber has at most $K^t$ representations.
* There are $q$ disjoint $b$-site packets each summing to zero. Passing the test **with** the empty word on all $b$-site packets requires at least $q$ deletions at every finite $L$. Here $q/t^2\to\infty$ and $b/t\to0$.

At a primitive complex $`n`$th root, the minimal polynomial is $\Phi_n(T)=1+T^q+\cdots+T^{(b-1)q}$. A signed difference of degree below $n$ vanishes precisely if it is $\Phi_n$ times a polynomial of degree below $q$. Thus its coefficients are constant on each column of indices congruent modulo $q$. In each endpoint fiber a column with some zero and some one bits is fixed in its entirety. Other columns are full or empty. The prescribed cardinality fixes the number of full columns at some $j\le t/b=b$. For large $b$ each fiber therefore has at most $\binom qb\le(eq/b)^b=\exp((c+o(1))t)<K^t$ elements. Every full column represents zero.

Siegel–Walfisz gives $\gg 2^n/(n\varphi(n))$ primes in the given dyad congruent to one modulo $n$. For differences $W$ of two weight-$`t`$ words discard primes dividing any nonzero $`\mathop{\mathrm{Res}}(\Phi_n,W)`$. There are at most $\binom nt^2=\exp(o(n))$ candidate differences, and each nonzero resultant has absolute value at most $(2t)^{\varphi(n)}$. The total number discarded is $\exp(o(n))$. At every remaining prime, a multiplier of order $n$ exists and all its weight-$`t`$ fibers agree with the native ones. The column sums vanish there by a geometric series. These primes establish the pointwise obstruction at the order cutoff. The estimate (1) already allows exceptional primes. A separate construction realizes the same obstruction at orders above $p^\eta$ for every fixed $0<\eta<1/2$. [High-order disjoint zero sums](high-order-prime-multipliers-with-many-disjoint-positive-zero-sums.md) [Uniform prime number theorem in arithmetic progressions](https://kskedlaya.org/ant/chap-errorbounds2.html)

For a small exact instance take $p=271$, $x=106$, $n=9$ and $t=b=3$. The 84 triples give 82 residues. The sole triple collision of multiplicity greater than one is the three columns at zero.
