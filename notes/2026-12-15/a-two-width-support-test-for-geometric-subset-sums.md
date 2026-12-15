# A two-width support test for geometric subset sums

For an odd prime $`p`$ and any nonzero $`x\in\mathbb F_p`$, let $`Y_j`$ be the number of distinct binary sums on $`1,x,\ldots,x^{j-1}`$. Write $`Q=\log p`$, $`n=\lceil\log_2p\rceil`$, $`Y=Y_n`$, $`g=(\log Y)/n`$ and $`a=(\log 2)^2`$. Define two integers and a second width by

~~~math
       b=\max\{i\ge0:Y^i\le2^n\},\qquad B=2^b,\qquad
       m=\min\{j\ge1:Y^j\ge p^n\}=\lceil Q/g\rceil .
~~~

Consider the test

~~~math
                             Y_m^B\ge p^{B-1}.                            \tag{1}
~~~

It only counts occupied residues at these two widths. A uniform positive lower bound on $`g`$ over passing marks at all sufficiently large primes is equivalent to the uniform positive Mahler gap. This includes every multiplicative order.

Unconditionally, every sequence passing (1) with $`p\to\infty`$ and $`g\to0`$ satisfies

~~~math
 \liminf\frac{g^{1/3}}{\log(1/g)}
        \left[\log(ng)-\frac{(\log2)^2}{g}\right]
                       \ge \frac{1}{\sqrt[3]{12}} .                     \tag{2}
~~~

In particular $`ng\exp(-a/g)\to\infty`$ and $`\liminf g\log n\ge a`$. This is still a rate tending to zero. The earlier one-width inverse-logarithmic estimate uses the largest fiber at width $`n`$. [One-width flatness test](an-inverse-logarithmic-rate-for-nearly-uniform-subset-sums.md)

## Why this restriction suffices

If the uniform gap fails, the split-prime construction gives marks of order above $`p^{1/3}`$ with $`g\to0`$ whose largest atom at width $`m`$ is at most $`p^{-(1-1/B)}`$. Their supports satisfy (1). Conversely suppose $`g\to0`$ along passing marks. Their orders $`r`$ satisfy $`r/(ng)\to\infty`$. In fact if $`r\le Cng`$ on a subsequence, a width-$`m`$ word can be specified at its endpoint by the number of selected positions in each exponent class modulo $`r`$. Multiplying the numbers of choices and applying the arithmetic-geometric mean inequality gives $`\log Y_m\le r\log(1+m/r)`$. The right side increases with $`r`$ and is $`O_C(ng\log(1/g))=o(Q)`$, contradicting (1). The largest size $`k`$ of a dissociated mask at the original width satisfies $`k\le ng/\log2`$. The measured-rank inverse theorem consequently applies with $`r>Kk`$ for its absolute $`K`$ and supplies marked nontorsion units of log measure $`O(g)`$. [Split-prime witnesses and the earlier largest-atom test (8)](the-first-extra-collision-and-the-growth-of-a-slow-prime-word.md#a-two-width-test-with-integer-comparisons) · [Measured-rank inverse above the order threshold](../../research/lehmer-mahler-measure/how-many-algebraic-sources-can-explain-a-small-dissociated-rank.md#the-order-cutoff-in-terms-of-the-rank)

## A power-basis block that costs little to reserve

Write $`K_j(\alpha)`$ for the analogous support size at an algebraic unit $`\alpha`$ of degree $`d`$. Fix an integer $`u\ge1`$. Choose a stride $`k=ue`$ where $`e=[\mathbb Q(\alpha):\mathbb Q(\alpha^k)]`$. Such a stride exists by iterating $`k\mapsto u[\mathbb Q(\alpha):\mathbb Q(\alpha^k)]`$ starting at $`u`$. Each term divides its successor by the tower law, and all are at most $`ud`$. Put $`\beta=\alpha^k`$, $`b_0=d/e`$, $`j=\lfloor n/k\rfloor`$, $`L=\lfloor j/b_0\rfloor`$, $`K=K_j(\beta)`$. If $`L\ge1`$ then

~~~math
               K_n(\alpha)\ge K^e
                  \left[1+(u-1)K^{-1/(b_0 L)}\right]^d.               \tag{3}
~~~

To prove it, choose the lexicographically first bit word for each of the $`K`$ row endpoints. Take the uniform law on these representatives. After deleting any set of positions, its projected words are lexicographically first for their partial endpoints, since a smaller representation could replace that part of the original word. Delete each of $`L`$ disjoint consecutive $`b_0`$-blocks in turn. Each site occurs in at least $`L-1`$ of the complementary masks. Shearer's entropy inequality shows that the sum of the logarithms of their support sizes is at least $`(L-1)\log K`$. Thus some removed block leaves at least $`K^{1-1/L}`$ row sums, also trivially true when $`L=1`$. Any such block is an integral basis of $`\mathbb Z[\beta]`$ since $`\beta`$ is a unit. [The earlier basis-block deletion estimate](../2026-12-12/what-one-ordinary-doubling-reveals-about-the-rank-of-local-binary-returns.md#reserving-a-cube-while-keeping-the-other-endpoints) · [Shearer's inequality for restricted lexicographic representatives](../2026-12-14/a-prescribed-almost-arithmetic-list-for-the-three-site-interval-test.md#choosing-the-width-before-reduction)

Among the first $`kj`$ sites take $`u`$ groups of $`e`$ adjacent rows of stride $`k`$. Their $`e`$ directions are independent over $`\mathbb Q(\beta)`$, so each group supplies $`K^e`$ sums. In each row reserve the block just found. Together the reserved generators span a basis of a rank-$`d`$ lattice containing all values of that group. Its sums have the form $`U+C`$, with $`C`$ the binary cube of that basis and $`|U|\ge K^{e(1-1/L)}`$. For any finite nonempty preceding set $`T`$, one has $`|T+U+C|^{1/d}\ge |T|^{1/d}+|U|^{1/d}`$. Indeed thicken by the half-open unit cube in each occupied lattice coset of $`T`$. The sum of two such cubes fits in $`C`$ plus one unit cube. Apply Brunn–Minkowski in each coset, then sum the binomial expansions using $`\sum_i t_i^s\ge(\sum_i t_i)^s`$ for $`0<s\le1`$. Start from one full group and add the other $`u-1`$ groups. This proves (3). [Power-row lattices and the Brunn–Minkowski inequality with a reserved cube](../2026-12-12/how-much-finite-binary-growth-exceeds-the-mahler-term-across-power-rows.md#combining-packets-on-the-original-positions)

## The exponential error in the native support estimate

For any nontorsion unit of sufficiently small log measure $`H`$, at every width $`N`$ we use

~~~math
        \log K_N\ge NH(1-Ce^{-\sigma/H}),\qquad
                     \sigma=\frac{\pi^2\log2}{4}.                        \tag{4}
~~~

Here is the constant for support. Choose a power of two $`r`$ so $`s=rH\in[(\log2)/2,\log2]`$, and choose a stride $`k=re`$ as above. First take $`N=kj`$. The $`r`$ groups of $`e`$ rows have laws $`\lambda_i`$. Hölder bounds the fair collision probability by $`\prod_{i=1}^r(\int|\widehat\lambda_i|^{2r})^{1/r}`$ on the dual torus. Each integral is the collision probability of $`r`$ copies of this group and factors into $`e`$ scalar collision probabilities at the powered unit of log measure $`s`$. By the native Gaussian comparison (6), each scalar factor is at most

~~~math
       \left[e^{-s}\frac{\Theta((r/2)e^{-2s})}{\Theta(r/2)}\right]^j,
       \qquad \Theta(v)=\sum_{l\in\mathbb Z}e^{-2\pi^2 v l^2}.
~~~

The logarithm of the theta quotient is at most $`C e^{-\pi^2 r e^{-2s}}\le C e^{-\sigma/H}`$, since $`s e^{-2s}\ge(\log2)/4`$ on this interval. Now $`ej s=NH`$ and $`s`$ is bounded away from zero. The reciprocal collision probability bounds support from below, proving (4) at multiples of $`k`$. At any $`N`$, $`K_{kN}\le K_N^k`$ by concatenation, giving (4) without a width restriction. [Native Gaussian Fourier moment (6), power rows and the theta estimate](../../research/lehmer-mahler-measure/total-variation-cutoff-at-degree-one-primes-of-a-fixed-algebraic-unit.md#high-fourier-moments-and-disjoint-complete-binary-sums)

## A support deficit at the second width

The following holds even before imposing (1). Suppose $`g\to0`$ along a sequence with $`p\to\infty`$ and

~~~math
                        c=\limsup g\log n<\sigma/3.
~~~

There exists a marked monic irreducible unit polynomial $`P`$ of degree $`d`$, with $`P(x)=0\bmod p`$, such that

~~~math
                  \liminf\frac{g}{d}(Q-\log Y_m)
                              \ge (\log2)\log3-c .                       \tag{5}
~~~

Use the modular-factor inverse with $`F=T-x`$ and the fair collision entropy at width $`n`$, which is at most $`ng`$. Its full unit polynomial has degree $`O(ng/\log(1/g))`$ and log measure $`O(g)`$. Choose any marked irreducible factor $`P`$ of it and let $`H=\log M(P)`$. The product of the factors' measures is the full measure, so $`H=O(g)`$. For a signed difference at width $`n`$ coprime to $`P`$, the absolute resultant is between one and $`n^d e^{(n-1)H}<p`$ eventually, since $`d\log n/n=O(g\log n/\log(1/g))=o(1)`$. Such a difference cannot vanish at $`x`$. Every multiple of $`P`$ reduces to a relation. Thus $`Y_n=K_n(\alpha)`$ for any complex root $`\alpha`$ of $`P`$. If $`H>0`$, the native atom inequality at this width gives $`H\le-\tfrac12\log(1-2g)=g+O(g^2)`$. [Any-order modular-factor inverse, (1)](../../research/lehmer-mahler-measure/what-many-simultaneous-power-relations-cost-in-one-binary-word.md) · [Finite native atom inequality](an-explicit-all-prime-bound-for-ordinary-binary-words.md#transfer-from-a-short-collision)

At all widths, reduction gives $`Y_m\le K_m(\alpha)\le(6m)^d e^{(m-1)H}`$. For the last inequality bound real and complex embedding coordinates and partition them into half-open real intervals of length $`1/2`$. Two points in one product box have difference of modulus less than one at every conjugate, contradicting a nonzero integral norm. Also $`g\log(6m)=g\log n+o(1)`$ since $`m=\lceil Q/g\rceil`$. If $`H=0`$, this support estimate gives $`\log Y_m=o(Q)`$ and $`gQ/d\gg\log(1/g)`$, proving (5) along such indices.

For $`H>0`$, take $`u=3`$ in (3). We have $`n/d\to\infty`$ and hence $`b_0L\sim j`$. Since $`K^e\le Y_n`$ and $`ej\sim n/3`$, one has $`(\log K)/(b_0L)=O(g)`$. The logarithm of the bracket in (3) is consequently $`\log3-O(g)`$. Apply (4) to the powered unit at log measure $`3H`$. Rounding the rows costs at most $`3eH\le3dH=o(d)`$. Also $`n\exp[-\sigma/(3H)]\to0`$, since $`H\le g+O(g^2)`$ and $`c<\sigma/3`$. These bounds give

~~~math
                     ng\ge nH+d(\log3-o(1)).
~~~

At the later width use $`m-1<Q/g`$. The resulting estimate is

~~~math
    \frac{g}{d}(Q-\log Y_m)
             \ge \frac{Q}{d}(g-H)-g\log(6m)
             \ge \frac Qn(\log3-o(1))-g\log(6m).
~~~

As $`Q/n\to\log2`$ this proves (5).

## Size of a passing word

On a passing sequence with $`\limsup g\log n\le a`$, (5) applies because $`a<\sigma/3`$. The cyclotomic case above would give $`\log Y_m=o(Q)`$ and is excluded by (1). Using $`Q-\log Y_m\le Q/B\le2Qe^{-a/g}`$ in (5) gives

~~~math
                  \liminf\frac{ng}{d}\exp(-a/g)
                                 \ge \frac12\log(3/2).                  \tag{6}
~~~

Thus the correction to $`a/g`$ in $`\log(ng)`$ is at least $`\log d-O(1)`$ here. In this range $`d\to\infty`$ since $`H\to0`$ for nontorsion units. Louboutin's asymptotic estimate $`H\ge(9/4-o(1))(\log\log d/\log d)^3`$, together with $`H\le g+O(g^2)`$, gives

~~~math
                 \liminf\frac{g^{1/3}\log d}{\log(1/g)}
                                       \ge\frac1{\sqrt[3]{12}}.
~~~

Indeed, writing $`t=\log d`$, the estimate gives $`g^{1/3}t\ge((9/4)^{1/3}-o(1))\log t`$. First this yields $`t\gg g^{-1/3}`$ and then $`\log t\ge \tfrac13\log(1/g)-O(1)`$. Finally, along any subsequence where the left side of (2) is bounded above, multiplying that bound by $`g^{2/3}\log(1/g)`$ gives $`\limsup g\log n\le a`$. Equations (5) and (6) therefore apply to every potential violation of (2), proving the claim for all passing slow marks. [Louboutin's bound as stated by Voutier, introduction, p. 2](https://arxiv.org/pdf/1211.3110#page=2)
