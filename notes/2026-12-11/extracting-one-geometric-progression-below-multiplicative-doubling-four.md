# Extracting one geometric progression below multiplicative doubling four

Let $`p`$ be a prime and $`n=\lfloor\log_2 p\rfloor`$. For a set $`A\subseteq\mathbb F_p^\times`$, write $`AA=\{ab:a,b\in A\}`$ and let $`K(A)`$ be the number of different sums of subsets of $`A`$, including the empty set. Write $`S_n(y)`$ for the subset sums of the list $`1,y,\ldots,y^{n-1}`$.

**Theorem.** There are absolute constants $`c,C>0`$. Suppose $`p`$ is sufficiently large, $`|A|=n`$, every quotient of two distinct members of $`A`$ has multiplicative order greater than $`p^{1/3}`$, and $`|AA|\le (4-\varepsilon)n`$, where $`0\le\varepsilon\le1`$. Put $`\eta=\max(\varepsilon,n^{-1/2})`$. There is a multiplier $`y`$ of order greater than $`p^{1/3}`$ such that at most $`C/\eta`$ multiplicative translates of $`\{1,y,\ldots,y^{n-1}\}`$ cover $`A`$. One of these translates meets at least $`c\eta n`$ of its sites. For that same multiplier,

```math
             \ln |S_n(y)|\le \frac{C}{\eta}\ln K(A).
```

In particular, a fixed deficit below doubling four lets an exponential lower bound for all eligible ordinary power lists pass to all these sets, with a loss linear in the deficit in the exponent. The extracted sites may have arbitrary gaps. At doubling four the guaranteed number of sites on one progression still grows at least as $`\sqrt n`$. Both intersection bounds have the correct order of magnitude.

## Lifting products into integer coordinates

Apply the Green–Ruzsa theorem to $`A`$ in the multiplicative group with doubling constant at most four. It gives a containing coset progression of absolute bounded rank and size $`O(n)`$. Translate its coordinate intervals to start at zero, then symmetrize about zero with the same generators. This increases parameter volume by at most $`2^d`$ at rank $`d`$. The original progression is proper, so its parameter volume times its subgroup size equals its cardinality. Apply the Tao–Vu properization theorem to the symmetric progression with parameter two. The resulting translate of a **2-proper** coset progression contains $`A`$, has rank $`d\le d_0`$, and has size at most $`C_0 n`$, with absolute $`d_0,C_0\ge1`$. Here 2-proper means that the map from the doubled coordinate box and the subgroup to the ambient group is injective. Translate the box to nonnegative coordinates for counting. [Green and Ruzsa, Theorem 1.1](https://arxiv.org/pdf/math/0505198#page=2). [Tao and Vu, Corollary 1.18](https://arxiv.org/pdf/math/0701005#page=7).

Write $`H`$ for the subgroup and $`B`$ for the integer coordinate box, with side cardinalities $`L_1\ge L_2\ge\cdots`$ and volume $`V=\prod_i L_i`$. We have $`|H|V\le C_0n`$. For large $`p`$, $`|H|\lt p^{1/3}`$. Two distinct sites in one $`H`$-coset would have quotient of order at most $`|H|`$. Thus projection modulo $`H`$ is injective on $`A`$, giving $`n`$ distinct coordinate tuples $`E\subseteq B`$. In particular $`V\ge n`$ and $`|H|\le C_0`$. By 2-properness two distinct sums of coordinate tuples give distinct cosets modulo $`H`$. Hence

```math
                        |E+E|\le |AA|.
```

## Compressing two or three coordinates

Append sides of length one as needed. For $`j=2,3`$ we claim

```math
  |E+E|\ \ge\ 2^j\left(n-V\sum_{i=1}^j\frac1{L_i}\right).
```

Fix all coordinates after the first $`j`$. If $`F`$ is the fiber at tuple $`w`$, its self-sums have remaining tuple $`2w`$. These contributions are disjoint across fibers. Within each $`F`$, compress along coordinate $`i`$ by replacing every nonempty coordinate fiber of size $`t`$ by $`\{0,\ldots,t-1\}`$. For each projected output tuple the compressed sum fiber is an initial segment, with size the maximum of $`t+t'-1`$ over contributing fiber pairs. The original union has at least this size by the integer sumset bound for two finite sets. Thus compression preserves $`|F|`$ and does not increase $`|F+F|`$. Compression along another coordinate preserves earlier downward closure because the parallel slices in that earlier direction are nested. Compress once in each of the first $`j`$ directions to obtain a downset in the same box. [Green and Tao, compression for sumsets](https://arxiv.org/pdf/math/0511069#page=5).

Each downset point $`x`$ with all coordinates positive produces the $`2^j`$ sums $`2x-\delta=x+(x-\delta)`$, $`\delta\in\{0,1\}^j`$. These sums are distinct over both $`x`$ and $`\delta`$ by coordinatewise parity. Across all the compressed fibers, at most $`V\sum_{i=1}^j 1/L_i`$ sites have a zero among the first $`j`$ coordinates. This proves the claim.

The comparison with $`|E+E|\le(4-\varepsilon)n`$ now gives $`L_3\le 6C_0`$ from $`j=3`$, and $`\varepsilon L_2\le 8C_0`$ from $`j=2`$. In addition $`L_2^2\le V\le C_0n`$. Let $`D=\max(3,d_0)`$ and use $`D`$ coordinates, padding with ones. Then $`L_2\le 8C_0/\eta`$ and all $`L_i`$ with $`i\ge3`$ are at most $`6C_0`$.

Fix the subgroup entry and all coordinates except the first. Each resulting line in the coset progression is a multiplicative translate of a length-$`L_1`$ progression with the same first-coordinate ratio $`y`$. Since $`L_1\le C_0n`$, one can cover each line by at most $`\lceil C_0\rceil`$ translates of the length-$`n`$ progression, extending the last interval if necessary. The number of translates is at most $`C_1/\eta`$, where one valid absolute constant is

```math
                 C_1=8C_0^2\lceil C_0\rceil(6C_0)^{D-2}.
```

Some translate therefore meets $`A`$ in at least $`t=\lceil\eta n/C_1\rceil`$ sites. Since $`\eta n\ge\sqrt n`$, it contains two distinct sites once $`n>C_1^2`$. Their quotient is a power $`y^k`$ with $`0<|k|\lt n`$. Its order divides the order of $`y`$. The hypothesis on the quotient proves the claimed order of the coordinate ratio itself.

## Passing from the selected sites to every position

Choose an exponent set $`I\subseteq\{0,\ldots,n-1\}`$ for the $`t`$ selected sites. Let $`S_I(y)`$ be the subset sums on these positions. Their scalar translate lies in $`A`$ at the level of generators, so $`|S_I(y)|\le K(A)`$.

For each full-list sum take its lexicographically first representing binary word, and let $`X`$ be uniform on the resulting words. Its restriction to any coordinate set is again the first word for its partial sum. Otherwise one could replace only the restricted coordinates and obtain an earlier full representative. For $`1-n\le s\le n-1`$ use the coordinate set $`J_s=(s+I)\cap[0,n)`$. Its restriction has at most $`|S_I(y)|`$ possible values, since translation of the retained exponents multiplies their sums by $`y^s`$. Every full coordinate occurs in exactly $`|I|`$ of these restrictions. Shearer's entropy inequality gives the exact finite estimate

```math
  |I|\ln |S_n(y)|\le\sum_{s=1-n}^{n-1} H(X_{J_s})
            \le (2n-1)\ln |S_I(y)|.
```

Taking $`C=2C_1`$ and $`c=1/C_1`$ proves the theorem. [Arbitrary-mask subset-sum inequality and its proof](../../solved-conjectures/research/lehmer-mahler-measure/binary-subset-sums-on-arbitrary-masks-of-geometric-powers.md).

## A complete two-dimensional rectangle at doubling four

Under the same order hypothesis and $`|AA|\le4n`$, there is a proper rectangle $`R=\{y^i z^j:0\le i\lt L_1,\ 0\le j\lt L_2\}`$ with $`|R|\asymp n`$ and $`\ln K(R)\le 4C_0\ln K(A)`$. To see this, fix the subgroup entry and every coordinate beyond the first two. This partitions the container into $`q=|H|\prod_{i\ge3}L_i\le C_0(6C_0)^{D-2}`$ translates of the same rectangle with $`q|R|=|H|V\le C_0n`$. Some translate meets $`A`$ in an index set $`I`$ with $`|I|\ge n/q\ge |R|/C_0`$. In particular $`n/q\le |R|\le C_0n`$.

Use the lexicographic representatives for the full rectangle and all translates of $`I`$ intersected with its coordinate box. Each position occurs $`|I|`$ times among $`(2L_1-1)(2L_2-1)`$ translates. Translating the two coordinates multiplies all sums by one field scalar. The same entropy argument gives

```math
    |I|\ln K(R)\le (2L_1-1)(2L_2-1)\ln K(A)\le 4|R|\ln K(A).
```

If both sides exceed $`C_0`$, the dense intersection contains two points on a line in each coordinate direction, since $`|I|\ge L_1L_2/C_0\gt\max(L_1,L_2)`$. Both coordinate ratios then have order greater than $`p^{1/3}`$. The sharpness construction below has two growing sides and subexponential support on the full rectangle.

## The finite-group Lehmer criterion

Fix $`0<\varepsilon\le1`$. Lehmer's conjecture is equivalent to the existence of $`\delta>0`$ and a relative-density-one set of primes such that **every** eligible $`A`$ in the theorem has $`K(A)\ge p^\delta`$. In the forward direction the finite-field theorem gives $`|S_n(y)|\ge p^{\delta_0}`$ for some fixed $`\delta_0>0`$, all large primes outside a relative-density-zero set, and every $`y`$ of order greater than $`p^{1/3}`$. The published version uses degrees through $`\lfloor\log_2 p\rfloor`$, hence at most one additional binary site, which changes the count by at most a factor of two. Our extraction gives the assertion after decreasing $`\delta`$ by an absolute factor times $`\varepsilon`$. [Breuillard and Varjú, Theorem 4(c)](https://arxiv.org/pdf/1810.13363#page=3).

Conversely, under failure choose a fixed nontorsion algebraic unit $`\alpha`$ with $`\ln M(\alpha)<\delta\ln(2)/2`$. Native subset sums to width $`n`$ have cardinality at most $`O_\alpha(n^{O_\alpha(1)}M(\alpha)^n)`$, by counting in a conjugate box. On a positive-density set of completely split primes a reduction $`y`$ has order at least $`\sqrt{p/\log_2p}`$. The ratio between distinct sites of its first $`n`$ powers has order at least $`\mathrm{ord}(y)/(n-1)>p^{1/3}`$. Their product set has $`2n-1\le(4-\varepsilon)n`$ elements, and reduction only decreases the number of sums. Hence $`K(A)\lt p^\delta`$ on this positive-density set for all sufficiently large $`p`$. The existence of the uniform positive exponent for consecutive powers remains open. [Native count and order sieve, Lemmas 5 and 6](https://arxiv.org/pdf/1810.13363#page=4).

## Sharpness on a set of primes of density one half

Let $`k=k(n)\to\infty`$ with $`3\le k\le\sqrt n`$, $`m=\lfloor n/k\rfloor`$, and $`r=n-mk`$. In the Gaussian field take $`u=(2+i)/(2-i)`$ and $`v=(3+2i)/(3-2i)`$. The four Gaussian primes in these fractions are pairwise nonassociate, so $`u,v`$ are multiplicatively independent. At each prime $`p\equiv1\pmod4`$, excluding 5 and 13, reduce the sites

```math
        u^a v^b,\qquad 0\le b\lt k,\qquad 0\le a\lt m+\mathbf1_{b\lt r}.
```

There are $`n`$ sites. Clearing denominators by $`(2-i)^m(3-2i)^{k-1}`$ puts every native subset sum in a Gaussian disk of radius $`n5^{m/2}13^{(k-1)/2}`$. Thus $`\ln K(A)=O(m+k+\ln n)=o(n)`$ at every reduction. We verify simultaneously on a density-one subset of the split primes that all distinct element ratios have the required order, all doubled-grid exponent pairs give distinct products, and every translated length-$`n`$ progression meets the set in at most $`m+1`$ points. [Gaussian rectangle construction and its exact subset-sum rate](../2026-12-09/how-few-breaks-in-a-power-list-permit-subexponential-prime-subset-sums.md).

In the dyad $`X=2^n\le p<2X`$ write $`u^a v^b=P/Q`$ with Gaussian integer numerator and denominator, of equal modulus $`5^{|a|/2}13^{|b|/2}`$. For $`(a,b)\ne(0,0)`$ and $`j\ge1`$ the integer norm of $`P^j-Q^j`$ is nonzero and its logarithm is $`O(1+j(|a|+|b|))`$. For any $`|a|,|b|\le n`$ and $`j\le(2X)^{1/3}`$ the product of all these norms has log at most $`O(n^3X^{2/3})`$, after omitting $`(0,0)`$. At most $`O(n^3X^{2/3}/\ln X)=o(X/\ln X)`$ primes in the dyad divide the product. Outside those primes all the indicated nontrivial ratios have order greater than $`p^{1/3}`$. Also discard the prime divisors of the norms for $`j=1`$ and $`0<\max(|a|,|b|)\le2n^2`$. Their product has log $`O(n^6)`$, so this discards a further $`o(X/\ln X)`$ primes. By the prime number theorem in arithmetic progressions, the remaining primes have relative density one among the split primes. All exclusions hold for both reductions, independently of $`k`$.

At those primes distinct exponent pairs on the doubled grid have distinct images. The product count is obtained by adding the row lengths. If $`r=0`$, all $`2k-1`$ product rows have $`2m-1`$ sites. If $`r>0`$, the first $`k+r-1`$ product rows gain at least one extra site and the first $`2r-1`$ gain a second. Therefore

```math
  4n-|AA|=
    \begin{cases}
          2m+2k-1, & r=0,
          \\ 2m+k+r+1, & 1\le r\lt k .
    \end{cases}
```

To bound intersections, consider an arbitrary translate $`z\{1,y,\ldots,y^{n-1}\}`$. Choose a distinct position $`e\in[0,n)`$ for each point it shares with $`A`$. For three shared points, write $`w_i=(a_i,b_i)`$ for their grid coordinates and $`e_i`$ for their chosen positions. Raising their ratios to $`e_2-e_0`$ and $`e_1-e_0`$ gives $`u^a v^b=1`$ in the residue field for the vector

```math
              (a,b)=(e_2-e_0)(w_1-w_0)-(e_1-e_0)(w_2-w_0).
```

Each coordinate has absolute value at most $`2n^2`$, so the second sieve forces $`(a,b)=(0,0)`$ over the integers. Fixing two shared points shows that every shared grid point lies on their ordinary affine line. A nonvertical line meets the grid in at most $`m+1`$ points by projection to the first coordinate, and a vertical line meets at most $`k\le m`$. A row already contains at least $`m`$ points of one translated length-$`n`$ progression. Thus the maximum intersection size is $`\Theta(m)`$, while $`4-|AA|/n=\Theta(m/n)`$. Taking $`k\asymp\sqrt n`$ also realizes the square-root scale. In particular the hypothesis $`|AA|<4n`$ alone allows $`K(A)=p^{o(1)}`$ on this family of primes.

For the ratio $`u`$ of a longest row, the entropy loss also has the stated order. Its native binary sums are distinct at every width. In a difference of two words, the highest differing power has strictly smallest valuation at $`2-i`$. Take $`d=\lfloor\ln p/(2\ln5)\rfloor`$. At width $`d`$ every cleared difference has norm at most $`4d^2 5^{d-1}\lt p`$ for all large $`p`$, so all $`2^d`$ words remain distinct at either reduction. Thus $`\ln |S_n(u)|\gg n`$, whereas $`\ln K(A)=O(m)`$. This attains the factor $`n/m`$ for that row ratio.
