# Fixing the support or the ordered signs of a prime-period word

Let $`P`$ be the minimal polynomial of a nontorsion algebraic unit $`\alpha`$, with degree $`d`$ and $`H=\log M(P)`$. Write $`G=\mathbb Z[\zeta_p]/P(\zeta_p)`$, $`g_j=\zeta_p^j\bmod P(\zeta_p)`$ and $`t=\lfloor p/4\rfloor`$. Choose a support of size $`2t`$ in $`[0,p)`$ and assign signs to its sites in increasing order. The signed sum lies in $`G`$. We give two conditional bounds for this sum. They hold uniformly over the target in $`G`$.

We use the good primes $`p\asymp d\log^{10}(3d)`$ for the single binary layer. With $`R_p=|G|`$ put

```math
 n=\min\left(p,\left\lfloor\frac{\log R_p-d\log(2p)}H\right\rfloor\right).
```

At these primes $`n/p=1-o(H^2)`$, $`d\log p=o(pH^3)`$, and $`\log R_p/p=H+o(H^3)`$ along any sequence with $`H\to0`$. Two words supported in $`[0,n)`$ with coefficients in $`\{-1,0,1\}`$ agree in $`G`$ exactly when they agree at $`\alpha`$. Their difference has coefficient sum in absolute value at most $`2p`$. Any nonzero evaluation divisible by $`\Phi_p(\alpha)`$ has absolute norm at least $`R_p`$, whereas the norm bound from all embeddings is $`(2p)^d e^{(n-1)H}<R_p`$. [Prime window and lifting argument](counting-integer-cube-pairs-in-a-prime-period-ideal.md#passing-to-the-finite-prime-period-quotient).

## Fixing the support for a noncrossing matching

For this section $`\alpha=e^H>1`$ is the expanding real conjugate of a Salem number. Fix a support $`S`$ of $`2t`$ sites. Take a uniform noncrossing matching of $`S`$, and give the left end of each arc positive sign and its right end negative sign. Write $`A(S)`$ for the largest probability of a target in $`G`$ under this law. Let $`q=\lceil\log(2)/H\rceil`$. In $`S\cap[0,n)`$ choose its first available site and then always its first site at distance at least $`q`$ from the last chosen one. If $`m(S)`$ sites are chosen, then

```math
              \frac1{R_p}\le A(S)\le \frac{4^t}{\mathrm{Cat}_t}\,2^{-m(S)} .
\tag{1}
```

The lower bound is pigeonhole. Each chosen real power is at least twice the preceding one, hence exceeds the sum of all its predecessors. Consequently all signed sums on the chosen sites are distinct at $`\alpha`$ and lift to distinct residues. Even after fixing every other sign, at most one assignment on these sites can hit the target. Independent fair signs hit it with probability at most $`2^{-m(S)}`$. Conditioning the signs to make a Dyck word costs $`4^t/\mathrm{Cat}_t=O(t^{3/2})`$ and gives exactly the matching law. [Matching interpretation](one-balanced-subset-sum-count-for-the-cube-collision.md#a-noncrossing-matching-on-the-full-cycle).

Each chosen site accounts for at most $`q`$ members of the prefix support, giving $`m(S)\ge(2t-p+n)/q`$. The worst support therefore has the following sharp first-order rate:

```math
                 -\log\max_{|S|=2t} A(S)=2tH+O(pH^2+d\log p).
\tag{2}
```

For the reverse inequality take $`S_0=[0,2t)`$. In every embedding $`\sigma`$, each integral sum has absolute value at most $`2t\max(1,|\sigma(\alpha)|)^{2t-1}`$. Divide each real coordinate and each real or imaginary coordinate at a complex place into intervals of length $`1/4`$. Two distinct algebraic integers cannot occupy the same box, since the absolute norm of their difference would be less than one. Thus there are at most $`(Cp)^d e^{(2t-1)H}`$ distinct evaluations, hence at most this many residues. This proves (2). On this same support the probability of **zero** is exactly zero for $`2t\le n`$, since each arc evaluates to $`\alpha^i-\alpha^j<0`$ and the prefix lifts.

For a uniform support $`S`$, except for a fraction $`\exp(-c pH)`$ with absolute $`c>0`$,

```math
                 pH-O(pH^2)\le-\log A(S)\le \log R_p .
\tag{3}
```

Indeed generate occupied sites by independent fair coins on the nonnegative integers. Stop counting at $`n`$ and condition the first $`p`$ sites to have exactly $`2t`$ occupied. This conditioning costs $`O(\sqrt p)`$. Before conditioning, the number of sites scanned through the $`M`$th chosen site is

```math
                  (M-1)(q-1)+\sum_{i=1}^M G_i ,
```

where the $`G_i`$ are independent geometric variables of mean two on the positive integers. For $`M=\lfloor n/(q+3)\rfloor`$ the sum exceeds $`4M`$ with probability at most $`(3(2/3)^4)^M`$, by using $`\mathbb E(3/2)^{G_i}=3`$. Thus, with error $`\exp(-c pH)`$ after conditioning, $`m(S)\ge M`$. Here $`pH\gg\log p`$. Substitution in (1) gives (3).

## Fixing every ordered sign in arbitrary signature

Now choose in advance **any** ordered word $`\sigma_1,\ldots,\sigma_{2t}\in\{-1,1\}`$ and draw only the support, uniformly among all $`2t`$-subsets. Let $`\beta=\alpha^2`$, $`H_2=\log M(\beta)`$. No restriction on the signature or the number of expanding roots is needed. Uniformly over the word and its target, the resulting probability is at most

```math
         O(\sqrt p)\exp\left[-\frac38\left\lfloor\frac n2\right\rfloor
                                      (H_2-O(H_2^3))\right].
\tag{4}
```

In particular the rate per site is at least $`3H/16-O(H^3)-O(\log p/p)`$, improving to $`3H/8-O(H^3)-O(\log p/p)`$ when $`\mathbb Q(\alpha^2)=\mathbb Q(\alpha)`$. Indeed $`H_2=2H/[\mathbb Q(\alpha):\mathbb Q(\alpha^2)]`$ by the height identity, and the index is at most two.

As before use fair coins for the support before conditioning on its size. Extend the sign word arbitrarily beyond its last letter to accommodate larger support sizes before conditioning. In the prefix, group consecutive sites into $`N=\lfloor n/2\rfloor`$ pairs, starting with sites $`0,1`$. Expose their occupation counts and all remaining occupations. Each singleton pair supplies an independent fair choice between its two sites. The rank of that letter in the word is fixed by the exposed counts. Its sign can reverse the direction of its binary choice, which only changes the translate of the symmetric two-point law.

All resulting coincidences can be tested in the ordinary number field because their differences are confined to the prefix. There the switch between sites $`2j`$ and $`2j+1`$ adds a signed copy of $`(1-\alpha)\beta^j`$. Multiplication by $`1-\alpha\ne0`$ is injective. Let $`I`$ index the singleton pairs and integrate over the compact character torus dual to $`\mathbb Z[\beta]`$, with normalized Haar measure. Writing $`e^{i\theta_j}=\chi(\beta^j)`$, ordinary Fourier inversion bounds every conditional target probability by $`\int\prod_{j\in I}|\cos(\theta_j/2)|`$. Before conditioning on total size, the singleton indicators are independent fair bits. Averaging the bound and paying the size-conditioning cost leaves

```math
             O(\sqrt p)\int\prod_{j=0}^{N-1}
                        \frac{1+|\cos(\theta_j/2)|}{2}.
```

For $`0\le x\le1`$, $`((1+x)/2)^{8/3}\le(1+2x^2)/3`$. The logarithm of the left-to-right ratio has nonnegative derivative $`4(x-1)(x-2)/(3(1+x)(1+2x^2))`$ and vanishes at one. Set $`x=|\cos(\theta_j/2)|`$ and use Jensen's inequality with exponent $`8/3`$. The integral is at most the $`3/8`$ power of the zero-atom probability for independent digits with characteristic function $`(2+\cos\theta)/3`$ on the powers of $`\beta`$. This digit takes $`0,1,-1`$ with probabilities $`2/3,1/6,1/6`$. Its variance-normalized moments through degree five agree with the Gaussian moments and its sixth moment is strictly smaller. The [biased-difference companion estimate](biased-binary-differences-and-the-largest-polynomial-residue-class.md#the-biased-difference-and-the-gaussian-comparison) bounds its zero atom by $`\exp[-N(H_2-O(H_2^3))]`$. This proves (4).

## Recovering the contribution of several conjugates

Choose any nonempty conjugation-invariant set of $`s`$ conjugates strictly inside the unit circle, and let $`h`$ be the sum of $`-\log|\gamma|`$ over this set. One can instead use conjugates strictly outside the circle and sum $`\log|\gamma|`$. For every fixed ordered sign word, the largest target probability $`B`$ satisfies, for fixed $`s`$ and small $`h`$,

```math
       -\log B\ge n h-O_s(nh e^{-c_s/h})-O(\log p+1).
\tag{5}
```

In particular the rate is $`H+o(H)`$ if a bounded number of conjugates on one side of the unit circle carry $`(1-o(1))H`$ of its logarithmic mass. The upper bound on the rate is $`\log R_p/p`$ by pigeonhole.

Choose a prime $`\ell`$ among the first $`1+\binom{s}{2}`$ primes for which the $`\ell`$th powers of the selected conjugates are distinct. Each forbidden prime is the exact multiplicative order of the ratio of a distinct pair, and a given pair forbids at most one prime. Use only the adjacent pairs $`(\ell j,\ell j+1)`$ in the safe prefix, revealing all other occupations. Singleton positions remain independent choices after the counts are exposed. The preceding Fourier argument now uses $`N=\lfloor(n-2)/\ell\rfloor+1`$ consecutive powers of $`\alpha^\ell`$ in the exact field. For the outside-circle version multiply their sums by $`\alpha^{-\ell(N-1)}`$ and reverse the sequence of powers. This gives powers of $`\alpha^{-\ell}`$ without changing any coincidence. The common factor $`1-\alpha`$ cancels before comparison.

The [block comparison for general Fourier multipliers](a-single-binary-layer-at-exponential-accuracy-in-prime-period-quotients.md#every-prescribed-ordered-sign-sequence) uses a real cyclic matrix with the chosen stable eigenvalues and a cyclic vector. Here these eigenvalues are the selected powered conjugates or their inverses. The log inverse determinant is $`\ell h`$. Every exact polynomial relation in $`\alpha^{\pm\ell}`$ annihilates this matrix. Our Fourier factor is $`(1+|\cos(\theta/2)|)/2=\cos^2(\theta/4)\le e^{-\theta^2/16}`$ for $`|\theta|\le\pi`$. The block comparison bounds the integral on complete blocks by the zero probability of an integral Gaussian comparison word in the exact field. Under projection to the chosen stable space this probability is at most $`\exp[-N\ell h+O_s(N\ell h\exp(-c_s/(\ell h)))+O(1)]`$. The additive constant pays for discarding a last incomplete block of length at most $`1/(\ell h)`$. Since $`\ell`$ is bounded in terms of $`s`$, restoring the conditioning factor proves (5).

The [quantitative block-selection bounds](a-single-binary-layer-at-exponential-accuracy-in-prime-period-quotients.md#selecting-bases-without-a-separation-assumption-on-the-roots) give the same leading constant when $`s=o(\log(1/H))`$ and $`h=(1-o(1))H`$. Indeed $`\ell=O(s^2\log(2s))`$ for $`s\ge2`$, $`\log(1/(\ell h))\sim\log(1/H)`$, and the loss per selected power in blocks of length $`\lfloor1/(\ell h)\rfloor`$ is $`\ell h\exp(-H^{-1+o(1)})`$.

## Independent channels in a radical extension

Suppose $`P(X)=Q(X^D)`$ is irreducible, with arbitrary $`D\ge1`$. Then $`\beta=\alpha^D`$ has minimal polynomial $`Q`$, $`\log M(Q)=H`$, and the $`D`$ elements $`\alpha^c`$ for $`0\le c<D`$ are linearly independent over $`\mathbb Q(\beta)`$. Formula (5) still holds with $`s,h`$ taken from **$`Q`$** and an extra additive error $`O(D)`$. In particular it gives the full leading rate for radical extensions of unbounded degree of a Salem input.

Choose the collision-free prime $`r\ge3`$ for the selected conjugates of $`\beta`$, using the first $`1+\binom{s}{2}`$ odd primes. Within each full period of $`rD`$ sites use the $`D`$ adjacent pairs starting at $`a_c=c+D(c\bmod2)`$. The even residues start in the first $`D`$ sites and the odd ones in the next $`D`$. Within either group consecutive starts differ by two, across the groups they differ by at least two, and all pairs end before the next period. After cancelling $`1-\alpha`$, a switch in period $`j`$ on pair $`c`$ adds a signed copy of

```math
                     \alpha^c\beta^{c\bmod2}(\beta^r)^j .
```

For fixed occupations outside the switches, two assignments give the same field sum exactly when their sums agree separately in each of the $`D`$ coordinates. Hence their conditional maximum atom is the product of the coordinate maximum atoms. Bound each by its Fourier integral as above. Averaging the product over independent singleton indicators preserves this factorization before the one global support-size conditioning. Each coordinate has $`\lfloor n/(rD)\rfloor`$ factors and projected log inverse determinant $`rh`$. The losses from discarding the final short period are $`O(Drh)`$, and rounding to whole comparison blocks costs $`O(D)`$ in the exponent. This proves the assertion uniformly in $`D`$ for fixed $`s`$. In the slowly growing range after (5), $`rh=o(1)`$, and $`D\le d=o(pH^3)`$ pays the additional error as well.

If $`Q`$ is Salem, the sharp fixed-support conclusions (2) and (3) hold without a $`D`$-dependent error. Choose the positive root $`\alpha`$ with $`\beta=e^H`$. List the $`n`$ prefix sites by residue $`c`$ modulo $`D`$, increasing within each residue. Run the same spacing-$`q`$ selection on this reordered list. In each residue the selected powers of $`\beta`$ have successive ratios at least two. Their signed sums are distinct, and independence over $`\mathbb Q(\beta)`$ makes the choices jointly distinct. Both the deterministic packing bound and the random geometric waiting-time calculation therefore apply on this list. The sign conditioning that gives the Dyck word still uses the original physical order. The clustered support still has zero probability at the zero target since the original real powers of $`\alpha>1`$ are strictly increasing.

All estimates track a rate tending to zero with $`H`$. Equations (2) and (3) concern the largest conditional target. An exponential bound at zero with a constant independent of $`H`$ remains open.
