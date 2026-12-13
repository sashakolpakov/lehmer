# How many positions beyond the algebraic degree pass the weighted test

For a nontorsion algebraic unit $x$ of degree $d$, let $D_a(x)$ be the largest number of its first $a$ powers with distinct binary subset sums. Let $B_a(x)$ be the largest number for which the nonempty subsets at each sum have total weight at most one, a subset of size $j$ contributing $2^{-j}$. At **nine times the degree** write $K=B_{9d}(x)-d$. Then

```math
                 d\le 8K^2+6K .
```

If $x$ has a real conjugate, the same inequality holds already at width $6d$. For distinct binary sums there is an unconditional bound

```math
              D_{25d}(x)\ge d+\tfrac12\log_3(2d+1).
```

The bounds apply to the original powers of an eligible multiplier modulo a prime whenever its binary collision partition at the stated width agrees with that of $x$. In particular they apply inside a lifted prefix on the double-logarithmic schedule. Two consecutive blocks of $d$ positions can have dissociated rank exactly $d$ even when $d$ is arbitrarily large. [All-width signed transfer](a-sparse-signed-span-for-every-power-when-the-weighted-rank-is-small.md#transfer-at-every-prime-for-the-prescribed-short-prefix) · [Two-block examples](when-two-consecutive-power-bases-have-no-extra-dissociated-position.md)

## Comparing two polynomial bases modulo a prime

Suppose $q$ is an odd prime and $x,x^q$ have the same degree $d$. Their monic minimal polynomials are distinct since their positive absolute logarithmic heights differ. Their coefficients agree modulo $q$: the elementary symmetric functions of the $`q`$th powers of the conjugates reduce to the $`q`$th powers of the original symmetric functions, which are rational integers.

Use the first $d$ powers as an ordered rational basis at each of the two units. For $1\le g\le d$ form integer $d$-by-$`g`$ matrices $V_1,V_2$ of the next $g$ powers in these bases, by taking polynomial remainders. They agree modulo $q$. Their difference has rational column rank exactly $g$. Otherwise the same nonzero rational linear combination of the last $g$ powers would have the same remainder at both units. Subtract this common remainder to obtain a nonzero polynomial of degree less than $d+g\le2d$ divisible by both degree-$`d`$ irreducibles.

Suppose both weighted optima at length $d+g$ are at most $d+k$, with $k<g$. At each unit one can add at most $k$ tail positions to the basis so that every tail position is a signed sum of retained positions using at most $2k+1$ entries. To see this, start with the basis and add positions greedily while there is no nonzero signed relation supported on at most $2k+2$ sites. At size $d+k+1$, the entire selection must fail. In a failing fiber at most $2^{k+1}$ words occur because the choices off the basis determine the rest. At least two nonempty words have size at most $k+1$: otherwise one contributes at most $1/2$ and the rest together contribute less than $1/2$. Their difference gives the excluded short relation. The selection therefore stops earlier. A remaining site gives a short relation when added, which expresses it as asserted. A retained tail site represents itself. This proof allows the initial basis to be prescribed. [Sparse signed span](a-sparse-signed-span-for-every-power-when-the-weighted-rank-is-small.md)

At either unit write $V_i=C_i+A_i S_i$, where $A_i$ contains the at most $k$ retained tail columns and each column of $(C_i,S_i)$ consists of the signed coefficients in a chosen expression. Put $U=C_1-C_2$. Then

```math
 \mathop{\mathrm{rank}}_{\mathbb Q}U\ge g-2k,\qquad
 \mathop{\mathrm{rank}}_{\mathbb F_q}U\le2k .
```

Each column of $U$ has support at most $4k+2$; its entries have absolute value at most two. At an odd prime, reduction therefore preserves exactly which entries are nonzero. Choose basis columns of $U$ modulo $q$. Their supports cover all the nonzero rows, since every reduced column is a linear combination of them. This bounds the rational rank by $2k(4k+2)$. We obtain

```math
                              g\le8k^2+6k .                               \tag{1}
```

It holds also when $k\ge g$. In particular, the excess on at least one of two lists of length $2d$ grows at least on the order of $\sqrt d$, even with $q=3$ fixed.

For the unweighted ranks use a maximal dissociated extension of each initial basis and its signed expressions. The matrices have the same form with entries $0,1,-1$ in $C_i,S_i$, and again at most $k$ retained tail columns if both optima are at most $d+k$. For position $j$ record the pair $s_j$ of its two exceptional coefficient columns in $S_1,S_2$, padding to $2k$ entries. If $s_j=0$ or $s_j=\pm s_l$ for distinct positions, the same combination of columns of $V_1-V_2$ equals a column or a signed sum of two columns of $U$. It vanishes modulo $q$ and has entries of absolute value at most four. For $q\ge5$ this contradicts rational column independence. Thus

```math
                             2g+1\le3^{2k}.                              \tag{2}
```

For $q=3$ the zero-signature argument alone works when $k=0$: one column of $U$ has entries of absolute value at most two. Hence if $g\ge1$ at least one of the two dissociated ranks exceeds $d$. More generally, for any integer $b\ge1$ with $4b<q$, all sums of at most $b$ signature columns, allowing repetitions and including zero, are distinct. The difference between two such choices costs at most $2b$ in total coefficient magnitude, so the corresponding column combination of $U$ has entries of absolute value at most $4b$. Therefore $\binom{g+b}{b}\le(2b+1)^{2k}$. The signatures give finite obstructions to two simultaneous rank failures at the same degree.

## Comparing all residue classes at once

Write $K_i=\mathbb Q(x^{q^i})$ and stop at the first $t$ with $K_t=K_{t+1}$. Put $h=[K_t:\mathbb Q]$, $E=d/h$, and $m=q^t$. At each strict step the degree drop $e=[K_i:K_{i+1}]$ is at most $q$. For a partial drop $1<e<q$, let $z=x^{q^i}$ and $v=N_{K_i/K_{i+1}}(z)$. Then $v^q=(z^q)^e$. Bézout gives $w\in K_{i+1}$ with $w^q=z^q$, so $K_i=K_{i+1}(z/w)$ contains a primitive $`q`$th root of unity and $K_{i+1}$ does not. There can be only one such step in a nested sequence.

It follows that $m/E\le q/2$, or $m/E=1$ in the absence of a partial drop. If $x$ has a real embedding, that embedding excludes the primitive root of unity, so there is no partial drop.

Now $y=x^m$ and $y^q$ have the same degree $h$. Make two lists, each with positions indexed by $0\le r<E$ and $0\le j<2h$. Their entries are respectively
```math
                      x^{r+mj},\qquad x^{r+qmj}.
```
All positions in each list are distinct since $E\le m$. Both lists fit inside the original width $2q(m/E)d\le q^2d$, as the largest required index plus one is at most $E+qm(2h-1)\le2qmh$. In each list use **all** positions with $j<h$ as one rational basis. There are $d=Eh$ of them, since $1,x,\ldots,x^{E-1}$ form a basis over $K_t$, and the first $h$ powers of either $y$ or $y^q$ form a basis of $K_t$.

In the respective bases, the matrices of the remaining $d$ columns are block diagonal, with $E$ copies of the two $h$-dimensional polynomial remainder matrices. Consequently they agree modulo $q$ and their difference has rank $Eh=d$. The proof of (1) used only these two properties and the common indexing of the bases. Apply it directly to the two whole lists with $g=d$. This compares each list under the original nonempty cap, including all zero sums across its classes. Taking $q=3$ proves the weighted result at width $9d$, or $6d$ when there is no partial drop. In particular the surplus is at least $(\sqrt{8d+9}-3)/8$.

For $q=5$ the same comparison gives (2) at width $25d$. One can also apply (2) to $y,y^q$ first and repeat the better dissociated selection in all $E$ independent classes. This yields the stronger surplus $E\log_3(2h+1)/2$, which is at least $\log_3(2d+1)/2$. For a real conjugate these lists fit at width $10d$.


For a prime-step failing pair with exponent $q_0$ as in the star construction, these estimates apply to the center at the shorter width $\lfloor a/q_0\rfloor$. For example, for $0<\delta<1/25$, every center of degree $d$ in a failing pair satisfies $q_0(d+\tfrac12\log_3(2d+1))<\delta a$ at all sufficiently large primes. Indeed $q_0d<\delta a$ implies $25d\le\lfloor a/q_0\rfloor$, and the independent classes at the leaf transfer the distinct-sum gain $q_0$ times. The estimate constrains the degree of each center. A bound on the number of centers at the same order is still needed. [Counting the centers](prime-power-steps-split-the-failing-multipliers-into-stars.md)
