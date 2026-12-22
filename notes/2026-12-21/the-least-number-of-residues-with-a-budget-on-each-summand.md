# The least number of residues with a budget on each summand

## An addition problem

Take an $n$-bit prime $p$ and $`x\in\mathbb F_p^\times`$ of order at least $n$. Choose $r$ residues $`a_1,\ldots,a_r`$, allowing repeats. Make $B$ copies of each one. Can we partition some or all of the copies into $n$ groups whose sums modulo $p$ are respectively

```math
                           1,x,x^2,\ldots,x^{n-1} ?
```

Let $`r_B(p,x)`$ be the fewest residues needed. Equivalently write

```math
             x^j=\sum_{i=1}^r a_i c_{ij},\qquad
            c_{ij}\in\mathbb Z_{\ge0},\qquad \sum_j c_{ij}\le B .
```

The budget is shared across **all** the groups. For example a solution always exists with $r=n$ using every power once. Put $`r_B(n)=\min_{p,x} r_B(p,x)`$ and use natural logarithms.

**Theorem.** Write $h$ for the infimum of positive log Mahler measures of algebraic units. For every integer sequence $B=B(n)\to\infty$ with $\ln B=o(n)$,

```math
                 \boxed{\displaystyle
                   \lim_{n\to\infty}\frac{r_B(n)\ln B}{n}=h.}          \tag{1}
```

The same limit holds if the test allows integer coefficients of either sign and only requires $`\sum_j c_{ij}^2\le B^2`$ per row. In either version, for each fixed tolerance the upper bound is attained within that tolerance on a positive fraction of the primes of every sufficiently large bit length, with order greater than $p^{1/3}$.

In particular, take $B=n$. Uniform exponential growth of the original subset sums is equivalent to the following statement.

**For some absolute $c>0$, at every sufficiently large bit length one needs at least $cn/\ln n$ residues, even with $n$ copies of each.**

This is a lower bound problem for a single table of additions. Counting the possible selections of the groups immediately gives $`|Y|\le (B+1)^r`$ in the nonnegative problem, where $Y$ is the set of ordinary subset sums of the powers. The converse at the level of the uniform bound follows from (1) and the [ordinary growth equivalence](../2026-12-19/the-original-prime-width-at-almost-every-dyadic-scale.md#the-two-finite-experiments).

## A lower bound using just the number of residues

Let $`h_{3r}`$ be the smallest positive log measure of an algebraic unit of degree at most $3r$, with infinity allowed. For **every** table, even in the signed version, if $`r<n`$ and $n\ge4$,

```math
       \boxed{\displaystyle
          \frac{\sum_{i=1}^r\ln\max(1,\|c_i\|_2)}{n-r}
                 \ \ge\ \min\{(\ln 2)/3,h_{3r}\}.}                       \tag{2}
```

Here $`c_i`$ is the entire row of coefficients of $`a_i`$. In particular, $`r\ln B\ge(n-r)\min\{(\ln2)/3,h_{3r}\}`$. One can replace the numerator in (2) by the log Euclidean covolume of the primitive lattice in the rational row space. For $r=n$ the inequality with the factor $n-r$ on the right is automatic.

### Extracting a polynomial

Let $C$ be the table matrix and $`M=\ker_{\mathbb Z} C`$. It has rank at least $n-r$, and

```math
              \ln\det M\le\sum_i\ln\max(1,\|c_i\|_2) .
```

Indeed its covolume equals that of the primitive row lattice, by complementary minors. Choose independent rows and use Hadamard. Every row of $M$ is a relation among the powers modulo $p$. Write $`v=(\ln\det M)/\mathop{\mathrm{rank}}M`$. If $v\ge(\ln2)/3$ we are done. Otherwise we prove that there is a nontorsion unit of degree at most $3r$ and log measure at most $v$ reducing to $x$.

Use the [consecutive width argument](../2026-12-18/sharp-peak-bounds-on-arbitrary-masks-and-the-width-before-saturation.md#before-saturation-in-the-prime-field). We include the details since the threshold here is the average cost of one relation lattice. At each width $w$ minimize

```math
             \ln\det L+v(w-\mathop{\mathrm{rank}}L)
```

over all sublattices of the relation lattice, including the zero lattice. Take the greatest-rank minimizer $`L_w`$. It contains every other minimizer and the included earlier minimizers, padded and shifted. Indeed use the intersection and sum, whose determinants have product at most that of the two original lattices by orthogonal projection. The intersection is a trial in the smaller space and the sum in the larger. The rank terms add exactly, so equality holds in the minimality comparisons.

At width $n$, $M$ ties the zero trial. Thus $`L_n`$ is nonzero, even if the true minimum is lower. To ensure small codimension as well, put $`a=\mathop{\mathrm{rank}} C`$ over $\mathbb Q$ and $R=\ln\det M=(n-a)v$. We have $a\ge1$ and $v>0$. Indeed covolume one would force $M$ to contain a coordinate vector by the sum of squares of its maximal minors, impossible for nonzero powers.
Increase the threshold to

```math
                      U=\max\{v,R/(2a)\} .
```

The new greatest-rank minimizer still contains $`L_n`$, by the same intersection and sum argument with the two thresholds. Its codimension $k$ satisfies

```math
            kU\le R+aU=\max\{nv,3R/2\}<(\ln p)/2,\qquad k\le3a.
```

Indeed $n\ge4$, $\ln p>(n-1)\ln2$ and $`R=(n-a)v<(n-1)(\ln2)/3`$. The trial $M$ padded to widths through $n+k$ costs at most $`R+aU+kU<\ln p`$. Hence the minimizing lattices at $U$ there are saturated in the full integer lattices. Any failure of saturation would cost index $p$ since they are primitive in the relation kernels. In particular their codimensions are positive.

Each nonzero minimizing space uses both ends since a translate toward an unused end would be another minimizer. It and its shift are included at the next width, so the dimension increases at least by one. Thus codimensions are nonincreasing, and there are equal consecutive codimensions at some $w,w+1$ in this range. By the [consecutive-shift lemma](../2026-12-18/a-positive-power-of-the-width-per-degree-in-ordinary-binary-growth.md#a-span-generated-by-consecutive-shifts) the space at $w$ consists of all fitting multiples of a primitive integer polynomial $G$ of degree at most $k$. Saturation gives $G(x)=0\bmod p$.

Choose an irreducible factor $P$ of $G$ vanishing modulo $p$ at $x$. Every row of the **original** minimizer $`L_n`$ at $v$ is divisible by $P$. Gram–Schmidt on a basis in increasing top positions gives log covolume at least $`\mathop{\mathrm{rank}}(L_n)\ln M(P)`$. Each orthogonal residual still has the factor $P$ over the reals, with quotient leading coefficient a nonzero integer by Gauss's lemma, so Jensen and Parseval apply. Comparing to the zero trial gives $`\ln M(P)\le v<\ln 2`$. Therefore $P$ is monic up to sign with unit constant term. If cyclotomic its order would be a multiple of the order of $x$, so its first $n$ powers would be distinct. The [cycle determinant inequality (2)](../2026-12-18/the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#the-full-cycle) would give log covolume per rank greater than $(\ln2)/3$ for $`L_n`$, impossible. This proves (2).

To see $`h<(\ln2)/3`$ directly, the polynomial $z^5+z^4-5z^3-5z^2+4z+3$ changes sign successively at $-2,-3/2,-1,0,1$, and has its fifth root between $2$ and $203/100$. Substitute $z=T+1/T$ and multiply by $T^5$. The resulting monic unit polynomial has exactly one root outside the unit circle, between $1$ and $6/5$. Its log measure is less than $(\ln2)/3$. Consequently (2) gives the lower bound in (1) since $r\ln B\ge(n-r)h$.

## Constructing the list with nonnegative coefficients

Fix a nontorsion unit $\beta$ of degree $d$ and log measure $H$. At every sufficiently large bit length $n$, a positive fraction of the primes have a reduction $x$ of order greater than $p^{1/3}$. Indeed the [prime ideal argument for a reducing root](linear-binary-averages-at-a-degree-record.md#determinants-and-reductions-at-this-width) simplifies for a fixed field. Its degree-one prime ideal count over the dyad is asymptotic to the rational prime count, and at most $d$ ideals lie over any prime. Primes of reduction of order at most $2^{n/3}$ divide one of the nonzero norms of $\beta^i-1$ through that index. Their number is $`O_\beta(2^{2n/3})`$ by the log norm bound $d\ln2+iH$.

For an integer block length $w$ we first express $1,\ldots,\beta^{w-1}$ in $d$ directions with integral coordinates of absolute value at most

```math
                             C_\beta e^{wH/d},                         \tag{3}
```

allowing a common denominator bounded in terms of $\beta$. Use the real embedding space of $\mathbb Z[\beta]$, with two real coordinates for one embedding from each complex pair. Multiply each coordinate by
$`e^{wH/d}\max(1,|\sigma\beta|)^{-w}`$. The determinant of the change is one. Every nonzero lattice vector in these coordinates has Euclidean length at least one by taking the absolute norm. The covolume is fixed.

Such a lattice has $d$ independent vectors of lengths $`O_\beta(1)`$. For instance some translate of a radius-$`R`$ ball contains at least its volume divided by the covolume in lattice points by averaging. If they lay in a proper affine subspace, packing balls of radius $1/2$ there would bound this by $(1+2R)^{d-1}$, impossible for large fixed $R$. Use differences. Their determinant is bounded above and bounded below by the original covolume, so their inverse matrix is bounded and their lattice index is bounded. All the scaled powers have length at most $\sqrt d e^{wH/d}$. Express them in this basis and multiply by its lattice index to prove (3). The index is invertible at all sufficiently large primes, so absorb the denominator into the chosen residues.

Set $b=\ln B$ and choose

```math
       w=\min\{n,\lceil b^2\rceil\},\qquad Q=\lfloor B/w\rfloor .
```

Then $\ln Q=b-o(b)$ and $w/b\to\infty$. Split the $n$ powers into consecutive blocks of length at most $w$. At length $l$ use (3) with that length, multiplying the directions by the starting power of $x$. Add an integer offset $`\lceil C_\beta e^{lH/d}\rceil`$ to every coefficient to make it nonnegative. Correct the sum by one additional residue used once per position in the block. Expand each nonnegative coordinate in base $Q$. One residue for each direction and digit place suffices, multiplying the direction by that power of $Q$. Its total number of uses is at most $w(Q-1)\le B$. The correction uses at most $w$ copies.

Thus the number of residues in this block is at most $`lH/\ln Q+O_\beta(1)`$. In total

```math
             r_B(p,x)\le \frac{n H}{\ln Q}+O_\beta(1+n/w).
```

Multiply by $b/n$ and then let $H$ approach $h$ to finish (1).

## What is still needed

At $B=n$ even a bound on a positive fraction of input sizes would be useful. More precisely, a fixed positive lower bound on $`r_n(n)\ln n/n`$ at arbitrarily large $n$ would already imply uniform growth by (1). It suffices to require the lower bound for multipliers of order greater than $p^{1/3}$ at all but a vanishing fraction of the primes at those lengths. The factor $`h_{3r}`$ in (2) can still tend to zero in the argument.
