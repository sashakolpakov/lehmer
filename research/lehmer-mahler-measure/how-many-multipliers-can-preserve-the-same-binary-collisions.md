# How many multipliers can preserve the same binary collisions?

Write $`S_n(x)`$ for the distinct subset sums of $`1,x,\ldots,x^{n-1}`$ in $`\mathbb F_p`$. Say that $`y`$ preserves the collisions at $`x`$ if every pair of binary words equal at $`x`$ is also equal at $`y`$. Equivalently, $`y`$ is a common root modulo $`p`$ of every polynomial with coefficients in $`\{-1,0,1\}`$ of degree below $`n`$ that vanishes at $`x`$. This condition includes $`y=x`$. Call a multiplier eligible if its multiplicative order is at least $`(\log_2p)^2`$.

**Lehmer's conjecture is equivalent to a constant bound on how many eligible multipliers can preserve all the binary collisions of any one eligible multiplier.** Precisely, there must exist fixed $`C,B>0`$ such that at width $`n=\lceil C\log p\rceil`$ at most $`B`$ eligible multipliers preserve the collisions at each eligible $`x`$, on a density-one set of primes. Requiring this at every sufficiently large prime gives the same criterion. All the words in the test use each power at most once.

There is also an all-prime test allowing a growing number of exceptions: a uniform $`o(\log p/\log\log p)`$ bound at one fixed logarithmic width would suffice. Elementary linear algebra gives a bound of order $`\log p`$ at that width. The fixed-constant and growing bounds have different prime quantifiers.

## Joint binary support in a product of prime cycles

Fix $`k`$ distinct eligible marks $`x_1,\ldots,x_k`$ and write $`S_n(U)`$ for the joint binary support, the set of tuples of evaluations of a **single** binary word. If every mark preserves the collisions at $`x_1`$, then $`|S_n(U)|=|S_n(x_1)|\le p`$. Under a positive Mahler gap we show that for some fixed $`k`$ and $`C`$ every such joint support exceeds $`p`$.

Write $`h`$ for the infimum of log Mahler measure over nontorsion units, assume $`h>0`$, choose $`A>1/h`$, and set $`n=\lceil Ak\log p\rceil`$. The simultaneous signed diameter of $`\mathbb F_p^k`$ for the columns $`(x_i^j)_{1\le i\le k}`$, $`0\le j<n`$, is at most $`K_A n`$ with $`K_A`$ independent of $`k`$. The prime threshold may depend on the fixed $`k`$.

For the proof take the evaluation lattice $`L_t`$ of all degree-below-$`t`$ integer polynomials vanishing at the $`k`$ marks. Its determinant is $`p^{\min(k,t)}`$ by Vandermonde. Use the Euclidean stable filtration with cutoff $`w=1+4/A`$. Pad by inclusion and multiplication by $`T`$, both isometries. If the low part fills a prefix $`t`$, this prefix has $`t\ge k`$ since $`L_t=p\mathbb Z^t`$ for $`t\le k`$ and $`p>e^w`$. Its covering radius in coefficient one-norm is at most $`(2\sqrt{\mathrm e}/\pi)e^w t`$. Evaluation is surjective from that prefix. This proves the diameter claim once a full low part is found. [Filtration and covering theorem](the-mahler-threshold-for-logarithmic-diameter-in-a-prime-cycle.md#a-finite-inverse-for-the-diameter)

Otherwise the positive codimensions $`q_t`$ of the low spaces are at most $`b=\lfloor k\log p/w\rfloor<n/4`$. All filtration slopes are nonnegative since every integral exterior vector has norm at least one. At $`t>b`$ the low space is nonzero; its span with its shift has dimension at least one larger, so the codimensions are nonincreasing. At the last consecutive equal pair $`t,t+1`$ the common codimension $`q`$ satisfies $`t\ge n-q`$. As in the scalar proof, the low space at $`t`$ is $`P\mathbb Q[T]_{<l}`$ for a primitive integral $`P`$ with $`\deg P\le q`$ and $`l=t-q\ge n-2q`$. Its saturated integral lattice is $`P\mathbb Z[T]_{<l}`$ and has determinant at least $`M(P)^l`$ by the outer-factor bound. Here $`t,l\ge k`$ at sufficiently large primes. [Last equal pair and determinant](the-mahler-threshold-for-logarithmic-diameter-in-a-prime-cycle.md#the-determinant-at-the-last-equal-pair)

Let $`s`$ be the number of marks where $`P(x_i)\ne0`$. On the saturated lattice evaluation has image of order exactly $`p^s`$ by Vandermonde on the $`l`$ powers in the cofactor. Its intersection with $`L_t`$ has this index. All $`q`$ slopes above the low space exceed $`w`$, whence

```math
      (k-s)\log p>(n-2q)\log M(P)+wq.
```

In particular $`s<k`$ and $`\log M(P)<k\log p/n`$ since $`w>2k\log p/n`$. Choose an irreducible marked factor. It is noncyclotomic: for fixed $`k`$ the totient of each eligible order exceeds $`n`$ at large primes. It is distinct from $`T`$ and has log measure below $`1/A<h<\log2`$. The extreme coefficients then make it a unit polynomial, contradicting the definition of $`h`$. This proves the diameter bound with $`K_A=(2\sqrt{\mathrm e}/\pi)e^w`$.

To pass to genuine binary words, choose a uniform fixed integer $`b_0`$ and write each coefficient of a diameter representative as $`2^{b_0}v_j+r_j`$, where $`-2^{b_0-1}\le r_j<2^{b_0-1}`$. Then $`\sum_j|v_j|\le 2^{1-b_0}K_A n`$. Translating every remainder digit by $`2^{b_0-1}`$ expresses its word as a sum of $`b_0`$ binary words scaled by powers of two, with the same fixed translation for every tuple. If $`F(u)=\inf_{0<z<1}\{\log((1+z)/(1-z))-u\log z\}`$, counting the quotient vectors gives

```math
        p^k\le |S_n(U)|^{b_0}\exp\!\big(n F(2^{1-b_0}K_A)\big).
```

As $`F(u)\to0`$ with $`u\downarrow0`$, one may choose $`b_0`$ so that $`A F(2^{1-b_0}K_A)<1/4`$, independently of $`k`$. Fix $`k=2b_0+1`$. The last inequality gives $`|S_n(U)|>p`$ for every sufficiently large prime. In particular no eligible $`x`$ has as many as $`k`$ eligible multipliers preserving all its collisions.

## Why small units produce arbitrarily large classes

Suppose a nontorsion unit $`\alpha`$ has $`C\log M(\alpha)<1`$. For any positive integer $`j`$ take $`\beta_j^j=\alpha`$. Its absolute logarithmic height is $`h_{\mathrm{abs}}(\alpha)/j`$ and its degree is at most $`j\deg\alpha`$, so $`M(\beta_j)\le M(\alpha)`$. Its degree tends to infinity by Northcott finiteness. Choose one fixed $`\beta_j`$ of degree at least the proposed class size. On a positive density of primes its minimal polynomial splits and all its roots are eligible, by the usual sieve of norms of powers minus one.

At those roots any collision of two width-$`n`$ binary words lifts to a relation in $`\mathbb Z[\beta_j]`$. Indeed, if their difference $`G`$ had nonzero value, its integral norm would be divisible by $`p`$ and at most $`n^{\deg\beta_j}M(\beta_j)^{n-1}<p`$ for sufficiently large $`p`$. Therefore all the reduced roots have exactly the same collision partition. This proves that bounded sharing at a specified $`C`$ requires $`Ch\ge1`$, and proves the converse of the opening equivalence.

There are also genuinely growing classes if a fixed subcritical unit exists. By replacing it by a fixed iterated square root without increasing its Mahler measure one may assume $`P(T^{2^j})`$ is irreducible for every $`j`$ for its minimal polynomial $`P`$. In a compatible tower, relative norms to the original fixed field have heights bounded below by Northcott. Thus the degrees at depth $`j`$ grow at least proportionally to $`2^j`$, allowing only finitely many steps of degree one; starting beyond these steps gives the assertion. On each large dyadic interval $`(X,2X]`$ the power-preimage splitting estimate supplies a power of two $`b\asymp_{P,C} \log X/\log\log X`$ and $`\gg_P X/(b^2\log X)`$ primes where some eligible reduced root of $`P`$ has all $`b`$ preimages in $`\mathbb F_p`$. The prefactor in $`b`$ can be chosen sufficiently small, also depending on $`C`$. For any such preimage, a ternary word vanishing there has native norm either zero or at least $`p`$. Since this norm is bounded by $`n^{b\deg P}M(P)^{n-1}<p`$ after shrinking the prefactor, every collision is divisibility by the same irreducible $`P(T^b)`$. These $`b`$ eligible multipliers have identical partitions. The result proves the stated all-prime sufficient condition and gives no positive-density claim at this growing class size. [Dyadic Kummer splitting estimate](first-bit-matchings-at-several-multipliers-in-every-prime-field.md#many-split-preimages-in-each-large-dyad)

## When an ordinary sumset already singles out the multiplier

For distinct nonzero $`x,y`$, suppose every width-$`n`$ collision at $`x`$ persists at $`y`$, with $`n\ge2`$. The joint sumset in $`\mathbb F_p^2`$ contains $`0,(1,1),(x,y)`$ and has size at most $`p`$. Its translation stabilizer is trivial. A nonzero period would force the set to contain a full line through zero and hence equal that line, which cannot contain both displayed vectors. Partition the $`n`$ consecutive positions into blocks of lengths $`m_1,\ldots,m_r`$. The joint sumset is the sum of their coordinatewise rescaled joint supports. Each summand has size at least $`|S_{m_j}(x)|`$, and the stabilizer of each partial sum is contained in the final stabilizer. Iterating Kneser's addition theorem gives

```math
                  \sum_{j=1}^r (|S_{m_j}(x)|-1)\le p-1.
```

In particular, $`|S_m(x)|>(p+1)/2`$ forces $`x`$ to be the only nonzero multiplier preserving all its collisions at width $`2m`$. This certificate applies at a single prime and requires only the scalar support size. [Kneser's addition theorem](https://arxiv.org/abs/1303.3539)

For example, take $`p=61`$. Both $`17`$ and $`43`$ have order $`60`$ and satisfy $`T^2+T=1`$. At width six the $`64`$ binary words take $`33`$ distinct values at each root, with identical collision partitions. The seventh position distinguishes the two roots. The subsets $`\{0,1,4,6\}`$ and $`\{5\}`$ give equal sums at $`17`$ and different sums at $`43`$. [Exact finite verifier](verify_common_roots_of_binary_collisions.py)

## An unconditional combinatorial bound

Suppose $`2^n>p>n`$ and $`k`$ distinct nonzero multipliers preserve all the binary collisions of one of them. A nonzero ternary return exists by pigeonhole, so $`k\le n-1`$. More precisely,

```math
                          (1+\lfloor n/k\rfloor)^k\le p.                 \tag{1}
```

For a list of fewer than $`p`$ vectors over $`\mathbb F_p`$ whose binary sumset has size at most $`p`$, that size is at least the number of linearly independent sublists, including the empty one. Prove this by induction. Delete a nonzero vector $`v`$ and project the deleted list to the quotient by the span of $`v`$. If no fiber of the deleted sumset contains an entire line parallel to $`v`$, adding $`v`$ gains at least one point on each occupied fiber. The deleted sumset size plus the projected sumset size then bounds the number of independent sublists by induction, partitioning according to inclusion of $`v`$. If a full line is present, the size cap forces the entire sumset to equal that line through zero. There are at most $`n+1\le p`$ independent sublists in rank one. Zero vectors may simply be deleted.

Apply this to the joint evaluations, whose binary sumset has size at most $`p`$. Every consecutive block of $`k`$ columns is a basis by Vandermonde and nonzero coordinates. Use $`q=\lfloor n/k\rfloor`$ disjoint blocks. A rank-$`i`$ independent list can be extended by at least $`q(k-i)`$ columns, since its span contains at most $`i`$ columns of any one basis. Counting ordered extensions and dividing by factorials gives at least $`\binom{k}{i}q^i`$ independent sublists of length $`i`$. Summation proves (1). At fixed $`C`$ this still permits classes of order $`\log p`$. The open estimate is a sub-$`\log p/\log\log p`$ bound uniformly over eligible multipliers and all sufficiently large primes, or the constant bound with density-zero prime exceptions in the opening statement.
