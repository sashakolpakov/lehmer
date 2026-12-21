# A single binary partition and the number of roots off the unit circle

At an $m$-bit prime $p$ take a multiplier $y$ of order at least $m$. Partition the $m$-bit words by equality of their sums on $1,y,\ldots,y^{m-1}$ in $`\mathbb F_p`$. Write $b$ for the number of classes, $S=\ln b$ and $s=S/m$. Let $L\subseteq\mathbb Z^m$ be the integral span of all differences of words in the same class. Form

```math
 r=m-\mathop{\mathrm{rank}} L,\qquad V=\ln\mathop{\mathrm{covol}} L,\qquad
                U=r-\frac{2(S-V)}{\ln m}.
```

Covolume is taken in the linear span, with value one at rank zero. Everything here is determined by that one partition. For instance, with $G$ the Gram matrix of an integral basis of $L$, the test at $5/2$ is the integer comparison

```math
                   \boxed{\displaystyle
              U\le5/2\quad\Longleftrightarrow\quad
                   m^{2r}(\det G)^2\le m^5 b^4 .}                   \tag{1}
```

## What the partition forces

Fix any constant $C>0$. Use $s\le\rho=(\ln2)/a$ for a sufficiently large integer $a$. At every sufficiently large prime with $U\le C$, there is a nontorsion algebraic unit $\beta$ reducing to $y$, of degree $d\le r$ and log measure $`0<H\le s`$. The partitions at $\beta$ and $y$ coincide. If $h$ counts all the conjugates off the unit circle, then

```math
 \boxed{\begin{gathered}
       2\le h\le U+o(1),\qquad h\text{ even},
       \\ (U-2)\ln m\ge r\ln r-O(r),\qquad
        r\ln r\ll_C\ln m .
 \end{gathered}}                                                      \tag{2}
```

In particular **(1) forces the measure to be a Salem number**. More generally any fixed cutoff below four suffices. There is no assumption on doubling, on the shifts of the set of sums, or on counts at another width.

Conversely, at each fixed nontorsion unit with $`0<H<\rho`$, at a positive proportion of the primes of every sufficiently large bit length, its reduction has order at least $m$ and

```math
                 r=d,\qquad U=h+O_\beta(1/\ln m),\qquad
                     s\longrightarrow H .                           \tag{3}
```

This yields a single-partition version of the [two-count minimum](isolating-the-salem-case-by-two-counts-and-the-additive-rank.md#a-minimum-using-just-ordinary-sums-and-rank). With both empty extrema interpreted as infinity,

```math
 \boxed{\displaystyle
      \lim_{m\to\infty}\min_{s\le\rho,\ U\le5/2}s
       =\inf\{\ln\lambda:\lambda\text{ Salem},\ 0\lt\ln\lambda<\rho\}.} \tag{4}
```

Indeed (2) bounds the minimum below by the infimum and (3) gives the reverse inequality for its upper limit, one fixed Salem number at a time. The same equality holds with any fixed cutoff strictly between two and four. More generally, a cutoff strictly between $2k$ and $2k+2$ for any fixed positive integer $k$ gives the infimum of positive log measures below $\rho$ of units with at most $2k$ conjugates off the circle. Indeed (2) excludes every larger even count and (3) includes each fixed unit with the permitted count. The [degree bound (3)](the-second-term-in-the-fourth-root-bound.md) and $`d\le r\ll_C\ln m`$ give, uniformly under $U\le C$,

```math
       s\ge\left(\frac94-o(1)\right)
                    \left(\frac{\ln\ln\ln m}{\ln\ln m}\right)^3 .
```

It suffices to apply that degree bound on sequences with $s\to0$, for which $H\to0$ and $d\to\infty$ by finiteness in bounded degree. This lower bound tends to zero. Positivity of (4) is open.

## Why the relations lift at this prime

The cutoff implies

```math
             2V+r\ln m\le2S+C\ln m .
```

In particular $r\le 2S/\ln m+C$ since $V\ge0$. In width $2m$ take $L\oplus L$, then adjoin the shifts by $0,\ldots,m-1$ of the original word differences whenever they enlarge the rational span. At most $2r$ rows are added, each of norm at most $\sqrt m$. The resulting lattice has log covolume at most

```math
           2V+2r\ln\sqrt m\le 2S+C\ln m<\ln p .                     \tag{5}
```

Every integral point of its span still vanishes at $y$. Otherwise the saturation maps onto the whole prime group while the lattice maps to zero. The index would be at least $p$, contradicting (5) since the saturation has covolume at least one.

The nonzero word differences have a monic integral gcd with constant term $\pm1$, viewing their vectors as polynomials in ascending order. Indeed there is a collision since $`S<m\ln2`$, and one may trim the initial zeros of a difference and choose its sign to obtain a monic difference $W$ with unit constant term. The gcd belongs to the saturation. In a polynomial Bézout identity over $\mathbb Q$, reduce the multipliers of all other rows modulo $W$. The remaining multiple of $W$ has degree below $m+\deg W$, so every shift needed lies in the indicated range. Hence the gcd vanishes at $y$.

Select a monic irreducible factor $P$ vanishing at $y$, and a root $\beta$. Its degree $d$ is at most $r$, since every word difference in $L$ is divisible by $P$. The root is a unit. If it had order $q$, we would have $q\ge m$ and $`d=\varphi(q)\ge q/(1+\log_2 q)`$, impossible by the bound on $r$ for small $\rho$. The totient estimate follows by bounding the $i$-th distinct prime factor below by $i+1$.

Divisibility in one direction and reduction in the other show equality of the partitions. The [contracting volume bound and converse](an-exact-abel-bound-for-scalar-weighted-subset-sums.md#counting-prefixes-by-volume-with-an-endpoint-gain) give $H=\ln M(\beta)\le s$.

We recall a short reason why the roots occur in reciprocal pairs at this threshold. Normalize the ratio $f$ of $P$ to its reciprocal by a sign so $f(0)=1$. It has integral Taylor coefficients at zero and modulus one on the circle after removing common factors. Multiply by a finite Blaschke product $B$ cancelling just its poles in the open disk, with multiplicity, taking $B(0)>0$. Then $B(0)\ge e^{-H}$ since the interior roots of the reciprocal have product of moduli $e^{-H}$. The two analytic functions $Bf$ and $B$ have boundary modulus one and common constant $B(0)$. If $f\ne1$ the first nonzero Taylor coefficient of their difference has magnitude at least $B(0)$. Parseval and the triangle inequality give $B(0)\le2\sqrt{1-B(0)^2}$, impossible at small $H$. Thus $P$ is reciprocal. Its roots off the circle pair under $z\mapsto1/\bar z$, so $h$ is even and at least two. When $h=2$, the pair is real by conjugation, and the larger modulus is Salem since degree two is excluded for sufficiently small $H$.

## Packing by minors of an orthogonal projection

Let $A$ be a matrix with orthonormal rows spanning the complexification of $L^\perp$. Put $`Z(A)=\sum_{|I|=r}|\det A_I|`$ over column sets. We claim

```math
             b\le 2^r e^V Z(A).                                     \tag{6}
```

Indeed one may use a real orthonormal basis since this expression is unchanged by a unitary change of rows. Put $`L'= \mathbb Z^m\cap\mathop{\mathrm{span}}_{\mathbb R}L`$. Each projection of a binary word under $A$ accounts for at most $[L':L]$ classes, since distinct classes are distinct modulo $L$. The projected lattice $A\mathbb Z^m$ has covolume $`1/\mathop{\mathrm{covol}}L'`$ by completing a basis of $L'$ and taking perpendicular projections. Choose $r$ independent columns, generating a sublattice of index $`I_0`$ in the projected lattice. In each of its $`I_0`$ cosets, add the same half-open parallelepiped on these columns to every distinct projection in that coset. The translates within the coset are disjoint and contained in $A[0,2]^m$, of volume $2^r Z(A)$ by the [zonotope formula](the-radial-contribution-and-the-largest-folded-minor.md#statements). The parallelepiped has volume $`I_0/\mathop{\mathrm{covol}}L'`$, so summing over cosets cancels $`I_0`$. This proves (6).

If the first $q$ rows have $\ell^1$ norms $`a_1,\ldots,a_q`$, then expansion in those rows gives

```math
             Z(A)\le\prod_{i=1}^q a_i\ \binom m{r-q}^{1/2}.
```

In fact fix the distinct columns used on the first rows. The remaining absolute minors sum to at most the displayed binomial factor by Cauchy–Schwarz and Cauchy–Binet, as the remaining rows are orthonormal. Summing the products of the first entries gives the claim. Taking logs in (6) and using $\ln\binom m{r-q}\le (r-q)\ln m-r\ln r+q\ln r+O(r)$ yields

```math
 U\ln m\ge q\ln m+r\ln r-q\ln r
                              -2\sum_{i=1}^q\ln a_i-O(r).             \tag{7}
```

For $q=0$, this implies $`r\ln r\ll_C\ln m`$, in particular $r=o(\ln m)$.

## The first two rows

The power row $(1,z,\ldots,z^{m-1})$ for every root $z$ of $P$ belongs to the complexified perpendicular space. Pick an expanding root with $`u=\ln|z|\ge H/d`$. Use the row at $1/\bar z$ and the row at $z$ scaled by $z^{1-m}$. Their moduli from the two ends are $e^{-ju}$ for $`0\le j<m`$. Each has Euclidean norm at least one and $\ell^1$ norm $O(d/H)$. Their absolute inner product is at most $m e^{-(m-1)u}$. This tends to zero uniformly, since $1/H$ is polynomially bounded in $d$ by the degree bound and $`d\le r\ll_C\ln m`$. Orthogonalizing the two rows thus gives $`\ln a_i=O(\ln(2d))`$. Complete these rows to an orthonormal basis and use (7) with $q=2$. This gives $(U-2)\ln m\ge r\ln r-O(r)$ as asserted.

## Keeping every off-circle pair

For a root $`z_i`$ off the circle write $`u_i=|\ln |z_i||`$. The $h/2$ pairs $z,1/\bar z$ are disjoint. Subtract the two Vandermonde rows in each pair, keeping one of them. Factoring the difference of powers gives a norm bound $`d^{3/2}|z-w|\max(1,|z|,|w|)^{d-1}`$ for the difference at $z,w$. Since $`|z-1/\bar z|=2\sinh u_i\ll u_i`$ and the absolute determinant is at least one, Hadamard gives

```math
      1\le d^{d/2}(C_1d)^{h/2}e^{2dH}\prod_{\text{one per pair}}u_i,
      \qquad
      \sum_{\mathrm{off}}\ln(1/u_i)\le d\ln d+O(d+h\ln(2d)).         \tag{8}
```

Use just the $q$ roots with $`u_i\ge(\ln m)^2/m`$, in decreasing order of $`u_i`$. Scale each expanding row to have last entry one, leaving the contracting rows unchanged. In a linear combination of these rows with Euclidean norm one **all coefficients are bounded by $`m^{O_C(1)}`$**. To see this, restrict to the first $d$ and the last $d$ columns, reversing the latter. The two diagonal blocks are subsets of rows of the full Vandermonde matrices on the roots and on their inverses. Each full matrix has inverse norm at most $\exp(O(d\ln(2d)))$ by the cofactor formula. Indeed its absolute determinant is at least one, and Hadamard on each cofactor costs at most $d^{d/2}e^{dH}$. The same lower bound on the least row singular value holds on deleting rows. Since $`d\ln(2d)\ll_C\ln m`$, these blocks together have least row singular value at least $`m^{-O_C(1)}`$. The off-diagonal blocks have entries at most $\exp(-(\ln m)^2/2)$, which preserves this bound.

Apply Gram–Schmidt in the specified order. Each new unit row is a combination of only the rows through its own index $i$. All of those rows have decay exponent at least $`u_i`$ from their respective ends. Outside the first and last $`\lceil A\ln m/u_i\rceil`$ sites their entries have magnitude at most $m^{-A}$. The coefficient bound with a sufficiently large fixed $A$ depending on $C$ makes the total $\ell^1$ norm there at most one. On the two end intervals Cauchy–Schwarz applies, giving

```math
                  a_i\ll_C\sqrt{\ln m/u_i}.
```

Every omitted off-circle root contributes at least $\ln m-2\ln\ln m$ to the left-hand sum in (8). Thus (7) and (8) imply

```math
   U\ln m\ge h\ln m+r\ln r-d\ln d-O_C(r+h\ln\ln m).
```

Here we used $`\ln(2r)=O_C(\ln\ln m)`$. Since $r\ge d$ and $r=o(\ln m)$, the cutoff first gives $`h=O_C(1)`$ and then $h\le U+o(1)$. This proves (2).

## The converse at a fixed unit

Take a fixed nontorsion unit in the stated range. Use the [positive fraction of primes with a large-order reduction](recovering-the-collision-radius-at-the-full-prime-width.md#keeping-the-probability-after-reduction). By the [integral binary relation theorem](the-integral-lattice-of-binary-differences-at-a-fixed-unit.md), eventually at every such reduction $L$ is the whole lattice of integral multiples of $P$ fitting in the word. Thus $r=d$. Write $\nu=d-h$. The [uniform binary count](a-uniform-count-at-all-degrees-for-binary-sums-with-neutral-conjugates.md#the-number-of-distinct-sums) gives $`S=mH+\nu\ln m+O_\beta(1)`$.

To compute $V$, let $E$ have rows $(1,z,\ldots,z^{m-1})$ at all conjugates and $`E_0`$ be its first $d$ columns. The integer remainder matrix $`E_0^{-1}E`$ maps onto $\mathbb Z^d$ with kernel $L$. Thus $`e^V=\sqrt{\det(EE^*)}/|\det E_0|`$ by the [complementary minors identity](the-radial-contribution-and-the-largest-folded-minor.md#rounding-in-the-folded-frame), or by completing an integral basis of the kernel.

Scale expanding rows by $z^{1-m}$ and the rows on the circle by $m^{-1/2}$. The new Gram matrix converges to a positive definite matrix. The contracting rows converge from the left to independent geometric sequences, the scaled expanding rows do the same from the right, and their mutual inner products tend to zero. The unit-circle block tends to the identity by geometric summation and has vanishing cross terms by bounded absolute sums on the other rows. Therefore

```math
                  V=mH+\tfrac12\nu\ln m+O_\beta(1).
```

Substitution proves (3).

## The full growth question

The same test covers units with arbitrarily many off-circle conjugates if the cutoff is allowed to vary. Uniform exponential growth is equivalent to the following assertion.

> For some sufficiently small fixed $\rho>0$, the minimum $U$ over $s\le\rho$ tends to infinity with $m$.

It suffices to have this divergence along an unbounded sequence of lengths on a proportion tending to one of the primes at each length. In fact uniform growth makes the sets empty for small $\rho$. Conversely if uniform growth fails, the [fixed-unit reduction](an-integer-denominator-for-a-small-abel-average-at-double-length.md#the-remaining-divergence-question) supplies a single nontorsion unit with $`0<H<\rho`$. Its $h$ is finite, and (3) contradicts the proposed divergence. The issue is uniformity in the threshold. Proving divergence separately on classes with bounded $h$ using a threshold that depends on the class would leave this last step open.
