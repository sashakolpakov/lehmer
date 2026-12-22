# One integer interval for every system of linear equations

## Comparing two finite tables

Let $p$ be an $n$-bit prime and $x$ have order at least $n$. Put

```math
  Y=\sum_{i=0}^{n-1}\{0,x^i\}\subset\mathbb F_p,\qquad
  S=\ln|Y|,\quad s=S/n,\quad \lambda=\ln p,\quad K=\lambda/S .
```

As in [the repeated addition test](choosing-the-spacing-by-repeated-addition-and-counting-every-fiber.md#a-finite-test-and-its-generating-function), take the first power of two $q\ge2$ such that $`|q\cdot Y|\ge |Y|^2`$, using $q$ summands. If $`|Y|^2>p`$, use $q=2$. Put $`I_q=\{0,\ldots,q-1\}\subset\mathbb Z`$.

Take **any** integer matrix $C$ with $r\ge1$ columns. For $A=Y$ or $`I_q`$ let

```math
   M_C(A)=\max_v\#\{a\in A^r:Ca=v\},\qquad
   F_C(A)=\frac{\ln M_C(A)}{r\ln|A|},\qquad
   G_C(A)=1-\frac{\ln|C(A^r)|}{r\ln|A|}.
```

Compute the first table in $`\mathbb F_p`$ and the second over the integers. Write $`\|C\|`$ for the maximum Euclidean length of a row. There is no bound on the number of rows and no rank requirement.

**Theorem.** Let $`h_n`$ be the smallest positive log Mahler measure of a unit through degree $n$. Suppose $s$ is sufficiently small and $`s\le(1+\eta)h_n`$ for a sufficiently small absolute $\eta>0$. Put $L=\ln(1/s)$. Then simultaneously for all $C$ with $`\|C\|\le q^{K/2}`$ the four numbers

```math
                   F_C(Y),\quad G_C(Y),\quad F_C(I_q),\quad G_C(I_q)
```

lie in an interval of length

```math
           \boxed{\displaystyle O\left(
                 \frac{s-h_n}{s}\frac{s^{1/3}}{L}\right).}           \tag{1}
```

One may replace $K/2$ by $(1-\epsilon)K$ for any fixed $`0<\epsilon<1`$, for sufficiently small $s$ depending on $\epsilon$. The error is uniform even when $r$ grows arbitrarily fast. It also applies to the normalized loss of every Rényi entropy from log support through negative log peak for independent uniform inputs.

The single row $(1,q,\ldots,q^{r-1})$ gives the earlier test in this range. Now one can use several equations on the **same** variables, or allow collisions over the integers and look for a discrepancy in either direction. We give a [criterion using just the two finite tables](#a-finite-criterion-for-growth) below.

## The determinant attached to the integer equations

For $t\ge0$ put

```math
 \mathcal D_C(t)=\max_{U\subseteq\ker_{\mathbb Q} C}
      \left\{t\dim U-\ln\det(U\cap\mathbb Z^r)\right\},                \tag{2}
```

with Euclidean covolume and a zero contribution from the zero subspace. A maximum exists by finiteness of the possible bounded integral exterior products. This function is nonnegative, bounded by $rt$, and $r$-Lipschitz.

Let $\Lambda$ be a full lattice in $m$-dimensional Euclidean space and $B\subseteq\Lambda$ be finite, contained in the ball of radius $\sqrt m$. Identify points whose difference is in a sublattice $\Gamma\subseteq\Lambda$, of arbitrary rank. Define

```math
       b(\Gamma)=\max_{M\subseteq\Gamma}(-\ln\det M).
```

Then the largest class of $B$ has log size at most $b(\Gamma)+O(m)$. Indeed take a minimizer $M$ of covolume with greatest rank. It is primitive in $\Gamma$. Its dual in its span and the orthogonal projection of $\Gamma$ off its span are weakly stable, meaning every sublattice has covolume at least one. The first claim follows by duality from the bound one on every orthogonal quotient of $M$ by a primitive sublattice. The second follows by adjoining lifts to $M$. Subtracting one fixed point of a class gives vectors of norm at most $2\sqrt m$. Bound their number by $\exp(4\pi m)$ times the Gaussian sum at scale one. The [Gaussian estimates (2)–(3)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) on the projection and the dual, and Poisson summation on $M$, give the asserted bound.

Suppose $\Lambda$ has a basis of lengths at most one and $M\subseteq\Gamma$ is primitive in $\Lambda$. Then the number of classes meeting $B$ is at most

```math
                   \exp(O(m))\,\det M/\det\Lambda .                   \tag{3}
```

Project off $M$. Equal projections imply equivalent points, and the projected lattice has covolume $\det\Lambda/\det M$. Its covering radius is at most $\sqrt m$ by independent rounding in any independent spanning subset of the projected basis, since the sum of the rounding variances times squared lengths is at most $m/4$. Use the volume of a ball of radius $2\sqrt m$ in the projected dimension, which is $\exp(O(m))$ uniformly in that dimension by integrating a Gaussian.

In particular for $\Lambda=q^{-1}\mathbb Z^r$, $`B=q^{-1}I_q^r`$ and $\Gamma=q^{-1}(\mathbb Z^r\cap\ker C)$ we have $`b(\Gamma)=\mathcal D_C(\ln q)`$ by saturation in the rational span. Thus

```math
       \ln M_C(I_q)=r\ln q-\ln|C(I_q^r)|+O(r)
                         =\mathcal D_C(\ln q)+O(r).                   \tag{4}
```

Here and below the lower bound for the largest class from an upper bound on the number of classes uses averaging.

## Passing from a field subspace to a rational subspace

Let $F$ be a number field of degree $d$ and $O$ an order. Give $O$ an arbitrary Euclidean metric with log covolume $-D$, repeated orthogonally on $O^r$. For an $F$-subspace $V\subset F^r$ of dimension $l$ write $\mathcal H(V)$ for the absolute logarithmic height of its exterior coordinates. Use Euclidean norms at infinity and maximum norms at finite places. In other words, for any nonzero exterior representative $v$ sum $`\ln\|v\|`$ over all embeddings in $\mathbb C$ and all embeddings in $`\overline{\mathbb Q}_p`$ for each rational prime $p$, normalizing $`|p|_p=1/p`$, and divide by $d$. This is independent of representative and field of definition by the product formula.

We need two inequalities,

```math
 \begin{aligned}
   -\ln\det(V\cap O^r)&\le lD-d\mathcal H(V),
   \\ l t-\mathcal H(V)&\le\mathcal D_C(t)
                       \quad\text{if }V\subseteq\ker_F C .
 \end{aligned}                                                       \tag{5}
```

The first holds for any metric, including ones that mix different embeddings. Equality holds in both for a rational maximizer of (2) extended to $F$.

### The covolume comparison

After permuting coordinates take $V$ to be the graph of an $(r-l)$-by-$`l`$ matrix $T$ over $F$. The exterior coordinates are the maximal minors of the stacked matrix with blocks $`1_l`$ and $T$, including the minor one. Write $\mathcal T$ for the block matrix of multiplication operators on $F$.

Project $V\cap O^r$ onto the first $l$ coordinates. Its image is $`J=\{z\in O^l:Tz\in O^{r-l}\}`$. Thus the log covolume on the graph is

```math
              -lD+\ln[O^l:J]+\tfrac12\ln\det(1+\mathcal T^*\mathcal T).
```

Over $\mathbb C$ choose an orthonormal basis adapted to a common invariant flag of the multiplication operators. Such a flag comes from the splitting of $F\otimes\mathbb C$ into the embeddings. In this basis all multiplication matrices are upper triangular with the embeddings on the diagonal in the same order. Grouping by flag position makes the stacked matrix block upper triangular with tall diagonal blocks given by the stacked matrices at the individual embeddings. Select $l$ rows from each group. Each such minor is the product of the selected diagonal minors. Cauchy–Binet, keeping just these terms, shows that the last term in the display bounds the full archimedean sum of log norms from above.

At a rational prime use an integral basis of the order as a lattice and the maximum norm. The largest absolute maximal minor of the stacked multiplication matrix is exactly the local factor of $[O^l:J]$. Indeed diagonal reduction over $`\mathbb Z_p`$ with integral invertible row and column operations gives elementary factors $`p^{a_i}`$ with $`a_i\le0`$, since the matrix includes the identity and cannot decrease any vector norm. Its integral preimage has index $`p^{-\sum a_i}`$. Pass to a finite splitting field over $`\mathbb Q_p`$. There is again a basis adapted to the common flag, now an invertible integral change of basis over the valuation ring. Intersections of the flag with the free lattice are primitive summands, so their bases extend successively. These basis changes preserve the maximum absolute minor by Cauchy–Binet in both directions. Choosing one maximizing minor in each diagonal block now shows the log index bounds the finite-place sum from above. This proves the first inequality, also for a nonmaximal order.

For rational $V$ extended to $F$, use an integral basis of the primitive rational lattice extended to a unimodular basis of $\mathbb Z^r$. This identifies the intersection with the tensor product of that lattice and $O$. Its log covolume is $`-lD+d\ln\det(V_{\mathbb Q}\cap\mathbb Z^r)`$, as required.

### Descent of the maximum

Over a fixed normal closure of $F$ the function $\mathcal H$ satisfies

```math
      \mathcal H(V+W)+\mathcal H(V\cap W)
                          \le\mathcal H(V)+\mathcal H(W).
```

Use a basis of the intersection and extend it on the two sides. At infinity this is contraction of exterior volumes by orthogonal projection off the intersection, followed by the volume inequality for concatenation of the remaining columns. At a finite place make the intersection a coordinate subspace by an integral isometry and use the same exterior inequality with maximum norms, by minor expansion. Summing proves the assertion.

The function $t\dim V-\mathcal H(V)$ therefore has a unique maximizer of greatest dimension within the kernel over that normal closure. Indeed the maximum exists by bounded-height finiteness in a fixed number field applied to the exterior coordinates. Equivalently, normalize one coordinate to one. The ratios then have bounded conjugates and bounded denominator norms, giving only finitely many choices. The sum and intersection of two maximizers are also maximizers. The greatest one is Galois invariant, hence rational by uniqueness of reduced echelon form. At a rational subspace the height equals log covolume of its primitive integral lattice by Cauchy–Binet and primitivity of its exterior product. This proves the second inequality of (5).

## The cost of a modular equation

Take a nontorsion unit $\beta$ of degree $d\le n$ reducing to $x$, put $F=\mathbb Q(\beta)$, $O=\mathbb Z[\beta]$ and let $I$ be the kernel of reduction to $`\mathbb F_p`$. At width $w\ge n$ use the [Lewis metric](the-distribution-of-binary-sums-in-every-ideal-at-the-determinant-crossing.md#the-two-contractions) in the power basis. Write $`-D_w`$ for the log covolume of $O$ in this metric. Use this same metric on each of the $r$ factors and subscripts $w$ on covolumes and on $b$. The two facts about these metrics needed here are

* the maps $z\mapsto z$ and $z\mapsto\beta z$ contract from width $w$ to $w+1$,
* the first $w$ powers each have norm at most one, and all their binary sums have norm at most $\sqrt d$.

For the second fact use the least squares expression in the cited argument. The weights $`l_i`$ sum to $d$ and are at most one since the single-column trial gives $`l_i^2\le l_i`$. Also $`D_w`$ is nondecreasing and at most the log volume of the corresponding zonotope.

Set

```math
             \Gamma=\{z\in O^r:Cz\in I^{\oplus m}\},
```

where $m$ is the number of rows. If $`D_{n+d}\ge0`$ and

```math
           D_{n+d}+d\ln\max(1,\|C\|)\le\lambda ,                     \tag{6}
```

then

```math
                       b_n(\Gamma)\le d\mathcal D_C(D_{n+d}/d).      \tag{7}
```

Take a minimizing lattice $M$ in $\Gamma$ at width $n$. Every orthogonal quotient of $M$ by a primitive sublattice has covolume at most one. At width $n+d$ take the sum of the lattices $\beta^i M$ for $`0\le i<d`$, beginning with $M$ itself. Its covolume is at most $`\det_n M`$. Indeed, the first map is a contraction. At each addition the multiplier of the current covolume is at most the covolume of the projection of the added lattice off the current span. The intersection with the old span can only enlarge the old lattice there. This projection is a contraction from $M$ at width $n$ and factors through the orthogonal quotient by its kernel. The kernel lattice spans the real kernel by rationality of the spans before orthogonal projection. This proves the bound. All the added lattices stay in $\Gamma$, and the resulting rational span is the $F$-span $V$ of $M$.

Saturate within $\Gamma$ to obtain $J=V\cap\Gamma$. If some row $a$ is nonzero on $V$, then $aJ$ has full rank $d$ in $I$, since $aV=F$. Its log covolume at $n+d$ is at least $`\lambda-D_{n+d}`$. On the other hand $a$ has operator norm $`\|a\|_2`$ on this orthogonal product. Thus the quotient of $J$ by $J\cap\ker a$ has log covolume at least

```math
                    \lambda-D_{n+d}-d\ln\|a\|_2\ge0 .
```

Passing from $J$ to $J\cap\ker a$ can only decrease the covolume. Repeat for every row. At the end we have $`O^r\cap(V\cap\ker_F C)`$, since the exact equations already imply the modular ones. Apply (5) at width $n+d$ to prove (7). This argument avoids any cost per output coordinate.

## Proof of the comparison

Assume the hypotheses of (1) and take $\beta$ as in [the proof of the representation estimate (2)](choosing-the-spacing-by-repeated-addition-and-counting-every-fiber.md#a-uniform-bound-for-the-representation-counts). Put

```math
                      E=n(s-h_n)s^{1/3}/L .
```

Equations (3), (5), (7) there give $d\ll E$, $d\ln q=S+O(E)$ and $`\ln Z_{n+d}\le S+O(E)`$ for the volume in the power basis. Choose a set $A$ of representatives for $Y$ from the native binary sums at $\beta$. The estimates on the metric and (3) above with the zero sublattice imply

```math
        S-O(d)\le D_n\le D_{n+d}\le \ln Z_{n+d}\le S+O(E).
```

Since $E=o(S)$ and $S=o(\lambda)$, (6) holds for every matrix of the stated size. Each residue tuple is represented once in $A^r$. All representatives have norm at most $\sqrt{rd}$ at width $n$, and equality of outputs means that their difference belongs to $\Gamma$. The lattice counting upper bound with (7) and the Lipschitz bound from (2) give

```math
           \ln M_C(Y)\le d\mathcal D_C(\ln q)+O(rE).
```

For the other side take a rational maximizer $U$ in (2) at $\ln q$. Use the primitive sublattice $`M=O^r\cap U_F`$ in (3) at width $n$, where $`U_F`$ is the extension of $U$ to $F$. It lies in $\Gamma$. The equality in the covolume formula in (5) gives

```math
        \ln |C(Y^r)|\le rS-d\mathcal D_C(\ln q)+O(rE).
```

Both bounds are sharp within the displayed error since $`\ln M_C(Y)+\ln|C(Y^r)|\ge rS`$. Now divide by $rS$ and use (4), $d\ln q=S+O(E)$ and $1/\ln q\ll E/S$. This proves (1). The entropy statement follows by sandwiching between log support and negative log peak.

## A finite criterion for growth

At $n=2^j$ take all minimizing pairs for $`|Y|`$ at the original prime width. Fix a positive integer $k$. At each pair consider all matrices with

```math
                       1\le r\le n,\qquad \|C\|\le q^k .
```

Repeated rows may be deleted, so this is a finite experiment. Write $`B_{k,j}`$ for the maximum, over these matrices and minimizing pairs, of the spread of the four normalized numbers in (1). One may also use just the absolute difference of the two $F$ values, or just the two $G$ values.

**Uniform exponential growth is equivalent to the existence of fixed $k,c>0$ such that**

```math
                    B_{k,j}\ge c/(j\ln j\ln\ln j)                    \tag{8}
```

on a set of $j\ge3$ of positive lower density. It suffices that the sum of $1/(j\ln j\ln\ln j)$ on this set diverge.

Under failure use the [estimates (2)–(4) at the original minima](the-ambiguity-of-the-first-digit-at-the-exact-spacing.md#volume-at-the-minimizing-unit). Outside a set $\mathcal E$ of finite reciprocal sum, $`s=\sigma_j`$ is the nonincreasing native minimum tending to zero. All minimizing pairs satisfy the hypotheses of (1) and have a lift of log measure $h$ with the same labeled partition. The proof works with the smaller error

```math
         E'=(S-nh)s^{1/3}/L,\qquad
         S-nh\ll n(\sigma_j-\sigma_{j+1}).
```

Indeed (4) there gives $d\ll E'$ and $`\ln Z_{n+d}\le S+O(E')`$. The [scaled ideal estimate and spacing argument](choosing-the-spacing-by-repeated-addition-and-counting-every-fiber.md#locating-the-spacing) on this lift gives $d\ln q=S+O(E')$ by testing $q$ and $q/2$. These are all the estimates on $E$ used above. Since $K\to\infty$, eventually all tested matrices qualify. Thus

```math
 \sum_{j\ge J,\ j\notin\mathcal E} B_{k,j}
 \ll \sum_{j\ge J}
          (\sigma_j-\sigma_{j+1})\frac{\sigma_j^{-2/3}}{\ln(1/\sigma_j)}
 \ll\frac{\sigma_J^{1/3}}{\ln(1/\sigma_J)}
```

for large $J$, by integration down to zero. This excludes (8) since its weight has finite sum on $\mathcal E$. Any set of positive lower density has divergent sum of the weight by partial summation.

Conversely under uniform growth $K$ is bounded. Choose fixed $k$ so large that $kS\ge2\lambda$ eventually. The single row $(1,q,\ldots,q^{k-1})$ has length at most $q^k$ and gives an injective integer reading by uniqueness of base $q$. Its output in the prime field has size at most $p$. Thus both discrepancies are at least $1/2$.

The sufficiency still holds if one restricts to integer systems injective on the interval box. In the general test an excess of repetitions on either side works, and a system can be chosen after both input sets are known. Producing a discrepancy of the size in (8) remains open.

## An integral with no exceptional indices removed

For a test with just one row use

```math
      b_{k,j}=\max_{p,x}\frac{\ln R_k}{kS},\qquad
      R_k=\max_y\#\{u\in Y^k:\textstyle\sum_{i\lt k}q^i u_i=y\},
```

where the maximum is over the same minimizing pairs. Alternatively take $`b_{k,j}=B_{k,j}`$. The first choice is bounded by the second for $n\ge k$, by integer injectivity. Both are eventually at least $1/2$ for some fixed $k$ under growth. Define

```math
          D_{k,j}=\min(1,j b_{k,j}),\qquad
          A_k(z)=\sum_{j\ge3}D_{k,j}z^{j-1}.
```

Then **uniform growth is equivalent to divergence of $`\int_0^1 A_k(z)\,dz`$ for some fixed $k$**. In that case for a sufficiently large fixed $k$ the function differs from $1/(1-z)$ by a polynomial. Under failure every such integral is finite.

Indeed monotone convergence gives

```math
       \int_0^1 A_k(z)\,dz=\sum_{j\ge3}\min(1/j,b_{k,j}).
```

On $\mathcal E$ use the first entry and off $\mathcal E$ use the second. This is why the cap occurs inside the coefficient. Under failure the termwise antiderivative vanishing at zero converges absolutely even on the closed unit disk. Also $`(1-z)A_k(z)\to0`$ on the real radius by dominated convergence, since $j(1-z)z^{j-1}\le1$.

The Tauberian converse for a positive upper limit is elementary here. Put $`P_m=\sum_{3\le j\le m}D_{k,j}`$. Then

```math
       (1-z) A_k(z)=(1-z)^2\sum_{m\ge1}P_m z^{m-1}.
```

If $`P_m=o(m)`$ the right side tends to zero by splitting off finitely many terms. Conversely $z=1-1/m$ gives $`(1-z)A_k(z)\ge P_m/(em)`$ by positivity. Thus a positive upper limit is equivalent to positive upper density at some fixed positive threshold for $`D_{k,j}`$, using $`0\le D_{k,j}\le1`$. The integral test can also detect divergence from coefficients tending to zero without such a density estimate.

### A smaller threshold when the observed growth rate is small

Set $`s_j=S/n`$, $`T_j=\ln(1/s_j)`$ and $`\ell_j=1+\ln(1+T_j)`$. In the integral test one may replace $`b_{k,j}`$ by

```math
                 b_{k,j}\max\{1,s_j^{-1/3}/\ell_j^2\}.               \tag{9}
```

Indeed the cap still covers $\mathcal E$. On the other indices the extra cost is summable by comparison with

```math
                  \int_0^{u_0}\frac{du}
             {u\ln(1/u)(1+\ln(1+\ln(1/u)))^2}<\infty
```

for small $`u_0`$, using $`s_j=\sigma_j`$ and the summation estimate in the proof of (8). The integrand increases as $u$ decreases near zero. Any fixed power greater than one in place of two works as well.

In particular it would suffice to find a fixed $k$ for which, on a set of indices of positive lower density, one minimizing pair satisfies

```math
      R_k\ge |Y|^{\displaystyle
        \frac{c\min(1,s_j^{1/3}\ell_j^2)}{j\ln j\ln\ln j}}
```

with any absolute $c>0$. In the integral with (9) these indices cost a divergent sum. Proving that lower bound remains open.
