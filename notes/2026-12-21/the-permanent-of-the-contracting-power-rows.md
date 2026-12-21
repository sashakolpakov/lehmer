# The permanent of the contracting power rows

Let $\beta$ be a nontorsion algebraic unit of degree $d$ and log measure $H\le1/1000$. Let $P$ be its minimal polynomial and let $h$ count its off-circle conjugates. Use the power basis of $\mathbb Z[\beta]$ and the real span of this lattice. With $`V_m`$ the matrix of the first $m$ powers starting at one, put

```math
 F_m=\tfrac12\ln\det(V_m V_m^{\mathsf T}),\qquad
 Z_m=\mathop{\mathrm{vol}}_d(V_m[0,1]^m),\qquad
 W=\sum_{|z_i|\ne1}\ln(1/u_i),\qquad u_i=|\ln|z_i||,
```

where $`z_i`$ run through the conjugates. All logarithms are natural.

**Theorem.** Fix $a>1/2$. For $\ln m\ge a d\ln d$ and $d$ sufficiently large in terms of $a$,

```math
 \boxed{\displaystyle
  2(\ln Z_m-F_m)=(d-h)\ln m+W-d\ln d+O(d\ln\ln(3d)).}                 \tag{1}
```

There is no bound on $h$ other than $h\le d$. The error on the lower side is $O(d)$. For sufficiently small $H$ in terms of $a$, the [estimate using both ends](keeping-both-ends-in-the-fourier-rounding-estimate.md) lets us replace $`\ln Z_m`$ by the log number of binary sums in (1).

The key is to bound the sum of absolute minors of the contracting rows **relative to their Gram volume**. Estimating each row separately after orthogonalization can cost a multiple of $h\ln d$. A weighted Gram determinant gives a permanent, which can be bounded using an Abel sum of the angular power sums.

## A bound from the discriminant

The polynomial is reciprocal by the [small-measure argument](a-single-binary-partition-and-the-number-of-roots-off-the-unit-circle.md#why-the-relations-lift-at-this-prime). The [paired Vandermonde bound (8)](a-single-binary-partition-and-the-number-of-roots-off-the-unit-circle.md#keeping-every-off-circle-pair) and the same calculation for a single pair give

```math
 W\le(d+h)\ln d-\ln|\mathop{\mathrm{disc}}P|+O(d),\qquad
 \max_{i\ \mathrm{off}}\ln(1/u_i)\le\tfrac12 d\ln d+O(d).             \tag{2}
```

Indeed the starting absolute determinant is $`|\mathop{\mathrm{disc}}P|^{1/2}`$, and replacing one row in a pair by the difference gains the factor $`O(d u_i)`$ in Hadamard's inequality. We have $`\sum_i u_i=2H`$. In particular $`m u_i`$ for off-circle roots exceeds every fixed power of $d$ in the range of (1).

For the lower bound in (1), the [maximum minor estimate (6) and the width comparison after (8)](the-radial-contribution-and-the-largest-folded-minor.md#retaining-the-radial-factors) give

```math
 \ln \max_I|\det(V_m)_I|\le F_m-\tfrac12 R_m+O(d),\qquad
 R_m=\sum_i\ln(1+\min(m,1/u_i)/d),
```

using $1/0=+\infty$. Here the extension length is $m$, so the excess of $`F_{2m}-F_m`$ over $mH$ is $O(d)$. By (2) and $`\sum_i u_i=2H`$,

```math
                 R_m=(d-h)\ln m+W-d\ln d+O(d).
```

The sum of the squared minors equals $`e^{2F_m}`$ and the sum of their absolute values equals $`Z_m`$. This proves the lower estimate.

## An Abel sum and a permanent

Fold the expanding roots into the disk by $z\mapsto1/\bar z$ and keep the other roots unchanged. Denote the resulting list with repetitions by $`\xi_i`$, and put $`A_k=\sum_i \xi_i^k`$. Then

```math
                   \sum_{k\ge1}\frac{e^{-k/d}}k |A_k|^2\ll d\ln d .   \tag{3}
```

Indeed this is the sum of $`-\ln|1-e^{-1/d}\xi_i\bar\xi_j|`$ over all ordered pairs. The diagonal gives at most $d\ln d+O(d)$. For the others use

```math
 \begin{aligned}
 |1-rw|&\ge r|1-w| &&(0\le r\le1,\ |w|\le1),
 \\ |z_i-z_j|&\le \max(1,|z_i|)\max(1,|z_j|)|1-\xi_i\bar\xi_j|.
 \end{aligned}
```

The second inequality follows by considering which roots were folded and using $`|v-w|\le|1-v\bar w|`$ in the disk. Thus the off-diagonal contribution is at most $`d+2(d-1)H-\ln|\mathop{\mathrm{disc}}P|`$.

We will use the consequence

```math
  K_{ij}=\frac1{d|1-e^{-1/d}\xi_i\bar\xi_j|},\qquad
                   \sum_{i,j} K_{ij}\ll d\ln d.                     \tag{4}
```

For $`|w|\le1`$ we have

```math
 \frac1{|1-e^{-1/d}w|}\ll
 1+\int_{1/d}^1\mathop{\mathrm{Re}}\frac1{1-e^{-t}w}\frac{dt}t .
```

To see this take $`b=\max(1/d,|1-w|)`$. The left side is $O(1/b)$. For $b\le1/2$ and $b\le t\le2b$ the numerator of the real part after rationalizing is $\gg b$ and the squared denominator is $O(b^2)$. The integrand is positive elsewhere. For larger $b$ the constant suffices. Sum over $`w=\xi_i\bar\xi_j`$ and expand the geometric series. The constant terms cost $O(d^2\ln d)$ before division by $d$. Each $`|A_k|^2`$ has coefficient at most

```math
          \int_{1/d}^1 e^{-kt}\frac{dt}t\le d e^{-k/d}/k .
```

Now (3) proves (4).

Let $`a_1,\ldots,a_n`$ be the distinct contracting roots, where $n=h/2$. Write $`u_i=-\ln|a_i|`$ in this list and put $`C_{ij}=1/(1-a_i\bar a_j)`$. We claim

```math
             \ln \mathop{\mathrm{per}} C
                 \le\sum_{i=1}^n \ln(1/u_i)+O(d\ln\ln(3d)).         \tag{5}
```

The permanent sums the products over permutations without signs. It is positive here by the determinant identity below. Use the corresponding submatrix of $K$. The triangle inequality and $`|1-a_i\bar a_j|\gg u_i`$ give

```math
                |C_{ij}|\ll (1+d u_i) K_{ij}/u_i .
```

The permanent is at most the product of absolute row sums. The product of $`1+d u_i`$ is at most $e^{dH}$. By (4) the product of the $n$ row sums of $K$ is at most $`(C_1 d\ln d/n)^n`$ for an absolute $`C_1`$. Since $n\ln(d/n)=O(d)$, this gives (5).

## Interpolating between two weights

Let $`B=(a_i^j)_{1\le i\le n,\ j\ge0}`$. Define

```math
              G(t)= B\mathop{\mathrm{diag}}((1+j)^t)B^*,
           \qquad G(0)=C,\qquad G(1)=(C_{ij}^2)_{ij}.
```

By Borchardt's identity,

```math
                       \det G(1)=\det C\ \mathop{\mathrm{per}}C .       \tag{6}
```

Here is a proof. For $`D_{ij}=1/(x_i-y_j)`$ consider the ratio of the determinant of entrywise squares to $\det D$, as a rational function of $`x_n`$ with all other parameters generic. After clearing the $n$ linear denominators in the last row, $\det D$ has numerator of degree at most $n-1$ with the $n-1$ distinct zeros $`x_i`$ for $`i<n`$. It is nonzero as a rational function by expansion at $`y_n`$ and induction. At those zeros the numerator determinant of the ratio vanishes too. Hence the ratio tends to zero at infinity and its only possible poles are simple poles at the $`y_j`$. The residue at $`y_j`$ is the ratio for the two corresponding complementary minors, by last-row expansion. This is their permanent in the unsquared matrix by induction, starting with size one. Expansion of $`\mathop{\mathrm{per}}D`$ gives the same residues and limit at infinity. This proves the identity. Take $`x_i=1/a_i`$ and $`y_j=\bar a_j`$, then scale rows to obtain (6). Both Gram matrices are positive definite by their initial Vandermonde blocks.

A crude estimate suffices at the second weight,

```math
                 \ln\frac{\det G(2)}{\det C}\ll d\ln d.             \tag{7}
```

Indeed $`G(2)_{ii}\ll u_i^{-3}`$ by geometric summation, so the numerator is at most $\exp(O(d\ln d))$ by (2). For the denominator restrict the rows to the first $d$ columns. Their volume is at least $\exp(-O(d\ln d))$ since adjoining the other conjugate rows gives an absolute determinant at least one and the product of the norms of the additional rows is at most $d^{d/2}e^{dH}$. Adjoining columns increases the Gram matrix.

By Cauchy–Binet $\det G(t)$ is a positive sum of exponentials in $t$. One may first use finitely many columns and pass to the limit. Thus its logarithm is convex. With $\delta=1/\ln d$ and $d$ sufficiently large, (5)–(7) give

```math
      \ln\frac{\det G(1+\delta)}{\det C}
         \le\sum_{i=1}^n\ln(1/u_i)+O(d\ln\ln(3d)).
```

Write $\mathcal Z(B)$ for the sum of the absolute maximal minors. By Cauchy–Schwarz with weights $`w_j=(1+j)^{-1-\delta}`$ on columns, and Cauchy–Binet,

```math
           \mathcal Z(B)^2\le
             \frac{(\sum_{j\ge0} w_j)^n}{n!}\det G(1+\delta).
```

The sum of weights is at most $1+\ln d$. Using $\ln(n!)\ge n\ln d-O(d)$ gives

```math
    2\ln\mathcal Z(B)-\ln\det C
          \le\sum_{i=1}^n\ln(1/u_i)-n\ln d+O(d\ln\ln(3d)).           \tag{8}
```

The small extra exponent makes the weights summable with no dependence on $m$. The interpolation costs only $O(d)$ from (7).

## Both ends and the roots on the circle

Truncate $B$ to $m$ columns and stack a copy with the columns reversed beneath it to form $E$. These are the contracting power rows and the expanding power rows normalized at the right endpoint, up to permutation, by reciprocity. Put $`u_*=\min_{i\le n}u_i`$. Then

```math
               \det(EE^*)=(1+o(1))(\det C)^2.                       \tag{9}
```

Indeed the two diagonal blocks differ from $C$ entrywise by $`O(e^{-2mu_*}/u_*)`$, and each cross entry is at most $`m e^{-(m-1)u_*}`$ in magnitude. The inverse norm of $C$ is at most $\exp(O(d\ln d))$ by the cofactor bound on the full first $d$ columns at all conjugates and restriction to the contracting rows. By (2) the entrywise errors are smaller than $d^{-A d}$ for any fixed $A$ for all sufficiently large $d$ in terms of $A,a$, uniformly even for larger $m$ by monotonicity. Conjugating by the inverse square root of the block diagonal matrix thus gives an operator perturbation $o(1/d)$ of the identity, proving (9).

Expand each minor of $E$ in its first $n$ rows to get $\mathcal Z(E)\le\mathcal Z(B)^2$. Orthonormalize the rows of $E$ and complete to an orthonormal basis of the row space of $`V_m`$ over the complex numbers. The sum of the absolute maximal minors of the resulting matrix equals $`Z_m e^{-F_m}`$. Expanding in the first $h$ rows and using Cauchy–Schwarz and Cauchy–Binet for the remaining rows gives

```math
             Z_m e^{-F_m}
                 \le\frac{\mathcal Z(B)^2}{\sqrt{\det(EE^*)}}
                              \binom m{d-h}^{1/2}.
```

Each minor of the first $h$ rows is multiplied by at most the indicated factor from the sum on the complementary columns. Use (8), (9), $`W=2\sum_{i=1}^n\ln(1/u_i)`$ and $\ln\binom m{d-h}\le(d-h)\ln(m/d)+O(d)$. This gives the upper side of (1).
