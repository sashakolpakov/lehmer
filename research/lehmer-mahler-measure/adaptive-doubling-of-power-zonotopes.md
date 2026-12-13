# Adaptive doubling of power zonotopes

Let $`P`$ be the monic minimal polynomial of an algebraic unit $`\alpha`$ of degree $`d`$. Write $`\rho_i=|\alpha_i|`$ for its conjugate moduli, with each complex embedding counted separately, $`H=\log M(P)`$ and $`\Delta=\mathop{\mathrm{disc}} P`$. In the integral power basis let $`Z_k`$ be the image of the centered unit cube under the matrix whose columns represent $`1,\alpha,\ldots,\alpha^{k-1}`$. Write $`V_k=\mathrm{vol}(Z_k)`$, so $`V_d=1`$. Define

```math
 U_k(t)=1+t+\cdots+t^{k-1},\qquad Q_k=\prod_{i=1}^d U_k(\rho_i).
```

For any chain of positive integer multiples $`k_0=k\ge d`$, $`k_{j+1}=m_jk_j`$, $`m_j\ge2`$, one has

```math
 \begin{aligned}
 E_j&=\log\frac{V_{k_{j+1}}}{V_{k_j}}
        -\log\frac{Q_{k_{j+1}}}{Q_{k_j}}\ge0,
 \\ \sum_{j\ge0}E_j
    &\le \log\frac{Q_k}{\sqrt{|\Delta|}\,V_k}
     \le d\log(2d)+(d-1)H-\tfrac12\log|\Delta|.
 \end{aligned}                                                        \tag{1}
```

In particular every doubling satisfies the radial lower bound $`V_{2k}/V_k\ge\prod_i(1+\rho_i^k)\ge M(P)^k`$. If $`H\le B`$, then on any dyadic chain **all but at most $`O_B(\log(2d))`$ levels** satisfy $`V_{2k_j}/V_{k_j}\le (2e)^d M(P)^{k_j}`$. Indeed a level outside this bound spends more than $`d`$ in (1). There is always such a width between any starting $`k\ge d`$ and $`k(2d)^{O_B(1)}`$. The primorial example below shows why some levels must be allowed when torsion is included. The limiting volume constant for a fixed source is studied separately. [Fixed-source volume and digit asymptotics](the-exact-volume-constant-and-missing-binary-words-at-a-salem-number.md)

## Lower bound from the conjugate moduli

Let $`C`$ be the power-basis matrix for multiplication by $`\alpha`$. For a full-dimensional convex body $`K`$, nonnegative integers $`a_l`$ and weights $`w_l\ge0`$,

```math
 \mathrm{vol}\left(\sum_l w_l C^{a_l}K\right)
       \ge \mathrm{vol}(K)\prod_{i=1}^d\sum_l w_l\rho_i^{a_l}.         \tag{2}
```

In embedding coordinates the real blocks of $`C`$ are similarities on lines and planes. Symmetrize each fiber parallel to one block into a centered interval or disk of the same length or area. This preserves volume and commutes with each $`C^a`$. By the Brunn–Minkowski inequality inside that block, the symmetrization of a Minkowski sum contains the sum of the symmetrized bodies. Apply the operation successively to all blocks. An earlier rotation invariance persists because later symmetrizations commute with it. The resulting body $`K'`$ is invariant under independent orthogonal transformations in the blocks. Given $`v\in K'`$, each summand $`C^{a_l}K'`$ therefore contains the vector obtained by scaling the blocks of $`v`$ by their respective $`\rho_i^{a_l}`$. Their weighted sum ranges over a block-diagonal image of $`K'`$ with determinant equal to the product in (2). The change of ambient coordinates cancels in the volume ratio. This convex-body case follows also from the continuous inequality for sums of simultaneously diagonalizable maps on compact sets. [Conlon and Lim, Theorem 3.1](https://arxiv.org/pdf/2508.18586#page=10) · [Krachun and Petrov, two-summand case](https://doi.org/10.2140/moscow.2023.12.117)

Now $`Z_{mk}=\sum_{l=0}^{m-1}C^{lk}Z_k`$. Applying (2) and $`U_{mk}(t)=U_k(t)U_m(t^k)`$ proves $`E_j\ge0`$.

## Upper bound and the total excess

The zonotope volume is the sum of the absolute determinants of its $`d`$-column minors. Evaluating the columns at all conjugates multiplies every determinant in absolute value by $`\sqrt{|\Delta|}`$, the absolute Vandermonde determinant. Expanding each resulting minor and dropping the distinctness condition on its exponent assignments gives

```math
                   \sqrt{|\Delta|}\,V_k\le Q_k.                        \tag{3}
```

Each assignment of distinct exponents occurs once before the condition is dropped. Thus $`V_{k_j}/Q_{k_j}`$ is nondecreasing along the chain and bounded above by $`1/\sqrt{|\Delta|}`$. Telescoping proves the first upper bound in (1).

There is a sharper computable bound when the radii are known. Write $`k=sd+r`$, $`0\le r<d`$, and put

```math
 W_k(t)=\frac{1+t^r}{2}\,U_s(t^d),\qquad
 \log\frac{Q_k}{\sqrt{|\Delta|}\,V_k}
 \le \sum_i\log\frac{U_k(\rho_i)}{W_k(\rho_i)}-\tfrac12\log|\Delta|.  \tag{4}
```

Indeed $`Z_k`$ contains a sum of half-weight $`d`$-column blocks starting at $`ld`$ and $`r+ld`$, $`0\le l<s`$. Each site has total weight at most one. Apply (2) with $`K=Z_d`$ to get $`V_k\ge\prod_i W_k(\rho_i)`$. For $`0<t\le1`$, the first $`sd`$ terms of $`U_k(t)`$ sum to at most $`dU_s(t^d)`$ and the last $`r`$ to at most $`dt^rU_s(t^d)`$. Also $`W_k(t)\ge1/2`$. Therefore

```math
 \frac{U_k(t)}{W_k(t)}\le2\min\left(d,\frac1{1-t}\right),\qquad
 \frac{U_k(1/t)}{W_k(1/t)}=t^{-(d-1)}\frac{U_k(t)}{W_k(t)}.
```

At $`t=1`$ the first expression is bounded by $`2d`$. Taking $`t_i=\exp(-|\log\rho_i|)`$ gives the last inequality in (1), with $`d\log(2d)`$ replaceable by $`\sum_i\log(2\min(d,(1-t_i)^{-1}))`$. At a particular doubling its exact radial contribution above $`kH`$ is $`\sum_i\log(1+t_i^k)`$.

## A cyclotomic obstruction at a single doubling

Take $`N=\prod_{q\le y}q`$ over primes, $`P=\Phi_N`$, $`d=\varphi(N)`$. At length $`N`$ the evaluation matrix consists of the $`d`$ primitive rows of the $`N`$-point Fourier matrix. Its Hermitian Gram matrix is $`NI_d`$. Cauchy–Binet and the comparison of the sum of absolute minors with their Euclidean norm give

```math
 V_N\ge\frac{N^{d/2}}{\sqrt{|\mathop{\mathrm{disc}}\Phi_N|}}
       =\exp\left(\frac d2\sum_{q\le y}\frac{\log q}{q-1}\right).
```

Here the last equality is the cyclotomic discriminant formula. Set $`J=\lceil\log_2(N/d)\rceil`$. Since $`V_d=1`$, $`V_{2^Jd}\ge V_N`$, and $`Q_n=n^d`$, at least one doubling from $`2^jd`$, $`0\le j<J`$, has radial excess at least

```math
 \frac dJ\left(\frac12\sum_{q\le y}\frac{\log q}{q-1}
                        -\log(2N/d)\right)
                 \gg d\frac{\log y}{\log\log y}.
```

Mertens' estimates give $`\sum_{q\le y}\log q/(q-1)=\log y+O(1)`$ and $`N/d\asymp\log y`$. Thus the pointwise $`e^{O(d)}M(P)^k`$ upper fails for irreducible cyclotomic polynomials even with $`H=0`$. This example leaves the pointwise question open for irreducible nontorsion units of bounded Mahler measure. [Cyclotomic discriminant formula](https://tlovering.wordpress.com/wp-content/uploads/2015/02/cyclotomic-fields-and-flt9.pdf#page=25) · [Mertens' estimates](https://terrytao.wordpress.com/2013/12/11/mertens-theorems/)

## Transfer to finite prime-field counts

Let $`x`$ be a root of $`P`$ modulo $`p`$. Write $`s_{u,D}(x)`$ for the number of distinct length-$`u`$ words with digits $`0,\ldots,D`$. Put $`R=\sum_j|P_j|`$ and assume $`D>R+2`$. For all widths through $`K`$ the finite and native digit partitions agree under the strict bound

```math
                    d\log(KD)+(K-1)H<\log p.                           \tag{5}
```

Indeed every native nonzero difference at these widths has absolute integer norm at most $`(KD)^d M(P)^{K-1}`$. Vanishing at $`x`$ would make this norm divisible by $`p`$, including at ramified primes. For $`2d\le u,v\le K`$ the native digit-volume comparison at the two endpoints gives

```math
 \left|\log\frac{s_{v,D}(x)}{s_{u,D}(x)}
              -\log\frac{V_v}{V_u}\right|
             \le d\log\frac{D+1}{D-R-2}.                              \tag{6}
```

Thus (1) applies to the *total* observed excess by using (6) just at the first and last widths. For an individual comparison the same right-hand side bounds its error. [Power-basis rounding and word volumes, inequality (5)](the-mahler-infimum-from-one-binary-list-in-a-prime-field.md#a-finite-test-and-its-degree-correction)

For example, in the finite test with $`k=t^2`$, $`D=4^t-1`$ and $`p>2^{4t^3}`$, a passing mark has $`d<t/2`$, $`H<\log2`$ and $`R\le 2^{t/2}t`$. For all large $`t`$, (5) still holds at $`K=2^{\lceil\log_2t\rceil}k\le2t^3`$. Among the $`\lceil\log_2t\rceil`$ consecutive doublings from $`k`$ at least one has $`E_j\le d\log2+O(d/\log t)`$ by (1). Its scalar count therefore grows by a factor between $`M(P)^{k_j}e^{-o(d)}`$ and $`M(P)^{k_j}\exp((2\log2+o(1))d)`$.
