# Finite trace bounds for the convolution determinant of a monic integer polynomial

Let $`P`$ be any monic integer polynomial of degree $`d\ge1`$ and logarithmic Mahler measure $`H=\ln M(P)`$. For $`m=d+k`$ let $`A_m`$ be the integral matrix of the first $`m`$ powers of the class of $`T`$ in the power basis of $`O=\mathbb Z[T]/(P)`$, let $`T_k(P)`$ have as columns the coefficient vectors of $`P,TP,\ldots,T^{k-1}P`$ and put $`D_k(P)=\det(T_k(P)^*T_k(P))`$. Throughout, $`k`$ is finite. In the real vector space of the power basis write $`K_m`$ for the number of order points in the zonotope of the $`m`$ columns. At $`1\le k\le C d`$ one has
```math
 \ln(K_m/2^m)=\tfrac12\ln D_k(P)+O_C(d).
```
Indeed the complementary maximal minors of $`A_m`$ and $`T_k(P)`$ agree in absolute value. Their rows and columns respectively span orthogonal complements, and the first power-basis minor and its complementary bottom triangular minor both have determinant one. This proves $`D_k(P)=\det(A_m A_m^*)`$ by Cauchy–Binet. The largest minor bounds $`K_m`$ below by its index. The power-basis fundamental-cell upper bound and the zonotope volume formula give $`K_m\le2^d \sum_J|\det(A_m)_J|`$. Cauchy–Schwarz gives the logarithmic assertion. The complementary-minor calculation also appears in [the short-recurrence bound](../research/lehmer-mahler-measure/how-the-length-of-a-nearly-lossless-channel-bounds-its-whole-recurrence.md).

List the complex roots $`\alpha_i`$ with multiplicity. Put $`b_i=1/\overline{\alpha_i}`$ when $`|\alpha_i|>1`$, and $`b_i=\alpha_i`$ otherwise. Write $`p_j=\sum_i b_i^j`$. For any $`0\lt\rho\lt1`$ and any positive integers $`J,t`$ with $`Jt\le k`$,
```math
 2kH+\ln\!\left(\frac{1}{t!}
       \left(\sum_{j=1}^J\frac{|p_j|^2}{j}\right)^t\right)
 \le\ln D_k(P)\le 2kH-kd\ln\rho+
       \sum_{j\ge1}\frac{\rho^{2j}}j |p_j|^2 .                         \tag{1}
```
The lower estimate can also use zero instead of the logarithmic term.

## Finite identities and truncation

On the unit circle, $`|P|`$ equals $`e^H`$ times the absolute value of the monic polynomial with roots $`b_i`$. The convolution Gram is the Gram of the monomials of degrees below $`k`$ for the weight $`|P|^2`$ on the circle, with normalized Haar measure. For distinct complex numbers $`a_i`$ the complementary minors above, now taken over the complex numbers, give the identity
```math
 D_k\left(\prod_i(T-a_i)\right)
    =\sum_{\lambda_1\le k,\ \ell(\lambda)\le d}|s_\lambda(a)|^2 .
```
Here $`s_\lambda`$ is the Schur polynomial given by the quotient of its alternant by the ordinary Vandermonde. Evaluating the power basis at the nodes multiplies the remainder matrix by the ordinary Vandermonde. Each maximal minor of the remainder matrix is therefore the corresponding generalized Vandermonde determinant divided by the ordinary one. The strictly increasing column indices selected from $`0,\ldots,d+k-1`$ index exactly these partitions. The identity holds at repeated roots by polynomial continuity.

For $`|a_i|\le1`$ and $`0\le x\lt1`$, infinite Cauchy–Binet applied to the monomial matrix on $`\sqrt x\,a_i`$, followed by the ordinary Cauchy determinant on the geometric kernel, gives
```math
 \sum_{\ell(\lambda)\le d}x^{|\lambda|}|s_\lambda(a)|^2
 =\prod_{i,h}(1-xa_i\overline a_h)^{-1}
 =\exp\left(\sum_{j\ge1}\frac{x^j}{j}\left|\sum_i a_i^j\right|^2\right).
```
Finite truncation and an increasing limit justify the first sum, and coincident nodes follow by continuity of each homogeneous coefficient. All power-series coefficients are nonnegative. Partitions of total size at most $`k`$ obey the rectangle cutoff. In the last exponential keep the term with exactly $`t`$ factors from indices $`j\le J`$. Its total degree is at most $`Jt`$. Summing its coefficients gives the lower estimate in (1).

For the upper use $`|1-\overline a z|\le\rho^{-1/2}|1-\rho\overline a z|`$ for $`|a|\le1`$ and $`|z|=1`$, by squaring. Comparison of Gram matrices costs $`\rho^{-kd}`$ in determinant. For the roots $`\rho b_i`$ enlarge the finite rectangle to the entire sum and apply the identity at $`x=\rho^2`$. This proves (1).

At $`k=d`$, if $`D_d(P)\le e^{L d}`$, take $`t=\lfloor d/J\rfloor`$ in (1). For each $`1\le J\le d`$ this gives the necessary joint bound
```math
 \sum_{j=1}^J \frac{|p_j|^2}{j}\le\frac{d}{J}e^{2LJ}.                  \tag{2}
```
Indeed $`t!\le t^t`$ and $`d/t\le2J`$. For every $`j\ge1`$ the ordinary integral power sum satisfies
```math
 \left|\sum_i\alpha_i^j-p_j\right|\le2\sinh(jH).                    \tag{3}
```
Indeed, write each expanding root as $`\alpha_i=e^{h_i}u_i`$ with $`h_i>0`$ and $`|u_i|=1`$. Its contribution is $`2 u_i^j\sinh(jh_i)`$. Since $`\sinh(v+w)\ge\sinh v+\sinh w`$ for nonnegative $`v,w`$, the triangle inequality gives (3), including the empty sum. Newton's identities show that the sum of the original powers is an integer also at repeated roots. Thus every fixed initial integral trace is $`O_{L,j}(\sqrt d)`$ along a sequence with bounded normalized determinant and $`H\to0`$. Conversely if the smoothed trace energy in (1) at $`\rho=e^{-1/d}`$ is $`O(d)`$ and $`H=O(1)`$, then $`D_k(P)\le e^{O_C(d)}`$ throughout $`k\le Cd`$.

For the original binary support $`S_m`$ in $`O`$, the first $`d`$ powers are independent, so $`2^d\le|S_m|\le2^m`$. The opening estimate therefore also gives $`\ln(K_m/|S_m|)=\tfrac12\ln D_k(P)+O_C(d)`$ for $`1\le k\le Cd`$. The spectral-tail occupancy estimate gives in addition the exact upper bound $`K_m/|S_m|\le\sqrt{D_k(P)}`$ by deletion and contraction of the column list, and bounds that determinant at every real threshold. Both comparisons use the order $`\mathbb Z[T]/(P)`$ even for reducible or non-squarefree $`P`$.

## A spectral tail bound for the actual binary occupancy

Let $`P`$ be any monic integer polynomial of degree $`d\ge1`$ and take binary subset sums $`S_m`$ of the first $`m`$ powers of $`T`$ in $`O=\mathbb Z[T]/(P)`$. Write $`K_m`$ for the number of order points in their closed zonotope, using the integral power basis. For $`m\ge d`$ put $`k=m-d`$. At every real threshold $`a`$ we have

```math
 0\le\ln\frac{K_m}{|S_m|}
 \le ka+m\int_0^1\bigl(\ln|P(e^{2\pi it})|-a\bigr)_+\,dt.              \tag{12}
```

Taking the infimum selects the upper $`k/m`$ fraction of the logarithmic spectrum, with an appropriate fraction of any tied level. In particular, taking $`a=0`$ gives a loss at most $`m\lambda(P)`$, where $`\lambda(P)=\int_0^1\ln^+|P(e^{2\pi it})|\,dt`$ and $`\ln^+x=\max(0,\ln x)`$. At $`m\le d`$ every order point is a binary sum.

To control the actual finite support, first consider any integer matrix $`A`$ of full row rank $`d`$. For each rationally independent subset $`I`$ of its column list let $`\mu(I)`$ be the index of the subgroup generated by $`I`$ in its saturation in $`\mathbb Z^d`$. The empty subset has index one. The zonotope Ehrhart formula gives $`K=\sum_I\mu(I)`$. The binary support has at least as many elements as the number of independent subsets. To see this, delete a nonzero column $`v`$ and project the remaining columns to the real quotient by its line. Adding $`v`$ increases the cardinality in each nonempty projected fiber by at least one, as translation moves a maximal point of that finite fiber to a new position. Induction now counts the independent subsets omitting $`v`$ by deletion and those containing it by contraction. A zero column can be deleted. Each independent $`I`$ extends to a full column basis over $`\mathbb Q`$ whose absolute determinant is a multiple of $`\mu(I)`$, by taking an integral basis adapted to its saturated span. Thus $`K/|S|`$ is at most the largest absolute full minor. [D’Adderio and Moci, Theorem 3.1 and its second proof](https://arxiv.org/pdf/1102.0135).

For the power matrix $`A`$, an integral basis of the kernel consists of the coefficient columns of $`P,TP,\ldots,T^{k-1}P`$. Write $`U`$ for this $`m`$ by $`k`$ matrix. Its maximal minors and the complementary maximal minors of $`A`$ agree up to sign. Indeed the two rational spaces are orthogonal complements, and the identity minor on the first $`d`$ power columns and the complementary triangular minor of the monic shifts both have determinant one. Consequently $`K_m/|S_m|\le\det(U^*U)^{1/2}`$ by Cauchy–Binet, including $`k=0`$ with the empty determinant equal to one.

For $`|w|=1`$, multiplication by $`T`$ modulo $`T^m-w`$ is a unitary cyclic shift $`C_w`$ on the complex coefficient space. Its eigenvalues are the $`m`$ roots of $`w`$. The first $`k`$ columns of $`P(C_w)`$ are exactly $`U`$ since their degrees stay below $`m`$. Their volume is bounded by the operator norm on the $`k`$th exterior power, the product of the $`k`$ largest singular values. Unitary diagonalization gives the complete list $`|P(z)|`$ for $`z^m=w`$. The sum of the largest $`k`$ logarithms is at most $`ka+\sum_{z^m=w}(\ln|P(z)|-a)_+`$. Averaging in the phase of $`w`$ proves (12). The finitely many grids meeting a zero may be omitted.

One can use large presenting polynomials without paying their coefficient norm directly. For any nonzero polynomial $`G`$ let $`E(G)=\int_0^1\ln^+(|G(e^{2\pi it})|/M(G))\,dt`$. The normalized logarithm has mean zero, so its positive and negative parts have the same integral. For any factorization $`F=PR`$ this gives

```math
 \lambda(P)\le \ln M(P)+E(F)+E(R),\qquad
 E(G)\le\tfrac12\ln\!\left(1+\frac{\|G\|_2^2}{M(G)^2}\right).          \tag{13}
```

The first bound follows by subtracting the normalized logarithms and using $`M(P)\ge1`$. The second uses $`\ln^+y\le\tfrac12\ln(1+y^2)`$, Jensen and Parseval, with $`\|G\|_2`$ the Euclidean coefficient norm. Bounded $`M(P)`$ and bounded ratios $`\|F\|_2/M(F)`$ and $`\|R\|_2/M(R)`$ therefore give occupied fraction at least $`e^{-Cm}`$ at every width, independently of the cofactor degree or multiplicity. For example these ratios are bounded when both $`F`$ and $`R`$ have bounded coefficients, $`M(P)`$ is bounded and $`M(F)\gg\sqrt{1+\deg F}`$ with a fixed positive implied constant. Uniform control of $`\lambda(P)`$ for arbitrary small Salem sources remains open here.
