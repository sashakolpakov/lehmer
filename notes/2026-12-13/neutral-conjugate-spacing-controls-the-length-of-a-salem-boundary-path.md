# Neutral conjugate spacing controls the length of a Salem boundary path

Let $`1<\beta<\sqrt 2`$ be Salem, $`d=\deg\beta`$, $`\lambda=\beta^{-1}`$ and $`S_n=\{\sum_{j<n}b_j\beta^j:b_j\in\{0,1\}\}`$, with $`j`$ starting at zero. Form the right boundary $`E_n=\{y\in S_n:y+1\notin S_n\}`$ with the directed steps $`\beta,\beta-1`$ between its vertices. Let $`L_n`$ be the largest number of edges in a path. There is an absolute $`C`$ such that

```math
L_n\le C\,\frac n{\sqrt d}
       \left(1+\frac{\ln(2d)}{\ln(1+n/d)}\right)^{1/2}
                        \qquad(n\ge d).                              \tag{1}
```

For $`n\le d`$ one has $`L_n\le1`$. In particular, for every $`\eta>0`$, the bound is $`C_\eta n/\sqrt d`$ at every width $`n\ge d^{1+\eta}`$, uniformly in the source. A path of length $`R`$ at these widths requires $`n\gg_\eta R\sqrt d`$. At $`n=\lceil\log_2 p\rceil\ge100d\ln(2d)`$ the estimate holds on the actual prime boundary graph at every reducing root, uniformly in the source. Indeed any difference of two native width-$`n`$ words with an additional step $`0,1,\beta,\beta-1`$ has absolute norm at most $`(n+3)^d\beta^n\lt 2^{n-1}\le p`$ when nonzero. This lifts the marked unit and boundary edges as well as the support. [Definition and transfer of the boundary graph](linear-sturmian-paths-on-the-right-boundary-of-ordinary-salem-sums.md)

The dependence on degree is sharp in the following stronger sense. If there is a sequence of Salem numbers $`\beta_j\longrightarrow1`$ of degrees $`d_j`$, then

```math
\lim_{j\to\infty}\sqrt{d_j}\liminf_{n\to\infty}L_n(\beta_j)/n
 =\lim_{j\to\infty}\sqrt{d_j}\limsup_{n\to\infty}L_n(\beta_j)/n
 =\frac1{\sqrt\pi}.                                                   \tag{2}
```

Both inner limits use the indicated source before passing to the next one. The estimate (1) has no such order-of-limits restriction.

## Enough neutral conjugates remain separated at a given width

Write $`u=d-2`$ and let $`v_1,\ldots,v_u`$ be all the neutral conjugates, including their complex conjugates. Since the absolute discriminant of the monic minimal polynomial $`P`$ is at least one, and the $`2d-3`$ unordered pairs involving a real root all have distance less than $`3`$,

```math
-\sum_{a\ne b}\ln|v_a-v_b|\le 2(2d-3)\ln3 .
```

Put $`r=1-1/d`$. The power series for $`-\ln|1-re^{it}|`$ gives $`\sum_{a,b}-\ln|1-rv_a\overline v_b|\ge0`$. Removing the diagonal gives $`\sum_{a\ne b}\ln|1-rv_a\overline v_b|\le u\ln d`$. Combining these inequalities with $`|1-rv_a\overline v_b|^2=(1-r)^2+r|v_a-v_b|^2`$ proves

```math
\sum_{a\ne b}\frac12\ln\left(1+\frac{(1-r)^2}{r|v_a-v_b|^2}\right)
                        \le C d\ln(2d).                                \tag{3}
```

The term $`-u(u-1)\ln(r)/2`$ absorbed on the right is $`O(d)`$. Hence the number of unordered pairs with chord distance at most $`1/(10n)`$ is at most $`Cd\ln(2d)/\ln(1+n/d)`$ when $`n\ge d`$. [Related smoothed discriminant estimate](../../solved-conjectures/research/lehmer-mahler-measure/two-moments-of-a-positive-salem-mixture-require-an-exponential-denominator.md#quantitative-angular-moments)

At least $`u/5`$ of the $`v_a`$ have $`|1-v_a|\ge1/2`$. Indeed $`|P(1)|\ge1`$ and $`(\beta-1)(1-\lambda)<1`$, so the product of $`|1-v_a|`$ exceeds one. The mean of $`|1-v_a|^2`$ is therefore at least one, and each term is at most four. On these good vertices put an edge for each close pair. A graph of $`V`$ vertices and $`e`$ edges has an independent set of size at least $`V^2/(V+2e)`$, by keeping vertices that are first among their neighbors and themselves in a random order. Thus we can choose

```math
m\gg\frac{d}{1+\ln(2d)/\ln(1+n/d)}
```

good roots with angular separations at least $`1/(20\pi n)`$ in turns.

A path of length $`L>0`$ has endpoint difference $`L\beta-k`$, $`0\le k\le L`$. It is simultaneously a polynomial $`F(\beta)`$ with $`n`$ signed digits in $`\{0,\pm1\}`$, by subtracting the two endpoint words. For a good root $`v`$ and $`a=k/L`$ we have $`|v-a|^2=(1-a)^2+a|v-1|^2\ge15/64`$. Thus each selected root satisfies $`|F(v)|^2\ge15L^2/64`$. For angles separated by $`\Delta`$ in turns the additive large sieve bounds the sum of squared evaluations of a width-$`n`$ polynomial by $`(n-1+\Delta^{-1})`$ times its squared coefficient norm. Here that norm is at most $`n`$ and $`\Delta^{-1}\le20\pi n`$. Summing gives $`mL^2\ll n^2`$ and hence (1). In fact, if the two chosen endpoint words differ in $`h`$ positions, their squared coefficient norm is exactly $`h`$, giving $`h\gg mL^2/n`$. At widths $`n\ge d^{1+\eta}`$, any path of length at least $`a n/\sqrt d`$ therefore forces Hamming distance at least $`c_\eta a^2n`$ between every pair of binary representations of its two endpoints. For $`n\le d`$, independence of $`1,\beta,\ldots,\beta^{d-1}`$ makes $`E_n`$ exactly the words whose constant digit is one. If $`n\ge2`$ the only possible edge increases the digit at exponent one from zero to one and cannot be repeated. At $`n=1`$ the boundary is a singleton. [Additive large sieve, Theorem 4.7](https://www.ams.org/bookstore/pspdf/gsm-163-prev.pdf)

## The directional constant at a fixed source

Take one $`\zeta_j`$ from each pair of neutral roots and put $`s=u/2`$, $`D=(\zeta_j-\lambda)_{j\le s}`$. In $`\mathbb C^s`$ use the real Euclidean inner product. Let $`U_j`$ be independent uniform unit phases and let $`Z`$ be the symmetric convex body with support function $`h_Z(w)=\frac12\mathbb E|\langle w,U\rangle|`$. At every fixed source,

```math
\limsup_{n\to\infty}\frac{L_n}{n}
       \le\frac{\mathbb E|\langle D,U\rangle|}{\|D\|^2}.                \tag{4}
```

Indeed both contracting endpoint coordinates are in $`[0,T]`$, $`T=(1-\lambda)^{-1}`$, so $`|L\lambda-k|\le T`$. The neutral endpoint difference is $`LD+O_\beta(1)`$ in Euclidean norm. On projecting the signed-word difference on $`D`$, its absolute value is at most $`\sum_{i<n}|\langle D,(\zeta_j^i)_j\rangle|`$. These powers are equidistributed on the full phase torus. In any multiplicative relation equal to one, send one chosen $`\zeta_j`$ to $`\beta`$ by a field automorphism of the splitting field. Its inverse is absent, so all the other selected images have modulus one. Taking absolute values gives zero exponent at that position, proving the character criterion. Dividing the projection bound by $`n`$ proves (4).

For each integer $`k\ge2`$ satisfying $`\beta^k<\sqrt2`$ there is also the lower bound

```math
\liminf_{n\to\infty}\frac{L_n}{n}
       \ge \frac{1-1/k}{\sqrt\pi\,\|D\|}.                              \tag{5}
```

We give the construction because the points on a right boundary can lie very close to the contracting endpoint. The existing native interior theorem fills every order point in any compact subset of $`(0,T)^2\times\mathop{\mathrm{int}}((1-1/k)Z)`$ after normalizing the real coordinates as $`(y_-,\lambda^{n-1}y_+)`$ and the neutrals by $`n`$. The cited theorem uses centered exponents. Multiplication by the appropriate power of $`\beta`$ gives ordinary exponents and rotates each neutral coordinate separately. The body $`Z`$ is invariant under all such rotations. By Sawa's sharp Steinhaus inequality and rotation invariance, $`h_Z(w)\ge\|w\|/(2\sqrt\pi)`$, so the open ball of radius $`R=(1-1/k)/(2\sqrt\pi)`$ belongs to the interior of the body used here. [Native interior theorem, equation (2)](../../solved-conjectures/research/lehmer-mahler-measure/how-many-order-points-inside-the-salem-binary-zonotope-are-represented.md) · [Sawa, Theorem A](https://doi.org/10.4064/sm-81-1-107-126)

Fix $`0<b<2R/\|D\|`$ and $`L=\lfloor bn\rfloor`$. Choose an order point $`y`$ with $`\lambda^{n-1}y_+\in[T/4,T/2]`$, $`y_-\in[T-3/4,T-1/2]`$ and normalized neutral vector within a small fixed radius of $`-bD/2`$. Choose the radius strictly smaller than $`(R-b\|D\|/2)/3`$. With $`T_n=T(1-\lambda^n)`$, additionally require $`\{T_n-y_--t\lambda\}>n^{-2}`$ for all $`0\le t\le L`$. Such a point exists for all sufficiently large $`n`$. Centering the order lattice at exponent $`\lfloor(n-1)/2\rfloor`$ gives normalized fundamental cells with both real widths $`O_\beta(\beta^{-n/2})`$ and neutral diameter $`O_\beta(1/n)`$. The prescribed product has positive volume. The $`O_\beta(n)`$ excluded contracting intervals and cells intersecting them occupy total volume $`O_\beta(n(n^{-2}+\beta^{-n/2}))=o(1)`$ there. The centering rotates the neutral ball center, which does not affect this estimate.

Form $`y_t=y+t\beta+\lfloor T_n-y_--t\lambda\rfloor`$ for $`0\le t\le L`$. Its neutral vector divided by $`n`$ stays strictly inside the radius-$`R`$ ball by a fixed margin since its displacement is $`tD/n+O_\beta(1/n)`$. Its normalized expanding coordinate remains in a fixed compact subinterval of $`(0,T)`$. Its contracting coordinate $`x`$ lies in $`[T_n-1,T-n^{-2}]`$. If $`x>T-\delta`$ for a small fixed $`\delta>0`$, prescribe $`j`$ initial one bits, with $`j`$ minimal such that $`\beta^j(T-x)\ge\delta`$. This makes $`j=O_\beta(\ln n)`$, and after subtraction and division by $`\beta^j`$ the contracting target is in $`[T-\beta\delta,T-\delta]`$. Otherwise take $`j=0`$. For $`\delta`$ sufficiently small both cases leave the low real target in a fixed compact interior interval. The normalized high real target changes by $`O_\beta(\beta^{j-n})`$. The neutral coordinates rotate, and their normalized norm changes by $`O_\beta((\ln n)/n)`$ when the core width is changed from $`n`$ to $`n-j`$. The core is again an order point since $`\beta`$ is a unit. The native interior theorem at width $`n-j`$ now represents it. Thus every $`y_t`$ belongs to $`S_n`$, while $`y_t+1`$ exceeds the finite scalar cap $`T_n`$. The consecutive $`y_t`$ form a path in $`E_n`$, giving (5) on letting $`b`$ increase to its endpoint.

## The near-one limit

If $`\beta\to1`$ the degrees tend to infinity, since only finitely many monic integer polynomials have bounded degree and bounded Mahler measure. The neutral-root mean $`u^{-1}\sum_a v_a=o(1)`$. For a direct estimate, the same smoothed logarithmic energy as in (3) gives $`\sum_{m\ge1}r^m|\sum_a v_a^m|^2/m=O(d\ln(2d))`$, by adding the diagonal to the off-diagonal bound. Taking $`m=1`$ suffices. Therefore

```math
\|D\|^2=s(1+\lambda^2)-\lambda\sum_a v_a\sim d .
```

Since $`|D_j|\le2`$, the independent centered real terms $`\Re(\overline D_jU_j)`$ have total variance $`\|D\|^2/2`$ and each is bounded. The Lindeberg central limit theorem and uniform integrability by the second-moment bound give $`\mathbb E|\langle D,U\rangle|\sim\|D\|/\sqrt\pi`$. In (5) choose $`k=\lceil\ln(\sqrt2)/\ln\beta\rceil-1`$, which tends to infinity. Equations (4) and (5) now give (2).

The graph spectrum records the same constant. With edge weights $`1/2`$ the largest boundary eigenvalue is $`\cos(\pi/(L_n+2))`$. On any such near-one sequence, the limit inferior and limit superior in $`n`$ of $`n^2(1-\lambda_{\max})/d`$, followed by the source limit, both equal $`\pi^3/2`$. A degree-free lower bound on the path fraction would contradict (1) at polynomial widths. The available native lower bound has the degree dependence in (5), which is consistent with arbitrarily small $`\ln\beta`$.
