# The sharp coefficient-norm ratio for circle pairs

For $`r\ge1`$, let $`Q(X)=\prod_{j=1}^r(X^2-2c_jX+1)`$ with $`-1\le c_j\le1`$. Write $`L`$ for the sum of the absolute coefficients, and $`Q^{[2]}`$ for the monic polynomial whose roots are the squares of those of $`Q`$, with multiplicities. Then

~~~math
 1\ \le\ \frac{L(Q)^2}{L(Q^{[2]})}\ \le
 \ R_r=\frac12\prod_{j=0}^{r-1}
              \left(2+2\cos\frac{(2j+1)\pi}{4r}\right)^2 .
~~~

Both constants are sharp. For equality on the right, up to permutation and a simultaneous change of sign, the $`c_j`$ must be exactly the positive cosines in the product. In particular $`Q^{[2]}=X^{2r}+1`$. On the left $`Q=X^{2r}+1`$ is an equality example. For the four neutral pairs in the degree-ten benchmark this gives $`R_4\approx5821.902274`$.

## Recovering the ratio from evaluations off the circle

Put $`s_j=|c_j|`$ and $`A=Q^{[2]}`$. The triangle inequality gives $`L(Q)\le\prod_j(2+2s_j)`$. Write $`d\mu(t)=dt/(\pi\sqrt t(1+t))`$ on $`t>0`$. It is a probability measure, and for every $`s\ge0`$,

~~~math
               \int_0^\infty\log(t+s^2)\,d\mu(t)=2\log(1+s).
~~~

In fact $`t=w^2`$ changes the measure to $`(2/\pi)dw/(1+w^2)`$. At $`s=0`$ the integral vanishes by $`w\mapsto1/w`$. For $`s>0`$ its derivative is $`(4s/\pi)\int_0^\infty dw/((1+w^2)(s^2+w^2))=2/(1+s)`$ by partial fractions and continuity at one. The logarithmic singularity at zero is integrable, which gives continuity at $`s=0`$.

At each $`t>0`$ choose $`\lambda>1`$ by $`(\lambda+\lambda^{-1})/2=1+2t`$. Let $`T_r`$ denote the Chebyshev polynomial with $`T_r(\cosh u)=\cosh(ru)`$. Direct evaluation gives

~~~math
 4^r\prod_{j=1}^r(t+s_j^2)
     =\lambda^{-r}A(-\lambda)
     \le T_r(1+2t)\,L(A).
~~~

Indeed the factors of $`A`$ are $`X^2-2(2c_j^2-1)X+1`$. In the reciprocal polynomial $`A`$, the coefficients at $`r-k`$ and $`r+k`$ agree. Their combined contribution in absolute value to the normalized evaluation is at most their contribution to $`L(A)`$ times $`(\lambda^k+\lambda^{-k})/2`$. This is strictly smaller than $`T_r(1+2t)`$ for $`0\le k<r`$.

Integrate the logarithm. The factor $`4^r`$ exactly cancels the one in $`(\prod_j(2+2s_j))^2`$, giving

~~~math
      \frac{L(Q)^2}{L(A)}
           \le \exp\!\int_0^\infty\log T_r(1+2t)\,d\mu(t).
~~~

The integral converges since $`T_r`$ is a fixed polynomial. If $`c_j=\cos((2j+1)\pi/(4r))`$ for $`0\le j<r`$, the squared roots are precisely the roots of $`X^{2r}+1`$. The external evaluation is then an equality for every $`t>0`$. All the factors of $`Q`$ have alternating coefficient signs, so the triangle bound on $`L(Q)`$ is an equality as well. This evaluates the integral as $`\log R_r`$.

Conversely, if any interior coefficient of $`A`$ is nonzero, the strict factor inequality at that coefficient makes every external evaluation strict. Thus equality requires $`A=X^{2r}+1`$, which determines the multiset of $`s_j`$ as the displayed positive cosines. Equality in $`L(Q)\le\prod_j(2+2s_j)`$ then requires a common sign for all $`c_j`$, because the coefficient of $`X^{2r-1}`$ has absolute value $`2|\sum_j c_j|`$, strictly smaller than $`2\sum_j|c_j|`$ for mixed signs. Either common sign gives equality. Finally $`Q(X)Q(-X)=Q^{[2]}(X^2)`$ gives the lower bound by submultiplicativity, and at $`Q=X^{2r}+1`$ the two norms in the ratio are both four after squaring the numerator norm.

## What this gives at the negative cusp

Let $`\tau`$ be the degree-ten benchmark measure, let $`m=4096`$, and write $`g_j`$ for the log of the minimum degree-weighted Graeffe score at width $`j`$. Put $`v_n=2g_{mn}-g_{2mn}`$ and let $`S(t)`$ be the weighted mean of $`v_n`$ on odd $`n`$ with weights $`1/(e^{nt}+1)`$. In the no-drop case one has

~~~math
 S(t)\le 10\log2+\log R_4
       +2\log\frac{\tau^m+1}{\tau^m-1}\qquad(t>0).
~~~

The circle contribution $`10+(\log R_4)/\log2`$ is approximately $`22.507275`$ in base-two units. The bound sharpens the earlier $`24\log2`$ upper bound at every height. At a first drop of width $`D`$, the earlier lower bound still gives $`S(t)>49\log2`$ for $`0<t\le1/(8\lceil17D/(6m)\rceil)`$. [Level-two cusp statistic, benchmark identification and first-drop bounds](a-level-two-eisenstein-series-and-the-first-drop-at-minus-one.md#the-test-at-one-cusp)

Indeed with no drop the winner at every width involved is the degree-ten benchmark. Its powered polynomial at width $`mn`$ is $`(X^2-(T+T^{-1})X+1)Q_n(X)`$ with $`T=\tau^{mn}`$ and four unit-circle pairs in $`Q_n`$. For any $`Q`$, the norm of this product lies between $`(T+T^{-1}-2)L(Q)`$ and $`(T+T^{-1}+2)L(Q)`$ by the reverse and forward triangle inequalities. Apply these bounds at $`T`$ and $`T^2`$. In particular the ratio at the whole polynomial is at most $`R_4((T+1)/(T-1))^2`$. The degree weighting contributes the extra factor $`2^{10}`$, and the outer correction decreases with $`T`$.

These same estimates show that $`v_n-(10\log2+\log(L(Q_n)^2/L(Q_n^{[2]})))\to0`$ as $`n\to\infty`$. The four benchmark angles sampled at the odd multiples of $`m`$ are dense in the four-torus by their multiplicative independence modulo torsion. The norm ratio is a continuous function of the angles, with positive denominator. Consequently the exact set of limit points of the **individual** $`v_n`$ along odd $`n`$ is the full interval

~~~math
                   [\,10\log2,\ 10\log2+\log R_4\,].
~~~

The torus is connected and both extrema above are attained there. The averaged statistic $`S(t)`$ has its own single limit as $`t\downarrow0`$, given by the benchmark torus integral. The circle extremum gives a finite-height ceiling and leaves open the required sharp gap estimate for the unrestricted minima. [Benchmark angles and their independence](infinitely-many-radial-singularities-of-the-benchmark-graeffe-series.md#the-leading-coefficient-norm-as-a-function-on-a-torus)
