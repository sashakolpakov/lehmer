# One subset size throughout the angular cutoffs

For a unit of small positive log measure put $U=H^{-1/3}$. On every cycle from a sufficiently large multiple of $d/U$ through $2d$, we can test sets of the **same size** $m=\lceil C d/U\rceil$. At the largest cycle the score gains a factor of order $\ln U$. The determinant summing these tests uses only $m$ columns of the Fourier matrix, and the chord weights are raised to the small power $m/d$.

## The statement

Let $Q$ be the monic minimal polynomial of a nontorsion algebraic unit, $d=\deg Q$, $H=\ln M(Q)>0$. For an integer $p\ge3$ use the [direction counts and chords](one-chord-product-on-a-cycle-from-integer-counts-of-root-directions.md#counts-and-products) on $C_p$. Thus $N_a$ are the integer counts obtained by rounding the angles to the $1/p^2$ grid, splitting linearly to the $1/p$ grid and taking differences of cumulative floors. With $\zeta=e^{2\pi i/p}$ the chords are $D_{ab}=|\zeta^a-\zeta^b|$ off the diagonal and $D_{aa}=1/p$. For $S\subset C_p$ of size $m$ set
~~~math
 P_m(N,S)=\frac{\prod_{a,b\in S}D_{ab}^{\,d}}
                {\prod_{a\in C_p,\,b\in S}D_{ab}^{\,2mN_a}},
 \qquad J_m(N,S)=\frac{d}{2m^2}\ln P_m(N,S).
~~~

**Theorem.** There are absolute constants $C_0,A_0,c>0$ with the following property. For $H$ sufficiently small, at every pair of integers
~~~math
              C_0 d/U\le m,\qquad A_0 m\le p\le2d ,
~~~
some $m$-element subset satisfies
~~~math
        \boxed{\displaystyle J_m(N,S)\ge c d U(1+\ln(p/m)).}          \tag{1}
~~~
No primality condition or restriction on ratios of conjugates is needed.

In particular, for any fixed $C\ge C_0$ take $m=\lceil C d/U\rceil$. This works simultaneously for every $p$ in the stated range, with the subset allowed to change. At $p=2d$ the lower bound is $\gg dU\ln U$. Here $d/U\to\infty$ as $H\to0$ by the [degree-dependent lower bound for log measure](a-tauberian-test-using-only-the-first-bit-of-a-minimizing-ordinary-word.md#the-exact-series-and-its-error), so $m\sim C d/U$.

## Rounding with a prescribed number of sites

Let $p>2K$ with $K\ge1$. For arbitrary complex numbers $s_l$, put
~~~math
    w_l=1-l/(K+1),\quad \widehat y_l=p^{-1}\sum_a y_a e^{-2\pi i la/p},
 \qquad
 F(y)=\sum_{l=1}^K
      \frac{w_l\mathop{\mathrm{Re}}(s_l\overline{\widehat y_l})
                     -w_l^2|\widehat y_l|^2/2}{l}.
~~~
Given $b>d$, let $\mathcal C$ be the maximum of $F$ on $0\le y_a\le b$ of mean $d$. For any $1\le m\le p$ with $b'=pd/m\le b$, put $\gamma=(b'-d)/(b-d)$. Then
~~~math
 \boxed{\displaystyle
    \max_{|S|=m} F(b'1_S)
          \ge \gamma\mathcal C
                   -\frac{d^2}{m}\left(2\pi^2+\ln_+(K/m)\right).}      \tag{2}
~~~
Here $\ln_+ x=\max(0,\ln x)$. This improves the [rounding estimate (12)](a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#a-test-on-subsets-of-prescribed-size) when the cap is large relative to the mean.

Take an optimizer and set $y'=d+\gamma(y-d)$. It lies between zero and $b'$ and $F(y')\ge\gamma\mathcal C$ by concavity and $F(d)=0$. Round $q_a=y'_a/b'$ to zeros and ones while preserving the sum $m$. At each step take the first two fractional coordinates in the linear order $0,\ldots,p-1$. Move on the segment keeping their sum fixed and both coordinates in $[0,1]$. Randomly choose an endpoint with probabilities giving the current point as conditional mean. Each step leaves at least one fewer fractional coordinate, and the integral total rules out exactly one fractional coordinate. Write $Z_a=1_S(a)$ for the output.

We need two properties of this rounding.

* Every prefix has error at most one. Until it contains at most one fractional coordinate, all changes to it are internal and preserve its sum. Afterwards at most that one coordinate can change.
* The expectations are $\mathbb E Z_a=q_a$, and distinct coordinates have nonpositive covariance. In each step the conditional mean of a pair product is unchanged if at most one member moves. When both move, the product is concave along the segment, so its conditional mean cannot increase.

Put $e=b'Z-y'$. Since $\sum Z_a=m$ is fixed, the sum of the absolute covariances over ordered pairs including the diagonal is twice the sum of variances, at most $2m$. Therefore
~~~math
      \mathbb E|\widehat e_l|^2\le 2d^2/m .
~~~
For low frequencies, let $L_a=\sum_{i<a}(Z_i-q_i)$ with $L_0=L_p=0$. The transform of the first difference has multiplier $e^{2\pi i l/p}-1$. Using $|L_a|\le1$ and Parseval gives
~~~math
      \sum_{l=1}^K\frac{|\widehat e_l|^2}{l^2}
                       \le 4\pi^2 d^2/m^2 .
~~~
Through $l=m$ multiply this last estimate by $m$ to bound the sum with denominator $l$. Above $m$ apply the variance bound and $\sum_{m<l\le K}1/l\le\ln_+(K/m)$. All linear terms in $e$ have expectation zero, including the mixed quadratic term. This proves (2) by taking the expected objective.

## Choosing a width for each cutoff

Take the folded moments $s_l=\sum_i\bar x_i^l$, where $x_i$ is the root $\alpha_i$ inside the closed disk and $1/\bar\alpha_i$ otherwise. Let $A$ be the absolute integer in the [Tauberian cutoff theorem (2)](a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#the-finite-test). Take $A_0\ge A+2$ sufficiently large and put
~~~math
       K=\lfloor(p-1)/2\rfloor,\qquad b'=pd/m,\qquad
       b=\lceil b'\rceil,\qquad k=b-d,\qquad T=1+\ln(p/m).
~~~
Then $k\ge Ad$, $\ln(k/d)\asymp T$, $\gamma\ge1/2$ and $kd/(K+1)\ll d^2/m$. All constants here are independent of $C_0\ge1$.

Write $D(n)$ for the log volume of $n$ shifts of $Q$ and $E(n)=D(n)-nH$. Use the fine width
~~~math
              n=\lfloor c_1 d H^{-4/3}\ln(1/H)\rfloor
~~~
with a sufficiently small absolute $c_1>0$. The [fourth-root lower bound applied at this width](a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#a-necessary-signal-below-the-degree) gives $E(n)\gg dU\ln(1/H)$. Since $k\le 2dU+1$, we have $n\ge k$ eventually, and $\ln(n/d)\asymp\ln(1/H)$. The cutoff comparison yields
~~~math
     \mathcal C+d+\frac{kd}{K+1}
               \gg E(n)\frac{\ln(k/d)}{\ln(n/d)}
               \gg d U T .                                              \tag{3}
~~~
Thus by (2), for absolute constants $c_2,C_2>0$,
~~~math
      \max_{|S|=m} F(b'1_S)
             \ge c_2 dUT-C_2\left(d+\frac{d^2 T}{m}\right).            \tag{4}
~~~
The logarithm in the rounding error is at most $T$. This is where controlling the low frequencies by the prefix errors matters.

## Conversion to the chord product

For all $S$ of the prescribed size one has
~~~math
  |F(b'1_S)-J_m(N,S)|
     \ll \frac{pdH}{m}+\frac{d^2}{p}+\frac{d^2}{m}
                                   +d\sqrt{p/m}
     \ll \frac{d^2}{m}.                                                \tag{5}
~~~
Here are the details retaining the dependence on $m$. Write $V_a=(d/m)1_S(a)$ and use the kernels $W_1,W_2$ of the [chord comparison (5)–(7)](one-chord-product-on-a-cycle-from-integer-counts-of-root-directions.md#comparison-with-a-determinant-at-width-proportional-to-the-degree). With $\mu$ the folded measure the objective is
~~~math
   \sum_c V_c\int W_1(t-c/p)\,d\mu(t)
              -\tfrac12\sum_{a,c}V_a V_c W_2((a-c)/p).
~~~
The radial derivative of the Poisson smoothing of $W_1$ has grid mean absolute value at most one at every translate, by the Fejér kernel identity there. Removing the radii therefore costs at most $(pd/m)\sum_i |\ln|\alpha_i||=2pdH/m$. Rounding the angles to the $1/p^2$ grid costs $O(d^2/p)$ by $\lVert W_1'\rVert_\infty\ll K$. For each point the absolute interpolation errors over the $p$ translates sum to at most $\lVert W_1''\rVert_1/p=O(1)$ since the translated cells tile the circle. Multiplying by $d/m$ and summing over points gives $O(d^2/m)$.

For the prefix rounding of the counts, the unnormalized transform $R_l$ of the errors satisfies $\sum_{l=1}^K|R_l|^2/l^2\le4\pi^2$ as in the linked calculation. The squared norm of the unnormalized transform of $V$ is $pd^2/m$. Cauchy–Schwarz in the linear term gives error $O(d\sqrt{p/m})$. Finally, each of the two kernels differs from $-\ln D_{ac}$ on the grid by absolute row sum $O(1)$. The second mass in each pairing has maximum $d/m$ and the first mass totals $d$, giving error $O(d^2/m)$. After this replacement the expression is $J_m(N,S)$, proving the first bound of (5). The second uses $m\le p\le2d$ and $H\le1$.

Combining (4) and (5), take $C_0$ large enough to absorb the terms containing $d^2/m\le dU/C_0$. Then take $H$ small enough to absorb the term of order $d$. This proves (1), with the same conclusion for the maximum in (4).

## A fractional power of the weights

Use the positive weights $w(a)=\prod_c D_{ca}^{-2N_c}$ and let $X_m$ be the first $m$ columns of the normalized Fourier matrix on $C_p$. Cauchy–Binet gives the exact identity
~~~math
        Z_m=\det(X_m^*\mathop{\mathrm{diag}}(w(a)^{m/d})X_m)
                =\sum_{|S|=m} P_m(N,S)^{1/d}.
~~~
Indeed the squared determinant of the Fourier minor on $S$ equals $p^{-m}$ times the squared Vandermonde product. This is precisely the ordered chord product inside $S$, including its diagonal. Thus (1) gives
~~~math
     \boxed{\displaystyle
         \frac{\ln Z_m}{m}\ge 2c\,\frac{mU}{d}(1+\ln(p/m)).}           \tag{6}
~~~
For $m=\lceil Cd/U\rceil$ with fixed $C\ge C_0$, a uniform upper bound on $Z_m^{1/m}$ just at $p=2d$ would force a positive gap. Such an upper bound remains open.

There is also a consequence on the circle before the count rounding. At a subset realizing the lower bound in (4), convolve its sampled masses with the Fejér kernel of degree $K$. The resulting density $u$ has mass $d$ and $0\le u\le pd/m$. The linear term is the integral of $H-\ln|Q|$ against $u$ by the folded potential formula, and the quadratic penalty is nonnegative. Hence Jensen's inequality gives, for every $t>0$,
~~~math
      \int_0^1 |Q(e^{2\pi i x})|^{-t}\,dx
          \ge \frac{m}{p}\exp\big(t(c U T-H)\big),                    \tag{7}
~~~
after decreasing the absolute $c$ if necessary. For $p=2d$ and $m=\lceil C_0 d/U\rceil$, this forces the integral at $t=\lambda/U$ to grow at least as a positive power of $U$ for any sufficiently large fixed $\lambda$. In this last regime the integral is finite since $t<1$ eventually and the roots are simple.
