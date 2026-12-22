# A summable degree cost at the minimum shift determinant

## A finite minimization at each width

For a monic integer polynomial $F$ with unit constant term write $`d_F=\deg F`$, $`H_F=\ln M(F)`$, and

~~~math
 f_F(n)=\tfrac12\ln\det\mathrm{Gram}(F,TF,\ldots,T^{n-1}F),
                 \qquad E_F(n)=f_F(n)-nH_F.
~~~

The vectors are coefficient vectors. Call $F$ eligible if it has a nontorsion root. For $n\ge2$ let

~~~math
        t(n)=\min_{F\ {\rm eligible},\ d_F\le n} f_F(n)/n .
~~~

This minimum is finite and attained. A fixed eligible quadratic gives a trial. Jensen on the successive orthogonal distances gives $`f_F(n)\ge nH_F`$ and $`E_F(n)`$ is nondecreasing and concave starting at zero, since one can shift the preceding approximation forward. A bound on $`H_F`$ bounds the integer coefficients at each fixed degree. Thus only finitely many trials are needed, and one can compare their integer Gram determinants directly.

The sequence $t(n)$ is nonincreasing and its limit is the infimum of the positive log measures of algebraic units. Indeed $`f_F(n)/n`$ decreases to $`H_F`$ for each fixed $F$, by the [width estimate (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) which gives $`E_F(n)=O_F(\ln n)`$. Taking the infimum over eligible products gives the same infimum as over nontorsion irreducibles by additivity.

**Theorem.** Let $G$ be any minimizer at $n$ and put

~~~math
         t=t(n),\quad h=H_G,\quad Y=n(t-h),\quad
                      D=d_G,\quad\ell=\ln(1/t).
~~~

For some absolute $\delta>0$ and all sufficiently small $t$,

~~~math
       \boxed{\displaystyle
         D\ell\ll t^\delta Y
                     \ll t^\delta n(t(n)-t(2n)).}                   \tag{1}
~~~

This requires no hypothesis on smaller measures in the field of any root. There is also a version for [near minima with a specified error](#a-comparison-allowing-errors).

For ordinary subsets of the first $n$ powers at **any** nontorsion root of $G$, write $`S_n`$ for log support and $`W_n`$ for Shannon entropy. These can also be taken at any root modulo any prime. For every fixed $A\ge0$ the bounds below hold even with independent uniform digits through $\lfloor t^{-A}\rfloor$ starting at zero, with $A=0$ giving ordinary subsets.

~~~math
 \begin{aligned}
      W_n&\le nt+O_A(t^\delta Y),
      \\ S_n&\le nt+O_A\left(t^\delta Y
                        \left(1+\frac{\ln(nt/Y)}\ell\right)\right).
 \end{aligned}                                                       \tag{2}
~~~

The first estimate holds also for collision entropy, which is at most Shannon entropy by Jensen. For ordinary support the extra logarithm matters if the excess is very small. The [dyadic consequences](#what-is-summable) track both errors.

## A comparison allowing errors

We first prove the degree estimate under the [abstract hypotheses (1)](injectivity-at-power-sized-primes-for-global-minima.md#the-criterion-at-the-original-width). Thus $t\to0$, $`0<h=H_G<t`$, $Y=n(t-h)$, $D\ell\ll Y$, and for every eligible $F$ of degree at most $D$,

~~~math
      E_G(n)\le Y+O(D+t^{0.03}Y),\qquad
      E_F(n)\ge n(t-H_F)-O(D+t^{0.03}Y).
~~~

Suppose $D\ell\ge t^{0.01}Y$, since otherwise the first bound of (1) holds already with exponent $0.01$. Put $Q=t^{-1/4}$ and take the $m\asymp Q/\ell$ primes in $[Q,4Q)$, using the [elementary prime bounds](../2026-12-18/a-positive-power-of-the-width-per-degree-in-ordinary-binary-growth.md#the-index-forced-by-the-selected-prime-strides). By the [injectivity theorem](injectivity-at-power-sized-primes-for-global-minima.md#the-criterion-at-the-original-width) each such power is injective on the distinct nontorsion roots of $G$.

At each $q$ there is a nontorsion root $`z_q`$ such that $`z_q^q`$ has just one positive entry in the combined sorted list for the inputs $G$ at all $m$ primes. In this list one sorts the multiplicities of $z$ in $G$ over all pairs $(r,z)$ with $z^r=y$ at each $y$. To see the claim fix one nontorsion root $`z_0`$. Write $\mathfrak h$ for absolute logarithmic height. Among nontorsion roots with $`\mathfrak h(z)/\mathfrak h(z_0)`$ rational, maximize the $q$-adic valuation of this ratio. If $`z_q^q=w^r`$ for a different selected prime $r$, then $`\mathfrak h(w)=q\mathfrak h(z_q)/r`$, contradicting maximality. At the same prime use injectivity. This is the [unique output argument](../2026-12-21/the-global-binary-minima-agree-to-first-order.md#one-sparse-output-at-every-prime).

Use the capped maximum $`\mathcal L_F(n)`$ of [forward decay (1)–(4)](forward-decay-with-unequal-widths.md#a-cut-retaining-the-marked-root) and put

~~~math
   \Lambda=\min_{F\mid G,\ F\ {\rm eligible}}\mathcal L_F(n).
~~~

Since $`H_F\le h`$ for these divisors,

~~~math
        0\le\mathcal L_G(n)-\Lambda\ll D+t^{0.03}Y.
~~~

Apply forward decay with $a=0.04$, $b=0.08$, size $Y$ and $\xi=O(D/Y+t^{0.03})$. We spell out two changes in that proof.

* At each rank $j\ge2$ the output polynomial $`A_j`$ misses $`z_q^q`$ for every $q$. Thus $`S_q'=G/R_q`$, where $`R_q=\gcd(G,A_j(T^q))`$, contains $`z_q`$. The argument uses a marked root only to ensure $`\mathcal L_{S_q'}(n)\ge\Lambda`$ before (8). This holds with our definition even when the root depends on $q$.
* The size in that proof may be any $Y\le nt$ with $D\ll Y/\ell$ and $`E_G(n)\ll Y`$. Indeed the width and sorting estimates (5)–(7) there use $D\ll nt/\ell$ and $h\le t$. The sum of initial costs is $O(mY)$, and $m\Lambda=O(mY)$. In the resultant error one has $mQD/n\ll\sqrt t$ and $`m^2QDt\ll\sqrt t\,mY`$. Thus (8)–(9) and the contraction apply with $\Gamma=mY$ throughout.

At the resulting rank $j\le t^{-0.08}$ the block estimate on divisors and forward decay give, for some absolute $\kappa>0$,

~~~math
         \ell\sum_q d_{R_q}\ll \sum_q E_{R_q}(n)
                \ll m(D+(t^{0.03}+t^\kappa)Y).                       \tag{3}
~~~

The list of the residual $`S_q'`$ has fewer than $j$ nonconstant outputs, because at each image one subtracts the $`j`$th multiplicity from all entries with a floor at zero. Each output divides the lcm of the first powered layers of $G$ at the $m$ primes. Use the [successive resultant inequality (2)](../2026-12-18/a-fourth-root-bound-from-successive-resultants-at-prime-strides.md#the-degree-of-the-union-of-the-powered-roots) on $G$ at $v=\lceil Y/t\rceil\le n$. Then $`f_G(v)\le vh+E_G(n)=O(Y)`$ and $v/Q\gg Yt^{-3/4}$. Thus the lcm has degree $O(\sqrt m Y/\ell)$. Sorting preserves total degree, giving

~~~math
               \ell\sum_q d_{S_q'}\ll j\sqrt m Y\ll t^{0.03}mY .
~~~

Add (3) and divide by $m$. The term $O(D)$ is absorbed on the left in $D\ell$. This proves $D\ell\ll t^\delta Y$ with $\delta=\min(0.01,\kappa)$ also accounting for the case excluded initially.

## At a minimizing polynomial

For a minimizer of $`f_G(n)`$ we have $`Y=E_G(n)`$ and the lower comparison is immediate. We justify $D\ell\ll Y$ without assuming an initial degree saving. At $n+D$ positions the [disjoint block bound (6)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#a-bound-for-the-slope-at-the-original-width) gives

~~~math
               nt=f_G(n)\ge(D/2)\ln\lfloor(n+D)/D\rfloor.
~~~

Indeed successive blocks of $D$ powers are integral bases of the quotient by $G$ since the constant coefficient is a unit. Since $D\le n$, this first gives $D\ll nt$. Now take $k=\lfloor t^{-1/2}\rfloor$ blocks, fitting within $n$ positions. By monotonicity

~~~math
           Y\ge E_G((k-1)D)\ge (D/2)\ln k-kDh\gg D\ell .
~~~

In particular $`h<t`$. The abstract argument proves the first inequality in (1). By the width bound (7)–(8) cited above and $\ln(n/D)\gg\ell$,

~~~math
        E_G(2n)\le Y+O(D+Y/\ell)=(1+o(1))Y.
~~~

The trial $G$ at $2n$ gives $t(2n)\le h+(1+o(1))Y/(2n)$. This proves the second inequality in (1).

For (2) take the fitting shift lattice in $n$ positions. It has log covolume $`f_G(n-D)\le nt`$, codimension $D$ and is saturated by monic division. The [entropy projection argument](../2026-12-20/random-binary-masks-recover-the-lattice-cost-for-every-list.md#the-deterministic-side) gives $`W_n\le nt+O(D\ln(b+1))`$ for digits through $b$. Indeed after projection and uniform cell noise the trace of the covariance is at most $(b^2+1)D$. The Gaussian entropy bound then gives the stated error. The [projected cube estimate (9)](a-power-comparison-of-ordinary-and-collision-counts.md#comparing-the-two-counts-at-the-original-reading) gives

~~~math
       S_n\le nt+D\ln(b+1)+\tfrac12\ln\binom nD ,
~~~

since the enlarged zonotope in that proof is $(b+1)K$. These estimates apply to all the stated readings because each shift is a relation. Now $`\ln(b+1)=O_A(\ell)`$ and $y\ln(en/y)$ is increasing through $n$. Substituting the upper bound $C t^\delta Y/\ell$ for $D$ proves (2).

## What is summable

Suppose $t(n)\to0$. Take $`n_j=2^j`$, $`t_j=t(n_j)`$, and any minimizing polynomial $`G_j`$. Denote the corresponding parameters by $`h_j,Y_j,D_j,\ell_j`$ and put $`x_j=Y_j/(n_j t_j)`$. Start all sums at a sufficiently large fixed index. For every $`0\le\eta<\delta`$,

~~~math
     \boxed{\displaystyle
        \sum_j\frac{D_j\ell_j}{n_j t_j^{1+\eta}}<\infty .}           \tag{4}
~~~

Indeed (1) bounds the summand by a constant times
$`t_j^{\delta-\eta-1}(t_j-t_{j+1})`$, whose sum is bounded by the integral of $x^{\delta-\eta-1}$ down to zero. Thus for any indicated choice of readings and digits in (2),

~~~math
 \begin{aligned}
   \sum_j\frac{(W_{n_j}-n_jt_j)_+}{n_jt_j^{1+\eta}}&<\infty,
   \\ \sum_j\frac{(S_{n_j}-n_jt_j)_+}{n_jt_j^{1+\eta}\ln(j+1)}&<\infty .
 \end{aligned}                                                       \tag{5}
~~~

For the second bound, $`t_j^{\delta-\eta}x_j`$ is summable by the same integral argument. When $`x_j\ge j^{-2}`$ we have $`\ln(1/x_j)\le2\ln j`$. Otherwise use $`x_j\ln(1/x_j)\le2j^{-2}\ln j`$ for large $j$. This proves (5). If the digits may be increased further, (4) even allows $`b_j=\lfloor \exp(t_j^{-\eta}\ell_j)\rfloor`$ in both sums in (5) with denominator exponent $1$ instead of $1+\eta$, by the projection estimates.

In particular with fixed $A$ and $`0<z<1`$,

~~~math
    \sum_j z^j\,\frac{(S_{n_j}-n_jt_j)_+}{n_jt_j^{1+\eta}}
                          =o\left(\ln\frac1{1-z}\right)
                                  \qquad(z\uparrow1).
~~~

To see this, $z^j\ln(j+1)=O(1+\ln(1/(1-z)))$ uniformly in $j$ by $z^j\le e^{-(1-z)j}$. Divide by the logarithm and apply dominated convergence using (5).

## The remaining series

There is an exact distinction between the degree error and the excess itself. In the small-rate regime,

~~~math
       1-\frac{t_j}{t_{j-1}}\le x_j
                         \ll 1-\frac{t_{j+1}}{t_j}.                  \tag{6}
~~~

For the left inequality, $`D_j\le n_j/2`$ eventually. Use $`G_j`$ at the previous width and monotonicity of the excess to get $`t_{j-1}\le h_j+2Y_j/n_j=t_j(1+x_j)`$. The right inequality is (1).

Thus if the gap fails, the series $`\sum_j x_j z^j`$ is unbounded as $z\uparrow1$. Indeed a finite sum of relative drops would make the product of the successive ratios positive. Conversely, fix a sufficiently small absolute cutoff $`t_0`$ for (1) and set $`x_j=0`$ at indices with $`t_j>t_0`$. If the gap holds, the right side of (6) is summable, so this Abel series is bounded. The nonnegative coefficients make boundedness equivalent to ordinary summability.

The power saving establishes (4) even in the divergent case of (6). It does not establish summability of $`x_j`$. In particular the one-sided count estimates cannot replace the excess in this last test.
