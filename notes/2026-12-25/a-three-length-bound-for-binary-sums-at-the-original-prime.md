# A three-length bound for binary sums at the original prime

## A consequence for ordinary subset sums

Let $p>2^{N-1}$ be an odd prime and let $x$ have order at least $N$ modulo $p$. Use natural logarithms. Write

~~~math
    S_j=\ln\left|\sum_{i=0}^{j-1}\{0,x^i\}\right|,\qquad
    s_j=S_j/j,\qquad T_j=2S_j-S_{2j}.
~~~

Take $1\le m\le N$ such that all sums on the first $m$ powers with digits $0,\ldots,m^4$ are distinct. One can always take $m=1$. Put

~~~math
  t=N/m,\qquad L_0=\ln(2t),\qquad R=m t^{1/4}L_0^{3/4},
  \qquad \rho=(\ln L_0/L_0)^{3/7}.
~~~

Suppose $t$ is large and $S_N\le K R$ for fixed $K$. This is the range of the [fourth root lower bound](../2026-12-24/a-power-gain-for-dense-blocks-and-a-spacing-law-for-sparse-ones.md#power-growth-at-one-width). The [prefix bound (2)](the-binary-count-at-the-fourth-root-scale-and-on-masked-layers.md#the-prefix-estimate) gives $S_{\lceil R\rceil}\gg_K R\rho$ and $S_w\gg_K R$ once $w\ge R(L_0/\ln L_0)^3$.

**Corollary.** If in addition $S_{\lceil R\rceil}\le K R\rho$, then for every $\lceil R\rceil\le w\le N$,

~~~math
 \boxed{\displaystyle
             S_w\gg_K R\min\{1,\rho (w/R)^{1/5}\}.}                    \tag{1}
~~~

Thus under the extra hypothesis we have $S_w\asymp_K R$ already from $R(L_0/\ln L_0)^{15/7}$ onwards. For comparison, at $w$ of order $R(L_0/\ln L_0)^{15/7}$ the previous prefix estimate by itself gives a lower bound of order $R(\ln L_0/L_0)^{6/49}$.

The extra hypothesis about the prefix is essential to this deduction. The general result below treats any small prefix rate and uses the losses $T_j$ from joining consecutive blocks. It does not assume the existence of inputs realizing either of these small counts for unbounded $t$.

## A bound with three lengths

Suppose $s_N$ is sufficiently small and write

~~~math
       L=\ln(1/s_N),\qquad Z=\sqrt{\frac{mL}{s_N T_N}},
       \qquad X=mZL,\qquad B=X/\sqrt L .
~~~

Fix $\delta>0$ and assume $Z\ge e^{\delta L}$. Take $1\le v\le w\le N$ with $s_v$ sufficiently small, and put $\lambda=\ln(1/s_v)$, $\mu=\ln(1/s_w)$. Since $s_w\le 2s_v$ by subadditivity, $\mu\ge\lambda-\ln2$.

**Theorem.** All three losses $T_N,T_w,T_v$ are positive. There is a constant $c_\delta>0$ such that whenever $T_w<c_\delta X$,

~~~math
             \boxed{ T_v^2 T_w^4 s_w
                         \gg_\delta B^6 \lambda^2\mu .}               \tag{2}
~~~

If $s_w L\mu^2\le1$, then in the same range

~~~math
                     T_v^2 T_w^4 s_w
                         \gg_\delta B^6\lambda\mu^2 .                  \tag{3}
~~~

In particular, without any hypothesis on $T_w$,

~~~math
       S_w\gg_\delta X\min\left\{1,
        \left(\frac{w}{X}\frac{X^2}{S_v^2}
                      \frac{\lambda^2\mu}{L^3}\right)^{1/5}\right\}.
                                                                         \tag{4}
~~~

This follows since $0<T_j\le S_j$ at the three lengths. Under the extra rate condition in (3) one can use $\lambda\mu^2$ in (4).

## How many nontorsion roots must persist

For $j=v,w,N$ let $F_j$ be the primitive gcd of the relations in the greatest-rank minimizing lattice at price $\ln\sqrt2$, as in the [common lift](../2026-12-23/a-common-lift-through-the-saturation-width-from-two-ordinary-strides.md#choosing-the-recurrence-and-bounding-its-degree). All are monic integral with unit constant term. By [nesting under zero padding](../2026-12-24/two-separated-lengths-cannot-both-have-small-binary-counts.md#what-the-prime-lattice-gives-at-two-widths),

~~~math
                        F_N\mid F_w\mid F_v.
~~~

Take any irreducible factor of $F_N$ vanishing at $x$ modulo $p$ and let $\alpha$ be one of its roots. This is a nontorsion unit of [degree](../2026-12-24/a-power-gain-for-dense-blocks-and-a-spacing-law-for-sparse-ones.md#power-growth-at-one-width) $d\gg m$. For $m=1$ use $d\ge1$.

Let $D_j=\deg F_j$, let $f_j$ count its nontorsion roots with multiplicity and put $\ell_j=\ln(1/s_j)$. For any such polynomial $F$ let $t_h(F)$ denote the log Euclidean volume of the first $h-\deg F$ fitting coefficient shifts. We use the widths $b_j=\lfloor T_j/s_j\rfloor$. The [common lift estimates (1), (5)–(7)](../2026-12-23/a-common-lift-through-the-saturation-width-from-two-ordinary-strides.md#a-degree-bound-and-an-exact-range-for-all-coefficients) give

~~~math
 \begin{gathered}
    D_j\ell_j\ll T_j,\qquad 2D_j\le b_j\le j,\qquad b_j\asymp T_j/s_j,
    \qquad t_{b_j}(F_j)\ll T_j,
    \\ S_{b_j}(\alpha)\ll T_j,\qquad
    d\le f_j\ll T_j s_j^{1/3}/\ell_j .                                \tag{5}
 \end{gathered}
~~~

Indeed $D_j\ge d$ proves positivity and $T_j\le S_j$ gives the upper width bound. The linear part of the log volume is at most $b_j s_j$, and the excess is $O(T_j)$ already at $j$. The upper bound on $f_j$ uses the [total nontorsion estimate](../2026-12-24/the-total-nontorsion-degree-without-counting-heights.md#a-bound-for-the-entire-nontorsion-part) at width $b_j$.

At $N$ this implies $Z\ll s_N^{-1/3}$ and $T_N\gg X$. We claim that if $T_w<c_\delta X$ for small enough $c_\delta$ then

~~~math
                        f_w T_w\gg_\delta B^2 .                       \tag{6}
~~~

If $b_w\ge b_N$, then $T_w\gg T_N$ since $s_w\ge s_N/2$, which excludes this case. Otherwise apply the [squaring theorem (1)](forcing-nontorsion-roots-in-every-short-multiple-by-squaring.md#the-bound-on-the-short-polynomial) to $\alpha$ at $b_N$ with budget $C T_N$, and to the particular polynomial $F_w$ at $b_w$. Its parameters satisfy

~~~math
          L'=L+O(1),\qquad Z'\asymp Z\sqrt{d/m},\qquad
                         X'=dZ'L'\gg X .
~~~

The required exponent can be taken to be $\delta/2$. In its lower bound on $t_{b_w}(F_w)$ the entry $b_w$ is excluded by $T_w/b_w\ll s_w$ small enough, and $X'$ by $T_w<c_\delta X$. This proves (6). It concerns roots of the actual divisor of $F_v$, a fact the binary count alone does not supply.

## Using the surviving roots at the earlier length

Assume $T_w<c_\delta X$. If $b_v>b_w$, then $T_v\gg T_w$ since $s_w\le2s_v$. Combining (5) and (6) gives

~~~math
              T_w^2 s_w^{1/3}\gg_\delta B^2\mu .
~~~

Cubing proves both (2) and (3) in this case.

Now $b_v\le b_w$. Apply the [two-width inequalities (1)–(2)](../2026-12-24/a-two-width-bound-from-all-the-nontorsion-roots.md#the-inequality) to $F_w\mid F_v$ at $b_w,b_v$, with budgets $CT_w,CT_v$ and all $f_w$ nontorsion roots of the long polynomial. Write

~~~math
       U=\sqrt{b_w f_w\mu}/T_w\asymp\sqrt{f_w\mu/(s_w T_w)},\qquad
                         z=T_v/(f_w\lambda) .
~~~

The parameters in the cited inequalities are comparable to these since the logarithms change by $O(1)$. By (5) and divisibility, $z\gg1$. The sum of squared multiplicities of $F_v$ is $O(T_v/\lambda)$ by the [quadratic estimate (6)](../2026-12-18/a-quadratic-cost-for-repeated-roots-in-binary-return-lattices.md#iteration-with-several-marked-roots) at $b_v$. Thus the first inequality gives

~~~math
          \min\{U,U^2/z\}\ll\sqrt z+z\lambda/\mu\ll z .
~~~

It follows that $U\ll z$. Substitution, then (6), gives

~~~math
      T_v^2\gg \frac{f_w^3\lambda^2\mu}{s_w T_w}
              \gg_\delta\frac{B^6\lambda^2\mu}{s_w T_w^4}.
~~~

For (3), $U^2\gg_\delta \mu/(s_w L)$ by (6) and $T_w\ll X$. If $s_w L\mu^2\le1$ then $U\gg_\delta\mu^{3/2}$. The second two-width inequality gives

~~~math
 T_v\gg f_w\min\{U\mu,\ U\sqrt{\mu\lambda},\ U^{4/3}\lambda\}
                      \gg_\delta f_w U\sqrt{\mu\lambda}.
~~~

Substitution as above proves (3).

## The exponent at the fourth root scale

Under the hypotheses of (1), $S_N\asymp_K R$ by the [one-length estimate](../2026-12-24/a-power-gain-for-dense-blocks-and-a-spacing-law-for-sparse-ones.md#power-growth-at-one-width), with the same argument at $m=1$ using $d\ge1$. Thus $L\asymp L_0$. Since $mL\ll T_N s_N^{1/3}$ by (5), we have $T_N\asymp_K R$ as well. Hence

~~~math
        Z\asymp_K (t/L_0)^{1/4},\qquad X\asymp_K R .
~~~

One can take $\delta=1/5$ for large $t$. Set $v=\lceil R\rceil$. Then $s_v\ll_K \rho$ and $\mu\ge\lambda-\ln2\gg\ln L_0$. In (4) the quantity inside the fifth root is bounded below up to a constant depending on $K$ by

~~~math
        \frac{w}{R}\rho^{-2}(\ln L_0/L_0)^3
                        =\frac{w}{R}\rho^5 .
~~~

This proves (1). It limits how long the smaller counts can persist. A uniform positive lower bound for $S_N/N$ remains open.
