# Additive doubling and one almost invariant set

## The finite question

**Is there an absolute $c>0$ such that the following holds?** For every sufficiently large integer $m$, and every sufficiently large prime $p$ depending on $m$, choose any $`x\in\mathbb F_p^\times`$ of order greater than $\sqrt p$ and any $`W\subset\mathbb F_p`$ of size $\lfloor\sqrt p\rfloor$. Then

~~~math
    \boxed{\displaystyle
       |W\cap xW|\ge(1-1/m)|W|
                \quad\Longrightarrow\quad
       |W+W|\ge e^{cm}|W|.}                                         \tag{1}
~~~

Here $xW$ is a multiplicative dilate and $W+W$ is the ordinary sumset. There are no assumptions about the form of $W$. The order of the quantifiers excludes taking $m$ large after fixing $p$.

**Theorem.** This is equivalent to uniform exponential growth of ordinary binary subset sums. Arbitrarily large $m$ in place of every sufficiently large $m$ suffice. In either test one may impose also $`\mathop{\mathrm{ord}}_p(x)\le(p-1)/2`$ and discard a vanishing proportion of primes in each dyadic interval at each fixed $m$.

Write $`k_m`$ for the lower limit as $p\to\infty$ of the minimum of $`\ln(|W+W|/|W|)`$ under the hypotheses, taking the empty minimum as infinity. Let $h$ be the infimum of the positive log Mahler measures of algebraic units. We prove

~~~math
             \boxed{\displaystyle
     \lim_{m\to\infty} k_m/m=h,\qquad
     k_m\ge (m-1)h-\ln m\quad(m\ge2).}                               \tag{2}
~~~

If $h$ is attained, then $`k_m=mh-\ln m+O(1)`$. In all cases,

~~~math
       \boxed{\displaystyle k_m\ge
          \left(\frac94-o(1)\right)m
                          \left(\frac{\ln\ln m}{\ln m}\right)^3 .}    \tag{3}
~~~

The target in (1) is a positive constant in place of this decreasing rate. The [binary growth equivalence](abel-averages-of-four-dilates-in-prime-cycles.md#one-family-attaining-all-the-coefficients) identifies that target with the original question.

## A pointwise overlap estimate at every fixed lag

We first prove a more general assertion. Consider any sequence with $`|W|\to\infty`$, $`|W|/p\to0`$, $`\mathop{\mathrm{ord}}_p(x)\to\infty`$, and

~~~math
       |W+W|/|W|\to K<\infty,\qquad
       \liminf\max_b |W\cap(xW+b)|/|W|>0.
~~~

On a subsequence there is a single nonzero nontorsion algebraic number $\alpha$ reducing to $x$. Write $d=\deg\alpha$, $`u_i=\ln|\alpha_i|`$ for the log moduli of its conjugates, and $H$ for its log Mahler measure, including the leading coefficient of the primitive minimal polynomial. Define

~~~math
              f_\alpha(r)=rH+\sum_i\ln(1+e^{-r|u_i|}),\quad r\ge0.
~~~

We have

~~~math
       \boxed{\displaystyle
            d\le\lfloor\log_2 K\rfloor,\qquad
            \limsup\max_b\frac{|W\cap(x^r W+b)|}{|W|}
                              \le K e^{-f_\alpha(r)}\quad(r\ge1).}     \tag{4}
~~~

Each integer lag is fixed before passing to the upper limit on this same subsequence. The estimate uses the original doubling constant with exponent one. Taking a power of $\alpha$ may lower its degree.

First $`|W+xW|=O(|W|)`$. Indeed take $U\subset W$ with $xU+b\subset W$ of size comparable to $`|W|`$ and use

~~~math
              |W+xW|\le |W-xU|\,|xU+xW|/|U|
                         \le |W-W|\,|W+W|/|U|.
~~~

Here $`|W-W|\le |W+W|^2/|W|`$ by Ruzsa's triangle inequality. Now use the [simultaneous lifting argument](abel-averages-of-four-dilates-in-prime-cycles.md#simultaneous-lifting-to-one-number-field). In the covering step apply the integer additive hull theorem to **two copies of the rectified $W$**. For any $K'$ strictly between $K$ and $`2^{\lfloor\log_2 K\rfloor+1}`$, this gives rank at most $`\lfloor\log_2 K\rfloor`$ eventually. The subsequent argument uses only boundedness of $`|W+xW|/|W|`$ to represent the action, yielding the degree bound and a fixed $\alpha$. The lift preserves any fixed list of sums of signed dilates on all subsets of $W$, since it is given by an injective map with the required equalities on individual elements.

Fix $r\ge1$ and pass further to a subsequence realizing a positive upper limit $\delta$ in (4). Take $U\subset W$ with $x^r U+b\subset W$ and $`|U|/|W|\to\delta`$. We have

~~~math
        |U+x^rU|\le |W+W|,\qquad |U+xU|\le |W+xW|=O(|U|).
~~~

The lift $V$ of $U$ in $\mathbb Q(\alpha)$ therefore has $`|V+\alpha V|=O(|V|)`$. By the [cyclic carry lemma](cyclic-carry-for-a-dilate-in-a-proper-subfield.md) at $\beta=\alpha^r$,

~~~math
   \frac{K}{\delta}\ge\liminf\frac{|V+\alpha^r V|}{|V|}
              \ge (N\mathfrak d)^r\prod_i(1+e^{ru_i})
              =e^{f_\alpha(r)} ,
~~~

where $\mathfrak d$ is the denominator ideal of $\alpha$ in this field. Its norm is the positive leading coefficient of the primitive minimal polynomial. The point of the lemma is that the product retains all $d$ factors even when there are repeated values of $`\alpha_i^r`$. This proves (4).

## The lower bound from successive overlaps

In the problem (1) we have $`|W\cap x^rW|\ge(1-r/m)|W|`$ for $`r<m`$, by the triangle inequality for symmetric difference. Apply (4) on a subsequence achieving $`k_m`$ if finite. We get for one fixed $\alpha$ and every $`1\le r<m`$

~~~math
               k_m\ge f_\alpha(r)+\ln(1-r/m)
                          \ge rH+\ln(1-r/m).                         \tag{5}
~~~

The same argument works for any one affine map $w\mapsto xw+b$ using its iterates. At $r=m-1$ we get the lower bound in (2), since nonunits have $H\ge\ln2>h$.

Define the finite score

~~~math
                     b_m=\min_\alpha f_\alpha(m)
~~~

over nontorsion algebraic units. For a unit, $`f_\alpha(v)=\sum_i\ln(1+e^{v u_i})`$ by the formula above. Since $`\sum_i u_i=0`$, we have $`d\ln2\le f_\alpha(v)\le vH+d\ln2`$ and $`0\le f_\alpha'(v)\le H`$ for $v\ge0$. A single competitor bounds both degree and measure, leaving finitely many polynomials. The real root of $T^3-T-1$ gives $`b_m\le m\ln(4/3)+3\ln2`$ as in the [four-summand score](abel-averages-of-four-dilates-in-prime-cycles.md#exact-formulas-and-a-tauberian-comparison). For all large $m$, (5) therefore implies

~~~math
                       k_m\ge b_m-\ln m-1/2 .                        \tag{6}
~~~

Indeed $H\ge1/2$ suffices directly at $r=m-1$. Otherwise $\alpha$ is a unit and $`f_\alpha(m-1)\ge f_\alpha(m)-1/2`$.

## A construction of the required size

Fix $m\ge2$ and a nontorsion unit $\alpha$ with $`H<1/2`$. At a positive fraction of primes at every large bit length the [prime ideal argument with a square root adjoined](recovering-the-collision-radius-at-the-full-prime-width.md#keeping-the-probability-after-reduction) gives a reduction $x$ in the smaller order interval. Put

~~~math
          n=\lfloor\sqrt p\rfloor,\qquad L=\lfloor n/m\rfloor,
                          \qquad q=n-mL .
~~~

Use the real embedding space of $\mathbb Z[\alpha]$, with a centered interval in each real coordinate and a centered disc in each complex plane. Let $D$ be the product with radii one. Take $L$ lattice points in $R D$ where $R$ is chosen so that the total number available is $(1+o(1))L$ and $`R\asymp_\alpha L^{1/d}`$. Indeed if $c$ is the volume of $D$ divided by the lattice covolume, take $`R=(L/c)^{1/d}+C_\alpha`$ with $`C_\alpha`$ larger than the diameter of a fixed fundamental cell. Reduction is injective here because each nonzero difference has absolute norm at most $`(2R)^d=O_\alpha(L)<p`$. Denote the reduced set of $L$ points by $V$.

For every fixed integer $0\le r\le m$, counting lattice points in the product of radii $`R(1+e^{ru_i})`$ gives

~~~math
                   |V+x^rV|\le (1+o(1))L e^{f_\alpha(r)}.            \tag{7}
~~~

This uses one radius per complex plane with its volume factor counted twice. Reduction can only decrease the sumset size.

Choose a translate $V+a$ such that $x^i(V+a)$ for $0\le i\le m$ are pairwise disjoint. Each pair of levels forbids at most $L^2$ values of $a$, since the powers are distinct. The total number forbidden is at most

~~~math
                     \binom{m+1}{2} L^2\le \frac{m+1}{2m}p\lt p.
~~~

Take the first $m$ whole levels and $q$ points from level $m$, possible for large $p$ because $`q<m`$ and $L\to\infty$. Their union $W$ has size exactly $n$. Every point after the first level has a predecessor in $W$, giving $`|W\cap xW|\ge n-L\ge(1-1/m)n`$. For each pair of levels their sum is contained in a translate and dilate of $`V+x^{|i-l|} V`$. Thus (7) yields

~~~math
         \boxed{\displaystyle
                  k_m\le
                     \ln\left(\frac1m\sum_{i,l=0}^{m}
                                  e^{f_\alpha(|i-l|)}\right).}       \tag{8}
~~~

With $\alpha$ fixed and $m\to\infty$, use $`f_\alpha(r)\le rH+d\ln2`$. There are at most $2(s+1)$ ordered pairs of levels at separation $m-s$, so

~~~math
                k_m\le mH-\ln m+d\ln2+\ln\frac{2}{(1-e^{-H})^2}.
~~~

Take the upper limit after division by $m$, then let $H$ decrease to $h$. If the infimum is attained use that unit directly. This proves (2) and its assertion on attainment. The same construction gives the upper bound after discarding a vanishing fraction of primes, and the lower bound applied to every sequence with bounded doubling.

## Comparing the two finite costs

We can track the logarithmic correction even if the infimum is never attained. Write $`\lambda_m=(\ln\ln m/\ln m)^3`$. Then

~~~math
        \boxed{\displaystyle
          b_m-\ln b_m-O(1)\le k_m\le b_m-\ln m+
                             4\ln(1/\lambda_m)+O(1).}                \tag{9}
~~~

In particular $`k_m=b_m-\ln m+O(\ln\ln m)`$. For a minimizer of $`b_m`$, we have $`H\le b_m/m<1/2`$ and $`d\le b_m/\ln2<m`$ for all large $m$. The [degree bound (3)](the-second-term-in-the-fourth-root-bound.md) gives $`H\ge(9/4-o(1))\lambda_m`$. Indeed on any subsequence with $H\to0$ the degrees tend to infinity and $(\ln\ln d)/\ln d$ is eventually decreasing. Hence $`b_m\ge(9/4-o(1))m\lambda_m`$. Together with (6) this proves (3).

For the lower bound in (9) suppose $`k_m\le b_m`$ and use the lift of (5). Its $H$ is at most $`(b_m+\ln m)/(m-1)\le2b_m/m`$ and below $1/2$ eventually, by the cubic competitor. Put $`s=\lceil m/b_m\rceil`$, so $`s<m`$ and $sH=O(1)$. At $r=m-s$ use $`f_\alpha(r)\ge f_\alpha(m)-sH\ge b_m-O(1)`$ in (5). This proves the lower bound.

For the upper bound use the unit minimizing $`b_m`$ in (8). Write $`z_i=|u_i|/2`$, so $`\sum_i z_i=H`$ and $`f_\alpha(v)=d\ln2+\sum_i\ln\cosh(vz_i)`$. For $y\ge0$ we have $\tanh y\ge y/(1+y)$, giving $\ln\cosh y\ge y^2/(2(1+y))$ by integration. Thus

~~~math
              b_m-f_\alpha(0)\ge
                 \frac{m^2 H^2}{2(d+mH)}\gg m\lambda_m^2
~~~

by Cauchy's inequality. Convexity puts $`f_\alpha(m-s)`$ below the chord joining the endpoints, hence below $`b_m-c s\lambda_m^2`$ for $0\le s\le m$ with $c>0$ absolute. Consequently the sum in (8) is at most $`2e^{b_m}(1-e^{-c\lambda_m^2})^{-2}`$. This proves (9).

In particular a hypothetical sublinear sequence of minimum log doubling constants would have to respect (3) and (9). A bound $`k_m\gg m`$ on even one unbounded sequence is the outstanding issue.

## Matching the cost up to an absolute constant

One can replace the logarithmic uncertainty in (9) by an absolute constant by using the radial part of the score. For a nontorsion unit put

~~~math
      L_\alpha=f_\alpha(m)-d\ln2
                  =\sum_i\ln\cosh(mu_i/2),\qquad
      b_m^*=\min_\alpha\big(f_\alpha(m)-\ln(1+L_\alpha)\big).
~~~

The minimum is finite and attained. Indeed each candidate equals $`d\ln2+L_\alpha-\ln(1+L_\alpha)`$, so any fixed upper bound bounds both $d$ and $`L_\alpha`$, and hence $`mH\le f_\alpha(m)`$. We have

~~~math
                  \boxed{\displaystyle |k_m-b_m^*|\le\ln 10}              \tag{10}
~~~

for all sufficiently large $m$. The lower bound follows from the freedom to choose the lag in (5). The upper bound uses overlapping dilates of a centered product of intervals and discs. Here the overlap reduces both the number of points in the set and the volume needed to contain the sumset.

For all sufficiently large $m$ the minimizing unit for $`b_m^*`$ has $`H<1/2`$. Indeed $`L_\alpha\le f_\alpha(m)`$ and the function $u-\ln(1+u)$ increases for $u\ge0$, so $H\ge1/2$ would give at least $m/2-\ln(1+m/2)$, above the cubic competitor. Likewise the lift for $`k_m`$ in (5) has $`H<1/2`$ eventually by (2) and (5). For this lift write $`f=f_\alpha`$ and $`L=L_\alpha`$. Since $y\tanh y\le2\ln\cosh y$ for $y\ge0$ by differentiation, we have $m f'(m)\le 2L$. Take

~~~math
          s=\left\lceil\frac{m}{1+2L}\right\rceil,\qquad r=m-s .
~~~

Then $f(m)-f(r)\le s f'(m)\le1+H$ by convexity and $f'(m)\le H$. Equation (5) holds also for $r=0$ by the degree bound. It gives

~~~math
       k_m\ge f(m)-1-H-\ln(1+2L)
              \ge b_m^*-1-H-\ln2 .                                  \tag{11}
~~~

For the upper bound use a minimizing unit for $`b_m^*`$. Keep the notation $f,L$ for its data. In the real embedding space let $B$ be the product of intervals $[-1,1]$ and closed unit discs, with one disc per complex pair. Write $T^v$ for the positive coordinate dilations by $`e^{vu_i}`$ for real $v$, acting equally on the two dimensions of each complex pair. Multiplication by $\alpha$ sends every $T^v B$ onto $T^{v+1}B$. These maps preserve volume because $`\sum_i u_i=0`$. Write $`|\cdot|`$ for volume in this construction. Put

~~~math
          M=m-1,\qquad W_*=\bigcup_{i=0}^M T^iB,\qquad
                       \delta=\frac{|B\setminus TB|}{|B|}=1-e^{-H}.
~~~

For any point, the set of real $v$ for which it belongs to $T^v B$ is an interval, by the coordinate inequalities. Hence each successive box contributes exactly $`\delta |B|`$ new volume, since overlap with the past equals overlap with the immediate predecessor. Thus

~~~math
       |W_*|=(1+M\delta)|B|,\qquad
         \frac{|W_*\setminus\alpha W_*|}{|W_*|}
                      =\frac{\delta}{1+M\delta}<\frac1m.             \tag{12}
~~~

To count the sumset let $`Z_r`$ be the product with radii $`2\cosh(ru_i/2)`$. These products are nested with increasing $r\ge0$ and have volume $`e^{f(r)}|B|`$. The exact identity

~~~math
                T^iB+T^lB=T^{(i+l)/2} Z_{|i-l|}
~~~

follows by adding the radii. For each midpoint $v=(i+l)/2$, keep only the largest value of $`|i-l|`$, namely $r(v)=2\min(v,M-v)$. Traverse the midpoints outward from the center $M/2$ on each side, treating integer midpoints and half-integer midpoints separately. There are at most four initial bodies, of volume at most $`e^{f(m)}|B|`$ each. At each further step $v$ the preceding body contains $`T^{v\pm1} Z_{r(v)}`$, since its separation was larger. Thus the added volume is at most $`\delta e^{f(r(v))}|B|`$, by commuting the coordinate dilations and using (12) for a single box in either direction.

Each separation occurs at most twice. The chord bound $f(r)\le f(m)-(1-r/m)L$ and a geometric sum give

~~~math
       |W_*+W_*|\le |B| e^{f(m)}
                            \left(4+\frac{4m\delta}{1+L}\right).
~~~

Indeed the sum of $\exp(-s L/m)$ over $1\le s\le m$ is at most $m\min(1,1/L)\le 2m/(1+L)$. Now $L\le mH$ by $`\ln\cosh y\le |y|`$, while $\delta\ge H/(1+H)$. Consequently $1+L\le(1+H)(1+M\delta)$. Also $m\delta\le 1+M\delta$. Dividing by the exact volume in (12) proves

~~~math
           \frac{|W_*+W_*|}{|W_*|}\le
              (4(1+H)+4)\frac{e^{f(m)}}{1+L}
                      \le 10\frac{e^{f(m)}}{1+L}.                  \tag{13}
~~~

Finally use the same prime reductions as before, with $m,\alpha$ fixed. Scale $`W_*`$ by $R$ so its volume divided by the covolume of $\mathbb Z[\alpha]$ is $n(1+n^{-1/(2d)})$ with $n=\lfloor\sqrt p\rfloor$. Each product and each intersection of products has lattice count equal to its scaled volume divided by the covolume, up to $`O_{\alpha,m}(1+R^{d-1})`$ by thickening the boundary by a fundamental cell. Inclusion-exclusion gives the same estimate for the finite unions defining the set, its intersection with $`\alpha W_*`$ and its sumset. We have $`R\asymp_{\alpha,m}n^{1/d}`$, so there are at least $n$ lattice points and the excess is $o(n)$. Multiplication by $\alpha$ preserves the lattice, and nonzero differences on the original scaled union have absolute norm $`O_{\alpha,m}(R^d)<p`$, giving injectivity on reduction. Keep exactly $n$ points. Removing $o(n)$ points costs at most twice that many points in the overlap, absorbed by the strict margin at the fixed input in (12). The sumset only shrinks. This transfers (13) to the prime field. Together with (11) and $1+1/2+\ln2<\ln10$, this proves (10).

The correction in (10) measures how much the two-set count can gain by overlapping successive images. It leaves the same open linear lower bound for $`k_m`$.
