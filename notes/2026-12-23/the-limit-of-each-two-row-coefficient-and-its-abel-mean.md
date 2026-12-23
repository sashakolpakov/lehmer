# The limit of each two-row coefficient and its Abel mean

The largest inverse expansion ratio in the [two-row prime window](counting-zeros-of-a-polynomial-of-two-row-ratios.md#finite-coefficients-and-two-choices-of-averaging) has a limit at every stride. Each positive limit is attained by a fixed algebraic unit and is a ratio of two counting constants. The limits define **one entire function**. Its zeros have an absolutely convergent product, and a real integral recovers the sum of their inverse powers in modulus with an absolute error tending to zero.

## The prime coefficients

Let $m\ge1$ and $Q\ge2$ be integers. Use all $2Qm$-bit primes $p$ and all $x$ in the multiplicative group of the prime field with
$`\sqrt p<\mathop{\mathrm{ord}}_p(x)\le(p-1)/2`$. Put

~~~math
 B=\sum_{j=0}^{m-1}\{0,x^{Qj}\},\qquad
 S=\ln|B|,\qquad T=\ln\frac{|B+xB|}{|B|},\qquad
 b_{m,Q}=\max_{m/200\le S\lt m/100} e^{-T},
~~~

where an empty maximum is zero. Write $`H_*`$ for the infimum of log Mahler measures of nontorsion algebraic units.

For each $Q$ take the class $`\mathcal U_Q`$ of nontorsion algebraic units $\alpha$, up to conjugacy, with

~~~math
 \theta=\alpha^Q,\qquad \mathbb Q(\theta)=\mathbb Q(\alpha),\qquad
              1/200\le H=\ln M(\theta)=Q\ln M(\alpha)<1/100 .
~~~

Use the alphabets $`D_0=\{0,1\}`$ and $`D_1=\{0,1\}+\{0,\alpha\}`$ and let $`A_m(D)=\sum_{j<m}\theta^j D`$ with $j$ starting at zero. Denote the number of neutral conjugates of $\theta$ by $b$, counting both members of each complex pair. For these two alphabets set

~~~math
          C(D)=\lim_{m\to\infty}
                    \frac{|A_m(D)|}{e^{(m-1)H}m^b},\qquad
          c_Q(\alpha)=\frac{C(D_0)}{C(D_1)} .
~~~

Both constants exist and are positive. For $b>0$ the [volume limit](a-volume-limit-for-binary-sums-with-neutral-conjugates.md#the-counting-theorem) gives

~~~math
           C(D)=\frac{|E_-(D)|\,|E_+(D)|\,|K(D)|}
                          {\mathop{\mathrm{covol}}(L_D)},
           \qquad L_{D_0}=\mathbb Z[\theta],\quad
           L_{D_1}=L_{D_0}+\alpha L_{D_0},
~~~

where the first two volumes are those of the contracting and reversed expanding endpoints, and the last is the volume of the limiting neutral body. For $b=0$ use the [hyperbolic count (3)](residue-saturation-of-every-long-binary-row.md#hyperbolic-units-and-each-fixed-modulus), multiplying its constant by $e^H$ to match the normalization.

We have

~~~math
 \boxed{\displaystyle
    \lim_{m\to\infty} b_{m,Q}
       =b_Q:=\max\big(\{0\}\cup\{c_Q(\alpha):\alpha\in\mathcal U_Q\}\big),
    \qquad b_Q>0\ \Longleftrightarrow\ QH_*<1/100 .}                \tag{1}
~~~

The maximum above any positive cutoff involves only finitely many units. The convergence to $`b_Q`$ and that of the ordinary Abel means

~~~math
           B_Q(r)=(1-r)\sum_{m\ge1}r^{m-1}b_{m,Q},
                      \qquad 0\lt r<1,
~~~

as $r\uparrow1$ are both uniform in $Q$ in absolute error.

## Passing in both directions

Fix $`\alpha\in\mathcal U_Q`$. For every sufficiently large $m$ an [eligible reduction](../2026-12-21/recovering-the-collision-radius-at-the-full-prime-width.md#keeping-the-probability-after-reduction) of $\alpha$ exists at a prime of the prescribed length. This uses $`2\ln M(\alpha)<1`$. Both rows lie in the binary length-$`Qm`$ word at $\alpha$, meaning that their joint positions $Qj,Qj+1$ are distinct and below $Qm$. A nonzero difference has log absolute norm at most $`mH+d\ln(Qm)<\ln p`$, with $d=\deg\alpha$. Thus the two counts survive exactly. We have $S/m\to H$, and $S\ge mH$ by the [binary volume estimate (5)](../2026-12-21/an-exact-abel-bound-for-scalar-weighted-subset-sums.md#counting-prefixes-by-volume-with-an-endpoint-gain), so the lower endpoint causes no loss. This proves $`\liminf_m b_{m,Q}\ge c_Q(\alpha)`$.

The [index and embedding estimate (1)](residue-saturation-of-every-long-binary-row.md#the-prime-window) at these reductions applies since $T$ tends to a finite limit. Its finite list of lifts must give the chosen $\alpha$ up to conjugacy for all sufficiently large $m$. Otherwise $p$ divides the fixed nonzero resultant of the minimal polynomial of $\alpha$ and one of finitely many distinct minimal polynomials on the list. With $L=\mathbb Z[\theta]$ it gives

~~~math
        c_Q(\alpha)\le
         \frac{1}{[L+\alpha L:L]\prod_\sigma(1+|\sigma\alpha|)}
                      \le 2^{-d}.                                   \tag{2}
~~~

Indeed $1+u\ge2\sqrt u$ and the absolute norm is one. For $b>0$ the [strict two-row estimate](a-strict-two-row-limit-from-one-neutral-plane.md#the-inequality) improves the first upper bound in (2) by the factor $(1+(H^2/32)^b)^{-1}$. Thus a positive cutoff bounds $d$. The bounded measure then bounds all coefficients of the minimal polynomial by $2^d e^{1/(100Q)}$, giving finiteness and attainment of a positive supremum.

Conversely, if the limsup is positive choose a subsequence of maximizing inputs converging in ratio to that limsup. Here $T=O(1)$, so the [finite list in the prime window](residue-saturation-of-every-long-binary-row.md#the-prime-window) applies. After passage to a further subsequence the two partitions are those of a single $`\alpha\in\mathcal U_Q`$. The ratio therefore converges to $`c_Q(\alpha)`$, proving the opposite inequality.

The class is empty if $`QH_*\ge1/100`$. Otherwise take a nontorsion algebraic unit of least degree below log measure $1/(100Q)$. [Taking a relative norm](../2026-12-21/one-product-inequality-for-ordinary-subset-sums-at-every-fixed-stride.md#an-excess-at-one-common-width) shows all positive powers have the same degree. The first power for which $Q$ times the log measure reaches $1/200$ still has this product strictly below $1/100$. It belongs to $`\mathcal U_Q`$. This proves (1).

## Uniform convergence and the entire function

For sufficiently large $Q$ the [stride estimate (1)](two-adjacent-binary-rows-at-arbitrary-stride.md#lower-bounds-in-the-prime-cycle) gives, with a sufficiently small absolute $c>0$,

~~~math
         b_{m,Q}\le e^{-cm}+D_Q,\qquad
             D_Q=\exp\big(-\exp(cQ^{1/3}\ln Q)\big).                 \tag{3}
~~~

Indeed $S\ge m/200$ and $Qm/S>100Q$. Thus $`b_Q\le D_Q`$ in this range. Apply (1) on any initial finite interval of strides and then (3) on the tail to get $`\sup_Q|b_{m,Q}-b_Q|\to0`$. Averaging this supremum proves the uniform Abel assertion. In fact the same conclusion holds for all probability weights on lengths whose mass on each finite set tends to zero. The fixed-unit counts give the ordinary limit independently of the averaging.

Define

~~~math
                  F(z)=1+\sum_{Q\ge2} b_Q z^{Q-1}.
~~~

It is entire by (3). We have locally uniform convergence

~~~math
 \begin{aligned}
    1+\sum_{2\le Q\le L(m)} b_{m,Q}z^{Q-1}
             &\longrightarrow F(z)
                  &&(L(m)\to\infty,\ L(m)=o(m)),
    \\ 1+\sum_{2\le Q\le L(r)} B_Q(r)z^{Q-1}
             &\longrightarrow F(z)
                  &&(L(r)\to\infty,\ L(r)=o(\ln(1/(1-r)))) .
 \end{aligned}                                                       \tag{4}
~~~

For a fixed disk of radius $R>1$, the $`D_Q R^{Q-1}`$ are summable. The extra terms in (3) cost $`O_R(e^{-cm}R^{L(m)})`$ and $`O_R((1-r)R^{L(r)})`$ respectively, the latter by a geometric series. This proves (4) by taking the finite initial segment first. The same argument works for the [earlier weighted polynomials](counting-zeros-of-a-polynomial-of-two-row-ratios.md#finite-coefficients-and-two-choices-of-averaging) since at cutoff $L$ the weighted mean of $e^{-cm}$ is at most $2^{-3L^2}+e^{-cL^3}$. On every fixed circle free of zeros of $F$, the interior zero counts of all these approximants eventually agree with that of $F$ by Rouché's theorem.

## Zeros of the limit

Let $N(R)$ count zeros of $F$ in $`|z|<R`$, with multiplicity. Then

~~~math
 \begin{gathered}
        \lim_{R\to\infty}N(R)=
               \#\{Q\ge2:QH_*<1/100\},
        \\ N(R)\le(1/225+o(1))
               \left(\frac{\ln\ln R}{\ln\ln\ln R}\right)^3 .
 \end{gathered}                                                      \tag{5}
~~~

In the first line $Q$ ranges over integers and the limit may be infinite. We give the estimates for this single series because (4) alone would not control growing circles.

The [sharper stride estimate (2)](two-adjacent-binary-rows-at-arbitrary-stride.md#lower-bounds-in-the-prime-cycle) at each sufficiently large fixed $Q$ gives

~~~math
        b_Q\le e^{-E(100Q)},\qquad
        E(v)=\exp\left((v/12)^{1/3}
             (\ln v+\tfrac32\ln\ln v-C)\right).
~~~

Indeed the other term of the minimum tends to infinity with $m$. Fix $\eta>0$ and take $K=(1/225+\eta)(\ln L/\ln\ln L)^3$ for a large integer $L$. We have $\ln E(100K)=((1+225\eta)^{1/3}+o(1))\ln L$. Since $E(100Q)/Q$ is eventually increasing, $E(100Q)\ge4LQ$ for all $Q\ge K$ once $L$ is large. Consequently

~~~math
             \sum_{Q\ge K}Q b_Q 2^{2L(Q-1)}=o(1).                    \tag{6}
~~~

At $2^j$ give the exponents $a$ probability proportional to their terms including the constant, denoting the probabilities by $`\pi_{j,a}`$ and the mean by $`\mu_j`$. By (6), $`\mu_{2L}\le K+o(1)`$. The [two consecutive tilts (7)](counting-zeros-of-a-polynomial-of-two-row-ratios.md#a-dominant-term-at-almost-every-radius) give
$`\mu_{j+1}-\mu_j\ge(1-\max_a\pi_{j,a})/4`$ by passage from finite truncations. Thus some $`L\le j<2L`$ has a term of mass at least $3/4$, of exponent below $K$ by (6). It dominates on the whole circle, so $`N(2^L)\le N(2^j)<K`$ by Rouché. Use $`L=\lceil\log_2 R\rceil`$ and let $\eta$ decrease to zero to obtain the second line of (5).

If $`H_*>0`$, (1) makes $F$ a polynomial of degree exactly the count in (5), including degree zero. Otherwise all coefficients are positive. For each fixed $a$, the mass of exponents below $a$ tends to zero as $j\to\infty$ by comparison with the term of exponent $a$. The dominant exponents on the chosen circles therefore tend to infinity, proving the first line of (5).

## Product and a real integral for the count

Let $\zeta$ range over the zeros with multiplicity. For every $u>0$ the sum $`Z(u)=\sum_\zeta|\zeta|^{-u}`$ converges by (5). We have

~~~math
      F(z)=\prod_\zeta (1-z/\zeta),\qquad
      \boxed{\displaystyle
       Z(u)\le u^2\int_0^\infty \ln F(r)\,\frac{dr}{r^{1+u}}
            \le \left(1+\frac{2u^2}{1-u^2}\right) Z(u)}
                         \qquad(0\lt u<1).                             \tag{7}
~~~

To verify the product, on each dominant circle of radius $R=2^j$ above we have $`|F(z)|\ge F(R)/2`$ and hence $`|zF'(z)/F(z)|\le2\mu_j\le2K+o(1)`$. For an integer $k\ge1$ integrate $z^{-k}F'(z)/F(z)$ on those circles. The integral divided by $2\pi i$ is $O(KR^{-k})$, tending to zero. The residues give

~~~math
           [z^{k-1}]\frac{F'(z)}{F(z)}
                      =-\sum_\zeta \zeta^{-k}.
~~~

The absolutely convergent product has the same logarithmic derivative near zero and the same constant term, proving the identity everywhere.

Put $x=\ln r$ and $`t_\zeta=\ln|\zeta|`$. Jensen's formula and positivity of the coefficients give the lower bound below, and the product gives the upper bound by $`\ln(1+e^y)\le y_++e^{-|y|}`$,

~~~math
       0\le \ln F(e^x)-\sum_\zeta(x-t_\zeta)_+
                    \le\sum_\zeta e^{-|x-t_\zeta|}.                 \tag{8}
~~~

Continuity gives the same bounds when the circle contains zeros. Integrating against $`u^2 e^{-ux}\,dx`$ over the real line gives (7) term by term. The integral in (7), including its prefactor, is also

~~~math
                  u\int_0^\infty \frac{rF'(r)}{F(r)}
                                      \,\frac{dr}{r^{1+u}}
~~~

by integration by parts. The boundary terms vanish by $F(0)=1$ and the product bound $`\ln F(r)\ll_v r^v Z(v)`$ at every $`0<v<1`$, choosing $`v<u`$ at infinity.

For clarity the absolute error in (7) tends to zero even for infinitely many zeros. Indeed $`Z(u)=u\int_{-\infty}^\infty N(e^x)e^{-ux}\,dx`$. The part over $`x<0`$ with its prefactor is bounded as $u\downarrow0$ since the zero moduli are bounded away from zero. On $0\le x\le u^{-2}$ use (5) at $e^{u^{-2}}$. Beyond that point $N(e^x)=O(1+x)$ suffices. This gives

~~~math
          Z(u)=O\left(1+
               \left(\frac{\ln(1/u)}{\ln\ln(1/u)}\right)^3\right)
                  \qquad(u\downarrow0).
~~~

Thus the integral in (7) tends to the count in (5), by taking any finite subset of zeros for a lower bound in the infinite case.

There is also a comparison at individual radii. Write $\mu(r)=rF'(r)/F(r)$. The function $x\mapsto\ln F(e^x)$ is convex, since its second derivative is the variance of the tilted exponent. Bound its derivative using the two adjacent secants of length one and apply (8). This gives

~~~math
       |\mu(e^x)-N(e^x)|\le e\sum_\zeta e^{-|x-t_\zeta|}.        \tag{9}
~~~

For the upper secant a zero outside $[x,x+1]$ contributes at most $e$ times its exponential term at $x$. For $`x\le t_\zeta\le x+1`$ put $`h=x+1-t_\zeta`$. Its contribution is at most $`h+e^{-h}\le e^h=e\,e^{-|x-t_\zeta|}`$. The lower secant works by reflection, with the convention of strict counting harmless at the endpoints. In each case the error at $x$ has a favorable sign.

In particular, summing the absolute differences at $r=2^j$ gives

~~~math
      \sum_{j=0}^L |\mu(2^j)-N(2^j)|
              \ll 1+\left(\frac{\ln L}{\ln\ln L}\right)^3 .
~~~

Every zero of modulus at most $2^{2L}$ costs $O(1)$ by geometric summation, and (5) controls their number. The remaining zeros cost $O(Z(1/2))$ in total, since $`2^L/|\zeta|\le |\zeta|^{-1/2}`$ there.

A bounded subsequence of the integral in (7) as $u\downarrow0$ would give $`H_*>0`$ and hence [uniform exponential growth](counting-zeros-of-a-polynomial-of-two-row-ratios.md#a-zero-count-with-an-integer-limit). The converse follows from the polynomial case. The estimates here do not give such a bounded subsequence. They identify the limiting coefficients, the entire function and the real integral whether the number of zeros is finite or infinite.
