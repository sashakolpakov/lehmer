# Fricke fixed points at the scale of the first missing score

For every integer dilation $b\ge2$, a difference of logarithmic derivatives of the first-drop Euler product is a sum of positive terms with an exact rational upper bound. The full benchmark attains that bound for every $b$. If the first missing index is $M$, the first integer dilation at which the sum falls below half its benchmark is between $\pi^2 M^2/496$ and $100M^2$. This gives a fixed relative separation at a height of order $1/M$ even when the scores in the transition interval are unknown.

## The score and the derivative

For a monic minimal polynomial $P$ of a nontorsion algebraic unit, let $P^{[n]}$ have the $`n`$th powers of its roots with multiplicity. Write $`G_n=\min_P 2^{\deg P}\|P^{[n]}\|_1`$, where the norm sums absolute coefficients. Use the original linear schedule and the sets

~~~math
 S=\{m\ge1:G_{4096m}/1024\text{ is odd}\},\qquad
 S_0=\{m\ge1:31\nmid m\}.
~~~

The score comparison gives integrality and $S\subseteq S_0$. For $m\in S_0$, membership in $S$ means that the degree-ten benchmark wins at width $4096m$, allowing a tie. If a smaller-measure unit exists, a first missing index $M=\min(S_0\setminus S)$ exists. Every retained index then satisfies $m<(17/6)M$. Indeed the comparison at a first omitted width $N=4096M$ produces a winner of degree $d\ge56$. The score of that winner is strictly below the benchmark at every integer width $s\ge(17/6)N$, since $(2d-10)/(d-20)\le17/6$. These are the only arithmetic inputs below. [Score parity and the degree bound](../2026-12-15/a-level-31-modular-unit-for-the-first-graeffe-drop.md) · [Transition estimate at ordinary widths](../2026-12-15/how-a-first-drop-changes-a-positive-fraction-of-the-modular-coefficients.md#from-one-missing-coefficient-to-a-finite-transition-interval)

For $t>0$, define

~~~math
 A_{b,S}(t)=\sum_{m\in S}\log\frac{1-e^{-bmt}}{1-e^{-mt}},
 \qquad t_b=\frac{2\pi}{\sqrt{31b}},\qquad
 \beta_b=\frac{5(b-1)}4 .
~~~

The ratio in each logarithm is $\sum_{j=0}^{b-1}e^{-jmt}$. Equivalently $A_{b,S}$ is the difference of the logarithms of $\prod_{m\in S}(1-q^m)$ at $q=e^{-bt}$ and $q=e^{-t}$. Set

~~~math
 D_b(S)=-A'_{b,S}(t_b)
 =\sum_{m\in S}m
 \left(\frac1{e^{mt_b}-1}-\frac{b}{e^{bmt_b}-1}\right).
~~~

Termwise differentiation follows from exponential decay on compact subintervals of $t>0$. Every summand of $D_b(S)$ is strictly positive, since $e^{bu}-1>b(e^u-1)$ for $u>0$.

## The exact rational value

Put $f(t)=\prod_{n\ge1}(1-e^{-nt})$ and write $A_0=A_{b,S_0}$. Removing the multiples of $31$ gives

~~~math
 A_0(t)=\log\frac{f(bt)f(31t)}{f(t)f(31bt)}.
~~~

Write $f(t)=e^{t/24}\eta(it/(2\pi))$. Then $A_0(t)+\beta_b t$ is the logarithm of the corresponding ratio of four eta values. Under $t\mapsto t_b^2/t$, eta inversion interchanges the two numerator arguments and interchanges the two denominator arguments after inversion. The square-root factors cancel since $b\cdot31=1\cdot31b$. Thus $A_0(t)+\beta_b t=A_0(t_b^2/t)+\beta_b t_b^2/t$. Differentiating at the fixed point gives $-A_0'(t_b)=\beta_b$. [NIST DLMF, Dedekind eta transformation](https://dlmf.nist.gov/23.18.E5)

In particular $D_b(S)\le\beta_b$ for every $b$, with equality at any one $b$ exactly when $S=S_0$. The mass missing at a late first index can be small for a prescribed $b$. Varying $b$ gives the following bounds on when that mass becomes detectable at a fixed relative threshold.

## The first dilation below half the benchmark

If $M$ exists, define $`b_*=\min\{b\in\mathbb Z:b\ge2,\ D_b(S)<\beta_b/2\}`$. Then

~~~math
 \frac{\pi^2}{496}\,M^2 < b_* \le 100M^2 .
~~~

For the lower bound write $t=t_b<1$. All missing terms occur at $m\ge M$. Since $u/(e^u-1)$ decreases in $u>0$, discarding the negative part of each missing summand and integrating over intervals to its left gives

~~~math
 t^2\bigl(\beta_b-D_b(S)\bigr)
 \le t^2\sum_{m\ge M}\frac{m}{e^{mt}-1}
 \le\int_{t(M-1)}^\infty\frac{u}{e^u-1}\,du.
~~~

If $b\le\pi^2 M^2/496$, then $tM\ge8$ and $t(M-1)>7$. The integral is at most $8/(e^7-1)<1/8$. On the other hand $t^2\beta_b/2=5\pi^2(1-1/b)/62\ge5\pi^2/124>1/8$. Thus $D_b(S)>\beta_b/2$ for every such $b$.

For the upper bound use $m/(e^{mt}-1)<1/t$. Since $|S|<3M$, for every $b\ge100M^2$ we have

~~~math
 D_b(S)\le\frac{|S|}{t_b}
 <\frac{3M\sqrt{31b}}{2\pi}
 \le\frac{3\sqrt{31}}{20\pi}\,b
 <\frac{5b}{16}
 \le\frac{\beta_b}{2}.
~~~

This also proves existence of $`b_*`$. The bounds use only the full prefix and the permanent loss past $(17/6)M$. They allow any behavior between those indices.

For a fixed finite $S$, the derivative also recovers its size at large dilation. In the first denominator expand $1/(e^u-1)=1/u-1/2+O(u)$ at zero. The second term per index is exponentially small in $\sqrt b$ up to a factor $b$. This gives

~~~math
 D_b(S)=\frac{\sqrt{31b}}{2\pi}|S|-\frac12\sum_{m\in S}m+O_S(b^{-1/2}).
~~~

The benchmark grows exactly as $5(b-1)/4$. An independent lower bound $D_b(S)\ge\beta_b/2$ at arbitrarily large integer dilations would exclude a first drop. The modular identity evaluates the benchmark and leaves this lower bound for the actual score open.

## The odd-width criterion for a positive gap

Fix $\lambda>1$. Keep the odd widths $`S_\lambda=\{m\ge1:2\nmid m,\ G_m\ge\lambda^m\}`$. For $\ell=2$ or $31$, write $`S_{0,\ell}=\{m:\ell\nmid m\}`$, $t_{b,\ell}=2\pi/\sqrt{\ell b}$, and $\beta_{b,\ell}=(\ell-1)(b-1)/24$. Let $D_{b,\ell}(S)$ denote the derivative sum above with $t_b$ replaced by $t_{b,\ell}$. The eta argument applies with $31$ replaced by $\ell$. In particular,

~~~math
 0\le D_{b,2}(S_\lambda)\le\frac{b-1}{24}.
~~~

Set $`H_*=\inf_P\log M(P)`$, where $M(P)$ is the Mahler measure. Each degree-$`d`$ competitor of log measure $H$ has log score at width $m$ between $mH+d\log2$ and $mH+2d\log2$. Hence $`(\log G_m)/m\to H_*`$, and every odd width survives if $`\log\lambda\le H_*`$. If $`\log\lambda>H_*`$, there is a first omitted odd width $M$. Testing its winner at $j\ge2M$ gives $(\log G_j)/j\le(\log G_M)/M<\log\lambda$. Thus all survivors are below $2M$. In this case the finite-set asymptotic above, with $2$ replacing $31$, gives $D_{b,2}(S_\lambda)=O_\lambda(\sqrt b)$. [Ordinary score comparison and odd thresholds](../2026-12-17/monotonicity-of-the-actual-score-product-relative-to-the-modular-unit.md#why-the-unknown-coefficients-cannot-reverse-the-ordering)

Consequently $`H_*>0`$ holds exactly when there is a $\lambda>1$ for which $D_{b,2}(S_\lambda)\ge(b-1)/48$ at arbitrarily large integer dilations. Equality with the full benchmark $(b-1)/24$ then holds at every dilation for that $\lambda$.

There is a weaker sufficient growth bound. For $t=t_{b,\ell}$ and $f_1(v)=v/(e^v-1)$ one has

~~~math
 tD_{b,\ell}(S)=\sum_{m\in S}\bigl(f_1(mt)-f_1(bmt)\bigr)
 \ \uparrow\ |S| \quad (b\to\infty).
~~~

Indeed $f_1$ is decreasing, $mt$ decreases to zero, and $bmt$ increases to infinity. Each difference therefore increases to one. Monotone convergence applies even when $S$ is infinite. In either arithmetic application, every proper selector is finite. Any proof that $D_{b,\ell}(S)/\sqrt b$ is unbounded, however slowly, would force persistence. For the odd-width problem it is enough to establish this for one fixed $\lambda>1$.

## The limiting profile of a full prefix

Write $t=t_{b,\ell}$. For $u\ge0$ let $`P_\ell(u,t)=\{m\ge1:\ell\nmid m,\ mt<u\}`$. For either fixed $\ell$, uniformly in $u\ge0$ as $b\to\infty$,

~~~math
 \frac{D_{b,\ell}(P_\ell(u,t))}{\beta_{b,\ell}}
 =F(u)+O_\ell(b^{-1/2}),\qquad
 F(u)=\frac{6}{\pi^2}\int_0^u\frac{v}{e^v-1}\,dv.
~~~

Indeed $f_1(v)=v/(e^v-1)$ decreases from $1$ to $0$. Its Riemann sum up to any endpoint differs from the corresponding integral by at most twice the mesh size, including a partial terminal interval. Applying this bound at meshes $t$ and $\ell t$ and subtracting the multiples of $\ell$ gives

~~~math
 t^2\sum_{m\in P_\ell(u,t)}\frac{m}{e^{mt}-1}
 =\left(1-\frac1\ell\right)\int_0^u\frac{v}{e^v-1}\,dv+O(t).
~~~

The second term of $t^2 D_{b,\ell}$ costs at most $t^2b e^{-bt}/(1-e^{-bt})^3$ by summing $m e^{-mbt}/(1-e^{-bt})$ over all $m$ and multiplying by $t^2 b$. Finally $t^2\beta_{b,\ell}=(1-1/\ell)(1-1/b)\pi^2/6$. Expanding $1/(e^v-1)$ into exponentials and integrating shows $`\int_0^\infty v/(e^v-1)\,dv=\sum_{n\ge1}n^{-2}=\pi^2/6`$. Thus $F$ increases strictly from zero to one. Define $`u_*`$ by $`F(u_*)=1/2`$.

For a first missing index $M$, suppose $S$ contains every eligible $m<M$ and is contained in the eligible $m<\kappa M$, where $\kappa>1$ is fixed. Let $`b_*`$ be the first integer dilation at which $D_{b,\ell}(S)<\beta_{b,\ell}/2$. Then

~~~math
 C_\ell M^2-O_{\ell,\kappa}(M)\le b_*
 \le \kappa^2 C_\ell M^2+O_{\ell,\kappa}(M),
 \qquad C_\ell=\frac{4\pi^2}{\ell u_*^2}.
~~~

The estimates are uniform over **all** selectors with this prefix and cutoff. The linear score schedule has $(\ell,\kappa)=(31,17/6)$, so its two asymptotic multipliers are $C_{31}$ and $(17/6)^2 C_{31}$. The odd-width threshold has $(\ell,\kappa)=(2,2)$. This uniform statement makes no assumption that a sequence of actual first drops exists.

To prove it, bound the normalized derivative between the prefix values at $u=Mt$ and $u=\kappa Mt$. Each finite $S$ eventually loses half the mass. As $M$ tends to infinity, $`b_*`$ tends to infinity uniformly, since at each fixed $b$ the lower prefix tends to the full benchmark. At $`b=b_*`$ the lower prefix gives $`F(Mt_{b_*,\ell})\le1/2+O_\ell(b_*^{-1/2})`$. At $`b=b_*-1`$ the upper prefix gives $`F(\kappa M t_{b_*-1,\ell})\ge1/2-O_\ell(b_*^{-1/2})`$. Since $`F'(u_*)>0`$, inversion yields

~~~math
 Mt_{b_*,\ell}\le u_*+O_\ell(b_*^{-1/2}),\qquad
 \kappa M t_{b_*-1,\ell}\ge u_*-O_\ell(b_*^{-1/2}).
~~~

Substituting the fixed-point heights bounds $`\sqrt{b_*}`$ between $`\sqrt{C_\ell}\,M-O_\ell(1)`$ and $`\kappa\sqrt{C_\ell}\,M+O_\ell(1)`$. Squaring gives the stated interval. Its leading constants are sharp under the support assumptions. The full prefix below $M$ gives the lower multiplier. The prefix below $\kappa M$ with $M$ removed gives the upper multiplier, since removing one term changes the normalized derivative by at most $1/(t\beta_{b,\ell})=O_\ell(b^{-1/2})$.
