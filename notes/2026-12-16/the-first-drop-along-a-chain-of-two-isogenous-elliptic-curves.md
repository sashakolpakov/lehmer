# The first drop along a chain of two-isogenous elliptic curves

There is an explicit sequence of positive real algebraic arguments for the full score series. At consecutive arguments its curvature has a normalized increment $D_j$. If the degree-ten benchmark persists, $\limsup D_j<24$. If a first drop occurs, $\liminf D_j>55$. A separate conclusion needs only a bounded subsequence of these increments. Its existence is equivalent to attainment of the infimum by a nontorsion unit.

## The scores and the argument

Write $G_m=\min_P 2^{\deg P}\|P^{[m]}\|_1$, over the minimal polynomials of nontorsion algebraic units. The roots of $P^{[m]}$ are the $m$th powers of the roots of $P$, with multiplicities. The benchmark is $P_0=X^{10}+X^9-X^7-X^6-X^5-X^4-X^3+X+1$. A first drop means that at some width $64\cdot2^i$ its score exceeds the minimum. Set $L_i=2^i$, $a_i=(\ln G_{64L_i})/(64L_i)$, and $c_m=4^{-m}\binom{2m-2}{m-1}/m$. Define

~~~math
 \Phi(z)=\sum_{m\ge1}a_{\lfloor\log_2 m\rfloor}c_m z^m,\qquad
 K(z)=z^2\big(\Phi'(z)/2-(1-z)\Phi''(z)\big).
~~~

Use positive square roots to define

~~~math
 e_0=\frac{1-1/\sqrt2}{2},\qquad
 e_{j+1}=\frac{1-\sqrt{1-(e_j/(1-e_j))^2}}{2},\qquad
 D_j=128\,\frac{K(1-e_{j+1})-K(1-e_j)}{\sqrt{e_j}}.                 \tag{1}
~~~

Every argument in (1) lies strictly inside the disk of convergence. The denominator is the absolute value of a theta quotient. To see this, put $q=e^{2\pi i\tau}$, $\theta(\tau)=\sum_n q^{n^2}$ and $Z(\tau)=1-\theta(2\tau)^2/\theta(\tau)^2$. In the level-eight construction $Z=4W$. Theta duplication gives $Z(\tau)=(1-\vartheta_4(2\tau)^2/\vartheta_3(2\tau)^2)/2$ and $4Z(1-Z)=\lambda(2\tau)$. The matrix $\gamma=\left(\begin{smallmatrix}1&0\\4&1\end{smallmatrix}\right)$ fixes the latter function because its action on $2\tau$ is in $\Gamma(2)$. It exchanges the two roots $Z,1-Z$, since $Z(\infty)=0$ and $Z(1/4)=1$. Thus with $v_j=2^{j-1}$ we have

~~~math
        e_j=Z(iv_j),\qquad 1-e_j=Z(\gamma(iv_j)).
~~~

Indeed $\lambda(i)=1/2$, and the descending Landen transformation gives $\lambda(4\tau)=(Z(\tau)/(1-Z(\tau)))^2$. This proves (1)'s recurrence, including the choice of root on the positive imaginary axis. Consecutive lattices with periods $1,iv_j$ are related by an inclusion of index two. Each elliptic curve in the chain has complex multiplication by an order in $\mathbb Q(i)$. In particular $e_j\downarrow0$ and $e_{j+1}\sim e_j^2/4$. [Level-eight theta coordinate and its cusps](a-level-eight-modular-function-for-the-dyadic-first-drop.md#the-boundary-slope-before-taking-parities) · [Jacobi identities](https://dlmf.nist.gov/20.7) · [Descending Landen transformation](https://dlmf.nist.gov/22.7.E1)

## The size of the increment

Put $u_i=64L_i(a_{i-1}-a_i)$ for $i\ge1$, and let $d_i$ be the least winning degree at $64L_i$. The coefficient recurrence $(m+1)c_{m+1}=(m-1/2)c_m$ gives

~~~math
 K(z)=\sum_{i\ge1} b_i u_i z^{L_i},\qquad
 b_i=\frac{(L_i-1)(L_i-3/2)c_{L_i-1}}{64L_i}
   =\frac{1+O(1/L_i)}{256\sqrt{\pi L_i}},\qquad
 d_{i-1}\ln2\le u_i\le 3d_i\ln2 .
~~~

In particular the increments in (1) have positive weights. Put $B(z)=\sum b_i z^{L_i}$. For $e=e_j$, $e'=e_{j+1}$ and $t=-\ln(1-e)$,

~~~math
 \frac{128\ln2}{\sqrt e}\,[B(1-e')-B(1-e)]
 =\frac{\ln2}{2\sqrt\pi}
   \sum_{k\in\mathbb Z}\frac{1-\exp(-2^k t)}{\sqrt{2^k t}}+o(1).       \tag{2}
~~~

For the $O(L_i^{-3/2})$ error in $b_i$, sum against $\min(1,L_i t)$ to get $O(t)$ before normalization. Extending the model sum to all integer indices costs $O(t)$ as well. The analogous unnormalized sum at $e'$ is $O(\sqrt{e'})=O(e)$ by splitting at $L_i=1/e'$. Finally $t/e\to1$. These estimates prove (2). [Coefficient identity and score curvature](the-integral-of-the-catalan-score-curvature-at-the-level-eight-cusp.md#cancellation-of-the-slope)

The right side of (2), before its $o(1)$ term, differs from one by less than $10^{-6}$ uniformly in $t$. For $f(y)=(1-e^{-y})/\sqrt y$, the sum of $f(2^kt)$ is periodic in $\ln t$ with period $\ln2$. Integration on one period and unfolding show that its Fourier coefficients are $-\Gamma(-1/2-2\pi i m/\ln2)/\ln2$ by integration by parts. Its constant coefficient is $2\sqrt\pi/\ln2$. The sum of the absolute values of the other coefficients relative to the constant is

~~~math
 \sum_{m\ge1}\frac{1}{\sqrt{(1/4+y_m^2)\cosh(\pi y_m)}},
                  \qquad y_m=2\pi m/\ln2.
~~~

This follows from the gamma recurrence and $|\Gamma(1/2+iy)|^2=\pi/\cosh(\pi y)$. Since $y_m>9m$, the series is at most $\sqrt2\, e^{-9\pi/2}/(9(1-e^{-9\pi/2}))<10^{-6}$. In particular the Fourier expansion converges absolutely. A coarser elementary comparison follows by integrating over centered dyadic intervals and using $|d\ln f/d\ln y|\le1/2$. [Gamma function on the line of real part one half](https://dlmf.nist.gov/5.4.E4)

If a first drop occurs, every sufficiently late winning degree is at least 56. Thus $u_i\ge56\ln2$ eventually. Any fixed initial part of (1) is $O(\sqrt e)$ after normalization. Positivity and (2) give $\liminf D_j\ge56(1-10^{-6})$. This step allows unbounded winning degrees. [Persistence of a strict drop and the degree cutoff](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#a-strict-decrease-below-the-benchmark-is-permanent)

## A sharper estimate for the degree-ten polynomial

Let $\tau_0=M(P_0)>1$. Its roots are $\tau_0,\tau_0^{-1}$ and four conjugate pairs on the unit circle. At width $m$ write their neutral factor as $Q_m=\prod_{\ell=1}^4(X^2-2c_\ell X+1)$, where $c_\ell$ is the cosine of the powered root's argument. Then

~~~math
 \|P_0^{[m]}\|_1=\tau_0^m(1+O(\tau_0^{-m}))\|Q_m\|_1 .
~~~

Indeed the term $-(\tau_0^m+\tau_0^{-m})XQ_m$ in the product dominates the remaining term $(X^2+1)Q_m$, of norm at most $2\|Q_m\|_1$. With $r=\prod_\ell |c_\ell|$, the inequality $(1+a)(1+b)\le2(1+ab)$ on $[0,1]^2$ gives $\|Q_m\|_1\le2^7(1+r)$. At doubled width the cosines are $2c_\ell^2-1$, so $\|Q_{2m}\|_1\ge |Q_{2m}(-1)|=256r^2$, and the leading and constant coefficients give $\|Q_{2m}\|_1\ge2$. Consequently

~~~math
 \frac{\|Q_m\|_1^2}{\|Q_{2m}\|_1}
 \le\frac{2^{14}(1+r)^2}{\max(2,256r^2)}
 \le 2^{13}(1+2^{-7/2})^2 .
~~~

The maximum occurs where $256r^2=2$. While the benchmark wins at every width, $u_i$ is the log of the ratio of the square of its score at $m=64L_{i-1}$ to its score at $2m$. The degree penalty contributes $10\ln2$. This proves

~~~math
 \limsup_i u_i/\ln2 \le 23+2\log_2(1+2^{-7/2})<23.25,\qquad
 \limsup_j D_j\le 23.25(1+10^{-6})<24 .
~~~

The normalized kernel mass (2) and the vanishing of the mass of every fixed prefix give the last inequality. In particular, $\liminf_j D_j\le40$ is equivalent to persistence. The kernel estimate (2) is unconditional. Which side of 40 the actual unrestricted scores occupy remains open.

## Attainment from a bounded subsequence

Choose $i=i(j)$ with $1\le e_j L_i<2$. The difference $(1-e_{j+1})^{L_i}-(1-e_j)^{L_i}$ is bounded below by a positive absolute constant for large $j$. Also $b_i/\sqrt{e_j}$ is bounded below. Hence $D_j\gg u_i\ge d_{i-1}\ln2$. A bounded subsequence forces bounded winning degrees along infinitely many widths. Their measures are bounded because the benchmark is always available. Integral coefficients of fixed degree and bounded measure take finitely many values, so some unit wins along a subsequence. Its log measure is the limit of the normalized scores, hence it attains their infimum. Conversely an attaining unit of degree $d$ bounds all winning degrees by $2d$ using the score inequalities. Thus $u_i$ is bounded, and (2) bounds all $D_j$. [Score limit and attainment by bounded-degree winners](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#every-winner-improves-on-all-units-through-half-its-degree)

The modular transformations determine the arguments in (1) and estimate (2) determines the weights. Values of the full analytic series $K$ at these arguments still depend on the minimizing polynomials. In particular a height estimate for the algebraic arguments alone supplies neither the bounded subsequence nor the threshold inequality.

## A weaker estimate for a positive gap

For $s_j=\ln(1/e_j)$, the estimate

~~~math
                         e_j D_j=O(s_j^{-3})                           \tag{3}
~~~

along the whole chain would give a positive gap, even allowing $D_j$ to grow unboundedly. More precisely, if the infimum $h$ of the log measures is zero then

~~~math
              \limsup_{j\to\infty}
                  \frac{s_j^3}{(\ln s_j)^3}\,e_j D_j>0.
~~~

To prove this put $I_j=\lceil\log_2(1/e_j)\rceil$. For $I_j\le i<I_{j+1}$ we have $1/e_j\le L_i<1/e_{j+1}$. The difference $(1-e_{j+1})^{L_i}-(1-e_j)^{L_i}$ has a uniform positive lower bound for large $j$. Indeed for $L_i\le2/e_j$ its first term tends uniformly to one and its second is at most $\exp(-1)$. For $L_i>2/e_j$ the first is at least $(1-e_{j+1})^{1/e_{j+1}}\to\exp(-1)$ and the second is at most $\exp(-2)$. Since $b_iu_i\asymp\sqrt{L_i}(a_{i-1}-a_i)$ and $\sqrt{e_j L_i}\ge1$, positivity in (1) gives

~~~math
      a_{I_j-1}-a_{I_{j+1}-1}\ll e_jD_j,\qquad
      a_{I_j-1}-h\ll \sum_{k\ge j}e_kD_k .
~~~

The degree-height inequality gives $a_{I_j-1}\gg(\ln s_j/s_j)^3$. If $e_jD_j=o((\ln s_j/s_j)^3)$, the sum on the right has the same little-oh bound because $s_{j+1}/s_j\to2$. Thus $h=0$ would contradict that inequality. Condition (3) implies the little-oh estimate. A uniform estimate of this size for the unrestricted minima remains open. [Degree-height estimate on the dyadic grid](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#quantitative-consequence-if-the-gap-vanishes)

## A positive integral and its arithmetic upper bound

Use a superscript $0$ for the same scores and functions computed with $P_0$ alone, and put $h=\inf_P\ln M(P)$. The excess $K-K^0$ has nonnegative coefficients. Before any first drop the coefficients agree. At a first strict loss of index $i$ one has $u_i-u_i^0=\ln(2^{10}\|P_0^{[64L_i]}\|_1/G_{64L_i})>0$, since the preceding scores agree. At every subsequent index $u_i\ge56\ln2$, while the elementary degree-ten bounds $10\ln2\le u_i^0\le30\ln2$ hold throughout. Thus $D_j\ge D_j^0$ at every point of the chain, with strict inequality at *every* point if a drop occurs.

For $0<R\le1$ define the improper integral

~~~math
 \mathcal T(R)=4\int_0^R\frac{K(r)-K^0(r)}{r^2\sqrt{1-r}}\,dr .
~~~

The full integral recovers the exact measure deficit. There is also an unconditional saving for its truncation as $s=1-R\downarrow0$:

~~~math
 \mathcal T(1)=\ln\tau_0-h,\qquad
 \mathcal T(1-s)\le\ln\tau_0-
   (9/4-o(1))\left(\frac{\ln\ln(1/s)}{\ln(1/s)}\right)^3 .           \tag{4}
~~~

Indeed let $\epsilon_i=(u_i-u_i^0)/(64L_i)\ge0$ and put $m=L_i-1$. The term of $K-K^0$ with exponent $L_i$ has coefficient $m(m-1/2)c_m\epsilon_i$. Its contribution to $\mathcal T(1)$ is exactly $\epsilon_i$ since $4m(m-1/2)c_m\,\mathrm B(m,1/2)=1$ by the factorial formula for $c_m$ and the gamma recurrence. By positivity we may sum the integrals. The first $J$ coefficients contribute $a_J^0-a_J$ by telescoping and equality of the scores at width 64. Their limit is $\ln\tau_0-h$, which proves the first assertion.

In the truncated integral the $i$th contribution is $\epsilon_i$ times the regularized incomplete beta integral $I_{1-s}(m,1/2)\le1$. For $m\ge2$ this weight is also $O(e^{-ms/4})$ uniformly. Indeed $\mathrm B(m,1/2)\asymp m^{-1/2}$ and after writing $v=1-r$ the numerator is at most $\int_s^1 e^{-(m-1)v}v^{-1/2}dv$. Splitting the exponential in half proves the bound. Choose $J$ with $2^J s$ between $(\ln\ln(1/s))^2$ and twice that value. The first $J$ terms contribute at most $a_J^0-a_J$. The remaining terms contribute $O(\ln\tau_0\, e^{-2^Js/4})$ by the total mass formula. Now $a_J^0\le\ln\tau_0+20\ln2/(64L_J)$. The degree-height bound gives $a_J\ge(9/4-o(1))(\ln\ln(64L_J)/\ln(64L_J))^3$, and $\ln(64L_J)\sim\ln(1/s)$. This proves (4). The saving holds throughout the isogeny chain but tends to zero toward its endpoint. An upper bound for $\mathcal T(1)$ strictly below $\ln\tau_0$ would give a positive uniform gap. [Degree-height estimate at dyadic widths](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#quantitative-consequence-if-the-gap-vanishes)

The positive integral also bounds the combined excess of the discrete readings. Since $K-K^0$ is increasing on $(0,1)$, each increment from $1-e_j$ to $1-e_{j+1}$ supplies its full size to the integrand's numerator at all later radii. Summing these lower step functions in (4) and using $\int_{1-e_{j+1}}^1r^{-2}(1-r)^{-1/2}dr\ge2\sqrt{e_{j+1}}$ gives

~~~math
   \sum_{j\ge0}\sqrt{e_j e_{j+1}}\,(D_j-D_j^0)
                \le16(\ln\tau_0-h)\le16\ln\tau_0 .
~~~

This is an unconditional upper bound for the actual increases across the chain. The weights tend to zero, so it does not give a bounded subsequence of the unweighted increments.
