# A regularized cusp integral for the first drop and a theta test for a positive gap

Let $G_m$ be the minimum of $`2^{\deg P}\|P^{[m]}\|_1`$ over minimal polynomials of nontorsion algebraic units. Here $P^{[m]}$ raises each root to its $`m`$th power with multiplicity, and the norm sums the absolute coefficients. Write $h=\inf_P\ln M(P)$. A first drop means that the degree-ten Lehmer polynomial loses strictly at some width $64\cdot2^j$. This occurs exactly when $h$ is below the logarithm of its Mahler measure. A positive gap asks only for $h>0$. [Score bounds and first-drop equivalence](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md)

## A half-integer at the level-31 cusp

Take $`S=\{m\ge1:G_{4096m}/1024\text{ is odd}\}`$ and $`S_0=\{m\ge1:31\nmid m\}`$. The score parity theorem gives $S=S_0$ under persistence and a finite $S\subset S_0$ after any first drop. The level comes from the reduction of the benchmark polynomial modulo two. Its two irreducible quintic factors have roots of multiplicative order 31. In the full case the product $q^{-30}\prod_{m\in S}(1-q^m)^{24}$ is exactly $\Delta(z)/\Delta(31z)$, where $q=e^{2\pi iz}$. [Parity theorem and factorization](../2026-12-15/a-level-31-modular-unit-for-the-first-graeffe-drop.md)

For $y>0$ use its Lambert series and three dilations,

~~~math
 F_S(y)=\sum_{m\in S}\frac{m}{e^{2\pi my}-1},\qquad
 B_S(y)=F_S(y)-6F_S(2y)+8F_S(4y).
~~~

The following integral converges absolutely on both branches, including when $S$ is empty.

~~~math
 I(S)=-\frac{2}{3\ln2}\int_0^\infty
           (B_S(y)-B_S(2y))\frac{dy}{y}
     =\begin{cases}
       5/2 & S=S_0,
       \\ \displaystyle\sum_{m\in S}m & S\text{ finite}.
      \end{cases}                                                    \tag{1}
~~~

For finite $S$, expansion at zero gives $F_S(y)=|S|/(2\pi y)-\tfrac12\sum_{m\in S}m+O_S(y)$. For the full set,

~~~math
 F_{S_0}(y)=\frac{31 E_2(31iy)-E_2(iy)-30}{24}
      =\frac{30}{31\cdot24\,y^2}-\frac54+O(y^{-2}e^{-c/y})
~~~

with $c>0$. Indeed $E_2(iy)=-y^{-2}E_2(i/y)+6/(\pi y)$, so the two terms of order $1/y$ cancel. This is the weight-two transformation of the logarithmic derivative of the discriminant. [Dedekind eta transformation](https://dlmf.nist.gov/23.18.E5) · [Normalization of the level-31 series](../2026-12-15/the-fricke-fixed-point-and-quasimodularity-of-the-first-drop-lambert-series.md)

The coefficients $1,-6,8$ annihilate both $y^{-2}$ and $y^{-1}$ and multiply the constant by three. Thus $B_S$ has a finite limit at zero with error $O_S(y)$ in the finite case and exponentially small error times $O(y^{-2})$ in the full case. All the series decay exponentially at infinity. Integrating the dilation difference over $[\delta,R]$ leaves the integral of $B_S(y)/y$ from $\delta$ to $2\delta$ minus that from $R$ to $2R$. Taking the limits gives $I(S)=-2B_S(0)/3$, proving (1).

A strict bound $|I(S)-5/2|<1/2$ would exclude every first drop. For the weaker positive-gap question use $`S_\lambda=\{m\in S_0:G_m\ge\lambda^m\}`$ with $1<\lambda\le2$. This set is full if $\ln\lambda\le h$, since $G_m\ge e^{mh}$. Otherwise any fixed unit of log measure below $\ln\lambda$ makes $S_\lambda$ finite. Every candidate has degree at least two and a monic unit polynomial after powering, so $G_m\ge8$. Hence $1,2,3\in S_\lambda$. Equation (1) now gives the one-sided sufficient bound **$`I(S_\lambda)<6`$ at any one such $\lambda$**. The value is exactly $5/2$ or at least six. Estimating the integral for the actual minima is the open arithmetic step. For example, the finite truncations of $S_0$ agree with its Lambert series on every compact height interval in the limit, while their values in (1) grow quadratically in the truncation index.

## A cusp estimate using the unthresholded minima

Put $m_j=64\cdot2^j$, $a_j=(\ln G_{m_j})/m_j$ and $\mu_j=a_j-a_{j+1}$. Root squaring gives $a_j\downarrow h$, so the following theta sum uses positive summable weights,

~~~math
 \Theta(t)=\sum_{j\ge0}\mu_j e^{-tj^2},\qquad t>0.
~~~

For a fixed classical comparison take the period integral $`P(t)=\int_t^\infty (u-t)^{10}\Delta(iu)\,du`$ of the weight-twelve level-one cusp form. Its product is positive on this axis. Modular inversion gives exponential decay up to a power at zero, and the Fourier expansion gives exponential decay at infinity. Thus $P(t)=P(0)+tP'(0)+O(t^2)$ with $`P'(0)=-10\int_0^\infty u^9\Delta(iu)\,du<0`$. [Discriminant transformation from eta inversion](https://dlmf.nist.gov/23.18.E5)

**Theorem.** If there exist real constants $A,B$ for which the following integral is finite, then $h>0$.

~~~math
 \int_0^{1/4}\frac{|\Theta(t)-A-BP(t)|}
                        {t^{5/2}\ln^4(e/t)}\,dt<\infty.                \tag{2}
~~~

In particular an affine cusp expansion $\Theta(t)=a+bt+O(t^{3/2})$ suffices. The fit (2) exists whenever the infimum is attained. It has an exact arithmetic characterization,

~~~math
   \sum_{j\ge2}\frac{j^3\mu_j}{(1+\ln j)^4}<\infty.                  \tag{3}
~~~

To prove the equivalence, first observe that $A+BP(t)$ can match any prescribed constant and slope. Conversely a finite integral forces both to match. The constant follows from continuity. For the slope use monotone convergence of $(1-e^{-tj^2})/t$ as $t\downarrow0$. The one-sided slope of $\Theta$ is $-\sum j^2\mu_j$, allowing minus infinity. A mismatch of order at least $t$ already makes (2) diverge. Condition (3) itself guarantees this second moment is finite.

Once both terms match, the $O(t^2)$ error from the period is integrable in (2). The remainder from the theta sum is $\sum_j\mu_j r(tj^2)$, where $r(u)=e^{-u}-1+u\ge0$. Its contribution can be integrated term by term by Tonelli. For large $j$, the integral for one index, divided by $j^3$, is

~~~math
 \int_0^{j^2/4}\frac{r(u)u^{-5/2}}{\ln^4(ej^2/u)}\,du
       \asymp (1+\ln j)^{-4}.
~~~

For the lower bound keep $1\le u\le2$. For the upper bound use $\ln(ej^2/u)\ge1+\ln j$ up to $u=j$ and the integrability of $r(u)u^{-5/2}$ at both ends. Beyond $j$ use $r(u)\le u$ and $\ln(ej^2/u)\ge1$, at a cost $O(j^{-1/2})$. This proves the equivalence.

Finally, set $w(j)=j^3/(1+\ln j)^4$, increasing for all sufficiently large $j$. Summation of the nonnegative increments shows that convergence in (3) implies convergence of $\sum_{j\ge j_0}(w(j+1)-w(j))(a_{j+1}-h)$, since $\sum_{k\ge j+1}\mu_k=a_{j+1}-h$. If $h=0$, the degree-height bound gives $a_j\gg(\ln j/j)^3$ for large $j$. Indeed a winning degree is $O(m_j)$ by comparison with the benchmark, and Voutier's lower bound on log measure decreases with degree at sufficiently large degree. Bounded degrees have a uniform positive minimum. Since $w(j+1)-w(j)\asymp j^2/(1+\ln j)^4$, the resulting series dominates $\sum 1/(j\ln j)$, which diverges. If a degree-$`d`$ unit attains $h$, its score instead gives $0\le a_j-h\le2d\ln2/m_j$, and (3) converges. [Voutier's degree-height bound](https://arxiv.org/abs/1211.3110) · [Dyadic score bounds](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md)

The fourth logarithmic power is an endpoint for this argument. For the decreasing model $a_j=(\ln j/j)^3$ at $j\ge3$, one has $\mu_j\asymp (\ln j)^3/j^4$. Replacing the fourth power in (3) by any larger real power makes the resulting sum finite in this zero-limit model. The period integral supplies the constant and linear terms at the cusp. Any smooth comparison with the same two terms gives the same test. A proof of (2) must therefore control the losses of the actual minimizers. The test establishes a positive gap if that control is available, and allows an attaining unit below the degree-ten benchmark.

## An estimate along a single sequence of heights

In fact the cusp error only needs to be small along one sequence. With the natural logarithm and the normalization of $\Theta$ above, the sufficient bound for a positive gap is

~~~math
 \liminf_{t\downarrow0}
 \frac{|\Theta(t)-A-BP(t)|}{t^{3/2}\ln^3(1/t)}
       < \frac{9\sqrt\pi}{16(\ln2)^3}                                \tag{4}
~~~

for some fixed real $A,B$. The same bound holds with any fixed affine comparison $a+bt$ in place of $A+BP(t)$.

Suppose $h=0$. Louboutin's asymptotic degree-height bound gives

~~~math
 \liminf_{j\to\infty}\frac{j^3a_j}{(\ln j)^3}
      \ge c_0,\qquad c_0=\frac9{4(\ln2)^3}.
~~~

Indeed a winning degree is at most $C2^j$, and $(\ln\ln d)/\ln d$ is positive and decreasing for sufficiently large $d$. At $C2^j$ the ratio is asymptotic to $(\ln j)/(j\ln2)$. The finitely many smaller degrees have a positive gap of their own. [Louboutin's constant as recorded by Voutier](https://arxiv.org/pdf/1211.3110#page=2) · [Application to the minimizing degrees](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#quantitative-consequence-if-the-gap-vanishes)

A mismatched constant or slope, including an infinite slope, makes the left side of (4) infinite. For a matching pair the $O(t^2)$ Taylor error of the period is negligible at the displayed scale. The remaining theta error is nonnegative. Using $`r(v)=\int_0^v(1-e^{-u})\,du`$ gives an exact integral over the tails of the losses,

~~~math
 \sum_j\mu_j r(tj^2)=\int_0^\infty(1-e^{-u})
                  \big(a_{\lceil\sqrt{u/t}\rceil}-h\big)\,du .
~~~

At each fixed $u>0$, the ratio of $a_{\lceil\sqrt{u/t}\rceil}$ to $t^{3/2}\ln^3(1/t)$ has limit inferior at least $c_0/(8u^{3/2})$. Fatou's lemma therefore bounds the normalized error from below by $c_0\sqrt\pi/4$, since $`\int_0^\infty(1-e^{-u})u^{-3/2}\,du=2\sqrt\pi`$. This lower bound holds along every sequence of heights in the gapless case, proving the criterion.

One can eliminate both fitted constants by using just three positive heights on a fixed dyadic sequence. Put $L(t)=t^{3/2}\ln^3(1/t)$ for $0<t<1$ and define

~~~math
 T(t)=2\Theta(t)-3\Theta(2t)+\Theta(4t).
~~~

Each summand has kernel $e^{-u}(1-e^{-u})^2(2+e^{-u})\ge0$ at $u=tj^2$. For any fixed $0<t_0<1$, put $t_k=t_0 2^{-k}$. If $h=0$ then

~~~math
 \limsup_{k\to\infty}\frac{T(t_k)}{L(t_k)}
   \ge (2^{3/2}-1)\,\frac{c_0\sqrt\pi(\sqrt2-1)}{2}.                \tag{5}
~~~

For the proof set $D(t)=\Theta(0)-2\Theta(t)+\Theta(2t)$. Its kernel $(1-e^{-u})^2$ is increasing. The tail integral used above now has integrand $2(e^{-u}-e^{-2u})(a_{\lceil\sqrt{u/t}\rceil}-h)$. Fatou's lemma gives $\liminf D(t)/L(t)\ge c_0\sqrt\pi(\sqrt2-1)/2$ when $h=0$. Indeed $`\int_0^\infty (e^{-u}-e^{-2u})u^{-3/2}\,du=2\sqrt\pi(\sqrt2-1)`$. Since $T(t)=D(2t)-D(t)$ and $D(0)=0$, we have $D(t_k)=\sum_{l\ge1}T(t_{k+l})$. The ratio $\sum_{l\ge1}L(t_{k+l})/L(t_k)$ tends to $1/(2^{3/2}-1)$ by geometric domination. This proves (5). The constant $\Theta(0)$ has disappeared from the test. An independent bound $T(t_k)=O(t_k^{3/2})$ on just one dyadic sequence would in particular prove a positive gap. When the infimum is attained the exponential bound on $\mu_j$ gives $T(t)=O(t^2)$.

The integrated test can also be made without fitting parameters. It suffices that

~~~math
    \int_0^{1/4}\frac{\Theta''(t)}{\sqrt{t}\,\ln^4(e/t)}\,dt<\infty. \tag{6}
~~~

All terms of $\Theta''(t)=\sum_{j\ge1}j^4\mu_j e^{-tj^2}$ are nonnegative. Termwise integration and $u=tj^2$ give a weight comparable to $j^3/(1+\ln j)^4$, by the same split at $u=j$ used in (3), now with kernel $u^{-1/2}e^{-u}$. Thus (2), (3) and (6) are equivalent. For the least winning degree $d_j$ at width $m_j$, the score comparisons give $d_j\ln2/(2m_j)\le\mu_j\le3d_{j+1}\ln2/m_{j+1}$. Since consecutive weights in (3) have ratio tending to one, the same conditions are equivalent to $\sum_{j\ge2} j^3 d_j/[m_j(1+\ln j)^4]<\infty$. This identifies the part of the curvature that the degree estimates must bound. Establishing (4), a strict upper bound below the right side of (5), or (6) for the actual minima remains open. [Two-sided comparison for winning degrees](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#the-change-between-two-consecutive-graeffe-transforms)
