# The distance of the score losses from the full space of half-weight forms

One classical theta function gives a test for a first drop. At each dyadic width its coefficient is fixed by the constant term of the actual loss series. The scaled best approximation error is at most 15 at every width under benchmark persistence. A first drop gives a lower bound of 28 at that width and every subsequent width.

## One classical theta function

For the minimal polynomial $P$ of a nontorsion algebraic unit let $P^{[m]}$ raise its roots to the power $m$ with multiplicity. Use the sum of absolute coefficients for the norm and set

~~~math
 G_m=\min_P 2^{\deg P}\|P^{[m]}\|_1,\qquad m_J=64\cdot2^J,\qquad
 g_J=\ln G_{m_J},\qquad a_J=g_J/m_J,\qquad \mu_J=a_J-a_{J+1}.
~~~

Write $h=\inf_P\ln M(P)$. The normalized scores decrease to $h$, so $\mu_J\ge0$ and the total loss from width $m_J$ onward is $M_J=a_J-h$. A first drop means the degree-ten Lehmer polynomial loses strictly at some such width. We use the established arithmetic comparison on this grid. After a first drop every winner has degree at least 56. Root squaring gives $2g_J-g_{J+1}\ge d\ln2$ for every degree $d$ winning at $m_J$. These inputs use the published low-degree census. [Score inequalities, census and persistence](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#a-strict-decrease-below-the-benchmark-is-permanent)

For $q=e^{2\pi iz}$ define the two functions and the scaled error

~~~math
 \Theta_J(z)=\sum_{k\ge0}\mu_{J+k}q^{k^2},\qquad
 \vartheta(z)=\sum_{k\in\mathbb Z}q^{k^2},\qquad
 A_J=\frac{m_J}{\sqrt\pi\ln2}
       \sup_{z\in\mathbb H}\sqrt{2\pi\Im z}\,
             |\Theta_J(z)-\mu_J\vartheta(z)|.
~~~

The factor $\sqrt{2\pi\Im z}$ compensates for the inverse-square-root growth of the classical theta function at the zero cusp. The classical weight-$`1/2`$ space with theta multiplier on $\Gamma_1(4)$ is spanned by $\vartheta$. Finite error at infinity forces its coefficient to be $\mu_J$. Thus $A_J$ measures the distance from the entire space at this level. The score series itself is bounded by $M_J$ and nonzero. It cannot be modular of positive weight with unitary multiplier on any congruence subgroup. Indeed the matrices with rows $(1,0),(kN,1)$ in $\Gamma(N)$ would make its modulus unbounded along the orbit of any point where it is nonzero. [Weight-half theta spaces and the Serre–Stark basis](https://www.ma.imperial.ac.uk/~buzzard/maths/research/notes/modular_forms_of_half_integral_weight.pdf)

**Theorem.** If the benchmark persists, then for every $J$

~~~math
                 A_J=\frac{2g_J-g_{J+1}}{2\ln2}\le15,
                 \qquad \limsup_{J\to\infty} A_J\le13.
~~~

If a first drop occurs at $m_K$, then $A_J\ge28$ for every $J\ge K$. Hence the single estimate $A_J\le20$ along any unbounded sequence of widths would exclude a first drop. Establishing that upper estimate for the unrestricted scores remains open.

To prove the lower bound, put $t=2\pi\Im z$. On the imaginary axis $`\sqrt t\,\vartheta(it/(2\pi))\to\sqrt\pi`$ as $t\downarrow0$ by the Gaussian integral. The bounded function $\Theta_J$ contributes zero in this limit, so $A_J\ge m_J\mu_J/\ln2$. Since $2m_J\mu_J=2g_J-g_{J+1}$, the degree estimate gives 28 after a drop.

Under persistence write $g_J=m_J\ln\tau+b_J$ for the benchmark measure $\tau$. The degree-ten bounds give $10\ln2\le b_J\le20\ln2$. Hence $10\ln2\le2g_J-g_{J+1}\le30\ln2$, using root squaring for the lower bound. For every $k\ge1$ this implies $\mu_{J+k}\le(3/2)\mu_J$. All nonconstant square coefficients of $\mu_J\vartheta-\Theta_J$ are consequently nonnegative and at most $2\mu_J$. Comparison with the integral of the decreasing Gaussian gives

~~~math
 \sqrt t\,|\mu_J\vartheta(z)-\Theta_J(z)|
       \le 2\mu_J\sqrt t\sum_{k\ge1}e^{-tk^2}\le\sqrt\pi\,\mu_J .
~~~

The cusp lower bound attains this supremum in the limit. Finally the benchmark has eight roots on the unit circle and the pair $\tau,\tau^{-1}$. Bounding its coefficient norm by the product of the one-norms of its linear factors gives $b_J\le18\ln2+2\ln(1+\tau^{-m_J})$. This proves the upper limit of 13.

## Allowing every modular form at a growing level

For $Q\ge2$ let $d_{J,Q}$ be the unscaled distance from $\Theta_J$ to all holomorphic weight-$`1/2`$ forms on $\Gamma_1(4Q^2)$ with the classical theta multiplier, using the same supremum weighted by $\sqrt{2\pi\Im z}$. Then

~~~math
 \sqrt{\pi/2}\,\mu_J \ \le\ Qd_{J,Q}\ \le\ \sqrt\pi\,M_J.              \tag{1}
~~~

For every fixed $J$ the stronger lower bound is

~~~math
            \liminf_{Q\to\infty} Qd_{J,Q}\ \ge\ \sqrt{\pi/2}\,M_J .    \tag{2}
~~~

For the upper bound split the weight at each nonzero index equally between $k$ and $-k$. Periodize the terms with $|k|<Q/2$ modulo $Q$. This gives a modular form of the indicated level. Poisson summation bounds the weighted norm of its extra translates by $\sqrt\pi/Q$ per unit of retained mass. For omitted terms, $\sup_{t>0}\sqrt t e^{-tk^2}\le\sqrt{2/e}/Q$. These estimates give (1) from above. [Periodization proof and both constants](approximating-the-dyadic-losses-by-periodic-unary-theta-series.md#a-finite-modular-approximation)

For the lower bounds write $N=4Q^2$ and $\gamma z=z/(Nz+1)$. For any candidate $F$ with finite error $D$, the limit at infinity is $F(i\infty)=\mu_J$. The weight gives $|F(\gamma z)|=|Nz+1|^{1/2}|F(z)|$. At $z=iY$ and $Y\to\infty$ this yields

~~~math
 \sqrt{2\pi\Im(\gamma z)}\,|F(\gamma z)|\ \longrightarrow
                    \sqrt{2\pi/N}\,\mu_J .
~~~

The bounded target contributes zero there, proving the first inequality of (1). To see the full mass, take $y=N^{-1/2}$, $z=-1/N+iy$, and $w=\gamma z=1/N+i/(N^2y)$. Using the error first at $w$ and then at $z$ gives

~~~math
 D\left(1+\frac1{\sqrt{Ny}}\right)
 \ge\sqrt{\frac{2\pi}{N}}
        \left(|\Theta_J(z)|-\frac{M_J}{\sqrt{Ny}}\right).
~~~

For fixed $J$, dominated convergence gives $\Theta_J(z)\to M_J$. The inequality is uniform over $F$, so taking the infimum proves (2).

In particular $m_J Q d_{J,Q}/(\sqrt\pi\ln2)$ has upper limit at most 18 under persistence as $J\to\infty$, uniformly in $Q$. This follows from $m_J M_J=b_J$. After a first drop the same quantity is at least $14\sqrt2$ at every later width and every $Q$, by (1). Thus allowing extra modular forms or choosing the levels after seeing the widths preserves a separation.

For the weaker positive-gap question, (1) and (2) give an equivalence without a prescribed approximating form. There is a positive gap exactly when, for some fixed $J$,

~~~math
              \liminf_{Q\to\infty}Qd_{J,Q}<\sqrt{\pi/2}\,a_J .
~~~

If $h=0$, (2) excludes the strict inequality for every $J$. If $h>0$, then $M_J/a_J\to0$, and (1) proves the inequality for every sufficiently large fixed $J$. The rate $1/Q$ occurs in either case. A proof of a sufficiently small constant for the polynomial minima would decide the gap.
