# The first drop at one imaginary argument of the Jacobi kernel

Let $G_m$ be the minimum of $`2^{\deg P}\|P^{[m]}\|_1`$ over minimal polynomials of nontorsion algebraic units. The polynomial $P^{[m]}$ has the $`m`$th powers of the roots, with multiplicity, and the norm sums the absolute coefficients. Put

~~~math
 y=\ln2,\quad m_j=64\cdot2^j,\quad g_j=\ln G_{m_j},\quad
 a_j=g_j/m_j,\quad \mu_j=a_j-a_{j+1},\quad h=\inf_P\ln M(P).
~~~

The score inequalities give $a_j\downarrow h$ and $\mu_j\ge0$. A first drop means that the degree-ten Lehmer polynomial loses strictly at one of the widths $m_j$. The previous comparison identifies this with $h<\ln\tau$, where $\tau$ is its Mahler measure. The uniform gap asks for $h>0$. [Score comparisons and persistence](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md)

Use the same loss sequence at every height and set, for $t>0$ and $z\in\mathbb C$,

~~~math
 H(t,z)=\sum_{j\ge0}\mu_j e^{-tj^2}\cos(jz).
~~~

This is the integral of the classical Jacobi kernel $\sum_{\ell\in\mathbb Z} e^{-t\ell^2}e^{i\ell(z-x)}$ against $\sum_{j\ge0}\mu_j\cos(jx)$ on the real circle with measure $dx/(2\pi)$. Orthogonality gives the identity, including at $j=0$. The kernel has the usual modular transformation by Poisson summation. Its input on the circle contains the unrestricted minima. Both results below use the single argument $z=i\ln2$. [Jacobi transformations](https://dlmf.nist.gov/20.7#viii)

## A separated range for the first drop

Put $`A(t)=512\sqrt{t/\pi}\,H(t,iy)`$. Then

~~~math
 \begin{aligned}
 &10\ln2\ \le\ \liminf_{t\downarrow0}A(t)
       \ \le\ \limsup_{t\downarrow0}A(t)\ \le\ 18\ln2
       &&\text{if the benchmark persists},
 \\ &\liminf_{t\downarrow0}A(t)\ \ge\ 56\ln2
       &&\text{after any first drop}.
 \end{aligned}
~~~

Write $\delta_j=2g_j-g_{j+1}=128\cdot2^j\mu_j$. The choice of imaginary argument cancels exactly one factor $2^{-j}$, giving

~~~math
 A(t)=2\sqrt{t/\pi}\sum_{j\ge0} e^{-tj^2}(1+4^{-j})\,\delta_j .
~~~

The $4^{-j}$ term tends to zero after normalization since $\delta_j=O(2^j)$. The remaining weights have total mass tending to one by the Gaussian integral, and the mass at each fixed index tends to zero. After a drop the established degree comparison gives a winning degree at least 56 on the tail. Root squaring then gives $\delta_j\ge56\ln2$ there. [Post-drop degree bound](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#a-strict-decrease-below-the-benchmark-is-permanent)

Under persistence write $g_j=m_j\ln\tau+b_j$. The benchmark has roots $\tau,\tau^{-1}$ and eight roots on the unit circle. Bounding the coefficient norm of the powered polynomial by the product of the coefficient norms of its linear factors gives

~~~math
    10\ln2\le b_j\le18\ln2+2\ln(1+\tau^{-m_j}).
~~~

Now $\delta_j=2b_j-b_{j+1}$. With $v_j=e^{-tj^2}$, the sum of $v_j(b_j-b_{j+1})$ is bounded in absolute value by $2\sup_j|b_j|$, by summation by parts and monotonicity of $v_j$. It disappears after normalization, yielding the first range. More generally, $\liminf A(t)<\infty$ is equivalent to attainment of $h$. An attaining degree-$`d`$ unit bounds $g_j-m_jh$ between zero and $2d\ln2$. Without attainment every winning degree tends to infinity, by finiteness of integral polynomials of bounded degree and bounded measure. Root squaring then makes $\delta_j\to\infty$.

## How much loss a square-indexed sequence of heights must see

The weaker positive-gap question admits a much larger allowed error. For integers $k\ge2$ take

~~~math
 t_k=\frac{y}{2k^2},\qquad B_k=2e^{-yk^2/2}H(t_k,iy),\qquad
 c_0=\frac{9}{4(\ln2)^3}.
~~~

Define the positive classical theta constant

~~~math
 m_y=\sum_{\ell\in\mathbb Z}e^{-2y(\ell-1/2)^2}
     =\sqrt{\frac{\pi}{2y}}\,
       \vartheta_4(0,e^{-\pi^2/(2y)}).
~~~

**Theorem.** If $h=0$, then

~~~math
              \limsup_{k\to\infty}\frac{k^7 B_k}{(\ln k)^3}
                         \ \ge\ 48c_0 m_y .
~~~

In particular $B_k=o((\ln k)^3/k^7)$ would prove a positive uniform gap. A strict upper bound below the displayed constant also suffices. This criterion permits $H(t_k,iy)$ itself to grow exponentially in $k^2$.

To prove it, complete the square. Every coefficient gets a positive weight,

~~~math
 B_k=\sum_{j\ge0}\mu_j
 \left(e^{-y(j-k^2)^2/(2k^2)}+e^{-y(j+k^2)^2/(2k^2)}\right).
~~~

Fix a large integer $R$. For $|k-\sqrt j|\le R$ and $j\to\infty$, the exponent of the first Gaussian is $-2y(k-\sqrt j)^2+O_y(R^3/\sqrt j)$, uniformly. For $j\ge(K+\sqrt K)^2$ these centers all have $k\ge K$ once $K$ is large. The omitted tail of the doubly infinite sum $\sum_{\ell\in\mathbb Z}e^{-2y(\ell-x)^2}$ for $|\ell-x|>R$ tends to zero uniformly in $x$. Its minimum over $x$ equals $m_y$. Indeed Poisson summation gives $`\sqrt{\pi/(2y)}\,\vartheta_3(\pi x,e^{-\pi^2/(2y)})`$. Each factor $1+2q^{2n-1}\cos(2\pi x)+q^{4n-2}$ in the theta product is minimized simultaneously at $x=1/2$. [Jacobi product](https://dlmf.nist.gov/20.5#i)

First taking $K$ large at fixed $R$, then increasing $R$, gives by positivity

~~~math
  \sum_{k\ge K} B_k\ \ge\ (m_y-o(1))
       (a_{\lceil(K+\sqrt K)^2\rceil}-h).
~~~

When $h=0$, Louboutin's degree-height estimate and the bound $\deg P=O(2^j)$ at a winning polynomial give $a_j\ge(c_0-o(1))(\ln j)^3/j^3$. Thus the right side is at least $(8c_0m_y-o(1))(\ln K)^3/K^6$. On the other hand $\sum_{k\ge K}(\ln k)^3/k^7\sim(\ln K)^3/(6K^6)$ by integral comparison. These bounds prove the theorem. [Degree-height estimate and its application to these scores](a-regularized-cusp-integral-for-the-first-drop-and-a-theta-test-for-a-positive-gap.md#an-estimate-along-a-single-sequence-of-heights) · [Voutier on Louboutin's estimate](https://arxiv.org/pdf/1211.3110#page=2)

The modular transformation supplies the uniform overlap constant $m_y$. The open estimate concerns the inputs $\mu_j$ selected by the polynomial minima. An upper bound on $A$ along arbitrarily small heights would establish attainment, and a bound strictly below $56\ln2$ in the lower limit would establish benchmark optimality. The separate bound on $B_k$ asks only for a positive gap.
