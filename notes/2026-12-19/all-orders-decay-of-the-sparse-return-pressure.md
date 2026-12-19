# All-orders decay of the sparse return pressure

The limiting sparse return pressure vanishes to every order at zero, with no condition on the contracting roots. The estimate is uniform in the multiplicity of the polynomial used to test the return. At finite width the error in the signed series is smaller than the [cubic bound](a-cubic-bound-for-sparse-signed-returns.md) by a factor of the log Mahler measure when the activity is sufficiently small.

The key point is that the derivative of the pressure bounds the mean of **every character whose label acts injectively by multiplication**. This also controls the neighboring characters in a second derivative identity. The resulting differential inequality gives an exponential dependence on the inverse activity.

## The estimates

Let $\beta$ be a nontorsion algebraic unit with minimal polynomial $P$ and $H=\ln M(\beta)$. For any integer $r\ge1$ with $h=rH\le1/2$, put

~~~math
              O=\mathbb Z[X]/(P^r),\qquad \alpha=X\bmod P^r.
~~~

For an integer $w\ge1$ let $Z_{w,r}(x)$ sum $`x^{|\mathrm{supp}\,b|}`$ over $`b\in\{0,\pm1\}^w`$ such that $P^r$ divides $\sum_{i<w}b_i X^i$. The empty support counts. On the character torus of the additive group of $O$, use Haar probability and angles $y_\xi$ in radians at $\xi\in O$. Put

~~~math
 F_I(t)=\int\exp\left(t\sum_{j\in I}\cos y_{\alpha^j}\right),
 \qquad \mathcal P(t)=\lim_{n\to\infty} n^{-1}\ln F_{[0,n)}(t).
~~~

Intervals here are on the integers. Write $L(\lambda)=\ln(e/\lambda)$.

**Theorem 1.** Uniformly in the unit, $r,w$ and $0<\lambda\le1$, for an absolute $c>0$,

~~~math
 \boxed{\begin{aligned}
   \frac{\mathcal P(\lambda h)}h
       &\ll \exp\left(-\frac{c}{\lambda^2 L(\lambda)}\right)
                                               +h\lambda^2,
   \\ \frac{\ln Z_{w,r}(\lambda h/2)}{wh}
       &\ll \exp\left(-\frac{c}{\lambda^2 L(\lambda)}\right)
                                               +h\lambda^3 .
 \end{aligned}}                                                       \tag{1}
~~~

In particular, along any sequence with $h\to0$, the upper limit of either normalized expression is $o(\lambda^A)$ as $\lambda\downarrow0$ for every fixed $A>0$. The order of these limits matters. The bounds still permit a positive limiting value at each fixed $\lambda>0$.

## Controlling every regular character

For finite $I\subset\mathbb N_0$, denote expectation under the normalized integrand of $F_I(t)$ by $\mathbb E_{I,t}$. Set

~~~math
 Q_I(\xi)=\mathbb E_{I,t}\cos y_\xi,\qquad
                 m=\mathcal P'_+(t).
~~~

Call $\xi$ regular if its reduction modulo $P$ is nonzero. Then multiplication by $\xi$ on $O$ is injective by polynomial division over the rationals. We claim

~~~math
                    0\le Q_I(\xi)\le m
                          \qquad(\xi\text{ regular}).                 \tag{2}
~~~

We give details including the pressure facts used below. Every character mean is nonnegative by expansion of the exponential in characters. It increases weakly under adding nonnegative cosine couplings at any labels. Indeed the covariance of two cosines is nonnegative by the [two-copy calculation](../2026-12-18/a-contour-shift-and-a-zero-interval-for-the-sparse-pressure.md#monotonicity-of-the-local-expectations). In the two copies substitute the sum and difference of two independent Haar characters. This preserves the joint law since doubling is onto on a torus. The two differences of cosines become products of sines, and expanding the common weight in products of cosines gives a nonnegative sum of squares. The proof uses no condition on the labels. Multiplication by $\alpha$ preserves Haar integration by the unit constant term of $P$. Thus the increments of $\ln F_{[0,n)}(t)$ are nondecreasing by inserting site zero before the later sites. They are bounded above by $t$. In particular the limit exists, is convex and $1$-Lipschitz, and for $`A_n(t)=Q_{\{1,\ldots,n\}}(1)`$,

~~~math
    \mathcal P(t)/t\le\lim_n A_n(t)+t/2,\qquad
                m\le\mathcal P(2t)/t .                               \tag{3}
~~~

For the first inequality integrate the mean at site zero as its coupling increases from zero to $t$, using that the variance of a cosine is at most one. The second follows by convexity.

To prove (2), put $U_n=\sum_{j<n}\cos y_{\alpha^j}$ and $V_n=\sum_{j<n}\cos y_{\xi\alpha^j}$, starting at zero. They have the same Haar law by injectivity, which makes the dual map onto. For $s\ge0$, Hölder gives

~~~math
              \ln\int e^{tU_n+sV_n}\le\ln F_{[0,n)}(t+s)
~~~

with equality at $s=0$. Differentiate there from the right. The derivative on the left divided by $n$ is at least $(1-o(1))Q_I(\xi)$ at fixed $I$ because for all but $O_I(1)$ sites $j$ the translate $j+I$ lies inside $[0,n)$. Use monotonicity and translation invariance. Bound the derivative on the right by a forward secant, divide by $n$, pass to the limit and then let the secant length decrease to zero. This proves (2).

## Projection identities at arbitrary multiplicity

Let $V$ be the real span in $\ell^2(\mathbb N_0)$ of the real and imaginary parts of

~~~math
        \left(\binom{i}{j}z^{i-j}\right)_{i\ge0}
                \quad(P(z)=0,\ |z|<1,\ 0\le j\lt r).
~~~

These are the Hasse coefficient functionals at the contracting roots. For orthogonal projection $\Pi$ onto $V$ write

~~~math
       a=1-e^{-2h},\quad u_i=\Pi e_i/\sqrt a,\quad
       x_i=\|u_i\|^2,\quad v_i=\langle u_0,u_i\rangle .
~~~

Then $U(\alpha^i)=u_i$ gives a well-defined additive map $U:O\to V$ by the divisibility condition. For any unit vector $e\in V$, put $\mu_e(i)=a|\langle e,u_i\rangle|^2$. These are probability weights by Parseval. We use

~~~math
          x_0=1,\qquad x_i\downarrow0,\qquad
          \mu_{u_0}(i)=e^{-2h}(x_{i-1}-x_i)\quad(i\ge1).               \tag{4}
~~~

Indeed in the complex Hardy space the orthogonal complement consists of functions vanishing to order at least $r$ at the contracting roots, by the coefficient functionals and conjugation invariance. It is the image of multiplication by the finite Blaschke product $B$ of those roots with multiplicity $r$. Division after removing the zeros preserves the boundary norm. Normalize $B(0)=e^{-h}$ by the unit norm and write $b_i$ for its coefficients. The orthonormal basis $X^j B$ of the complement gives

~~~math
        ax_i=1-\sum_{j=0}^i|b_j|^2,\qquad
                   a v_i=-e^{-h} b_i\quad(i\ge1),
~~~

with the first formula also at zero. This proves (4). In particular, for any interval $J\subseteq[0,1]$,

~~~math
               \sum_{i\ge1:x_i\in J}\mu_{u_0}(i)\le |J|+O(h)          \tag{5}
~~~

since each increment is at most $e^{2h}-1$.

Take $`I=\{1,\ldots,n\}`$ and suppress its subscript in $Q$. Put $t=\lambda h$ and $\ell(\xi)=\langle e,U(\xi)\rangle$. We keep the individual means in the [second derivative bound (6)](a-cubic-bound-for-sparse-signed-returns.md#a-second-derivative-of-the-tilted-integral),

~~~math
  |\ell(\xi)|^2 Q(\xi)
   \le \frac{t}{a}\sum_{i\in I}\mu_e(i)
        \left[Q(\alpha^i)+\frac{Q(\xi+\alpha^i)+Q(\xi-\alpha^i)}2\right].
                                                                         \tag{6}
~~~

For clarity, integrate by parts twice in the translation direction given by the additive functional $\ell$. The second derivative of the density divided by itself is
$t^2(\sum_i\ell(\alpha^i)\sin y_{\alpha^i})^2-t\sum_i\ell(\alpha^i)^2\cos y_{\alpha^i}$.
Its integral against the density vanishes. Thus the squared term multiplied by $-\cos y_\xi$ contributes at most its unmultiplied integral, giving (6) by the cosine product identity.

## Feedback from the derivative of the pressure

We prove the following bound with an absolute constant, uniformly in $n$,

~~~math
                 A_n(t)\ll\lambda^2 L(\lambda)m+t .                   \tag{7}
~~~

We also use another bound for the signed series,

~~~math
                 A_n(t)\ll\lambda m .                                \tag{8}
~~~

Indeed (8) follows directly from (6) at $\xi=1$ and $e=u_0$, since $1\pm\alpha^i$ are regular for $i\ge1$. If $m<h$ this also proves (7). Assume $m\ge h$ and write $q(\xi)=Q(\xi)/m$.

For a regular $\xi$ and $`R=\|U(\xi)\|>0`$, use (6) in the direction of $U(\xi)$. At most one choice of an index and sign has $\xi\pm\alpha^i$ nonregular, since distinct powers of $\beta$ never agree up to sign. Each weight is at most $a$. Hence the exceptional term before division by $m$ costs at most $t$, and the others use (2). Thus

~~~math
      q(\xi)\le\min(1,C\lambda/R^2) \qquad(\xi\text{ regular}),         \tag{9}
~~~

using $t/m\le\lambda$. At $R=0$ use the bound one.

Apply (6) again to a regular $\xi$, now with $e=u_0$, and write $b=|\langle u_0,U(\xi)\rangle|$. Suppose $R\le2$. The sum of $\mu_{u_0}(i)q(\alpha^i)$ is $O(h+\lambda L(\lambda))$. Indeed by (9) and (5) the weight of $q(\alpha^i)>z$ for $0<z<1$ is at most $\min(1,C(\lambda/z+h))$. Integrate over $z$. For either sign, retaining only regular neighbors, the weighted sum of $q(\xi\pm\alpha^i)$ is

~~~math
                         O(h+\lambda L(\lambda)+R\sqrt\lambda).
~~~

To see this, $q(\xi\pm\alpha^i)>z$ requires $|\sqrt{x_i}-R|\le C\sqrt{\lambda/z}$ by (9). The allowed interval of $x_i$ has length at most $C'(R\sqrt{\lambda/z}+\lambda/z)$. Apply (5) and integrate over $\lambda\le z\le1$, using the trivial bound for $z<\lambda$. The possible nonregular neighbor again costs at most $t/m$. Since $\lambda h\le t/m$ this yields

~~~math
             b^2 q(\xi)\ll\lambda^2 L(\lambda)
                                      +R\lambda^{3/2}+t/m .
~~~

For $b>0$, bound the minimum of $\lambda^{3/2}R/b^2$ and the term $\lambda/R^2$ in (9) by their geometric interpolation with weights $2/3,1/3$. Thus

~~~math
     q(\xi)\ll\min\left(1,(\lambda/b)^{4/3}
                       +\frac{\lambda^2 L(\lambda)+t/m}{b^2}\right).   \tag{10}
~~~

For the regular labels $\xi=1\pm\alpha^i$ we have $R\le2$ and
$b\ge1-|v_i|\ge(1-x_i)/2$. By (4), the weighted sum in $i$ of the right side of (10) is bounded by an absolute constant times

~~~math
 \int_0^1\left[\min(1,(\lambda/s)^{4/3})
       +\min\left(1,\frac{\lambda^2 L(\lambda)+t/m}{s^2}\right)\right]ds
             \ll\lambda\sqrt{L(\lambda)}+\sqrt{t/m}.
~~~

Indeed use the right endpoints $s=1-x_i$ of a partition starting at zero and the decreasing integrands. Substitute into (6) at $\xi=1$, also using the estimate on the weighted sum of $q(\alpha^i)$. We obtain

~~~math
        A_n(t)\ll\lambda m(h+\lambda L(\lambda)+\sqrt{t/m})
                   \ll\lambda^2 L(\lambda)m+t,
~~~

which proves (7).

## Integrating the inequality

Put $p(\lambda)=\mathcal P(\lambda h)/h$. This is convex and $1$-Lipschitz with $p'_+(\lambda)=m$. Equations (3) and (7) give for an absolute $C>0$

~~~math
         p(\lambda)\le C\lambda^3 L(\lambda)p'_+(\lambda)
                                      +Ch\lambda^2 .                  \tag{11}
~~~

This differential inequality pays for a whole interval of activities. Let $B(\lambda)=C\lambda^3 L(\lambda)$ and choose an absolute $\lambda_0>0$ sufficiently small that $2B(\lambda)\le\lambda/2$ for $0<\lambda\le\lambda_0$. Subtract $2Ch\lambda^2$ from $p$ to define $p_0$. Then $p_0\le Bp_0'$ almost everywhere on that interval. Integration with an integrating factor gives

~~~math
     p_0(\lambda)\le p_0(\lambda_0)
          \exp\left(-\int_\lambda^{\lambda_0}\frac{ds}{B(s)}\right).
~~~

For $\lambda\le\lambda_0/2$, the integral just over $[\lambda,2\lambda]$ is at least $c/(\lambda^2 L(\lambda))$. Since $p\le\lambda$ and the constants are absolute, this proves the pressure bound in (1) throughout the stated range.

### Removing the diagonal for signed returns

Use $0<\lambda\le1/8$, $t=\lambda h$ and $u=2t$. By the pressure estimate at $2u$ and (3), for a possibly smaller absolute $c>0$,

~~~math
        \mathcal P'_+(u)\ll u+
                  \lambda^{-1}\exp\left(-\frac{c}{\lambda^2 L(\lambda)}\right).
~~~

Write $e^{u\cos y}=\sum_{k\in\mathbb Z}D_k(u)e^{iky}$. The coefficients are nonnegative and symmetric, $1\le D_0(u)\le e^u\le2$, $D_1(u)\ge u/2$ and $\sum_{k\ge2}D_k(u)\ll u^2$. As in [the one-site normalization](a-cubic-bound-for-sparse-signed-returns.md#removing-the-one-site-constant-term), every Fourier coefficient of $1+t\cos y$ is bounded by the corresponding coefficient of $e^{u\cos y}/D_0(u)$. Thus $Z_{w,r}(t/2)\le F_{[0,w)}(u)/D_0(u)^w$.

For $`I=\{1,\ldots,n\}`$, the ratio from adjoining site zero is

~~~math
 \frac{F_{[0,n+1)}(u)}{D_0(u) F_I(u)}
    =1+2\sum_{k\ge1}\frac{D_k(u)}{D_0(u)}\,Q_I(k)
    \le 1+O\big((u\lambda+u^2)\mathcal P'_+(u)\big).
~~~

Here the means are at coupling $u$. Use (8) for $k=1$ and (2) for $k\ge2$, since nonzero integers are regular. The ratio is one for an empty interval. Multiplying the ratios proves the second line of (1). For larger $\lambda$ use the sum over all signed words.

## Consequences at one prime and for derivative readings

Take the [selected near-minima](all-short-strides-at-one-near-minimum-in-the-original-prime.md#the-finite-conclusion) under failure of uniform exponential growth. Write $n=2^j$ for the bit length of the prime, $y$ for the multiplier, $\rho$ for its log binary support divided by $n$ and $T=\ln(1/\rho)$. For $w\le n$ define $Z_{w,r}$ by requiring all first $r$ coefficients of $\sum_{i<w} b_i(y+v)^i$ to vanish in the prime field. For $1\le r\le \lfloor\rho^{-1/6}/T^7\rfloor+1$ the [lift of the Hasse coefficients](each-additional-derivative-costs-more-than-the-previous-one.md#identifying-all-the-collisions) gives exactly the same series as at the lifting polynomial $P$, with $H\sim\rho$. Hence for $0<\lambda\le1$,

~~~math
 \boxed{\displaystyle
    \sup_{1\le w\le n}\frac{\ln Z_{w,r}(\lambda r\rho/2)}{wr\rho}
       \ll\exp\left(-\frac{c}{\lambda^2 L(\lambda)}\right)
                                            +r\rho\lambda^3 .}        \tag{12}
~~~

Here the absolute $c$ may decrease. Indeed use parameter $\lambda\rho/H$ in (1) for $\lambda\le1/2$, and the trivial bound otherwise. At the original activity $\rho/2$ this gives

~~~math
    \sup_{1\le w\le n}\frac{\ln Z_{w,r}(\rho/2)}{w\rho}
       \ll r\exp\left(-\frac{c r^2}{\ln(er)}\right)+\frac{\rho}{r}.
~~~

In particular the right side is $O(\rho/r)$ once $r\ge C\sqrt{T\ln T}$ with $C$ sufficiently large. The first term is then negligible even after division by $\rho/r$.

### A random mask with no collision

Choose $m$ positions uniformly without replacement from $[0,n)$. For an absolute $c_0>0$, all the $2^m$ binary inputs on this mask have distinct vectors of their first $r$ readings with probability tending to one whenever

~~~math
                    m=o\big((n^2r\rho)^{1/3}\big).
~~~

When $r\to\infty$, the same conclusion holds for every $m\le c_0(n^2r^2\rho)^{1/3}$. Indeed set $M=(n^2r^2\rho)^{1/3}$. In (12) with $w=n$ and $\lambda=2M/(nr\rho)$ the exponential term multiplied by $nr\rho$ is $o(1)$ uniformly. This follows from $\rho\gg j^{-3}$ and $r\ge1$, so $\lambda\le 2j^2 n^{-1/3}$ up to a constant. Thus

~~~math
                  \ln Z_{n,r}(M/n)\ll r .
~~~

A nonzero return has at least $r+1$ occupied sites. Otherwise the first rows of the Hasse evaluation matrix on its $s\le r$ occupied positions give an invertible $s$ by $s$ matrix. After scaling rows and columns by powers of $y$ its determinant is the Vandermonde on those positions divided by $\prod_{j=0}^{s-1} j!$, nonzero since $p>n$.

A fixed support of size $s$ lies in the mask with probability at most $(m/n)^s$. For $m\le M$ a union bound and the support lower bound now give failure probability at most

~~~math
            Z_{n,r}(m/n)-1
               \le (m/M)^{r+1}\big(Z_{n,r}(M/n)-1\big)
               \le (m/M)^{r+1}\exp(C_1 r).
~~~

This proves both claims, taking $c_0<e^{-C_1}$ in the growing case. In particular for $r=1$ the threshold guaranteed here is $o((n^2\rho)^{1/3})$, an improvement over $o((n\rho)^{2/3})$ as $\rho\to0$.

The argument shows that the pressure can be extremely small at low activity even in a hypothetical sequence of units of vanishing log measure. It gives no zero interval at fixed positive activity and leaves the uniform growth question open.
