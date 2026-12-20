# Periodic and Euclidean Laplace increments on the powers

Write $`\|t\|`$ for distance to the nearest integer and put $a=2e^{-1/2}-1>0$. Let $v_0,\ldots,v_{j-1}\in\mathbb Z^d$ span $\mathbb R^d$, and let $v_j\in\mathbb Z^d$ be any new column. Use probability measure on the unit torus. For $s=j,j+1$ define

~~~math
   L_s=\int_{\mathbb T^d}\exp\left(-\sum_{i\lt s}\|v_i^{\mathsf T}y\|\right)dy,
   \qquad I_s=\int_{\mathbb R^d}\exp\left(-\sum_{i\lt s}|v_i^{\mathsf T}y|\right)dy,
   \qquad g=\ln\frac{L_j}{L_{j+1}},\quad
          \gamma=\ln\frac{I_j}{I_{j+1}} .
~~~

## A comparison independent of dimension

We have

~~~math
        \boxed{\displaystyle
                1-e^{-g}\ge a(1-e^{-\gamma}).}                         \tag{1}
~~~

The constant is best possible for general spanning lists. Take $d=j=1$, $v_0=1$ and $v_1$ a positive integer tending to infinity. Then $I_2/I_1=1/(1+v_1)$ and $`L_2/L_1\to\int_{\mathbb T}e^{-\|t\|}\,dt=1-a`$ by the Riemann sums on the $v_1$ equal subintervals.

Let $\mu$ be the probability on the torus with density proportional to the integrand for $L_j$, and $\nu$ the probability on $\mathbb R^d$ with density proportional to

~~~math
                         e^{-3\sum_{i\lt j}|v_i^{\mathsf T}y|}.
~~~

In fact the same two measures satisfy

~~~math
       \boxed{\displaystyle
        \int\cos(2\pi h^{\mathsf T}y)\,d\mu(y)
         \le \int\cos(2\pi h^{\mathsf T}y)\,d\nu(y)
                                 \qquad(h\in\mathbb Z^d).}            \tag{2}
~~~

The factor three will allow a comparison by positive Fourier coefficients. The proof keeps all the translates that arise on expanding the periodic density.

## A consequence for the prime cycle at weight one

Take $j\ge4096$, $n\ge j^2$, an $n$-bit prime $p$, and $x$ of order at least $n$ modulo $p$. Put

~~~math
     U_s=\frac1p\sum_{r\bmod p}
          \exp\left(-\sum_{i\lt s}\|r x^i/p\|\right),\qquad
     u=\ln(U_j/U_{j+1}),\qquad \epsilon=2^{1-j/16}.
~~~

If $u\le1/100$ and $1536(u+\epsilon)<(\ln2)/4$, there is a nontorsion algebraic unit $\alpha$ reducing to $x$ with degree $d$ and log Mahler measure $H$ satisfying

~~~math
  \boxed{\displaystyle
       1-e^{-(u+\epsilon)}
          \ge a\max\{1-2^{-d/j},\,1-e^{-H}\},
      \qquad d\le\frac{2j}{a}(u+\epsilon).}                           \tag{3}
~~~

To see this, take the polynomial given by the [local inverse at weight one](a-degree-j-certificate-from-one-phase-ratio-with-exponentially-small-error.md#a-local-inverse-bound-at-weight-one). It has degree $d\le j$. In its power basis let $v_i$ represent $\alpha^i$. The transfer (6) there gives $|g-u|\le\epsilon$, since $L_s$ is the native return probability in that argument by Fourier expansion on the torus. For these columns the [Euclidean Laplace comparison (3) and limiting slope](the-cost-of-a-single-new-power-in-a-prime-cycle.md#a-concave-log-cost-for-the-integral) give

~~~math
                         \gamma\ge\max\{d\ln 2/j,H\}.
~~~

Now use (1), $1-2^{-t}\ge t/2$ on $[0,1]$ and $1-e^{-s}\le s$ for $s\ge0$. This proves (3). In particular, if $u\to0$ the recovered degree is $o(j)$. A sharper coefficient on $H$ in this regime is given at the end.

## Comparing the circular costs

Consider the periodization of a Laplace density,

~~~math
        P(t)=\sum_{k\in\mathbb Z}e^{-3|t-k|}
              =\frac{\cosh(3(1/2-\|t\|))}{\sinh(3/2)} .
~~~

We first show that replacing the product of $`e^{-\|t\|}`$ factors defining $\mu$ by the corresponding product of $P(t)$ factors increases every cosine expectation in the weak sense. The difference of costs
$`\phi(t)=-\ln P(t)-\|t\|`$ is a constant plus an absolutely convergent sum of $1-\cos(2\pi l t)$ with nonnegative coefficients.

Indeed the second distributional derivative of $-\ln P$ on the circle is

~~~math
          6\tanh(3/2)\delta_0-9\mathop{\mathrm{sech}}^2(3(1/2-\|t\|)),
~~~

and that of $`\|t\|`$ is $2\delta_0-2\delta_{1/2}$. At nonzero even frequencies the Fourier coefficient of the displayed measure is nonnegative by its zero total mass and the bound $\cos\le1$. At an odd frequency $l$ it is

~~~math
        \int_{-1/2}^{1/2} 9\mathop{\mathrm{sech}}^2(3s)
                                (1+\cos(2\pi l s))\,ds
                    \ge \tfrac34\cdot6\tanh(3/2)>4 .
~~~

For the inequality decompose the even weight, decreasing on the positive half, into indicators of centered intervals by integration over its levels. The mean of the cosine on each such interval is $\sin y/y$ for some $y\ge0$, hence at least $-1/4$. This follows on $[\pi,4]$ from $\sin y\ge-(y-\pi)$ and elsewhere from nonnegativity before $\pi$ and the bound $-1$ after $4$. Subtracting the second derivative of $`\|t\|`$ thus leaves nonnegative coefficients, since the subtracted coefficients are zero for even $l$ and four for odd $l$. Dividing by $-4\pi^2l^2$ proves the claim about $\phi$.

Under a density on $\mathbb T^d$ proportional to an exponential of a nonnegative summable linear combination of cosines of integral frequencies, the covariance of any two such cosines is nonnegative. Apply the [two-copy argument](the-optimal-rate-from-one-new-power-on-an-arbitrarily-short-prefix.md#diminishing-increments-on-the-prime-cycle). In the covariance integral use the two points $y+z,y-z$ for independent Haar variables $y,z$. This map preserves product Haar measure since it is a surjective group homomorphism. Each pair of cosine terms in the exponent becomes twice a product of the same cosine in $y$ and $z$. The difference of each tested cosine becomes minus twice the product of the corresponding sines. Expanding the exponentials, the integral of the product of both differences against both density factors is a sum of nonnegative multiples of squares. After normalization the expression is twice the covariance. All expansions converge absolutely. Interpolate by adding the cost $\phi$ with coefficient increasing from zero to one at all sites. Each derivative of a cosine expectation is a nonnegative sum of these covariances. This proves the desired comparison.

## Integrating the translated Gaussians

Use the Gaussian mixture identity

~~~math
       e^{-3|t|}=\int_0^\infty e^{-q t^2}\,d\lambda(q),
       \qquad
       d\lambda(q)=\frac{3}{2\sqrt\pi}\,q^{-3/2}e^{-9/(4q)}\,dq .
~~~

For example substitute $s=3/(2\sqrt q)$. The integral becomes
$`2\pi^{-1/2}\int_0^\infty e^{-s^2-c^2/s^2}\,ds`$ with $c=3|t|/2$. Differentiating in $c>0$ and substituting $s\mapsto c/s$ shows that its derivative is minus twice its value. The value at zero is one.

Let $V$ be the $j$ by $d$ matrix with rows $v_i^{\mathsf T}$ for $i<j$. Take $q=(q_i)_{i<j}$ with all $q_i>0$ and set

~~~math
      G_q=\sum_{i\lt j} q_i v_i v_i^{\mathsf T},\qquad
      D_m(q)=\min_{y\in\mathbb R^d}\sum_{i\lt j}q_i(v_i^{\mathsf T}y-m_i)^2 ,
      \qquad
      \Theta(q)=\sum_{m\in\mathbb Z^j/V\mathbb Z^d}e^{-D_m(q)} .
~~~

In the sum choose one representative of each coset. Changing it by $Vz$ for $z\in\mathbb Z^d$ translates the minimizer by $z$ and preserves the minimum. Expanding all periodic factors at fixed $q$, group translates by this quotient. In each class the integral over the unit cube summed over the shifts $Vz$ is the integral over $\mathbb R^d$, by tiling and injectivity of $V$. The same holds with the extra cosine of any frequency $h\in\mathbb Z^d$.

Let $y_m$ be the unique minimizer for $D_m(q)$. Completing the square gives the contribution of a class to the mass and the normalized cosine expectation in that class,

~~~math
   \frac{\pi^{d/2}}{\sqrt{\det G_q}}\, e^{-D_m(q)},
   \qquad
   \cos(2\pi h^{\mathsf T}y_m)\,
                   \exp(-\pi^2 h^{\mathsf T}G_q^{-1}h).
~~~

All mass sums are finite at fixed $q$ by uniform convergence of the periodized Gaussian series on the cube. Integration in $q$ is justified first for the masses by Tonelli and then for cosines by domination by the masses. The total is finite since $P$ is bounded.

Define the probability law $\mathbb P$ on the positive orthant by normalizing

~~~math
                   (\det G_q)^{-1/2}\prod_{i\lt j}d\lambda(q_i) .
~~~

Its normalizer times $\pi^{d/2}$ equals the finite mass for $\nu$, by the same mixture without translates. Its expectation of $\Theta$ is finite and positive by the preceding mass formula. Dropping the cosine factor by its upper bound one gives, for $f_h(q)=\exp(-\pi^2 h^{\mathsf T}G_q^{-1}h)$,

~~~math
       \int\cos(2\pi h^{\mathsf T}y)\,d\mu(y)
                        \le \frac{\mathbb E_{\mathbb P}[\Theta f_h]}
                                  {\mathbb E_{\mathbb P}\Theta}.
                                                                         \tag{5}
~~~

## Why the translate weights can be removed

Each $D_m(q)$ is increasing in every coordinate in the weak sense, by its definition as a minimum. Hence $\Theta$ is decreasing. The function $f_h$ is increasing by inverse order of positive definite matrices. Under $\mathbb P$ such functions have nonpositive covariance. Indeed the log of its Lebesgue density $r$ satisfies

~~~math
       \partial_{q_i}\partial_{q_l}\ln r(q)
                     =\tfrac12(v_i^{\mathsf T}G_q^{-1}v_l)^2\ge0
                                     \qquad(i\ne l).
~~~

Here is a proof of the required association property. First restrict to a closed box inside the positive orthant. For any positive smooth density with these mixed derivative signs, two bounded increasing functions have nonnegative covariance. In one variable use two independent copies and multiply their ordered differences. For induction, condition on the last variable. The conditional density in the remaining variables has the same signs. Moreover, increasing the conditioning value from $s$ to $t$ changes this density by a likelihood ratio increasing in every remaining coordinate, by integrating the mixed derivatives of $\ln r$ from $s$ to $t$. By induction, tilting by that ratio can only increase the mean of any increasing function of the remaining variables. Consequently the conditional expectations of both original functions are increasing in the last variable, including their direct dependence on it. The conditional covariance formula and the one-variable case complete the induction.

Apply the result to $f_h$ and $-\min(\Theta,R)$ on growing boxes, pass to the full orthant by bounded convergence, then send $R$ to infinity using integrability of $\Theta$. Thus (5) is bounded above by $\mathbb E_{\mathbb P} f_h$. By the unshifted Gaussian integral this is exactly the cosine expectation under $\nu$, proving (2).

## Recovering the increment

The Fourier coefficients of $`e^{-\|t\|}`$ are

~~~math
       p_l=\frac{2(1-(-1)^l e^{-1/2})}{1+4\pi^2l^2},
                       \qquad l\in\mathbb Z .
~~~

They are positive and sum to one, with $p_0=1-a$. Apply (2) at all multiples of $v_j$ and sum with these weights. We get

~~~math
             e^{-g}\le \int e^{-\|v_j^{\mathsf T}y\|}\,d\nu(y).
~~~

Under $\nu$ the scalar $v_j^{\mathsf T}y$ is a mixture of centered Gaussians with variances $v_j^{\mathsf T}G_q^{-1}v_j/2$ under $\mathbb P$. For a standard normal $Z$ and any $\sigma\ge0$ we claim

~~~math
   \mathbb E(1-e^{-\|\sigma Z\|})
                \ge a\,\mathbb E(1-e^{-3|\sigma Z|}).                 \tag{6}
~~~

Indeed for $\sigma\ge1/4$ the left side is at least $a(1-e^{-2\pi^2\sigma^2})$ by the Fourier coefficients above. Jensen bounds the right side by $a(1-e^{-3\sigma\sqrt{2/\pi}})$, proving this case. For $\sigma\le1/4$ keep only $|Z|\le2$, so the absolute value does not wrap. Since $1-e^{-t}\ge2(1-e^{-1/2})t$ for $0\le t\le1/2$, the left side is at least

~~~math
       2(1-e^{-1/2})(1-e^{-2})\sigma\sqrt{2/\pi}
                      \ge 3a\sigma\sqrt{2/\pi}.
~~~

The last coefficient inequality follows already from $e^{-1/2}<0.607$ and $e^{-2}<0.136$. This proves (6) by $1-e^{-t}\le t$.

Integrate (6) over the Gaussian mixture. Under $\nu$ the mean of $e^{-3|v_j^{\mathsf T}y|}$ is $I_{j+1}/I_j$ by scaling the integration variable by three. This proves (1).

## The coefficient of log measure at small increments

Along any sequence of the prime inputs with $j\to\infty$ and $u\to0$, the units in (3) satisfy

~~~math
                         u\ge (1-o(1))H .                              \tag{7}
~~~

The [single-phase Gaussian estimate (4)–(5)](the-fixed-weight-phase-cost-with-an-exponential-error-in-the-reciprocal.md#returning-to-the-integral-at-the-algebraic-unit) gives $g\ge\Phi_2(H)\ge H-O(\sqrt H e^{-1/(4H)})$ directly. By (3), $H\to0$ and $u+\epsilon\ge a/(2j)$ since $d\ge1$. Therefore $\epsilon=o(u)$ and (7) follows.

In particular, any sequence with vanishing fixed-weight test has both $H\le(1+o(1))u$ and $d=O(ju)$ for a single unit at each input. These simultaneous constraints do not yet rule out such a sequence.
