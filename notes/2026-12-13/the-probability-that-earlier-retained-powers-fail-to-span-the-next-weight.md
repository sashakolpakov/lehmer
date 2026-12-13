# The probability that earlier retained powers fail to span the next weight

For $`h>0`$, choose independent Bernoulli-$`q`$ variables $`B_j`$. The total available weight strictly before a site, divided by that site's own weight in the real geometric list of ratio $`e^h`$, has the stationary law

```math
     V=\sum_{j\ge1}B_j e^{-hj}.
```

Put $`a=-\ln(1-q)`$, $`K=a/h`$, and $`\ell(v)=\ln(1-q+qe^{-v})`$. The following two convergent integrals determine the asymptotic probability that all the preceding retained sites together weigh less than the next site. Define

```math
     C(q)=\int_0^1\ell(v)\,\frac{dv}{v}
                      +\int_1^\infty(\ell(v)+a)\,\frac{dv}{v} .
```

For each fixed $`\epsilon>0`$, as $`K\to\infty`$ with $`0<q\le1-\epsilon`$, uniformly for $`u`$ in bounded real intervals,

```math
    \Pr\{V\le 1+u/K\}=
      (1+o(1))\frac{e^{a/2+u}}{\sqrt{2\pi K}}\,
          \exp\left(-K\ln K+K+\frac{C(q)}h\right).                    \tag{1}
```

The same equivalent holds with strict inequality. Conditional on $`V\le1`$, the variable $`K(1-V)`$ therefore converges in law to a mean-one exponential. As $`q\to0`$, dominated convergence gives $`C(q)/a\to-\gamma`$, with $`\gamma`$ Euler's constant, from the standard integral for the exponential integral at infinity. Thus the term of order $`K`$ in the log probability is $`(1-\gamma+o(1))K`$ in this regime. At fixed $`q`$ the integral in (1) retains the dependence on the discrete digits.

For almost every mask in the real ordinary binary word let $`R`$ be the lower limiting logarithmic size per site of its largest family of mutually more-than-one-separated sums. Then $`R\le h`$ and, uniformly in the same parameter regime,

```math
     0\le 1-R/h\le O_\epsilon(K\ln(2+K))\,\Pr\{V\le1\}.                \tag{2}
```

In particular this gives the second-order upper estimate $`-K\ln K+K+C(q)/h+O_\epsilon(\ln(2+K))`$ for the log relative loss, interpreted as $`-\infty`$ at zero loss. At Salem numbers below two, (2) holds for the ordinary masked support exponent and its large-prime reductions. The probability in (1) counts an actual failed local span condition. A failed condition permits a gap in the construction of separated sums. Estimating how often the full sumset ultimately retains that gap is a further question. [Deterministic construction and prime transfer](how-much-binary-growth-survives-a-random-mask-at-a-positive-real-conjugate.md)

## The product and its tilted law

Let $`L(t)=\mathbb E e^{-tV}`$. At $`t=K`$ its logarithm is the sum of $`F(jh)`$ for $`j\ge1`$, with $`F(w)=\ell(Ke^{-w})`$. Put $`p(v)=qe^{-v}/(1-q+qe^{-v})`$. The composite trapezoidal rule has error at most $`O(h)\int_0^\infty|F''(w)|dw`$ in this sum. After the change of variables $`v=Ke^{-w}`$ the integral is at most $`\int_0^K(p(v)+vp(v)(1-p(v)))\,dv\le 2a`$, using $`p'=-p(1-p)`$. Hence

```math
 \ln L(K)=\frac1h\int_0^K\ell(v)\frac{dv}{v}-\frac12\ell(K)+O(ha)
          =-K\ln K+C(q)/h+a/2+o(1).                                   \tag{3}
```

The discarded integral past $`K`$ after subtracting $`-a`$ is $`O_\epsilon(qe^{-K}/K)`$ before division by $`h`$.

Tilt the probability by $`e^{-KV}/L(K)`$. Under this law $`Z=KV`$ is the sum of independent $`y_j B_j`$ with $`y_j=Ke^{-hj}`$ and success probabilities $`p(y_j)`$. It has mean $`K+O_\epsilon(1)`$, variance $`K+O_\epsilon(1)`$ and sum of third absolute centered moments $`O_\epsilon(K)`$. For the mean and variance, replace each sum by its integral in logarithmic scale. The errors are $`O_\epsilon(q)`$ by the total variations of $`vp(v)`$ and $`v^2p(v)(1-p(v))`$ as functions of $`v`$. These variations are bounded by integrating their differentiated expressions using $`p(v)\le q e^{-v}/\epsilon`$. The two integrals multiplied by $`h`$ are $`\int_0^K p(v)\,dv`$ and $`\int_0^K v p(v)(1-p(v))\,dv`$. By integration by parts both equal $`a+O_\epsilon((1+K)qe^{-K})`$. The third-moment bound follows from $`\sum_j y_j^3p(y_j)=O_\epsilon(q/h)`$ by the same integral comparison.

## Unit intervals under the tilted law

In the tilted law the measures $`\sqrt K\,\mathcal L(Z-K)`$ converge against continuous compactly supported tests to $`(2\pi)^{-1/2}`$ times Lebesgue measure. Here are the details accounting for the discrete scales. The preceding moment bounds give the central limit theorem by Lyapunov's criterion and the uniform bound $`O_\epsilon(K^{-1/2})`$ on the mass of every interval of length one by Berry–Esseen. Both apply to the infinite sum by truncating its convergent moment series.

At frequency $`w`$ the modulus of the tilted characteristic function is at most

```math
         \exp\left[-2\sum_j p(y_j)(1-p(y_j))\sin^2(wy_j/2)\right].
```

For $`1\le y_j\le2`$ the probability factor is at least $`c_\epsilon q`$. Thus on $`|w|\le1`$ the bound is $`e^{-c_\epsilon K w^2}`$. On any compact interval $`\eta\le |w|\le T`$ away from zero the bound is $`e^{-c_{\epsilon,\eta,T}K}`$: the sum of the squared sines over those $`y_j`$ multiplied by $`h`$ converges uniformly to $`\int_1^2\sin^2(wv/2)dv/v`$, whose minimum there is positive. The relation $`q/h\asymp_\epsilon K`$ is uniform.

For a Schwartz test with compactly supported Fourier transform, Fourier inversion, the central limit theorem on the scale $`K^{-1/2}`$ and these majorants give the claimed limit. For a smooth compactly supported test multiply its rapidly decaying Fourier transform by smooth cutoffs of increasing compact support. The inverse transforms converge in the Schwartz topology. The unit-interval mass bound makes the approximation error after multiplication by $`\sqrt K`$ uniformly bounded by a constant times the error in the weighted sup norm with weight $`(1+|v|)^2`$. Approximation now gives the claim for continuous compactly supported tests.

The same convergence applies to $`e^v1_{v\le u}`$ and to $`e^v1_{v<u}`$. The discontinuity has zero limiting Lebesgue mass and the left tail is summable uniformly by the bound on unit intervals. It follows for every fixed $`u`$ that

```math
     \sqrt K\,\mathbb E_{\rm tilt}[e^{Z-K}1_{Z\le K+u}]
                         \longrightarrow e^u/\sqrt{2\pi} .
```

Monotonicity in $`u`$ and continuity of the limit give uniformity on compact intervals. Undoing the tilt multiplies the last expectation by $`e^K L(K)`$. This proves (1), also along any varying sequence of allowed parameters.

## From local span to the growth exponent

Use the run construction in the linked note with $`m=\lceil1/a\rceil`$, $`s=hm\asymp_\epsilon K^{-1}`$, $`k=\lceil3\ln(2+K)/s\rceil`$. Declare a block starting at $`jm`$ deficient when its actual preceding weight on $`km`$ sites, divided by $`e^{hjm}`$, is less than $`e^s`$. On a nondeficient block this preceding sum covers the weight at every site of the block. The deterministic run construction and its decreasing-event correlation estimate therefore apply with this definition. They give $`1-R/h\le(s+L)\delta/s`$ where $`L=\ln(1+e^{ks}+q/(e^h-1))=O_\epsilon(\ln(2+K))`$ and $`\delta`$ is the new deficiency probability.

The stationary sum $`V`$ is the sum of this preceding weight and the independent older contribution whose mean is at most $`K e^{-ks}=O(K^{-2})`$. The latter is at most $`1/K`$ with probability at least $`1/2`$ for all large $`K`$. It follows that $`\delta\le2\Pr(V\le e^s+1/K)`$. Since $`K(e^s-1)+1=O_\epsilon(1)`$, (1) bounds the right side by $`O_\epsilon(1)\Pr(V\le1)`$. This proves (2).

In the Poisson limit $`h\to0`$, $`q/h\to\lambda\in(0,\infty)`$ fixed, the Laplace product instead converges to $`\exp(\lambda\int_0^1(e^{-tv}-1)dv/v)`$. This is the generalized Dickman law, the sum of $`e^{-u}`$ over a rate-$`\lambda`$ Poisson process on the positive half line. Its probability of being at most one is $`e^{-\gamma\lambda}/\Gamma(1+\lambda)`$. Indeed its first arrival gives the distributional identity $`V_\lambda=e^{-T}(1+V_\lambda')`$ with $`T`$ exponential of rate $`\lambda`$ independent of the fresh $`V_\lambda'`$. Thus its distribution function on $`[0,1]`$ is $`c v^\lambda`$. The Laplace transform at infinity is asymptotic to $`e^{-\gamma\lambda}t^{-\lambda}`$, which gives $`c=e^{-\gamma\lambda}/\Gamma(1+\lambda)`$. Formula (1) keeps the Bernoulli correction for the growing-parameter discrete mask. [Generalized Dickman perpetuities](https://arxiv.org/abs/1706.08192)
