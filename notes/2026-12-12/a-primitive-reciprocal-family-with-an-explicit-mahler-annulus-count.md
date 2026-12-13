# A primitive reciprocal family with an explicit Mahler annulus count

For every odd prime $\ell$ put
```math
         F_\ell(X)=X^{2\ell}-X^{\ell+1}-X^\ell-X^{\ell-1}+1.
```
These polynomials are irreducible and reciprocal. Every one of their roots $z$ satisfies $|\log|z||<2/\ell$, and every positive power of a root still generates its full degree-$`2\ell`$ field. Nevertheless, for $`0<a<\mathop{\mathrm{arcosh}}(3/2)`$ the exterior annuli satisfy
```math
     \lim_{\ell\to\infty}\frac1\ell
          \#\{z:F_\ell(z)=0,\ \ell\log|z|>a\}
       =\frac1\pi\arccos(\cosh a-\tfrac12).                              \tag{1}
```
The proportion with modulus strictly bigger than one, relative to $\ell$, tends to $1/3$. Integrating the radial count gives the strictly positive limit
```math
    \lim_{\ell\to\infty}\log M(F_\ell)
         =\frac1\pi\int_0^{\pi/3}\mathop{\mathrm{arcosh}}(\tfrac12+\cos t)\,dt
         <\tfrac13\mathop{\mathrm{arcosh}}(3/2)<0.321.                        \tag{2}
```
The limit is about $0.25133$. The positive mass comes from order $\ell$ contributions of order $1/\ell$. Constants in (1) and (2) follow from directly counting complex roots.

## Irreducibility and the largest conjugate

Let $C_k(T)$ be the monic integral trace polynomial determined by $C_k(X+X^{-1})=X^k+X^{-k}$ for $k\ge1$. Modulo $\ell$ we have $C_\ell(T)=T^\ell$. Thus $C_\ell(T)-T-1$ reduces to an irreducible polynomial: at any root $v$ one has $v^{\ell^b}=v+b$ in characteristic $\ell$, and the first positive return is at $b=\ell$. The trace polynomial is irreducible over $\mathbb Q$. At $T=-2$ its value is $-1$. At $T=2\cos((\ell-1)\pi/\ell)$ its value is $1-T>0$. Some trace root therefore lies in $(-2,2)$, giving a real embedding at which $T^2-4$ is negative. It cannot be a square in the trace field. Adjoining either solution of $X+X^{-1}=T$ doubles the degree, proving irreducibility of $F_\ell$.

There is a unique positive solution $A$ of $\cosh(\ell A)=\cosh A+1/2$, and $A<2/\ell$ by evaluating at zero and $2/\ell$ and differentiating the difference. The root $e^A$ is the unique root of largest modulus. Indeed if $z=e^{b+i\theta}$ is any root with $b>0$, write the real and imaginary parts of $z^\ell+z^{-\ell}=1+z+z^{-1}$. They give
```math
   1=\left(\frac{1+2\cosh b\cos\theta}{2\cosh(\ell b)}\right)^2
       +\left(\frac{\sinh b}{\sinh(\ell b)}\right)^2(1-\cos^2\theta).
```
This is strictly convex in $\cos\theta$, since $\tanh b<\tanh(\ell b)$. Its linear coefficient is positive, so its maximum occurs only at $\cos\theta=1$. Thus $\cosh(\ell b)\le\cosh b+1/2$, with equality only for the positive real root. This proves the bound on every modulus by reciprocity. If two distinct conjugates had quotient a root of unity, send the first by an automorphism of the splitting field to $e^A$. The second conjugate would have the same maximal modulus, which is impossible. Consequently raising to any positive integer power preserves all $2\ell$ distinct conjugates.

## Resolving the annuli

Set $\theta_k=2\pi k/\ell$ using representatives in $[-\pi,\pi]$ and put $z=\exp(i\theta_k+w/\ell)$. The root equation becomes
```math
                       \cosh w=\tfrac12+\cosh(i\theta_k+w/\ell).
```
Remove fixed $\epsilon$-neighborhoods of the two angles $\pm\pi/3$. For $|\theta_k|<\pi/3-\epsilon$ the limiting equation has two simple real solutions $w=\pm g(\theta_k)$, with $`g(t)=\mathop{\mathrm{arcosh}}(1/2+\cos t)`$. The perturbed equation has one solution at each of $\pm g(\theta_k)+O_\epsilon(1/\ell)$, uniformly by Rouché's theorem. Indeed on a circle of radius $C_\epsilon/\ell$ about either simple solution, the first-order term dominates the uniformly $O(1/\ell)$ perturbation for large fixed $C_\epsilon$. These give exactly one exterior and one interior root in the pair.

For $|\theta_k|>\pi/3+\epsilon$ use $w=iv$. The real limiting solutions $v=\pm\arccos(1/2+\cos\theta_k)$ are simple and stay in $[-2\pi/3,2\pi/3]$. The perturbed equation $\cos v=1/2+\cos(\theta_k+v/\ell)$ has two real solutions within $O_\epsilon(1/\ell)$ of them by the intermediate value theorem and the uniform nonzero limiting derivative. Both roots are exactly on the unit circle. The pairs found at different $k$ are disjoint since their phases lie within less than $\pi/\ell$ of their respective centers. At most $O(\epsilon\ell+1)$ roots remain by the degree count. Riemann sums for the exterior branches, and then $\epsilon\downarrow0$, prove (1) and the assertion about all exterior roots. The level sets $g(t)=a$ have zero angular measure at the stated thresholds. The uniform bound $\ell|\log|z||<2$ permits integration and gives (2). For instance the integral is bounded below by $`\mathop{\mathrm{arcosh}}((1+\sqrt3)/2)/6`$ on $[0,\pi/6]$ alone.

## Exact exterior counts and the nearest strict contraction

For primes $\ell>3$, every mesh center $\theta_k$ lies at least $\pi/(3\ell)$ from both transition angles. Thus the two unperturbed solutions $w_0$ in each cell have magnitude at least $c/\sqrt\ell$ and satisfy $|\sinh w_0|\ge c'|w_0|$. On the circle of radius $C/\ell$ about either solution the unperturbed function has modulus at least $c'|w_0|C/\ell-O(C^2/\ell^2)$, and the perturbation has modulus $O(|w_0|/\ell+C/\ell^2)$. The same fixed large $C$ works in every cell. The real intermediate-value argument for imaginary solutions is uniform by the same derivative estimate. These cells account for the whole degree, giving exactly $2\lfloor\ell/6\rfloor+1$ exterior roots at all sufficiently large primes.

Write $w=b+iy$ on the exterior branch with center $\theta_k$. Uniformly $|y|=O(1/\ell)$ and $b=g(\theta_k)+O(1/\ell)$. The real equation gives
```math
      \cosh b\cos y=\tfrac12+\cosh(b/\ell)\cos(\theta_k+y/\ell),
            \qquad |b-g(\theta_k)|\ll \ell^{-2}/g(\theta_k).
```
Indeed subtracting $\cosh g(\theta_k)=1/2+\cos\theta_k$ gives $O(\ell^{-2})$ in the hyperbolic cosine. Since $g$ is bounded below by $c$ times the square root of the angular distance to the nearer edge, the sum of its reciprocals over the exterior mesh is $O(\ell)$. The mean of the actual exterior $b$'s therefore differs from the mean of their limiting $g$'s by $O(\ell^{-2})$, with the normalization $1/\ell$ for both sums.

At the last positive mesh point $k=\lfloor\ell/6\rfloor$, the edge distance is $`(2\pi/\ell)\{\ell/6\}`$. Expanding $g$ there, using its monotonicity up to that point and the uniform error on $b$, gives
```math
       \min_{|z|<1}(-\log|z|)
           =(1+o(1))\sqrt{2\pi\sqrt3\,\{\ell/6\}}\,\ell^{-3/2}.
```
The mean strict contraction is of order $\ell^{-1}$. Even raising every root to a stride proportional to the degree leaves some strict contractions at a distance tending to zero from the circle.

## The period-six correction to the annular integral

The same count gives a leading term proposed from numerical experiments for the polynomial $P(x,y)=1+x+x^{-1}+y+y^{-1}$. Write $m$ for logarithmic Mahler measure. For *all* positive integers $n$ tending to infinity,
```math
   m(P(x,x^n))-m(P)
      =\frac{C_n}{n^{3/2}}+O(n^{-2}),\qquad
   C_n=\frac{3^{1/4}}{\sqrt\pi}\sum_{h=1}^\infty
       \frac{(-1)^h\cos(hn\pi/3-3\pi/4)}{h^{3/2}}.                       \tag{3}
```
For the sign choice defining $F_\ell$ the same formula applies without $(-1)^h$. The six-periodic leading term in (3) is the one predicted for the degenerate specialization in Section 9.3 of Condon's paper. The estimate here leaves higher-order terms open. The common integral in (2) equals $m(P)$ by Jensen integration in the $y$ variable and the symmetry of its Haar measure under negation. [Condon's numerical prediction](https://arxiv.org/pdf/1111.0241#page=22) · [Rogers and Zudilin on the bivariate measure](https://arxiv.org/abs/1102.1153)

For (3), center the cells at $\theta_k=2\pi(k+1/2)/n$. The equation $P(z,z^n)=0$ gives exactly the same equation for $w$ because $z^n=-e^w$. All nonedge cells again have distance at least $\pi/(3n)$ from the edge. For an exact edge cell, which may occur at $n\equiv3\pmod6$, the limiting zero has multiplicity two. On a circle of radius $C/n$ the unperturbed quadratic dominates the perturbation $O(|w|/n)$ for large fixed $C$. Both roots there lie on the unit circle. Indeed $v=0$ solves $\cos v=1/2+\cos(\theta_k+v/n)$, and after dividing the difference by $v$ there is a second real solution at $2\sin(\theta_k)/n+O(n^{-3})$, by Taylor expansion and the real derivative bounded away from zero. Hence the correction to the mean of the zero-extended $g$ over the shifted mesh is $O(n^{-2})$, just as for the prime mesh.

It remains to calculate that mean. Extend $g$ by zero on the complementary region of the circle. At an endpoint its interior expansion at inward distance $t$ is $3^{1/4}\sqrt t+O(t^{3/2})$, with the corresponding differentiated expansions through order two by the convergent square-root series. Near each edge subtract $3^{1/4}$ times the periodization of $e^{-t}\sqrt t$ on its inward half-line (zero on the other half-line). The residual is continuously differentiable with integrable second derivative. Its Fourier coefficients are $O(|k|^{-2})$. The two subtracted models have exact Fourier transforms obtained from $`\int_0^\infty e^{-(1\pm ik)t}\sqrt t\,dt=\Gamma(3/2)(1\pm ik)^{-3/2}`$. Thus in the normalization $`\widehat g(k)=(2\pi)^{-1}\int g(t)e^{-ikt}\,dt`$,
```math
     \widehat g(k)
        =\frac{3^{1/4}\Gamma(3/2)}{\pi k^{3/2}}
                 \cos(k\pi/3-3\pi/4)+O(k^{-2})\qquad(k>0).
```
The Fourier series converges absolutely. Averaging at the half-shifted grid keeps frequencies $k=hn$ with multiplier $(-1)^h$; the unshifted grid has multiplier one. Summing the absolutely convergent error over $h\ne0$ gives (3).

## A finite prime input with many sums and a failed four-term test

Let $\alpha_\ell$ be the positive Perron root. For every sufficiently large fixed $\ell$, (2) gives $0<c<\log M(F_\ell)<7/20$ with the same $c$ for all such $\ell$. At all sufficiently large primes admitting a root $x$ of $F_\ell$, put $n=\lfloor\log_2 p\rfloor$ and $u=\lfloor\sqrt{\log n}\rfloor$. The ordinary subset sums satisfy all of
```math
      \mathop{\mathrm{ord}}(x)>2u^2,\qquad
          K_u(x)\le e^{7u/20},\qquad K_n(x)\ge e^{nI(c)} .
```
Indeed a smaller order would force $p\mid N(\alpha_\ell^b-1)$ at some $b\le2u^2$, whose nonzero norm has logarithm at most $2\ell\log2+b\log M(F_\ell)$. A native width-$`u`$ embedding box and elementary lattice counting give $K_u(x)\le O_\ell(u^{2\ell}\exp(u\log M(F_\ell)))$. The norm bound on width-$`n`$ binary differences is also less than $p$, since $\log M(F_\ell)<7/20<\log2$ at fixed degree. Thus the full-width partition is faithful and the native atom bound gives the last inequality. Arbitrarily large such primes exist for each fixed source by the infinitude of prime divisors of the values of a nonconstant integer polynomial.

Fix any $\lambda>1$ in the range of the four-term test. First take $\ell$ large enough that $2/\ell<\log\lambda/2$. Then at every sufficiently large reducing prime at least one of its four strides fails at every menu choice. Otherwise the annular bound for the faithful lift would force $-\log|\gamma|\ge\log\lambda-o(1)$ at every strictly contracting conjugate, contradicting $|\log|\gamma||<2/\ell$ and the existence of the reciprocal Perron root. Choosing these primes successively gives a single sequence of finite prime inputs with uniformly exponential full-width supports and a failed test at each input. Their positive total growth and radial dilution persist after excluding sources whose proper powers have lower degree. [Four-stride certificate and its annular bound](four-ordinary-power-readings-certify-exponential-growth-at-a-slow-prime-prefix.md#four-positive-strides-cover-every-contracting-angle)
