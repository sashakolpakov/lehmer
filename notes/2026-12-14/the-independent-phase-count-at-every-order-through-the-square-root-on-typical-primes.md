# The independent-phase count at every order through the square root on typical primes

For a prime $p$ set $n=\lceil\log_2 p\rceil$, $a=\lfloor\log_2 n\rfloor$, and put

```math
  F_p(x)=\frac1p\#\left\{\xi\in\mathbf F_p:
           \left|\sum_{j=0}^{a-1}e^{2\pi i\xi x^j/p}\right|\ge a-1\right\}.
```

Let $H_a$ denote the probability of this event for $a$ independent uniform phases on the unit circle in place of the displayed phases. For any prescribed function $\eta(p)\ge0$ tending to zero, a set of primes of relative density one satisfies, **simultaneously for every** $x$ of order $n\le r\le p^{1/2+\eta(p)}$,

```math
      F_p(x)=(1+o(1))H_a,\qquad
      H_a=e^{1/4}\sqrt a\left(\frac{e}{\pi a}\right)^{a/2}
                     (1+O(1/a)).                                      \tag{1}
```

In particular $-\ln F_p(x)=\frac a2\ln(\pi a/e)-\frac12\ln a-\frac14+o(1)$. The prime set may depend on $\eta$. The order interval can contain arbitrarily many generators, and the error in (1) is uniform among all of them. The proof first tests a finite range of integer coefficients at all the multipliers and then compares with the independent model at relative accuracy.

## Excluding short congruences at all these orders

Write $K_a=\lceil a^{12a}\rceil$. For the primes under consideration the only congruence $\sum_{j<a} b_jx^j=0\pmod p$ with $|b_j|\le K_a$ is the zero vector. Here is the dyadic sieve. For $X<p\le2X$ use the maximum possible width $A=O(\ln\ln X)$, height $K_A$, and include all nonzero integer polynomials $Q$ of degree below $A$ with this coefficient bound. There are at most $\exp(O(A^2\ln(2A)))$ of them. Write $T=\ln X$ and $Y=\sqrt X\exp(-T/\sqrt{\ln T})$.

Remove the content, powers of the variable and all cyclotomic factors from $Q$. Up to sign the remainder $G$ is a primitive integer polynomial of degree below $A$. Its Mahler measure satisfies $\ln M(G)\le\ln(\sqrt A K_A)$ by the coefficient norm bound. The content is smaller than $p$ eventually. A cyclotomic factor $\Phi_j$ satisfies $j\le2\varphi(j)^2\le2A^2$. Its reduction cannot vanish at an element of order at least $n>2A^2$, because $\Phi_j$ divides $Z^j-1$. The factor $Z$ is irrelevant at nonzero elements.

For every nonconstant $G$ and integer $1\le r\le Y$, the nonzero integer $`\mathop{\mathrm{Res}}(G,Z^r-1)`$ has log absolute value at most $A\ln 2+r\ln M(G)$. Taking the product over the polynomials and orders, its log absolute value is at most

```math
       \exp(O(A^2\ln(2A)))\big(AY+Y^2\ln(\sqrt A K_A)\big)=o(X).
```

Thus at most $o(X/\ln X)$ primes in the dyad divide the product. At every other prime, a congruence at an eligible order $r\le Y$ is impossible, since the marked root would make that resultant divisible by $p$.

To extend from $Y$ to $Z=(2X)^{1/2+\sup_{X<p\le2X}\eta(p)}$, use that the order divides $p-1$. Ford's shifted-prime divisor estimate and integer divisor-interval estimate imply that only $o(X/\ln X)$ primes in the dyad have a divisor of $p-1$ in $(Y,Z]$. In detail, $Y\le\sqrt{2X}$ and $2Y\le Z\le Y^2$ eventually, and $v=\ln(Z/Y)/\ln Y\to0$. The relative exceptional proportion is $O(v^{\delta}/\ln^{3/2}(2/v))$ with an absolute $\delta>0$. These are precisely the shrinking-strip parameters in the existing square-root-order argument. Combining the two exclusions in successive dyads gives the stated relative density one. [Ford, Theorems 1(v) and 6](https://ford126.web.illinois.edu/wwwpapers/hxyz.pdf) · [Shifted-prime estimate with these parameters](../2026-12-11/a-square-root-bound-for-ordinary-binary-subset-sums-below-square-root-order.md)

## Transferring a small probability at relative accuracy

Start at a uniform point of the finite orbit $(\xi x^j/p)_{0\le j<a}$ in the $a$-torus. Add independent noises to the coordinates, each with the normalized Fejér kernel

```math
          D_K(u)=\frac1{K+1}\left|\sum_{h=0}^{K} e^{2\pi i h u}\right|^2
```

as its circle density, with $K=K_a$. The resulting torus point is exactly Haar. Indeed all Fourier modes outside the box of width $K$ vanish for the noise, and all nonzero modes inside the box vanish for the orbit law by the preceding congruence test.

Choose $\varepsilon=a^{-4a}$. For $0<v<1/2$ the probability that one noise has circle distance exceeding $v$ is $O(1/(Kv))$ by the sine denominator in the kernel. With $v=\varepsilon/(2\pi a)$ the probability of any such displacement is $O(a^2/(K\varepsilon))$. Otherwise the modulus of the sum changes by at most $2\pi a v=\varepsilon$.

The Haar probability of the strip of width $2\varepsilon$ about the threshold $a-1$ is $O(\sqrt\varepsilon)$ uniformly. Condition on the first $a-1$ phases, whose sum has modulus $t$. Unless $t\ge a-2-\varepsilon$ the strip is empty. Otherwise the squared final modulus has the form $t^2+1+2t\cos U$, with $U$ uniform. An interval of the stated width in modulus allows an interval of length $O(\varepsilon)$ for $\cos U$ since $t\asymp a$. The arcsine density gives mass $O(\sqrt\varepsilon)$ to any such interval. Consequently $|F_p(x)-H_a|=O(a^2/(K\varepsilon)+\sqrt\varepsilon)$. This is $o(H_a/a)$ already by the elementary bound $H_a\ge(1/(\pi\sqrt a))^a$, obtained by putting every angle in $[-1/\sqrt a,1/\sqrt a]$. Both errors are absolute probability errors before division by $H_a$.

## The independent phases and Abel inversion

Let $R$ be the modulus of the sum of the independent phases, $Y$ its real part, and $f$ the density of $Y$. Rotational invariance gives the conditional density $1/(\pi\sqrt{r^2-y^2})$ for $|y|<r$ given $R=r$. At $t=a-1>0$ this gives the exact identity

```math
                \Pr(R\ge t)=\int_t^a \frac{2u f(u)}{\sqrt{u^2-t^2}}\,du.
```

Indeed the inner integral over $t<u<r$ of $2u/(\sqrt{u^2-t^2}\sqrt{r^2-u^2})$ is $\pi$ by the substitution $(u^2-t^2)/(r^2-t^2)$. There is no boundary atom, as conditioning on the last phase shows.

A single real-part deficit $1-\cos U$ has density $(\pi\sqrt{v(2-v)})^{-1}$ on $(0,2)$. For $0<s\le1$ convolution of $a$ such densities over their sum $s$ yields

```math
 f(a-s)=\frac{(2\pi)^{-a/2}s^{a/2-1}}{\Gamma(a/2)}
             \mathbb E\prod_{j=1}^a(1-sV_j/2)^{-1/2},
```

where $(V_1,\ldots,V_a)$ has the Dirichlet distribution with all parameters $1/2$, i.e. density proportional to $\prod V_j^{-1/2}$ on the unit simplex. The logarithm of the product is $s/4+O(\sum V_j^2)$ uniformly, by Taylor's inequality and $\sum V_j=1$. Since $\sum V_j^2\le1$ and $\mathbb E\sum V_j^2=3/(a+2)$ by the beta integral, the expectation is $e^{s/4}(1+O(1/a))$ uniformly.

In the inversion integral use $u=a-s$. Its kernel is $(1+O(1/a))\sqrt{2a}(1-s)^{-1/2}$. The integral of $s^{a/2-1}(1-s)^{-1/2}$ is $\Gamma(a/2)\sqrt\pi/\Gamma((a+1)/2)$. Its normalized measure has mean $1-s=1/(a+1)$, so the additional factor $e^{s/4}$ has mean $e^{1/4}(1+O(1/a))$. We obtain

```math
           H_a=(1+O(1/a))
               \frac{e^{1/4}\sqrt a\,(2\pi)^{-(a-1)/2}}
                    {\Gamma((a+1)/2)}.
```

Stirling's formula proves (1).

## At every prime, most generators of each sufficiently large order

At every odd prime there is also an averaged estimate that permits any fixed exponential rate $c>0$. With the original width and all sufficiently large $p$,

```math
               \#\{x\in\mathbf F_p:F_p(x)>e^{-ca}\}
                           \ll_c a e^{ca}.                              \tag{2}
```

It applies simultaneously at every exact order $r\mid(p-1)$: divide the right-hand side by $\varphi(r)$ to bound the fraction of its generators failing that rate. Thus for $r\ge e^{(c+\delta)a}$, any fixed $\delta>0$, this fraction tends to zero uniformly, using $\varphi(r)=r^{1-o(1)}$. There is also an absolute $C$ such that

```math
 \#\left\{x:F_p(x)>Ca\left(\frac e{\pi a}\right)^{a/2}\right\}
                           \ll(\pi a)^{a/2}.                            \tag{3}
```

In particular if $\varphi(r)/(\pi a)^{a/2}\to\infty$, almost all generators satisfy this upper bound, including orders above the square root. For $x=0$ use the polynomial convention $x^0=1$.

For $1\le k<p$, let $M_k(x)$ be the orbit mean of the $`2k`$th power of the modulus of the **normalized** sum $a^{-1}\sum_j e(\xi x^j/p)$, and $M_k^\circ$ the independent-phase mean. Expansion counts ordered pairs of $k$-tuples of sites. Identical multiplicity vectors supply exactly $M_k^\circ$. Every other pair gives a nonzero polynomial of degree at most $a-1$ modulo $p$, as its coefficients have size at most $k<p$. Therefore $M_k(x)-M_k^\circ\ge0$ for every $x$ and their sum over all $x$ is at most $a-1$. Markov's bound gives $F_p(x)\le W_k M_k(x)$ with $W_k=(a/(a-1))^{2k}$.

Write $`J(t)=(2\pi)^{-1}\int_{-\pi}^{\pi}e^{-t(1-\cos u)}\,du`$. A grid of $O(\sqrt k)$ directions with nearest angular distance at most $1/\sqrt k$ gives

```math
                       M_k^\circ\ll\sqrt k\ J(2k/a)^a.
```

Indeed $(R/a)^{2k}\le\exp(-2k(a-R)/a)$. Replacing the direction of the sum by its nearest grid point increases its projected deficit by at most $a/(2k)$, which costs at most $e$ in the exponential. The mean at each grid direction factors. Since $J(t)\to0$ as $t\to\infty$, take $k=\lceil C_c a\rceil$ with $C_c$ fixed sufficiently large that $W_k M_k^\circ\le e^{-ca}/2$. Here $W_k=O_c(1)$, and summing the positive excesses proves (2).

For (3) take $k=\lfloor a^2/4\rfloor$. One has $J(t)=(2\pi t)^{-1/2}(1+O(1/t))$: substitute $v=2\sin(u/2)$ in the integral, use $du/dv=(1-v^2/4)^{-1/2}=1+O(v^2)$ on $|v|\le1$, and bound the remaining integrable tail exponentially. Thus $W_k M_k^\circ\ll a(e/(\pi a))^{a/2}$. With $C$ twice a sufficient constant, summing the excesses again yields (3), since $W_k=e^{a/2+O(1)}$. These estimates count exceptional generators. Uniform control at every generator of every unbounded order and at every prime remains open.
