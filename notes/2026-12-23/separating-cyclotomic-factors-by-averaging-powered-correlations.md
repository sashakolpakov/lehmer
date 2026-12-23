# Separating cyclotomic factors by averaging powered correlations

Let $N,C$ be monic integer polynomials with constant term $\pm1$. The roots of $N$ are nontorsion and the roots of $C$ are roots of unity. Repeated factors are allowed. Write $`d_F=\deg F`$, $`H_F=\ln M(F)`$ and let $`J_F(W)`$ be the log covolume of the first $W$ shifts of $F$ minus $`WH_F`$. Put $`L_F=J_F(W)+d_F`$.

Take $t$ sufficiently large and assume

~~~math
 \begin{gathered}
    d_{NC}\le D\le L,\qquad Lt^5\le W,\qquad \ln W\ll n,\qquad L\ge1,
    \\ L_{NC}\ll X,\qquad X\ge L t^{-0.02},\qquad H_N\ll K/t,\qquad
    D\ll LK(\ln t)^c/t,
    \\ K\le t^{0.67},\qquad n\le t^{0.52},\qquad nK\le t^{1.005}.
 \end{gathered}
~~~

Here $c$ is any fixed constant. Assume that the number of irreducible factors of $N$ counted with multiplicities is $O(K)$. In the [shorter length problem](ordinary-counts-at-shorter-lengths-and-many-powers.md#the-intermediate-array) this follows from the positive log measure lower bound at the degree cutoff. Then

~~~math
                \boxed{ L_C+L_N\ll X t^{0.04}. }                    \tag{1}
~~~

The two parts can be separated even when many powering maps have nontrivial fibers on the roots of $N$. We count the pairs of roots in common between two different powers across the entire prime interval. For two fixed irreducible factors, the ratio of the powers is prescribed by the absolute heights.

## Powered correlations with coincidences

Use the [circle pairing and optimizer estimates (5)](many-distinct-factors-in-a-short-common-collision.md#energy-estimates). The kernel of $\mathcal B$ is $`V(x)=-\ln|1-e^{2\pi i x}|`$ on the circle in turns, and $`\|f\|^2=\mathcal B(f,f)`$. For positive integers $a$, write $`f_a`$ for pushforward under multiplication by $a$. Write $`\mu_F`$ for the sum over the roots $\beta$ of $F$ of Poisson measures with centers $`\beta/\max(1,|\beta|)^2`$, using atoms on the boundary. The optimizing density $`\nu_F`$ has mass $`d_F`$ and cap $`W+d_F`$. Its potential error satisfies

~~~math
 V*(\mu_F-\nu_F)=h_F-\delta_F,\qquad h_F\ge0,\qquad
 \int h_F=\delta_F,\qquad W\delta_F\ll L_F/\ln t.
~~~

Also

~~~math
 J_F(W)\le \mathcal B(\mu_F,\nu_F)-\tfrac12\|\nu_F\|^2
      = W\delta_F+\tfrac12\|\nu_F\|^2\le J_F(W)+d_F/2.
~~~

For monic unit polynomials $F,G$ of degrees at most $D$, and $1\le a,b\le t^2$, define the following counts of ordered pairs, weighting each pair by both root multiplicities.

~~~math
 \begin{aligned}
   I_{a,b}(F,G)&=\#\{(\beta,\gamma):F(\beta)=G(\gamma)=0,\,
                                         \beta^a=\gamma^b\},
   \\ I^*_a(F)&=\#\{(\beta,\gamma):F(\beta)=F(\gamma)=0,\,
                             \beta\ne\gamma,\ \beta^a=\gamma^a\}.
 \end{aligned}
~~~

Then

~~~math
 \mathcal B((\nu_F)_a,(\nu_G)_b)
 \le a d_G(H_F+\delta_F)+b d_F(H_G+\delta_G)
                         +O(n I_{a,b}(F,G)+W^{-1}),                 \tag{2}
~~~

~~~math
 \|(\nu_F)_a\|^2
 \le \|\nu_F\|^2+2(a-1)d_F(H_F+\delta_F)
                         +O(n I^*_a(F)+W^{-1}).                     \tag{3}
~~~

In (3), a root of high multiplicity alone incurs no coincidence penalty. A useful consequence of (2) at $a=b=1$, by absorbing $`2d_F\delta_F+2W\delta_F`$ in the optimizer bound above, is

~~~math
 L_F\ll d_F H_F+n\sum_\beta m_F(\beta)^2,                            \tag{4}
~~~

where the sum runs over distinct roots with multiplicities $`m_F(\beta)`$. For $F=1$ all quantities vanish.

To prove (2), smooth the two pushed densities by the Poisson kernel of radius $u=1-W^{-8}$. The pairing of real densities has Fourier weights $1/j$ at positive frequencies $j$, taking the real part of the product of one coefficient and the conjugate of the other. Each pushed density has squared $L^2$ norm at most $(W+D)D$. Since $1-u^{2j}\le2jW^{-8}$, Cauchy–Schwarz and Parseval bound the change by $O(W^{-6})$. The potential of $`(\mu_F-\nu_F)_a`$ is bounded below by $`-a\delta_F`$ by summing the original potential over the $a$ preimages. The same inequality holds after Poisson smoothing. We may therefore replace both optimizers in the smoothed pairing by their root measures at upper cost $`a d_G\delta_F+b d_F\delta_G`$.

For a pair of powered roots $z=\beta^a$, $w=\gamma^b$, let $z',w'$ be their folded centers. Its smoothed contribution is

~~~math
       -\ln|1-u^2 z'\overline{w'}|.
~~~

It is bounded above by $8\ln W$ when $z=w$. Otherwise it is at most

~~~math
       -\ln|z-w|+\ln^+|z|+\ln^+|w|-2\ln u .
~~~

Indeed $`|1-u^2v|\ge u^2|1-v|`$ for $`|v|\le1`$. For the remaining bound multiply $`|1-z'\overline{w'}|`$ by $`\max(1,|z|)\max(1,|w|)`$. The result is $`|z-w|`$ if the two roots lie on opposite sides of the circle and is at least $`|z-w|`$ in the other cases, by
$`|1-z\overline w|^2-|z-w|^2=(1-|z|^2)(1-|w|^2)`$. The product of all nonzero differences $z-w$, with multiplicities, is a nonzero algebraic integer fixed by Galois, so its modulus is at least one. Summing gives (2).

For (3), the Fourier series gives

~~~math
           \|(\nu_F)_a\|^2=\sum_{\zeta^a=1}\mathcal B(\nu_F,\zeta\nu_F),
~~~

where $`\zeta\nu_F`$ denotes rotation. Keep the identity term unchanged. Apply the same smoothing argument to the other $a-1$ terms, at potential cost $`2(a-1)d_F\delta_F`$. The product of the nonzero differences $\beta-\zeta\gamma$ over these rotations and both lists of roots is again a nonzero integer. A zero difference occurs for exactly one nonidentity rotation per pair counted by $`I_a^*(F)`$. This proves (3), since even the accumulated smoothing error is $O(W^{-1})$.

## The mean of the pushed densities

Let $T=t^{0.67}$, and write $\mathcal P$ for the primes in $[T,2T]$, $`m=|\mathcal P|\gg T/\ln T`$. Put $`Y=X+L_N`$ and $`\eta=m^{-1}\sum_{\ell\in\mathcal P}(\nu_N)_\ell`$. We claim

~~~math
                       \|\eta\|^2\le o(Y)+O(Xt^{0.04}).              \tag{5}
~~~

For the diagonal use

~~~math
 \sum_{\ell\in\mathcal P}\|(\nu_N)_\ell\|^2
   =\sum_{j\ge1}\frac{|\widehat{\nu_N}(j)|^2}{j}
                          \sum_{\substack{\ell\in\mathcal P\\ \ell\mid j}}\ell
   \ll T n L_N+W^{-1}.
                                                                         \tag{6}
~~~

For $j\le W^4$ the inner sum is $O(T\ln W)$. For larger $j$ use $O(T^2)$ and Parseval with the density cap. After division by $m^2$ this gives $o(Y)$.

For distinct $\ell,r\in\mathcal P$, use (2). The key counting estimate is

~~~math
                 \sum_{\ell\ne r} I_{\ell,r}(N,N)\ll T D K.         \tag{7}
~~~

Fix ordered irreducible factors $F,G$ counted with multiplicity in $N$. For $\beta$ a root of $F$ and $\gamma$ a root of $G$, equality $\beta^\ell=\gamma^r$ requires $`\ell H_F/d_F=r H_G/d_G`$. These heights are positive, so at most one ordered pair of distinct primes can work. For those primes, each $\beta$ has at most $r\le2T$ partners in $G$. Sum $`2T d_F`$ over the ordered factor pairs to obtain (7).

Combining (2), (6) and (7) gives

~~~math
 \|\eta\|^2
   \le o(Y)+O\left(T D K/t+
                 n D K (\ln T)^2/T+ W^{-1}\right).
~~~

Here $`TD\delta_N=o(Y)`$. Up to fixed powers of $\ln t$, the first two terms are bounded by $L t^{0.01}$ and $L t^{0.005}$, respectively. Since $X\ge L t^{-0.02}$ this proves (5).

## Separation

The [product comparison (10)](the-cost-of-all-substitutions-at-a-first-success.md#what-a-cancelling-factor-must-supply) gives $`L_C\ll Y`$. For $\ell\in\mathcal P$ let $`C'_\ell`$ have multiplicity at cyclotomic order $j$ equal to the multiplicity of $C$ at order $\ell j$. The [cyclotomic comparison (15)](the-ordinary-rate-at-every-maximizing-input.md#the-remaining-factors-cannot-give-the-required-cancellation) gives $`L_{C'_\ell}\ll L_C/\ell`$ and

~~~math
 \mathcal B(\mu_C,\nu_N)\ge
     \mathcal B(\nu_C+\nu_{C'_\ell},(\nu_N)_\ell)
     -O\big(\ell D(H_N+\delta_N)+D(\delta_C+\delta_{C'_\ell})\big).
~~~

Indeed the excess quotient of $`C(X^\ell)C'_\ell(X^\ell)`$ by $C$ is cyclotomic of degree $O(\ell D)$, and its upper pairing cost per degree is at most $`H_N+\delta_N`$ by the folded resultant bound. The averaged error is $o(Y)+O(Xt^{0.04})$. For the auxiliary term Cauchy–Schwarz and (6) give

~~~math
 \frac1m\sum_{\ell\in\mathcal P}
       \left|\mathcal B(\nu_{C'_\ell},(\nu_N)_\ell)\right|
 \ll \sqrt{\frac{Y}{T}}\sqrt{\frac{T n L_N+W^{-1}}m}
 =o(Y).
~~~

The main averaged term is bounded in absolute value by $`O(\sqrt Y\,\|\eta\|)`$. Finally test $`\mu_N=\mu_{NC}-\mu_C`$ against $`\nu_N`$. The upper bound for the first pairing is $`\|\nu_{NC}\|\|\nu_N\|+W\delta_{NC}`$ by the cap and mass of $`\nu_N`$. Thus

~~~math
      L_N \ll D+\sqrt{XY}+X+\sqrt Y\,\|\eta\|+o(Y)+X t^{0.04}.
~~~

By (5) this gives $Y\ll Xt^{0.04}$, proving (1).
