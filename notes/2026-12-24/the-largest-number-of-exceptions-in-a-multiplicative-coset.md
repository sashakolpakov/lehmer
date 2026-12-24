# The largest number of exceptions in a multiplicative coset

## A limit in prime cycles

Let $p$ be an $n$-bit prime, $R=\lceil e^{\sqrt n}\rceil$ and $0\le\tau\le0.17$. For a multiplier $x$ of order at least $n$ define

~~~math
    E(x)=\sum_{i=1}^n\{0,\ldots,R\}(x^i-x^{-i}),\qquad
    D(x)=-\ln\left(\min_{0\ne z\in E(x)-E(x)} \frac{|z|_p}{p}\right),
~~~

where $`|z|_p`$ is circular distance to zero. Call $x$ exceptional when $D(x)\le\tau n$. This means there is no signed sum with digits of modulus at most $R$ at distance strictly between zero and $p e^{-\tau n}$.

Let $`N_n(\tau)`$ be the **largest number** of exceptional multipliers in one multiplicative coset of order $m\le\sqrt n$, taking the maximum over all $n$-bit primes and such cosets. Equivalently, count exceptions with $x^m=b$ for one nonzero $b$ and one $m\mid p-1$. Use zero for an empty maximum.

**Theorem.** There is a continuous function $C$ such that, uniformly for $0\le\tau\le0.17$,

~~~math
       \boxed{\displaystyle \lim_{n\to\infty}
                    \frac{N_n(\tau)}{\sqrt n}=C(\tau).}                \tag{1}
~~~

The same limit holds if we count the weaker exceptions $`\ln|E(x)|\le\tau n`$. One may also discard any $2^n\exp(-(\ln n)^2)$ primes in advance and restrict to cosets of squares with $`\mathop{\rm ord}_p(b)>\sqrt p\exp(-(\ln n)^2)`$.

For a finite nonempty set $F$ of distinct reciprocal nontorsion algebraic units whose $m$-th powers agree, write $`d_z=\deg z`$ and $`H_z=\ln M(z)`$. Then

~~~math
 \boxed{\begin{aligned}
 C(\tau)&=\sup_{m,F} V_{m,F}(\tau),
 \\ V_{m,F}(\tau)&=|F|\min\left\{\frac1m,
                    \ \min_{z\in F}\frac{2(\tau-H_z)_+}{d_z}\right\}.
 \end{aligned}}                                                       \tag{2}
~~~

Here $m$ runs through all positive integers. Every positive supremum is attained. On any interval where $C$ stays above a given positive constant, it is the maximum of **effectively finitely many** functions in (2). We give an explicit cutoff below. The maximum includes orders with many small prime factors.

In particular $C(0.17)>0.0028$. Uniform exponential growth of ordinary binary subset sums is equivalent to $C(\tau)=0$ at some positive $\tau$. This vanishing remains open.

## All the exceptions in one coset lift together

Write $u=\ln R$. The [sine determinant estimate (1)](a-determinant-of-sines-for-the-shortest-signed-sum.md#an-inverse-estimate-above-the-degree-ten-example) applies to each weak exception because $`\ln|E(x)|\le0.17n`$. It produces an irreducible polynomial of a reciprocal nontorsion unit of degree $d\le0.35\sqrt n$ and log measure $H\le0.171$, with

~~~math
                   H+\frac{d}{2\sqrt n}\left(1-A\frac{\ln n}{\sqrt n}\right)\le\tau.                        \tag{3}
~~~

Here $A>0$ is absolute. The factor $d$ in the error of the sine determinant estimate is important at small thresholds.

Choose a common splitting field of these polynomials and one prime over $p$ there. For each exceptional residue choose a root reducing to it, possible by reducing the full monic factorization. These units are distinct.

The $m$-th powers of these units have the same minimal polynomial. Indeed all those polynomials have degree at most $0.35\sqrt n$, log measure at most $0.171\sqrt n$, and the common root $b$ modulo $p$. For two different polynomials the log absolute resultant is at most

~~~math
               (0.35^2\ln 2+2\cdot0.35\cdot0.171)n<\ln p
~~~

by bounding each root difference by twice the product of the two radii enlarged to at least one. This contradicts divisibility by $p$. Moreover the common polynomial of degree $k$ has nonzero discriminant with log modulus at most $`k\ln k+2(k-1)0.171\sqrt n<\ln p`$ by Hadamard on the Vandermonde. Its different roots therefore stay distinct at the chosen prime. The lifted $m$-th powers are equal.

Take the resulting set as $F$ in (2). From (3) and $m\le\sqrt n$ we get the following domination for every sufficiently large $n$, simultaneously down to arbitrarily small positive thresholds,

~~~math
     \boxed{\left(1-A\frac{\ln n}{\sqrt n}\right)
                \frac{N_n(\tau)}{\sqrt n}\le C(\tau).}                \tag{4}
~~~

This holds even for the weak count. In particular the upper limit in (1) does not need any displacement of $\tau$. We establish continuity next.

## Removing a common radical

Take any candidate of positive value in (2) with $\tau\le0.18$. Fix $`z_0\in F`$, put $`K=\mathbb Q(z_0^m)`$, $k=[K:\mathbb Q]$, $`L=K(\mu_m)`$ and $`s=[L:\mathbb Q(\mu_m)]`$, where $`\mu_m`$ denotes the group of $m$-th roots of unity. Set

~~~math
               t=[L(z_0):L].
~~~

Every ratio $`z/z_0`$ is in $`\mu_m`$. The extension $`L(z_0)/L`$ is Galois with group injecting into $`\mu_m`$ via the quotient of a conjugate by $`z_0`$. Thus $t\mid m$ and all $`\gamma_z=z^t`$ belong to $L$. Since $[L(z):L]=t$ and $`Z^t-\gamma_z`$ vanishes at $z$, we have

~~~math
      [\mathbb Q(z):\mathbb Q(\gamma_z)]=t,\qquad
      \deg\gamma_z=d_z/t,\qquad H_{\gamma_z}=H_z .                     \tag{5}
~~~

The last equality uses $`h(z)=H_z/d_z`$ for absolute logarithmic height and $h(z^t)=t h(z)$. The powers remain reciprocal nontorsion units. Replacing $(m,F)$ by $(m/t,F')$ with $`F'=\{\gamma_z:z\in F\}`$ can only **increase** the score. Indeed $`|F'|\ge |F|/t`$ and the minimum in (2) is multiplied by $t$.

Each $`\gamma_z`$ generates a field containing $K$, so its degree is $`ka_z`$ for a positive integer $`a_z`$. Also $`\mathbb Q(\mu_m,\gamma_z)=L`$. By [Rovera, Theorem 1.2](https://arxiv.org/pdf/2612.08848#page=2), using $`[\mathbb Q^{\rm ab}(\gamma_z):\mathbb Q^{\rm ab}]\le s`$,

~~~math
 h(\gamma_z)\ge\frac1{10^{44}s(\ln(2s))^4},\qquad
        \frac{k}{s}a_z\le B(k):=10^{44}(\ln(2k))^4 .                 \tag{6}
~~~

Indeed the cited constant $1.4\cdot10^{42}$ divided by $(\ln\ln 5)^4$ is less than $10^{44}$. Use $`H_{\gamma_z}\le0.18`$ in the second inequality. An unspecified absolute constant and a larger power of the logarithm from [Amoroso and Zannier, equation (1.1) as recalled here](https://iris.unito.it/retrieve/2342a197-c1ea-4cca-9494-25db736adef5/RelativoII16.pdf#page=3) would also suffice for attainment.

If $`\gamma_z/\gamma_{z_0}`$ has order $q$, its orbit under $\mathop{\rm Gal}(L/K)$ has size at most $`a_z a_{z_0}`$. The image of this group on $`\mu_m`$ has index $k/s$ in its full automorphism group, by the tower degree formula. Thus

~~~math
               \varphi(q)\le(k/s)a_z a_{z_0}\le B(k)^2.
~~~

The elementary inequality $\varphi(q)\ge\sqrt{q/2}$ now gives $q\le2B(k)^4$. Counting all possible ratios gives

~~~math
 |F'|\le 3B(k)^8,\qquad
 V_{m,F}(\tau)\le V_{m/t,F'}(\tau)
           \le \frac{6\tau B(k)^8}{k}.                              \tag{7}
~~~

Here $`\sum_{q\le 2B^4}q\le 3B^8`$ for $B\ge1$. The last bound tends to zero with increasing $k$, uniformly over this range of $\tau$.

## An explicit finite approximation

Given $\epsilon>0$, retain only the compressed candidates with

~~~math
   2B(k)^8/k\ge\epsilon,\qquad
   \deg\gamma_z\le kB(k),\qquad m/t\le3 B(k)^8/\epsilon.               \tag{8}
~~~

The first bound is decreasing as a function of $k$ once $\ln(2k)>32$ and tends to zero. By (6)–(7) and the cap $`|F'|/(m/t)`$ these cutoffs suffice to dominate every score at least $\epsilon$. Finite enumeration may use the largest resulting bounds for degree and order, and coefficient modulus at most $`2^{\deg\gamma_z+1}`$ by expansion. Equality of powers can be tested algebraically. The maximum of the retained scores and zero approximates (2) uniformly from below to within $\epsilon$. In particular (2) defines a continuous function, and it is a finite maximum of piecewise linear functions wherever its value exceeds $\epsilon$. This proves attainment at every positive value. The numerical size of (8) makes it a theoretical cutoff.

The pointwise upper bound (4) and continuity will also allow integration against powers singular at zero.

## Producing many exceptions at the same prime

Fix $(m,F)$ with positive score. Choose any constant

~~~math
          0\lt c<\min\left\{1/m,\ \min_{z\in F}2(\tau-H_z)/d_z\right\}
~~~

and primes $r\sim c\sqrt n$ by the prime number theorem. Eventually $mr\le\sqrt n$ and $r\nmid 2m$. Work over a fixed number field $`K_0`$ containing $`F,\mu_{2m}`$ and a square root of $`z_0`$. By the [degree-one prime estimate (1)](a-smaller-conductor-for-the-prime-coset-count.md#degree-one-primes-for-a-cyclotomic-extension-and-a-radical) applied to $`\sqrt{z_0}`$, at least $`X/n^{[K_0:\mathbb Q]+3}`$ primes in $(X/2,X)$ for $X=2^n$ admit a degree-one prime of

~~~math
               K_0(\mu_r,z_0^{1/(2r)}).
~~~

This field contains all the $2mr$-th roots of $`z_0^m`$. Their reductions are distinct since $p\nmid 2mr$ and the elements are units. Squaring gives a coset of size $mr$ made up of squares, above the residue $b$ of $`z_0^m`$. It contains all $`r|F|`$ distinct reductions of the $r$-th roots of members of $F$. Removing primes dividing the norm from $`K_0`$ of

~~~math
        \prod_{1\le i\le\sqrt X\exp(-(\ln n)^2)}
                               ((z_0^m)^i-1)
~~~

costs $`O_{m,F}(X\exp(-2(\ln n)^2)+\sqrt X)`$ primes, by summing the log norm bounds $`[K_0:\mathbb Q](\ln 2+i h(z_0^m))`$. Thus the order requirement and the initial discards leave at least half the stated supply eventually.

For each fixed $z\in F$, the polynomial $Z^r-z$ is irreducible over $\mathbb Q(z)$ for large $r$. Otherwise the [prime-degree norm argument](two-exceptions-in-a-coset-of-prime-order.md#forcing-an-irreducible-substitution) gives an $r$-th root in that field. Its positive height $h(z)/r$ tends to zero at bounded degree, impossible by finiteness of units of bounded degree and measure. Consequently each root $y$ has degree $`rd_z`$, log measure $`H_z`$, and reciprocal minimal polynomial $`P_z(T^r)`$ where $`P_z`$ is that of $z$.

For each such $y$, the [reversal packing bound](a-degree-cutoff-from-one-missing-short-sum.md#recovering-the-minimum-with-a-degree-penalty) gives at most

~~~math
      \exp(nH_z+rd_z u/2+O(rd_z\ln n))\le\exp((\tau-\delta)n)
~~~

distinct algebraic values $`v=\sum_{i=1}^n h_i(y^i-y^{-i})`$, $`|h_i|\le R`$, for some fixed $\delta>0$ by the strict choice of $c$. The involution $y\mapsto y^{-1}$ negates each value, so none is a nonzero integer. For every integer $a$ with $`0<|a|\le X\exp(-\tau n)`$, the nonzero norm of $v-a$ has log absolute value $`O(rd_z n)`$ by the embedding bounds. Thus at most $`O(rd_z)`$ primes in the interval divide that norm. Summing over all $v,a,y$ removes at most $`X\exp(-\delta n+O_{m,F}(\ln n))`$ primes. At any remaining prime all $`r|F|`$ selected reductions are exceptional.

The lower limit is at least $`c|F|`$. Let $c$ increase to its bound and take the supremum in (2). This proves pointwise convergence including the zero case. Monotonicity in $\tau$ and continuity of $C$ give uniform convergence by partitioning the interval at finitely many points with small increments of $C$. Use fixed prime discards for the whole interval, or apply this argument to the two extreme counts over allowed discards, which are themselves monotone.

## A positive value and the remaining zero test

Take $a$ to be the exterior real root of the degree-ten polynomial

~~~math
 T^5 Q(T+T^{-1}),\qquad Q(U)=U^5+U^4-5U^3-5U^2+4U+3.
~~~

To check the measure, put $v=11763/10000$. The signs of $Q$ at $-2,-3/2,-1,0,1$ alternate starting with minus. Its signs at $2$ and $v+1/v$ are minus and plus. This accounts for all five roots, so $`1<a<v<e^{0.163}`$, the last inequality by the first six terms of the exponential series. All roots of the degree-ten polynomial except $a,a^{-1}$ have modulus one. Since $a$ is a unit, its minimal polynomial must contain $a^{-1}$ by the constant term. It is therefore reciprocal. Use $`F=\{a,-a\}`$ and $m=2$ in (2) to obtain

~~~math
                  C(0.17)\ge 4(0.17-\ln a)/10>0.0028.
~~~

By (2), $C(\tau)>0$ exactly when some reciprocal nontorsion algebraic unit has log measure strictly below $\tau$, since a singleton with $m=1$ suffices. Equivalently, uniform exponential binary growth holds if and only if

~~~math
        \boxed{\text{for some }\tau>0,\qquad N_n(\tau)=o(\sqrt n).}
~~~

Indeed uniform growth excludes all exceptions at some positive threshold by [two adjacent evaluations](one-short-nonzero-sum-of-forward-and-reverse-powers.md#two-adjacent-evaluations-give-the-forward-implication). Failure gives [reciprocal units of arbitrarily small positive log measure](one-short-nonzero-sum-of-forward-and-reverse-powers.md#why-the-reverse-powers-are-useful), hence a positive limit at every positive threshold. It suffices to have the little-oh bound along any unbounded subsequence of lengths.

## Decay near zero

If $C(\tau)$ stays positive as $\tau\downarrow0$, then with $Z=(9/(4\tau))^{1/3}$,

~~~math
                    \ln(1/C(\tau))\ge(1-o(1))Z\ln Z .                 \tag{9}
~~~

Use an attaining compressed candidate in (6)–(7). Its degrees $`d'=ka_z`$ tend to infinity by finiteness at bounded degree and measure. Since $k\le d'\le kB(k)$, we have $\ln d'\sim\ln k$. The [degree lower bound (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution) gives $\ln d'/\ln\ln d'\ge(1-o(1))Z$, hence $\ln k\ge(1-o(1))Z\ln Z$. Taking logs in (7) gives (9).

Thus $C$ vanishes faster than every power at zero. The cutoff (8) controls positive accuracy. It does not certify exact vanishing on a neighborhood of zero, which is the remaining problem.
