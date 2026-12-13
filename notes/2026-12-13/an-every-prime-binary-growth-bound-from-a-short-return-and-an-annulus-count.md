# An every-prime binary growth bound from a short return and an annulus count

Let $n=\lceil\log_2p\rceil$, let $x\ne0$ modulo $p$, and let $Y_n(x)$ count the distinct subset sums of $1,x,\ldots,x^{n-1}$. Suppose two binary words with different coefficients agree at $x$ inside an interval of $m$ consecutive sites, with at most $W$ differing bits. Fix $W\ge2$. Allow $m$ to grow with the prime subject to $m\ln n=o(n)$.

Put $\Phi(h)=n^{-1}\sum_{i<n}e^{2\pi i h x^i/p}$. Fix $k\ge1$, $0\le\sigma<1$ and $\beta>0$. Suppose that at some $k$ nonzero dilations $u_j$ and some radii $n^{-\beta}\le r_j\le1/2$,

```math
              \#\{h:\ |\Phi(u_jh)|\ge1-r_j\text{ for every }j\}\le p^\sigma.
```

Then **at every sufficiently large prime** with these properties,

```math
   Y_n(x)\ge p^{\,0.44\min\{(1-\sigma)/k,\ 1/\max(1,\tfrac12\log_2 W)\}-o(1)}.    \tag{1}
```

The error is uniform for a prescribed upper bound $m=m(p)$ as above. The dilations and the return may depend on $p$ and $x$. There is no exceptional set of primes and no multiplicative-order restriction. More generally one may replace the signed relation with a marked monic unit polynomial of degree below $m$ and Mahler measure at most $B$, replacing $\tfrac12\log_2 W$ by $\log_2 B$. The bound also uses the actual widths when the signed return has gaps.

## What the spectral count forces on every factor of the return

Trim the zero ends of the difference and normalize its sign to get a monic polynomial $F$ with constant coefficient of modulus one. Choose a monic irreducible factor $P$ with $P(x)=0\bmod p$. Its root $\alpha$ is a unit, its degree $d$ is below $m$, and its Mahler measure $M$ satisfies $M\le M(F)\le\sqrt W$ by multiplicativity, Jensen and Parseval. Set $H=\ln M$. The proof now works for any such $P$.

Draw $s$ independent sites uniformly from the $n$ positions, with replacement. At the native unit $\alpha$ all their sum endpoints are algebraic integers. At each conjugate $\lambda$ scale by $A_\lambda^{-1}$ where $A_\lambda=\max(1,|\lambda|^{n-1})$. The scaled endpoints lie in the ball of radius $s$ in the maximum norm of the real and complex coordinates. Distinct endpoints are at distance at least $M^{-(n-1)/d}$ since the absolute norm of their difference before scaling is a positive integer. Packing disjoint half-radius balls gives at most

```math
             (1+2s M^{(n-1)/d})^d\le M^{n-1}(1+2s)^d
```

distinct native endpoints. Reduction carries all of them to endpoints of the modular draws. Cauchy–Schwarz therefore bounds the modular collision probability $Q_s$ below by $M^{-(n-1)}(1+2s)^{-d}$. This elementary volume argument works in any signature, including $M=1$.

Set $s_j=\lceil n/r_j\rceil$. The Fourier series of $|\Phi|^{2s_j}$ has nonnegative coefficients and constant term $Q_{s_j}$. Its dilation by $u_j$ has the same constant term. Averaging their product gives at least $\prod_j Q_{s_j}$. Outside the counted frequencies the product is at most $e^{-2n}$. Hence

```math
      k(n-1)H\ge \ln p-\ln(p^\sigma+p e^{-2n})
                         -d\sum_{j=1}^k\ln(1+2s_j).
```

Since $s_j\le 2n^{1+\beta}$ and $d\ln n=o(n)$, this yields $a=\log_2 M\ge(1-\sigma)/k-o(1)$. It applies to every marked factor, hence rules out a marked root of unity for large primes under the count hypothesis. [Unequal-radius positive-moment comparison](counting-the-whole-outer-annulus-profile-of-one-binary-list.md#a-lower-bound-for-every-list-at-unequal-radii)

## Returning to the ordinary binary positions

Let $l$ be the smaller of $n$ and $\lfloor(\ln p-d\ln n-1)/H\rfloor$. It is positive for large primes by the two bounds on $H$ and the degree hypothesis. Distinct native binary sums in the first $l$ positions cannot coincide modulo $p$. Their nonzero difference has integer norm of absolute value at most $l^d M^{l-1}<p$. Thus $Y_n(x)\ge Y_l(\alpha)$, with $l/n\ge\min(1,1/a)-o(1)$ uniformly in this range. Native binary sums satisfy $Y_l(\alpha)\ge \min(2,M)^{0.44l}$: the asymptotic bound in Theorem 1 holds at every width by submultiplicativity. [Breuillard and Varjú, Theorem 1](https://arxiv.org/pdf/1810.13363#page=2)

The resulting exponent is at least $0.44\min(a,1/a)-o(1)$. Substituting $(1-\sigma)/k-o(1)\le a\le\tfrac12\log_2 W$ proves (1). For example, at $k=5$ and $|E|=p^{o(1)}$, any fixed $W\le 2^{10}$ gives $Y_n(x)\ge p^{0.088-o(1)}$ under the span condition. The proof also applies when the count is bounded by $p^{\sigma+o(1)}$ in place of $p^\sigma$. Controlling these counts for unrestricted large-order multipliers remains open. [Support certificate without a return, and density estimate for unbounded weight](how-consecutive-powers-improve-the-binary-support-certificate-from-a-thin-annulus.md)
