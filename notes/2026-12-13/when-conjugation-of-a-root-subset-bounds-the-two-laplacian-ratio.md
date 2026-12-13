# When conjugation of a root subset bounds the two-Laplacian ratio

Let $P$ be the minimal polynomial of a nontorsion algebraic unit, of degree $d$ and log Mahler measure $H$. Choose two subsets $S,T$ of its complex roots, each of size $m$. Let $G$ be the Galois group of the splitting field, with a fixed inclusion into the complex numbers. Set

```math
 \gamma=\Pr_{g\in G}[gT=\overline{gS}].
```

Assume $T\ne S^{-1}$, where the inverse is applied to every root. If $\gamma\ge1/2$ and $m^2\le d$, then $H>1/64$. Thus the retained prime graphs whose approximating marked polynomial admits such a pair satisfy the absolute upper bound

```math
 R_p(x)\le (e^{1/32}-1)^{-1}+o(1).
```

The error is uniform as the primes increase. The stable functional has squared tail $1/(e^{2H}-1)$, and the finite approximation in the distance criterion is uniform when that tail is bounded. The restriction on the root subsets is imposed on the polynomial supplied by the distance criterion. [Prime-cycle ratio and its uniform approximation](a-distance-and-two-laplacians-on-the-prime-cycle-for-the-full-mahler-gap.md#from-the-distance-to-an-approximating-character)

The size restriction may be imposed after deleting common inverse pairs. Replace $S$ by $S\setminus T^{-1}$ and $T$ by $T\setminus S^{-1}$. At every matching embedding the two new sets still match under conjugation, and their common new size is positive. Thus large factors can also be tested when only a small part of their root sets differs under inversion.

Taking $T=S$ gives a sufficient condition directly on a single relative factor. If $F(Z)=\prod_{\lambda\in S}(Z-\lambda)$ has real coefficients at at least half the embeddings of its coefficient field and its roots are not closed under inversion, then $\gamma\ge 1/2$. This condition allows constant term $1$ or $-1$ and coefficient fields with both real and complex places. The single-root conjugation-image argument uses the product of two units. For root sets the first unequal coefficient detects differences even when the two root products agree. [Single-root estimate](../2026-12-09/what-a-repeated-complex-conjugation-image-forces-on-prime-power-targets.md)

## The first coefficient that distinguishes the subsets

Put $A(Z)=\prod_{\lambda\in S}(1-\lambda Z)$ and $D(Z)=\prod_{\mu\in T}(1-\mu^{-1} Z)$. Their coefficients are algebraic integers because the roots are units. Let $k\ge1$ be the first index at which the coefficients differ and put $`\Delta=[Z^k](A-D)`$. The hypotheses give $k\le m$ and $\Delta\ne0$. For $0<H\le\ln 2$ and $0<\gamma\le1$ one has

```math
 1\le \left(\frac{8mH}{d\gamma}\right)^\gamma
 \min\left\{
    \left(\frac{2m}{k}\right)^{1-\gamma}e^{2kmH/d},\,
    \left(2\binom{m}{k}\right)^{1-\gamma}e^{2mH/d}
 \right\}.                                                        \tag{1}
```

For $g\in G$ write $a_g=\sum_{gS}\ln^+|\lambda|$, $b_g=\sum_{gT}\ln^+|\mu^{-1}|$. Both lie in $[0,H]$ and both have mean $mH/d$, by transitivity on the roots and the unit norm. At a matching embedding the quotient $gA/gD$ has constant modulus on the circle after common factors are canceled. Indeed $gT=\overline{gS}$ and $`|1-\lambda z|=|\lambda|\,|1-\bar\lambda^{-1}z|`$ for $|z|=1$. Take finite Blaschke products $B_+,B_-$ for the zeros of $gA,gD$ respectively strictly inside the disk, including common zeros in both. Circle zeros occur in both polynomials and cancel. Dividing the quotient by $B_+/B_-$ leaves a nonvanishing holomorphic function across the closed disk of constant modulus on the boundary, so it is constant. Evaluation at zero gives

```math
 \frac{gA}{gD}=\frac{B_+/B_+(0)}{B_-/B_-(0)},\qquad
 |B_+(0)|=e^{-a_g},\qquad |B_-(0)|=e^{-b_g}.
```

For any disk self-map $B(Z)=\sum c_jZ^j$, one has $|c_k|\le1-|c_0|^2$. Averaging over rotations by the $`k`$th roots of unity gives a disk self-map in the variable $Z^k$ with constant term $c_0$ and linear term $c_k$; apply Schwarz–Pick at zero. The first $k-1$ Taylor coefficients of $gA/gD$ after its constant term vanish, and its coefficient at $k$ is $g\Delta$. Comparing coefficients of the normalized Blaschke products thus gives

```math
 |g\Delta|\le2\sinh a_g+2\sinh b_g\le4(a_g+b_g)
```

on the matching event. The last inequality uses $a_g,b_g\le\ln2$. Consequently the average of $\ln|g\Delta|$ conditional on a match is at most $\ln(8mH/(d\gamma))$ by Jensen's inequality.

At every embedding the logarithmic series at zero gives

```math
 k g\Delta=-\sum_{\lambda\in gS}\lambda^k+\sum_{\mu\in gT}\mu^{-k}.
```

Thus $|g\Delta|\le(2m/k)e^{k(a_g+b_g)}$. The elementary symmetric functions also give $|g\Delta|\le 2\binom{m}{k} e^{a_g+b_g}$. Apply either bound on the remaining embeddings. The mean there with the indicator retained of $a_g+b_g$ is at most $2mH/d$. Averaging $\ln|g\Delta|$ over $G$ gives a nonnegative number by the integer norm, proving (1).

For $\gamma\ge1/2$ and $m^2\le d$, raising the first bound of (1) to $1/\gamma$ gives $1\le32H e^{4H}$. This is false for $H\le1/64$. More generally, fix $1/2<\gamma_0\le1$ and $C>0$. A uniform positive lower bound for $H$ holds whenever $\gamma\ge\gamma_0$ and $m^2\le C d\ln(2d)$. Indeed put $\eta=(1-\gamma)/\gamma$. The first bound raised to $1/\gamma$ is

```math
 1\le \frac{8mH}{d\gamma}(2m/k)^\eta e^{2kmH/(d\gamma)}.
```

Its logarithm as a function of $k$ is convex, hence attains its maximum at $1$ or $m$. At $k=1$ the right side is $O_{C,\gamma_0}(H)$ since $1+\eta\le1/\gamma_0<2$, $m\le d$, and $m^{1/\gamma_0}/d$ is bounded under the stated growth condition. At $k=m$ take $H$ small enough that $2CH/\gamma_0\le1/4$. The right side is $O_{C,\gamma_0}(H d^{-1/4}\sqrt{\ln(2d)})$. Both bounds are less than one for all sufficiently small $H$, uniformly in $d$.

## A factor with constant term one over a field of mixed signature

For an example take $t^4-t^2-1=0$, $U=Z^4+Z^3+5Z^2+Z+1$, and $V=Z^3-Z$. The polynomial $F=U+tV$ has constant term one and is nonreciprocal. Its coefficient field $E=\mathbb Q(t)$ has two real and two nonreal embeddings: $t^2$ generates $\mathbb Q(\sqrt5)$ and has a negative conjugate, so it is nonsquare there. At $11$, $t\mapsto2$ is a simple root reduction, hence gives a degree-one place by Hensel's lemma. The reduction $f=Z^4+3Z^3+5Z^2-Z+1$ is irreducible there. Indeed $Z^{121}\bmod f=-3Z^3-4Z+1$ with $\gcd(Z^{121}-Z,f)=1$, and $Z^{14641}\bmod f=Z$. Thus $F$ is irreducible over $E$. For a root $z$ one has $V(z)\ne0$ and $t=-U(z)/V(z)$, giving degree $16$ over $\mathbb Q$. The norm polynomial $U^4-U^2V^2-V^4$ is therefore the reciprocal minimal polynomial.

Its roots are all nonreal. For real $t$ and nonzero real $z$, put $w=z+z^{-1}$ and $v=z-z^{-1}$. Then $F(z)/z^2=w^2+w+3+tv\ge w^2-(1+|t|)|w|+3>0$ since $|v|\le|w|$ and $|t|<3/2$. For nonreal $t$ a real root would require $V(z)=U(z)=0$, which is impossible. This example attains $\gamma=1/2$ and $m^2=d$ and illustrates the root-set condition when both the factor product and the count of real roots of $P$ give no information.

## The product of the contracting roots

Let $u$ be the product of all the strictly contracting roots of $P$. Its modulus in the given embedding is $e^{-H}$, so $u-u^{-1}$ is a nonzero algebraic integer. Each conjugate of $u$ is a product of a subset of the roots of $P$. Its modulus lies between $e^{-H}$ and $e^H$. If a fraction $\rho$ of the embeddings send $u$ to a real number, the norm gives

```math
 (2\sinh H)^\rho (2\cosh H)^{1-\rho}\ge1.
```

On real conjugates use $|u-u^{-1}|\le2\sinh H$; at every place use $|u-u^{-1}|\le2\cosh H$. For $\rho\ge1/2$ this implies $`H\ge\tfrac12\mathop{\mathrm{arsinh}}(1/2)`$, regardless of the number of contracting roots. The hypotheses in both criteria can deteriorate as the field varies. For instance the product for a degree-$`d`$ Salem number is its contracting root and has just two real conjugates. For reciprocal $P$, the root-set criterion also has a precise signature restriction. Every root in $T\mathbin{\triangle}S^{-1}$ must land off the unit circle at a matching embedding. Indeed a root $v$ on that discrepancy with $|g v|=1$ would satisfy $g^{-1}\overline{g v}=v^{-1}$. The matching condition would give $v\in T$ exactly when $v^{-1}\in S$, a contradiction. Thus $\gamma$ is at most the off-circle fraction by transitivity. In the Salem signature the bound $2/d$ can be attained by taking $S=T$ to be a single real root. This explains why varying the subsets in this argument alone still leaves the Salem branch open.
