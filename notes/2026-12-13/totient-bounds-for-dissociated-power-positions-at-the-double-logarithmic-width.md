# Totient bounds for dissociated power positions at the double-logarithmic width

Let $p$ be prime, $n=\lceil\log_2 p\rceil$, $a=\lfloor\log_2 n\rfloor\ge6$, and let $x\in\mathbb F_p^\times$ have order $r\ge n$. Write $D$ for the largest number of positions in $0,\ldots,a-1$ whose powers of $x$ have distinct binary subset sums, including the empty sum. The same positions satisfy the weighted cap in the supplied manuscript *Weighted subset sums of powers modulo a prime*. Its Sections 1–3 give the extraction estimate used below. [The every-prime weighted criterion](a-local-weighted-subset-test-on-arbitrarily-short-prime-power-prefixes.md#a-choice-of-prefix-that-works-at-every-prime)

Uniformly over these orders as $n\to\infty$,
```math
 \frac Da\ge\min\left\{\frac12,\ (1-o(1))
                   \frac{\log_2 p}{12\varphi(r)}\right\}.                 \tag{1}
```
Thus $\varphi(r)\le Cn$ for fixed $C>0$ guarantees a positive fraction even when $r/n$ grows. There is also a finite criterion for keeping **every** position,
```math
        2\ln p>\varphi(r)\ln a+(a-1)^2\quad\Longrightarrow\quad D=a.    \tag{2}
```

## A resultant at the actual order

If $D<a$, Sections 1–2 of the supplied manuscript produce a monic irreducible nontorsion unit polynomial $f$ of degree $d<a$ vanishing at $x$ modulo $p$. Every signed collision polynomial of degree below $a$ is divisible by $f$ over the integers. Its first $d$ positions are therefore dissociated. With $t=\log_2 M(f)$ for the Mahler measure $M$, the manuscript proves
```math
        d\le D,\qquad D\ge(a/12)\min(t,6).
```

Write $h$ for the number of distinct roots of $f$ modulo $p$ having order $r$, so $h\ge1$. For every divisor $s\mid r$, let $`H(s)=\log_2\|\Phi_s\|_1`$, where the norm sums absolute coefficients. Then
```math
 \frac Da\ge\min\left\{\frac12,\;
 \frac{h\log_2 p}{\displaystyle\min_{s\mid r}
       \{12(r/s)\varphi(s)+aH(s)\}}\right\}.                            \tag{3}
```
Indeed $G_s(T)=\Phi_s(T^{r/s})$ vanishes at all $h$ roots. It divides $T^r-1$, and $p\nmid r$, so its reduction splits into distinct linear factors. Multiplication by $f$ on $\mathbb Z[T]/(G_s)$ has kernel dimension at least $h$ modulo $p$. The Smith normal form shows that its nonzero determinant is divisible by $p^h$. Evaluating this resultant instead at the complex roots of $f$ gives
```math
       h\log_2 p\le dH(s)+(r/s)\varphi(s)t.
```
If $D<a/2$ then $t\le12D/a$. Substitution of both bounds in terms of $D$ proves (3). The choice $s=1$ uses $T^r-1$, and a prime divisor $s=q$ uses just $q$ coefficients. Taking $s=r$ uses degree exactly $\varphi(r)$.

For $r>1$ and $|z|=\exp(-1/r)$, the Möbius product for $\Phi_r(z)$ has $2^{\omega(r)-1}$ factors in each of numerator and denominator, where $\omega(r)$ counts distinct prime divisors. Each numerator factor has modulus at most two and each denominator factor has modulus at least $1-\exp(-1/r)\ge1/(2r)$. Cauchy's coefficient bound gives
```math
 H(r)\le\log_2(e(1+\varphi(r)))+2^{\omega(r)-1}\log_2(4r)=r^{o(1)}.
```
Here $r\ge(\omega(r)+1)!$ gives the last estimate. Since $a\le\log_2 r$ and $\varphi(r)\ge\sqrt{r/2}$, one has $aH(r)=o(\varphi(r))$ uniformly for $r\ge n$. This proves (1) and retains the factor $h$ in its numerator whenever $D<a$. Related estimates at logarithmic width count joint evaluations at several roots. [Joint evaluations at one order](../2026-12-11/how-the-totient-of-the-order-controls-joint-readings-of-one-binary-word.md)

In particular, let $\theta>1$ solve $\theta^3-\theta-1=0$. A failure $D<\delta a$ with $0<12\delta\le\log_2\theta$ forces $M(f)<\theta$. Smyth's theorem then makes $f$ reciprocal, so $x^{-1}$ supplies a distinct second root of order $r$. Formula (3) consequently requires $\varphi(r)>(2-o(1))\log_2 p/(12\delta)$ in this case. [Smyth's theorem on nonreciprocal algebraic integers](https://doi.org/10.1112/blms/3.2.169)

## The size of a single signed collision

Suppose $P(T)=\sum_{i=0}^{a-1}b_i T^i$ vanishes at $x$, where $`b_i\in\{-1,0,1\}`$ and exactly $m\ge1$ coefficients are nonzero. Since $\varphi(r)\ge\sqrt{r/2}\ge2^{(a-1)/2}>a-1$, its resultant with $\Phi_r$ is nonzero. It is a multiple of $p^h$, since $f\mid P$. For each complex primitive $`r`$th root $\zeta$, average $|P(\zeta)|^2$ over those roots. The diagonal terms contribute $m$. For $1\le|k|\le a-1$, the Ramanujan sum satisfies
```math
 \left|\sum_{\mathop{\mathrm{ord}}(\zeta)=r}\zeta^k\right|
 =\left|\mu(r/g)\frac{\varphi(r)}{\varphi(r/g)}\right|
 \le g\le a-1,\qquad g=\gcd(r,k).
```
The arithmetic-geometric mean inequality applied to the squared product gives
```math
 p^{2h/\varphi(r)}
 \le m\left(1+\frac{(m-1)(a-1)}{\varphi(r)}\right),
 \qquad
 2h\ln p\le\varphi(r)\ln m+(m-1)(a-1).                                \tag{4}
```
Using $h\ge1$ and $m\le a$ proves (2). More finely, every set of $m$ positions is dissociated if the right side of (4) is less than $2\ln p$. When the collision factor is known to be reciprocal, the same test uses $4\ln p$.

## Proof of the extraction estimate from the supplied manuscript

Choose a signed collision, strip its initial power of $T$, and change its sign so it is monic. A monic irreducible factor $f$ vanishes at $x$ and has constant coefficient $\pm1$. The coefficient Euclidean norm bounds Mahler measure by Jensen's formula, giving $M(f)\le\sqrt a$. For any nonzero integer $Q$ of degree below $a$ with coefficients bounded by 22,
```math
 |\mathop{\mathrm{Res}}(f,Q)|\le (22a)^d M(f)^{a-1}
 \le(22a^{3/2})^{a-1}<2^{2^a-1}\lt p.
```
The strict bound follows from $\log_2(22a^{3/2})<2a$ and $2a(a-1)<2^a-1$ at $a\ge6$. Thus $Q(x)=0$ exactly when $f\mid Q$. If $f=\Phi_m$ then $r\mid m$, so $d=\varphi(m)\ge\sqrt{m/2}>a-1$, impossible. This proves the asserted transfer and $d\le D$.

For a progression of $L$ retained candidate positions with step $v$, write $\beta=\alpha^v$ for a complex root $\alpha$ of $f$. Let $g$ be the minimal polynomial of $\beta$, $u=\log_2 M(g)$, and $D'$ the maximum dissociated size on the progression. Draw $L$ independent uniform digits in $`\{0,\ldots,22\}`$ and call their sum against the powers on the progression $Y\in\mathbb F_p$. Measured in bits, the entropy satisfies
```math
 L\left[\log_2 23-\tfrac12\log_2\big((\pi e/6)(1+528\,2^{-2u})\big)\right]
 \le H(Y)<1.1L+6D'.
```

For the upper bound represent each attainable sum by a nonnegative integer word of minimum digit sum, breaking ties lexicographically. Its support is dissociated, since a signed relation on the support can be added with either sign to reduce the cost or break the tie. The expected digit sum is at most $11L$. Bound entropy by cross-entropy against the product law with one-digit probabilities $q(k)=(64/95)64^{-\mathbf 1_{k>0}}(31/32)^k$. These sum to one. The result is $H(Y)\le6D'+L[\log_2(95/64)+11\log_2(32/31)]<6D'+1.1L$.

For the lower bound reveal digits successively. At any step let $Z$ be the remaining word and let $w$ project the first coordinate vector $e_0$ orthogonally onto the space of real coefficient vectors divisible by $g$ in that length. For a vector $V=gR$ its first coordinate has modulus $`|R(0)|\le M(R)\le2^{-u}\|V\|_2`$, since $|g(0)|=1$. Hence $`\|w\|_2\le2^{-u}`$. By the transfer above, all tails with the given $Y$ and past differ inside this space. The value $11+\langle e_0-w,Z-11\mathbf 1\rangle$ is determined by the information revealed. Its mean-square error for the next digit is $`44\|w\|_2^2`$ by independence *before* conditioning. Adding independent uniform noise on $[-1/2,1/2]$ converts the digit's conditional entropy to differential entropy and adds $1/12$ to the squared error. The Gaussian entropy bound and the chain rule give the lower inequality.

The bracket on the left is increasing and concave in $u$. Replacing $\pi e/6$ by $3/2$ gives lower bounds $2.626$ at $u=3$ and $4.143$ at $u=6$. Interpolation and monotonicity give $D'\ge L\min(u,6)/12$ for $u\ge3$. For $u<3$, induct on $L$ (one position suffices at $L=1$). Split into even and odd positions in the progression. If $[\mathbb Q(\beta):\mathbb Q(\beta^2)]=1$, squaring doubles $u$, and the longer part has at least $L/2$ positions. If the degree is two, squaring preserves $u$, and the two dissociated subsets unite because $1,\beta$ are independent over $\mathbb Q(\beta^2)$ and every signed modular relation transfers to $\beta$. Both assertions about squaring follow by counting conjugates with multiplicity. The induction now applies in both cases. The full progression gives the asserted bound on $D$.
