# Linear growth through a shorter width from the powered lists

## The length bound

Let $P$ be the monic minimal polynomial of a nontorsion algebraic unit $\alpha$ of degree $d$. Put

~~~math
   H=\ln M(P),\qquad Z=H^{-1/3},\qquad L=\ln Z,\qquad W=ZL,
   \qquad S_v(z)=\ln\left|\sum_{j=0}^{v-1}\{0,z^j\}\right| .
~~~

Take $H$ sufficiently small. Write $`E_P(n)`$ for the log Euclidean volume of the first $n$ coefficient shifts of $P$ less $nH$. Set

~~~math
       B=\frac{d L}{\sqrt{H R}} .
~~~

We may use either of the following values of $R$.

* Take $`R=\max\{W,\ln d-d^{-1}\ln|\mathop{\mathrm{disc}}P|\}`$, or more simply $`R=\max\{W,\ln d\}`$.
* Take $`R=\max\{W,E_P(n)/d\}`$ at any auxiliary width $n\ge 2d$ with $`E_P(n)\ll nH`$. Constants in this case may depend on the implied constant.

**Theorem.** For every positive integer $v$,

~~~math
    \boxed{\displaystyle
        S_v(\alpha)\gg\min\left\{v,\ B\sqrt{\min\{L,\ln(2+v/B)\}}\right\}.}   \tag{1}
~~~

The auxiliary width need not be related to $v$. There is no restriction on quotients of distinct conjugates. At the leading rate $H\sim(9/4)(\ln\ln d/\ln d)^3$, write $J=\ln d$, $\ell=\ln J$, $X=dJ/2$. Then $B\asymp X/\sqrt\ell$ in the first choice, so

~~~math
    S_v(\alpha)\gg v\quad(1\le v\le X/\sqrt\ell),\qquad
    S_{\lceil X\rceil}(\alpha)\gg X\sqrt{\ln\ell/\ell}.              \tag{2}
~~~

The [full leading excess](../2026-12-23/the-full-excess-at-shorter-lengths-at-the-leading-rate.md#the-range-of-lengths) concerns longer words. The present argument shortens the prime interval according to the degree of the fitted multiple. It leaves a vanishing factor at $v\asymp X$.

## Tests of bounded energy even when the degree drops

First suppose the positive exponents of $P$ have gcd one. Use the [circle pairing and capped optimizer (6)–(8)](../2026-12-23/joint-readings-and-fixed-powers-at-the-leading-rate.md#covolumes-and-circle-densities). Write $`V(x)=-\ln|2\sin\pi x|`$, $`\mathcal B(u,z)=\int(V*u)\,dz`$, and $`\|z\|^2=\mathcal B(z,z)`$. The folded root measure of a polynomial $A$ is $`\mu_A`$. At a width large enough compared with its degree $`d_A`$, the optimizer $z$ has mass $`d_A`$ and

~~~math
   V*(\mu_A-z)\ge-\delta_A,\qquad
   n\delta_A+\tfrac12\|z\|^2\le E_A(n)+d_A/2
~~~

when the width is $n$. We have an optimizer $\nu$ for $P$ with $`\|\nu\|^2\ll dR`$ and $`\delta_P\ll H`$. In the second choice of $R$ the width is sufficient since $`E_P(n)+nH\ge(d/2)\ln\lfloor(n+d)/d\rfloor`$ by [disjoint power bases](../2026-12-23/the-total-nontorsion-degree-from-expansion-on-prime-exponents.md#the-bound-for-any-collection-of-heights), so $n/d\to\infty$. For the first choice take $n=\lceil d Z^6 R\rceil$. The [Vandermonde upper bound (4)](../2026-12-23/joint-readings-and-fixed-powers-at-the-leading-rate.md#covolumes-and-circle-densities) gives $`2E_P(n)\le d(R+\ln(1+n/d)+2H)\ll dR`$.

For each odd prime $q$ take the [test polynomial $`B_q`$ in (6) over the rationals](../2026-12-20/the-discriminant-of-the-original-polynomial-at-every-slow-multiplier.md#a-polynomial-for-every-unramified-prime). It is squarefree with $`h_q`$ irreducible factors of degree $d$, log measure $`q h_q H`$, and $`|\mathop{\mathrm{Res}}(P,B_q)|\ge q^{d h_q}`$. Different primes give disjoint lists by height. We construct densities $`\rho_q`$ of mass $d$ with

~~~math
       V*(\mu_{B_q}/h_q-\rho_q)\ge-q\delta_P,\qquad
                      \|\rho_q\|^2\ll d(R+qH).                       \tag{3}
~~~

For pushforward $`T_q`$ by multiplication by $q$, the potential error is multiplied by $q$ by the sine product. Rotation preserves it. In particular, two disjoint rotated lists can be paired using the [folded resultant bound (7)](../2026-12-23/joint-readings-and-fixed-powers-at-the-leading-rate.md#covolumes-and-circle-densities) plus each potential error times the opposite mass. When a family of such resultants is permuted by Galois, the sum of their logarithms is nonnegative by integrality.

Let $e$ be the degree loss factor on raising $\alpha$ to the $`q`$th power. If $e=1$, take $`\rho_q=T_q\nu`$. The Fourier identity
$`\|T_q\nu\|^2=\sum_{j=0}^{q-1}\mathcal B(\nu,\nu^{(j/q)})`$
uses rotations by $j/q$ turns. The nontrivial rotations of the roots are disjoint from the original list. Their summed cost is at most $`2(q-1)d(H+\delta_P)`$, proving (3).

If $e>1$, the cited construction has $`e<q`$, $`h_q=(q-1)/e`$, and $`B_q`$ consists of the $q-1$ nontrivial rotations of the distinct powered roots by multiples of $1/q$. Those rotations are pairwise disjoint since the degree does not drop again at $q^2$. Average the same rotations of $`T_q\nu`$ to obtain $`\rho_q`$. The measure $`T_q\mu_P`$ repeats each distinct powered root $e$ times, so the averaged measure is exactly $`\mu_{B_q}/h_q`$. In the squared norm the diagonal costs at most $`q\|\nu\|^2/(q-1)`$ since $`\|T_q\nu\|^2\le q\|\nu\|^2`$ by Fourier expansion. The off-diagonal terms together cost at most $`2dq(H+\delta_P)`$ by the same resultant argument with multiplicities. This proves (3).

## Choosing the prime interval

Write $`S=S_v(\alpha)`$, $s=S/v$, $\lambda=\ln(1/s)$. It suffices to treat sufficiently small $s$. By the [binary kernel estimates (5)](../2026-12-23/a-common-lift-through-the-saturation-width-from-two-ordinary-strides.md#choosing-the-recurrence-and-bounding-its-degree), using their algebraic version at $\alpha$, the greatest-rank optimizer at price $\ln\sqrt2$ has a monic unit gcd $G$ divisible by $P$, of degree $D$, with

~~~math
              D\lambda\ll S,\qquad H_G\ll s,\qquad E_G(v)\ll S .
~~~

Equivalently these follow directly from the [two-block estimates (1), (3)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept). Its capped optimizer $z$ at width $v$ has mass $D$, $`\|z\|^2\ll S`$ and $`\delta_G\ll s`$. We prove

~~~math
                        S\gg B\sqrt{\min\{L,\lambda\}}.              \tag{4}
~~~

We may assume $S\le dW$ since $B\sqrt L=dW\sqrt{W/R}\le dW$. Set

~~~math
          U=\max\left\{\sqrt{W/R},\frac{D}{dZ}\right\},\qquad
                 Q=c Z^2 L/U
~~~

for a small fixed $c>0$. Since $1/Z\le U\ll L$, we have $\ln Q\asymp L$ and $QH\le cL$. Use the primes in $[Q,2Q]$ omitting any with $`\gcd(G,B_q)\ne1`$. At most $D/d\ll ZL$ primes are lost, since each costs a distinct irreducible factor of degree $d$. By the prime number theorem the remaining number is $N\asymp Q/L\asymp Z^2/U$, as $ZL=o(Z^2/L)$.

For each retained prime, (3) and the resultant with $P\mid G$ give

~~~math
  \mathcal B(z,\rho_q)
       \le d(H_G+\delta_G)+Dq(H+\delta_P)-d\ln q\le-c_1 dL .
~~~

Indeed $D Q H\le c d L$, so choose $c$ small enough. For distinct primes the cross terms are at most $O(dQH)$ by (3) and coprimality. The mean $\bar\rho$ therefore satisfies

~~~math
       \|\bar\rho\|^2\ll d(R/N+QH)\ll d R U/Z^2,
~~~

using $R\ge W$ and $R U^2\ge W$. Cauchy–Schwarz gives $S\gg d W^2/(R U)$. If the first term defines $U$ this is $B\sqrt L$. Otherwise use $D\ll S/\lambda$ to get $S^2\gg B^2\lambda$. This proves (4).

For (1) we can suppose $v\ge 2B$, since otherwise (4) suffices at small $s$. If $S\ge\sqrt{vB}$ the conclusion follows from $\ln(2+v/B)\ll v/B$. Otherwise $\lambda\ge\tfrac12\ln(v/B)$, so use (4).

## Removing substitutions

Write $`P(T)=P_0(T^a)`$ with $a$ maximal. The $a$ classes of positions contribute independently over the field generated by $\alpha^a$, since the relative degree is $a$. If $`v<2a`$ each nonempty class has length at most two and the log count is $\gg v$. Otherwise shorten each to $\lfloor v/a\rfloor$. The log measure of $`P_0`$ is $H$, its degree $d/a$, and its discriminant defect is the same by the [derivative product (5)](../2026-12-20/the-discriminant-of-the-original-polynomial-at-every-slow-multiplier.md#discriminants-under-arbitrary-powering). For an auxiliary width, splitting the coefficient shifts by residues gives $`a E_{P_0}(\lfloor n/a\rfloor)\le E_P(n)`$ by orthogonality and monotonicity. Thus $`P_0`$ admits a parameter at most $R$ and a length scale at least $B/a$. Applying (4) to the shortened class proves (4) for $P$, since its rate is at most $2s$. This also proves (1) without the restriction on exponents.

## At the original prime and at retained minima

For a prime $p>2^{v-1}$ and $x$ of order at least $v$ modulo $p$, put $`s=S_v(x)/v`$ and suppose $s$ sufficiently small. For **every** marked polynomial $P$ of the [common lift (1), (7)](../2026-12-23/a-common-lift-through-the-saturation-width-from-two-ordinary-strides.md#a-degree-bound-and-an-exact-range-for-all-coefficients), with $B$ computed from that polynomial, we have

~~~math
       S_v(x)\ge Y\gg B\sqrt{\ln(1/s)},\qquad
                  2S_v(x)-S_{2v}(x)\gg B\sqrt{\ln(1/s)}.            \tag{5}
~~~

Indeed the common excess $Y$ there is bounded by a constant times the two-block loss. At $j=\lceil Y/s\rceil$ the algebraic log count satisfies $`S_j(\alpha)\ll Y`$. Apply (4) at $j$ and use $`H<s`$, hence $L\ge\ln(1/s)/3$. In particular an input of small rate forces $v\gg B\sqrt{\ln(1/s)}/s$.

Under the [retained near-minimum hypotheses (1)](../2026-12-23/retained-ordinary-minima-at-arbitrarily-slow-rates.md#a-test-at-one-length-and-its-double), use that note's $n,s,X$ and marked $P$. There $H\sim s$, $X=o(ns)$, $dW\ll X$ and [estimate (8)](../2026-12-23/retained-ordinary-minima-at-arbitrarily-slow-rates.md#excluding-the-other-nontorsion-factors) gives $`E_P(n)\ll X`$. The auxiliary choice therefore gives $R\ll X/d$. Formula (1) holds at the original multiplier for every $1\le v\le X/s$ with

~~~math
                  B=c_2 d\ln(1/s)\sqrt{d/(sX)}
~~~

for a sufficiently small fixed $`c_2>0`$. Indeed these lengths lift exactly by the cited partition comparison. The bounds control growth through a length depending on the lifted unit. They leave open uniform linear growth at the full bit length.
