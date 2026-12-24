# A three sevenths bound for binary prefixes

## Two consequences for subset sums

Write $`A_v(z)`$ for the set of subset sums of $1,z,\ldots,z^{v-1}$ and $`S_v(z)=\ln|A_v(z)|`$. All digits here are binary. We use the [total nontorsion degree estimate](the-total-nontorsion-degree-without-counting-heights.md#a-bound-for-the-entire-nontorsion-part) in two ways.

**At every prime.** Let $p>2^{N-1}$ be prime and let $x$ have order at least $N$ modulo $p$. Set $`S=S_N(x)`$, $s=S/N$ and $`T=2S-S_{2N}(x)`$. For sufficiently small $s$ take $G$ to be the [common integral lift](../2026-12-23/a-common-lift-through-the-saturation-width-from-two-ordinary-strides.md#choosing-the-recurrence-and-bounding-its-degree). Then

~~~math
  \boxed{\displaystyle
    \sum_{\substack{P\ {\rm irreducible}\\P\mid G,\ M(P)>1}}
           \mathop{\mathrm{mult}}_P(G)\deg P
                \ll\frac{s^{1/3} T}{\ln(1/s)} .}                     \tag{1}
~~~

Here $M(P)$ is Mahler measure and the factors are monic. The bound includes unmarked factors, even if they have different heights. The same estimate holds with $`S-S_N(x^k)/k`$ in place of $T$ for any integer $k\ge2$, since $`T\le3(S-S_N(x^k)/k)`$ by consecutive blocks.

**At short widths.** Let $\alpha$ be a nontorsion algebraic unit of degree $d\to\infty$ and log Mahler measure $H$. Put

~~~math
       J=\ln d,\qquad \ell=\ln J,\qquad Z=J/\ell,\qquad
                      X=dJ,\qquad B=X/\sqrt\ell .
~~~

Suppose $H\le C Z^{-3}$ for a fixed $C$. No condition on ratios of conjugates is needed. For every integer $v\ge1$,

~~~math
  \boxed{\displaystyle
      S_v(\alpha)\gg_C
          \min\left\{v,\ X,\ B(v/B)^{1/7}
                                 \ln^{3/7}(2+v/B)\right\}.}          \tag{2}
~~~

In particular

~~~math
 \begin{aligned}
       S_{\lceil X\rceil}(\alpha)&\gg_C
                          X\left(\frac{\ln\ell}{\ell}\right)^{3/7},
       \\ S_v(\alpha)&\gg_C X
                    \qquad\left(v\ge X(\ell/\ln\ell)^3\right).
 \end{aligned}                                                       \tag{3}
~~~

The [earlier prefix estimate](linear-growth-through-a-shorter-width-from-the-powered-lists.md#the-length-bound) gave the exponent $1/2$ on the vanishing factor at $X$. The second line of (3) gives order of magnitude from below. The [full asymptotic for longer words](../2026-12-23/the-full-excess-at-shorter-lengths-at-the-leading-rate.md#the-range-of-lengths) has a specific leading constant under stronger assumptions.

Equations (2)–(3) hold at a prime root $x$ of the minimal polynomial whenever $`vH+d\ln v<\ln p`$ at the width being used. A nonzero difference of binary readings at $\alpha$ then has absolute norm at most $`e^{vH}v^d<p`$, so it cannot vanish at $x$. Equality at $\alpha$ implies equality at $x$ by reduction. In particular both thresholds in (3) transfer to any [retained near-minimum](../2026-12-23/retained-ordinary-minima-at-arbitrarily-slow-rates.md#a-test-at-one-length-and-its-double) with such a lift and $dJ=o(\ln p)$. Beyond the second threshold monotonicity suffices. Both bounds also hold up to absolute factors for minus the log largest atom under independent fair bits, by the [support comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md).

## The common lift at the prime

Write $D=\deg G$, $`H_G=\ln M(G)`$ and $`E_G(t)`$ for the log volume of the first $t$ coefficient shifts less $`tH_G`$. Use $`t_W(G)=(W-D)H_G+E_G(W-D)`$. By [the lift estimates (1) and (5)](../2026-12-23/a-common-lift-through-the-saturation-width-from-two-ordinary-strides.md#a-degree-bound-and-an-exact-range-for-all-coefficients),

~~~math
     Y=S-NH_G>0,\qquad Y\ll T,\qquad
               D\ln(1/s)+E_G(N)\ll Y,\qquad H_G\lt s.
~~~

Take $W=D+\lceil Y/s\rceil$. Then $W\asymp Y/s$, $W\ge2D$ and $W-D\le N$. Monotonicity of the excess by Jensen on the orthogonal residuals gives $`t_W(G)\ll Y`$. Thus the total nontorsion degree estimate with volume budget a constant times $Y$ gives (1).

## Reducing the degree in the circle estimate

For (2) write $`S=S_v(\alpha)`$, $s=S/v$ and $\lambda=\ln(1/s)$. We may assume $s$ sufficiently small and $S\le X$. By the [binary kernel estimates](linear-growth-through-a-shorter-width-from-the-powered-lists.md#choosing-the-prime-interval) there is a monic integral multiple $G$ of the minimal polynomial of $\alpha$, with unit constant term, such that

~~~math
       D=\deg G\ll S/\lambda,\qquad H_G\ll s,\qquad E_G(v)\ll S.
~~~

At ambient width $v$ we have $`t_v(G)\ll S`$, so the new degree estimate gives

~~~math
              f=\deg(\text{nontorsion part of }G)
                        \ll S s^{1/3}/\lambda .                     \tag{4}
~~~

We need a density of comparably small mass. Choose a prime $r\asymp s^{-1/3}$, form the [sorted polynomial](the-total-nontorsion-degree-without-counting-heights.md#following-a-root-to-an-output-outside-the-input) $`R_r`$ of $G$, and put

~~~math
       I=\gcd(G,R_r),\qquad F=G/I,\qquad w=\lfloor v/r\rfloor .
~~~

Take averages over the embeddings of a common Galois field. Since $D=o(w)$, the lcm of $`G,R_r`$ fits at ambient width $w$. The sorted volume bound gives $`\langle t_w(R_r)\rangle\le t_{rw}(G)\ll S`$. The [gcd and lcm inequality (3)](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md#sorting-the-rotations) therefore gives $`\langle t_w(I)\rangle\ll S`$. The complementary resultant is a nonzero algebraic integer, so its mean log modulus is nonnegative.

The [cyclotomic calculation (2)](../2026-12-23/the-cyclotomic-part-after-sorting-prime-rotations.md#the-exact-excess) shows that the degree $D'$ of $F$ satisfies

~~~math
                 D'\le f+D/(r-1)\ll S s^{1/3}/\lambda .              \tag{5}
~~~

Let $P$ be an irreducible factor of $G$ of **least positive absolute logarithmic Weil height**, and put $`d_*=\deg P`$, $`H_*=\ln M(P)`$. All positive heights are multiplied by $r$ on passing to $`R_r`$. Thus $P$ divides $F$ at every embedding, even if the original minimal polynomial no longer does. We have

~~~math
          H_*/d_*\le H/d,\qquad H_*\gg Z^{-3},\qquad d_*\gg_C d .   \tag{6}
~~~

Indeed $`d_*\le D\ll dJ`$ and the [degree lower bound (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution) applies to all nontorsion units. Bounded degrees have a fixed positive lower bound by finiteness at bounded measure. The final inequality follows by the hypothesis on $H$.

Use the [circle pairing and optimizing densities](../2026-12-23/joint-readings-and-fixed-powers-at-the-leading-rate.md#covolumes-and-circle-densities), with $`V(t)=-\ln|2\sin\pi t|`$, $`\mathcal B(y,z)=\int(V*y)z`$ and $`\|z\|^2=\mathcal B(z,z)`$. Write $`\mu_A`$ for the sum of the folded root measures of $A$. At the common cap $w$ subtract the optimizer for $I$ from the one for $G$. By [monotonicity at a fixed cap](../2026-12-23/monotone-density-increments-at-all-cyclotomic-orders.md#monotonicity-at-a-fixed-cap) the resulting density $z$ satisfies

~~~math
     z\ge0,\quad \int z=D',\quad V*(\mu_F-z)\ge-e,\qquad
            0\le e\ll S/w\ll s^{2/3},\qquad
                     \langle\|z\|^2\rangle\ll S.                     \tag{7}
~~~

In fact $e$ is at most the potential error for $G$ at shift width $w-D$. The squared norms of the two optimizers are bounded in mean by their respective log volumes times two plus their degrees. This obtains (7) without needing a volume bound for the quotient.

## Applying the prime tests at the least height

Put

~~~math
            U=\max\{1,D'/(dZ)\},\qquad Q=c Z^2\ell/U ,
~~~

where $c>0$ is sufficiently small in terms of $C$. We have $1\le U\ll\ell$ and $\ln Q\asymp\ell$. Use primes $q$ in $[Q,2Q]$.

We detail why the [prime tests with degree drops](linear-growth-through-a-shorter-width-from-the-powered-lists.md#tests-of-bounded-energy-even-when-the-degree-drops) apply to $P$ here. Omit primes dividing the gcd of its positive exponents, losing $O(J/\ell)=O(Z)$ primes. At each remaining prime $P$ is not a polynomial in $T^q$, so the degree loss factor under the $q$-th power is less than $q$. This is the only substitution restriction at that prime in the [construction (6)](../2026-12-20/the-discriminant-of-the-original-polynomial-at-every-slow-multiplier.md#a-polynomial-for-every-unramified-prime). It gives a monic integer polynomial $`B_q`$ with $`h_q`$ distinct irreducible factors of degree $`d_*`$, log measure $`q h_q H_*`$ and $`|\mathop{\mathrm{Res}}(P,B_q)|\ge q^{d_* h_q}`$. Distinct primes give disjoint lists. Omit any test meeting $G$, losing at most $`D/d_*\ll_C J`$ further primes. Since $J=o(Q/\ln Q)$, the remaining number is $`N\asymp_C Z^2/U`$.

Use the auxiliary optimizer for $P$ at shift width $`\lceil d_* Z^6 J\rceil`$. Its squared norm is $`O(d_* J)`$ and its potential error is $`O(Z^{-6})=o(H_*)`$ by the Vandermonde estimate and (6). The cited test densities $`\rho_q`$ have mass $`d_*`$ and

~~~math
   V*(\mu_{B_q}/h_q-\rho_q)\ge-O(q H_*),\qquad
        \|\rho_q\|^2\ll d_*(J+qH_*)\ll_C d_*J .
~~~

The last step uses $`H_*\le H d_*/d\ll_C J/Z^3`$ and $`Q\ll_C Z^2\ell`$. For distinct retained primes, the folded resultant bound gives $`\mathcal B(\rho_q,\rho_{q'})\ll d_* Q H_*`$. Pairing with (7) gives

~~~math
    \langle\mathcal B(z,\rho_q)\rangle
       \le d_*(H_G+e)+O(D' q H_*)-d_*\ln q
       \le -c_2 d_*\ell .                                            \tag{8}
~~~

Here one may replace $e$ by its uniform bound. The extra resultant after extracting $P$ has nonnegative mean log modulus by integrality, and $`H_F\le H_G`$ at every embedding. By (6), $`D' q H_*/d_*\le D' q H/d\le 2c C\ell`$, so the choice of $c$ suffices.

Let $\bar\rho$ be the mean over the retained primes. By (6),

~~~math
    \|\bar\rho\|^2\ll d_* (J/N+Q H_*)
              \ll_C \frac{d_*^2}{d}\frac{\ell U}{Z}.
~~~

Cauchy–Schwarz in the circle pairing and the embedding average, using (7)–(8), gives $`S\gg_C dZ\ell/U=X/U`$. When $U>1$, use (5) to get

~~~math
                S^2 s^{1/3}\gg_C (X^2/\ell)\lambda=B^2\lambda.
~~~

Substituting $s=S/v$ yields $`S\gg_C B(v/B)^{1/7}\lambda^{3/7}`$. For $v\le2B$ this suffices. For $v>2B$, either $S\ge\sqrt{vB}$, which implies the required bound directly, or $\lambda\ge\tfrac12\ln(v/B)$. This proves (2).

The factor in the first line of (3) still tends to zero. The argument gives no positive absolute lower bound on $`S_N(x)/N`$ at all eligible prime inputs.
