# A power saving at rational cusps for bounded winning degrees

Fix a degree cutoff $`D\ge2`$. Among minimal polynomials $`P`$ of nontorsion algebraic units of degree at most $`D`$, let $`d_n`$ be the least degree minimizing $`2^{\deg P}\lVert P^{[n]}\rVert_1`$. Here the roots of $`P^{[n]}`$ are the $`n`$th powers of the roots of $`P`$, with multiplicity, and the norm is the sum of absolute coefficients. Form

~~~math
 \Pi_d(q)=\prod_{n\ge1}(1-q^n)^{-d_n},\qquad
 Q_d(q)=q\frac{d}{dq}\log\Pi_d(q).
~~~

The logarithm is the analytic branch with value zero at the origin.

There is one even, $`B`$-periodic real sequence $`w_n`$ and there are constants $`C_D,\delta,\sigma>0`$ such that, for every root of unity $`\xi`$ of order $`b`$ and all $`0<t\le1`$,

~~~math
 \left|t\log\Pi_d(\xi e^{-t})-C(\xi)\right|
 +\left|t^2 Q_d(\xi e^{-t})-C(\xi)\right|
 \le C_D b^\sigma t^\delta .                                             \tag{1}
~~~

Set $`L=\mathrm{lcm}(B,b)`$. The common leading term is

~~~math
 c_j(\xi)=\frac1L\sum_{a=1}^L w_a\xi^{ja},\qquad
 C(\xi)=\sum_{j\ge1}\frac{c_j(\xi)}{j^2}.
~~~

The same bound holds for the two functions with $`w`$ in place of $`d`$. The function $`Q_w`$ becomes a holomorphic weight-two quasimodular form on a congruence subgroup after addition of a constant. Thus (1) gives a rate for approximation by one quasimodular form, simultaneously at all rational cusps. The fixed-cutoff input and the qualitative rational-cusp limits are established in the earlier partition-product theorem. [Periodic weights and generalized eta factors](../2026-12-16/the-partition-product-of-the-least-winning-degrees.md#a-quasimodular-form-with-the-same-leading-term-at-every-rational-cusp)

If $`\gcd(b,B)=1`$, write $`\bar d=B^{-1}\sum_{a=1}^B w_a`$. The Chinese remainder theorem gives $`c_j=\bar d`$ for $`b\mid j`$ and zero otherwise, so $`C(\xi)=\bar d\zeta(2)/b^2`$. Both expressions in (1) have this leading term with relative error tending uniformly to zero for $`b\le t^{-\kappa}`$, for every $`0<\kappa<\delta/(2+\sigma)`$. Neither the exponent in (1) nor its implied constant depends on the denominator or numerator. They can depend on the cutoff. The same proof applies to the unrestricted degrees if the infimum of Mahler measure is attained, using the resulting fixed finite family. A bound uniform as $`D`$ grows would require additional information.

## The finite phase torus

At fixed degree the bounds $`2^a M(P)^n\le 2^a\lVert P^{[n]}\rVert_1\le4^a M(P)^n`$, for $`a=\deg P`$, bound every winner's measure in terms of one competitor. Bounded degree and measure bound the integer coefficients. Only finitely many polynomials can compete, and eventually they all have the least measure at the cutoff. Comparisons of their scores are Boolean combinations of signs of finite real sums $`\sum_\lambda c_\lambda\lambda^n`$. This follows by writing each coefficient as a signed sum of powers of products of conjugates and taking the maximum over all sign choices for the coefficient norm.

Let $`v`$ collect all algebraic phases $`\lambda/|\lambda|`$ in these comparisons. The closure $`K`$ of its powers has a connected torus $`K^0`$ of dimension $`s`$ and cyclic component group of order $`B`$. On a fixed component, take each comparison's largest modulus for which the coefficient function of the phases is not identically zero. This is a real trigonometric polynomial $`f`$ there. Dividing by the corresponding modulus to the power $`n`$ gives $`f(v^n)+O_D(\rho^n)`$ with $`0<\rho<1`$. A comparison whose coefficient functions all vanish is an exact tie on the whole component. These leading comparisons define a bounded function $`F`$ giving a degree on each component. Its values on the union $`Z`$ of the zero sets of its nonzero leading polynomials can be assigned arbitrarily. Off $`Z`$ it is locally constant. Conjugate pairs in the comparisons have equal real coefficients, so inversion preserves the leading comparisons. The component means of $`F`$ are the even weights $`w_a`$.

Two facts control the boundaries in a connected component. Its normalized Haar measure within distance $`u`$ of $`Z`$ is $`O_D(u)`$ for $`0<u\le1`$. Indeed, in finitely many bounded tangent-half-angle coordinate charts a trigonometric polynomial has a polynomial numerator with nonvanishing denominator. The charts can be chosen on overlapping boxes with bounded derivatives and inverses. Each nonempty zero set has codimension at least one. The tube estimate for real algebraic sets in a bounded box gives the assertion. Also $`|f|\ge c\,\mathrm{dist}(\cdot,Z_f)^J`$ for some $`c,J>0`$ if $`f`$ has zeros, by the compact semialgebraic Łojasiewicz inequality in circle coordinates. A zero-free $`f`$ has a positive minimum in absolute value. The finitely many comparisons therefore give the following uniform rule for each $`N\ge2`$. Except at the first $`O_D(\log(2N))`$ indices, for $`n\le N`$ one has $`d_n=F(v^n)`$ whenever the distance to $`Z`$ exceeds $`1/N`$. [Wongkew, tube-volume theorem](https://msp.org/pjm/1993/159-1/pjm-v159-n1-p10-s.pdf#page=3) · [Coste, Łojasiewicz inequality, Theorem 2.12](https://perso.univ-rennes1.fr/michel.coste/polyens/SAG.pdf#page=32)

## A rate on every arithmetic progression

Assume $`s\ge1`$. Use a basis of the character group of $`K^0`$ to identify it with a product of $`s`$ circles. These characters are restrictions of integer monomials in the ambient circle coordinates, so the coordinates $`\gamma_1,\ldots,\gamma_s`$ of $`v^B`$ are algebraic. The powers of $`v^B`$ are dense in $`K^0`$, so $`\gamma^h=\prod_i\gamma_i^{h_i}\ne1`$ for every nonzero $`h\in\mathbb Z^s`$. Fix $`A\ge1`$ large enough that

~~~math
             |1-\gamma^h|\gg_D(1+\lVert h\rVert_\infty)^{-A}.
~~~

Such an $`A`$ follows by applying the Baker–Wüstholz bound to the logarithms of the $`\gamma_i`$ and of $`-1`$. Choose the multiple of $`2\pi i`$ nearest the imaginary logarithmic sum, whose integer coefficient is $`O_s(1+\lVert h\rVert_\infty)`$. The remaining linear form is nonzero and its modulus is comparable to $`|1-\gamma^h|`$. [Baker and Wüstholz, Logarithmic forms and group varieties](https://doi.org/10.1515/crll.1993.442.19)

One choice of exponents in (1) is

~~~math
          \delta=\frac{1}{(A+s+1)(s+1)},\qquad
          \sigma=(A+1)\delta.                                             \tag{2}
~~~

Take $`M\ge1`$ successive points in any progression inside a component with step $`(v^B)^\ell`$, $`1\le\ell\le b`$. Let $`\Delta`$ be its box discrepancy, normalized by $`M`$. Character sums of frequencies $`0<\lVert h\rVert_\infty\le H`$ have normalized modulus at most $`O_D(b^AH^A/M)`$ by the geometric series and the preceding lower bound at $`\ell h`$. The Erdős–Turán–Koksma inequality, counting the $`O_s(H^s)`$ frequencies with their weights bounded by one, gives

~~~math
 \Delta\ll_D H^{-1}+b^AH^{A+s}/M,\qquad
 \Delta\ll_D \min\{1,(b^A/M)^{1/(A+s+1)}\}.
~~~

Choose $`H`$ comparable to $`(M/b^A)^{1/(A+s+1)}`$ when $`M>b^A`$ and otherwise use the trivial discrepancy bound. The estimate is uniform in the starting point. [Saito and Yoshida, Erdős–Turán–Koksma inequality](https://arxiv.org/pdf/2006.13930#page=26)

Grid the component in boxes of side comparable to $`u=\min(1,(b^A/M)^\delta)`$. For progressions in $`[1,N]`$ this side is at least $`1/N`$. Boxes meeting the $`1/N`$-neighborhood of $`Z`$ have total volume $`O_D(u)`$ by the tube estimate. On each other box $`F`$ is constant. There are $`O_D(u^{-s})`$ boxes in all. Comparison with their volumes therefore bounds the error in the mean degree on this progression by $`O_D(u+u^{-s}\Delta)=O_D(u)`$, apart from the initial exceptions already counted. This also works when $`u=1`$ by boundedness.

Split $`n\le N`$ into residue classes modulo $`L`$. On each class the twist $`\xi^{jn}`$ and the component mean are constant, and its step in $`K^0`$ has $`\ell=L/B\le b`$. For the nonempty classes of lengths $`M_a`$, one has $`\sum_a M_a^{1-\delta}\le L^\delta N^{1-\delta}`$ by concavity. The initial exceptions over *all* classes cost $`O_D(\log(2N))`$. Summing the progression errors gives

~~~math
       \left|\sum_{n\le N}(d_n-w_n)\xi^{jn}\right|
          \ll_D b^{(A+1)\delta}N^{1-\delta}.
~~~

The centered periodic sequence $`w_n\xi^{jn}-c_j`$ has partial sums $`O_D(\min(N,b))`$, since its period divides $`L\le Bb`$. Consequently, uniformly in $`j`$,

~~~math
        \left|\sum_{n\le N}d_n\xi^{jn}-c_jN\right|
                   \ll_D b^\sigma N^{1-\delta}.                           \tag{3}
~~~

For $`s=0`$ the component mean equals the eventual value on each progression modulo $`B`$. The same estimate holds with $`\delta=\sigma=1/2`$ by the periodic bound and the finite prefix.

## From the progression estimate to the cusp

Equation (3) holds with a real upper endpoint $`x>0`$ and $`c_jx`$ on the left. Rounding costs $`O_D(1)`$ for $`x\ge1`$ and the error is $`O_D(x)`$ for $`x<1`$. Partial summation against $`e^{-vx}`$ and $`xe^{-vx}`$ now gives, uniformly for $`v>0`$,

~~~math
 \sum_{n\ge1} d_n\xi^{jn}e^{-vn}
      =\frac{c_j}{v}+O_D(b^\sigma v^{-1+\delta}),\qquad
 \sum_{n\ge1} n d_n\xi^{jn}e^{-vn}
      =\frac{c_j}{v^2}+O_D(b^\sigma v^{-2+\delta}).
~~~

In the second estimate, integrating $`|1-vx|e^{-vx}x^{1-\delta}`$ costs a constant times $`v^{-2+\delta}`$. Insert $`v=jt`$. For $`\log\Pi_d`$ multiply the first identity by $`1/j`$ before summation. For $`Q_d`$ sum the second directly. Both normalized errors cost at most $`O_D(b^\sigma t^\delta)\sum_{j\ge1}j^{-2+\delta}`$, proving (1). The same argument for $`w`$ uses just its periodic partial sums.
