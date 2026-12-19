# Pointwise uniform mixed binary counts outside inverse pairs

At the lengths selected by the [price bound for exceptional primes](a-uniform-neighborhood-of-the-minimum-with-no-small-prime-readings.md), the two-variable problem has a sharper answer in a neighborhood of the minimum. For multipliers whose orders have no small prime factors, two different readings outside an inverse pair give nearly equal numbers of binary arrays at **every** residue. For an inverse pair they occupy only $p^{o(1)}$ residues.

We use a smaller square to test the two multipliers and many disjoint translates of it to control all nonconstant Fourier coefficients. The test works because short relations on the two axes put an explicit bound on the degrees needed to generate an ideal. This avoids waiting for consecutive equal ranks in the proof of the [general mixed product theorem](a-short-power-equation-from-two-slow-binary-words-and-their-mixed-products.md#a-bound-in-a-single-prime-field).

## Statement

Use $n=2^j$, primes $p$ of $n$ bits and multipliers of order at least $n$. Let $S_m(y)$ be the natural log of the number of binary subset sums of the first $m$ powers starting at one. Put $S=\min_{p,y}S_n(y)$ and $\rho=S/n$. Fix a positive nonincreasing summable sequence $b_j$.

**Theorem.** If uniform exponential growth fails, there exist arbitrarily large $j$ with $\rho\to0$ for which the following holds at every such $p$. Take any two multipliers $x,z$ of order at least $n$ with

~~~math
        S_n(x),S_n(z)\le (1+b_j)S .
~~~

Assume neither order is divisible by a prime through $j^{10}$. Use independent fair bits $C_{ab}$ and put

~~~math
                  W=\sum_{0\le a,b\lt n} C_{ab} x^a z^b .
~~~

For some absolute $c>0$, if $`z\notin\{x,x^{-1}\}`$ then

~~~math
        \boxed{\displaystyle
              \max_{u\in\mathbb F_p}|p\Pr(W=u)-1|\le e^{-c j^2}.}     \tag{1}
~~~

If $z=x$ or $x^{-1}$, then without any restriction on the prime divisors of the orders,

~~~math
                     \ln|\mathop{\mathrm{supp}}W|\le(2+o(1))S.          \tag{2}
~~~

Thus on this vertex set the graph joining two distinct multipliers when even one residue is missed is precisely the matching of inverse pairs. No assertion of nonemptiness for these restricted vertex sets is needed. Below we also give the general power obstruction without the condition on orders.

## Individual degrees and short relations

Apply [the selection (7)](a-uniform-neighborhood-of-the-minimum-with-no-small-prime-readings.md#selecting-a-decrease-with-a-lower-bound-on-every-preceding-interval) with $b_j$ enlarged to $\max(b_j,j^{-2})$, retaining this notation for the enlargement. Choose $M\ge10$ sufficiently large there. Denote the native dyadic minima by $s_i$ as in that proof. We have $\rho=s_j$, $s_{j-1}\ge(1+M b_j)\rho$, $s_{j+1}\ge(1-O(1/j))\rho$ and $`h_n^*\ge(1-o(1))\rho`$, with $`h_n^*`$ the least positive log Mahler measure of a unit through degree $n$.

At each $y=x,z$ use the unit $\alpha_y$ of [(9) in that argument](a-uniform-neighborhood-of-the-minimum-with-no-small-prime-readings.md#reading-the-cost-from-the-classes). Its minimal polynomial has exponent gcd one. Put $d_y=\deg\alpha_y$, $H_y=\ln M(\alpha_y)$, using $M(\cdot)$ for Mahler measure. We have

~~~math
 \begin{aligned}
      (1-o(1))\rho\le H_y&\le(1+b_j)\rho,\qquad
          n/j^6\ll d_y,\qquad d_y\ln n=o(S),
       \\ S_v(y)&\le v(1+b_j)\rho+O(S/j) \qquad(1\le v\le n).
 \end{aligned} \tag{3}
~~~

Indeed let $X$ be the excess there and $H_0$ the log measure of the full gcd. The [native two-block loss and earlier width bound (4)–(5)](the-original-prime-width-at-almost-every-dyadic-scale.md#comparing-nearby-widths-before-choosing-the-prime) give

~~~math
      2n s_{j+1}\le S_{2n}(\alpha_y)
          \le2S_n(y)-c_0X+o(X),\qquad
             S_v(y)\le S_v(\alpha_y)\le v H_0+O(X).
~~~

It follows that $X\ll S/j$. The [degree bound of the lift](lifting-every-mask-through-the-full-width-by-weighted-recurrence-projections.md#statement) gives $d_y=o(X)$ and hence the upper degree estimate. For the lower bound, embedding boxes give $(n/2)s_{j-1}\le(n/2)H_y+d_y\ln(4n)$. Compare the two bounds on the heights and use $\rho\gg j^{-3}$ and $b_j\ge j^{-2}$.

If $z=x$ or $x^{-1}$, after rescaling the array is a polynomial in $x$ of degree less than $2n$ with coefficients from zero through $n$. The embedding box estimate at $\alpha_x$ bounds its log count by $2n H_x+O(d_x\ln n)$, proving (2).

## An ideal from a small square

Take $v=\lfloor C n/j\rfloor$ for a large absolute $C$, put $w=6v$ and $F_i=[0,i)^2\cap\mathbb Z^2$. For a list of sites with integer relation lattice $\Lambda$, at threshold $t$ take the greatest-rank minimizer among sublattices $M$ of

~~~math
                  (\#\mathrm{sites}-\mathop{\mathrm{rank}}M)t+\ln\det M .
~~~

As usual, the determinant is the Euclidean covolume. We use the [variational inclusions](lifting-every-mask-through-the-full-width-by-weighted-recurrence-projections.md#one-polynomial-at-consecutive-widths) under isometric placement on a larger list and under increase of the threshold. Multiplying the whole sublist by the same nonzero residue preserves its relations.

For $y=x,z$ on the first $v$ powers take the minimizer at $\lambda=\ln\sqrt2$ and let $G_y$ be the primitive gcd of its rows as polynomials. By (3) we can ensure $S_v(y)/v\le 1.2\rho$. By the [initial estimates (2)](lifting-every-mask-through-the-full-width-by-weighted-recurrence-projections.md#the-available-determinant-at-the-full-length), $G_y$ is monic, has unit constant term, and has log measure at most $1.2\rho$. It is divisible by the minimal polynomial of $\alpha_y$, since the axis rows embed into the length-$`n`$ minimizer. There is no other nontorsion factor, counting multiplicities, since $`2h_n^*>1.2\rho`$.

No cyclotomic factor can reduce to zero at $y$. In fact if $\Phi_m(y)=0$ then $m\ge n$, whereas $\varphi(m)\le v$. The elementary bound $\varphi(m)\gg m/\ln\ln(5m)$ contradicts this for large $n$. To see the bound, in the product for $m/\varphi(m)$ the primes up to $\ln m$ cost $O(\ln\ln(5m))$ by the [prime reciprocal sum (6)](detecting-vanishing-averages-by-the-primes-that-lower-the-count.md#the-upper-estimate). Larger prime factors have bounded total reciprocal sum by counting them with $\ln m$.

Let $M_i$ denote the minimizer at threshold $4$ for the square of products $x^a z^b$ on $F_i$. Suppose its minimum at $w$ is strictly below $\ln p$. Then the same holds at $2v$ by monotonicity. Identify vectors with polynomials in $X,Z$ and set

~~~math
       U_i=\mathbb Q M_i,\qquad
       R=\mathbb Q[X,Z]/(G_x(X),G_z(Z)).
~~~

We will use two facts about the rational spans.

1. Every fitting monomial multiple of $G_x$ or $G_z$ on $F_{3v}$ belongs to $U_w$.
2. If $J$ is the ideal of $R$ generated by the image of $U_{2v}$, every representative of $J$ supported on $F_{3v}$ belongs to $U_w$.

For the first assertion consider the axis $x$. The gcd of the rows of degree less than $v$ is a rational polynomial combination of them with multiplier degrees at most $v$. Indeed divide out the gcd and reduce all but one of the Bézout multipliers modulo the remaining nonzero row after division. The coefficient for that row is obtained by division and has degree at most $v$ as well. This represents $G_x$ using translates of the axis rows on $[0,2v)$. Thus even after shifting by up to $3v$ along the axis the representation fits in the square, and the variational inclusions put all its terms in $U_w$. The same argument works on the other axis.

For the second assertion, reduce the multipliers of the generators of $J$ to degrees below $v$ in each variable. The products then fit in $F_{3v}$ and belong to $U_w$ by the shift inclusions. Any other representative supported on $F_{3v}$ differs by a combination of fitting shifts of the two monic polynomials, by division in the separate variables. This proves the claim.

The monomials in $F_{2v}$ span $R/J$ and the map kills $U_{2v}$. Thus the ring has dimension at most the codimension of $U_{2v}$, hence at most $(\ln p)/4<n$. Evaluation at $(x,z)$ descends to the image of $\mathbb Z[X,Z]$ in $R/J$. Indeed an integral polynomial mapping to zero can first be reduced integrally modulo the two monic gcds, which vanish at the respective residues. The remainder belongs to $U_w$ by the second assertion. The lattice $M_w$ is saturated in its rational span. It is primitive in the modular kernel by minimality, so the index in its integral saturation divides $p$. The determinant is less than $p$, forcing that index to be one. Thus the remainder vanishes modulo $p$.

As in the [joint field construction](a-short-power-equation-from-two-slow-binary-words-and-their-mixed-products.md), the evaluation factors on integral polynomials through a field quotient $K=\mathbb Q(\alpha,\beta)$, of degree $D<n$, with $\alpha,\beta$ the images of $X,Z$. Indeed the product of the annihilators of the factors of a composition series of $R/J$ is zero. One of their contractions to the integral image must lie in the kernel of evaluation since that kernel is prime. Each annihilator gives a field quotient. By the axis factor identification, $\alpha$ and $\beta$ are conjugates of $\alpha_x$ and $\alpha_z$ respectively.

## Why the obstruction reduces to an inverse pair

Let $h$ denote the absolute logarithmic Weil height. If $\alpha,\beta$ were multiplicatively independent, [Pontreau, Corollaire I.1](https://www.impan.pl/shop/en/publication/transaction/download/product/82160#page=3) applied to the transposition would give

~~~math
                    D h(\alpha)h(\beta)\gg(\ln(3D))^{-26}.
~~~

But (3) bounds the left side by $O(j^{12}/n)$, which is impossible. Hence for coprime nonzero signed integers $r,s$ and a root of unity $\zeta$ of order $g$ in $K$ we have

~~~math
                         \alpha^s=\zeta\beta^r .                      \tag{4}
~~~

Modulo roots of unity choose a generator $\gamma$ of their joint group, realized by an integral monomial in the two units with possibly negative exponents. Then $h(\alpha)=|r| h(\gamma)$, $h(\beta)=|s| h(\gamma)$ and $`D h(\gamma)\ge h_n^*`$. Thus $|r|+|s|\ll j^6$ by (3). Also

~~~math
      \varphi(g)\le [K:\mathbb Q(\alpha)]\,
                  [\mathbb Q(\alpha)\cap\mathbb Q^{\rm ab}:\mathbb Q]
                                \ll j^9 .                            \tag{5}
~~~

Indeed adjoining $\zeta$ to $\mathbb Q(\alpha)$ costs at least its degree divided by the indicated intersection degree. The latter degree is $O(j^3)$ by the [abelian subfield bound (1)](abelian-subfields-and-the-relations-at-all-later-powers.md#the-height-estimate). This proves the promised obstruction without any restriction on the order factors. In the prime field it gives $x^{gs}=z^{gr}$.

With the stated restrictions all prime factors of $g$ are at most $j^{10}$ by (5), so the reduction of $\zeta=\alpha^s/\beta^r$ has order one. Reduction is injective on these roots of unity since $p\nmid g$, hence $\zeta=1$. Choose integers $u,v'$ with $ur+v's=1$. We can now take $\gamma=\alpha^u\beta^{v'}$, with **exact** identities

~~~math
                  \alpha=\gamma^r,\qquad\beta=\gamma^s,\qquad
                         K=\mathbb Q(\gamma).
~~~

Write $H(\gamma)=D h(\gamma)$. We have $`h_n^*\le H(\gamma)\le H_x<2h_n^*`$, since $[K:\mathbb Q(\alpha)]\le|r|$. The [integer height ratios (6)](the-exact-price-of-small-ordinary-counts-at-prescribed-powers.md#the-exponents-giving-a-smaller-count) now imply that both $|r|$ and $|s|$ divide the exponent gcd of the minimal polynomial of $\gamma$. Indeed both heights are less than twice $H(\gamma)$, and inversion preserves the measure. The exponent gcd at $\gamma^r$ is that at $\gamma$ divided by $|r|$, by substitution and irreducibility, with reversal for a negative exponent. By the selection theorem it is one. The same holds for $s$. Thus $|r|=|s|=1$ by coprimality. Reduction gives $z=x$ or $z=x^{-1}$.

## From disjoint translates to pointwise counts

For $`z\notin\{x,x^{-1}\}`$ under the order condition, we have proved that the cost at $w$ equals $\ln p$. The same conclusion holds without the order condition if there is no power equation with the bounds from (4)–(5). Hence $M_w$ is the full modular kernel $\Lambda$. By comparison with sublattices of codimension $l$, each rank-$`l`$ orthogonal lattice quotient has determinant at most $e^{4l}$. Thus $e^4\Lambda^\vee$ is weakly stable, meaning every sublattice has determinant at least one.

Let $V$ be the integer vector of representatives of the products in $F_w$ and write $f(b)$ for the absolute value of the Fourier coefficient of the fair bit sum on this square at $b\in\mathbb F_p$. Put $m=\lfloor n/w\rfloor^2\gg j^2$. As in the [repeated interval estimate](a-short-power-equation-from-two-slow-binary-words-and-their-mixed-products.md), for an absolute $c_1>0$,

~~~math
        f(b)^m\le
              \exp\big(-c_1 m\,\mathop{\mathrm{dist}}
                        (b V/p,\mathbb Z^{w^2})^2\big).
~~~

This uses $`|\cos(\pi t)|\le\exp(-c_1\mathop{\mathrm{dist}}(t,\mathbb Z)^2)`$ at every site. The closest representatives for distinct nonzero $b$ are distinct nonzero points of $\Lambda^\vee$ by the coordinate at one. The [stable Gaussian estimate (2)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) therefore gives

~~~math
           \sum_{b\ne0} f(b)^m
                  \le (1-e^{-c_2 m})^{-w^2}-1\le e^{-c_3 j^2},
~~~

since $\ln w=O(j)$. The $m$ disjoint squares fitting in the array are scaled copies by nonzero field elements $a_i$. Dropping the remaining Fourier factors and applying Hölder gives

~~~math
       \sum_{b\ne0}\left|\mathbb E e^{2\pi i bW/p}\right|
          \le\sum_{b\ne0}\prod_{i=1}^m f(a_i b)
          \le\prod_{i=1}^m\left(\sum_{b\ne0} f(a_i b)^m\right)^{1/m}
          =\sum_{b\ne0} f(b)^m .
~~~

Fourier inversion proves (1). The same estimate works if all bits outside the $m$ disjoint squares are fixed in advance.
