# A single missing binary residue and the number of colors

At one prime make an edge when binary choices on the mixed products of two power lists miss even one residue. Under failure of uniform growth, the extremal clique and coloring numbers both recover the reciprocal of the minimum binary growth rate with leading constant one.

The [larger-alphabet test (11)](a-short-power-equation-from-two-slow-binary-words-and-their-mixed-products.md#a-single-missing-residue-per-edge) uses digits through $n$. Here all digits are binary. We impose a tighter neighborhood and a short injective prefix. We prove that many primes still support the required cliques.

## The graph and a sufficient bound

Put $n=2^j$. Use all primes $p$ with $n$ bits and all multipliers $y$ of order at least $n$. Denote the log number of binary subset sums on $1,y,\ldots,y^{m-1}$ by $S_m(y)$. Put

~~~math
          S=\min_{p,y}S_n(y),\qquad
          \rho=S/n,\qquad\kappa=(\ln2)/\rho,\qquad m_0=j^{40}.
~~~

At each such prime form the graph with vertex set

~~~math
 \mathcal V_p=\left\{
       y:\ \mathop{\mathrm{ord}}_p y>p^{1/3},
        \ \gcd(\mathop{\mathrm{ord}}_p y,(j^{10})!)=1,
          \ S_n(y)\le(1+j^{-2/3})S,\quad S_{m_0}(y)=m_0\ln2
                    \right\}.
~~~

Join distinct $x,z$ if

~~~math
            \left\{\sum_{0\le a,b\lt n} c_{ab} x^a z^b:
                      c_{ab}\in\{0,1\}\right\}\ne\mathbb F_p .
~~~

Write $\omega_p$ for the maximum clique size and $\chi_p$ for the chromatic number, both zero on the empty graph.

**Theorem.** If uniform exponential growth fails, outside a set of $j$ with finite sum of $1/j$ we have $\kappa\to\infty$ and

~~~math
               \boxed{\displaystyle
                     \max_p\omega_p\sim\max_p\chi_p\sim\kappa.}        \tag{1}
~~~

The lower bound holds at $2^{n-o(n)}$ primes of the indicated size. Every edge satisfies, for coprime nonzero signed integers $r,s$,

~~~math
                x^s=z^r,\qquad |r|+|s|\le(1+o(1))\kappa.             \tag{2}
~~~

Consequently a positive uniform growth rate would follow from **any** fixed proportional saving on the clique bound for sufficiently small $\rho$ on a set of indices with divergent reciprocal sum. For example it suffices to find in every family of $\lceil0.99\kappa\rceil$ vertices a distinct pair whose binary products cover the field, in the indicated regime. In the [single target version](#one-fixed-target) it suffices for this pair to hit just the residue $2^{-1}$ modulo $p$. No such saving is proved here.

## The common widths and the cliques

Let $h_D$ be the least positive log Mahler measure of an algebraic unit of degree at most $D$. Set

~~~math
          a_j=\lceil(\ln j)^2\rceil,\qquad D_0=2^{j-a_j},
                  \qquad R=j^{60}.
~~~

Under failure, $h_{2^j}\downarrow0$ and $h_{2^j}\gg j^{-3}$. Outside a set of indices with finite reciprocal sum,

~~~math
                h_{D_0}\le(1+j^{-2/3}/10)h_{2^{j+1}}.               \tag{3}
~~~

Indeed summing the log ratios on $J\le j<2J$ costs $O((\ln J)^3)$ by monotonicity and the degree bound, counting each one-step decrease $O((\ln J)^2)$ times. Thus violating indices have reciprocal sum $O(J^{-1/3}(\ln J)^3)$ there, summable over dyadic $J$.

Apply the [root construction (4)–(8)](one-near-minimum-with-all-root-degrees-and-a-moving-cutoff.md#choosing-a-degree-below-the-bit-length) with degree cutoff $D_0$ and list length $R$. We recall why the changed choices work. The least-degree unit $\theta$ attaining $H=h_{D_0}$ has $T^d-\theta$ irreducible over $\mathbb Q(\theta)$ for all $d\ge1$. The cyclotomic intersection degree in that proof is $O(j^9)$, so the [choice of Frobenius](one-near-minimum-with-all-root-degrees-and-a-moving-cutoff.md#prescribing-the-small-prime-factors-of-the-reduction-order) costs a root degree $R^{O(1)}$ since $\ln j=O(\ln R)$. The [prime-count estimate (7)](one-near-minimum-with-all-root-degrees-and-a-moving-cutoff.md#the-prime-count-with-changing-field-and-modulus) needs $D_0 R^C=o(n)$ for every fixed $C$, which holds. Thus at $2^{n-o(n)}$ primes there is a reduction $y$ of order greater than $p^{1/3}$ coprime to $R!$, with all roots $x_d$ of degrees $d\le R$ taken in its own subgroup.

The [all-prime lower bound (1)](the-full-small-measure-constant-for-binary-sums-at-every-prime.md) gives $\rho\ge h_n$ for large $j$. At $x_d$, the embedding upper bound gives $S_n(x_d)\le nH+O(d D_0\ln n)$, by reducing a root of $\theta$ of degree $d\deg\theta$. In particular

~~~math
         h_{2^{j+1}}\le h_n\le\rho\le (1+j^{-2/3}/5)h_{2^{j+1}},
                   \qquad S_n(x_d)\le(1+j^{-2/3})S .                \tag{4}
~~~

For $d\ge j^{41}$ the short prefix is injective, since the degree exceeds $m_0$ and every nonzero binary difference there has log absolute norm at most $dD_0\ln(2m_0)+m_0 H=o(n)$. Inversion preserves all counts by reversing the positions.

Fix $0<\delta<1$. Take the least odd integer $G\ge j^{41}$ and use the roots with $d=Gi$ for $1\le i\le(1-\delta)\kappa/2$, and their inverses. These indices lie below $R$ since $\kappa\ll j^3$. The vertices are distinct by the order condition. For any two root indices $d,d'$ in this list the [embedding calculation for mixed arrays](a-short-power-equation-from-two-slow-binary-words-and-their-mixed-products.md#a-sharp-transition-for-binary-products-on-a-family-of-roots) bounds the log count by

~~~math
           nH\frac{d+d'}{\gcd(d,d')}+O(R^2 D_0\ln n)
                      \le (1-\delta+o(1))\ln p .
~~~

This is unchanged by inversion in either coordinate. Letting $\delta$ decrease to zero proves the lower bound of (1).

## A small square with controlled determinant

Suppose $x,z$ are adjacent. At each vertex $y$ use the [weighted lift](lifting-every-mask-through-the-full-width-by-weighted-recurrence-projections.md#statement), with parameter $\lceil n(\ln2)/S_n(y)\rceil-1$. Denote the unit by $\alpha_y$ and its degree by $d_y$. Its log measure is between $h_n$ and $(1+j^{-2/3})\rho$. Thus by (4) the excess over the full gcd has size $O(Sj^{-2/3})$. By [the earlier width argument in (3)](pointwise-uniform-mixed-binary-counts-outside-inverse-pairs.md#individual-degrees-and-short-relations),

~~~math
        S_l(y)\le l(1+j^{-2/3})\rho+O(S j^{-2/3})
                                           \quad(1\le l\le n).
~~~

Moreover every binary difference vanishing at $\alpha_y$ reduces to zero at $y$. Applying the embedding box bound at $m_0$ gives

~~~math
                m_0\ln2\le m_0(1+j^{-2/3})\rho+d_y\ln(4m_0),
                  \qquad d_y\gg j^{40}/\ln j.                       \tag{5}
~~~

Put $v=\lfloor Cn/j^{2/3}\rfloor$ with $C$ large and fixed, so $S_v(y)\le1.2 v\rho$. On $F_i=[0,i)^2\cap\mathbb Z^2$ use the greatest-rank lattice $M_i$ minimizing

~~~math
         (i^2-\mathop{\mathrm{rank}}M)t+\ln\det M,\qquad t=4,
~~~

over sublattices of the integer relations on $x^a z^b$ there. Put $w=6v$. The minimum at $w$ must be strictly below $\ln p$. Otherwise the [disjoint squares Fourier estimate](pointwise-uniform-mixed-binary-counts-outside-inverse-pairs.md#from-disjoint-translates-to-pointwise-counts) with $\lfloor n/w\rfloor^2\gg j^{4/3}$ squares gives pointwise relative error at most $\exp(-c j^{4/3})$, contrary to adjacency.

Use the [small square ideal argument](pointwise-uniform-mixed-binary-counts-outside-inverse-pairs.md#an-ideal-from-a-small-square), with the same notation $G_x,G_z$ for the monic axis gcds at length $v$. Its proof uses only $S_v(y)\le1.2v\rho$, $2h_n>1.2\rho$, $v=o(n/\ln\ln n)$ and the incidence of the short axis lattices with the full ones. These hold here. Let $\mathcal I$ be the rational polynomial ideal generated by $G_x(X),G_z(Z)$ and the rows of $M_{2v}$. In particular we have a field quotient $K=\mathbb Q(\alpha,\beta)$ of the quotient algebra, with reduction to $x,z$ on the integral image. Here $\alpha,\beta$ have the minimal polynomials of $\alpha_x,\alpha_z$ respectively. The algebra has dimension $k\le(\ln p)/4<n$, and $D=[K:\mathbb Q]\le k$.

We need a determinant bound for the **whole** ideal at $w$. Let $\Lambda$ be its integral kernel on that square, consisting of the integral vectors in $\mathcal I$ supported on $F_w$. We claim

~~~math
                        4k+\ln\det\Lambda\le9\ln p .                 \tag{6}
~~~

First, the rational span of all fitting translates of $M_{2v}$ in $F_w$ is precisely the part of $\mathcal I$ on $F_w$. Here fitting means translating the whole $2v$ square inside $F_w$. For a proof choose on each axis a length-$`v`$ minimizing row reaching its last site, at threshold $\ln\sqrt2$. Such a row exists by shifting if all rows miss the last site. Every fitting translate of this row lies in our span, since it can be placed in a translated $2v$ square. By separate division over the rationals by these two rows, reduce a polynomial supported on $F_w$ to degrees below $v$ on both axes. For the remainder in the ideal reduce the multipliers of the $M_{2v}$ generators modulo the two gcds. Their products then fit on $F_{3v}$. The remaining difference is a combination of fitting shifts of the two gcds on $F_{3v}$ by monic division. Each such shift is a linear combination of shifted axis rows on $F_w$, by the degree bound for Bézout multipliers in the small square proof. This proves the span claim.

Now tile $F_w$ by nine disjoint translates of $F_{2v}$. The direct sum of the corresponding lattices costs at most $9\ln p$, since the full modular kernel costs $\ln p$ in each. Adjoin all other fitting translates of $M_{2v}$ one at a time. This cannot increase the cost. Indeed for any translate $L$ and any sublattice $L'$ of it, minimality on its own square gives

~~~math
                 \ln\det L-\ln\det L'
                         \le 4(\mathop{\mathrm{rank}}L-\mathop{\mathrm{rank}}L').
~~~

Take $L'$ to be its intersection with the lattice so far and use submodularity of log covolume under sum and intersection. Saturating the sum can only lower its determinant. The span claim identifies this saturation with $\Lambda$, which has codimension $k$ since the monomials of $F_v$ span the quotient. This proves (6).

## From a missing binary value to a short relation

Monic division by the gcds makes the integral image a free abelian group of rank $k$ generated by the monomials on $F_v$. In an integral basis its evaluation matrix on $F_w$ maps onto $\mathbb Z^k$ and its kernel is $\Lambda$. Use the [four-corner determinant calculation (4)](a-short-power-equation-from-two-slow-binary-words-and-their-mixed-products.md#the-determinant-from-four-corners-of-the-array) with $k$ independent columns in $F_v$ and their shifts by $w-v$ on either or both axes. The four blocks are disjoint. With $h$ denoting absolute logarithmic Weil height, it gives

~~~math
       (w-v)D(h(\alpha)+h(\beta))
                       \le\ln\det\Lambda\le9\ln p,
                   \qquad D(h(\alpha)+h(\beta))\ll j^{2/3}.          \tag{7}
~~~

If the units were multiplicatively independent, [Pontreau, Corollaire I.1](https://www.impan.pl/shop/en/publication/transaction/download/product/82160#page=3) would give $D h(\alpha)h(\beta)\gg(\ln(3D))^{-26}$. The upper bound from (7) is $O(j^{4/3}/D)$, impossible by (5) and $D\le n$.

Thus as in the [power relation argument](a-short-power-equation-from-two-slow-binary-words-and-their-mixed-products.md#the-power-relation-and-the-number-of-partners), for coprime nonzero signed integers $r,s$ and a root of unity $\zeta$ of order $g$ we have

~~~math
                   \alpha^s=\zeta\beta^r,\qquad
                   L=|r|+|s|\ll j^{2/3}\kappa .
~~~

Indeed take a generator $\gamma$ modulo torsion of the group of the two units, represented in $K$. Then $D h(\gamma)\ge h_n$ and $h(\alpha)+h(\beta)=L h(\gamma)$. Further, $D/d_x\ll j^{2/3}\kappa$ by (7) and $d_x h(\alpha)\ge h_n$. As in the [cyclotomic estimate (5)](pointwise-uniform-mixed-binary-counts-outside-inverse-pairs.md#why-the-obstruction-reduces-to-an-inverse-pair), we get $\varphi(g)\ll (D/d_x)j^3\ll j^{20/3}$. All prime factors of $g$ are therefore below $j^{10}$. The order conditions give $x^s=z^r$ upon reduction.

To improve the preliminary bound on $L$, invert either vertex if needed, so $r,s>0$. The support size is unchanged. By Bézout there is a residue $u$ with $u^r=x$, $u^s=z$. Assume $L\ge(1+\delta)\kappa$ for fixed $\delta>0$. The index set of products $u^{ra+sb}$ contains an interval of length $N=(1-o(1))Ln$ repeated at least $\lceil(\ln n)^2\rceil$ times, since $r,s$ are polynomial in $j$. We have $N h_n>\ln p$ eventually by (4).

The [repeated interval proof (7)](a-short-power-equation-from-two-slow-binary-words-and-their-mixed-products.md#repeated-sites-give-pointwise-uniformity) now applies. In detail the univariate relation lattice on $N$ successive powers of $u$ at threshold four must have cost $\ln p$. Otherwise its last equal pair of positive codimensions gives a polynomial of degree $k_0\le(\ln p)/4$ whose fitting shifts span a minimizer at width at least $N-k_0$. Its reducing factor is a nontorsion unit factor because this span contains the length-at-most-$`n/3`$ axis relations at $x$ after substituting $T^r$ for the variable. These relations fit since $r\le L$. By monotonicity the cost at this last equal pair is at most the cost at $N$. The determinant lower bound then gives $\ln p>(N-2k_0)h_n+4k_0\ge N h_n$, a contradiction. With full cost, the repeated copies give pointwise relative error $\exp(-\Omega((\ln n)^2))$ by the same Fourier argument. This contradicts adjacency. Since $\delta$ was arbitrary this proves (2).

## Coloring all components

At a vertex $x$ the number $a_x=h(\alpha_x)>0$ is independent of the edge by the axis factor argument. At every edge, (4) of the [inverse pair note](pointwise-uniform-mixed-binary-counts-outside-inverse-pairs.md#why-the-obstruction-reduces-to-an-inverse-pair) gives $a_z/a_x=|s|/|r|$. Use the [coloring by height ratios](a-short-power-equation-from-two-slow-binary-words-and-their-mixed-products.md#coloring-by-reduction-of-the-height-ratios). Choose a prime $P=(1+o(1))\kappa$ above every edge bound in (2) by the prime number theorem. Divide heights by one height per component and reduce modulo $P$ up to sign. The ratios are rational and all numerator and denominator prime factors are below $P$, by multiplying along a path. Adjacent vertices of different heights have different classes because $|r|+|s|<P$. For equal heights, coprimality forces $|r|=|s|=1$, so the only remaining edges are inverse pairs. One additional binary choice separates these. This gives at most $P-1$ colors and proves (1).

## One fixed target

On the same vertex sets, join distinct $x,z$ just when there is **no** choice of binary coefficients satisfying

~~~math
            \boxed{\displaystyle
                  2\sum_{0\le a,b\lt n} c_{ab}x^a z^b=1
                               \qquad\text{in }\mathbb F_p.}          \tag{8}
~~~

The conclusions (1) and (2) hold unchanged. In fact put $B=2^{j^2}$. We may use an even smaller graph. Join the pair only if there is no solution to **any** of the congruences

~~~math
             v\sum_{0\le a,b\lt n} c_{ab}x^a z^b=u,\qquad
           |c_{ab}|\le B,\quad 2\le v\le B,\quad |u|\le B,\quad
                                \gcd(u,v)=1,                          \tag{9}
~~~

with integer coefficients. Thus a sufficient covering statement for uniform exponential growth asks for just **one pair and one nonintegral rational target** among all these choices. The same $\lceil0.99\kappa\rceil$ family size and small-rate quantifiers apply.

Indeed the two new graphs are subgraphs of the original one, so only the cliques require proof. Use the same roots and inverses as before, with indices $d,d'$. Put $`D=\mathop{\mathrm{lcm}}(d,d')`$, $r=D/d$, $s=D/d'$, and take a root $\xi^D=\theta$ reducing to $x_D$. This reduction exists by irreducibility over $\mathbb Q(\theta)$ and the prescribed root in the subgroup of $y$. Then $x,z$ lift to $\xi^{\pm r},\xi^{\pm s}$ respectively. We have $\deg\xi\le D D_0$, $H(\xi)=H$, where $H(\cdot)$ is log Mahler measure, and $r+s\le(1-\delta)\kappa$.

The lifted sum in (9) is an algebraic integer, including for negative exponents since $\xi$ is a unit. It cannot equal $u/v$. Clear denominators and shift the Laurent polynomial by a monomial to obtain an ordinary polynomial $F$ of degree at most $(n-1)(r+s)$ with $F(\xi)\ne0$. The constant target is included in this degree bound because zero lies in the original exponent interval. We obtain

~~~math
 \begin{aligned}
       \ln|N_{\mathbb Q(\xi)/\mathbb Q} F(\xi)|
          &\le D D_0\ln(2n^2 B^2)+(n-1)(r+s)H
          \\ &\le (1-\delta+o(1))\ln p<\ln p.
 \end{aligned}
~~~

Here $D\le R^2$ and $D_0 R^C=o(n)$ for every fixed $C$. A zero reduction would make this nonzero integer norm divisible by $p$, a contradiction. This proves the simultaneous omission of all targets in (9).

One can also use a target of zero with **every coefficient odd**, allowing both signs and the same bound $B$. A solution with coefficients in $`\{-1,1\}`$ would follow from binary coverage by taking a subset sum equal to half the total. Hence absence of any odd solution again defines a subgraph of the original graph. To check the cliques, reverse a coordinate for each negative exponent and rescale the zero equation, preserving odd coefficients. Now $F(T)=\sum c_{ab}T^{ra+sb}$ reduces modulo two to

~~~math
                (1+T^r)^{n-1}(1+T^s)^{n-1},
~~~

since $n$ is a power of two. If $F(\xi)=0$, then $P_\theta(T^D)$ divides $F(T)$ over the integers. Over the algebraic closure in characteristic two this monic divisor with unit constant term has a root of order at least $G$. Indeed its nonempty set of nonzero roots is invariant under all $`G`$th roots of unity since $G$ is odd and divides $D$. For each prime power dividing $G$ one can choose the corresponding component of a multiplier so that the product retains at least that prime power in its order. This gives a root of order divisible by $G$. But every root of the displayed reduction has order at most $\max(r,s)<G$. Thus the same norm estimate rules out every such signed congruence as well.
