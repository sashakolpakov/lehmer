# The largest atom at a short width for growing digit alphabets

## How many positions suffice

Let $\alpha$ be a nontorsion algebraic unit of degree $d$, with minimal polynomial $P$ and $H=\ln M(P)\to0$. Set

~~~math
    Z=(9/(4H))^{1/3},\qquad L=\ln Z,\qquad J=\max\{\ln d,ZL\}.
~~~

Take an integer alphabet size $m\to\infty$ with $a=\ln m\le L/2$. Define

~~~math
        R=d\max\left\{1,\sqrt{\frac{Z^3L(L-a)}{Ja}}\right\}.
~~~

For independent uniform digits $`b_i\in\{0,\ldots,m-1\}`$ let $`A_v`$ be minus the log largest probability of any value of $`\sum_{i=0}^{v-1} b_i\alpha^i`$. Let $`S_v`$ be the log number of values.

**Theorem.** For each fixed $\eta>0$,

~~~math
     \boxed{\displaystyle
      v\ge (6+\eta)R\quad\Longrightarrow\quad
                   S_v\ge A_v\ge(1-o(1))Ra .}                         \tag{1}
~~~

For every shorter width $u\ge1$ we also have $`A_u\ge (1-o(1))Ra/\lceil(6+\eta)R/u\rceil`$. Indeed a most probable value in each independent block gives one value of the whole word, and adding independent positions cannot increase the largest atom. Thus a positive fraction of the input entropy survives all the way to this width. There is no condition on quotients of conjugates.

In particular, suppose $H\sim(9/4)(\ln\ln d/\ln d)^3$ and $m=\lfloor\sqrt Z\rfloor$. Then $R\sim dZ$. For **any fixed** $c>6$, at $v=\lceil c d Z\rceil$ we have

~~~math
          \boxed{\displaystyle
          A_v\sim S_v\sim \tfrac12 d\ln d .}                          \tag{2}
~~~

Here $Z\sim\ln d/\ln\ln d$. For the matching upper bound, the [power basis volume and cube packing estimates (4)–(5)](../2026-12-23/joint-readings-and-fixed-powers-at-the-leading-rate.md#covolumes-and-circle-densities) give

~~~math
        S_v\le (v-1)H+\tfrac12 d\ln v+d\ln m+O(d\ln(2v/d)).
~~~

In fact the unit cubes around integral remainder vectors fit in $m$ times the binary zonotope up to translation, because the first $d$ columns form the identity. Cauchy–Binet bounds its volume by the Euclidean row volume times $\binom vd^{1/2}$. The last two terms are $o(d\ln d)$ in (2).

## The cost of a single fiber

At width $w$ let $`\Lambda_w`$ be the coefficient lattice of integer polynomials vanishing at $\alpha$ in $w$ positions. Write

~~~math
          B_w=\min_{M\subseteq\Lambda_w}
             \{\ln\det M+a(w-\mathop{\mathrm{rank}}M)\}.
~~~

Here $M$ ranges over sublattices and the determinant is Euclidean covolume in the span. We use

~~~math
                         A_w\ge B_w-O(w).                             \tag{3}
~~~

To see this, take a greatest-rank minimizer $M$ of rank $r$, which is primitive in $`\Lambda_w`$, and project $`\Lambda_w`$ orthogonally off its span to $\Gamma$. Call a lattice weakly stable when every sublattice has determinant at least one. Then $\Gamma/m$ and $`mM^*`$ are weakly stable. For the first assertion lift a sublattice and compare the cost to that of $M$. The comparison is strict for positive projected rank by the tie rule. For the second compare $M$ to the kernel of any rank-$`j`$ orthogonal quotient. Its quotient determinant is at most $m^j$ and dualizing gives the assertion.

Write $`\rho_s(B)=\sum_{b\in B}\exp(-\pi\|b\|^2/s^2)`$. A fiber lies in a translate of $`\Lambda_w`$ and each digit vector there has Gaussian weight at scale $m$ at least $e^{-\pi w}$. Translated Gaussian sums are at most centered ones by Poisson summation. Sum first in each coset of $M$, then on the projection. By Poisson summation on $M$ the size of the fiber is at most

~~~math
       e^{\pi w}\rho_m(\Gamma)\rho_m(M)
        =e^{\pi w}\rho_1(\Gamma/m)\,\rho_1(mM^*)\,m^r/\det M .
~~~

Both unit-scale sums are $\exp(O(w))$ by [Letwin, Reis and Rothvoss, Corollary 4.4, equation (4.6)](https://arxiv.org/pdf/2610.29238#page=19). Division by $m^w$ proves (3).

## A polynomial at almost the same width

We can suppose $R>d$, since the first $d$ positions are independent over the rationals. Take $v=\lceil(6+\eta)R\rceil$. We can also suppose $`B_v<Ra`$, since $v=o(Ra)$. The costs $`B_w`$ are nondecreasing. Intersecting with the last coordinate hyperplane either removes an unused coordinate or removes a rank-one quotient of length at least one, by integrality of the last coordinate. Thus for $w\le v$ the codimension of a minimizer is at most $R$ since integer lattices have covolume at least one.

For $w\ge\lceil5R\rceil$ the greatest-rank minimizers have positive rank. Their spans are nested under both inclusion and shift. Otherwise projection off the next span would contract a nonzero orthogonal quotient of the earlier minimizer of determinant at most $m^j$ to a rank-$`j`$ projected sublattice of determinant strictly greater than $m^j$. A nonzero polynomial space together with its shift gains at least one dimension. Thus the codimensions are nonincreasing, and two consecutive ones agree at some $w,w+1$ between $\lceil5R\rceil$ and $v$.

At equality the earlier span is spanned by consecutive shifts of one polynomial. Indeed, for a space $U$ of dimension $k$ with $\dim(U+TU)=k+1$, the subspace of $f\in U$ with $Tf\in U$ has dimension $k-1$. It and its shift span $U$ when $k>1$, giving the assertion by induction. Take a primitive integer generator $G$ of the shifts. The lattice is saturated in $\mathbb Z^w$, so Gauss's lemma identifies it with the integer span of the shifts. We obtain

~~~math
    P\mid G,\qquad D=\deg G\le w-k\le R,\qquad k\ge4R,\qquad
    B_v\ge k H_G+E_G(k)+aD,                                          \tag{4}
~~~

where $`H_G=\ln M(G)`$ and $`E_G(k)`$ is log volume of the first $k$ coefficient shifts of $G$ less $`kH_G`$. We allow nonmonic $G$ and a common initial power of $T$.

## Balancing the two costs

First assume the positive exponents in $P$ have gcd one. Use the [circle pairing, potential inequality and prime tests](linear-growth-through-a-shorter-width-from-the-powered-lists.md#tests-of-bounded-energy-even-when-the-degree-drops) with $`V(x)=-\ln|2\sin\pi x|`$, $`\mathcal B(f,g)=\int(V*f)g`$, and $`\|f\|^2=\mathcal B(f,f)`$. The folded measure $`\mu_F`$ has one Poisson probability per root of $F$ at its angle and radius $`\min(|z|,|z|^{-1})`$, using uniform measure at zero and a point mass at radius one.

For $G$ take the density $z$ of mass $D$ at width $k$. The [circle estimate (3)–(4) for complex coefficients](../2026-12-18/the-gram-increments-of-every-factor-from-one-short-block.md#a-circle-potential) applies since $k\ge4D$. For some $\delta\ge0$,

~~~math
         V*(\mu_G-z)\ge-\delta,\qquad
         k\delta+\tfrac12\|z\|^2\le E_G(k)+D/2.                      \tag{5}
~~~

Scaling out the leading coefficient leaves the excess unchanged. For coprime $G,F$ the folded resultant bound is

~~~math
  \mathcal B(\mu_G,\mu_F)
    \le (\deg F)H_G+D H_F-\ln|\mathop{\mathrm{Res}}(G,F)|.
~~~

Indeed each root pair contributes at most minus the log distance plus the two positive parts of the log radii. The powers of the leading coefficients in the resultant give exactly the corresponding terms of the full log measures.

Take the density $\nu$ for $P$ at width $\lceil d Z^8\rceil$. The Vandermonde bound and (5) give $`\|\nu\|^2\le(1+o(1))dJ`$ and potential error $`\delta_P=O(J/Z^8)=o(H)`$, since $R>d$ gives $J\le Z^3L^2$. Set

~~~math
        Y=\frac{4d Z^3L}{3R},\qquad
        u_p=\frac{3R}{2d Z^2}(1-p/Y)
                   \qquad(Y/L\lt p\le Y,\ p\text{ prime}).
~~~

For each such prime the cited prime test uses an integer polynomial $`B_p`$ with $`h_p`$ distinct irreducible factors of degree $d$, log measure $`p h_p H`$ and $`|\mathop{\mathrm{Res}}(P,B_p)|\ge p^{d h_p}`$. Different primes have disjoint lists. Omit primes for which $G$ meets $`B_p`$. This removes at most $D/d\le R/d\le Z\sqrt L$ primes, while $Y\gg Z^2\sqrt L$.

For the retained primes write $`\rho_p`$ for the test density of mass $d$. The construction there gives potential error $`p\delta_P`$ relative to $`\mu_{B_p}/h_p`$ and

~~~math
  \|\rho_p\|^2\le\frac p{p-1}\|\nu\|^2+2dp(H+\delta_P)
                      \le(1+o(1))dJ.
~~~

Here $YH=3d L/R\le3L$. The first inequality uses the sum over rotations in the degree preserving case and the average of the nonidentity rotations in the degree dropping case. Pairing the potential inequalities with the opposite positive measures, then applying the resultant bound, gives for distinct primes

~~~math
 \begin{aligned}
  \mathcal B(\rho_p,\rho_q)&\le d(p+q)(H+\delta_P),
  \\ \mathcal B(z,\rho_p)&\le d(H_G+\delta)+Dp(H+\delta_P)-d\ln p.
 \end{aligned}                                                        \tag{6}
~~~

The last term uses $P\mid G$ and integrality of the other nonzero resultant.

Throughout the interval $\ln p\ge (2-o(1))L$. The prime number theorem for the linearly decreasing weights gives

~~~math
 \begin{aligned}
   \sum u_p\ln p&\sim ZL,&
   \sum u_p&\le(1+o(1))Z/2,
   \\ H\sum p u_p&\le(1+o(1))d Z L/(2R),&
   \sum u_p^2&\le(1+o(1))R/(2dZ).
 \end{aligned}
~~~

In the first sum the discarded primes cost $O((R/d)^2 L/Z^2)=O(L^2)=o(ZL)$. For the other three sums use the log-weighted estimates, dividing by the lower bound on $\ln p$. The integrals of $1-t,t(1-t),(1-t)^2$ over the unit interval are $1/2,1/6,1/3$ respectively.

Set $`T=\sum u_p\rho_p`$. The choice of $R$ gives the identity in the following bound.

~~~math
  \|T\|^2\le (1+o(1))
     \left(\frac{RJ}{2Z}+\frac{d^2Z^2 L}{2R}\right)
          =(1+o(1))\frac{d^2Z^2L^2}{2Ra}.
~~~

Use $`\|z+\lambda T\|^2\ge0`$ with $\lambda=2Ra/(dZL)$. Equations (4)–(5) give $`H_G+\delta=O(a)`$, so (6) implies

~~~math
  \tfrac12\|z\|^2\ge-\lambda\mathcal B(z,T)-\tfrac12\lambda^2\|T\|^2
     \ge Ra-aD-\frac{Ra}{L}(H_G+\delta)-o(Ra).                       \tag{7}
~~~

The degree cost $aD$ in (4) cancels the degree loss **exactly at leading order**. The remaining loss is paid by $`k(H_G+\delta)`$ since $k\ge4R$ and $a\le L/2$. Thus $`B_v\ge(1-o(1))Ra`$ by (4)–(5), as $D=O(R)=o(Ra)$. This proves (1) by (3).

For $`P(T)=P_0(T^b)`$ with $b$ maximal, the $b$ residue classes are independent readings at $\alpha^b$ over a relative power basis. The measure is unchanged. Keep the same upper parameter $J$ for $`P_0`$ of degree $d/b$, since the proof used only $`J\ge\max\{\ln(d/b),ZL\}`$ and the bound following from $R>d$. Its length parameter is $R/b$. As $H\to0$, $d/b\to\infty$ by finiteness in bounded degree and bounded measure. Thus rounding each class down still permits (1) with $\eta/2$. The largest probabilities multiply, proving (1) in general.

## At a prime multiplier

If $P(x)=0\bmod p$ and $`vH+d\ln(mv)<\ln p`$, both conclusions transfer exactly to the same digit sum at $x$ in the cyclic group of order $p$. A nonzero difference at $\alpha$ has nonzero integral norm at most $e^{vH}(mv)^d$. A collision at $x$ forces divisibility of that norm by $p$, which the size condition excludes. The reverse implication follows by reduction. This includes (2) at a [retained minimum with this leading rate](../2026-12-23/retained-ordinary-minima-at-arbitrarily-slow-rates.md#a-test-at-one-length-and-its-double), since there $d\ln d=o(\ln p)$.

The proof uses $a\to\infty$ to absorb the cost in (3). For binary digits the [earlier prefix estimate](linear-growth-through-a-shorter-width-from-the-powered-lists.md#the-length-bound) gives exponential growth through a constant times $d\ln d/\sqrt{\ln\ln d}$ at the leading rate. Linear growth of the binary log count at width $d\ln d$ and the uniform binary bound at the full prime bit length remain open.
