# The exact scale of the excess for every integral recurrence

Let $F$ be a monic integral polynomial of positive degree with unit constant term. Write $`H_F=\ln M(F)`$ for its log Mahler measure and $`S_F(L)`$ for the log number of binary remainders of length $L$ modulo $F$. Thus the input is $`\sum_{0\le i<L} b_i X^i`$, each $`b_i`$ zero or one. Allow arbitrary multiplicities, including cyclotomic factors. Write $`J_G(v)`$ for the log covolume of the first $v$ coefficient shifts of $G$ less $`vH_G`$, and $`d_G=\deg G`$.

## A comparison with absolute constants

For all sufficiently small $`H_F\ge0`$ and every integer $L\ge1$,

~~~math
 \boxed{\begin{aligned}
 E_F(L)&:= S_F(L)-L H_F
       \\ &\asymp\min\left\{L,\ \inf_{F\mid G}
                  \big[L(H_G-H_F)+d_G+J_G(L)\big]\right\}.
 \end{aligned} \tag{1}
~~~

Use monic integral multiples with unit constant term. If $`S_F(L)/L`$ is sufficiently small, one specific multiple achieves this comparison. It is the primitive gcd with positive leading coefficient of a greatest-rank minimizer of

~~~math
   B_u(L)=\min_{M\subseteq\Lambda_F(L)}
          \{\ln\det M+u(L-\mathop{\mathrm{rank}} M)\},\qquad u=\ln\sqrt2 ,
~~~

where $`\Lambda_F(L)`$ consists of integral multiples of $F$ in width $L$. We take Euclidean covolumes in the spans and $\det 0=1$. For this $G$ and $W\ge L$,

~~~math
 \boxed{\begin{aligned}
     B_u(L)-LH_F+L(H_G-H_F)+d_G+J_G(L)&\ll E_F(L),
     \\ J_G(W)&\ll E_F(L)\left(1+\frac{\ln(W/L)}{\ln(L/d_G)}\right).
 \end{aligned}}                                                       \tag{2}
~~~

In particular the [previous estimate with a logarithmic loss](the-lattice-cost-above-the-fitted-measure.md) can be used without that loss, even for an arbitrarily small excess at a fixed sufficiently small rate.

The easy inequality in (1) follows from $`S_F(L)\le S_G(L)`$ and the [recurrence zonotope bound](../2026-12-22/the-volume-of-a-recurrence-zonotope-from-the-shift-excess.md#a-uniform-bound-at-every-width). For $`d_G>L`$ use the digit count. We prove the other inequality.

## Earlier distinct remainders persist

For $`H_F\le1/400`$ the [rank inequality (1)](partitioning-binary-positions-for-an-arbitrary-recurrence.md#results) gives

~~~math
             E_F(L)\ge(\ln2-H_F)\min(L,d_F).
~~~

We also have, for every $1\le m\le L$,

~~~math
                   E_F(m)\le E_F(L)+d_F\ln64 .                       \tag{3}
~~~

When $`H_F=0`$ use monotonicity. Otherwise take the operator $T$ of multiplication by $X$ on the real factor space for the roots of $F$ strictly inside the circle, including multiplicities. The class $b$ of one is cyclic, the dimension $a$ is at most $`d_F`$ and $`|\det T|=e^{-H_F}`$. Let $Z$ be the set of infinite readings with inputs in $[-1,1]$ and $A$ the subset with sign inputs. By the [self-affine inclusion](../2026-12-19/a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md), $Z/32\subset A$. The convex body $Z$ has positive volume by cyclicity.

We adapt the [earlier support argument](../2026-12-19/an-additive-gain-over-the-full-measure-term-at-every-later-binary-width.md#preserving-the-earlier-support). For $z\in A$ fix a sign prefix of length $L-m$ in any expansion of $z$. Appending sign words of length $m$ gives $`\exp S_F(m)`$ distinct full remainders, since multiplication by $X$ is invertible modulo $F$ and changing bits to signs preserves equality in the torsion-free quotient. All their projections lie in $z+T^{L-m}(2Z)$. Count **once per full remainder**, even when projections coincide. Integrating this count over $z\in A$ gives

~~~math
        e^{S_F(m)}32^{-a}\mathop{\mathrm{vol}}Z
        \le e^{S_F(L)-(L-m)H_F} 2^a\mathop{\mathrm{vol}}Z .
~~~

This is (3). In particular $`E_F(m)\ll E_F(L)`$ for the whole earlier interval, using the rank bound or, when $`L<d_F`$, the digit count.

## The first nonzero minimizing lattice

Fix $\theta=10^{-14}$. Take $`b=S_F(L)/L\le\theta/200`$ and $`H_F\le\theta/400`$. Use the [lattice comparison and gcd argument](the-cost-of-all-substitutions-at-a-first-success.md#the-lattice-at-the-actual-successful-width), which works for the kernel of any integer remainder map. At every width $m$,

~~~math
                     B_\theta(m)\le B_u(m)\le48 S_F(m).
~~~

Let $l$ be the first width with a nonzero greatest-rank minimizer at $\theta$. It exists through $L$ by the displayed inequality. Since $F$ has positive degree, $l\ge2$. At $m=l-1$ we have

~~~math
           m\theta=B_\theta(m)\le48 S_F(m)\le48 bL .
~~~

Thus $3l\le L$ (use $l=m+1\le0.24L+1$ and $L\ge(\ln2)/b>11$), and by (3) and the rank bound,

~~~math
                   l\theta\ll m(\theta/48-H_F)\le E_F(m)\ll E_F(L).
                                                                        \tag{4}
~~~

The [early lattice bound (3)](../2026-12-19/one-early-relation-and-the-entire-determinant-increase-at-all-later-widths.md#how-early-a-polynomial-suffices) gives, for $v=\frac12\ln(1/(2\theta))$,

~~~math
                    B_v(L)\le S_F(L)+(2+4\theta)l\theta .             \tag{5}
~~~

Here are the details allowing this use over the integers.

* Both endpoints occur at $l$ by minimality, since one can shift backwards in the kernel. By nesting, the shifts activate every site from width $2l$ on. As in the cited argument, the projection estimate gives codimension at most $4l\theta$ at $2l$. Some width between $2l$ and $2l+4l\theta$ has unchanged codimension on the next shift. The minimizing lattice there is saturated in the full integer lattice, since the remainder kernel is saturated and taking the saturation decreases covolume. The consecutive shift argument now makes it all fitting multiples of a primitive polynomial, monic with unit constant term by Jensen and the small threshold.
* The triangular rounding and projected cube estimates there depend only on these shifts. Equality of sign readings is still equivalent to equality of binary readings, and the image $J$ of the relation lattice after projecting off the shifts is discrete, as the projection is rational. In the Gaussian argument for (7) there, $J$ can have rank smaller than the dimension of the projected cube. Use Poisson summation in its span, bounding the mass on a translate by the centered mass there. The multiplicity bound on a ball is unchanged, and the volume modulo $J$ is taken on a fundamental domain in its span times the full orthogonal complement. These are all uses of the ambient modular kernel in (5).

By $`u<v`$, (4) and (5) give $`B_u(L)\le LH_F+O(E_F(L))`$. Let $k$ be the codimension of the greatest-rank minimizer at $u$. Its gcd $G$ is monic with unit constant term and $F\mid G$, by the same gcd argument. Jensen on the orthogonalized rows gives

~~~math
        LH_G+(u-H_G)k\le B_u(L)\le48bL,\qquad H_G\le48b .
~~~

Indeed $`uk\le48bL<uL`$ and division by $L-k$ gives the second assertion. Thus $`d_G\le k\ll E_F(L)`$ and $`L(H_G-H_F)\ll E_F(L)`$. By the [final shift argument](the-lattice-cost-above-the-fitted-measure.md#returning-to-the-full-shift-lattice) some $0\le j\le k$ satisfies

~~~math
          J_G(L+j-d_G)\le B_u(L)-LH_G+u k\ll E_F(L).
~~~

Monotonicity and concavity give the same bound at $L$ since $k\le L/2$. The [width comparison (7)](the-cost-of-all-substitutions-at-a-first-success.md#the-optimizing-density) gives the second line of (2), using concavity up to a fixed multiple of $L$ if necessary. This proves (2). If $b>\theta/200$ but $`H_F\le\theta/400`$, then $`E_F(L)\gg L`$, completing (1).

## Abel averages and the individual width

There is a two-sided comparison for the entire generating function. Put $`D_F(m)=2S_F(m)-S_F(2m)`$ and $z=e^{-1/L}$. Under the hypotheses of (1),

~~~math
 \boxed{\displaystyle
     E_F(L)\asymp(1-z)\sum_{m\ge1} E_F(m) z^m
        \asymp \sum_{m\ge1}\min\{m/L,L/m\}\frac{D_F(m)}m .}          \tag{6}
~~~

Indeed (3) and rank give the upper bound on earlier terms, and splitting into blocks of length $L$ gives $`E_F(m)\ll (1+m/L) E_F(L)`$ at all later widths by subadditivity. The interval from $L$ to $2L$ gives the reverse Abel bound by the earlier-term comparison. Also $`E_F(m)/m\to0`$ for fixed $F$ by the zonotope bound or the Gram determinant of the remainder map. To see this directly, put multiplication by $X$ into real Jordan form. In each real direction for a root $\beta$, the sides of a box containing the remainders grow at most as $`O_F((1+m)^{d_F}\max(1,|\beta|)^m)`$. Packing a fixed fundamental cell per remainder gives $`S_F(m)\le mH_F+O_F(\ln(2m))`$.

Consequently $`E_F(m)=\sum_{j\ge0}2^{-j-1}D_F(2^j m)`$ by telescoping.

In fact the tail $m\ge L$ alone suffices in (6). Write $`f(x)=S_F(\lfloor x\rfloor)-xH_F`$ for $x\ge1$. Then

~~~math
 \begin{aligned}
   0&\le D_F(\lfloor x\rfloor)-(2f(x)-f(2x))\le\ln2,
   \\ L\int_L^\infty\frac{2f(x)-f(2x)}{x^2}\,dx
     &=2L\int_L^{2L}\frac{f(x)}{x^2}\,dx\asymp E_F(L).
 \end{aligned}
~~~

For the first line a single site is added at most once. For the second integrate up to a finite endpoint first, then use $f(x)=o(x)$. On the initial interval $f(x)$ differs from $`E_F(\lfloor x\rfloor)`$ by at most $`H_F`$, less than half the latter by rank. Thus the error in the integral is nonnegative and bounded by $`\ln2\ll E_F(L)`$. Since $`D_F(m)\ge0`$ and the integral weight on $[m,m+1)$ equals $L/(m(m+1))$, this proves the tail claim. The earlier terms cost $`O(E_F(L))`$ by $`D_F(m)\le2E_F(m)`$ and (3) with rank. This proves (6).

Thus the Abel mean of the excess and a weighted tail of actual joining losses both recover the minimum in (1). An additional multiple $G$ may still lower that minimum substantially. The comparison alone gives no uniform positive bound on $`H_F`$.
