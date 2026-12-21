# Opposite convex hulls at the derivative test

## Common residues of two signed sums

The [scalar observation test](a-logarithmic-number-of-extra-derivatives-from-scalar-observations.md) compares the number of surviving trajectories at two times. We replace both counts by signed sums of the powers themselves. The change in the number of derivatives is bounded by an absolute constant.

Use the same finite list at $k$. Thus $B=2^k$, $1\le m\le k$, $p$ is a prime of bit length $k^4$ and $x$ has order at least $k^3$ modulo $p$. Require distinct readings on $1,x,\ldots,x^{m-1}$ with digits from zero through $4B^2-1$. Require also a monic relation $Q(x)=0$ modulo $p$ of degree $m$ with integral coefficients of magnitude below $2B$ and constant coefficient $\pm1$. Write $a=(m,p,x)$ for an input.

Put $t=mk$ and take the following intervals of integer exponents,

~~~math
 I_0=[0,m),\qquad I_+=[0,m+t),\qquad I_-=[-t,m),\qquad
 I_* = I_+\cup I_- .
~~~

For any such interval define the set of residues

~~~math
 S_I(L)=\left\{\sum_{j\in I}c_jx^j\bmod p:
                 c_j\in\mathbb Z,\quad \sum_{j\in I}|c_j|\le L\right\}.
~~~

Use $L=B^2$ unless specified. Abbreviate these four sets by $`S_0,S_+,S_-,S_*`$. Count distinct residues, regardless of how many words give a residue. Define

~~~math
     G_a=\left(\frac{|S_+|}{|S_0|}\right)^{1/m},\qquad
     R_a=\left(\frac{|S_+\cap S_-|}{|S_0|}\right)^{1/m},\qquad
     G_k^{\min}=\min_a G_a .
~~~

**Theorem.** For the scalar coefficients $b_k,d_k$ and all sufficiently large $k$,

~~~math
 \boxed{\displaystyle
       b_k\asymp\frac1{G_k^{\min}},\qquad
       \frac{d_k}{b_k^2}\asymp
          \max_a R_a\left(\frac{G_k^{\min}}{G_a}\right)^2 .}          \tag{1}
~~~

The constants are absolute. The weight in (1) allows the two maxima defining $b_k,d_k$ to occur at different inputs. No height restriction enters the test.

For example, it would suffice for a positive gap to bound $R_a$ by a constant at **one** minimizer of $G_a$ for each of arbitrarily large $k$. Indeed let $h_k$ be the minimum positive log Mahler measure of an algebraic unit through degree $k$. We prove the following stronger pointwise statement for any fixed $C\ge1$. If $h_k\to0$, then eventually

~~~math
    G_a\le C G_k^{\min}
       \quad\Longrightarrow\quad
    R_a\ge\exp\big(c h_k^{-1/3}\ln(1/h_k)\big)                       \tag{2}
~~~

for an absolute $c>0$. Thus the opposite sums have many common residues beyond the central interval. The upper bound at a minimizer remains open.

## Integer sums fill the convex hull to exponential accuracy

By the [irreducibility argument](a-logarithmic-number-of-extra-derivatives-from-scalar-observations.md#exact-scalar-observations), for large $k$ the relation $Q$ is unique and irreducible. Write $H=\ln M(Q)>0$, so $H\le\ln(2B\sqrt{m+1})$. Identify $\mathbb Z[X]/(Q)$ with $\mathbb Z^m$ in its power basis. The class of $X$ is a unit. Write $v_j$ for the coordinate vector of $X^j$ for every integer $j$ and put

~~~math
             P_I=\mathop{\mathrm{conv}}\{\pm v_j:j\in I\}.
~~~

In particular $P_0$ is the unit ball of the $\ell_1$ norm, of volume $V_0=2^m/m!$. Write $V$ for ordinary volume in these coordinates. For $L=B^2$ or $2B^2$ and some absolute $c_0>0$, uniformly over the entire list,

~~~math
 \begin{aligned}
      |S_I(L)|&=(1+O(e^{-c_0 k}))L^m V(P_I),
      \\ |S_+(L)\cap S_-(L)|&=(1+O(e^{-c_0 k}))L^m V(P_+\cap P_-).
 \end{aligned}                                                       \tag{3}
~~~

First, all equalities between these readings hold exactly in the order. Multiply a difference by $X^t$ to obtain a polynomial $g$ of degree below $2t+m$ and coefficient sum in absolute value at most $4B^2$. If $g$ does not vanish at a root of $Q$, its nonzero absolute norm is bounded by

~~~math
                  (4B^2)^m e^{(2t+m)H}\lt p .
~~~

The logarithm is $O(k^3)$, whereas $\ln p\asymp k^4$. A zero reading would make this norm divisible by $p$ by the resultant, proving the assertion.

In the order, each set is contained in $L P_I\cap\mathbb Z^m$ and contains

~~~math
                (L-D)P_I\cap\mathbb Z^m,\qquad D=t\|Q\|_1=O(k^3 B).
~~~

Indeed take a real representation with coefficient norm at most $L-D$ and subtract an integral representation of the same vector on $I_0$. The difference on $I$ is a real combination of at most $|I|-m\le2t$ consecutive shifts of $Q$. These shifts are independent and span the real kernel since $I$ contains the power basis. Round their coefficients to integers and add the integral representation back. The change from the original real word costs at most $D$ in coefficient norm.

Both inclusions also apply to the intersection, since each side may use its own representation. For any body $P$ in (3) the cube $[-1/2,1/2]^m$ lies in $(m/2)P$. Tiling by these cubes bounds the counts between $(L-D-m/2)^m V(P)$ and $(L+m/2)^m V(P)$. Since $m(D+m)/L$ is exponentially small, (3) follows.

A direct consequence is the uniform comparison

~~~math
          \frac{R_a}{G_a^2}\asymp
                       \left(\frac{|S_0|}{|S_*|}\right)^{1/m}.         \tag{4}
~~~

Indeed $|S_-|=|S_+|$ by multiplication by $x^t$. A pair from $S_+\times S_-$ has sum in $`S_*(2L)`$. In a fixed fiber, the difference of first entries from a chosen representative lies in $S_+(2L)\cap S_-(2L)$ and determines the pair. Conversely choose a decomposition into the two sets for each element of $`S_*`$. Adding any element of $S_+\cap S_-$ to the first entry and subtracting it from the second gives distinct pairs in $S_+(2L)\times S_-(2L)$. By (3) doubling the budget costs a factor $(1+O(e^{-c_0 k}))2^m$ in each count. This proves (4).

## Counting the polar body without a logarithmic error

For $i=1,2$ put $J_i=[0,m+it)$ and $K_i=P_{J_i}^{\circ}$, using the polar with respect to the usual scalar product. Multiplication by $X^t$ is unimodular and carries $`P_*`$ to $P_{J_2}$. Put

~~~math
        G_{a,i}=\left(\frac{|S_{J_i}|}{|S_0|}\right)^{1/m},
        \qquad w_{a,i}=B^{-1}\left\lceil |Y_{it}|^{1/m}\right\rceil .
~~~

Here $G_{a,1}=G_a$, $`|S_{J_2}|=|S_*|`$ and $Y_{it}$ is the [scalar trajectory set](a-logarithmic-number-of-extra-derivatives-from-scalar-observations.md#exact-scalar-observations). In particular $b_k=\max_a w_{a,1}$ and $d_k=\max_a w_{a,2}$. For a vector $z$ of $m$ initial values, the sequence $\langle z,v_j\rangle$ satisfies the recurrence $Q$ and has these initial values. Thus

~~~math
                 |Y_{it}|=|\mathbb Z^m\cap B\mathop{\mathrm{int}} K_i|.
~~~

Fix $H_0=\ln(4/3)$, so $2H_0<\ln2$. We claim that uniformly for $H\le H_0$,

~~~math
           |Y_{it}|=(1+O(e^{-c_1 k}))B^m V(K_i)                       \tag{5}
~~~

for an absolute $c_1>0$. Put $\eta=(\ln2-2H_0)/3$. Use the [ball lower bound (4)](a-logarithmic-number-of-extra-derivatives-from-scalar-observations.md#the-cost-of-the-finite-window-is-logarithmic-per-position) at time $2t+m$ and radius $B e^{-\eta k}$ in the real coordinate constraints. That argument uses only the recurrence lattice and works for any positive real radius. The log count divided by $m$ is at least

~~~math
                 k(\ln2-\eta-2H_0)-O(\ln k)>0 .
~~~

Choose a nonzero such integer list. Its $m$ consecutive windows of length $m$ starting at positions $0,\ldots,m-1$ are linearly independent. Indeed these vectors are consecutive iterates of the integral companion transition, and a rational dependence would annihilate a nonzero vector by a polynomial of degree below the irreducible characteristic polynomial $Q$. All the windows lie in $B e^{-\eta k}K_i$, even when $i=2$.

Their centered fundamental parallelepiped lies in $B\epsilon K_i$ for $\epsilon=m e^{-\eta k}$. For each coset of the lattice they generate in $\mathbb Z^m$, tile space by this parallelepiped centered at points in the coset. The cells centered in $`B\mathop{\mathrm{int}}K_i`$ cover $`(1-\epsilon)B\mathop{\mathrm{int}}K_i`$ and lie in $(1+\epsilon)BK_i$. The volume of a cell equals the number of cosets. Summing the resulting bounds proves (5). The ceiling in $w_{a,i}$ also has exponentially small relative cost by the same ball lower bound at radius $B$.

For an origin-symmetric convex body $P$ in dimension $m$, the [Blaschke–Santaló inequality and Kuperberg's lower bound, Theorem 1.1 and Corollary 1.6](https://arxiv.org/pdf/math/0610904) give

~~~math
       (\pi/4)^m 2^m V_0\le V(P)V(P^\circ)\le V(B_2^m)^2\le\pi^m V_0 ,
~~~

where $B_2^m$ is the Euclidean unit ball. For the last inequality the ratio $V(B_2^m)^2/(\pi^m V_0)$ equals $m!/(2^m\Gamma(1+m/2)^2)$. It starts at $1,2/\pi$ in dimensions zero and one and decreases on increasing $m$ by two. Combining (3) and (5) yields, uniformly when $H\le H_0$,

~~~math
                \pi/2-o(1)\le G_{a,i}w_{a,i}\le\pi+o(1).             \tag{6}
~~~

## Taking the extrema over the entire list

For large $k$, the maximum of each $w_{a,i}$ occurs only at $H\le H_0$. This follows from [the scalar bounds (5)–(6)](a-logarithmic-number-of-extra-derivatives-from-scalar-observations.md#the-cost-of-the-finite-window-is-logarithmic-per-position), since $h_k\le\ln\beta<H_0$ for the real root $\beta$ of $X^3-X-1$.

We check the same cutoff for minima of $G_{a,i}$. Let $f(it)$ be the log volume of the first $it$ shifts of $Q$. The matrix with rows $v_j^{\mathsf T}$ for $j\in J_i$ has column volume $e^{f(it)}$, by the [recurrence lattice calculation (3)](a-logarithmic-number-of-extra-derivatives-from-scalar-observations.md#the-cost-of-the-finite-window-is-logarithmic-per-position). By Cauchy–Binet some $m$ rows have absolute determinant at least

~~~math
            \frac{e^{f(it)}}{\sqrt{\binom{m+it}{m}}}
                      \ge\frac{e^{it H}}{(e(1+ik))^{m/2}} .
~~~

The symmetric convex hull of these rows has volume $V_0$ times their absolute determinant. Hence (3) gives $\ln G_{a,i}\ge ikH-O(\ln k)$, even for high $H$. At a maximizer of $w_{a,i}$, (6) gives $\ln G_{a,i}=ik h_k+O(\ln k)$. The strict margin $\ln\beta<H_0$ therefore excludes every input with $H>H_0$ from the minimum, even allowing any fixed multiplicative factor.

Taking extrema in (6) now gives $\max_a w_{a,i}\asymp 1/\min_a G_{a,i}$. By (4) this proves (1). At any input with $G_a\le C G_k^{\min}$ we also have $w_{a,1}\gg b_k/C$ and

~~~math
              H=h_k+O_C((\ln k)/k).
~~~

The [proof of the scalar loss (7)](a-logarithmic-number-of-extra-derivatives-from-scalar-observations.md#the-loss-that-survives-doubling-the-time) works at this very input. In that proof $F(t)=kh_k+O_C(\ln k)$ by the estimate on $w_{a,1}$, and $H/h_k\to1$ by the degree bound there. These are the only uses of maximality before increasing the second count. Keeping the second count at the same input gives

~~~math
      w_{a,2}/w_{a,1}^2\ge \exp\big(c' h_k^{-1/3}\ln(1/h_k)\big)
~~~

when $h_k\to0$. By (4) and (6) the left side is comparable with $R_a$, proving (2).

## The number of extra derivatives changes by a bounded amount

Replace $b_k,d_k$ by

~~~math
             \widetilde b_k=1/G_k^{\min},\qquad
             \widetilde d_k=\max_a R_a/G_a^2 ,
~~~

taking one for empty lists. Define $\widetilde A_{j,l},\widetilde B_j,\widetilde l_j$ by the same rule as the [scalar derivative test](a-logarithmic-number-of-extra-derivatives-from-scalar-observations.md#the-prime-cycle-and-the-change-of-coordinates), namely

~~~math
   \widetilde A_{j,l}=\sum_{k=2}^{j^2}\binom{k}{j+l}\widetilde b_k^2,
   \qquad \widetilde B_j=\sum_{k=2}^{j^2}\binom{k}{j}\widetilde d_k,
   \qquad \widetilde l_j=\min\{l\in\mathbb Z_{\ge0}:
                      \widetilde A_{j,l}\ge\widetilde B_j\}.
~~~

Then for all sufficiently large $j$ the minimum exists and

~~~math
                     \boxed{\widetilde l_j=l_j+O(1).}                \tag{7}
~~~

Indeed (1) compares the two pairs of sums up to absolute factors. For $0\le l\le\sqrt j$ all but an exponentially small fraction of $A_{j,l}$ comes from $k\ge (2+\delta)j$ for some fixed $\delta>0$. To see this take $q=\exp(-2h_{\lfloor(2+\delta)j\rfloor})$. On the lower tail the coefficients $b_k^2$ are at most $j^{O(1)}q^k$ for $k\ge j+l$, and at $k=\lfloor(2+2\delta)j\rfloor$ the coefficient is at least $j^{-O(1)}q^k$, by monotonicity and the scalar estimates. The consecutive ratios $q(k+1)/(k+1-j-l)$ for $\binom{k}{j+l}q^k$ exceed one by a fixed margin up to that later index if $\delta$ is sufficiently small, since $q\ge\beta^{-2}>1/2$. This proves the assertion uniformly in $l$.

Consequently for any fixed positive integer $D$ and large $j$,

~~~math
               A_{j,l+D}\ge\tfrac12(1+\delta/2)^D A_{j,l}
                      \qquad(0\le l\le\sqrt j),
~~~

by the successive binomial ratios on this upper range. Choose $D$ to overcome the absolute comparison factors in both directions. Since $l_j=O(\ln j)$ by the scalar theorem, $\widetilde A_{j,l_j+D}\ge\widetilde B_j$. Thus $\widetilde l_j\le l_j+D<\sqrt j$ eventually. Applying the same estimate from $l=\widetilde l_j$ gives $l_j\le\widetilde l_j+D$. This proves (7) using only bounded factors throughout the change of coefficients.

If $h_k\to0$, in fact $|\widetilde l_j-l_j|\le1$ eventually. For any fixed $M>2$, repeat the lower tail argument with thresholds $Mj$ and $(M+1)j$. Now $q=\exp(-2h_{\lfloor Mj\rfloor})\to1$, so the consecutive ratios through the later index again exceed one by a fixed margin depending on $M$. On $k\ge Mj$ the gain from one derivative is at least $M-2$ for large $j$. Taking $M$ large enough pays for both comparison factors with $D=1$.
