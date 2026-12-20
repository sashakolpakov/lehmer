# Avoiding resonances on the remaining conjugates

We choose an integer polynomial that is small on all the retained grids. On the remaining contracting conjugates a bounded operator approximately inverts the polynomial on the initial projection vector. The leading squared error depends on how much of the remaining log mass a finite union of grids can capture. Its constant is independent of the number of grids and the number of polynomial factors.

## Statement

Let $\alpha$ be a sequence of nontorsion algebraic units with $H=\ln M(\alpha)\to0$. Write $h_z=-\ln|z|$, $\theta_z=\arg z$ in radians for contracting conjugates, and $h(U)=\sum_{z\in U}h_z$. Put $`d(y)=\mathop{\mathrm{dist}}(y,2\pi\mathbb Z)`$. Recall the [grid parameter](the-critical-pressure-from-a-moving-gaussian-covariance.md#the-grid-test)

~~~math
     \beta_q(U)=\max_{z\in U}d(q\theta_z)
             +3q\max_{l\bmod q}\sum_{z\in U:\,l(z)=l}h_z ,
~~~

where $l(z)$ is the nearest grid index at denominator $q$ and the empty set has parameter zero. We only use small parameters, so no ties occur.

Fix $0<\epsilon,b<1$, an integer $K\ge1$, and $a_\ast>0$. Take positive integer denominators $m_1,\ldots,m_K$ varying with the unit. Let $Z$ be a nonempty conjugation-invariant set of remaining contracting conjugates of mass $g=h(Z)\le H$. Assume that for each fixed $a>0$ the maximum of

~~~math
               h(U_1\cup\cdots\cup U_K)
~~~

over conjugation-invariant $U_j\subseteq Z$ with $\beta_{q_j}(U_j)\le H^a$ at arbitrary positive integer denominators $q_j$ is at most $\epsilon H+o(H)$. Overlaps are allowed. This follows in particular from the same hypothesis for every fixed number of grids.

Let $\Pi$ project in $\ell^2(\mathbb N_0)$ onto the real span $V$ of the real and imaginary parts of $`(z^i)_{i\ge0}`$ for $z\in Z$. Put $u_i=\Pi e_i$ and let $S$ be the adjoint on $V$ of the restricted left shift. Then $S$ is a contraction and $u_i=S^i u_0$. Use the [exponential cosine pressure and character means](separating-finitely-many-grids-with-integer-polynomials.md#grid-assumptions-and-the-separation-estimate) at $t>0$, possibly varying with the unit. Thus $P_\alpha(t)$ is the limiting normalized log integral of the exponential weight at coupling $t$, and $f_W(x)$ is the mean of $\Re\chi(x)$ under that weight at width $W$. Assume $P_\alpha(t)\ge bt$.

**Theorem.** For any fixed positive integer $P$, at every sufficiently late unit one can choose

~~~math
 \begin{aligned}
   F(X)&=\prod_{j=1}^K\prod_{p=1}^P(1-X^{m_j d_{jp}}),
       & 1\le d_{jp}&\le H^{-a_\ast/4},\qquad d_{jp}\in\mathbb Z,
   \\ R&=\prod_{j=1}^K\prod_{p=1}^P
                     (I-(1-\tau)S^{m_j d_{jp}})^{-1},
       & T&=R F(S)
 \end{aligned}
~~~

with a fixed $0<\tau<1$ depending only on $K,P,\epsilon,b$. Then

~~~math
     \boxed{\displaystyle
      \|R\|\le\tau^{-KP},\qquad \|T\|\le1+\epsilon,\qquad
      \|(T-I)u_0\|^2\le30\epsilon H+o(H).}                           \tag{1}
~~~

The last bound also holds on each $u_i$ by commutation and contractivity. The little-oh term can depend on all fixed parameters. For some $b'>0$ depending only on $K,P,b$, for every $n\ge1$ we have

~~~math
        f_W(\alpha^{k_0+i}F(\alpha))\ge b'\quad(0\le i\lt n),
                   \qquad W=n+O(1).                                 \tag{2}
~~~

The common shift $k_0$ and additive overhead are independent of $n$ at the fixed unit. They can be shared with the polynomials on the retained parts.

For the retained parts use the [grid operators and their bounds](separating-finitely-many-grids-with-integer-polynomials.md#filters-and-the-estimates-between-different-parts). Suppose each $S_M$ is a contraction with $S_M^{m_M}=e^{-A_M}$ for some $m_M$ among the $m_j$, where $A_M$ is accretive and $`\|A_M\|\le H^{a_\ast}`$. Fix $C_0$ such that $`\|L_M\|\le H^{-C_0}`$ on all retained parts. If $3a_\ast P/4>C_0+2$, then

~~~math
                  \boxed{\|L_M F(S_M)\|\le H^2\quad\text{for all }M.} \tag{3}
~~~

Indeed the $P$ factors using $m_M$ have norms at most $`d_{jp}\|A_M\|\le H^{3a_\ast/4}`$ by integrating the contractive semigroup. Every other factor has norm at most two. Here $P$ is chosen after fixing the retained operators and can be arbitrarily large.

## The spectral measure of the discrete projection

Use normalized circle measure $dy/(2\pi)$. Let $B$ be the finite Blaschke product with zeros $Z$ and positive constant term $\gamma=e^{-g}$. In Hardy coordinates the [projection formula](../2026-12-18/the-full-sparse-pressure-from-a-fourth-moment-of-the-contracting-modes.md#a-uniform-fourth-moment-for-weighted-projections) gives $u_0=1-\gamma B$. On complexification $S$ is multiplication by the coordinate followed by projection, and $V^\perp=B H^2$ is invariant under that multiplication. Thus for any rational function $p$ analytic on a neighborhood of the closed disk, $p(S)u_0=\Pi(p u_0)$ by monomials and absolute Taylor convergence. In particular

~~~math
 \begin{aligned}
       \|p(S)u_0\|^2&\le\int |p(e^{\mathrm i y})|^2\,d\nu(y),
       \\ d\nu(y)&=|1-\gamma B(e^{\mathrm i y})|^2\,\frac{dy}{2\pi}
         =\big((1-\gamma)^2+\gamma|1-B(e^{\mathrm i y})|^2\big)
                                                 \frac{dy}{2\pi}.
 \end{aligned}                                                       \tag{4}
~~~

This measure has mass $`\|u_0\|^2=1-\gamma^2\le2g`$ and moments $\int e^{\mathrm i k y}d\nu=u_0^\ast S^k u_0$ for $k\ge0$.

## Charging a union of exceptional arcs only once

For arbitrary positive integer denominators $q_1,\ldots,q_K$, put

~~~math
       \eta=H^{a_\ast/8},\qquad
       E=\bigcup_{j=1}^K\{y:d(q_j y)\le\eta\}.
~~~

We claim

~~~math
                       \nu(E)\le 2\epsilon H+o(H).                  \tag{5}
~~~

Use the [transfer from boundary values to zeros](a-grid-piece-from-a-large-fourth-moment.md#returning-from-the-boundary-to-the-zeros) with one factorization for the whole union. Write $s=\sqrt\eta$. For each denominator separately consider the short arcs of radius $\eta/q_j$ and the concentric arcs of radius $s/q_j$. Discard a cell if its larger arc has log mass more than $s/q_j$. At most $q_jg/s$ cells are discarded for this denominator, costing $O(gs)$ in the integral of $|1-B|^2$ on the short arcs since $|1-B|\le2$.

Let $U_j$ consist of the roots in the retained larger arcs at denominator $q_j$. Then $\beta_{q_j}(U_j)\le4s\le H^{a_\ast/32}$ eventually. The sets respect conjugation, so $U=\bigcup_j U_j$ has mass at most $\epsilon H+o(H)$. Factor $B=B_1B_2$ according to $U$ and $Z\setminus U$, normalizing the constant terms to be positive. With circle integrals taken in normalized measure,

~~~math
        \int |1-B_1|^2=2(1-e^{-h(U)})\le2h(U),\qquad
        \int |1-B_2|^2\le2g .
~~~

For fixed $j$ let $I_j$ be the retained short arcs and $J_j$ their enlargements to radius $s/(2q_j)$. Every angle in $J_j$ has distance at least $s/(2q_j)$ from every root angle of $B_2$. For $G=|1-B_2|^2$ the product rule gives

~~~math
       \int_{J_j}|G'|\ll \sum_{z\in Z\setminus U}
            \int_{d(y-\theta_z)\ge s/(2q_j)}
                 \frac{h_z}{h_z^2+d(y-\theta_z)^2}\,\frac{dy}{2\pi}
                   \ll g q_j/s .
~~~

Indeed the angular derivative in absolute value of one factor is $\sinh h_z/(\cosh h_z-\cos(y-\theta_z))$. Bound $G$ on each short arc by its average on the corresponding enlarged arc plus its variation there. Summing gives

~~~math
            \int_{I_j}G
               \le\frac{2\eta}{s}\int_{J_j}G
                    +\frac{2\eta}{q_j}\int_{J_j}|G'|
               \ll gs .
~~~

Hence on $I=\bigcup_j I_j$ the squared norm of $1-B_2$ is $O(Kgs)$. The triangle inequality applied to $1-B=(1-B_1)+B_1(1-B_2)$ gives

~~~math
          \int_E |1-B|^2
              \le O(Kgs)+\left(\sqrt{2h(U)}+O(\sqrt{Kgs})\right)^2
              \le 2\epsilon H+o(H).
~~~

The discarded arcs and the distant roots only affect the little-oh term. Equation (4) gives (5) since $(1-\gamma)^2\le H^2$.

## Choosing the differences

Write $N=KP$, $D=\lfloor H^{-a_\ast/4}\rfloor$ and

~~~math
                 c_0=b/2,\qquad c_{i+1}=c_i^2/4\quad(0\le i\lt N).
~~~

We need many available differences at each step. As in the [positive mean argument](separating-finitely-many-grids-with-integer-polynomials.md#choosing-integer-differences-with-positive-means), some width $w$ has a site $k$ with $f_w(\alpha^k)\ge c_0$, by the limiting pressure and convexity. Suppose the current polynomial $F_i$ satisfies $f_w(\alpha^k F_i(\alpha))\ge c_i$, starting with $F_0=1$. For the next denominator $m_j$, extend the width to $w'=w+D m_j$. By translation and monotonicity all $D+1$ characters with labels $\alpha^{k+l m_j}F_i(\alpha)$ for $0\le l\le D$ have means at least $c_i$. Cauchy–Schwarz gives

~~~math
 (D+1)^2c_i^2\le D+1+2\sum_{0\le l\lt l'\le D}
       f_{w'}\left(\alpha^{k+l m_j} F_i(\alpha)
                             (1-\alpha^{(l'-l)m_j})\right).
~~~

Call $d\in[1,D]$ available if some pair of difference $d$ has mean at least $c_{i+1}$. If there are $A$ available differences, the right side is at most

~~~math
        D+1+(D+1)^2 c_{i+1}+2(D+1)A .
~~~

Thus at least $\rho D$ differences are available at every step for all sufficiently small $H$, with $\rho=c_N>0$. In fact $1/(D+1)\le c_i^2/4$ then gives $A\ge (D+1)c_i^2/4$.

Choose an integer $B_0\ge2$ sufficiently large depending only on $N,\epsilon,\rho$. Use (5) with

~~~math
          Q=\mathop{\mathrm{lcm}}(1,\ldots,B_0),\qquad q_j=Q m_j .
~~~

For $y\notin E$, $d(lm_jy)>\eta/Q$ for $1\le l\le B_0$ since $l$ divides $Q$. Therefore, uniformly off $E$,

~~~math
 \frac1D\#\{1\le u\le D:d(u m_j y)\le1/B_0\}
                      \ll \frac1{B_0}+\frac{Q}{D\eta}.               \tag{6}
~~~

To see this use the nonnegative trigonometric polynomial
$\left|B_0^{-1}\sum_{l=0}^{B_0-1}e^{\mathrm i l x}\right|^2$.
It is bounded below by $\cos^2(1)$ for $d(x)\le1/B_0$, has constant coefficient $1/B_0$ and nonnegative coefficients summing to one. At each nonzero frequency the geometric average over $u$ has magnitude at most $\pi Q/(D\eta)$.

Since $D\eta\to\infty$ and $\nu$ has mass at most $2H$, integrating (6) shows that the average over all $u$ of

~~~math
                  \nu\{y\notin E:d(u m_j y)\le1/B_0\}
~~~

is at most $\rho\epsilon H/N$, by taking $B_0$ large and then $H$ small. Among the available differences there is one with this mass at most $\epsilon H/N$. Choose it, multiply $F_i(X)$ by $1-X^{u m_j}$ and update $k$ to $k+l m_j$ using a witnessing pair, with width $w'$. Doing this $P$ times for each $j$ gives $F$ and a mean at least $b'=c_N$. Translating that site by all integers in $[0,n)$ gives (2). To combine with other polynomials having respective sites and widths, use the maximum site as $k_0$ and $W=n+k_0$ plus the maximum width. Each required translate then fits.

By construction the union $E'$ of $E$ with the arcs $d(d_{jp}m_j y)\le1/B_0$ for all chosen differences satisfies

~~~math
                       \nu(E')\le3\epsilon H+o(H).                   \tag{7}
~~~

## A fixed regularization

Set $\tau=\epsilon/(100NB_0)$, $r=1-\tau$ and
$p(X)=\prod_{j,p'}\frac{1-X^{m_jd_{jp'}}}{1-rX^{m_jd_{jp'}}}$. Thus $T=p(S)$. For every contraction $V_0$,

~~~math
      (I-r V_0)^*(I-r V_0)-r(I-V_0)^*(I-V_0)
                         =(1-r)(I-r V_0^*V_0)\succeq0 .
~~~

Each factor on operators or on the circle has norm at most $r^{-1/2}$. The product and all partial products have norm at most $r^{-N/2}\le1+\epsilon$. The bound on $R$ follows by geometric summation. Off $E'$, each scalar ratio differs from one by at most $\pi B_0\tau/(2\sqrt r)$ since $`|1-r e^{\mathrm i x}|\ge\sqrt r\,|1-e^{\mathrm i x}|`$. Telescoping the product gives $|p(e^{\mathrm i y})-1|\le\epsilon$ there. On $E'$ use the bound three. Equations (4) and (7) now give

~~~math
       \|(T-I)u_0\|^2\le 2H\epsilon^2+9(3\epsilon H+o(H)),
~~~

which proves (1). The inverse bound may be large, but it stays fixed as the unit varies.
