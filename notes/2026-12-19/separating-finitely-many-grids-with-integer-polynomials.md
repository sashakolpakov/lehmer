# Separating finitely many grids with integer polynomials

A union of grids can have very different denominators. We build integer polynomials that isolate the contributions of the separate parts of the union. Each polynomial has a positive Fourier mean on an entire interval of translates if the cosine pressure is positive on the indicated scale.

## Grid assumptions and the separation estimate

Take a sequence of nontorsion algebraic units $\alpha$ with $H=\ln M(\alpha)\to0$. For a set $Z$ of contracting conjugates write $h_z=-\ln|z|$, $\theta_z=\arg z$, $h(Z)=\sum_{z\in Z}h_z$ and $`d(y)=\mathop{\mathrm{dist}}(y,2\pi\mathbb Z)`$. At a positive integer denominator $m$ let

~~~math
        \beta_m(Z)=\max_{z\in Z} d(m\theta_z)+3m\max_c h_c,
~~~

where $h_c$ is the log mass in the cell of the nearest grid angle $2\pi c/m$. Use zero for the empty set. The parameters we use are small enough that there are no ties.

Suppose $Z$ is a union of $K$ sets with $\beta_{m_j}\le H^a$ on the $`j`$th set for some fixed integer $K\ge1$ and fixed $a>0$. The denominators can vary with the unit. We can close each set under conjugation by doubling the bound and decreasing the exponent. Denote the original mass by $h=h(Z)$.

Use the [exponential cosine pressure](the-critical-pressure-and-the-decay-of-a-character.md#one-set-for-all-choices-of-the-powers) on the character torus of $\mathbb Z[\alpha]$ with Haar probability. At $t>0$ let

~~~math
 \begin{aligned}
      B_W&=\exp\left(t\sum_{i=0}^{W-1}\Re\chi(\alpha^i)\right),
      & P_\alpha(t)&=\lim_{W\to\infty}W^{-1}\ln\mathbb E B_W,
      \\ f_W(x)&=\frac{\mathbb E[B_W\Re\chi(x)]}{\mathbb E B_W}.
 \end{aligned}
~~~

Fix $0<b<1$ and $0<\epsilon<1$. Suppose $P_\alpha(t)\ge bt$. We allow $t$ to depend on the unit.

**Separation estimate.** There are constants $`a_*,b'>0`$ depending only on $K,a,b,\epsilon$ with the following properties at all sufficiently late units. There are disjoint conjugation-invariant parts $Z_M$ indexed by a family $\mathcal M$ of nonempty masks $`M\subseteq\{1,\ldots,K\}`$, and denominators $m_j$ obtained by multiplying the original ones by bounded positive integers. Write $h_M=h(Z_M)$. Then

~~~math
     h_M\ge\epsilon H,\qquad
     \sum_{M\in\mathcal M} h_M\ge h-2^K\epsilon H,\qquad
     \beta_{m_j}(Z_M)\le H^{a_*}\quad(j\in M).                         \tag{1}
~~~

Use the largest denominator $m_M=\max_{j\in M}m_j$ on each part. Let $A_M,S_M,v_M(s)$ be its continuous grid coordinates as specified below.

There are integer polynomials $F_M$ with constant term one, formed from boundedly many factors $1-X^{u m_j}$ with bounded positive integers $u$. For every $n\ge1$ one common width $W=n+O(1)$ and one common shift $k_0\ge0$ give

~~~math
      f(\alpha^k F_M(\alpha))\ge b'\quad(0\le k\lt n,\ M\in\mathcal M),
            \qquad f(x)=f_W(\alpha^{k_0}x).                          \tag{2}
~~~

The additive width cost and shift are independent of $n$ at the given unit, grids and fixed parameters. Finally there are operators $R_M$ commuting with $S_M,A_M$ such that, setting

~~~math
     L_M=(A_M+H^2 I)^{-1}R_M,\qquad G_M=L_M A_M F_M(S_M),
~~~

we have uniformly in all residues $s$,

~~~math
 \boxed{\begin{aligned}
       \|L_M F_N(S_M)\| &\le H^2             &&(M\ne N),
       \\ \|G_M\| &\le 2, &
       \|(G_M-I)v_M(s)\|^2 &\le C_K\epsilon+o(1).
 \end{aligned}}                                                       \tag{3}
~~~

Here $C_K$ depends only on $K$. All operators preserve the real space of conjugation-compatible vectors.

## Choosing integer differences with positive means

First fix a bound $B$ on the number of factors. For any prescribed sequence of at most $B$ grid indices, we can choose the corresponding integers $1\le u\le U$ so that (2) holds for the resulting polynomial with a positive lower bound depending only on $b,B$. The same $U$ works for all these choices.

Indeed some width $w$ has $\ln\mathbb E B_w\ge wbt/2$. By convexity in $t$ a site $0\le i<w$ satisfies $f_w(\alpha^i)\ge b/2$. Start with $F=1$ and this mean. At any step assume $f_w(\alpha^i F(\alpha))\ge c>0$. For the next denominator $m$ take $D=\lceil2/c^2\rceil$ and enlarge the width to $w'=w+(D-1)m$. By [translation and monotonicity](the-critical-pressure-and-the-decay-of-a-character.md#obtaining-all-n-steps), each label $\alpha^{i+lm}F(\alpha)$ for $0\le l<D$ has mean at least $c$ at width $w'$. Translation uses that multiplication by $\alpha$ preserves Haar measure, and monotonicity under adding cosine couplings holds for every label.

Apply Cauchy–Schwarz to the sum of the $D$ characters of these labels under the tilted law. Character inversion preserves that law. Hence

~~~math
   D^2c^2\le D+2\sum_{0\le l\lt l'\lt D}
       f_{w'}\big(\alpha^{i+lm}F(\alpha)(1-\alpha^{(l'-l)m})\big).
~~~

Some pair has mean at least $c^2/2$. Replace $F$ by $F(X)(1-X^{(l'-l)m})$, $i$ by $i+lm$, and $w$ by $w'$. Iterating $c\mapsto c^2/2$ from $b/2$ for $B$ steps bounds the final mean below, and bounds all the $D$ above by a constant $U=U(b,B)$. For finitely many resulting polynomials with offsets $i_M$ and widths $w_M$, take $k_0=\max_M i_M$ and $W=n+k_0+\max_M w_M$. Translating each list by $k_0-i_M+k$ proves (2) simultaneously. For an empty family the assertion is vacuous.

## Coordinates and resonant arcs

For any nonempty conjugation-invariant part $Z_M$ on its largest denominator $m=m_M$, use the [continuous Gram coordinates](the-critical-pressure-from-a-moving-gaussian-covariance.md#coordinates-at-the-grid-spacing) in each occupied cell $c$ with angle $\rho_c=2\pi c/m$. Write

~~~math
  A_M=\bigoplus_c A_c,\qquad
  S_M=\bigoplus_c e^{\mathrm i\rho_c}e^{-A_c/m},\qquad
  v_M(s)=(m h_M)^{-1/2}\big(e^{\mathrm i s\rho_c}v_c\big)_c .
~~~

Thus $`A_c+A_c^*=v_c v_c^*`$, $`\|A_M\|\le\beta_m(Z_M)`$, $`\|S_M\|\le1`$, and $`\|v_M(s)\|^2=2`$. A fixed linear transform sends the evaluations of $\alpha^k$ on this part to $S_M^k v_M(0)=e^{-kA_M/m}v_M(k\bmod m)$.

The [spectral measure of the contraction](grid-transfer-for-the-continuous-covariance.md#statement) is a positive measure $\nu_M$ of mass two on the circle, independent of $s$, with moments $`v_M(s)^*S_M^k v_M(s)`$ for $k\ge0$. Its density relative to $dy/(2\pi)$ is $O(1/h_M)$ by the [uniform density bound (4)](grid-transfer-for-the-continuous-covariance.md#the-spectral-density-on-the-line).

For $`I(q,\eta)=\{y:d(qy)\le\eta\}`$, $q$ a positive integer and $0<\eta<1/16$, the [transfer theorem (1)](grid-transfer-for-the-continuous-covariance.md#statement) supplies a conjugation-invariant $Z'\subseteq Z_M$ with

~~~math
       h(Z')/h_M\ge \tfrac12\nu_M(I(q,\eta))-C\eta^{1/4},
                     \qquad \beta_q(Z')\le4\sqrt\eta.                \tag{4}
~~~

For any rational function $p$ analytic on a neighborhood of the closed unit disk,

~~~math
          \|p(S_M)v_M(s)\|^2
                \le\int |p(e^{\mathrm i y})|^2\,d\nu_M(y).           \tag{5}
~~~

The last assertion follows from the [polynomial comparison](grid-transfer-for-the-continuous-covariance.md#averages-of-powers-of-the-contraction) by absolute convergence of the Taylor series.

## Increasing the set of memberships

Partition the union by exact membership in the initial conjugation-invariant sets. During the construction a mask records assigned memberships. In particular a root may fit another grid without yet being assigned to it. At each stage there is at most one part for each mask. Maintain for a fixed stage exponent $0<\lambda\le1$ the bounds

~~~math
               \beta_{m_j}(Z_M)\le H^\lambda\qquad(j\in M).
~~~

Start with $\lambda=\min(a/2,1/2)$. Recompute the largest denominator and spectral measure of each part at the start of every stage.

Choose positive integers $r_1,\ldots,r_K,P$ at this stage by $r_1=1$ and successively taking the least integers satisfying

~~~math
        \lambda r_{i+1}>4K r_i+10\quad(1\le i\lt K),\qquad
        \lambda P>4K r_K+10 .
~~~

We will use at most $B=KP$ factors per polynomial. With $U=U(b,B)$ from the positive mean argument set

~~~math
          D=\mathop{\mathrm{lcm}}(1,\ldots,U),\qquad
          \eta=H^{\lambda/(100KP)}.
~~~

Test every part of mass $h_M\ge\epsilon H$ and every $j\notin M$ for the inequality

~~~math
                  \nu_M(I(Dm_j,D\eta))\le\epsilon.                    \tag{6}
~~~

The larger arc system here contains $I(u m_j,\eta)$ for **all** $1\le u\le U$ by divisibility. If all tests hold, finish the construction and retain just the parts of mass at least $\epsilon H$.

Otherwise apply (4) at a failed test. It gives a subset $Z'$ of mass at least $\epsilon h_M/4\ge\epsilon^2 H/4$ with $\beta_{D m_j}(Z')\le4\sqrt{D\eta}$. Replace $m_j$ globally by $D m_j$ and move $Z'$ from $M$ into $`M\cup\{j\}`$, merging with the existing part there if necessary. Continue with exponent

~~~math
                        \lambda'=\lambda/(500KP).
~~~

Indeed old members of grid $j$ have their parameter increased by at most a factor $D$. Each old center is also a new center and the old angular offsets are smaller than half the new spacing for small $H$. The grid parameter of a union at one denominator is at most the sum of its parameters. Thus for grid $j$ the merged bound is at most $D H^\lambda+4\sqrt{D\eta}\le H^{\lambda'}$ eventually. All other required bounds are at most $2H^\lambda\le H^{\lambda'}$.

Every move increases $\sum_M |M|h_M$ by at least $\epsilon^2 H/4$, and the sum is at most $KH$. There are at most $4K/\epsilon^2$ moves before stopping. All stage constants, including $P,U,D$, can therefore be fixed in advance for this finite number of stages. All smallness requirements on $H$ hold simultaneously at sufficiently late units. We discard fewer than $2^K$ parts of mass below $\epsilon H$ at the end. Taking $`a_*`$ to be the smallest stage exponent proves (1). The positive mean argument can likewise use the smallest of its finitely many lower bounds as $b'$.

## Filters and the estimates between different parts

Use the constants of the last stage. For $M\in\mathcal M$ put

~~~math
      p_{Mj}=
         \begin{cases}
             r_{|M|} & j\in M,
             \\ P       & j\notin M ,
         \end{cases}
        \qquad
      F_M(X)=\prod_{j=1}^K\prod_{l=1}^{p_{Mj}}
                       (1-X^{u_{Mjl}m_j}).
~~~

Choose $1\le u_{Mjl}\le U$ by the positive mean construction, giving (2). Use the regularization sizes

~~~math
        q=\lambda/(10KP),\qquad
        \tau_{Mj}=
        \begin{cases}
             H^4 & j\in M,
             \\ H^q & j\notin M ,
        \end{cases}
        \qquad
        R_M=\prod_{j=1}^K\prod_{l=1}^{p_{Mj}}
                 \big(I-(1-\tau_{Mj})S_M^{u_{Mjl}m_j}\big)^{-1}.
~~~

All inverses here exist by contractivity, and $A_M$ commutes with $S_M$. Accretivity gives $`\|(A_M+H^2 I)^{-1}\|\le H^{-2}`$. The geometric series for each inverse in $R_M$ therefore gives

~~~math
                   \|L_M\|\le H^{-2-4K r_{|M|}-q KP}.               \tag{7}
~~~

For every $j\in M$ and $1\le u\le U$,

~~~math
                   \|I-S_M^{u m_j}\|\le3uH^\lambda.                 \tag{8}
~~~

Indeed choose a root $z$ in any occupied cell $c$ of the largest denominator $m_M$. Then

~~~math
        d(m_j\rho_c)\le d(m_j\theta_z)
                    +(m_j/m_M)d(m_M\theta_z)\le2H^\lambda .
~~~

The factor $e^{-u(m_j/m_M)A_c}$ differs from the identity by at most $`u(m_j/m_M)\|A_c\|\le uH^\lambda`$, by integrating the contractive semigroup. This proves (8) in every cell. The choice of largest denominator is essential in this estimate.

For $M\ne N$, if $j\in M\setminus N$ then $F_N(S_M)$ has $P$ factors bounded by (8). If $M\subsetneq N$, take any $j\in M$. Then $F_N(S_M)$ has $r_{|N|}$ such factors. In both cases their number $p$ satisfies $\lambda p>4K r_{|M|}+10$. The other factors have norm at most two. Thus (7) and $qKP\le1/10$ yield

~~~math
               \|L_M F_N(S_M)\|
                    \le 2^{KP}(3U)^p H^{\lambda p-2-4K r_{|M|}-qKP}
                    \le H^2
~~~

eventually. The increasing multiplicities on assigned grids handle strict inclusion without multiplying any step label by a large scalar.

## Estimates on the chosen part

Write $R_M F_M(S_M)=p_M(S_M)$, with $p_M$ the rational function given by the product of the corresponding ratios. For a contraction $V$ and $0<r<1$,

~~~math
   (I-rV)^*(I-rV)-r(I-V)^*(I-V)
                      =(1-r)(I-r V^*V)\succeq0 .
~~~

Each ratio has operator norm at most $(1-\tau_{Mj})^{-1/2}$, so $`\|p_M(S_M)\|\le1+o(1)`$. The same bound holds pointwise on the unit circle. Also $B_M=A_M(A_M+H^2 I)^{-1}$ is contractive by accretivity. This proves $`\|G_M\|\le2`$ eventually.

Remove the following two exceptional sets from the circle.

~~~math
      \bigcup_{j\notin M} I(Dm_j,D\eta)
                  \quad\text{and}\quad
      \bigcup_{j\in M} I(Dm_j,D H^3).
~~~

Their combined $\nu_M$-mass is at most $K\epsilon+o(1)$. For the first union use (6). For the second use the density bound and the normalized length $DH^3/\pi$ of each set, since $h_M\ge\epsilon H$. These bounds cover every chosen multiple simultaneously. In particular the coefficient of $\epsilon$ is independent of the number of factors.

Off these sets each scalar ratio $(1-e^{\mathrm i y'})/(1-(1-\tau)e^{\mathrm i y'})$, with $y'=u_{Mjl}m_j y$, differs from one by $O(\tau/d(y'))$ by the same squared modulus inequality. This is $O(H^q/\eta)$ for $j\notin M$ and $O(H)$ for $j\in M$. Hence $p_M(e^{\mathrm i y})=1+o(1)$ uniformly there. Applying (5) to $p_M-1$ gives

~~~math
              \|(p_M(S_M)-I)v_M(s)\|^2\le9K\epsilon+o(1).
~~~

Finally let $\sigma=H^2$ and $T_c=(A_c+\sigma I)^{-1}$. Since $`A_c+A_c^*=v_c v_c^*`$,

~~~math
          2\sigma T_c^*T_c+T_c^*v_c v_c^*T_c=T_c+T_c^* .
~~~

Testing on $v_c$ gives $`2\sigma\|T_c v_c\|^2\le1`$ by $2\Re z-|z|^2\le1$. There are at most $m_M$ occupied cells, so

~~~math
     \|(I-B_M)v_M(s)\|^2
       =\frac{\sigma^2}{m_M h_M}\sum_c\|T_c v_c\|^2
       \le\frac{\sigma}{2h_M}=o(1).
~~~

Use $G_M=B_M p_M(S_M)$ and contractivity of $B_M$ to finish (3).
