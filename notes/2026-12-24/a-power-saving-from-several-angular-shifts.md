# A power saving from several angular shifts

## A box of shifts

Let $\alpha$ be a nontorsion algebraic unit with $H=\ln M(\alpha)\to0$. Put $L=\ln(1/H)$ and $U=L/\ln L$. Take a conjugation-invariant selection of contracting roots $z$ with masses $`h_z=-\ln|z|`$ and total mass $`h_{\rm in}`$ satisfying
$`\ln(H/h_{\rm in})=o(U)`$.

Suppose there are positive integer shifts $`m_i`$, positive integer lengths $`T_i`$ and positive errors $`\epsilon_i`$, for $`0\le i<r`$, with $r\le C(\ln L)^6$. Assume the following for fixed $C,c>0$.

* The integers $`p(\ell)=\sum_i m_i\ell_i`$ are distinct over $`0\le\ell_i<T_i`$. Their set $\mathcal B$ has $`e^{cL}\le |\mathcal B|\le e^{2L}`$.
* For every $i$ and every selected root,
  $`\mathop{\mathrm{dist}}(m_i\arg z,2\pi\mathbb Z)\le C\epsilon_i`$ and $`T_i\epsilon_i\le C\exp(-L^{3/5})`$.
* Index zero maximizes $`m_i/\epsilon_i`$. With $`m=m_0`$ assign roots to the nearest grid angle $2\pi b/m$. The total mass $`h_b`$ in each cell satisfies $`m h_b\le C\epsilon_0`$.

An auxiliary shift of length one is allowed. Fix $`0<\lambda<1`$ and any $`0<\delta<c\min(1/2,1-\lambda)`$. Then eventually, on every finite set of integer positions $I$,

~~~math
     \boxed{0\le\ln Z_I(\lambda H/2)\le\ln F_I(\lambda H)
                        \le |I| H^{1+\delta}.}                       \tag{1}
~~~

Here $`F_I(t)`$ is the Haar mean of $`\exp(t\sum_{j\in I}\Re\chi(\alpha^j))`$ over characters of $\mathbb Z[\alpha]$, and $`Z_I(w)`$ counts signed returns with letters $0,\pm1$ and weight $w$ per nonzero letter.

In the [one-grid argument](a-power-saving-from-any-positive-mass-on-an-angular-grid.md), the gain from a chosen term comes from the length of a progression. We obtain a gain from the **product** of the lengths. We compare Gaussian densities using separated centers and allow the covariance to increase by much more than the square of the separation.

## Controlling linear combinations of the shifts

We will discard a small part of the selected roots. Until the selection is final, let $`h_b`$ denote the current cell masses and $h$ their sum. For real $x\in\mathbb R^r$ write
$`p(x)=\sum_i m_i x_i`$. Put $`\delta_z(x)=\sum_i x_i\delta_{iz}`$ where $`\delta_{iz}`$ is the representative of $`m_i\arg z`$ in $(-\pi,\pi]$. Use the quadratic forms

~~~math
  g_z[x]=\delta_z(x)^2+p(x)^2 h_{b(z)}^2,\qquad
  G= h_{\rm in}^{-1}\sum_z h_z g_z,\qquad
  R=G+e^{-40L}I .
~~~

Delete any root and its conjugate if $`g_z\not\preceq L^5 R`$. At each step recompute the forms. The decrease of $G$ is at least the sum of the deleted contributions with their old masses, since other radial terms only decrease. Each deletion therefore decreases $\ln\det R$ by at least $L^5$ times the deleted fraction of the initial mass. Indeed $`-\ln\det(I-X)\ge\mathop{\mathrm{tr}}X`$ for $0\preceq X\prec I$, applied after conjugating the change by $R^{-1/2}$, and conjugate roots have equal forms. The total possible decrease is $O(rL)$ since the initial diagonal entries of $G$ are bounded by $`O(\epsilon_i^2)`$ and $R\succeq e^{-40L}I$. Thus $`h=(1-o(1))h_{\rm in}`$ and on the remaining roots

~~~math
                        g_z\preceq L^5 R .                            \tag{2}
~~~

For every nonzero difference $x=\ell-\ell'$ of box indices we have

~~~math
                   G[x]\ge e^{-10L},\qquad R[x]\le2G[x].            \tag{3}
~~~

In fact put $`q=|p(x)|\ge1`$ and $a=e^{-3L}$. If $q/m\ge a$, the radial part alone is at least
$`q^2\sum_b h_b^3/h_{\rm in}\ge a^2 h^3/h_{\rm in}`$ by convexity. Otherwise at most $O(q+ma)$ cells can contain a root with $`\mathop{\mathrm{dist}}(q\arg z,2\pi\mathbb Z)\le a`$, by counting the $m$ grid points within $a/q+\pi/m$ radians of the $q$ grid points. Their combined mass is $O(a)=o(h)$. On the other roots $`|\delta_z(x)|\ge a`$. Both estimates imply the first inequality since $h\ge e^{-(1+o(1))L}$. The second follows from $`\|x\|^2\le r e^{4L}`$.

## The operators and their adjoints

Use the [grid coordinates (3)](../2026-12-19/the-critical-pressure-from-a-moving-gaussian-covariance.md#coordinates-at-the-grid-spacing) for the final selection. In cell $b$ write
$`z=\exp(2\pi\mathrm i b/m)\exp(-(m h_z+\mathrm i w_z)/m)`$ with $`|w_z|\le C\epsilon_0`$. The operator $A$ is the direct sum of matrices $`A_b`$ similar to the diagonal matrices of $`m h_z+\mathrm i w_z`$. There are vectors $`v_b^{\rm cell}`$ with

~~~math
   A_b+A_b^*=v_b^{\rm cell}(v_b^{\rm cell})^*,\qquad
   \|v_b^{\rm cell}\|^2=2m h_b,\qquad \|A\|\ll\epsilon_0 .
~~~

Use the real space of conjugation-compatible vectors. Set $\mu=mh$, $`v_s=\mu^{-1/2}(e^{2\pi\mathrm i bs/m}v_b^{\rm cell})_b`$ for residues $s$ modulo $m$. Then $`\|v_s\|^2=2`$, $`A+A^*=\mu\mathbb E_s v_s v_s^*`$ for the uniform residue, and $e^{-tA}$ is contractive for $t\ge0$. An additive reading of $\alpha^j$ is $`e^{-(j/m)A}v_s`$ for $j\equiv s\bmod m$.

For shift $`m_i`$ the reading is multiplied by $e^{T^{(i)}}$, where on cell $b$

~~~math
       T^{(i)}_b=\mathrm i c_{ib} I-(m_i/m)A_b,
       \qquad c_{ib}=2\pi m_i b/m\pmod{2\pi},\quad |c_{ib}|\le\pi.
~~~

Indeed $`|c_{ib}|\ll\epsilon_i`$ since $`(m_i/m)\epsilon_0\le\epsilon_i`$. Thus $`\delta_{iz}=c_{ib}-(m_i/m)w_z`$ exactly on this cell. The operators preserve the real space, commute and have norm $`O(\epsilon_i)`$. Write $`T(x)=\sum_i x_i T^{(i)}`$ and $`c_b(x)=\sum_i x_i c_{ib}`$. We claim

~~~math
 \begin{aligned}
    \|T(x)v_s\|^2&\asymp G[x],\qquad
    T(x)v_s=J(x)^*v_s,
    \\ \|T(x)\|+\|J(x)\|&\ll L^{5/2}\sqrt{R[x]},\qquad J(x)A=AJ(x).
 \end{aligned}                                                       \tag{4}
~~~

For the first claim triangularize $`A_b`$ unitarily. In these coordinates the entries $`v_j`$ of $`v_b^{\rm cell}`$ have $`|v_j|^2=2m h_{z_j}`$, and the strictly upper entries of $`A_b`$ equal $`v_j\bar v_k`$ for $`j<k`$. Thus the action of $T(x)$ on this cell vector multiplies its $j$-th entry by

~~~math
       \mathrm i\delta_{z_j}(x)
            -p(x)\left(h_{z_j}+2\sum_{k>j}h_{z_k}\right).
~~~

The expression in parentheses is at most $`2h_b`$ and has weighted mean $`h_b`$ under weights $`h_{z_j}/h_b`$. Squaring and using Jensen gives the first claim. Also $`\|T(x)_b\|\le\max_{z\in b}|\delta_z(x)|+3|p(x)|h_b`$, bounding the strictly upper part by its Hilbert–Schmidt norm. For $`J(x)^*`$ take the cell matrices

~~~math
          \mathrm i c_b(x)I-(p(x)/m)(2m h_b I-A_b^*).
~~~

These act identically to $T(x)$ on the cell vectors by the first displayed identity of this section. Their adjoints commute with $A$ and their norms exceed the preceding upper bound by at most $`2|p(x)|h_b`$. This proves (4) by (2).

## A covariance update for a whole box

Use start sites $j=ma+s$, with integer time $a\ge0$ and $`0\le s<m`$. A term at start $j$ has actual site $j+p(\ell)$ with $\ell$ uniform on the box. Apply the common scale $e^{12L}$ to the additive reading. Up to an additive translation known from the start and a fixed sign, the random vector is

~~~math
      Y_\ell=e^{12L}e^{-aA}e^{-(s/m)A}(e^{T(\ell)}-I)v_s .
~~~

Given covariance $`V\succeq B(a)=e^{-aA}e^{-aA^*}`$ put $`Q=e^{aA}Ve^{aA^*}\succeq I`$. Select a term if all distinct pairs satisfy

~~~math
          \|V^{-1/2}(Y_\ell-Y_{\ell'})\|\ge \sqrt{80 L}.             \tag{5}
~~~

There is a deterministic update $W=W(a,s)\succeq0$ with $`W\succeq Y_\ell Y_\ell^*`$ for all $\ell$ and

~~~math
             \ln\frac{\det(V+W)}{\det V}
                        \le \exp(O((\ln L)^7)).                     \tag{6}
~~~

To see this, for each nonzero nonnegative multi-index $`p=(p_i)`$ put

~~~math
   b_p=e^{12L}e^{-aA}e^{-(s/m)A}
              \prod_i\frac{(T_i T^{(i)})^{p_i}}{p_i!} v_s,\qquad
   W=\sum_{p\ne0}(2r)^{|p|} b_p b_p^* .
~~~

The series for $`Y_\ell`$ has coefficients of absolute value at most one on these vectors, and $`\sum_{p\ne0}(2r)^{-|p|}\le1`$ by counting at most $r^k$ indices of degree $k$. This proves the domination by weighted Cauchy–Schwarz. Since $`\|V^{-1/2}e^{-aA}\|\le1`$, the whitened vectors have norm at most $`\sqrt2 e^{12L}(C' e^{-L^{3/5}})^{|p|}`$. The whitened sum has trace $O(e^{24L})$, and its part of degree above $\lceil100L^{2/5}\rceil$ has trace $o(1)$ by the geometric series. The remaining part has rank at most $(2+100L^{2/5})^r$. Summing logarithms of one plus its eigenvalues, and bounding the added log determinant of the tail by its trace, proves (6).

Write $`\varphi_V`$ for the centered Gaussian density of covariance $V$. Whenever (5) holds, for either sign,

~~~math
   \mathbb E_\ell\varphi_V(y\pm Y_\ell)
      \le \frac{C_1}{|\mathcal B|}
                \sqrt{\frac{\det(V+W)}{\det V}}\,\varphi_{V+W}(y).
                                                                         \tag{7}
~~~

Indeed write $x=V^{-1/2}y$, $`a_\ell=\mp V^{-1/2}Y_\ell`$, $`R_0=V^{-1/2}WV^{-1/2}`$ and $`D_0=I-(I+R_0)^{-1}`$. Use inverses of $`R_0,D_0`$ on their common range. Each $`a_\ell`$ belongs to this range and $`a_\ell^* R_0^{-1}a_\ell\le1`$ by the domination. Complete the square to get

~~~math
     \|x-a_\ell\|^2-x^*(I+R_0)^{-1}x
          =\|D_0^{1/2}x-D_0^{-1/2}a_\ell\|^2
                                    -a_\ell^*R_0^{-1}a_\ell .
~~~

The transformed centers remain at least $\sqrt{80L}$ apart because $`D_0\preceq I`$. All but at most one are at distance at least $\sqrt{20L}$ from $`D_0^{1/2}x`$. Their total Gaussian factor is at most $e^{2L-10L}$. This proves (7).

## Processing the starts

Use start indices $`0\le j<n`$ with $n$ a multiple of $m$. Given a table of signed counts at these starts, process the integer times $a$ backwards from $n/m-1$ to zero and the occurrences at the same time in a fixed order of residues and signs. Start at $n/m$ with $V=B(n/m)$. At intervening times and at integer times maintain

~~~math
       V(a)=B(a)+\sum W,\qquad
       Q(a)=e^{aA}V(a)e^{aA^*},\qquad D(a)=I-Q(a)^{-1},
~~~

where the sum consists of the updates already made. Select each occurrence passing (5), adding its update immediately. This uses no information about the random offsets. Let $d$ be the number selected and $`J_0`$ the sum of the log determinant increases at the updates. By (6),

~~~math
                        J_0\le d\exp(O((\ln L)^7)).                  \tag{8}
~~~

Keep only the list of selected starts with signs and multiplicities. This determines the same sequence of covariances. With independent uniform offsets in this list the sum of the selected signed powers has point probabilities at most

~~~math
                           (C_1/|\mathcal B|)^d.                     \tag{9}
~~~

In fact add independent initial Gaussian noise of covariance $B(n/m)$ to the sum of the signed $Y$ vectors. Apply (7) at each update. Between updates $V$ increases since $`A+A^*\succeq0`$, and the density comparison then pays at most the square root of the determinant ratio. These ratios telescope, including the ratios in (7). Taking the maximum of the final comparison density therefore bounds the actual density by $`(C_1/|\mathcal B|)^d\varphi_{B(n/m)}(0)`$. An atom before smoothing contributes at least its mass times $`\varphi_{B(n/m)}(0)`$ at its center. Equal signed sums give equal vector sums by additivity and the known translations. This proves (9).

Let $J$ be the set of starts failing (5) after all updates at their own time. It contains all unselected occurrences by monotonicity. We prove

~~~math
                      |J|\ll r L^5 J_0/h .                          \tag{10}
~~~

### Detecting a failed separation

Choose an orthonormal basis $`x_1,\ldots,x_r`$ for the coefficient space in the quadratic form $R$. Write $`\mathcal T_j=T(x_j)`$ and $`\mathcal J_j=J(x_j)`$ for the operators in (4). At a failed start $ma+s$ there is a difference $x=\ell-\ell'$ from (3). Since $`\|T(\ell)\|,\|T(\ell')\|\ll r e^{-L^{3/5}}`$, commutation and integration of the exponential along this segment give

~~~math
 e^{-(s/m)A}(e^{T(\ell)}-e^{T(\ell')})v_s
                     =(I+E) T(x)v_s,\qquad \|E\|=o(1).
~~~

The norm after applying $Q(a)^{-1/2}$ to this expression is below $e^{-12L}\sqrt{80L}$ by failure of (5). By (3) and (4), $`\|T(x)v_s\|\gg\sqrt{R[x]}\ge e^{-5L}`$. Since $Q^{-1}\preceq I$, we obtain $`\|D(a)^{1/2}T(x)v_s\|\gg\sqrt{R[x]}`$.

Continue the backward motion to $-1$. During the unit interval just before $a$ in numerical time, with $a$ taken after its updates, we have for $`0<b<1`$

~~~math
             D(a-b)\succeq e^{-bA}D(a)e^{-bA^*}.
~~~

Indeed in the direction of backward motion the differential equation is

~~~math
               \dot D=-AD-DA^*+D(A+A^*)D .                          \tag{11}
~~~

It follows by differentiating $Q$ and using $`\dot Q=-A(Q-I)-(Q-I)A^*`$. The last term is positive semidefinite. As $`\|e^{-bA^*}-I\|=o(1)`$ and $`\|T(x)v_s\|\ll\sqrt{R[x]}`$, the lower bound for the deficit persists throughout the interval. Expand $x$ in the basis and apply Cauchy–Schwarz. For every failed start we conclude that throughout its interval

~~~math
                \sum_{j=1}^r \|D(a-b)^{1/2}\mathcal T_j v_s\|^2\gg1 .         \tag{12}
~~~

### Integrating the deficit

View (11) as a linear equation with a positive matrix source, including the jumps of $D$. Its total source has trace at most $`2J_0`$. To see this, between updates the decrease of $\ln\det Q$ per unit of backward time is $`\mathop{\mathrm{tr}}((A+A^*)D)`$. This dominates the source trace since $D^2\preceq D$. The integral is at most $`J_0`$ since $Q$ starts at identity, finishes above identity, and its log determinant jumps are the ones used for $`J_0`$. At a jump $D$ increases and its trace increase is at most the log determinant increase of $Q$, by interpolating the update linearly and using $Q^{-2}\preceq Q^{-1}$.

A source matrix $P\succeq0$ contributes $`e^{-bA}Pe^{-bA^*}`$ after elapsed time $b$. Its integrated contribution to $`\mathbb E_s\|D^{1/2}\mathcal T_j v_s\|^2`$ is at most

~~~math
 \begin{aligned}
   &\mu^{-1}\int_0^\infty
     \mathop{\mathrm{tr}}\left(P e^{-bA^*}\mathcal J_j^*(A+A^*)\mathcal J_j e^{-bA}\right)db
   \\ &\hspace{20mm}=\mu^{-1}\mathop{\mathrm{tr}}(P\mathcal J_j^*\mathcal J_j)
                   \ll L^5\mathop{\mathrm{tr}}(P)/\mu .
 \end{aligned}
~~~

Here we used (4), commutation of $`\mathcal J_j`$ with $A$, and integration of the negative derivative of $`e^{-bA^*}e^{-bA}`$, which tends to zero by the positive real parts of the eigenvalues of $A$. Integrating the source representation and summing (12), the average over $m$ residues thus gives $`|J|/m\ll rL^5 J_0/\mu`$. This is (10).

## From overlapping boxes to a pressure bound

For each start $`0\le j<n`$, offset $p\in\mathcal B$ and sign use a separate nonnegative integer count with weight $`(t/(2|\mathcal B|))^k/k!`$ for $k$ occurrences, reading the signed power at $j+p$. Let $`F^{\rm box}_n(t)`$ be their total product weight with sum zero, where $t=\lambda H$. Each ordinary site from $\max\mathcal B$ to $n-1$ receives total activity $t$ when $n>\max\mathcal B$. Keeping only these sites and summing their allocated counts by the multinomial formula gives

~~~math
                    F_{[0,n-\max\mathcal B)}(t)\le F^{\rm box}_n(t) .
~~~

Translation preserves the integral since $\alpha$ is a unit.

Fix a possible list of selected starts as above and let $\nu$ denote the law of their sum with independent offsets. Choose a fixed $`\lambda<\lambda_*<1`$ sufficiently close to one that $`\theta=\min(1/2,1-\lambda/\lambda_*)`$ satisfies $c\theta>\delta$. Let $P(t)$ be the limiting log interval integral per site. The [uniform estimate (1)](a-uniform-rate-below-the-transition-by-additive-energy.md) gives $`P(\lambda_*H)\le H e^{-c_*U}`$ for some fixed $`c_*>0`$. By (9), Parseval and $`|\widehat\nu|\le1`$,

~~~math
                   \int |\widehat\nu|^{1/\theta}
                      \le\sum_y\nu(y)^2\le(C_1/|\mathcal B|)^d .
~~~

The remaining starts may all be restricted to the set $J$ determined by this list. Drop every other restriction on them except the required sum. For their exponential integral the cosine sum is the **average** over $p\in\mathcal B$ of the sums on $J+p$. By convexity of the exponential and translation invariance, its integral at parameter $t/(1-\theta)$ is at most $`F_J(t/(1-\theta))\le\exp(|J|P(\lambda_*H))`$ by the [single-site increment bound](a-power-saving-below-the-transition-from-random-blocks.md#the-cost-of-omitting-a-random-half-of-the-blocks). Thus Hölder applied to the product of $\widehat\nu$ and the remaining exponential bounds the expected remaining weight by

~~~math
 (C_1/|\mathcal B|)^{\theta d}\exp(|J|P(\lambda_*H))
                     \le\exp\left(-(c\theta L-O(1))d\right)
                     \le e^{-\delta Ld}
~~~

eventually. Indeed by (8), (10) and $\ln(H/h)=o(U)$ the positive exponent is $o(d)$, uniformly over the lists.

Splitting selected from unselected counts at each signed start and offset can only increase factorial weights. Every table admits the chosen split and the order of selected occurrences is fixed by their counts per signed start. For a signed start with $k$ selected occurrences the selected weight is $(t/2)^k/k!$ times the expectation over their independent uniform offsets by the multinomial formula. Summing over possible lists and then enlarging to all selected counts therefore gives

~~~math
            F^{\rm box}_n(t)\le\sum_{d\ge0}\frac{(nt)^d}{d!}
                                e^{-\delta L d}
                 =\exp(nt e^{-\delta L}).
~~~

Let $n$ tend to infinity through multiples of $m$ at the given unit. The initial width loss is fixed, so $P(t)\le t e^{-\delta L}\le H^{1+\delta}$. Apply the single-site increment bound and $1+t\cos y\le e^{t\cos y}$ to obtain (1).
