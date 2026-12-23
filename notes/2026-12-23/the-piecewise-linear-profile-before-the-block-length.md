# The piecewise linear profile before the block length

## Possible limits for the shorter words

Assume failure of uniform exponential growth and use the sequence in the [overlap theorem](the-overlap-and-every-other-block-in-one-prime-cycle.md#a-necessary-configuration-for-failure). At each prime and multiplier in that construction write

~~~math
    A_l=\sum_{i=0}^{l-1}\{0,x^i\},\qquad S_l=\ln |A_l|,
    \qquad E=mH\sim S_m/2,\qquad L_0=\ln(1/H),
~~~

where $H$ is the log Mahler measure of the selected unit and $m$ the block length. Thus $H\to0$. The same $H,m$ work for all the primes selected together.

**Theorem.** After passage to a subsequence, uniformly on compact subintervals of $`z>0`$,

~~~math
         \frac{S_{\lfloor zm\rfloor}}{E}\longrightarrow g(z)
         =1+z-\sum_{v\in\mathcal V} w_v(v-z)_+,
         \qquad
         \mathcal V\subseteq(0,1],\quad
         w_v\ge1,\quad \sum_{v\in\mathcal V} v w_v\le1 .              \tag{1}
~~~

Every subsequential limit has this form. In particular $g$ is concave and piecewise linear away from zero. At most $\lfloor1/\delta\rfloor$ breaks occur at $`v\ge\delta>0`$. Each decrease of slope is at least one. If the set of breaks is nonempty and $`v_*`$ is the largest, then

~~~math
      2z\le g(z)\le 1-v_*+2z\quad(0\lt z\le v_*),\qquad
      g(z)=1+z\quad(z\ge v_*).
~~~

In particular a break at one forces $g(z)=2z$ throughout $`0<z\le1`$. The theorem allows a positive limit at zero from the right.

There is also a finite estimate. For fixed $`0<\delta<1<C`$, one lower envelope $`g_m`$ of $`O_\delta(1)`$ affine functions satisfies

~~~math
      \ln|r A_{\lfloor zm\rfloor}|
        = E g_m(z)+O_{\delta,C}(E/L_0)
         \qquad(\delta\le z\le C,\quad 1\le r\le\exp(H^{-5b})),       \tag{2}
~~~

where $r$ is an integer, $`rA_l`$ denotes an iterated sumset and $b$ is the constant in the [selection of the block length](the-overlap-and-every-other-block-in-one-prime-cycle.md#selecting-a-degree-and-a-length). The envelope has the form (1) with finitely many breaks and $`w_v\ge1-H^{1/8}`$ in place of $`w_v\ge1`$.

## Nested polynomials at shorter lengths

Work first at the algebraic unit $\alpha$ with minimal polynomial $P$. By the [transfer to the prime cycle](the-overlap-and-every-other-block-in-one-prime-cycle.md#transfer-to-the-prime-cycle), these counts are preserved simultaneously. Write $u=\ln\sqrt2$ and use $`B_u(P,l)`$ for the minimum of log covolume plus $u$ times codimension among sublattices of the integer multiples of $P$ fitting in $l$ positions. Let $`k_u(P,l)`$ denote the codimension of the greatest-rank optimizer.

For every integer $\delta m/4\le l\le m$ we have

~~~math
       k_u(P,l)\ll_\delta H^{200b}E,\qquad
       B_u(P,l)=S_l+O_\delta(H^{200b}E).                              \tag{3}
~~~

Indeed $`S_l\le S_m\le2E`$ by the choice of $m$, so the fair collision log rate $t$ at $l$ is at most $8H/\delta$. The least log measure along powers in the marked field is $H$ by degree minimality. Thus $`H\ge\exp(-t^{-c})`$ for small enough $H$. Apply the [power comparison (2), (9), (10) and the estimate following (10)](../2026-12-22/a-power-comparison-of-ordinary-and-collision-counts.md) at $l$, using nesting from threshold $\sqrt t$ to $u$. This gives (3) since $`200b<c`$.

For each integer $\delta m/2\le t\le m$, let $j(t)$ be the last $`j<t`$ with $`k_u(P,j)=k_u(P,j+1)`$ in the range of (3). The optimizers have positive rank there. Both the unshifted and shifted old optimizer lie in the new one, so the codimensions are nonincreasing. By (3) a last equal pair exists and $`t-j(t)\ll_\delta H^{200b}E`$. By [saturation and the consecutive-width argument](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans), at $j=j(t)$ the optimizer consists of all fitting multiples of a primitive polynomial $`G_t`$ with nonzero endpoints and degree $`D_t=k_u(P,j)`$. In particular

~~~math
             P\mid G_t,\qquad
             G_{t'}\mid G_t\quad(t\le t').                           \tag{4}
~~~

Indeed $j(t)$ is nondecreasing and the optimizer at the later width contains the unshifted polynomial from the earlier one.

Write $`H_G=\ln M(G)`$, $`f_G(l)`$ for the log covolume of the first $l$ shifts of $G$, and $`E_G(l)=f_G(l)-lH_G`$. For $`G=G_t`$ and $`D=D_t`$,

~~~math
     (j-D)H_G\le f_G(j-D)=B_u(P,j)-uD\le B_u(P,t).
~~~

Here the lower bound is Jensen's inequality, and the cost is nondecreasing by intersecting with a coordinate hyperplane. Hence $`H_G\ll_\delta H`$, which forces both endpoints to be units. Normalize $G$ to be monic. For $t=m$ the sharper estimate $`S_m=(2-H^{20b})E+O(H^{150b}E)`$ from the [block selection (6)](the-overlap-and-every-other-block-in-one-prime-cycle.md#selecting-a-degree-and-a-length) gives

~~~math
             H_{G_m}<(2-H^{20b}/2)H .
~~~

Every nontorsion factor here has log measure at least $`(1-H^{1/8})H`$ by [the selected degree range (4)](the-overlap-and-every-other-block-in-one-prime-cycle.md#selecting-a-degree-and-a-length), since its degree is at most $m$. It follows that $`H_{G_m}=H`$. By (4) any two distinct values of $`H_{G_t}/H`$ differ by at least $`1-H^{1/8}`$, using the same estimate on a nontorsion factor of the quotient. Thus there are only $`O_\delta(1)`$ possible slopes on this range.

## One lower envelope

Since padding costs at most $u$ per position, (3) gives $`f_G(j-D)=S_t+O_\delta(H^{200b}E)`$. The function $`f_G`$ is increasing and concave from zero by the successive orthogonal distances of the shifts. Therefore

~~~math
      f_{G_t}(t)=S_t+O_\delta(H^{200b}E).
~~~

Uniformly for integers $\delta m/2\le l\le Cm$, the [angular width comparison (5)](the-width-of-every-threshold-for-binary-and-determinant-counts.md#from-a-determinant-minimizer-to-binary-counts) yields

~~~math
             E_{G_t}(l)=E_{G_t}(t)+O_{\delta,C}(E/L_0).
~~~

Indeed $`E_{G_t}`$ is nondecreasing, its value at the smaller width is $`O_\delta(E)`$, and the comparison costs $`O(D+E_{G_t}(a)/\ln(a/D))`$ from width $a$ to any width between $a$ and $2a$. Only boundedly many doublings are needed, with $`\ln(a/D)\gg_\delta L_0`$.

For each $t$ form the line

~~~math
                b_t+a_t z,\qquad
                b_t=E_{G_t}(t)/E\ge0,\qquad a_t=H_{G_t}/H .
~~~

Counting modulo $`G_t`$ bounds the count modulo $P$ from above. The [projection bound (9)](../2026-12-22/a-power-comparison-of-ordinary-and-collision-counts.md#comparing-the-two-counts-at-the-original-reading), with the fundamental cell added to the cube of side $r$, gives

~~~math
 \begin{aligned}
       \ln|rA_l|
       &\le f_{G_t}(l-D)+D\ln(r+1)+\tfrac12\ln\binom lD
       \\ &\le E(b_t+a_t l/m)+O_{\delta,C}(E/L_0).
 \end{aligned}                                                        \tag{5}
~~~

Here $`D\ln(e l/D)\ll_{\delta,C} H^{150b} E`$ by (3). At $l=t$ even the binary count attains the last expression within the stated error. Consequently the minimum of the lines works at every integer width from $\delta m/2$ to $m$.

At $l=m$, (5) gives $`a_t+b_t\ge2-O_{\delta,C}(1/L_0)`$, with equality to this precision at $t=m$. For each slope retain the least intercept. Raise the intercepts if necessary to satisfy $`a_t+b_t\ge2`$, and set the intercept for slope one to one. These changes cost $`O_{\delta,C}(1/L_0)`$. The resulting minimum $`g_m`$ is exactly $1+z$ for $z\ge1$. In this range (2) follows from the [longer word estimate (9)](the-overlap-and-every-other-block-in-one-prime-cycle.md#lengths-from-one-block-to-any-fixed-multiple). Rounding $zm$ costs $`O_\delta(1/m)`$ in the normalized envelope because the slopes are bounded.

Each break $`v>0`$ of $`g_m`$ subtracts a term $`w_v(v-z)_+`$ from the final line on its left, where $`w_v`$ is the decrease of slope. The bound on the sum of $`v w_v`$ follows from $`g_m(0)\ge0`$. This proves (2).

On any compact subinterval of $`z>0`$, the slopes and intercepts of the finitely many retained lines are bounded with a uniform bound on their number. Extract a converging list, then use a diagonal subsequence over expanding intervals. The limit is locally piecewise linear, equals $1+z$ for $z\ge1$, and has slope decreases at least one by separation. Reading its breaks from the right gives (1) for each $`z>0`$. Letting $z$ decrease to zero gives $`\sum_v v w_v\le1`$ by nonnegativity. Concavity between zero and one gives $g(z)\ge 2z$ there, and retaining just the last break gives the asserted upper bound.

## Several shorter words on the same grid

Take all parameters and coefficient restrictions of the [grid theorem (1)–(2)](a-linear-rank-formula-for-subset-sums-on-a-grid.md#the-finite-prediction), with $`V=x^{m/q}`$. In addition to the two original inputs allow

~~~math
          X_i=A_l,\quad l=t_i m/q,\quad
          \delta\le t_i/q\le1,\qquad l_i=q+t_i
~~~

for integer $`t_i`$. Thus the formal rank $`d_*`$ uses the columns $`Z^j M_i(Z)`$ for $`0\le j<l_i`$. Put $`\Delta_i=1+t_i/q-g_m(t_i/q)`$ for these inputs and zero for the original inputs. With $`X=\prod_i X_i`$ we have

~~~math
    \boxed{\displaystyle
      -\sum_i\Delta_i-O_\delta(R^3/L_0)
       \ \le\ \frac{\ln |M(V)X|}{E}-\frac{d_*}{q}
       \ \le\ O_\delta(R^3/L_0).}                                    \tag{6}
~~~

In particular the full rank estimate holds when the shorter words all lie on the final line of $`g_m`$. For a bounded number of inputs one gets an $o(E)$ log error whenever they lie on the final line of the limiting profile along a convergent subsequence.

Use the sets $C$ and $`Z_j=\sum_{a=0}^{j-1}V^a C`$ in the [proof of the grid theorem](a-linear-rank-formula-for-subset-sums-on-a-grid.md#replacing-the-two-original-sets), now also for $q\le j\le 2q$. Write $`\epsilon=E/L_0`$. The estimates there hold with this normalization since $`S_m/2=E+O(\epsilon)`$ and $`\ln(m/S_m)\sim L_0`$. In particular $`\ln|Z_j|=j E/q+O(q\epsilon)`$ by the same fiber bound.

Fix a shorter input and let $`Y=A_l-Z_{q+t_i}`$, $`U=x^{m-l}`$. Both $Y$ and $UY$ lie in $`A_m-Z_{2q}`$ since $`U=V^{q-t_i}`$ and $0\in C$. We have

~~~math
               |Y|\,|A_{2m-l}|\le |2A_m-Z_{2q}|^2.
~~~

Indeed choose one representation $a+Ua'$ with $`a,a'\in A_m`$ for each point of $`A_{2m-l}`$. The pair $(a+Uy,a'-y)$ recovers the chosen representation and then $y$. The second coordinate lies in a translate of $`2A_m-Z_{2q}`$ by symmetry of $`Z_{2q}`$ and central symmetry of $`A_m`$. The [replacement estimate (9)](a-linear-rank-formula-for-subset-sums-on-a-grid.md#replacing-the-two-original-sets) gives

~~~math
     |2A_m-Z_{2q}|\,|A_m|\le |3A_m|\,|A_m+Z_{2q}|
                            \le\exp(4E+O(\epsilon)).
~~~

Using the longer word estimate at $2m-l$ now yields $`\ln|Y|\le(1+l/m)E+O(\epsilon)`$.

Finally put $`Z'=\prod_i Z_{l_i}`$. The last bound and the original estimates give $`\ln|X-Z'|\le\ln|Z'|+O(kq\epsilon)`$, while (2) gives $`\ln|Z'|-\ln|X|=E\sum_i\Delta_i+O_\delta(kq\epsilon)`$. For $F=M(V)$ use

~~~math
       |F(X)|\,|Z'|\le |F(Z')|\,|X-Z'|,\qquad
       |F(Z')|\,|X|\le |F(X)|\,|X-Z'|.
~~~

The [formal rank calculation](a-linear-rank-formula-for-subset-sums-on-a-grid.md#taking-the-rank-before-evaluation) uses only $`l_i\le2q`$ for these products of the $`Z_{l_i}`$. It gives $`\ln|F(Z')|=d_* E/q+O(R^3\epsilon)`$, proving (6).
