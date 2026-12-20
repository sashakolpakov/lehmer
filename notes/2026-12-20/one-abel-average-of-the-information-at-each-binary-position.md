# One Abel average of the information at each binary position

## A statistic of ordinary subsets

For the first $n$ powers $1,x,\ldots,x^{n-1}$ at an odd $n$-bit prime, choose a uniform subset, with signs $X_i$ equal to one on it and minus one elsewhere. Let $Y$ be its sum. For each $i$ calculate

~~~math
       R_i=\mathbb E\big[\mathbb E[X_i\mid Y]^2\big],\qquad
       \mathcal A_n=\sum_{i=0}^{\lfloor n/2\rfloor}(1-R_0)^i R_i .
~~~

These are rational numbers. At each occupied residue take the difference of the counts containing and omitting $i$, square it and divide by the total count there. Summing and dividing by $2^n$ gives $R_i$. In particular the Abel radius $1-R_0$ is determined by the word itself.

Consider reductions $x$ of nontorsion units of degree $d$ with

~~~math
     H=\ln M(\beta)\to0,\quad \rho=1-e^{-2H},\qquad
              d\ln(6n)/n=O_B(\rho^B)\quad\text{for each fixed }B>0 .
~~~

These are the [long reductions](the-curvature-of-ordinary-subset-counts-on-a-growing-box.md#the-reductions-and-what-is-measured-on-them) available at every sufficiently large bit length if uniform exponential growth fails. The same statements hold directly for sums at the unit. Write each contracting conjugate as $a=e^{-h_a+\mathrm i\theta_a}$, set $w_a=h_a/H$, and measure angular distances modulo $2\pi$. The weights sum to one. Put

~~~math
     W=\max_a w_a,\qquad
     E=\sum_{a,b}w_a w_b
              \frac{\rho^2}{\rho^2+\mathop{\mathrm{dist}}(\theta_a,\theta_b)^2}.
~~~

**Theorem.** With absolute positive constants $c,C$, for all sufficiently small $\rho$ on any such sequence,

~~~math
 \boxed{\begin{aligned}
 c(1-W)-C\rho^2
   &\le\mathcal A_n-\frac1{2-R_0}\le C(1-W)+C\rho^2 ,
 \\ cE-C\rho
   &\le 1-\mathcal A_n\le CE+C\rho .
 \end{aligned}}                                                       \tag{1}
~~~

Consequently the limiting range is contained in $[1/2,1]$. There are two converses from a **single** Abel value.

* $\mathcal A_n\to1/2$ exactly when one contracting conjugate carries $1-o(1)$ of the log measure. It must be real eventually. In this case $R_{\lfloor t/R_0\rfloor}/R_0\to e^{-t}$.
* $\mathcal A_n\to1$ exactly when the largest weight of an angular interval of length $H$ tends to zero. In this case $R_{\lfloor t/R_0\rfloor}/R_0\to1$.

Both conclusions for the individual coefficients hold uniformly for $t$ in any fixed compact subinterval of $[0,\infty)$. The second case is the angular condition in the [consecutive shifts problem](consecutive-shifts-from-an-angular-cluster-of-contracting-roots.md). The theorem distinguishes these cases with the finite counts alone. It leaves open the exclusion of small measures.

## From the individual positions to a single integral

Use the [arbitrary-position predictor](predicting-signs-at-arbitrary-positions-in-a-long-binary-sum.md#statement-and-consequences) with $u_i$ the projected coordinate vectors, $`p_i=\|u_i\|^2`$, $b_i=\langle u_i,u_0\rangle$ and $Z=\sum_{j\ge0}u_j X_j$. For $i\le n/2$ the linear form $L_i=\langle u_i,Z\rangle$ is measurable given the reading and the independent tail. Thus writing $U_i=\mathbb E[X_i\mid Y]$ gives $\mathbb E U_i L_i=\mathbb E X_i L_i=p_i=\mathbb E L_i^2$. In particular for every fixed $B$,

~~~math
          0\le R_i-p_i=\mathbb E(U_i-L_i)^2
                          \ll \rho^2 p_i+O_B(\rho^B).                  \tag{2}
~~~

Here $p_0=\rho$, so $R_0=\rho+O(\rho^3)$. Set $r=\sqrt{1-\rho}$, $z=r^2$. Let $`B_*(v)`$ be the Blaschke product with the contracting conjugates as zeros, normalized to $`B_*(0)=r`$. Then

~~~math
  \mathcal A_n=A+O(\rho^2),\qquad
  A:=\sum_{i\ge0} z^i p_i
      =\frac1\rho\int_0^{2\pi}
                (1-|B_*(r e^{\mathrm i t})|^2)\,\frac{dt}{2\pi} .    \tag{3}
~~~

Indeed use (2), $p_i\le\rho$, and $\sum i z^{i-1}=\rho^{-2}$ to change radius. The omitted tail is exponentially small in $n\rho$, smaller than every fixed power of $\rho$ by the length assumption. The [projection formula](two-limiting-profiles-for-the-forced-first-power.md#the-contracting-projection) gives $`\sum_i b_i v^i=1-rB_*(v)`$. Since $TT^{\mathsf T}=I-u_0u_0^{\mathsf T}$ and $T u_{i-1}=u_i$,

~~~math
        p_{i-1}-p_i=b_i^2/z\quad(i\ge1),\qquad p_i\longrightarrow0 .  \tag{4}
~~~

This follows by applying the inverse of $TT^{\mathsf T}$ and using $\sum p_i\le d$. Thus $p_i$ is the sum of the squared Taylor coefficients of $`B_*`$ in degrees strictly above $i$. Their total over all degrees is one by the boundary modulus. Summing the geometric series and using Parseval gives (3).

## The smallest possible average

Put $v_i=u_i/\sqrt\rho$, $g_i=\langle v_i,v_0\rangle$ and $`d_i=\|v_i-g_i v_0\|^2`$. By (4),

~~~math
     p_i-zp_{i-1}=\rho^2 d_i\qquad(i\ge1).
~~~

In particular $p_i\ge\rho z^i$. Summation shows

~~~math
          D:= A-\frac1{2-\rho}
             =\frac{\rho}{2-\rho}\sum_{i\ge1}z^i d_i\ge0.          \tag{5}
~~~

We show $1-W\ll D$. We may assume $D$ smaller than a sufficiently small absolute constant. Write $k=\lfloor1/\rho\rfloor$. The sum of the $d_i$ through $2k$ is $O(kD)$. For each $0\le i\le k$ choose $1\le j\le k$ with $d_j+d_{i+j}\ll D$ by averaging. Then $|g_j|$ is bounded below since $`\|v_j\|^2\ge z^j`$. The relation $v_{i+j}=T^i v_j$ and contractivity show

~~~math
             |g_j|\sqrt{d_i}\le\sqrt{d_{i+j}}+\sqrt{d_j} .
~~~

Hence $d_i\ll D$ for **every** $i\le k$. Iterating the recurrence in (5) gives $`0\le\|v_i\|^2-z^i\ll D`$ there. Thus $|g_i|=r^i+O(D)$, bounded below. Since $|g_{i+1}-g_1g_i|\le\sqrt{d_i}$, the signs are $\sigma^i$ with $`\sigma=\mathop{\mathrm{sign}}(g_1)`$. Consequently

~~~math
                     \|v_i-(\sigma r)^i v_0\|\ll\sqrt D
                              \qquad(0\le i\le k).
~~~

This estimate holds for every $i$. Indeed for $i\ge k$ apply $T^{i-k}$ to the estimate at $k$, then add $r^k$ times the error at $i-k$. The resulting geometric series is bounded since $r^k$ is bounded away from one.

Now evaluate the projection series at $v=\sigma r$. Since $b_i=\rho g_i$ and $\rho\sum r^{2i}=1$,

~~~math
                  |B_*(\sigma r)|\ll \rho\sqrt D\sum_{i\ge0}r^i
                                             \ll\sqrt D .             \tag{6}
~~~

For each root put $t_a=|(\sigma r-a)/(1-\bar a\sigma r)|$. Then

~~~math
    \prod_a t_a=|B_*(\sigma r)|,\qquad
    \sum_a(1-t_a^2)
        =\sum_a\frac{\rho(1-|a|^2)}{|1-\bar a\sigma r|^2}
        \le\frac{4}{\rho}\sum_a 2h_a=O(1).
~~~

There are boundedly many factors below $1/2$, but we need a **linear** estimate on the smallest factor. For any nonreal pair the weights are equal, and in general $h_a\le H$. A factor $t_a\le1/5$ implies

~~~math
           \frac{1-|a|}{1-r}\ge\frac{1-t_a}{1+t_a}\ge 2/3,
~~~

by minimizing the distance over the angle and using $|a|\ge r$. Thus $w_a>1/2$ for small $\rho$. At most one such factor exists. The product of all factors above $1/5$ is bounded below by an absolute constant since $-\ln t\ll1-t^2$ there. By (6) there must be a factor $t_a\ll\sqrt D$, necessarily at a real root of sign $\sigma$.

In particular $1-W\ll\sqrt D$ by the same radial inequality. To get the sharper linear bound we use the integral.

## The cost of splitting off a small weight

Let $P_s(t)=(1-s^2)/|1-se^{\mathrm i t}|^2$ be the Poisson kernel. Use normalized integration throughout. Put

~~~math
      f_a(t)=\frac{\rho(1-|a|^2)}{|1-\bar a r e^{\mathrm i t}|^2}
             =\rho I_a P_{r|a|}(t-\theta_a),\qquad
      I_a=\frac{1-|a|^2}{1-z|a|^2}
                =J(w_a),\qquad J(w)=\frac{1-z^w}{1-z^{1+w}}.
~~~

Then $\rho A=\int(1-\prod_a(1-f_a))$. We have $J(1)=1/(2-\rho)$ and

~~~math
             J(w)=\frac{w}{1+w}+O(\rho w),\qquad
             J'(w)=\frac1{(1+w)^2}+O(\rho)\quad(0\le w\le1)
~~~

by expansion of the exponentials, or differentiation before expansion. Choose $a$ of greatest weight and put $\delta=1-W$. Since $A\le\sum I_b$ we get $D\ll\delta$.

For the reverse bound we may now assume $\delta$ as small as desired, by (6) and the radial argument when $D$ is small. Then

~~~math
   J(1)-I_a=\delta(1/4+O(\delta+\rho)),\qquad
   \sum_{b\ne a}I_b=\delta(1+O(\delta+\rho)).
~~~

We have $0\le f_b\ll w_b$, since the denominator is at least $(1-r)^2$. The contribution to $A$ beyond $I_a$ is at least

~~~math
      (1-O(\delta))\sum_{b\ne a}\frac1\rho\int(1-f_a)f_b
~~~

by expanding the complement of the product over $b\ne a$ successively. By the Fourier series of the Poisson kernel,

~~~math
  \frac{\int f_a f_b}{\int f_b}
       =\rho I_a P_{z|ab|}(\theta_a-\theta_b)
       \le\rho I_a\frac{1+z|ab|}{1-z|ab|}
       =\frac23+O(\delta+\rho)\qquad(b\ne a).
~~~

Indeed $z|ab|=\exp[-H(2+w_a+w_b)]$. Therefore $D\ge\delta(1/3-1/4-O(\delta+\rho))$. This proves $1-W\ll D$ for small $D$ and the bound elsewhere is immediate. Equations (2) and (3) give the first line of (1).

## The largest possible average

Here $A\le1$ since $p_i\le\rho$. For arbitrary weights, $\sum_a f_a$ is bounded by an absolute constant. In this range

~~~math
        \sum_a f_a-\left(1-\prod_a(1-f_a)\right)
                                \asymp\sum_{a\lt b} f_a f_b
~~~

in any ordering. Indeed the left side is the sum of $f_b(1-\prod_{a<b}(1-f_a))$. The parenthesis lies between $1-\exp(-\sum_{a<b} f_a)$ and $\sum_{a<b} f_a$. Also

~~~math
   \frac1\rho\int f_a f_b=\rho I_a I_b P_{z|ab|}(\theta_a-\theta_b)
       \asymp w_a w_b\frac{\rho^2}{\rho^2+
                              \mathop{\mathrm{dist}}(\theta_a,\theta_b)^2},
~~~

since $1-z|ab|\asymp\rho$. Finally $1-\sum I_a=\sum w_a^2/(1+w_a)+O(\rho)$. This supplies the diagonal terms and proves the second line of (1).

If $M$ is the greatest weight of an interval of length $H$, then $M^2\ll E\ll M$. The lower bound uses pairs within the interval. For the upper bound fix the first point and sum over successive intervals of length $H$ on both sides, using the summable majorant $C/(1+j^2)$ at distance $jH$. This proves the second endpoint criterion.

## Returning to the coefficients

Here the Tauberian step uses positivity and a one-step bound. By (4) and (5),

~~~math
             z^i\le p_i/\rho\le1,\qquad
             0\le (p_{i-1}-p_i)/\rho\le\rho .
~~~

If $D\to0$, the nonnegative differences $p_i/\rho-z^i$ have geometric average tending to zero with weights $\rho z^i$. They change by at most $2\rho$ in one step. A difference at least $\epsilon$ anywhere through $T/\rho$ would persist at size at least $\epsilon/2$ for the next $\lfloor\epsilon/(4\rho)\rfloor$ steps. This costs at least $c_T\epsilon^2$ for fixed $0<\epsilon\le1$. Thus the differences tend uniformly to zero on that interval. For $A\to1$ the same reasoning applies to $1-p_i/\rho$. Now (2), $R_0\sim\rho$ and $z^{\lfloor t/R_0\rfloor}\to e^{-t}$ uniformly on compact intervals prove both coefficient statements.

In particular, a proof of growth may split the long reductions into a regime with $\mathcal A_n$ bounded away from one and the complementary limit $\mathcal A_n\to1$. To exclude the latter it suffices to handle angular measures assigning vanishing mass to every moving arc of length $H$. Neither exclusion follows from the Abel estimate itself.
