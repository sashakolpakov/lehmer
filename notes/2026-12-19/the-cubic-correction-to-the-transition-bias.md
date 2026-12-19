# The cubic correction to the transition bias

The entropy cost on a finite carry graph is at least $H-O(H^4)$, where $H$ is the log Mahler measure. At a cost within $o(H^3)$ of $H$ the signed bias must differ from its additive predictor. The mean square of this difference is at least $(1/6-o(1))H^3$. We identify the correction by projecting a cubic polynomial of the innovations onto the past.

## The stationary process and the estimates

Use the [stationary process of the transition theorem](the-transition-law-on-a-finite-graph-of-carries.md#a-stationary-process-on-a-finite-set). Thus $\beta$ is a nontorsion algebraic unit with $H=\ln M(\beta)$, and on a two-sided stationary path

~~~math
 X_{t+1}=\beta X_t+\xi_t,\qquad
 X_t\in E\subset\mathbb Z[\beta],\quad |E|<\infty,\qquad
 \xi_t\in\{0,1,-1\}.
~~~

Let $\mathcal F_t$ be the past including $X_t$ and put $q_c(t)=\Pr(\xi_t=c\mid\mathcal F_t)$. Use $p_0=1/2$, $p_1=p_{-1}=1/4$ and the convention $0\ln 0=0$. Put

~~~math
 \begin{gathered}
 h=\mathbb E\sum_c q_c(t)\ln(q_c(t)/p_c),\qquad
 u_t=q_1(t)-q_{-1}(t),\qquad r_t=q_1(t)+q_{-1}(t),
 \\ \delta_t=r_t-\tfrac12-\tfrac12u_t^2,\qquad
 \eta_t=\xi_t-u_t,\qquad \tau=\mathbb E\eta_t^2 .
 \end{gathered}
~~~

Use the [finite Blaschke product and additive observable](the-transition-law-on-a-finite-graph-of-carries.md#an-additive-observable-of-the-current-state). The zeros of $B$ are the reciprocals of the expanding conjugates. The constant term is positive and $L$ advances time by one. Write

~~~math
 \begin{gathered}
 B(z)=\sum_{j\ge0}b_jz^j,\qquad b_0=e^{-H},\qquad c_j=e^H b_j\quad(j\ge1),
 \\ A=\sum_{j\ge1}c_j^2=e^{2H}-1,\qquad S_4=\sum_{j\ge1}c_j^4,\qquad
 V_t=\sum_{j\ge1}c_j\eta_{t-j},
 \\ w(X_t)=(1-b_0B(L))\xi_t,\qquad \omega_t=u_t-w(X_t),\qquad R=\mathbb E \omega_t^2 .
 \end{gathered}
~~~

Here $w$ is a real additive functional on the order. With $P_t$ denoting conditional expectation given $\mathcal F_t$, define

~~~math
 T_t=P_t B(L)(V_t^3-3\tau A V_t),\qquad
 D=\tfrac23H^3-\tfrac18 S_4 .
~~~

All $L^p$ norms below use the stationary law. We suppress the time subscript when there is no ambiguity.

**Theorem.** For all sufficiently small $H>0$ we have

~~~math
                    \boxed{h\ge H-O(H^4).}                           \tag{1}
~~~

Suppose $h\le H+\epsilon$ with $0\le\epsilon\le H^2$. Then with absolute constants,

~~~math
 \boxed{\begin{aligned}
 \|\omega+e^H T/3\|_2^2+\|\delta+\tfrac12\tanh H\|_2^2
             &\ll H^4+\epsilon,
 \\ \left|\sqrt R-\sqrt D\right|&\ll H^2+\sqrt\epsilon,\qquad
 D\ge \tfrac16 H^3-O(H^4).
 \end{aligned}}                                                       \tag{2}
~~~

In particular $R=D+O(H^{7/2})$ at cost $h\le H+O(H^4)$. The quantity $D$ depends only on the expanding conjugates. The projection in $T$ accounts for the requirement that the correction is known before the next digit. In the same range as (2) we also have

~~~math
 \begin{aligned}
 \mathbb E u^4
    &=3H^2-14H^3+\tfrac34 S_4+O(H^{7/2}+H^{3/2}\sqrt\epsilon+\epsilon),
 \\ \mathbb E u^6&=15H^3+O(H^4+\epsilon),\qquad
 \mathbb E u^8\ll H^4+\epsilon .
 \end{aligned}
~~~

## Preliminary identities

Blaschke orthogonality gives

~~~math
  \sum_{l\ge1}c_l c_{j+l}=-c_j\quad(j\ge1),\qquad
  |c_j|\le A,\qquad \sum_{j\ge1}|c_j|^b\le A^{b-1}\quad(b\ge2).
~~~

In fact $c_j^2\le A(A-\sum_{l\le j}c_l^2)$ by Cauchy–Schwarz with the shorter tail, where indices start at one. Multiply by $c_j^2$ and sum to get

~~~math
             S_4\le\tfrac A2(A^2-S_4),\qquad
             S_4\le A^3/(2+A)=4H^3+O(H^4).
~~~

This proves the stated lower bound on $D$.

We work first with $\epsilon\le H^3$. Put $a=\tanh H$, $\kappa=1-e^{-2H}$, $\alpha=\mathbb E u^2$, $v=\mathbb E r$ and $`Z=\|\delta+a/2\|_2`$. The [transition estimates (2) and identities (5)–(7)](the-transition-law-on-a-finite-graph-of-carries.md) give

~~~math
 \begin{gathered}
 R+Z^2+\mathbb E u^6\ll H^3,\qquad \mathbb E u^4\ll H^2,\qquad
 \alpha=\kappa v+R=a(1+2\mathbb E\delta)+R/(1-\kappa/2),
 \\ u-V=e^H B(L^{-1})\omega,\qquad \mathbb E(u-V)^2=e^{2H}R,
 \\ \tau=v-\alpha=\tfrac12-H+O(H^2+Z),\qquad
 \mathbb E V^2=\tau A=\alpha-e^{2H}R=H-H^2+O(H^3+HZ).
 \end{gathered}                                                       \tag{3}
~~~

In particular $\mathbb E[V(u-V)]=0$ exactly. The filter $B(L)$ is unitary on $L^2$ with adjoint $B(L^{-1})$. Its coefficients are absolutely summable at each fixed unit. All subsequent bounds are independent of that absolute sum.

Write $\sigma_t^2=\mathbb E(\eta_t^2\mid\mathcal F_t)$, $\theta_t=\mathbb E(\eta_t^3\mid\mathcal F_t)$. Computing these moments from the three digits gives

~~~math
 \begin{aligned}
 \sigma^2&=\tfrac12+\delta-u^2/2,&
        \|\sigma^2-\tau\|_2&\ll H,
 \\ \theta&=-u/2+u^3/2-3u\delta,&
        \|\theta+u/2\|_2&\ll H^{3/2},
 \\ \mathbb E\eta^4&=\tfrac12+O(H).
 \end{aligned}                                                       \tag{4}
~~~

In the second bound write $\delta=-a/2+(\delta+a/2)$ and use $`|u|\le1`$. The last estimate uses $\mathbb E(\eta^4\mid\mathcal F)=r-4u^2+6u^2r-3u^4$.

## The entropy from the nonzero digits

The exponential tilt with bias $u$ assigns probability $`r_*=(1+u^2)/2`$ to the two nonzero digits together. With $u$ fixed, the relative entropy to this tilt as a function of $r$ vanishes with its first derivative at $`r_*`$. Its second derivative in the interior is

~~~math
    \frac r{r^2-u^2}+\frac1{1-r}
       \ge 4+\frac{u^2}{r^3}.
~~~

The function $r^{-3}$ lies above its tangent at $1/2$. At every point of the segment from $`r_*`$ to $r$ the distance to $1/2$ is at most $`u^2/2+|\delta|`$. Integrating twice bounds the relative entropy to the tilt below by $(2+W)\delta^2$, where with a sufficiently large absolute constant

~~~math
                 W=(4u^2-Cu^2(u^2+|\delta|))_+ .
~~~

Boundary cases follow by continuity for $`|u|<1`$, and at $`|u|=1`$ we have $\delta=0$. By (3), $\mathbb E W=4H+O(H^2)$ and $`\|W\|_2\ll H`$. Consequently

~~~math
    \mathbb E W\delta^2
      \ge (a^2/4)\mathbb E W-a\mathbb E[W(\delta+a/2)]
      \ge H^3-O(H^4+H^2 Z).
~~~

In [the entropy inequality (8)](the-transition-law-on-a-finite-graph-of-carries.md#a-nonnegative-entropy-remainder) also keep the next term $u^8/28$ of the tilt cost. Indeed its coefficient at degree $2l$ is $1/(l(2l-1))$ by expanding the logarithms. The full series converges uniformly through both endpoints. Adding the preceding gain gives

~~~math
 \begin{aligned}
 h\ge{}&a-\tfrac12a^2+R+2Z^2+
      \tfrac16\mathbb E u^4+\tfrac1{15}\mathbb E u^6
      +\tfrac1{28}\mathbb E u^8
      \\ &+H^3-O(H^4+H^2 Z).
 \end{aligned}                                                       \tag{5}
~~~

## Two moments of the prediction

We claim

~~~math
 \begin{aligned}
 \mathbb E V^4&=3H^2-6H^3-\tfrac34 S_4+O(H^4+H^2 Z),
 \\ \mathbb E V^6&=15H^3+O(H^4).
 \end{aligned}                                                       \tag{6}
~~~

First consider any deterministic linear combination $Y$ of innovations with coefficient maximum $O(H)$ and sum of squared coefficients $O(H)$. Every partial sum has $L^b$ norm $O_b(\sqrt H)$ for fixed $b\ge1$ by the [conditional exponential bound](the-transition-law-on-a-finite-graph-of-carries.md#fourth-moments-of-the-martingale-sum). Compare its fourth or sixth moment with the same sum of independent centered normals of variance $\tau$. For finite sums replace from the latest to earliest time. At each step the sum of the other terms consists of a past partial sum and independent normals. For even $b=4,6$ and coefficient $c$, (4) and expansion give total error at this step at most a constant times

~~~math
    c^2 H^{(b-2)/2}H+|c|^3H^{(b-3)/2}\sqrt H
            +\sum_{l=4}^b |c|^l H^{(b-l)/2}.
~~~

The terms of order two and three use Cauchy–Schwarz on conditioning. Higher conditional moments are bounded. The sum of errors is $O(H^{b/2+1})$. Truncation gives the same estimates for infinite sums since the moment bounds for tails tend to zero. This proves the sixth moment in (6) using (3), and gives a fourth moment comparison with error $O(H^3)$ also for sums and differences of two such combinations.

For the more precise fourth moment take $s=t-j$ and $Y_j=\sum_{l\ge1}c_{j+l}\eta_{s-l}$. Relative to $3(\tau A)^2$, chronological addition of $c_j\eta_s$ gives the exact total correction

~~~math
 \sum_{j\ge1}\left(
  6c_j^2\mathbb E[Y_j^2(\sigma_s^2-\tau)]
    +4c_j^3\mathbb E[Y_j\theta_s]
    +c_j^4(\mathbb E\eta^4-3\tau^2)\right).
~~~

Indeed $\mathbb E Y_j^2$ agrees with its Gaussian value by martingale orthogonality. One may first sum finitely and then take the limit by the preceding bounds.

We have $\mathbb E Y_j V_s=-\tau c_j$. The fourth moment comparison applied to $Y_j,V_s$ and their sum and difference gives $`\mathop{\mathrm{Cov}}(Y_j^2,V_s^2)=2\tau^2 c_j^2+O(H^3)`$. This still holds with $u_s^2$ replacing $V_s^2$, since

~~~math
 \mathbb E[Y_j^2|u_s^2-V_s^2|]
   \le \|Y_j\|_8^2\|u_s+V_s\|_4\|u_s-V_s\|_2\ll H^3 .
~~~

The product of means changes by $O(H^4)$ by (3). Thus (3)–(4) give

~~~math
 \begin{aligned}
 \mathbb E[Y_j^2(\sigma_s^2-\tau)]
              &=-\tfrac14c_j^2+O(H^3+HZ),
 \\ \mathbb E[Y_j\theta_s]&=\tfrac14c_j+O(H^2),
 \\ \mathbb E\eta^4-3\tau^2&=-\tfrac14+O(H).
 \end{aligned}
~~~

In the first line the covariance with $\delta_s$ costs $O(HZ)$ and in the second the replacement of $u_s$ by $V_s$ costs $O(H^2)$. The coefficients of $S_4$ sum to $-3/2+1-1/4=-3/4$. Expanding $3(\tau A)^2$ proves (6).

Convexity gives $\mathbb E u^6\ge\mathbb E V^6-O(H^4)$ by $`\|V^5\|_2\ll H^{5/2}`$ and (3). For the fourth moment the linear term is essential. Orthogonality in (3) and measurability of $\omega_t$ give

~~~math
 \begin{aligned}
 \mathbb E u^4&\ge\mathbb E V^4+4\mathbb E[V^3(u-V)],
 \\ \mathbb E[V^3(u-V)]
   &=\mathbb E[(V^3-3\tau A V)(u-V)]
    =e^H\mathbb E[T\omega] .
 \end{aligned}
~~~

For $b=4,6$ keep the nonnegative remainders $G_b=\mathbb E[u^b-V^b-bV^{b-1}(u-V)]$. Put $G=G_4/6+G_6/15+\mathbb E u^8/28$. Inserting (6) into (5) and using $a=H-H^3/3+O(H^5)$ yields

~~~math
     h\ge H+D+R+2Z^2+G+\tfrac23e^H\mathbb E[T\omega]
                                    -O(H^4+H^2 Z).                   \tag{7}
~~~

## Bounds for sums over distinct times

To estimate $T$ we use polynomials of the innovations involving distinct times. Write $\chi_s=\eta_s^2-\sigma_s^2$. Both $\eta_s$ and $\chi_s$ are bounded, have conditional mean zero given $\mathcal F_s$, and are measurable at $s+1$. Their conditional cross moment is $\theta_s$.

For fixed degree $1\le l\le3$ consider a sum $F$ over strictly increasing times $s_1<\cdots<s_l$ with deterministic coefficient array $d$ and one factor $\eta_{s_i}$ or $\chi_{s_i}$ at each time, of fixed type for each position. Write $`|d|_2`$ for the Euclidean norm over increasing lists. Then

~~~math
 \begin{aligned}
 \|F\|_4&\ll |d|_2,
 \\ \mathbb E F^2&=(\tau^l+O(H))|d|_2^2
                       &&\text{if all factors are innovations } \eta .
 \end{aligned}                                                       \tag{8}
~~~

For the first assertion, a sum of bounded martingale differences multiplied by predictable factors $F_s$ has fourth norm at most $`C(\sum_s\|F_s\|_4^2)^{1/2}`$ for a fixed bound on the differences. Indeed for a partial sum $Y$ and next term $F_s\zeta_s$ the fourth moment increases by at most

~~~math
      C(\|Y\|_4^2\|F_s\|_4^2+\|Y\|_4\|F_s\|_4^3+\|F_s\|_4^4)
          \le C'(\|Y\|_4^2\|F_s\|_4^2+\|F_s\|_4^4).
~~~

The linear term vanishes on conditioning, so $`\|Y+F_s\zeta_s\|_4^2\le\|Y\|_4^2+C''\|F_s\|_4^2`$. Grouping by the latest time and inducting on $l$ proves the first line of (8). For the second line, different latest times are orthogonal. When the latest times coincide, replacing the conditional second moment by $\tau$ costs $`O(H)\|F_s\|_4^2`$ by (4). Sum and induct on the remaining degree.

We also need the cross estimate for a degree-three sum $F$ of innovations and a degree-two sum $G$ with one $\chi$ and one $\eta$, with coefficient arrays $d,f$ respectively,

~~~math
                    |\mathbb E FG|\ll\sqrt H\, |d|_2 |f|_2 .          \tag{9}
~~~

Pair the latest times. When the last factor of $G$ is $\chi$, the conditional cross moment has second norm $O(\sqrt H)$ by (4). The remaining two past sums have fourth norms bounded by (8) for their coefficient slices. Sum their products using Cauchy–Schwarz in the latest time. When the last factor of $G$ is $\eta$, replace $\sigma_s^2$ by $\tau$ at total cost $`O(H)|d|_2|f|_2`$. The remaining pairing is between a degree-two sum of innovations and a degree-one sum of $\chi$. Pair their latest times as in the first case. This proves (9). All these estimates pass from finite arrays to square-summable arrays by (8).

## Projecting the distinct-time cubic

The bound needed in (7) is

~~~math
              \boxed{\|T\|_2^2\le 6H^3-\tfrac98 S_4+O(H^4)
                                      =9D+O(H^4).}                    \tag{10}
~~~

First let $W_t^{(3)}$ be the part of $V_t^3$ on three distinct times, counting all six permutations. Put $T_t^{(3)}=P_t B(L)W_t^{(3)}$. Any product involving a time at or after $t$ vanishes on conditioning by its latest innovation. Hence $T_t^{(3)}$ has tensor of coefficients given, before deleting repeated indices, by

~~~math
    \sum_{j\ge0} b_j C_j^{\otimes3},\qquad
    C_j=(c_{j+l})_{l\ge1},\qquad K_{ij}=\langle C_i,C_j\rangle .
~~~

Indeed at time $t+j$ an innovation at $t-l$ has coefficient $c_{j+l}$. The squared Euclidean norm $N$ of this full tensor satisfies

~~~math
 \begin{aligned}
    N&=b_0^2\left(A^3-2S_4+
                       \sum_{i,j\ge1}c_i c_j K_{ij}^3\right),
    \\ 4\sum_{i,j\ge1}c_i c_j K_{ij}^3
       &\le\sum_{i,j\ge1}(K_{i-1,j-1}^4-K_{ij}^4)=A^4+2S_4 .
 \end{aligned}
~~~

Here $K_{00}=A$, $K_{0j}=-c_j$ for $j\ge1$, and $K_{i-1,j-1}=K_{ij}+c_i c_j$. Convexity of the fourth power gives the inequality. The sum telescopes since the coefficients decay exponentially at each fixed unit. Consequently

~~~math
     N\le 8H^3-\tfrac32 S_4+O(H^4).
~~~

After deleting repeats and collecting permutations the squared norm over increasing lists is at most $6N$. Thus (8) and $\tau=1/2+O(H)$ give (10) for $T^{(3)}$.

## The repeated times

For readability, in this section write $\eta_i',\chi_i',\sigma_i'$ for the variables at time $t-i$. The remaining part $\mathcal J_t=V_t^3-3\tau A V_t-W_t^{(3)}$ is

~~~math
 \begin{aligned}
 \mathcal J_t &= J_1+J_2+J_3,
 \\ J_1&=3\sum_{i\ne j} c_i^2 c_j\chi_i'\eta_j',
 \\ J_2&=3\sum_i c_i^2((\sigma_i')^2-\tau)(V_t-c_i\eta_i'),
 \\ J_3&=\sum_i c_i^3((\eta_i')^3-3\tau\eta_i').
 \end{aligned}
~~~

All indices in these sums are positive. We have

~~~math
 \|J_1\|_2\ll H^2,\qquad
 \|J_2\|_2\ll H^2,\quad \|J_2\|_{4/3}\ll H^{5/2},\qquad
 \|J_3\|_2\ll H^{5/2}.                                                 \tag{11}
~~~

For $J_1$, split by the two time orders and use (8), with coefficient norms $O(\sqrt{A S_4})$. For $J_2$, the variance deviation has second norm $O(H)$ and fourth norm $O(\sqrt H)$ by boundedness. Use Hölder with the fourth norm $O(\sqrt H)$ of the linear factor and sum $c_i^2$. For $J_3$ the conditional means contribute $`O(\sqrt H\sum_i|c_i|^3)`$ by (4). The remaining martingale differences contribute $O((\sum_i c_i^6)^{1/2})$ by orthogonality.

Equation (11) gives $`\|P_t B(L)\mathcal J_t\|_2^2=O(H^4)`$. For the cross term we move the filter to the distinct-time polynomial by the identity

~~~math
 \mathbb E[T_t^{(3)} P_t B(L)\mathcal J_t]
         =\mathbb E[(B(L^{-1})T_t^{(3)})\mathcal J_t].
~~~

The inverse filter preserves the Euclidean norm of the coefficient array of the cubic. Indeed extend the array by zero to all increasing triples of integer times. Shifting all three times by one is a bilateral shift on each set of triples with the same two gaps. Its filter with symbol $B$ or its reverse is unitary by the identity $`|B|=1`$ on the circle. Absolute summability at the fixed unit and (8) identify this action on arrays with filtering the random variables. In particular the filtered cubic still has only distinct times, coefficient norm $O(H^{3/2})$ and fourth norm $O(H^{3/2})$.

Pair the filtered cubic with $J_1$ by (9), gaining the extra factor $\sqrt H$. Pair it with $J_2$ by Hölder with exponents $4,4/3$ and with $J_3$ by Cauchy–Schwarz. Each pairing is $O(H^4)$ by (11), proving (10).

## Completing the square

From (7) we obtain

~~~math
 h\ge H+\|\omega+e^H T/3\|_2^2+Z^2+G+
                   D-\tfrac19 e^{2H}\|T\|_2^2-O(H^4),
~~~

absorbing the error $O(H^2 Z)$ into one copy of $Z^2$ and $O(H^4)$. The difference $`D-e^{2H}\|T\|_2^2/9`$ is at least $-O(H^4)$ by (10). This proves (1) since the case $h>H+H^3$ is immediate. For $h\le H+\epsilon$ with $0\le\epsilon\le H^3$ it also proves the first line of (2) and

~~~math
               \left|D-\tfrac19 e^{2H}\|T\|_2^2\right|
                                      \ll H^4+\epsilon .
~~~

Take square roots and use the triangle inequality to obtain the second line of (2). We also get $G\ll H^4+\epsilon$, which proves the sixth and eighth moment estimates using (6) and the bound on the linear term in the sixth power. In the fourth power we have

~~~math
 \begin{aligned}
 4e^H\mathbb E[T\omega]
    &=-\tfrac43 e^{2H}\|T\|_2^2+O(H^{3/2}(H^2+\sqrt\epsilon))
    \\ &=-12D+O(H^{7/2}+H^{3/2}\sqrt\epsilon+\epsilon).
 \end{aligned}
~~~

Adding this and $G_4$ to the first line of (6) gives the claimed fourth moment since $Z\ll H^2+\sqrt\epsilon$.

For $H^3\le\epsilon\le H^2$, the transition theorem already gives $R+Z^2\ll\epsilon$ and the moment estimates to the stated precision, using $u^8\le u^6$. The bounded martingale moments give $`\|T\|_2\ll H^{3/2}`$ by unitarity and contraction under conditioning. This covers the remaining range.

## Consequences for graphs and finite returns

On any irreducible finite graph in the order with the three weighted moves $x\mapsto\beta x+c$ and positive Perron root $\lambda$, the [stationary Perron process](the-transition-law-on-a-finite-graph-of-carries.md#which-process-to-use-on-a-graph) has cost $h=-\ln\lambda$. Thus (1)–(2) apply directly.

For a fixed $\beta$ take the graph on all states visited by paths of length $m$ from zero to zero. It is strongly connected since each such state can be reached from zero and can reach zero. The return probability $p_m$ of the original independent digits satisfies $p_m\le\lambda^m$ by concatenating returns. Thus for every $m\ge1$,

~~~math
              -\tfrac1m\ln p_m\ge H-O(H^4).
~~~

Conversely $p_m$ is the collision probability of two independent fair binary words. The log of their individual support size is at most $mH+O_\beta(\ln(m+1))$ by the [embedding count](the-pressure-loss-at-every-cut-of-a-sparse-return.md#a-finite-bound-on-mutual-information). Cauchy–Schwarz therefore gives graphs with cost at most $H+\epsilon$ for every $\epsilon>0$ at each fixed unit.

At the [selected prime graph](the-perron-root-on-the-states-of-returning-words.md#a-much-smaller-graph-at-the-selected-prime) under failure of uniform growth, every edge lifts into the order and the upper error is $O(H^2/j)$. On any subsequence with $jH\to\infty$, (2) consequently gives $R=D+o(H^3)$ there. The available estimates allow other rates of decrease of $H$. A uniform positive lower bound on the cost of the selected graphs remains open.
