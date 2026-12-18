# The whole entropy curve from divisors of one short polynomial

Take a prime $p$, $Q=\ln p$, $n=\lceil\log_2 p\rceil$ and $x\in\mathbb F_p^\times$. For independent fair bits put
~~~math
  Y_j=\sum_{0\le i\lt j}B_i x^i,\qquad
  s_j=\mathsf H(Y_j),\quad i_j=s_j-s_{j-1},\quad
  S_j=\ln|\mathop{\mathrm{supp}}Y_j|,\qquad s_0=0 .
~~~
Entropy is in nats. Write $a=s_n$. No exceptional primes or order restrictions are needed for the following estimate.

**Theorem.** Suppose $p$ is sufficiently large and $a\le c n$ for a sufficiently small absolute $c>0$. Put $k=\lfloor n/10\rfloor$, $m=4k$. One can choose a monic integer polynomial $F$ using only $p,x$ and widths below $n$, with
~~~math
   F(x)=0\bmod p,\qquad |F(0)|=1,\qquad
         \deg F+\ln T_F(k)\ll a .                                      \tag{1}
~~~
Here $T_F(k)$ is the volume of the first $k$ coefficient shifts and $H_F=\ln M(F)$ is log Mahler measure. For monic divisors $R$ of $F$ in $\mathbb Z[T]$ with $R(x)=0\bmod p$, form the lines
~~~math
       L_R(v)=\ln T_R(m)+(v-m-\deg R)H_R,\qquad
       B(v)=\min\left(Q,\min_R L_R(v)\right).
~~~
Then **simultaneously for all integers $v\ge n$**,
~~~math
 \begin{aligned}
    |s_v-B(v)|&\ll a\big(1+\ln(v/n)\big),
    \\ |S_v-B(v)|&\ll a\big(1+\ln(v/a)\big).
 \end{aligned}                                                         \tag{2}
~~~
The same estimates hold if the divisors in this minimum are restricted to a single chain under divisibility. For that version the chain can be selected using later widths. All constants are absolute. If $F$ has at most $b$ noncyclotomic irreducible factors counted with multiplicity, the chain has at most $b$ distinct positive slopes. In particular an additional positive slope costs an additional noncyclotomic factor.

In the Abel estimate below, this count interpolates between the constants $4\sqrt2$ and $16/3$. The estimates allow the initial rate $a/n$ to tend to zero. Proving that it stays positive at eligible multipliers is still open.

## A determinant estimate uniform over the horizon

Use the modular relation lattice $\Lambda_j$ of integer vectors of length $j$ whose polynomial vanishes at $x$ modulo $p$. At every width use the same sufficiently large absolute constant $w$. Set
~~~math
   P_j=\min_{M\subseteq\Lambda_j}
                \big(\ln\det M+w(j-\mathop{\mathrm{rank}}M)\big),
                 \qquad P_0=0 .
~~~
Use a minimizing sublattice $M_j$ of greatest rank. It is primitive in $\Lambda_j$. Denote its real span by $U_j$, its codimension by $k_j$ and the projection off $U_j$ by $\Pi_j$. The two zero padding maps send $U_{j-1}$ into $U_j$ by the [variational comparison](the-fourth-moment-law-at-arbitrary-slow-prime-multipliers.md#a-sequence-of-projections). Taking the full lattice or a padded minimizer gives $P_j\le Q$ and $P_j-P_{j-1}\le w$. We show that at **every** horizon $N$
~~~math
  0\le P_N-s_N\ll\sum_{j\le N}i_j^2,\qquad
       \max_{j\le N}k_j\ll\sum_{j\le N} i_j^2 .                         \tag{3}
~~~
In particular both right sides are $O(a)$ even as $N\to\infty$. Indeed the increments are decreasing by data processing and have sum $Q$ by Fourier convergence to uniform at fixed $p$. Thus the first $n$ squares cost at most $(\ln2)a$ and the later ones at most $i_n Q\le aQ/n$.

Here is the extra rank observation for (3). Once $U_j$ is nonzero, its last coordinate functional is nonzero. Otherwise $M_j$ without the last coordinate is a lattice in $\Lambda_{j-1}$. Its objective at $j-1$ is $P_j-w\le P_{j-1}$. By optimality and padding we would have $U_j$ equal to the right padding of $U_{j-1}$, contradicting inclusion of the other padding as well. The two copies of a nonzero subspace span at least one dimension more, by considering the highest nonzero coordinate. The same reasoning applies to the first coordinate since $x\ne0$.

Let $\iota$ denote padding on the right and put
~~~math
        W_j=(\iota^{-1}U_j)\cap U_{j-1}^\perp.
~~~
While $U_j=0$ we have $W_j=0$ and $k_j=j$. At the first nonzero width and thereafter the observation just proved gives
~~~math
            \dim W_j=k_{j-1}-k_j .
~~~
Consequently if $h=\max_{j\le N}k_j$, then $k_N+\sum_{j\le N}\dim W_j=h$, including when all spans are zero.

Write $Z_j=\Pi_j(B_0,\ldots,B_{j-1})$ and $\widetilde i_j=\mathsf I(B_{j-1};Y_j,Z_j)$. The [conditional entropy identity and Gaussian estimate in the proof of (8)](the-fourth-moment-law-at-arbitrary-slow-prime-multipliers.md#the-entropy-cost-of-a-changing-projection) give
~~~math
          0\le\sum_{j\le N}(\widetilde i_j-i_j)
               \ll e^{-w}\left(k_N+\sum_{j\le N}\dim W_j\right)
                 = e^{-w}O(h).                                         \tag{4}
~~~
Indeed the remaining uncertainty of $Z_N$ given $Y_N$ costs $O(e^{-w}k_N)$ and the loss on passing from each projection to the next costs $O(e^{-w}\dim W_j)$. The constants are uniform for large $w$. The first $h$ augmented increments are all $\ln2$. Therefore
~~~math
   h(\ln2)^2\le\sum_{j\le N}\widetilde i_j^2
       \le\sum_{j\le N}i_j^2+O(e^{-w}h).
~~~
Fix $w$ large enough to absorb the last term. This gives the second estimate in (3).

For completeness, the [lattice entropy upper bound (9)](the-fourth-moment-law-at-arbitrary-slow-prime-multipliers.md#an-entropy-upper-bound-by-a-lattice-determinant) gives $s_N\le P_N$. At a width with $k_j=k_{j-1}$ and $\widetilde i_j\le1/4$, set $\rho_j=(\Pi_j)_{j-1,j-1}$. The [end coordinate argument](the-fourth-moment-law-at-arbitrary-slow-prime-multipliers.md#predicting-each-end-sign) gives
~~~math
      P_j-P_{j-1}=-\tfrac12\ln(1-\rho_j)
                \le\widetilde i_j+O(\widetilde i_j^2).
~~~
In fact the last coordinate takes value one on some vector of $M_j$ by a binary ambiguity in the augmented observation, its kernel there is the padded $M_{j-1}$, and linear prediction gives $\rho_j\le2\widetilde i_j$. There are at most $2h$ changes of codimension and at most $16\sum\widetilde i_j^2$ large augmented increments. Use $P_j-P_{j-1}\le w$ there. Summation with (4) proves (3).

## The divisors that can occur

Call a width $j$ regular if $U_j\ne0$ and $k_{j+1}=k_j$. Only $O(a)$ widths are irregular by (3) and the variation bound for $k_j$. At a regular width with $k_j>0$, $M_j$ is saturated even in $\mathbb Z^j$. Its index in its saturation divides $p$ by primitivity in $\Lambda_j$ and the index $p$ of $\Lambda_j$. Also $\ln\det M_j=P_j-wk_j<Q$ and the saturation has determinant at least one.

By the [consecutive shift lemma](a-positive-power-of-the-width-per-degree-in-ordinary-binary-growth.md#a-span-generated-by-consecutive-shifts), $U_j$ is spanned by the first $j-k_j$ shifts of a primitive polynomial $G_j$ of degree at most $k_j$. Indeed the two padded copies span exactly one dimension more. The nonzero end functionals give degree exactly $k_j$ and nonzero constant coefficient. Choose positive leading coefficient. Gauss's lemma and saturation give an integer basis of $M_j$ from these shifts. In particular
~~~math
      G_j(x)=0\bmod p,\qquad
      P_j=w k_j+\ln T_{G_j}(j-k_j).                                    \tag{5}
~~~
If $j'>j$ is another such width, $G_{j'}$ divides $G_j$ by padding on the right and then Gauss's lemma. At a width of codimension zero $M_j=\Lambda_j$ and $P_j=Q$.

Choose a regular width $u$ in $[n/2,2n/3]$. This is possible for $c$ small since there are only $O(a)$ exceptions. Here $P_u\le s_u+O(a)=O(a)<Q$ and $k_u\ll a$, so (5) applies. Set $F=G_u$. Since $u-k_u\ge k$ and shift volumes of integer polynomials increase weakly, we have (1). Also
~~~math
                H_F\le\ln T_F(k)/k\ll a/n<\ln2,
~~~
forcing leading coefficient one and constant coefficient $\pm1$. Decrease $c$ so that $k\ge4\deg F$.

## Uniform approximation by the lines

For $v\ge n$ and any of the stated divisors $R$ of degree $r$, the shifts of $R$ are admissible at width $v$. The [Gram estimate (2) for factors](the-gram-increments-of-every-factor-from-one-short-block.md) gives
~~~math
    0\le\ln T_R(v-r)-L_R(v)
        \ll a\ln((v-r)/m)\ll a(1+\ln(v/n)).                            \tag{6}
~~~
Hence $s_v\le P_v\le B(v)+O(a(1+\ln(v/n)))$, since $wr\ll a$. This upper bound works for any subfamily. At a regular width $v\ge n$, (5) and (6) give $P_v\ge B(v)$ even using only the chain consisting of $F$ and all later regular polynomials of positive codimension. Indeed one such divisor realizes (5), or $P_v=Q$. Thus $s_v\ge B(v)-O(a)$ by (3). For an irregular width move forward to the next regular width. There are only $O(a)$ steps, $B$ is nondecreasing, and $s_j$ increases by at most $\ln2$ per step. This proves the first assertion of (2).

For the second, use $S_v\ge s_v$ and $S_v\le Q$. By the [projected volume bound in the proof of (11)](the-gram-increments-of-every-factor-from-one-short-block.md#an-application-at-every-prime), for each divisor
~~~math
          S_v\le\ln T_R(v-r)+r\ln2+\tfrac12\ln\binom vr.
~~~
Use (6) and $r\ll a$ to conclude (2). Finally $H$ is additive on products and vanishes on cyclotomic factors. Along the decreasing chain every strict drop of a positive slope removes at least one noncyclotomic factor, by Kronecker's theorem. This proves the slope count.

## A lower bound for the Abel transform with a bounded number of slopes

Use signs $X_i=2B_i-1$ and let $D_j$ be the expected square of the conditional covariance of $X_0,X_j$ given $Y_{j+1}$. As in the [fourth moment law](the-fourth-moment-law-at-arbitrary-slow-prime-multipliers.md), one may also count zero on tables where a row or column has conditional mass below $1/16$. Define
~~~math
    \mathcal A_\epsilon(p,x)
        =\frac{2Q-\sum_{j\ge1}jD_j\exp(-\epsilon^2 j/Q)}{Q\epsilon}.
~~~

**Abel bound.** Along any sequence $\epsilon\downarrow0$ with $\mathcal A_\epsilon$ bounded above, (1) eventually applies. If the chain in (2) has at most $b$ distinct positive slopes, for a fixed integer $b\ge1$, then
~~~math
      \liminf\mathcal A_\epsilon\ \ge
             \ \frac{16}{3\sqrt{1-(2b+1)^{-2}}}.                         \tag{7}
~~~
In particular the lower bounds for one and two slopes are respectively $4\sqrt2$ and $40/(3\sqrt6)$. The unrestricted lower bound is $16/3$.

**Proof.** The [deficit comparison (4)](the-fourth-moment-law-at-arbitrary-slow-prime-multipliers.md#the-averaged-fourth-moment-law) gives $\sum i_j^2=O(Q\epsilon)$, since removing the exponential weight only decreases the deficit. Thus $Q\to\infty$ and $a=O(Q\sqrt\epsilon)$ by Cauchy–Schwarz. Put $t_j=j\epsilon/Q$ and interpolate $s_j/Q$ linearly on this mesh. These concave increasing functions take values in $[0,1]$ and their derivatives $i_j/\epsilon$ on the intervals ending at $t_j$ have bounded squared integral. Take a subsequence approaching the liminf and converging locally uniformly to a function $f$ with $f(0)=0$. Compactness follows from Cauchy–Schwarz. The derivatives converge almost everywhere to $u=f'$ by squeezing between secant slopes at differentiability points.

In fact $\int_0^\infty u=1$. To see tightness, use [identity (13)](the-fourth-moment-law-at-arbitrary-slow-prime-multipliers.md#the-abel-lower-bound) with
~~~math
      v_j=j e^{-\epsilon^2 j/Q}-(j-1)e^{-\epsilon^2(j-1)/Q}.
~~~
The terms of the numerator are $2(1-v_j)i_j+v_j L_j'$ where $0\le L_j'\le2i_j$ is the covariance tail deficit there. Each term is nonnegative. Beyond $t_j\ge T$ for any fixed $T\ge1$, $v_j\le1-(2T-o(1))\epsilon$ by the derivative of $z e^{-\epsilon^2 z/Q}$. Thus each such term is at least $(4T-o(1))\epsilon i_j$, also if $v_j<0$. This bounds the limiting tail mass by $O(1/T)$. The mass near zero is $O(\sqrt\delta)$ through $t=\delta$ by Cauchy–Schwarz. The total before taking limits is one.

On every compact subinterval of $(0,\infty)$ the bounds (2) show that the scaled chain minimum $B(tQ/\epsilon)/Q$ converges to $f(t)$. Indeed $\sqrt\epsilon\ln(1/\epsilon)\to0$ and the slopes before scaling are bounded by $H_F\ll a/n$. The scaled minima are concave and have at most $b$ positive slopes each. Their derivatives also converge at differentiability points of $f$ by the same secant argument, allowing either one-sided derivative at a corner. Thus $u$ has at most $b$ distinct positive values almost everywhere. Otherwise choose $b+1$ differentiability points with separated positive derivatives and use convergence at those finitely many points.

The [averaged fourth moment law (7)](the-fourth-moment-law-at-arbitrary-slow-prime-multipliers.md#the-averaged-fourth-moment-law) gives $\sum |L_j'-4i_j^2|=o(Q\epsilon)$ on any such compact subinterval. Using $v_j=1-2\epsilon t_j+o(\epsilon)$ there, and dropping the nonnegative terms outside, yields
~~~math
      \liminf\mathcal A_\epsilon\ \ge
                   \ 4\int_0^\infty (u(t)^2+t u(t))\,dt .                 \tag{8}
~~~
One can first integrate on $[\delta,T]$ where concavity bounds the derivatives uniformly by $2/\delta$, and then exhaust the half-line.

Let $V$ be the set of positive levels together with zero. For $z>0$, complete the square using the mass one constraint. The right side of (8) is at least
~~~math
     8z-8\int_0^z \big(y^2-\mathop{\mathrm{dist}}(y,V)^2\big)\,dy .
~~~
Indeed use $y=z-t/2$ on $[0,2z]$ and nonnegativity of $u^2+(t-2z)u$ later. On $[0,z]$ the cell nearest zero of length $\ell_0$ costs $\ell_0^3/3$ in the squared distance integral. Each other cell of length $\ell_i$ costs at least $\ell_i^3/12$ by centering. At fixed total length $z$ their sum is minimized when each of the $b$ other lengths equals $2\ell_0$, allowing empty cells in the inequality. The integral of squared distance is therefore at least $z^3/(3(2b+1)^2)$. Optimizing at $z=(1-(2b+1)^{-2})^{-1/2}$ proves (7).

## What would attaining the unrestricted lower bound require?

Suppose $\mathcal A_\epsilon\to16/3$. Without any bound on the number of slopes, the same compactness and integral argument still gives (8). Taking $z=1$ in the square completion without restricting the values of $u$ forces
~~~math
           u(t)=(1-t/2)_+,\qquad
           f(t)=t-t^2/4\quad(0\le t\le2),\qquad f(t)=1\quad(t\ge2).
~~~
Uniqueness gives convergence of the entire sequence. Fix any finite list $0<t_1<\cdots<t_l<2$. At $v=t_iQ/\epsilon$ choose an active divisor $R_i$ of the chain. The cap is inactive for small $\epsilon$. Both the values and the slopes at these points converge after scaling, so
~~~math
      H_{R_i}/\epsilon\longrightarrow 1-t_i/2,\qquad
      \frac{\ln T_{R_i}(m)}{Q}\longrightarrow t_i^2/4 .                 \tag{9}
~~~
Indeed $m+\deg R_i=O(Q)$, and the limiting intercept is $f(t_i)-t_i f'(t_i)$. The slopes are strictly ordered for small $\epsilon$, hence $R_{i+1}$ divides $R_i$, with log measure of the quotient asymptotic to $\epsilon(t_{i+1}-t_i)/2$. Thus a sequence attaining $16/3$ would have to produce arbitrarily long chains with prescribed changes in both log measure and determinant. At the same width $m$ the full polynomial has $\ln T_F(m)\le4\ln T_F(k)=o(Q)$ by concavity.

## Why the irreducible case still decides uniform growth

Call $x$ eligible if its order is at least $n$. For each sufficiently large prime keep only the eligible $x$ with $a\le cn$ for which $F$ in (1), chosen at the first regular $u\in[n/2,2n/3]$, is irreducible and noncyclotomic. Take the minimum over an empty set to be infinity. Then
~~~math
 \lim_{\epsilon\downarrow0}\liminf_{p\to\infty}
           \min_{x\ \mathrm{kept}}\mathcal A_\epsilon(p,x)
    =\begin{cases}
         +\infty &\text{under uniform exponential subset growth},
         \\ 4\sqrt2 &\text{if this growth fails}.
      \end{cases}                                                       \tag{10}
~~~
Here uniform exponential growth means $S_n\ge\delta n$ at every sufficiently large prime and every eligible multiplier for some absolute $\delta>0$.

Indeed, under uniform growth the [support and largest-atom comparison](the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) gives $a\gg n$, so the deficit comparison forces divergence. For the other case, (7) gives the lower bound. Use the [reductions attaining the Abel upper bound](the-fourth-moment-law-at-arbitrary-slow-prime-multipliers.md#reductions-attaining-the-upper-bounds). Under failure of uniform growth they choose, for every small $\epsilon$, a fixed nontorsion unit $\alpha$ with $H=\ln M(\alpha)\in[\epsilon/\sqrt2,\epsilon/\sqrt2+\epsilon^2)$, followed by arbitrarily large eligible reducing primes. These achieve $4\sqrt2+o(1)$ in the indicated limits. We verify that the primes may be taken large enough that $F$ is precisely the minimal polynomial $P$ of $\alpha$.

Write $d=\deg P$. The [power basis Gram bound (2)](a-gram-determinant-upper-bound-on-the-first-bit-loss.md#the-two-gram-matrices) gives $\ln T_P(v)\le vH+O_\alpha(\ln(v+2))$. The shifts of $P$ are admissible once the width exceeds $d$. Hence $a\le P_n\le nH+O_\alpha(\ln n)$ and (1) applies. At some fixed width $j_0>d$ the same shifts have objective strictly below $wj_0$, since $H<w$. Thus $U_{j_0}\ne0$ and $k_u\le j_0$ once $u>j_0$.

The shift matrix of $P$ into width $u$ has operator norm at most $\max_{|z|=1}|P(z)|$ by Parseval. Projecting its columns by $\Pi_u$ gives
~~~math
       \sum_{0\le i\lt u-d}\|\Pi_u(T^iP)\|^2
                    \le k_u\max_{|z|=1}|P(z)|^2=O_\alpha(1).
~~~
Every nonzero projection of a relation has norm greater than $e^w$ by the [projected lattice determinant bound](the-fourth-moment-law-at-arbitrary-slow-prime-multipliers.md#a-sequence-of-projections). Thus for large $u$ at least one shift belongs to $U_u$. This implies $F\mid T^iP$. Since $F$ is nonconstant and $F(0)\ne0$, irreducibility of $P$ gives $F=P$. This proves (10).

A strict increase of the constant in (10) along an unbounded sequence of $1/\epsilon$ would prove uniform growth. The additional conditions (9) concern the smaller unrestricted constant. Ruling out those chains alone would still leave the irreducible case.
