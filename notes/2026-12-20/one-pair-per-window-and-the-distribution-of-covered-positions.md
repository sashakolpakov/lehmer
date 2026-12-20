# One pair per window and the distribution of covered positions

The [sumset criterion for ordinary returns](the-sum-of-a-returning-list-and-a-set-of-positions.md#testing-only-a-sparse-set-of-lengths) allows arbitrary sets of shifts. By sampling the two sides in pairs from common windows, we can use **only consecutive shifts**, with no restriction on the angles of any algebraic conjugates. The procedure still tests the growth of ordinary binary subset sums.

## A test using one interval

Take an $m$-bit prime $p$ and $x$ of order at least $m$ modulo $p$. Positions are in $\mathbb Z/m\mathbb Z$. Evaluate powers of $x$ at their representatives in $[0,m)$. Put $B=[0,b)$ for an integer $4\le b\le m$ and $j=\lceil m/b\rceil$.

1. Choose $j$ independent uniform positions $Y_i$.
2. In each window $Y_i+B$ choose two independent uniform positions $L_i,R_i$, independently between windows. Repetitions are allowed.
3. Condition on equality of $\sum_i x^{L_i}$ and $\sum_i x^{R_i}$ modulo $p$.

Let $P$ be the fraction of the cycle covered by the $j$ windows. If $N$ is the number of windows covering a fresh independent uniform point, then $\Pr(N>0)=\mathbb E P$. Write $\Psi(m,p,x,b)$ for this probability.

**Theorem.** Uniform exponential growth of the ordinary binary subset sums is equivalent to

~~~math
      \boxed{\displaystyle
         \inf_{s\ge2}\liminf_{m\to\infty}
                 \inf_{p,x}\Psi(m,p,x,2^s)>0 .}                       \tag{1}
~~~

Here $s$ is integral and the inner infimum uses all eligible inputs of bit length $m$. Growth means at least $e^{cm}$ distinct sums of subsets of $1,x,\ldots,x^{m-1}$ for an absolute $c>0$ at every sufficiently large eligible input. The test uses just counting. Count returning tuples with a marked point lying in the union, then divide by $m$ times the number of returning tuples.

The [equivalent variance test](#a-variance-involving-three-counts) uses just three counts. There are two quantitative results. Let $M_i$ be the probability that two ordinary independent lists of $i$ positions, uniform with replacement without any windows, have equal sums of powers. Use $`q=\min\{i\ge1:(2i)^{2i}M_i\ge(2i)!\}`$. For all sufficiently large eligible inputs,

~~~math
             \boxed{\displaystyle
              \Psi(m,p,x,b)\gg\max\{b^{-1/2},q/(m\ln(em/q))\}.}                 \tag{2}
~~~

On the other hand, if growth fails, for each fixed $0<\theta<1$ there are inputs with $b\to\infty$ on which

~~~math
       \boxed{\begin{aligned}
           N&\Longrightarrow (1-\theta)\delta_0+
                                 \theta\,\mathrm{Pois}(1/\theta),
           \\ P&\longrightarrow\theta(1-e^{-1/\theta})
                                       \quad\text{in probability}.
       \end{aligned}}                                                  \tag{3}
~~~

Here (3) allows integer windows. We prove the dyadic restriction in (1) separately. The mixture in (3) has mean one for all $\theta$, while the hit probability can approach zero. Even a vanishing fraction of paired slots suffices in a version retaining the other slots from the original experiment.

## An exact sampling law and two lower bounds

For a uniform frequency $\xi$ modulo $p$ define

~~~math
       z_i=e^{2\pi\mathrm i\xi x^i/p},\quad
       V=\frac1m\sum_i z_i,\quad C_y=\frac1b\sum_{u=0}^{b-1} z_{y+u},
       \quad W=\frac1m\sum_y|C_y|^2,\quad D_h=\mathbb E_\xi W^h .
~~~

Indices in these sums are positions modulo $m$. Conditional on the starts, Fourier inversion gives return probability $\mathbb E_\xi\prod_i |C_{Y_i}|^2$. Thus $D_j$ is the unconditional probability of the return equation. After conditioning one can sample the starts exactly by first choosing $\xi$ with density $W^j/D_j$ relative to uniform, and then drawing all the $Y_i$ independently with probabilities

~~~math
                         p_y(\xi)=\frac{|C_y|^2}{mW}.                  \tag{4}
~~~

Zero values of $W$ have zero mass in this experiment. In particular $P$ is a function of independent choices given this frequency.

Write $w_h=D_h/D_{h-1}$, $w=w_j$, $Q=q/m$ and $T=\ln(e/Q)$. Log convexity gives $1\ge w_h\ge D_1=1/b$, the last equality using distinct powers. We show

~~~math
            \Psi\gg\max\{w,1/(bw)\},\qquad w\ll T/(bQ).               \tag{5}
~~~

First $\mathbb E N=jb/m\in[1,2]$. Given the frequency and test point the chance for one window to hit is at most $b/(mW)$ by (4), and it averages to $b/m$ over the test point. Thus

~~~math
            \mathbb E N(N-1)\le j(j-1)(b/m)^2 D_{j-1}/D_j .
~~~

The second moment bound gives $\Psi\gg w$.

Next count only those covering windows with $L_i=R_i$, writing $N_0$ for their number. Equal positions cancel. Given this cancellation in a specified window, the start is uniform independent of the remaining return. Hence

~~~math
         \mathbb E N_0=\frac j{mw},\qquad
         \mathbb E N_0(N_0-1)=\frac{j(j-1)}{m^2 w w_{j-1}}\le2\mathbb E N_0
~~~

when $j\ge2$. At $j=1$ the factorial moment is zero. This proves $\Psi\gg1/(bw)$.

The [Gaussian integration bound in the proof of (4)](the-sum-of-a-returning-list-and-a-set-of-positions.md#bounds-uniform-in-the-prime) gives $\ln\mathbb E_\xi e^{c q W}\le m/b\le j$ with absolute $c>0$. Thus $D_l\le e^j l!/(cq)^l$. Use $l=j+\lceil jT\rceil$ and $D_j\ge b^{-j}$ to get

~~~math
        w\le (D_l/D_j)^{1/(l-j)}
                  \le \frac{l}{cq}\left(\frac{e bl}{cq}\right)^{j/(l-j)}
                  \ll\frac{T}{bQ}.
~~~

Here $q\le m/2$ for large $m$ by Stirling and $M_{\lfloor m/2\rfloor}\ge1/p$. This proves (5), hence (2). Uniform growth gives $Q\gg1$ by the [dissociation argument](the-sum-of-a-returning-list-and-a-set-of-positions.md#bounds-uniform-in-the-prime), establishing one direction of (1).

## The cost of large local means

Suppose $x$ is a root modulo $p$ of the minimal polynomial of a nontorsion algebraic unit of degree $d$ and log Mahler measure $H$ along a sequence with

~~~math
      H\to0,\quad M=mH\to\infty,\quad d\ln(3m)=o(M),
           \quad (M-\ln p)_+=o(M),\quad \mathop{\mathrm{ord}}_p x\ge m.
~~~

Take $b\to\infty$, $b=o(m)$ with $\liminf bH>0$. We prove the estimate also for an experiment with $l$ free slots on each side sampled independently on the whole cycle, and $k$ windows with one pair each as before. Its return probability is

~~~math
         Z_{l,k}=\mathbb E_\xi |V|^{2l}W^k .
~~~

Write $\nu_{l,k}$ for the law of density $|V|^{2l}W^k/Z_{l,k}$. Suppose $2l/M\to t\ge0$, $k/M\to u>0$, $t+u=\theta\in(0,1)$. Then

~~~math
        \frac1M\ln Z_{l,k}\to\theta\ln\theta-\theta,\qquad
                  W\to\theta\quad\text{in }\nu_{l,k}\text{-probability}. \tag{6}
~~~

When $t>0$ we also have $|V|\to\theta$ in this law. No condition on $|V|$ is needed in the paired experiment $l=0$.

To see this, for $1\le h<b$ put $R_h=m^{-1}\sum_i z_{i+h}\bar z_i$. Then

~~~math
        W=\frac1b+\sum_{h=1}^{b-1}\frac{2(b-h)}{b^2}\Re R_h,
            \qquad |R_h-V((x^h-1)\xi)|\le2b/m .                       \tag{7}
~~~

The error is from wraparound. Each multiplier is nonzero. By the [ordinary phase count (2)](the-phases-at-a-fraction-of-the-factorial-crossing.md#a-statement-independent-of-minimization) and a union bound using $\ln m=o(M)$, for every fixed $0<a<1$,

~~~math
       \Pr_\xi\big(\max(|V|,\max_{1\le h\lt b}|R_h|)\ge a\big)
                                                  \le e^{-aM+o(M)} .
~~~

For a lower bound on $Z_{l,k}$ restrict every free slot to the first $\lfloor a m\rfloor$ positions and every window start to the first $\lfloor a m\rfloor-b+1$. This has probability $(a+o(1))^{2l+k}$. Conditional on those starts and restrictions the two sums are independent with the same law. Its support has size at most $\exp(aM+o(M))$ by the [single interval embedding bound](../2026-12-19/characters-small-on-prescribed-intervals-and-uniform-on-the-rest.md#counting-native-readings-compatible-with-a-given-total), since the coefficients are at most $l+k=O(m)$. Thus the conditional return probability is at least $\exp(-aM-o(M))$. Take $a=\theta$.

For the upper bound let $T_0=\max(|V|,W,\max_h|R_h|)$. By (7) it satisfies the same tail bound. The integrand is at most $T_0^{2l+k}$. Partition $[0,1]$ into intervals of small fixed mesh, using the upper endpoint for the power and the lower endpoint for the tail. Sending the mesh to zero gives the maximum of $\theta\ln a-a$, attained uniquely at $\theta$. Thus deviations of $T_0$ by a fixed positive amount from $\theta$ have exponentially small probability under the tilt. If $W$ is below $T_0$ by a fixed amount the integrand loses another exponential factor, as $u>0$. The same holds for $|V|$ when $t>0$. This proves (6).

## From a second moment to nearly constant windows

The main step is to show in $\nu_{l,k}$-probability that

~~~math
             \frac1m\sum_y |C_y| \to\theta .                          \tag{8}
~~~

The lower bound follows at once from (6). An upper bound requires control over the directions of the window averages, which may vary with the window and the frequency.

For a vector on the cycle use the normalized Euclidean norm $`\|\cdot\|`$. Let $C^{(r)}$ denote the window averages at length $r$, and let $\tau_h$ be translation by $h$. Formula (7) gives $`\|C^{(r)}\|^2\le T_0+1/r`$ for $1\le r\le b$. For $0<h<b$, writing $s=h/b$, we have

~~~math
           C=s C^{(h)}+(1-s)\tau_h C^{(b-h)}.
~~~

The weighted sum of the squared norms of the two vectors minus $`\|C\|^2`$ is at most $T_0+2/b-W=o_{\Pr}(1)$. This difference is also the weighted sum of their squared distances from $C$. For $0<h\le b/2$ it follows that $`\|\tau_h C^{(b-h)}-C\|=o_{\Pr}(1)`$ uniformly. Splitting the same window in the other order gives $`\|C^{(b-h)}-C\|=o_{\Pr}(1)`$. The triangle inequality therefore proves, for each fixed $K>0$,

~~~math
           \max_{|h|\le Kb}\|\tau_h C-C\|\longrightarrow0             \tag{9}
~~~

in probability, since any such shift is a bounded sum of shifts of length at most $b/2$.

Now group the starts in consecutive blocks of length $\lceil Kb\rceil$, with a possibly shorter final block. Replacing $C$ by its average on each block changes the normalized mean of the moduli by $o_{\Pr}(1)$. Indeed the mean square error on full blocks is bounded by twice the maximum squared discrepancy in (9) with $K+1$, by averaging the pairwise differences within each block. The final block costs $O(Kb/m)$.

Round the directions of the block means to a fixed $\epsilon$-net of the unit circle of size at most $C_0/\epsilon$. Thus, up to $\epsilon+o_{\Pr}(1)$, the mean of the moduli is bounded above by a maximum of

~~~math
                \frac1m\sum_y \Re(a_y C_y), \qquad |a_y|=1 ,
~~~

over at most $(C_0/\epsilon)^{m/(Kb)+1}$ deterministic choices of weights. For each choice this is $m^{-1}\sum_i\Re(c_i z_i)$ with $|c_i|\le1$. By the [critical exponential estimate (4)](the-phases-at-a-fraction-of-the-factorial-crossing.md#a-bound-for-the-exponential-moment-and-a-matching-count), the uniform frequency probability that such a test exceeds $\theta+\epsilon$ is at most $\exp(-(\theta+\epsilon)M+o(M))$.

Under $\nu_{l,k}$ restrict to $T_0\le\theta+o(1)$ with the tolerance decreasing sufficiently slowly for the probability to tend to one. By (6) the density there is at most $\exp(\theta M+o(M))$. Since $\liminf bH>0$ we may choose $K$ large enough at each fixed $\epsilon$ for the logarithm of the net size to be below $\epsilon M/2$. A union bound and then $\epsilon\downarrow0$ prove (8).

Put $`A=\{y:|C_y|\ge1/2\}`$. As the average of $|C_y|(1-|C_y|)$ tends to zero, we obtain

~~~math
       \frac{|A|}m\to\theta,\qquad
       \big\||C|^2-{\bf1}_A\big\|\to0,\qquad
       \max_{|h|\le Kb}\frac{|A\triangle(A+h)|}m\to0                   \tag{10}
~~~

in probability, the last limit by (9). When $t>0$ put $\omega=V/|V|$ where defined, and one otherwise. We also have $`\|C-\omega{\bf1}_A\|\to0`$ by expanding the square and using $m^{-1}\sum_y C_y=V$, $|V|\to\theta$ and the negligible contribution off $A$.

## The hit count and the covered fraction

First take only the windows, with $l=0$, $k=j$, $j/M\to\theta$ and $jb/m\to1$. Given the frequency, the number of windows covering $y$ has the binomial law with $j$ trials and success probability

~~~math
              p(y)=\frac{1}{mW}\sum_{v\in y-B}|C_v|^2 .
~~~

This follows from (4). By (10) and $W\to\theta$, the vector $jp(y)$ differs from $\mathbf1_A(y)/\theta$ by $o(1)$ in normalized Euclidean norm in probability. Also $\max_y jp(y)\le jb/(mW)$ remains bounded with probability tending to one. Thus for $0\le z\le1$,

~~~math
     \frac1m\sum_y(1-(1-z)p(y))^j
                  \longrightarrow 1-\theta+\theta e^{-(1-z)/\theta}
~~~

in probability. Averaging proves convergence of the count law in (3). At $z=0$ this also proves convergence of the conditional expectation of $P$ given the frequency. Changing one window changes $P$ by at most $b/m$. Thus the conditional variance is at most $j(b/m)^2=o(1)$ by independence, proving the second claim in (3).

### The order of the two limits

If growth fails, the [unit and prime realization](an-integer-in-two-consecutive-return-counts-at-square-root-log-time.md#the-exact-limiting-target) supplies units with $H\to0$. For each one there are arbitrarily large primes with an eligible reduction. First take $b$ nearest to $1/(\theta H)$. Choose the prime for each unit large enough that $b\le m^{1/3}$ and $d\ln(3m)=o(mH)$. Then $mH=o(\ln p)$, $bj/m\to1$ and $j/M\to\theta$. This proves (3).

Now suppose the infimum in (1) is positive, say at least $2c>0$. For every fixed dyadic $b$ there is a threshold $m_0(b)$ beyond which the hit probability is at least $c$ for every input. Fix $0<\tau<c$. For each unit choose the smallest power of two $b\ge1/(\tau H)$, **before** choosing its prime. Require also $m\ge m_0(b)$. On a subsequence $1/(bH)$ converges to some $\theta\in[\tau/2,\tau]$. We again have $bj/m\to1$ and $j/M\to\theta$. Hence the hit probability has limit at most $\tau$, a contradiction. This proves (1).

## With most of the slots left free

Return to $j=\lceil m/b\rceil$ and now give each side $j$ **free** slots. In addition draw $k$ independent windows with one pair each. Condition on equality of the total sums. Let $N'$ count only the free positions on the left in a fresh uniform window of length $b$. Write $\Psi'=\Pr(N'>0)$. For sufficiently large inputs with $4\le b\le m^{1/3}$ and $0\le k\le j$,

~~~math
            \Psi'\gg \max\left(b^{-2/5},\sqrt{Q/\ln(e/Q)}\right).
                                                                         \tag{11}
~~~

For every fixed $0<\eta\le1$, criterion (1) still holds with $\Psi'$ at $k=\lceil\eta j\rceil$. In particular the new law can test the consecutive cover of the free list itself.

### Proof of the lower bound

Use $v_i=Z_{i,k}/Z_{i-1,k}$, $v=v_j$, $\rho=j/m$, $\alpha=v/\rho$. Log convexity gives

~~~math
        1\ge v_i\ge (Z_{i,k}/Z_{0,k})^{1/i}\ge M_i^{1/i}\ge i/(2em)
                                            \qquad(1\le i\le m/2).
~~~

Indeed require the free lists and the paired slots to return separately, and count permutations of lists with distinct entries for $M_i$. Also $Z_{0,k}\ge b^{-k}$ by choosing equal positions in every pair.

First $\Psi'\gg1/\alpha$ by [unique matched pairs](the-sum-of-a-returning-list-and-a-set-of-positions.md#two-ways-to-hit-a-random-translate) among the free slots. A specified free match has conditional probability $1/(mv)$. Given the match its position is independent uniform and deletion leaves the corresponding law with one fewer free slot on each side. Count matches in the test window that are unique among the free positions on each side. Their number $Z$ has mean between $(1-2(j-1)/m)j^2 b/(m^2v)$ and $j^2 b/(m^2v)$, and

~~~math
          \mathbb E Z(Z-1)\le j^4(b/m^2)^2/(v_{j-1}v)\ll1/\alpha .
~~~

This proves the assertion by the second moment bound.

For a second estimate put $l=j-1$ and $u=\mathbb E_{\nu_{l,k}}W$. In the return integral, requiring two specified free left slots to lie in $y+B$ replaces $V^2$ by $(b/m)^2 C_y^2$. Take absolute values and average over $y$ to obtain

~~~math
                \mathbb E N'=jb/m,\qquad
                \mathbb E N'(N'-1)\le j(j-1)(b/m)^2u/v .
~~~

Consequently $\Psi'\gg\min(1,v/u)$. We give two bounds on $u$.

First put $r=2l+2k$ and $s=2l+k$. By (7) and the triangle inequality in $L^r$ for the uniform frequency law,

~~~math
         \|W\|_r\le\|V\|_r+1/b+2b/m\ll\|V\|_r ,
~~~

since $`\|V\|_r\ge M_l^{1/(2l)}\gg\sqrt\rho`$. Also $W\ge|V|^2$ by Jensen, so $Z_{l,k}\ge M_{l+k}$. Thus

~~~math
          \mathbb E_{\nu_{l,k}} W^s |V|^{-2l}
                 \le \frac{\mathbb E_\xi W^{r}}{Z_{l,k}}\le C^r .
~~~

The indicated law gives zero mass to $V=0$. By Hölder, $\mathbb E_{\nu_{l,k}} W^{s/(l+1)}\le C^{r/(l+1)}v^{l/(l+1)}$ since $\mathbb E_{\nu_{l,k}}|V|^2=v$. Therefore $u\ll v^{l/s}\ll v^{1/3}$, using $\ln(1/v)=O(\ln b)=o(j)$. Balancing $v^{2/3}$ and $\rho/v$ gives the first bound in (11).

Second, the relative entropy $D$ of $\nu_{l,k}$ against uniform satisfies by Jensen

~~~math
       D\le l\ln v+k\ln u-\ln Z_{l,k}
           \le Cj+j\ln^+\alpha+j\ln^+(u/\rho).
~~~

Here $\ln^+a=\max(\ln a,0)$ and $Z_{l,k}\ge(l/(2em))^l b^{-k}$. The Gaussian estimate used for (5) gives $cq u\le D+j$ by the entropy inequality. Thus

~~~math
                  u/\rho\ll\frac{\ln(e/Q)+\ln^+\alpha}{Q}.
~~~

Indeed $\ln^+(u/\rho)\le\ln(1/Q)+\ln^+(Qu/\rho)$ and we absorb the last logarithm. Using $1/\alpha$ below $\alpha=\sqrt{\ln(e/Q)/Q}$ and $\min(1,v/u)$ above this threshold gives (11).

### Computing the limit with free slots

Use (6) with $l=j$, $t>0$, $u>0$ and $bj/m\to1$. For every fixed positive integer $r$, the falling factorial of $N'$ satisfies

~~~math
       \mathbb E(N')_r=(j)_r(b/m)^r\,
             \mathbb E_{\nu_{j,k}}\left[\frac1m\sum_y(C_y/V)^r\right]
                                    \longrightarrow\theta^{1-r}.     \tag{12}
~~~

This is Fourier inversion with $r$ specified free slots. The bracket converges in probability by (10) and the common direction conclusion there. Its second absolute moment is at most $Z_{j-r,k}/Z_{j,k}\to\theta^{-2r}$, using (6) at $j-i$ for $1\le i\le r$ to get $Z_{j-i+1,k}/Z_{j-i,k}=\mathbb E_{\nu_{j-i,k}}|V|^2\to\theta^2$. Hence expectations converge. The factorial moments in (12) are those of the mixture (3), which has finite exponential moments and is determined by its moments. Bounded higher moments justify passage of each moment to a subsequential limit. Thus $N'$ converges in law to that mixture.

Set $k=\lceil\eta j\rceil$. In the preceding dyadic proof replace $1/(\tau H)$ by $(2+\eta)/(\tau H)$ to obtain $(2j+k)/M\to\theta\in[\tau/2,\tau]$ on a subsequence. The hit probability again has limit at most $\tau$. This proves the claimed equivalence by (11). For arbitrary integer windows, taking $b$ nearest to $(2+\eta)/(\theta H)$ gives the same prescribed limit for every $0<\theta<1$. By diagonal selection over fixed $\eta$ decreasing to zero this works for some $k=o(j)$ as well.

Thus one can dispense with the search over sets of shifts at the cost of pairing some slots. The rate at which the proportion of paired slots can decrease here is unspecified. A uniform positive lower bound in (1), or in the version with free slots for any fixed positive $\eta\le1$, remains open.

## A variance involving three counts

One may avoid counting unions altogether. Use only the paired experiment. Take $j+1$ windows of the same size $b$ and require the same return. Let $J$ be the probability of this return **and** of the first two windows both covering a fresh uniform point, before conditioning. Define

~~~math
       U=\frac{(m/b)^2 J-D_{j+1}}{D_j}.
~~~

This uses three probabilities accessible by counting, with one additional pair. At every sufficiently large eligible input,

~~~math
       \boxed{\displaystyle
           0\le U\le1-\frac m{jb}\Psi(m,p,x,b).}                        \tag{13}
~~~

For dyadic $b$ the resulting test is

~~~math
        \limsup_{s\to\infty}\limsup_{m\to\infty}\sup_{p,x}
                        U(m,p,x,2^s)<1 .                             \tag{14}
~~~

This strict inequality is equivalent to uniform growth.

Indeed put $G_y=b^{-1}\sum_{v\in y-B}|C_v|^2$ and write an overline for the average over $y$. Then $0\le G_y\le1$ and $\overline G=W$. Fourier inversion gives $(m/b)^2 J=\mathbb E_\xi W^{j-1}\overline{G^2}$. Thus

~~~math
         U=\mathbb E_{\nu_{0,j}}\frac{\overline{(G-W)^2}}{W},
         \qquad
         1-U=\mathbb E_{\nu_{0,j}}
                   \left(W+\frac{\overline{G(1-G)}}{W}\right).
~~~

Given the frequency and the point $y$, the chance of coverage in $j$ trials is at most $\min(1,jbG_y/(mW))$. Since $jb/m\ge1$, this is at most $(jb/m)\min(1,G_y/W)$. For every $0\le v\le1$ and $0<W\le1$ we have

~~~math
                  \min(1,v/W)\le v+v(1-v)/W.
~~~

For $v\le W$ the difference is $v(1-v/W)\ge0$, and for $v\ge W$ it is $(1-v)(v/W-1)\ge0$. Average with $v=G_y$ to obtain (13).

Under failure, (10) gives $`\|G-\mathbf1_A\|\to0`$ in probability on the selected inputs, so $U\to1-\theta$ by boundedness of the variance divided by $W$. If (14) held, for every sufficiently large fixed dyadic $b$ we could impose an upper bound $1-c$ for all $m\ge m_0(b)$ with $c>0$ independent of $b$. Use the same prime selection as in (1) with $\tau<c$. This contradicts $U\to1-\theta$. Conversely (13) and (1) give (14) under growth.

In particular (2) and (13) give a strict saving of order at least $b^{-1/2}$ at **each** size. It remains to keep the saving bounded away from zero as the size increases.
