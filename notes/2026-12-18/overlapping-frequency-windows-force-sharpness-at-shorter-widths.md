# Overlapping frequency windows force sharpness at shorter widths

At a critical width the endpoint collision test can force its own padding. An upper bound on near-maximal averages through **twice** the tested width makes sharpness descend to every fixed positive fraction of the width, and even to some widths of smaller order. This rules out a strict loss in the [local intermediate collision test](recovering-the-local-weights-of-returns-from-ordinary-binary-collisions.md) when the number of blocks grows slowly enough. We give the dependence on the errors, including at the first width selected by a tilted partition.

Let $p$ be an odd prime and $x\in\mathbb F_p^\times$. Write $\chi_\xi(y)=\exp(2\pi i\xi y/p)$, $g_i=x^i$ for integer $i$, and use uniform frequencies $\xi\in\mathbb F_p$. Put

~~~math
 \begin{aligned}
 d_i(\xi)&=1-\Re\chi_\xi(g_i),&
 D_n(\xi)&=\sum_{0\le i\lt n}d_i(\xi),&
 A_n(E)&=\{\xi:D_n(\xi)\le E\},
 \\ F_n(t)&=\mathbb E_\xi e^{t(n-D_n(\xi))},&
 Z_n(z)&=\sum_{v:\,\sum_i v_i g_i=0}z^{|v|},
          &v&\in\{0,1,-1\}^n .
 \end{aligned}
~~~

Here $|v|$ counts nonzero digits and $\Pr(A)$ means $|A|/p$ for a frequency set. Let $0<a\le1/16$, $M=aN$ and $\Lambda_n=\ln F_n(a)$. The functions $F_n$ are nondecreasing in width at nonnegative coupling by expansion in characters with nonnegative coefficients. Also

~~~math
           \ln Z_n(t/2)\le\ln F_n(t)\le\ln Z_n(t/2)+O(nt^2)
                          \qquad (0\le t\le1/2) .                    \tag{1}
~~~

This follows from Fourier inversion and comparison of $1+t\cos\theta$ with $e^{t\cos\theta}$.

## The bounds

Suppose $E,\rho\ge0$ satisfy $\Pr(A_N(E))\ge e^{-M-\rho}$. For $N\le n\le2N$ suppose we have any upper bounds

~~~math
                 \Pr(A_n(8E))\le e^{-an+\Gamma_n},
                           \qquad \Gamma_n\ge0.                     \tag{2}
~~~

We can always take $\Gamma_n=\Lambda_n+8aE$, by exponential Markov. The first result holds for a single $w$ using just $\Gamma_{2N-w}$.

## The two overlapping windows

For every $1\le w\le N$,

~~~math
 \boxed{\displaystyle
  \Pr(A_w(4E))\ge
     \frac{\Pr(A_N(E))^2}{\Pr(A_{2N-w}(8E))}
        \ge e^{-aw-2\rho-\Gamma_{2N-w}} .}                           \tag{3}
~~~

Indeed put $j=N-w$. For $\xi,\eta\in A_N(E)$ form $\zeta=\xi+x^j\eta$. The first summand has small total deficit on $[0,N)$ and the second on $[-j,w)$. Their intersection is $[0,w)$. Since $1-\Re(z_1z_2)\le2(1-\Re z_1)+2(1-\Re z_2)$ for unit complex numbers, $D_w(\zeta)\le4E$.

Fix an attained $\zeta$ and a reference pair in its fiber. As the pair varies, the difference of the first summands from the reference takes distinct values and equals the negative difference of the second summands. Its deficit is at most $4E$ on each of the two windows, hence at most $8E$ on their union $[-j,N)$. Translating the union to start at zero rescales frequencies by a unit, so the fiber size is at most $|A_{2N-w}(8E)|$. Counting pairs proves (3) in one step, even for $w=o(N)$.

A variant replaces $8E$ in the denominator by $4E/(1-\delta)$ for $0<\delta<1$, at cost a factor $\delta$ in the lower bound. For two independent uniform pairs on a fiber the expected deficit of their difference on the union is at most $4E$. This follows sitewise from $1-|\mathbb E z|^2\le2(1-\Re\mathbb E z)$ on the unit circle. Markov's inequality puts probability at least $\delta$ below the new threshold, and each difference occurs with probability at most the reciprocal of the fiber size.

### A weighted bound retaining the defect of the sum

If the available estimate uses the exponential moment, we have the sharper inequality

~~~math
 \boxed{\displaystyle
 \mathbb E_\xi\left[1_{A_w(4E)}e^{-aD_w(\xi)/2}\right]
 \ge \exp\left(-aw-2\rho-2aE-\Lambda_{2N-w}\right).}                 \tag{4}
~~~

On a fixed nonempty fiber choose a uniform pair and write $U=\xi$, so the other summand is $\zeta-U$. We choose a unit complex number $\omega_i$ at each site of the union so that

~~~math
       \mathbb E\sum_{-j\le i\lt N}(1-\Re(\omega_i\chi_U(g_i)))
                      \le 2E-\tfrac12 D_w(\zeta).
~~~

On sites belonging only to the first window use $\omega_i=1$, and on sites belonging only to the second use $\omega_i=\overline{\chi_\zeta(g_i)}$. The costs there are respectively $d_i(U)$ and $d_i(\zeta-U)$.

On a common site write $b=\mathbb E\chi_U(g_i)$, $z=\chi_\zeta(g_i)$ and $t=|1+z|/2$. Choose $\omega_i$ making $\omega_i b=|b|$. The expected sum of the two original costs is

~~~math
     2-\Re(b+z\bar b)\ge2-2t|b|
               \ge 1-|b|+\tfrac12(1-\Re z).
~~~

For the last inequality use $1-\Re z=2(1-t^2)$ and $2t|b|\le t^2+|b|^2\le t^2+|b|$. Summing proves the claimed cost bound.

The frequency $U$ is uniform on a set of size equal to the fiber size $r(\zeta)$. For any phases on the union, removing them can only increase the exponential integral over all frequencies. Indeed expand each site factor as the exponential of two conjugate characters times $a/2$, integrate termwise and take absolute values. Jensen's inequality on the fiber therefore gives

~~~math
     \frac{r(\zeta)}p
       \exp\left(a(2N-w)-2aE+\tfrac a2 D_w(\zeta)\right)
                             \le F_{2N-w}(a).
~~~

Sum the resulting upper bound for $r(\zeta)$ over $A_w(4E)$ and use $\sum_\zeta r(\zeta)=|A_N(E)|^2$. This proves (4).

## The collision at the shorter width

Let $Q_w$ denote the mean collision probability of two independent fair binary sums on a uniform mask of $s=\lfloor 2aw\rfloor$ sites in $[0,w)$. For $w\ge16E$,

~~~math
        \boxed{\displaystyle
        \ln Q_w\ge -aw-2\rho-6aE-\min(\Gamma_{2N-w},\Lambda_{2N-w}).} \tag{5}
~~~

At a frequency in $A_w(4E)$ write $y_i=(1+\Re\chi_\xi(g_i))/2$. The mean of $\prod_{i\in I}y_i$ over uniform $s$-subsets is at least

~~~math
                  \left(1-\frac{D_w(\xi)}{2(w-s+1)}\right)^s .
~~~

Indeed at each draw without replacement the total remaining deficit from one is at most $D_w(\xi)/2$. This bounds the conditional mean at each draw, regardless of the earlier sites. We have $s\le w/8$ and $D_w\le w/4$. Using $-\ln(1-y)\le y/(1-y)$, the negative logarithm of the display is at most

~~~math
       \frac{sD_w}{2(w-s+1)-D_w}\le \frac43 aD_w
                            \le \min(6aE,\tfrac a2 D_w+4aE).
~~~

The integrand is nonnegative on all frequencies and integrates to $Q_w$ by Fourier inversion. Use the first cost bound with (3) and the second with (4) to prove (5).

## Resolution of the local collision test

Take $a\to0$, $M\to\infty$, and put

~~~math
    B=1+\Lambda_N+2\rho+6aE+
                     \max_{N\le n\le2N}\min(\Gamma_n,\Lambda_n).
~~~

When $B=o(M)$, every sequence of widths with $B=o(aw)$ and $w\le N$ has $\ln Q_w=-aw+o(aw)$. The lower bound is (5), and the [single-block test](recovering-the-local-weights-of-returns-from-ordinary-binary-collisions.md#detecting-the-shorter-width-by-an-ordinary-collision-count) gives the matching upper bound using $\ln Z_w(a/2)\le\Lambda_N$. In particular there is a weight $k_w\sim aw$ at which the signed returns **entirely in this window** have total weight at $a/2$ at least $e^{-o(aw)}$.

For example, if $\ln Z_{2N}(a/2)=o(M)$ and there is such a full-weight coefficient at width $N$, then the [positive angular estimate (4)](primitive-returns-or-complementary-fourier-averages.md#from-a-coefficient-to-a-positive-angular-average) supplies $E=o(N)$ and $\rho=o(M)$. Equation (1) then gives $B=o(M)$. Alternatively one needs only $\ln Z_N(a/2)=o(M)$ if (2) is known with $\max\Gamma_n=o(M)$.

Take any partition of $[0,N)$ into $m$ nonempty blocks $J_j$ with

~~~math
                                mB=o(M).                              \tag{6}
~~~

At any common target $0\le u\le1$, choose $\lfloor(1+u)a|J_j|\rfloor$ sites uniformly in each block, independently between blocks. Let $Q$ be the mean binary collision probability on their union. Uniformly over these partitions and targets,

~~~math
  \boxed{\displaystyle
      \ln Q=-M f(u)+O\left(M\left(\sqrt a+(mB/M)^{1/4}\right)\right),
      \qquad f(u)=u+(1+u)\ln\frac2{1+u}.}                            \tag{7}
~~~

Thus the local Fourier averages at the common intermediate level are sharp by the [collision and profile equivalence](recovering-the-local-weights-of-returns-from-ordinary-binary-collisions.md#the-test). Even a fixed positive number of blocks with arbitrarily prescribed positions cannot give an exponential saving in this regime. The proof uses actual returns from shorter widths.

### A band of weights with an explicit loss

Write $t=aw\ge1$ and $W_k$ for the total critical weight of returns of weight $k$ on $[0,w)$. For $w\ge16E$ and an absolute constant $C$ there is a collection of returns of total critical weight at least $e^{-C(B+at)}$ all satisfying

~~~math
                    \big||v|-t\big|\le C\sqrt{t(B+at)} .             \tag{8}
~~~

Indeed the [positive transform (3)](recovering-the-local-weights-of-returns-from-ordinary-binary-collisions.md#the-positive-transform-and-the-cost-of-a-wrong-profile) gives

~~~math
 Q_w=\sum_{k=0}^s W_k\,2^{-s}s!t^{-s}e^t
           \Pr\{\mathrm{Pois}(t)=s-k\}\,\frac{w^k}{(w)_k},
~~~

where $(w)_k$ is a falling factorial. Stirling's upper bound gives $`2^{-s}s!t^{-s}e^t\ll\sqrt t\,e^{-t}`$ since $2t-1<s\le2t$. Uniformly for $0\le l\le 2t$,

~~~math
       \Pr\{\mathrm{Pois}(t)=l\}
          \ll t^{-1/2}\exp\left(-\frac{(l-t)^2}{12t}\right).
~~~

For $l\ge t/2$ use Stirling's lower bound and $l\ln(l/t)-l+t\ge(l-t)^2/(2(l+t))$. For $l<t/2$ use the same exponential bound without the prefactor and absorb $\sqrt t$ in the spare exponential. Also $\ln(w^k/(w)_k)\ll k^2/w\ll at$. Consequently

~~~math
         Q_w\le e^{-t+C_0(1+at)}
              \sum_{k=0}^s W_k\,e^{-(k-t)^2/(24t)}
~~~

with absolute $C_0$, allowing for rounding of $s$. By (5) the sum is at least $e^{-C_1(B+at)}$. Since $\sum W_k\le e^{\Lambda_N}$, terms outside the band in (8) contribute less than half this lower bound for a sufficiently large absolute $C$. This proves (8).

### Tiling at the required resolution

Under (6) take

~~~math
 w=\left\lceil N\sqrt{B/(mM)}\right\rceil,\qquad
 t=aw,\qquad \delta=\sqrt{a+B/t}.
~~~

Then $w\le N$, $B=o(t)$, $w\ge16E$ eventually and $mw/N=o(1)$. More precisely,
$\delta\ll\sqrt a+(mB/M)^{1/4}$ and $\sqrt{mw/N}\ll(mB/M)^{1/4}$.
Tile by $\lfloor N/w\rfloor$ complete consecutive intervals of width $w$, leaving the remainder empty. Choose one return from (8) in each tile. Translation preserves vanishing and different choices give different words. These words have total critical weight at least $e^{-C_2\delta^2 M}$ by multiplication. Each has total weight $k$ with $|k-M|\ll(\delta+w/N)M$.

Let $l_j$ be the occupied counts on $J_j$ and $t_j=a|J_j|$. We may restrict to words with

~~~math
              \sum_j |l_j-t_j|\ll
                  \left(\delta+\sqrt{m/M}+w/N\right)M                \tag{9}
~~~

at a cost of at most a factor two in total critical weight. Indeed under the full return law at $a/2$ the probability of occupying any prescribed $r$ sites is at most $a^r$, by the nonnegative Fourier factor argument in the [local count estimate](recovering-the-local-weights-of-returns-from-ordinary-binary-collisions.md#what-a-strict-improvement-forces-inside-each-decomposition). For the occupied count $K_U$ on any union $U$ of blocks this gives $\mathbb E e^{bK_U}\le\exp(a|U|(e^b-1))$ for $b>0$. Thus positive discrepancy $\eta M$ has probability at most $e^{-c\eta^2 M}$ for $0<\eta\le1$ by exponential Markov with $b=\eta/2$. Take a union bound over $2^m$ unions and multiply by $Z_N(a/2)\le e^{\Lambda_N}$ to bound the excluded mass. With $\eta=C_3(\delta+\sqrt{m/M})$ and $C_3$ large this is at most half the tile mass, since $\delta^2 M\ge B\ge1+\Lambda_N$. Use the union of all blocks with positive discrepancy and the bound for $|k-M|$ to obtain (9).

For each remaining word retain each **whole tile** independently with probability $u$. The selected count $K_j$ in block $j$ has expectation $u l_j$ and variance at most $C_4t l_j$, since a tile has at most $C_4t$ terms. Thus

~~~math
       \mathbb E\sum_j |K_j-u l_j|
                \le \sqrt{C_4m t k}\ll M\sqrt{mw/N}.
~~~

Choose one outcome attaining this bound for each word. Both the selected and the complementary words return, and together they determine the input. Put $\theta=\sqrt a+(mB/M)^{1/4}$. By (9) all the selected count profiles satisfy $\sum_j |K_j-u t_j|\ll\theta M$. The sum of available critical weights for the complementary words is at most $e^{\Lambda_N}$. There are at most $\binom{\lfloor2M\rfloor+m}{m}$ possible selected profiles for large indices. Thus some one profile has total critical mass at least

~~~math
      \exp\left(-O\left(\delta^2 M+\Lambda_N+
                             m\ln(2+2M/m)\right)\right)
                         \ge e^{-O(\theta M)} .
~~~

Here $(m/M)\ln(2+2M/m)\ll\sqrt{m/M}$. The [finite lower bound (5) from one profile](recovering-the-local-weights-of-returns-from-ordinary-binary-collisions.md#a-finite-lower-bound-from-any-single-coefficient) gives the lower half of (7). For the upper half use the positive transform there, with total mass at most $e^{\Lambda_N}$ and log error $O(aM+m\ln(2+2M/m))$. This completes the proof.

## Different intermediate levels on consecutive intervals

When the blocks are consecutive intervals, **all** targets $u_j\in[0,1]$ may be chosen separately. Sample $\lfloor(1+u_j)t_j\rfloor$ sites in each block as in the local test. Under (6) we have the stronger bound

~~~math
       \ln Q=-\sum_j t_j f(u_j)
                    +O\left(M\left(\sqrt a+(mB/M)^{1/3}\right)\right).
~~~

Indeed, now take $w=\lceil N(B/(m^2M))^{1/3}\rceil$, $t=aw$ and $\delta=\sqrt{a+B/t}$. Then $B=o(t)$ and $\delta+mw/N\ll\sqrt a+(mB/M)^{1/3}$. Inside each block $J_j$ fit $\lfloor u_j|J_j|/w\rfloor$ disjoint tiles of width $w$. Choose words from (8) on just these tiles, setting all other sites to zero. The total critical weight is at least $e^{-O(\delta^2 M)}$. Every resulting count profile has total absolute discrepancy $O(\delta M+mt)$ because rounding loses at most one tile per block. Pigeonhole a single profile as above and apply the same finite lower bound, now with the separate targets. The upper bound is unchanged.

Thus a loss sought using consecutive intervals cannot be recovered merely by making the target vary from interval to interval.

## The first width selected by a tilted partition

Suppose for $0<\gamma<\beta\le1$ that $z_+=(1+\beta)a/2$ and

~~~math
                         \ln Z_N(z_+)\ge(\beta-\gamma)M .
~~~

No minimality of $N$ is required. There are two useful consequences.

First we can take

~~~math
      E=\frac{\gamma M+\Lambda_N+\ln2}{\beta a},\qquad
      \rho=\gamma M+\ln2 .
~~~

In fact $F_N((1+\beta)a)\ge e^{(\beta-\gamma)M}$ by (1), while the contribution from $D_N>E$ is bounded by $e^{\beta M-\beta aE}F_N(a)\le e^{(\beta-\gamma)M}/2$. Bound the integrand inside by $e^{(1+\beta)M}$. In particular (7) holds whenever

~~~math
                 m\,\frac{\gamma+(1+\Lambda_{2N})/M}{\beta}\to0.     \tag{10}
~~~

With (2) one may instead require $m(\gamma+(1+\Lambda_N)/M)/\beta\to0$ and $m\max\Gamma_n=o(M)$.

Second, at the original tilted activity a more direct bound holds for **every** $1\le w\le N$,

~~~math
           \ln Z_w(z_+)
            \ge \beta aw-(2-w/N)\gamma M
                   -(1-w/N)\Lambda_{2N}-O(a^2w).                     \tag{11}
~~~

Indeed $\ln F_j((1+\beta)a)$ is [convex in the integer width](all-bounded-sums-on-every-sparse-mask-at-the-critical-width.md#extending-the-frequency-window-by-a-small-amount). Its slope from $w$ to $N$ for $w<N$ is at most its slope from $N$ to $2N$. At $2N$ we have $\ln F_{2N}((1+\beta)a)\le 2\beta M+\Lambda_{2N}$ by the pointwise bound on the extra tilt. Substitution and (1) give (11). In particular the [lower crossing width](a-single-weight-at-the-critical-value-or-more-primitive-returns.md#the-two-widths) with $\ln Z_W(z_+)\le\gamma aW$ satisfies

~~~math
               (\beta+\Lambda_{2N}/M-O(a))\, W/N
                      \le 2\gamma+\Lambda_{2N}/M.
~~~

For exact reductions of a unit $\alpha$ where signed returns through width $2N$ agree with native ones, (1) and the [native pressure bound](a-contour-shift-and-a-zero-interval-for-the-sparse-pressure.md#monotonicity-of-the-local-expectations) give $\Lambda_{2N}/M\le 2P_\alpha(a)/a+O(a)$. Indeed bound the finite exponential moment by its signed partition times $e^{O(Na^2)}$ and then bound the native partition by the native exponential moment. In the branch with $a/H\to1$ and $P_\alpha(H)/H\to0$, where $H$ is the log Mahler measure, this tends to zero by the Lipschitz property. Taking the parameter $\delta$ of the first crossing sufficiently slowly to zero gives (10) for every fixed number of blocks and even for a growing range.

The argument therefore forces the intermediate profiles on these scales in that branch. It leaves open what happens with enough blocks to violate (6), or when the necessary upper estimates through the longer interval are unavailable.
