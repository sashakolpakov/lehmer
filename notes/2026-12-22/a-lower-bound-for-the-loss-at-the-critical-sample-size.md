# A lower bound for the loss at the critical sample size

A sample may have the prescribed total size and still contain many intervals with too many positions for their sums to stay distinct. We select disjoint intervals **after** seeing the sample. The optimal total excess is the amount discarded at the upper end of a bounded random walk. This gives a lower bound on the loss throughout a shrinking interval of sample sizes. It also gives an exponential bound on the mean fraction of words surviving as distinct sums.

## The two bounds

Take a sequence of nontorsion algebraic units $\beta$ of degree $d$ and log Mahler measure $H$. Write $`\Delta=|\mathop{\mathrm{disc}}F|`$ for the absolute discriminant of its monic minimal polynomial $F$. Use $x=\beta$ or any reduction $x$ of $\beta$ in a prime field. Put

~~~math
   a=\ln2,\qquad D=d\ln d-\tfrac12\ln\Delta,\qquad M=WH,
   \qquad H\to0,\qquad M/D^2\to\infty .
~~~

Here $W$ is the number of positions. We have $d\to\infty$, since in bounded degree and bounded Mahler measure the coefficients of the minimal polynomial are bounded by expanding its linear factors. The Vandermonde matrix of the conjugates has absolute determinant $\sqrt\Delta$. Its row at $z$ has length at most $`\sqrt d\max(1,|z|)^{d-1}`$. Hadamard's inequality and integrality give

~~~math
           \tfrac12 d\ln d-(d-1)H\le D\le d\ln d .
~~~

Thus $D$ has order $d\ln d$. At the center of the window the factors $1/D$ and $1/D^2$ in the bounds below can be up to $2+o(1)$ and $4+o(1)$ times those obtained by omitting the discriminant. The results only use upper bounds on counts, so reduction may identify additional sums.

Choose a uniform $k$-set $A$ from $[0,W)$ and let $`Y_A`$ count its distinct binary sums of the powers $x^i$. Suppose

~~~math
      u_W=\frac{(ak-M)D}{aM}\longrightarrow u\in\mathbb R .
~~~

**Typical loss.** In probability and as a lower bound on the mean,

~~~math
  \boxed{\displaystyle
   \frac{D}{aM}\big(\min(ak,M)-\ln Y_A\big)
        \ge \psi(u)-o(1),\qquad
     \psi(u)=\frac{|u|}{e^{2|u|}-1},\quad \psi(0)=\tfrac12 .}        \tag{1}
~~~

The probability statement holds simultaneously for the initial segments of one uniform ordering with $`u_W`$ in any fixed compact interval, using $`\psi(u_W)`$. The same lower bounds apply when $`\ln Y_A`$ is replaced by the Shannon entropy of a fair binary sum given the sampled positions, or by any smaller entropy.

**Mean fraction of distinct sums.** When $u=0$,

~~~math
   \boxed{\displaystyle
          \limsup\frac{D^2}{aM}\ln\mathbb E\frac{Y_A}{2^k}
                     \le-\frac{\pi^2}{2}.}                          \tag{2}
~~~

The same bound holds with the expectation in (2) replaced by the probability of $`ak-\ln Y_A\le t_W`$ for any deterministic $`0\le t_W=o(M/D)`$. For $`u<0`$ one may replace $\pi^2/2$ by the positive constant $u^2/(2\sinh^2 u)$. A family of further bounds below gives constants approaching $\pi^2/2$ as $u$ increases to zero. Thus even at a sample size any fixed multiple of $M/D$ positions below the critical size, the mean fraction tends to zero.

In the overlapping regime $d\ln(6W)=o(M)$ with binary equality preserved, the [full random subset law](../2026-12-19/the-full-random-subset-and-fractional-moment-laws.md#statement) gives loss $o(M)$. Equation (1) resolves a smaller scale from below. The [block count fluctuation estimate](block-count-fluctuations-at-the-critical-peak-split.md#a-finite-inequality-on-any-list) gives a loss of order at least $1/(d\ln(2d))$ in relative terms for a different quantity comparing peak multiplicities on a sample and its two halves. Here we use just the ordinary count on a single sample. The degree dependence in (1) still allows vanishing relative loss.

## A charge for each disjoint interval

Write $`G(A)=a|A|-\ln Y_A`$. This is nonnegative and superadditive on disjoint sets by multiplying the numbers of possible readings. Set

~~~math
                       b=D(1+1/\sqrt{\ln d}).
~~~

For any fixed $K,C>0$, any interval of width $w$ and any $l\le C D^2$ sampled sites $E$ there, we claim that eventually

~~~math
     G(E)\ge\min\{Kb,\ (al-Hw-b)_+\}.                              \tag{3}
~~~

We prove this at the unit. If $w\le d$, then $`al\le ad<b`$ for all sufficiently large degrees, so the right side of (3) is zero. In fact all sums there are distinct at the unit, since a nonzero difference would give a vanishing polynomial of degree below $d$ after shifting.

Suppose $w>d$. Translate the exponents to lie in $[0,w)$. In each real embedding $\beta\mapsto z$ take the real coordinate and for one embedding in each complex pair take both real coordinates. Divide each by $`s_j=\max(1,|z|^w)`$, so $`\prod_j s_j=e^{Hw}`$. Let $P$ be the $d$ by $l$ real matrix whose columns are the scaled powers. Let $V$ be the $d$ by $d$ matrix of the same scaled powers for the first $d$ exponents $0,\ldots,d-1$. Entries of both matrices have absolute value at most one. Put

~~~math
         Q=I+PP^{\mathsf T}+VV^{\mathsf T},\qquad
          |\det V|=2^{-r_2}\sqrt\Delta\,e^{-Hw},
~~~

where $`r_2`$ counts the complex pairs. The determinant follows by replacing each complex pair of rows in the Vandermonde matrix by real and imaginary parts and then applying the coordinate scalings. The columns of $V$ are a lattice basis for the scaled image of $`\mathbb Z[\beta]`$ since $F$ is monic.

Under uniform independent bits let $v$ be the centered scaled sum. For a unit vector $h$ the random variable $h^{\mathsf T} Q^{-1/2}v$ is a sum of independent fair signs times coefficients whose squared sum is at most $1/4$, since $PP^{\mathsf T}\le Q$. Using $\cosh y\le e^{y^2/2}$ and optimizing the exponential bound gives upper tail at most $e^{-2t^2}$ at $t>0$. A maximal $1/2$-separated family on the sphere has size at most $5^d$ by comparing the volumes of disjoint balls of radius $1/4$ with the ball of radius $5/4$. Some member sees at least half of the norm in its direction. Thus, except for a fraction at most $e^{-(K+1)b}$ of the words,

~~~math
                       \|Q^{-1/2}v\|\le C_K\sqrt b
~~~

for a sufficiently large fixed $`C_K`$.

Center a copy of $`V[-1/2,1/2)^d`$ at each distinct scaled reading satisfying the displayed bound. The translates have disjoint interiors since the differences of their centers belong to the lattice. Subtract the same mean from all centers. As $`VV^{\mathsf T}\le Q`$ we have $`\|Q^{-1/2}V\|_{\rm op}\le1`$, so the translates lie in the image under $Q^{1/2}$ of a ball of radius $`C_K\sqrt b+\sqrt d`$. The volume of a radius $R$ ball in dimension $d$ is at most $(2\pi eR^2/d)^{d/2}$ by integrating $`\exp(-d\|v\|^2/(2R^2))`$. Also $\det Q\le(1+l+d)^d$ by the diagonal bound. Dividing by the volume $`|\det V|`$ gives a log count of at most

~~~math
 \begin{aligned}
    &Hw-\tfrac12\ln\Delta+\tfrac d2\ln(1+l+d)
                        +\tfrac d2\ln(b/d)+O_K(d)
    \\ &\qquad\le Hw+D+O_{K,C}(d\ln\ln d)\le Hw+b-\ln2 .
 \end{aligned}
~~~

The last step uses $`b-D=D/\sqrt{\ln d}\gg d\sqrt{\ln d}`$.

The exceptional readings number at most $\exp(al-(K+1)b)$. Adding these two bounds and using $`Y_E\le 2^l`$ proves (3). Using a fundamental parallelepiped inside the enlarged ellipsoid saves $\tfrac12\ln\Delta$ in the charge even though we need the exceptional probability exponentially small in that charge.

## The optimal disjoint intervals in one block

For now sample each position independently with probability $q$. On a block of $N$ sites write $`X_i`$ for the indicator of sampling its $`i`$th site. Put $`Z_i=a X_i-H`$ and start $`R_0=0`$. At each step clamp the new height to $[0,b]$,

~~~math
 R_i=\min(b,\max(0,R_{i-1}+Z_i)),\quad
 U_i=(R_{i-1}+Z_i-b)_+,\quad L_i=(-R_{i-1}-Z_i)_+ .
~~~

Write $`U=\sum_{i=1}^N U_i`$. Exactly,

~~~math
      U=\max_{\mathcal I}\sum_{I\in\mathcal I}
                       \left(\sum_{i\in I} Z_i-b\right)_+,          \tag{4}
~~~

where the intervals are disjoint within the block. Indeed on any interval the sum of the increments is the change of height plus the sum of the upper losses minus the sum of the lower losses. The change of height is at most $b$. Conversely split at every step with $`L_i>0`$, leaving out those steps. In each remaining piece with an upper loss, take the interval from its start through its last upper loss. Its initial height was zero, its final height is $b$, and it captures all the upper losses of that piece.

On blocks containing at most $CD^2$ sampled sites, (3), (4) and superadditivity give

~~~math
                G(A\cap\text{block})\ge\min(Kb,U).                  \tag{5}
~~~

Indeed the sum of the separately capped losses is at least the capped sum.

## Computing the mean upper loss

Use fixed $T>0$, bounded $`v_W\to v`$ and

~~~math
   q=\frac H a(1+a v_W/b),\qquad
              \tau=\frac{aH}{b^2},\qquad N=\lfloor T/\tau\rfloor .
~~~

There are $\lfloor W/N\rfloor\sim aM/(Tb^2)\to\infty$ complete blocks. In one block the expected sample size is asymptotic to $Tb^2/a^2$ and the variance is at most the mean. Thus for sufficiently large fixed $C=C(T)$ the probability that (5) is unavailable tends to zero.

For $`\Delta=Z_i/b`$ we have

~~~math
     \mathbb E\Delta=v_W\tau,\qquad
     \mathbb E\Delta^2=(1+o(1))\tau,\qquad
     \mathbb E|\Delta|^3=O(\tau/b).
~~~

Consequently for any fixed smooth function $f$ on a neighborhood of $[0,1]$, uniformly on that interval,

~~~math
     \mathbb E[f(y+\Delta)-f(y)]
                =\tau(v f'(y)+f''(y)/2+o(1)).                        \tag{6}
~~~

Choose $f(0)=0$ and

~~~math
   f'(y)=\frac{1-e^{-2vy}}{1-e^{-2v}},\qquad
   v f'(y)+f''(y)/2=r(v)=\frac{v}{1-e^{-2v}} .
~~~

At zero drift take $f'(y)=y$ and $r(0)=1/2$. Thus $f$ is convex, $f'(0)=0$, $f'(1)=1$ and $0\le f\le1$ on $[0,1]$. Put $`y_i=R_i/b`$. On replacing the unbounded step from $`y_{i-1}`$ by the clamped step, the difference satisfies

~~~math
  U_i/b\le f(y_{i-1}+Z_i/b)-f(y_i)
              \le (1+O_v(1/b))U_i/b+O_v(H^2/b^2).
~~~

This follows by convexity and Taylor expansion, since a lower overshoot is at most $H/b$ and an upper one at most $a/b$. Sum (6) conditionally on the past and telescope. The accumulated error from lower overshoots is $`O_{v,T}(H)=o(1)`$. Therefore

~~~math
                   T r(v)-1-o(1)\le\mathbb E U/b
                                    \le T r(v)+o(1).                \tag{7}
~~~

The second moment of $U/b$ stays bounded for fixed $T,v$. Indeed (4) changes by at most $a$ on changing a single indicator. On revealing the independent indicators in order the two possible next conditional means differ by at most $a$. Summing the variances of the martingale differences gives $`\mathop{\mathrm{Var}} U\le N q(1-q)a^2=O_T(b^2)`$.

It follows from (5) and (7) that the mean loss on a block divided by $b$ is at least $`T r(v)-1-O_{T,v}(1/K)-o(1)`$. Capping costs at most $\mathbb E (U/b)^2/K$, and the exceptional sample sizes cost $o(1)$ by Cauchy–Schwarz. Add the complete blocks and ignore the remainder by superadditivity. Sending $K$ to infinity and then $T$ to infinity proves

~~~math
                       \liminf\frac{b}{aM}\mathbb E G(A)\ge r(v).  \tag{8}
~~~

## Returning to the prescribed sample size

Use $q=k/W$, so $`v_W=(b/D)u_W\to u`$. Take a random ordering and an independent $Z\sim\mathrm{Bin}(W,q)$. Its first $Z$ sites have the independent sampling law. Each insertion increases $G$ by between zero and $a$, so returning to the first $k$ changes $G$ by at most $`a|Z-k|`$ with second moment $O(M)$. The same martingale bound as above gives variance $O(M)$ for $G$ under independent sampling. Since $\sqrt M=o(M/D)$, (8) holds for fixed size in mean and as a lower bound in probability. Subtract $`(ak-M)_+`$ from $G$ and use $`r(u)-u_+=\psi(u)`$ to obtain (1).

For the simultaneous statement the scaled loss on the left of (1) changes by at most $D/M$ per insertion, exactly the mesh size of $`u_W`$. Apply the fixed-size conclusion at the nearest sizes to a finite grid, then refine the grid using continuity of $\psi$.

## A bound on the mean fraction

The probability bound in (1) alone allows rare samples to dominate the mean fraction. We use the same walk with a second test function. For a fixed drift $v$ suppose $f$ is smooth and strictly positive on a neighborhood of $[0,1]$, with

~~~math
           f'(0)<0,\qquad v f'+f''/2=-\lambda f
                         \quad\text{on }[0,1].
~~~

Take $q$ as above with $`v_W=v`$. For some fixed $c>0$ and all large indices,

~~~math
              e^{-c U_i/b} f(y_i)\le f(y_{i-1}+Z_i/b).
~~~

At the lower end this follows from $`f'(0)<0`$. At the upper end take $c$ larger than the absolute log derivative in a neighborhood of one. Apply (6), use the positive minimum of $f$, and iterate over the block. This gives

~~~math
              \mathbb E e^{-cU/b}\le
                    \frac{f(0)}{\min_{[0,1]} f} e^{-\lambda T+o(1)}.
~~~

For fixed $T$ use (5) with $K=1$. Since $b\ge c$ eventually, $e^{-\min(b,U)}\le e^{-cU/b}+e^{-b}$. The probability of an exceptional block size tends to zero. Thus the upper limit of the mean of $e^{-G}$ on one block is at most $`C_f e^{-\lambda T}`$ with $`C_f`$ independent of $T$. Independence and superadditivity allow multiplication of these bounds over complete blocks. Letting $T$ increase gives

~~~math
       \limsup\frac{b^2}{aM}\ln\mathbb E_q e^{-G(A)}\le-\lambda .   \tag{9}
~~~

For $Z\sim\mathrm{Bin}(W,q)$, monotonicity along a random ordering gives

~~~math
     \mathbb E_{|A|=k}e^{-G(A)}
          \le\mathbb E_q e^{-G(A)}/\Pr(Z\le k),\qquad
     \liminf\frac{b^2}{aM}\ln\Pr(Z\le k)\ge-\tfrac12(v-u)_+^2.       \tag{10}
~~~

For the probability estimate, if $`v<u`$ the mean is below $k$ by much more than the standard deviation. Otherwise change the probability to $q'=(k-2\sqrt k)/W$. Under this law $k-4\sqrt k\le Z\le k$ has probability at least $3/4$ by Chebyshev. On this event the log likelihood ratio of the original law to the new one is

~~~math
      -W D_{\rm KL}(q'\Vert q)+O(\sqrt{k}/b)
            =-\frac{aM}{2b^2}\big((v-u)^2+o(1)\big).
~~~

Indeed the slope in $Z$ is $\ln(q(1-q')/(q'(1-q)))=O(1/b)$. Also $q,q'\sim H/a$ and $q-q'=(H/b)(v-u+o(1))$. The second derivative of the Bernoulli divergence in its first argument at $t$ is $1/(t(1-t))$, and $\sqrt k/b=o(M/b^2)$. This proves (10) even when $M/b^2$ grows slowly.

The argument also gives (9) with $e^{-cG/b}$ in place of $e^{-G}$. Use (5) with arbitrary fixed $K$ and $`e^{-c\min(Kb,U)/b}\le e^{-cU/b}+e^{-cK}`$, then send $K$ to infinity at each fixed $T$. The same monotonicity in (10) applies. For $`t_W=o(M/D)`$ the additional factor $`e^{c t_W/b}`$ in Markov's bound for $`G\le t_W`$ has log $`o(M/b^2)`$.

Combining (9) and (10) bounds both upper limits by $`-\lambda+(v-u)_+^2/2`$. For $`0<s<\pi`$ and $v>-s\cot s$ choose a sufficiently small fixed $\eta>0$ and take

~~~math
      f(y)=e^{-vy}\sin(s(1+\eta-y)),\qquad
                 \lambda=(v^2+s^2)/2 .
~~~

Indeed the log derivative at zero is $`-v-s\cot(s(1+\eta))<0`$. At $u=0$ choose $v>0$ sufficiently large for each fixed $s$. The cost in (10) cancels $v^2/2$, leaving $-s^2/2$. Send $s$ up to $\pi$ for (2). Each fixed choice works also for $`u<0`$, giving the stated approach to the constant at zero.

Finally, for $`u<0`$ set $`s=|u|`$ and use $f(y)=e^{-vy}\sinh(s(1+\eta-y))$ with $`-s\coth s<v<u`$. The same derivative test works for small positive $\eta$, now with $\lambda=(v^2-s^2)/2$. There is no cost in (10). Sending $v$ down to $-s\coth s$ proves the remaining bound.
