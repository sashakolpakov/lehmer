# Directional boundaries and the lengths of gaps in ordinary sumsets

Let $A$ be the set of subset sums of a list $x_1,\ldots,x_n$ in an abelian group. Put $Y_m=mA$ and $g_m=\ln(|Y_{m+1}|/|Y_m|)$. For a nonempty finite set $Y$ define

~~~math
 \begin{aligned}
  b_z(Y)&=\frac{|(Y+z)\setminus Y|}{|Y|},
  \\ P_m&=\sum_i b_{x_i}(Y_m),
  \\ Q_m(l)&=\frac{1}{|Y_m|}\sum_i\#\{y\in Y_m:
                     y+jx_i\notin Y_m\text{ for all }1\le j\le l\}.
 \end{aligned}
~~~

Thus $Q_m(1)=P_m$. In a prime cycle each nonzero step orders the points in a circle. A pair counted by $Q_m(l)$ is the end of an occupied run followed by at least $l$ missing points. These statistics depend only on the sets and their generating directions.

## Finite comparison at one cap

Fix $1\le a\le m/2$, and write

~~~math
 s=m-2a+1,\qquad
 K=\left\lfloor\frac{\ln|aA|}{\ln(a+1)}\right\rfloor,\qquad
 J=\int_0^1(1+t/s)^K\,dt
   =\frac{s}{K+1}\left((1+1/s)^{K+1}-1\right).
~~~

We may increase $K$ throughout. Then

~~~math
 \boxed{\displaystyle
       \frac{e^{g_m}-1}{J}\le P_m\le \frac Ks .}                     \tag{1}
~~~

For every integer $k\ge0$ we also have

~~~math
 \boxed{\displaystyle
     \frac{|Y_{m+k}|}{|Y_m|}\,P_{m+k}
                          \le (1+k/s)^K Q_m(k+1).}                    \tag{2}
~~~

To prove these inequalities take the unique representative maximizing a fixed generic linear functional on the digit vectors for each sum, at each choice of caps. At cap $m$ there are at most $K$ digits in $`I=\{a,\ldots,m-a\}`$, since a collision with digits up to $a$ on these positions would allow an improvement in one of the two signs. For the upper bound in (1), raising cap $i$ alone enlarges the set by exactly $|Y_m|b_{x_i}(Y_m)$. By [the single-coordinate bound (3)](full-coordinate-lines-through-a-representative-of-a-sum.md#increasing-a-single-coordinate) this is at most $1/s$ times the number of representatives with digit $i$ in $I$ and with all replacements there allowed. Sum over $i$.

For the other inequality raise the caps of a random set $S$ of indices by one, choosing each independently with probability $t$. Write $Y(S)$ for the image and $V(t)=\mathbb E_S|Y(S)|$. As a polynomial in the separate inclusion probabilities the expected size is affine in each one. Thus

~~~math
 V'(t)=\sum_i\mathbb E_{S\subseteq[n]\setminus\{i\}}
                  \#\{y\in Y(S):y+x_i\notin Y(S)\},
~~~

where in term $i$ only the other positions are randomized.

Lower the raised caps. Delete one from digit $v_j$ at a raised position independently with probability $f(v_j)$, where $f(0)=0$ and $f(d+1)-f(d)=1_{d\in I}/s$ for $0\le d\le m$. The output is a representative, since a better one would remain better upon adding back the deleted vector. If $y+x_i\notin Y(S)$ and the output represents $z$, then $z+x_i\notin Y_m$. Otherwise adding back that vector would put $y+x_i$ in $Y(S)$.

At a fixed output $u$ the incoming mass from unit mass on each representative is at most

~~~math
       \prod_{j\in S}(1-f(u_j)+f(u_j+1))
                       =(1+1/s)^{\#\{j\in S:u_j\in I\}}.
~~~

This sums over every potential source, including absent ones. Taking expectations bounds the incoming mass by $(1+t/s)^K$. Therefore $V'(t)\le(1+t/s)^K |Y_m| P_m$. Integrating proves the first inequality of (1).

## Pulling back a missing step

For (2) start at cap $m+k$ with a pair $(i,y)$ counted by $P_{m+k}$. Every representation of $y$ has digit $m+k$ at position $i$. Otherwise $y+x_i$ is in $Y_{m+k}$. Lower all caps one at a time in $k$ rounds, at each round using the preceding deletion probabilities for the current lower cap with the same $a$. At position $i$ this necessarily deletes $k$ in total.

If the output represents $z$ and $z+jx_i$ is in $Y_m$ for some $1\le j\le k+1$, add back all deleted digits at the other positions and $k+1-j$ at $i$. This gives $y+x_i$ in $Y_{m+k}$, a contradiction. Thus the output pair is counted by $Q_m(k+1)$.

In a single round a digit is interior at the upper cap exactly when its output is interior at the lower cap. If the final output has $d$ interior digits the bound on the incoming mass, separately for each mark $i$, is therefore

~~~math
       \prod_{r=0}^{k-1}\left(1+\frac1{s+r}\right)^d
                     =(1+k/s)^d\le(1+k/s)^K.
~~~

Summing over the output pairs proves (2).

## Long gaps at near equality

Now work in a group of prime order $p$ with $n=\lceil\log_2p\rceil$. Suppose $m\to\infty$, $\ln m=o(n)$ and put

~~~math
             D=\frac{\ln p}{\ln m},\qquad B=\frac Dm=O(1).
~~~

Take $a=\lfloor m/\ln m\rfloor$ and $K=\lfloor\ln p/\ln(a+1)\rfloor$. Then $K\sim D\to\infty$ and $s\sim m$. Since $J=(1+o(1))(e^B-1)/B$ including when $B\to0$, (1) gives

~~~math
               g_m\sim B\quad\Longrightarrow\quad P_m\sim B.          \tag{3}
~~~

For a growing window assume

~~~math
  g_j=(1+o(1))\frac{\ln p}{j\ln j}
                      \qquad(m\le j\le 2m)                            \tag{4}
~~~

uniformly in $j$. For every fixed $C>0$, uniformly for integers $0\le k\le C/B$,

~~~math
                   Q_m(k+1)=(1+o(1))B.                               \tag{5}
~~~

Indeed $k/m\le C/D=o(1)$, so (3) at $m+k$ gives $P_{m+k}\sim B$. Both $\ln(|Y_{m+k}|/|Y_m|)$ and $K\ln(1+k/s)$ equal $kB+o(1)$. Apply (2) and $Q_m(k+1)\le P_m$. For a uniformly sampled pair counted by $P_m$, the gap length multiplied by $B$ therefore tends to infinity in probability.

Each occupied run has at least $m+1$ points in a nonzero direction, since $Y_m$ is a union of intervals of this length in that ordering. For $1\le k\le m+1$ a gap of length $l$ contributes exactly $\min(k,l)$ to the number of points shifted out of $Y_m$ by $k$ steps. A direction with no gaps contributes zero. Consequently

~~~math
      H_m(k):=\sum_i b_{kx_i}(Y_m)=\sum_{j=1}^k Q_m(j)
                   \quad(0\le k\le m+1),                              \tag{6}
~~~

and (5) implies $H_m(k)\sim kB$ uniformly for $1\le k\le C/B$.

## The Fourier coefficients count short gaps exactly

Identify the group with $\mathbb Z/p\mathbb Z$. Take the probability on frequencies

~~~math
      \pi(r)=\frac1{p|Y_m|}
           \left|\sum_{y\in Y_m}e^{2\pi i r y/p}\right|^2
                     \qquad (r\bmod p).
~~~

If $P_m>0$ form a measure on $\mathbb R/\mathbb Z$ using $u_{ri}=r x_i/p\bmod 1$,

~~~math
          \nu_m=\frac1{P_m}\sum_{r,i}
              \pi(r)(1-\cos(2\pi u_{ri}))\,\delta_{u_{ri}} .
~~~

Orthogonality gives $H_m(k)=\sum_{r,i}\pi(r)(1-\cos(2\pi k u_{ri}))$. Thus $\nu_m$ is a symmetric probability. Taking the second difference in (6) gives

~~~math
   \boxed{\displaystyle
       \widehat\nu_m(k)
         =\frac{H_m(k+1)-2H_m(k)+H_m(k-1)}{2P_m}
         =-\frac{Q_m(k)-Q_m(k+1)}{2P_m}}
                    \qquad(1\le k\le m).                            \tag{7}
~~~

In particular twice the negative of this coefficient is the probability of a gap of length exactly $k$ in the boundary sample. **All** the coefficients in this range have the same sign.

For $1\le L\le m$ let $F_L$ be the Fejér kernel with coefficients $(1-|k|/(L+1))_+$. Formula (7) gives the exact equality and bound

~~~math
   \|\nu_m*F_L-1\|_\infty
      =1-\frac{H_m(L+1)}{(L+1)P_m}
      \le 1-\frac{Q_m(L+1)}{P_m}.                                  \tag{8}
~~~

The maximum absolute error is attained at zero since the nonconstant coefficients are nonpositive. Under (4) the error is $o(1)$ for every $L$ with $LB$ bounded. In particular $\nu_m$ converges weakly to uniform measure, by convergence on trigonometric polynomials. When $B\to0$ the uniform estimate (8) applies to kernels of increasing degree.

## Consequence for the ordinary binary sums of powers

Take the first $n$ powers of a multiplier of order at least $n$ modulo $p$. If the exponential lower bound for the number of ordinary subset sums fails, at every sufficiently large bit length one can choose an input with (4) by [maximizing the Abel average at the prescribed scale](one-step-growth-forces-uniform-digits-after-adaptive-revelations.md#consequence-of-a-maximal-abel-average). This works for any prescribed $m=m(n)$ satisfying the conditions above.

At $m=\lfloor n/\ln n\rfloor$ one needs $P_m\to\ln2$ and vanishing probability for each fixed gap length. At $m=n$ one needs $P_m\sim\ln2/\ln n$ and vanishing total probability of gaps up to **any fixed multiple of $\ln n$**. At both scales the assertions hold uniformly on compact intervals of multiples of the chosen scale, with $B$ recomputed at each cap. The inputs for two widely separated scales can differ.

Thus a sufficient theorem at $m=n$ would give constants $c,C>0$ such that on every eligible input either $P_m\le(1-c)\ln 2/\ln n$ or $Q_m(\lceil C\ln n\rceil)\le (1-c)P_m$. It would suffice to prove this along an unbounded sequence of bit lengths. The finite inequalities above apply to all generating lists. Proving this loss for consecutive powers remains open.
