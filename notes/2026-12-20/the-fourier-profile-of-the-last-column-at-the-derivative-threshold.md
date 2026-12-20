# The Fourier profile of the last column at the derivative threshold

Take the [finite derivative experiment](concentration-of-the-length-and-degree-in-the-binary-derivative-test.md#the-finite-experiment) at order $k$. For each triple $(n,p,x)$ let

~~~math
 \begin{aligned}
      v&=(I+LK)^{-1}e,
      &U(w)&=\sum_{j=0}^{n-1}v_{n-1-j}w^j,
      &w_l&=e^{2\pi\mathrm i(l+\theta)/n},\quad 0\le l\lt n .
 \end{aligned}
~~~

Here $e$ is the last coordinate vector, $K$ is the ordinary binary collision matrix and $L=2^{\lfloor47n/200\rfloor}$. Take any real rotation parameter $\theta$, even after seeing the triple. We use exactly $n$ samples. In particular one may always use the $n$-th roots of unity.

## A circle law and a peak count

Let $h$ be the infimum of log measures of nontorsion units, and put $r=e^{-h}$. For every bounded continuous real function $f$ on the complex plane,

~~~math
  \boxed{\displaystyle
   \frac1k\sum_{l=0}^{n-1}|U(w_l)|^2 f(U(w_l))
       \ \longrightarrow
            \ \int_0^1 f(1-r e^{2\pi\mathrm i s})\,ds .}               \tag{1}
~~~

Convergence is in probability, uniformly in the rotation. When $h>0$ this holds over all $k\to\infty$. When $h=0$ use the intervals (1) of the [length and degree theorem](concentration-of-the-length-and-degree-in-the-binary-derivative-test.md#a-restriction-on-failure-of-the-linear-bound), including its more frequent version outside a set of interval indices of density zero.

For each fixed $b>0$ we therefore have

~~~math
 \frac1k\,\#\{l:|U(w_l)|\ge b\}
       \ \longrightarrow
   \ \int_{|1-r e^{2\pi\mathrm i s}|\ge b}
          \frac{ds}{|1-r e^{2\pi\mathrm i s}|^2},                      \tag{2}
~~~

where the integral is over $0\le s\le1$. In particular **if the gap fails**, the right side at $0<b<2$ is

~~~math
                   \frac1{2\pi}\sqrt{\frac4{b^2}-1}.
~~~

Thus the number of values of magnitude at least one is $(\sqrt3/(2\pi)+o(1))k$ with high probability on those intervals. Their indices form $o(k)$ cyclic runs with high probability. We prove the assertion about the runs below.

For a positive gap it is necessary and sufficient that for some fixed $0<b<2$ the number of values of magnitude at least $b$ be $o(k)$ in probability along all $k$. Indeed if $h>0$ one may take any $1+e^{-h}<b<2$. If $h=0$ even a uniform upper bound strictly below the displayed constant on the normalized count, with probability bounded below on all sufficiently large orders, would contradict (2). This test allows outliers of arbitrary size. It remains open.

## Typical parameters in the two cases

Write $z=1-v_{n-1}$. With probability tending to one we may use the factor $P$ of degree $d$, log measure $H_P$ and Gram increment $\lambda$ from the length and degree theorem. Write $a=e^{-H_P}$, so $0<a<1$. We have in probability

~~~math
       a\to r,\qquad
       \frac{n(1-a^2)}k\to1,\qquad
       a^2-z=o(k/n),\qquad d=o(k).                                    \tag{3}
~~~

When $h=0$ these facts follow immediately from that theorem on the indicated intervals. In particular the errors are relative even if $k/n$ tends to zero.

When $h>0$, the root limit $b_n^{1/n}\to e^{-2h}$ in the [Tauberian argument (15)](the-mahler-infimum-in-a-matrix-of-ordinary-binary-collisions.md#a-tauberian-test-at-one) and its negative binomial comparison give $n/k\to1/(1-e^{-2h})$. Conditional on $n$ the weights are proportional to $z^n$. The [moment concentration proof](the-mahler-infimum-in-a-matrix-of-ordinary-binary-collisions.md#the-consecutive-moment-ratio) discards the exceptional pairs and values $z\le1/n$, and gives $z\to e^{-2h}$ in probability. Then $h\le H_P\le\lambda\le-\tfrac12\ln z+o(1)$ by the projection bound in that proof. Finally the [angular doubling bound](../2026-12-18/which-ranks-and-angular-spacings-force-escape-at-the-next-power.md#doubling-the-window) gives

~~~math
       d\exp(-4(n-1)H_P/d)\le 4(n-1)(\lambda-H_P)=o(n)
~~~

in probability. Since $H_P$ is bounded, this proves $d=o(n)$ and hence (3).

## Approximation by an analytic function

All coefficient vectors in the next calculation are read in reverse order, so $e$ represents the constant one. Write $`P^*`$ for the reversal of $P$. For the roots $\xi$ of $`P^*`$ inside the unit disk let $B$ be the finite Blaschke product of factors $(w-\xi)/(1-\bar\xi w)$, with constant phase chosen so $B(0)=a$. This is possible since the inside roots are reciprocals of the exterior roots of $P$. Put

~~~math
                         V(w)=1-a B(w).
~~~

Use the norm of square summable Taylor coefficients, equal to the boundary $L^2$ norm in normalized angular measure. Then $`\|V\|^2=1-a^2`$, and $V$ is orthogonal to all polynomial multiples of $`P^*`$. Indeed every such multiple has the form $B g$ with $g$ a polynomial. On the circle $|B|=1$, so the two contributions to the inner product cancel by evaluation at zero.

The equation $(I+LK)v=e$ implies

~~~math
       \|U\|^2\le v_{n-1}=1-z,\qquad
                  |\langle V,1-U\rangle|\le e^{-c n}.                 \tag{4}
~~~

For the second assertion the reversed words divisible before reversal by $P$ pair to zero with $V$. The remaining terms in $LK$ have operator norm at most $Ln$ times the [probability in (5)](the-mahler-infimum-in-a-matrix-of-ordinary-binary-collisions.md#a-bound-outside-an-exponentially-small-exceptional-set), exponentially small. Thus

~~~math
             \|U-V\|^2\le a^2-z+2e^{-cn}=o(k/n).                      \tag{5}
~~~

This step uses the unnormalized column of the inverse. In particular the sum of squares of its coefficients is $(1+o(1))k/n$.

## Sampling on any rotated grid

The boundary argument of $B$ increases by $2\pi$ times its degree. Indeed the angular derivative of each factor's argument is the positive Poisson kernel centered at its zero. In particular the total variation of $V$ along the circle is at most $2\pi d$. Write $V_j$ for its Taylor coefficients. By integrating the angular derivative of $B$ against its conjugate,

~~~math
                        \sum_{j\ge1} j|V_j|^2\le d .
~~~

Let $Q$ be the Fejér mean of $V$ with coefficients $(1-j/n)_+ V_j$. Then $`\|Q-V\|^2\le d/n`$, and the supremum norm and total variation of $Q$ are bounded by the corresponding quantities for $V$ by positive convolution. In particular $|V-Q|^2$ has variation $O(d)$, so its mean on any rotated grid is at most $O(d/n)$ by interval quadrature. On the other hand $U-Q$ has degree below $n$, so its mean square on the grid is exactly its squared norm by orthogonality. By (5) and $d=o(k)$,

~~~math
               \sup_\theta\sum_{l\lt n}|U(w_l)-V(w_l)|^2=o(k).           \tag{6}
~~~

For Lipschitz $f$, the function $|V|^2 f(V)$ has total variation $O_f(d)$ since $|V|\le2$. The pushforward of uniform angular measure by $B$ is Poisson measure at $a$, since its moments at every positive integer $j$ equal $B(0)^j=a^j$ by the mean value identity, and negative moments follow by conjugation. Therefore

~~~math
 \begin{aligned}
   \frac1k\sum_{l\lt n}|V(w_l)|^2 f(V(w_l))
      &=\frac{n}k\int_0^1 |1-a w|^2 f(1-a w)
                \frac{1-a^2}{|w-a|^2}\,ds+O_f(d/k)
                     \qquad(w=e^{2\pi\mathrm i s})
    \\ &=\frac{n(1-a^2)}k\int_0^1 f(1-a e^{2\pi\mathrm i s})\,ds+o(1).
 \end{aligned}
~~~

For bounded continuous $f$ the same conclusion follows by uniform approximation on the disk of radius two, using $f=1$ to bound the total mass. Replacing $V$ by $U$ in the squared weights costs $o(1)$ by (6) and Cauchy–Schwarz. To replace the argument of $f$ with the $V$ weights still in place, on the indices with $|U-V|\le\delta$ use uniform continuity on the disk of radius three for $\delta<1$. The rest cost $o(1)$ for each fixed $\delta>0$ by (6) and $|V|\le2$. Taking $\delta$ down to zero proves (1).

## Counting the runs

The bounded test $\mathbf1_{|z|\ge b}/|z|^2$, defined as zero at zero, has discontinuities only at the threshold, a set of zero measure under the limiting circle law. Approximation from both sides gives (2). At $r=1$ integrate $1/(4\sin^2(\pi s))$ between $\arcsin(b/2)/\pi$ and its reflection about $1/2$ to obtain the formula.

For any fixed $b>0$ the threshold sets for $U$ and $V$ on the grid differ by $o(k)$ indices in probability. Indeed use (6) outside a fixed band of width $\delta<b/2$ around the threshold for $V$, then use (2) for $V$ at the two edges of the band and let $\delta$ decrease to zero. The set $`\{|1-a B|\ge b\}`$ on the circle consists of at most $d$ arcs when proper and nonempty, since the corresponding set in the image is a single closed arc or a point and each Blaschke factor winds once in the same direction. Hence its sampled set has at most $d+1$ cyclic runs. Changing $o(k)$ indices adds at most $o(k)$ runs. This proves the run bound uniformly over rotations.
