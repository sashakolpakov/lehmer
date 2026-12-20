# A truncated quadratic drift for one more binary position

## A bound in terms of the errors in the conjugates

Let $\alpha$ be a nontorsion algebraic unit with small positive log Mahler measure $H$. Let $Y_N$ count the distinct readings of words of length $N$ with digits from any fixed finite subset of $\mathbb R$ containing at least two digits. For rational digits one reads $\sum_{j=0}^{N-1} b_j\alpha^j$. For general real digits read the vector of these sums at all conjugates.

Take any positive integer $q$, $0<g\le1$ and a list of conjugates with nonnegative weights $w_b$ of sum one. Repetitions are allowed. Write $e(x)=\exp(2\pi\mathrm i x)$ and suppose

~~~math
 z_b=e(\theta_b)\exp\big((g/q)(-1+d_b)\big),
       \qquad |d_b|\le1/2,\qquad
 \sup_{|I|=1/q}\sum_{\theta_b\in I}w_b\le C_0/q .
~~~

The $d_b$ can be complex. The intervals are circular and the angles are in turns. We can instead use conjugates of $\alpha^{-1}$. Put

~~~math
 \begin{aligned}
       c_j &=\sum_b w_b e(j\theta_b),\qquad
       B=g\sum_{j\ge0} e^{-gj/q}|c_j|,
 \\    \eta&=q\sup_{|I|=1/q}\sum_{\theta_b\in I}w_b |d_b|,
       \qquad \tau_N=\min(1,g\lceil (N+1)/q\rceil).
 \end{aligned}
~~~

**Theorem.** For every $N\ge1$,

~~~math
      \boxed{\displaystyle
       \ln\frac{Y_{N+1}}{Y_N}
          \gg \frac{g}{1+B+(q\eta^2\tau_N^2)^{1/3}}.}              \tag{1}
~~~

The implied constant depends only on $C_0$. The proof needs no size restriction on $H$ beyond the hypotheses on the chosen conjugates.

In particular use the [exponent-one hypothesis](a-common-fourier-majorant-for-two-lists-of-conjugate-angles.md#the-full-exponent-one-hypothesis) with $T=\ln(e/H)$, $g\asymp H$, $\max_b|d_b|\ll1/T$ and the bounded absolute sum of $c_j$ on every block of $q$ consecutive integers. This includes the [sums of two lists of angles](a-common-fourier-majorant-for-two-lists-of-conjugate-angles.md#a-larger-range-of-exponential-suppression). Then $B\ll1$ by summing the geometric weights on blocks, $\eta\ll1/T$, and

~~~math
          \boxed{\displaystyle
           \ln\frac{Y_{N+1}}{Y_N}\gg
                          \frac{H}{(1+q/T^2)^{1/3}}.}               \tag{2}
~~~

Thus $q\le T^2$ gives a lower bound of order $H$ with no dimension loss at any width. When the list uses $\asymp q$ distinct conjugates and $q>T^2$, (2) gains a factor of order $T^{2/3}$ over the [quadratic drift bound (1)](one-more-binary-position-from-a-quadratic-drift-in-contracting-coordinates.md#growth-at-every-width) applied to that list and its complex conjugates. The improvement comes from truncating the quadratic potential at a height that absorbs the entire unperturbed Fourier series.

## Bounds for a sequence and its Hankel matrix

Reverse the exponents and multiply the readings by a common power of the unit to handle inverse conjugates. Let $C$ act on the full real space of conjugation-compatible tuples by multiplication in each coordinate by the corresponding conjugate. Let $v$ be the all-ones tuple, $v_j=C^jv$, and take $\ell$ to be the real part of the weighted average over the selected coordinates. Thus $\ell(v)=1$. Write

~~~math
       p_j=\ell(v_j)=p_j^0+E_j,\qquad
                p_j^0=e^{-gj/q}\Re c_j .
~~~

We will use

~~~math
           \sum_{j\ge0}|p_j^0|\le B/g,\qquad
                         \sum_{j\ge0}p_j^2\ll1/g                    \tag{3}
~~~

and, for **all** real words $|b_j|\le1/2$ of length at most $N+1$, padded with zeros,

~~~math
          \boxed{\displaystyle
        \sum_{i\ge0}\left|\sum_{j=0}^{N}b_j E_{i+j}\right|^2
                          \ll \frac{q\eta^2\tau_N^2}{g^3}.}         \tag{4}
~~~

To see the estimates, recall the [block square inequality (5)](a-lower-bound-for-overlap-from-three-sums-of-conjugate-angles.md#three-lists-supply-the-weights). If nonnegative weights $\mu_b$ give every interval of length $1/q$ mass at most $U/q$, then for arbitrary complex $a_b$,

~~~math
 \sum_{i=0}^{q-1}\left|\sum_b\mu_b a_b e(i\theta_b)\right|^2
                          \ll U\sum_b\mu_b|a_b|^2 .                 \tag{5}
~~~

Indeed dominate by twice the sum using triangular weights of radius $2q$ around zero. The absolute kernel for each angle difference $x$ is at most $`Cq/(1+q^2\|x\|^2)`$ by the geometric sum, with distance to the nearest integer. Its integral in either variable against $\mu$ is $O(U)$ by summing successive intervals. Use $2|a_b a_{b'}|\le|a_b|^2+|a_{b'}|^2$. By taking the adjoint, (5) also gives

~~~math
          \sum_b\mu_b\left|\sum_{i=0}^{q-1}x_i e(i\theta_b)\right|^2
                         \ll U\sum_{i=0}^{q-1}|x_i|^2 .             \tag{6}
~~~

Either sign in the exponential is allowed.

On the block $kq\le j<(k+1)q$, set $u_j=gj/q$ and expand the factor $e^{u_j d_b}$ in the definition of $p_j$. Using (5) for $\mu_b=w_b$ and $a_b=d_b^l e(kq\theta_b)$, the Euclidean norm of the block is at most

~~~math
                C e^{-kg}\sum_{l\ge0}
                   \frac{((k+1)g/2)^l}{l!}
                        \ll e^{-kg/2}.
~~~

Squaring and summing gives (3), with its first bound immediate by definition.

For (4) bound the Euclidean operator norm on the block of $E_{i+j}$ with $i$ in block $k$ and $j$ in block $l$. Use $\mu_b=w_b |d_b|$, $U=\eta$ in (6). For every integer $n\ge1$ the matrix with entries $\sum_b w_b d_b^n e((i+j)\theta_b)$ on this block has norm at most $C\eta 2^{1-n}$. Indeed apply Cauchy–Schwarz in $\mu_b$ to its bilinear form, bounding $|d_b|^{n-1}$ by $2^{1-n}$ and using (6) on both vectors. The block offsets contribute only unit phases.

The term of order $n$ in the error has the extra factor $e^{-u_i-u_j}(u_i+u_j)^n/n!$. Expand the power by the binomial theorem. Each term acts by diagonal multiplication on the rows and columns, with $u_i\le(k+1)g$ and $u_j\le(l+1)g$. Consequently the full error block has norm at most

~~~math
     C\eta e^{-(k+l)g}
           \sum_{n\ge1} 2^{1-n}\frac{((k+l+2)g)^n}{n!}
                     \ll\eta e^{-(k+l)g/2}.
~~~

Taking the real part preserves this bound on real vectors. Each input block has norm at most $\sqrt q/2$. Summing over the $\lceil(N+1)/q\rceil$ input blocks bounds output block $k$ in norm by $`C\sqrt q\,\eta e^{-kg/2}\tau_N/g`$. Squaring and summing in $k$ proves (4).

## Discarding the unperturbed part in the drift

Translate and rescale the alphabet to have extreme digits $-1/2,1/2$. This does not change any cardinality. Let $X$ be uniform on distinct readings at width $N$. Put

~~~math
     R=\tfrac12\sum_{j\ge0}|p_j^0|,\qquad
     f(t)=(|t|-R)_+^2,\qquad
            \Phi(x)=\sum_{i\ge0} f(\ell(C^i x)).
~~~

The series converges since $R\ge1/2$ and the selected coordinates contract. It satisfies the exact identity

~~~math
                      \Phi(x)-\Phi(Cx)=f(\ell(x)).
~~~

For every reading $x$ of length at most $N+1$ the ideal part $\sum_j b_j p_{i+j}^0$ has absolute value at most $R$ at every $i$. Hence (4) gives

~~~math
               0\le\Phi(x)\ll q\eta^2\tau_N^2/g^3.                  \tag{7}
~~~

Also $f$ is convex with derivative of Lipschitz constant two, so

~~~math
        0\le\tfrac12(f(t+h)+f(t-h))-f(t)\le h^2.
~~~

In particular by (3), for every $x$ and $j\ge0$,

~~~math
           0\le \tfrac12\big(\Phi(x+v_j/2)+\Phi(x-v_j/2)\big)
                              -\Phi(x)\ll1/g .                      \tag{8}
~~~

Write $\delta=Y_{N+1}/Y_N-1$. As in the [four-translate argument](one-more-binary-position-from-a-quadratic-drift-in-contracting-coordinates.md#translates-in-the-next-word), the laws

~~~math
                 CX\pm v_0/2,\qquad X\pm v_N/2
~~~

have pairwise total variation distances at most $\delta$, since each is uniform on a subset of $Y_N$ readings inside a common set of size $Y_{N+1}$. For rational digits the full vector has the same number of readings as at $\alpha$, by divisibility of any difference polynomial by the minimal polynomial. Apply (7) to compare expectations of $\Phi$ under the two pairs, averaging the signs in each. By (8) we get

~~~math
       \mathbb E f(\ell(X))
          =\mathbb E\Phi(X)-\mathbb E\Phi(CX)
                   \ll\delta q\eta^2\tau_N^2/g^3+1/g.              \tag{9}
~~~

## The lower bound from one translation

Write $W=\ell(CX)$. Since $\ell(v_0)=1$, the laws of $W$ and $W+1$ have distance at most $\delta$. Testing on half-lines bounds the probability of every half-open unit interval by $\delta$. In particular $\delta>0$. Comparing $X+v_N/2$ with $CX+v_0/2$ and using $|\ell(v_N)|\le1$ gives, for $t>0$,

~~~math
    \Pr(|\ell(X)|\le t)
             \le\delta+\Pr(|W|\le t+1)
             \le (2t+5)\delta .
~~~

If $\delta\ge c g/(1+B)$ for a sufficiently small fixed $c>0$, (1) follows. Otherwise take $t=1/(8\delta)$. Then $t\ge2R$ by (3) and $(2t+5)\delta\le1/2$. Hence $\mathbb E f(\ell(X))\gg\delta^{-2}$. Now (9) yields

~~~math
              1\ll \delta^3 q\eta^2\tau_N^2/g^3+\delta^2/g .
~~~

The second term alone would give $\delta\gg\sqrt g\ge g$ if it pays at least half. Otherwise $\delta\gg g/(q\eta^2\tau_N^2)^{1/3}$. Using $\ln(1+\delta)\gg\min(\delta,1)$ proves (1).

This argument bounds an individual addition of a position. The estimates depend on available conjugates and still allow $H$ to tend to zero. They do not prove a uniform positive growth rate.
