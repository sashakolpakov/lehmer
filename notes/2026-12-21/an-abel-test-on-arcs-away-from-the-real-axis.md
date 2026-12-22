# An Abel test on arcs away from the real axis

At length $n=2^j$, let $`W_j`$ be the least number of distinct sums of subsets of $1,x,\ldots,x^{n-1}$ over all $n$-bit primes and multipliers of order at least $n$. For $j\ge2$ put

~~~math
 u_j=\ln\frac{2^j}{\min(2^j,300\lceil\log_2 W_j\rceil)},\qquad
 u_0=u_1=0,\qquad F(z)=(1-z)\sum_{j\ge1}u_j z^j .
~~~

Let $h$ be the infimum of the positive log Mahler measures of algebraic units, $\rho=(\ln2)/300$ and $V=\ln(\rho/\min(\rho,h))$, with $V=+\infty$ for $h=0$.

## An arc independent of the radial scale

Let $t\downarrow0$, $r\uparrow1$ at **independent rates**. Put $\delta=1/\ln(e/t)$. Then

~~~math
 \boxed{\displaystyle
  2\int_\delta^1(1-y)\Re F(r e^{ity})\,dy\ \longrightarrow\ V.}       \tag{1}
~~~

The whole interval of angles can be much farther from zero than the [range for individual odd frequencies](a-half-period-of-delay-in-the-prime-binary-minimum.md#range-at-the-original-prime-size) at the corresponding truncation. For instance take $r=e^{-1/N}$ and $t=1/\sqrt{\ln N}$. The smallest angle in (1) times $\ln N$ then tends to infinity.

There is a finite version with no restriction relating $N\to\infty$ and $t\downarrow0$. One may use $r=1$ and replace $F$ by the polynomial

~~~math
             F_N(z)=\sum_{j=1}^N
                \left(1-\frac j{N+1}\right)(u_j-u_{j-1})z^j .       \tag{2}
~~~

One may also use the **untapered** polynomial $`(1-z)\sum_{j=1}^N u_j z^j`$ when $Nt/\ln(2N)\to\infty$. Thus a common upper bound on the signed integral along just one admissible sequence would suffice for uniform exponential growth. Proving that bound remains open.

## Proof by averaging on the arc

We only need the [comparison (3) for ordinary counts](a-tauberian-test-at-one-odd-frequency-for-the-original-binary-counts.md#comparison-with-a-monotone-sequence). There are $`v_0=0`$, $`v_j\uparrow V`$ such that, writing $`d_j=v_j-v_{j-1}`$ and $`E_j=u_j-v_j`$,

~~~math
     \sum_{j\le X}d_j\ll\ln(2X),\qquad
     \sum_{j\le X}|E_j|\ll\ln^2(2X)\qquad(X\ge1).                     \tag{3}
~~~

In particular $`\sum_{j>X}|E_j|/j\ll\ln^2(2X)/X`$ by dyadic summation. No sign or smoothness of individual differences $`u_j-u_{j-1}`$ is needed.

Define

~~~math
 K(x)=2\int_0^1(1-y)\cos(xy)\,dy
           =\left(\frac{\sin(x/2)}{x/2}\right)^2,\qquad
 C_\delta(x)=2\int_0^\delta(1-y)\cos(xy)\,dy,\qquad
 B=K-C_\delta .
~~~

Use $K(0)=1$. Integration by parts, including after differentiation, gives

~~~math
  |C_\delta(x)|\ll\min(\delta,1/|x|),\qquad
  |B(x)|+|B'(x)|\ll(1+|x|)^{-1}
~~~

with absolute constants. Write $`w_j=r^j`$ for (1) or $`w_j=(1-j/(N+1))_+`$ for (2). The target integral is

~~~math
      \sum_{j\ge1}d_jw_j B(jt)
         +\sum_{j\ge1} E_j\big(w_jB(jt)-w_{j+1}B((j+1)t)\big).     \tag{4}
~~~

Indeed this follows by summing the first differences, absolutely inside the disk and with finite sums for the polynomial.

Set $a=1-r$ or $a=1/(N+1)$ respectively. The coefficient of $`E_j`$ in (4) is $O(\min(a,1/j)+\min(t,1/j))$. For the first part use $`w_j-w_{j+1}`$ and for the second the derivative bound. Thus the whole discrepancy is

~~~math
        O\big(a\ln^2(e/a)+t\ln^2(e/t)\big)=o(1).                    \tag{5}
~~~

On the complete triangle the other sum is $`\sum_j d_jw_j K(jt)`$ with multipliers in $[0,1]$ tending to one on every fixed index. It tends to $V$ by dominated convergence for finite $V$, and by keeping each fixed initial segment for infinite $V$. Removing the center costs at most

~~~math
   C\sum_{j\ge1}d_j\min(\delta,1/(jt))
                 \ll\delta\ln\frac{e}{\delta t}=O(1).               \tag{6}
~~~

This follows by splitting at $1/(\delta t)$ and using (3) on dyadic intervals thereafter. For finite $V$ the cost is at most $2\delta V=o(1)$. This proves (1) and (2). More quantitatively, the integral is at least an absolute positive multiple of $`v_{\lfloor 1/(2(a+t))\rfloor}`$ minus a bounded constant for small $a,t$, by keeping that initial segment.

For the untapered polynomial take $`w_j=1`$ up to $N$ and zero thereafter. In addition to the derivative term in (5) there are two endpoint terms, from $`E_N B(Nt)`$ and $`-u_N B((N+1)t)`$. Both are $O(\ln(2N)/(Nt))$ since $`0\le u_N\le v_N`$. The argument for (6) is unchanged.

## An imaginary part test on an arbitrarily short interval

For $`0<b\le1`$, put

~~~math
       I_b(r)=\int_0^b\left(1-\frac\theta b\right)
                        \Im F(re^{i\theta})\,\frac{d\theta}{\theta}.
~~~

With $r$ fixed below one the integrand has a removable singularity at zero. For any fixed $b$, if $V=\infty$ then $`I_b(r)\to+\infty`$ as $r\uparrow1$. If $V$ is finite, $`I_b(r)`$ has a finite limit as $r\uparrow1$ and that limit tends to zero as $b\downarrow0$. In particular a one-sided upper bound for just one $b$ along a subsequence suffices. The same assertions hold for $`F_N`$ on the circle.

To see this, replace $B(jt)$ in (4) by $D(jb)$ where

~~~math
    D(x)=\int_0^1(1-y)\frac{\sin(xy)}y\,dy,\qquad
    D'(x)=\frac{1-\cos x}{x^2},\qquad D(0)=0 .
~~~

Thus $D$ increases to a finite positive constant, and $D'(x)\ll(1+x^2)^{-1}$. For the series the interchange is justified by $`\sum_j j r^j |u_j-u_{j-1}|<\infty`$. The discrepancy in (4) now costs $O(a\ln^2(e/a)+b\ln^2(e/b))$ just as in (5). For fixed $b$ it has a limit by summability of $`|E_j|/j`$. In fact $`E_j\le0`$, so the limiting discrepancy is nonnegative. Already at finite radius or length we have

~~~math
 I_b(r)\ \ge\ D(1)\sum_{j\ge1/b} d_jw_j-O(a\ln^2(e/a)).              \tag{7}
~~~

Indeed only the term with $`E_j(w_j-w_{j+1})D(jb)`$ can cost anything in the lower bound. The other error term has the favorable sign by monotonicity of $D$. This proves divergence for $V=\infty$, and both finite-limit assertions follow by dominated convergence when $`V<\infty`$.

The Abelian calculation starts with the total increase and gives the limits. The Tauberian conclusion recovers bounded total increase from an upper bound for one of these signed tests on a subsequence. It relies on (3) and on the positivity that remains after averaging.
