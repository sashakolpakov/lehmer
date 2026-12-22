# The first unbounded derivative of the frequency series

## The two integers

Fix an integer $L\ge68$. Use the [finite experiment and estimates (1)–(3)](the-proportion-of-frequencies-covered-by-ordinary-subset-sums.md#the-experiment). In brief, choose an $n$-bit prime $p$ and a multiplier $x$ of order at least $m=Ln$. Count the fraction of nonzero frequencies $\xi$ for which some nonzero ordinary subset sum $b$ on the first $m$ powers satisfies

~~~math
                 \|\xi b x^i/p\|\le 1/(m Q_n)\qquad (0\le i\lt m),
                 \qquad Q_n=2^{6+\lceil\lceil\log_2 n\rceil^{2/3}\rceil}.
~~~

Take the maximum $`C_L(n)`$ over $p,x$, with empty maximum zero. Define the ordinary generating function

~~~math
                         F_L(z)=\sum_{n\ge2} C_L(n) z^n .
~~~

Its coefficients are nonnegative rationals, each given by a finite calculation. There are two possibilities.

* $`F_L`$ is identically zero.
* $`F_L`$ has radius one. There is a first derivative order $h$ unbounded as $z\uparrow1$. The derivative of order $h-1$ has a finite limit there. There is a positive integer $d$ such that, as $t\downarrow0$,

~~~math
       \boxed{\displaystyle
       F_L^{(h)}(1-t)\asymp_L
          \frac1t \exp\!\left[-d(\ln2)^{1/3}
                                 \big(\ln(1/t)\big)^{2/3}\right].}    \tag{1}
~~~

In the second case $h$ is the **least number of conjugates off the unit circle** among nontorsion algebraic units of measure below $2^{1/L}$. The integer $d$ is the **least degree** at that number of off-circle conjugates. In particular

~~~math
             d=\lim_{t\downarrow0}
          \frac{-\ln(tF_L^{(h)}(1-t))}
                        {(\ln2)^{1/3}(\ln(1/t))^{2/3}} .
~~~

Moreover in this case $`F_L`$ satisfies **no nonzero linear differential equation with polynomial coefficients**. Equivalently, its coefficients satisfy no eventual nontrivial linear recurrence with polynomial coefficients.

Consequently uniform exponential growth of ordinary subset sums is equivalent to $`F_L`$ being D-finite for **one** fixed $L\ge68$. Indeed if the uniform bound holds, all nontorsion units have log measure bounded below by a positive constant. One sees the contrapositive by taking [reductions of a fixed small unit](the-proportion-of-frequencies-covered-by-ordinary-subset-sums.md#taking-the-maximum-and-reading-the-prime-mean) and applying the embedding bound (6) there at width $n$. Conversely failure of the bound gives units of arbitrarily small positive log measure by the [common lift (1)–(2)](../2026-12-19/a-common-lift-from-a-single-sparse-binary-count.md#statement). These implications identify the zero case for some $L$ with uniform growth.

The precision $`Q_n`$ is a choice in the experiment. Its growth separates the two integers and makes the borderline moment finite. The proof gives no recurrence for a fixed $L$ and leaves the growth problem open.

## Abelian estimate and its converse for partial sums

In the nonzero case the [coverage theorem (1)](the-proportion-of-frequencies-covered-by-ordinary-subset-sums.md#the-experiment) gives

~~~math
           C_L(n)\asymp_L n^{-h} W(n),\qquad
           W(s)=\exp(-a(\ln s)^{2/3}),\quad a=d(\ln2)^{1/3}.
~~~

The two roundings in $`Q_n`$ cost only a bounded factor. For every fixed $\epsilon>0$ and $1\le u\le v$,

~~~math
            1\le W(u)/W(v)\le C_{a,\epsilon}(v/u)^\epsilon .           \tag{2}
~~~

Indeed the difference of the two powers of the logarithms is at most $(\ln(v/u))^{2/3}$. Also $\sum W(n)/n$ converges by integration. Thus all derivatives up to order $h-1$ have finite radial limits by positivity. More precisely,

~~~math
       \sum n^{h-1} C_L(n)<\infty,\qquad
       \sum n^{h-1+\epsilon} C_L(n)=\infty
                                \quad(\epsilon>0).                   \tag{3}
~~~

Write $`G(t)=F_L^{(h)}(1-t)`$. The coefficients of $`F_L^{(h)}`$ at large indices $j$ are comparable to $W(j)$. At $X=1/t$, the terms with $X\le j\le2X$ give the lower bound in (1). For $j\le X$ use (2) with $\epsilon=1/2$ and sum, treating the constant term separately. The terms beyond $X$ are bounded by $O(W(X))$ times a geometric series. This proves (1).

Conversely the order of the weighted partial sums follows from (1) and nonnegativity alone,

~~~math
                       \sum_{n\le X} n^h C_L(n)\asymp_L XW(X).       \tag{4}
~~~

For the upper bound evaluate $G(1/X)$, since $(1-1/X)^j$ is bounded below for $0\le j\le X$. For the lower bound the contribution of $j>BX$ to that evaluation is at most $e^{-B/2}G(1/(2X))$, by comparing the geometric weights. Fix $B$ large enough that this is at most half of $G(1/X)$, using (1). Replace $X$ by $X/B$ and use (2). Changing between falling powers and ordinary powers costs a bounded factor for $n\ge h$, and the fixed shift of indices can be absorbed by replacing $X$ by $X/2$. This is the Tauberian direction of the estimate.

## Why a polynomial recurrence is impossible in the nonzero case

Assume $`F_L`$ is D-finite. Then $G$ satisfies a linear differential equation with polynomial coefficients in $t$. Indeed the original equation puts all derivatives in a finite-dimensional space over the field of rational functions. If one starts with a polynomial recurrence instead, multiply by powers of $z$ and sum. A term $`P(n) C_L(n+j)`$ gives $`z^{-j} P(z\,d/dz-j) F_L`$ up to finitely many Laurent monomials. Distinct shifts act on monomials with distinct output degrees. Thus a nontrivial recurrence gives a nonzero operator, and after clearing denominators a polynomial right side can be killed by differentiation. The reverse implication follows by comparing coefficients.

Put $`D=t\,d/dt`$. Multiply the equation for $G$ by a power of $t$ to write it in terms of $D$, using $t^j(d/dt)^j=D(D-1)\cdots(D-j+1)$. Remove a common power of $t$. This gives

~~~math
              P_0(D)G(t)=-\sum_{j=1}^b t^j P_j(D)G(t),
                         \qquad P_0\ne0 .                           \tag{5}
~~~

Since the coefficients of $`F_L^{(h)}`$ are bounded, $`G^{(k)}(t)=O_k(t^{-k-1})`$ by differentiating the geometric majorant. Thus $`D^kG(t)=O_k(t^{-1})`$. The right side of (5) is bounded at zero.

Consider

~~~math
                        M(s)=\int_0^1 t^s G(t)\,dt .
~~~

For $\Re s>0$ integration by parts applied to (5) yields $`P_0(-s-1)M(s)`$ equal to the integral of $t^s$ times the right side plus an entire boundary term from $t=1$. The boundary terms at zero vanish by the derivative bounds. The integral on the right is holomorphic for $\Re s>-1$. Therefore $M$ is meromorphic across zero. It has a finite limit from the right by (1), so it would be analytic at zero.

This contradicts positivity. All right derivatives there are finite and satisfy

~~~math
       (-1)^k M^{(k)}(0+)=
             \int_0^1 |\ln t|^k G(t)\,dt .
~~~

The Taylor series evaluated at $-\delta$ for any sufficiently small $\delta>0$ would, by summing nonnegative terms, give a finite integral of $t^{-\delta}G(t)$. Formula (1) makes this infinite. In fact substitution of $u=\ln(1/t)$ in (1) gives, as $k\to\infty$,

~~~math
                 (-1)^k M^{(k)}(0+)\asymp_L
          \frac32\, a^{-3(k+1)/2}\,
                         \Gamma\!\left(\frac{3(k+1)}2\right) .
~~~

The estimate follows by integrating $u^k e^{-a u^{2/3}}$ on the positive half-line. The omitted bounded interval contributes at most an exponential in $k$. This proves the obstruction without any regularity assumption on the maximizing primes.
