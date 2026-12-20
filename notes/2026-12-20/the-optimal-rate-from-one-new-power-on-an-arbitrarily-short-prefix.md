# The optimal rate from one new power on an arbitrarily short prefix

Let $p$ be an $n$-bit prime and $x$ have order at least $n$ modulo $p$. Use $`\|t\|`$ for distance to the nearest integer. For $b>0$ and $j\ge0$ put

~~~math
     S_j(a)=\sum_{i\lt j}\|a x^i/p\|,\qquad
     L_j(b)=\frac1p\sum_{a\bmod p} e^{-b S_j(a)},\qquad
     g_j(b)=\ln\frac{L_j(b)}{L_{j+1}(b)} .
~~~

The same $b$ is used in both sums. There is **no crossing or injectivity assumption** in this test.

## A fixed weight and an exact limit

Take any integers $j=j(n)\to\infty$ with $j^2\le n$. Then for $h$ the infimum of log Mahler measures of nontorsion algebraic units,

~~~math
    \boxed{\displaystyle
       \lim_{n\to\infty}\min_{p,x}g_j(j)=h.}                            \tag{1}
~~~

The minimum is over the eligible inputs at bit length $n$. Even at the fixed weight $b=1$, uniform exponential growth of the ordinary binary sums is equivalent to a positive lower bound independent of $j$ for

~~~math
   \boxed{\displaystyle
     \frac{\sum_{a\bmod p}\|a x^j/p\|\exp(-S_j(a))}
               {\sum_{a\bmod p}\exp(-S_j(a))}.}                        \tag{2}
~~~

One may require the lower bound at every sufficiently large $j$, every $n\ge j^2$ and every eligible input. It also suffices to prove it along any one such choice $j(n)$ for infinitely many $n$, uniformly over $p,x$.

There is an unconditional bound at **every** such input. Write $h_N$ for the smaller of $(\ln2)/4$ and the least positive log measure of an algebraic unit of degree at most $N$. For sufficiently large $j$,

~~~math
 \begin{aligned}
        g_j(j)&\ge h_{j^2}-O((\ln j)/j),
        \\ g_j(1)&\gg h_{j^2}\gg
                       \left(\frac{\ln\ln j}{\ln j}\right)^3.
 \end{aligned} \tag{3}
~~~

The second line applies also to (2). In particular the bound uses the length of the short prefix even if the bit length is arbitrarily larger. A constant bound for (2) remains open.

## Diminishing increments on the prime cycle

Put $F_j(b)=-\ln L_j(b)$. Its increments $g_j(b)$ are nonnegative and nonincreasing in $j$. Indeed

~~~math
           \|t\|=\frac{2}{\pi^2}\sum_{m\ge1,\ m\ {\rm odd}}
                        \frac{1-\cos(2\pi m t)}{m^2}.
~~~

This follows by integrating the Fourier coefficients on $[-1/2,1/2]$. The [two-copy cosine argument](../2026-12-09/a-monotone-resolvent-test-for-the-last-power-in-the-prime-cycle.md) applies. Explicitly, allow nonnegative weights at all sites. Under the tilted law the covariance of any two site costs is nonnegative. In two independent copies write the residues as $y+z,y-z$, an invertible change for odd $p$. The product of the two unnormalized densities is a positive constant times a product of exponentials of terms $c\cos(u y)\cos(u z)$ with $c\ge0$. The difference of each tested cost is a nonnegative linear combination of $\sin(u y)\sin(u z)$ by the displayed series. Expand the exponentials and multiply by both differences. Averaging over $y,z$ gives a sum of squares, proportional to twice the covariance. One may truncate the absolutely convergent Fourier series first.

The covariance is the mixed derivative of the log partition function in the endpoint weights. Integrating over both weights from zero to $b$ and using invariance under multiplying the residue by $x$ gives $L_{j+2}(b)L_j(b)\ge L_{j+1}(b)^2$. Thus for $1\le j<N$,

~~~math
       \frac{F_N(b)-F_j(b)}{N-j}\le g_j(b)\le\frac{F_j(b)}j.          \tag{4}
~~~

At $b=1$ the ratio $e^{-g_j(1)}$ is the tilted mean of $`e^{-\|a x^j/p\|}`$. The expression in (2) is between $g_j(1)$ and $2 g_j(1)$ by Jensen and $1-e^{-t}\ge t/2$ on $[0,1/2]$.

## A ball estimate from individual digit probabilities

The Fourier coefficients of $`e^{-b\|t\|}`$ are

~~~math
             \pi_b(m)=\frac{2b(1-(-1)^m e^{-b/2})}{b^2+4\pi^2m^2},
                             \qquad m\in\mathbb Z .
~~~

They are positive and sum to one by evaluating at zero. Thus $L_N(b)$ is the return probability for independent integer digits of this law on the first $N$ powers. It is also the largest point probability, since the characteristic function on the prime cycle is nonnegative. Using just the all-zero word gives $F_j(b)\le j\ln b$ for $b\ge2$.

Let $V_N$ count all distinct sums on the first $N$ powers whose integer digits have sum of absolute values at most $N$. For $b\ge2$ put

~~~math
             \epsilon_b=\frac{2\pi}b+
                       \ln\frac{1+e^{-b/2}}{1-e^{-b/2}} .
~~~

The absolute log ratio of two adjacent digit probabilities is at most $\epsilon_b$. Indeed the absolute derivative of $\ln(b^2+4\pi^2t^2)$ is bounded by $2\pi/b$. For each sum in the ball fix one representing word. Translation by that word sends all returning words injectively to words giving this sum, losing a factor at most $e^{N\epsilon_b}$ in probability. Summing over the distinct sums gives

~~~math
                 F_N(b)\ge\ln V_N-N\epsilon_b .                      \tag{5}
~~~

Here are the lattice bounds we use, including the range $20000\le N\le n$. At $t>0$ let $B_I(t)$ minimize $t(|I|-\mathop{\rm rank} M)+\ln\det M$ over integer relation sublattices on positions $I$. The determinant is covolume in the real span, with value one at zero. Use $B_N$ for the initial $N$ sites. Then

~~~math
           B_N(\ln\sqrt2)\ge N h_N,\qquad
            \ln V_N\ge N h_N+\ln(1-100/N).                          \tag{6}
~~~

For clarity, the [degree charge (6)](one-coefficient-of-the-cayley-distance-polynomial-at-linear-radius.md#charging-the-degree-at-the-same-prime) applies with word length $N$. Its only size requirements are $\ln p\ge Nt/2$ at the weights used here and order at least $N$. Indeed when $B_N(t)<Nt/2$ the minimizing spans cannot have full rank. The last two consecutive equal codimensions supply a vanishing factor of degree at most $r<N/2$ and a bound $(N-2r)H'+rt$, where $H'$ is its log measure, replaced by $(\ln2)/3$ in the cyclotomic case. For a nonunit the log measure is at least $\ln2$. Thus $H'\ge h_N$ in every case and $t=\ln\sqrt2\ge 2h_N$. This proves the first bound. Use monotonicity in $t$ and the [ball bound (5)](one-coefficient-of-the-cayley-distance-polynomial-at-linear-radius.md#a-probability-distribution-on-a-finite-quotient) at $t=1/2$ for the second.

Combining (4)–(6) gives, for $b\ge2$,

~~~math
         g_j(b)\ge
      \frac{N(h_N-\epsilon_b)+\ln(1-100/N)-j\ln b}{N-j}.              \tag{7}
~~~

Take $N=j^2$ and $b=j$ for the first line of (3).

## Keeping the weight fixed

At $b=1$ the digit law contains an independent fair choice of zero or one with probability $\delta=1/16$, in the sense of mixtures. Indeed $\pi_1(0),\pi_1(1)\ge\delta/2$. Conditional on the random set $I$ of positions making this choice and on the other digits, the probability of a return is at most the largest atom on $I$. By the [binary comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) this is at most $\exp(-B_I(t)/48)$ for $t=\ln\sqrt2$.

The set function $B_I(t)$ is increasing and submodular. For monotonicity intersect a trial with the coordinate hyperplane of a deleted site. For submodularity take the intersection and sum of two minimizing lattices, using the covolume product inequality obtained by projecting off their common span. The rank terms add. Thus if $a_i=B_{i+1}(t)-B_i(t)$, then $0\le a_i\le t$ and $B_I(t)\ge\sum_{i\in I}a_i$, by adding the sites of $I$ in order. Independence of the mixture choices gives

~~~math
       L_N(1)\le\prod_{i\lt N}(1-\delta+\delta e^{-a_i/48})
                   \le\exp\left(-\frac{\delta}{96}B_N(t)\right).
~~~

Equations (4) and (6) and $F_j(1)\le j/2$ now give

~~~math
                   g_j(1)\ge\frac{\delta N h_N/96-j/2}{N-j}.         \tag{8}
~~~

Use $N=j^2$. To absorb the error, the [angular estimate (1)](../2026-12-18/ordinary-binary-growth-before-the-angular-energy-can-be-cancelled.md) gives $H^{-1/3}\ln(1/H)\ll\ln N$ for every sufficiently small log measure $H$ occurring in degree at most $N$. Indeed the discriminant is a nonzero integer in the bound for $\rho$ there. If $H\le1/\ln N$, then $\ln(1/H)\ge\ln\ln N$, and larger $H$ already suffice. This proves the second line of (3).

## The upper test at a fixed unit

Fix any nontorsion algebraic unit $\alpha$ of degree $d$ with log measure $H$. At every sufficiently large bit length take an [eligible reduction](one-coefficient-of-the-cayley-distance-polynomial-at-linear-radius.md#the-exact-limiting-exponent) $x$ of $\alpha$. For $b\ge1$ the digit tail outside $[-R,R]$ is $O(b/R)$ by the displayed probabilities. With $R=\lceil b j^2\rceil$ at least half the probability on $j$ sites uses only these digits for all sufficiently large $j$.

Their algebraic sums number at most $\exp(jH)(3jR)^d$ by the [norm packing argument (8)](one-coefficient-of-the-cayley-distance-polynomial-at-linear-radius.md#the-exact-limiting-exponent) applied to width $j$ and radius $jR$. Reduction can only reduce the count. Since zero has the largest probability,

~~~math
          g_j(b)\le\frac{F_j(b)}j
                  \le H+\frac{\ln2+d\ln(3jR)}j .                     \tag{9}
~~~

This tends to at most $H$ for $b=1$ and for $b=j$. Take the infimum over fixed units after the upper limit. Since $h_N\to h$ by the [degree-ten example](../2026-12-18/one-reversible-pair-for-the-exact-binary-growth-threshold.md) with log measure below $(\ln2)/4$, (7) gives the matching lower limit in (1). Equations (8) and (9) prove the equivalence at fixed weight, using the [binary growth equivalence](one-coefficient-of-the-cayley-distance-polynomial-at-linear-radius.md#the-exact-limiting-exponent).

The same reasoning allows every $b=b(j)\to\infty$ with $\ln b=o(j)$ in (1). The prefix can grow as slowly as desired, for example $j=\lfloor\ln\ln n\rfloor$ once this is positive. In (2) the outstanding issue is whether the next phase stays a positive mean distance from zero under the given tilt, uniformly as the prefix grows.
