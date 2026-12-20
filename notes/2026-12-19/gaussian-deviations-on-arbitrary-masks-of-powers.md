# Gaussian deviations on arbitrary masks of powers

The [Gaussian spectral moment estimate](../../research/lehmer-mahler-measure/gaussian-spectral-moments-of-short-geometric-progressions-in-every-prime-field.md) gives fixed-order asymptotics and a tail bound with a degree-dependent loss in the quadratic exponent. We obtain an interval of deviations where that loss is absent, uniformly in the prime. In the case relevant to failure of uniform growth we recover the Gaussian constant throughout a growing range of standard deviations.

## A tail bound with two ranges

Let $p$ be odd, $n=\lceil\log_2p\rceil$ and $x$ of order at least $n$ modulo $p$. Take any $m\ge1$ positions $I\subseteq[0,n)$ and a uniform frequency $\xi\in\mathbb F_p$. Use the [local scale](sparse-signed-counts-and-distinct-binary-sums-on-every-mask.md#statements-in-the-prime-cycle) $\gamma$, the minimum of $1/100$ and the least log Mahler measure of a nontorsion unit of degree at most $n/20$ reducing to $x$. Thus $\gamma\gg(\ln\ln n/\ln n)^3$ for large $n$. For arbitrary fixed phases $\phi_i$ put

~~~math
         X_\phi=\sum_{i\in I}\cos(2\pi \xi x^i/p+\phi_i),\qquad X=X_0 .
~~~

There is an absolute $c>0$ such that for $0<u\le1$,

~~~math
       \boxed{\displaystyle
       \Pr(|X_\phi|\ge m u)\le
       2\exp\left[-c m\min\left(u^2,
                    \frac{\gamma u}{\ln^{1/3}(\mathrm e/u)}\right)\right].}     \tag{1}
~~~

Suppose some nonempty subset of the original $n$ positions has log binary support per site at most $(\ln2)/68$. The set $I$ can still be arbitrary. Along every such sequence satisfying

~~~math
           m u^2\to\infty,\qquad
           u=o\left(\frac{\gamma}{\ln^{1/3}(\mathrm e/\gamma)}\right),
~~~

we have the sharp upper-tail asymptotic

~~~math
              \boxed{\displaystyle
               \frac{\ln\Pr(X\ge m u)}{m u^2}\to-1.}                  \tag{2}
~~~

The same exponent holds for $\Pr(|X|\ge m u)$. The two-sided upper bound with this exponent holds also for arbitrary phase shifts. For $I$ the whole interval, (2) counts eigenvalues of the normalized signed walk above $u$ with multiplicities. The loss depending on $\gamma$ in (1) at fixed positive $u$ remains.

## Exponential moments at arbitrary shifts

Write $c_i=\cos(2\pi \xi x^i/p)$ and let $Z_I$ count signed returns by weight as in the [sparse signed estimate](sparse-signed-counts-and-distinct-binary-sums-on-every-mask.md#statements-in-the-prime-cycle). For $0<t\le\gamma$,

~~~math
      \mathbb E e^{t X_\phi}\le\mathbb E e^{t X},
      \qquad
      \frac1m\ln\mathbb E e^{t X}
         \le \frac1m\ln Z_I(t/2)+O(t^2)
         \ll t^2+\gamma e^{-c(\gamma/t)^3}.                            \tag{3}
~~~

The Fourier coefficients of $e^{t\cos y}$ are nonnegative by its power series, so removing phase shifts bounds the integral above after taking absolute values. Also $e^{t c_i}\le (1+t c_i)e^{C t^2}$ and the product of the linear factors averages to $Z_I(t/2)$.

Take $t=a\min(u,\gamma/\ln^{1/3}(\mathrm e/u))$ with $a>0$ a sufficiently small absolute constant. Then the last bound in (3) is at most $tu/2$. Indeed $y=\gamma/t\ge\ln^{1/3}(\mathrm e/u)/a$, so $y e^{-c y^3}\ll e^{-c y^3/2}$ can be made smaller than any prescribed constant times $u$. Markov's inequality gives (1), using a phase shift by $\pi$ at every site for the negative tail.

## The coefficient of the quadratic term

Under the additional mask hypothesis, for some absolute $a>0$ and every $0<t\le a\gamma/\ln^{1/3}(\mathrm e/\gamma)$ we have

~~~math
             \frac1m\ln\mathbb E e^{t X}
                   =\frac{t^2}{4}+O(t^3/\gamma).                     \tag{4}
~~~

For the lower bound keep the product of the individual constant Fourier coefficients. Each is $1+t^2/4+O(t^4)$. For the upper bound, the [cubic estimate on arbitrary masks](sparse-signed-counts-and-distinct-binary-sums-on-every-mask.md#arbitrary-gaps-between-the-selected-positions) gives $\ln Z_I(v/2)\ll m v^3/\gamma$ throughout the same range up to $2t$ after decreasing $a$. The cutoff ensures that $e^{-c(\gamma/v)^3}\le\gamma(v/\gamma)^3$.


Expand through degree two, writing $X_2=X(2\xi)$ and $G=\prod_{i\in I}(1+t c_i)$. This gives

~~~math
                   tX=\ln G+mt^2/4+t^2X_2/4+O(mt^3).
~~~

Use Hölder on $G e^{t^2 X_2/4}$ with exponents $b=1+t$ and $b'=1+1/t$. For the first factor,

~~~math
               \ln\mathbb E G^b
                   \le \ln Z_I(bt/2)+O(mt^3)\ll mt^3/\gamma .
~~~

Indeed $b\ln(1+tv)-\ln(1+btv)=O(t^3)$ uniformly for $|v|\le1$ by expanding the logarithms and using $b-1=t$. For the other factor, $X_2$ has the same distribution as $X$ because $p$ is odd. At $v=b't^2/4\le t$ we have

~~~math
             \ln\mathbb E e^{v X_2}\le
                      \ln Z_I(v/2)+O(mv^2)\ll mt^2 .
~~~

Multiplication by $1/b'\le t$ gives $O(mt^3)$, proving (4).

## Recovering a sharp count

For every fixed $b>0$, (4) implies

~~~math
           \frac{\ln\mathbb E e^{b u X}}{m u^2}\longrightarrow b^2/4 .
~~~

Taking $b=2$ in the exponential Markov bound proves the upper bound in (2), also with both signs and arbitrary fixed phases by (3). For the lower bound take $\eta>0$, $b=2(1+\eta)$ and weight the uniform law by $e^{bu X}$, normalized to probability. Under this law

~~~math
                   1\le X/(mu)\le1+2\eta
~~~

with probability tending to one. Indeed exponential Markov bounds with the two parameters $b\pm2\eta$ each give a tail at most $\exp((-\eta^2+o(1))mu^2)$. Removing the tilt gives a lower log rate at least $b^2/4-b(1+2\eta)$. Send $\eta$ down to zero to obtain (2).
