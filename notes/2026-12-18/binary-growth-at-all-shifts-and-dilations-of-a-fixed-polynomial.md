# Binary growth at all shifts and dilations of a fixed polynomial

Fix an integer Laurent polynomial $f$ with at least two nonzero terms. For every nontorsion algebraic unit $\alpha$ of sufficiently small positive log Mahler measure, the binary sums at **every**

~~~math
                 z=\alpha^a f(\alpha^b),
             \qquad a,b\in\mathbb Z,\quad b\ne0,
~~~

are distinct at every width. The positive measure threshold depends only on $f$. Both exponents are unrestricted. For instance, this includes the sum and the difference of any two different powers, wherever the powers occur. The following transfer gives a test for exponential growth of the ordinary subset sums in a prime field from one collision at such a secondary multiplier.

## The relative norm removes the shift

Write $H=\ln M(\alpha)$, $d=[\mathbb Q(\alpha):\mathbb Q]$ and $h$ for the absolute logarithmic Weil height. For small enough $H$, Smyth's theorem gives a field involution $\iota$ with $\iota\alpha=\alpha^{-1}$. Set $\beta=\alpha^b$ and $G(T)=f(T)f(T^{-1})$. The function $G$ is a symmetric Laurent polynomial with nonzero leading and trailing coefficients. Its poles at zero and infinity have the same positive order, the exponent span of $f$. In particular $G$ is nonconstant. One has

~~~math
                         z\,\iota z=G(\beta).
~~~

Suppose the assertion fails along a sequence with $H\to0$. Each $z$ is either zero or a nonzero root of a signed word with coefficients $-1,0,1$. In the latter case it is a unit with all conjugates strictly inside the circle of radius two, and $2D h(z)\le1+\ln(D+1)$ for $D=[\mathbb Q(z):\mathbb Q]$ by Jensen's formula. Thus in both cases every conjugate of $G(\beta)$ has modulus at most four. The two poles give a constant $B_f>1$ with $B_f^{-1}\le|\sigma\beta|\le B_f$ for every embedding $\sigma$. [Smyth's lower bound](https://doi.org/10.1112/blms/3.2.169) · [Signed-root height estimate](one-ratio-with-a-late-first-binary-collision-and-its-relative-norm.md#a-uniform-bound-on-how-many-ratios-can-collide)

The house of $\alpha$ for $b>0$, or of $\alpha^{-1}$ for $b<0$, exceeds $2^{1/(4d)}$ by Dimitrov's theorem. Hence $|b|/d\le4\ln B_f/\ln2$ and $h(\beta)=|b|H/d\to0$. Since $\beta$ is nontorsion, Northcott finiteness implies its degree tends to infinity and it eventually avoids any fixed finite set. If $z$ has bounded degree on a subsequence, it belongs there to a finite list by the root modulus bound, including the possible value zero. Then $z\iota z$ belongs to a finite list as well, and the nonconstant $G$ gives only finitely many possible $\beta$. Thus eventually $z\ne0$ and its degree tends to infinity. The signed-word bound now gives $h(G(\beta))\le2h(z)\to0$. [Dimitrov, Theorem 1](https://annals.math.princeton.edu/articles/22975)

Bilu's equidistribution theorem applied to $\beta$ gives instead

~~~math
 \liminf h(G(\beta))
 \ \ge\ \int_0^1 \log^+|G(e^{2\pi i t})|\,dt
 =\int_0^1\log^+|f(e^{2\pi i t})|^2\,dt\ >0.
~~~

Indeed the archimedean average contributes to the height. The test function $\log^+|G|$ is continuous and bounded on the compact annulus containing the conjugates, with value zero at zeros of $G$. Extend it continuously and boundedly outside this annulus before applying equidistribution. Parseval gives $\int_0^1|f(e^{2\pi it})|^2dt=\sum_i|f_i|^2\ge2$. Continuity then gives strict positivity of the displayed integral. This contradiction proves the assertion. [Bilu, Theorem 1.1](https://people.math.harvard.edu/~demarco/Math295/Bilu_equidistribution.pdf)

## A single collision in the prime field

For $n=\lceil\log_2p\rceil$, let $Y_n(x)$ count the sums of subsets of $1,x,\ldots,x^{n-1}$ at a prime $p$ and let $K_n(y)$ be the reciprocal probability that two independent fair binary words have the same sum at $y$. Fix $0\le\delta<1/3$ and a prescribed cap $J(p)\ge1$ with $J(p)\le p^{\delta+o(1)}$. For a density-one set of primes and some $c_f>0$, at all sufficiently large retained primes, simultaneously for all $x$ of order at least $n$ with $Y_n(x)\le e^{c_fn}$, and all $|a|,|b|\le J(p)$ with $b\ne0$, put $y=x^a f(x^b)$. Then

~~~math
                    Y_n(y)\ \ge\ K_n(y)\ \ge\ p^{1-3\delta-o(1)} .
~~~

For fixed $0<\kappa<(1-3\delta)\ln2/\ln3$, after removing another density-zero set of primes, **all** the binary sums at each such $y$ are distinct through width $\lfloor\kappa n\rfloor$. Thus a single collision there gives $Y_n(x)> e^{c_fn}$ at the original multiplier. In particular the estimate applies to every pair of different sites in the original word for $f(T)=1+T$ or $1-T$, using $J(p)=n$. The full-width estimate then gives $p^{1-o(1)}$ sums at every such two-site reading if $x$ is sufficiently slow.

For the proof put $X=2^{n-1}$ and choose $c_f$ small enough that the marked inverse theorem supplies a native source $\alpha$ with measure below the threshold proved above. The possible minimal polynomials have degree at most $n$, bounded log measure and list size $X^{o(1)}$. On the dyad $X<p<2X$ put $J=\max J(p)\le X^{\delta+o(1)}$. For every pair $a,b$ as above, at its native target each nonzero signed word $W$ of width at most $n$ has nonzero algebraic-integer value $W(\alpha^a f(\alpha^b))$. Its norm has logarithmic absolute size $O_f(n^2+nJ)$: at each embedding a single copy of $z$ costs at most $`\ln\|f\|_1+O_f(J)|\ln|\sigma\alpha||`$ in positive log modulus, and the sum of the absolute logs over embeddings is $2H$. A prime-field vanishing charges a prime divisor of this norm. Thus for one signed word the total prime charges over all sources and exponent pairs are at most $X^{3\delta+o(1)}$. [Marked inverse and catalogue](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md)

For the short collision assertion, sum this bound over at most $3^{\lfloor\kappa n\rfloor}$ nonzero words. For the full-width estimate, average over the difference $W$ of two independent fair words, charging only on $W\ne0$. The expected total charge remains $X^{3\delta+o(1)}$. By Markov's inequality, off $o(X/\ln X)$ primes the charge probability summed over all targets at a single prime is at most $X^{-1+3\delta+o(1)}$ (one may multiply the average per prime by $(\ln X)^2$). The total probability of a collision at any given target is bounded by this quantity plus $2^{-n}$ for the identically zero word. Cauchy–Schwarz gives $K_n(y)\le Y_n(y)$. The exceptional proportions tend to zero on dyads, giving the asserted natural prime density. Forcing a secondary collision for every hypothetical counterexample at the original multiplier remains open.

## At every prime for a bounded collision width

There is a direct bound with no exceptional primes. For $m\ge2$ suppose a nonzero signed word of width $m$ vanishes at $x^a f(x^b)$, and put $A=\max(1,|a|,|b|)$ with $b\ne0$. Then for every sufficiently large prime and every eligible $x$,

~~~math
   \frac{\ln Y_n(x)}{n}
       \gg_f \min\left\{1,\frac{\ln(2+m)}{m},\frac{n}{mA}\right\}.
~~~

In particular one collision at fixed width is enough for exponential growth at every prime for all shifts and dilations of size $O(n)$. To prove the bound use $g=(\ln Y_n(x))/n$. If $g$ is small, the same all-prime inverse gives $H\ll g$ and $d\ll ng/\ln(2+1/g)$, and the native target has no collision. The nonzero integer norm divisible by $p$ has logarithm at most $`d\ln m+(m-1)(d\ln\|f\|_1+O_f(A)H)`$. This is $O_f(m(d+AH))$. Thus either $g\gg_f n/(mA)$ or $mg/\ln(2+1/g)\gg_f1$, which implies $g\gg_f \ln(2+m)/m$. Fixed $g$ above the inverse threshold already satisfies the asserted bound. [Degree and measure estimates from the all-prime inverse](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md)
