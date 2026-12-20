# The cost of one translation for ordinary binary sums

## A matrix inequality at every prime

Let $p$ be odd, $x\ne0\bmod p$ and $\mu$ the law of a uniform binary sum of $1,x,\ldots,x^{m-1}$. Put

~~~math
 W=\sum_y\mu(y)^2,\qquad q=\frac{\sum_y\mu(y)\mu(y-x^m)}{W}.
~~~

The relative cost of translation by $x^m$ is $1-q=\sum_y(\mu(y)-\mu(y-x^m))^2/(2W)$. Adding one more bit changes the collision probability from $W$ to $W(1+q)/2$.

Form the [ordinary collision matrix](the-mahler-infimum-in-a-matrix-of-ordinary-binary-collisions.md#a-rational-finite-experiment) $K$ at length $m+1$, including the new bit. For any $L>0$ let $z=1-[(I+LK)^{-1}]_{mm}$. Then

~~~math
              \boxed{\displaystyle q^2\le z\left(1+\frac{2q}{LW}\right).}    \tag{1}
~~~

In particular if the denominator $LW$ is large then $1-q\ge 1-\sqrt z-2/(LW)$. The bound is pointwise in $p,x$ with no exceptional pairs.

Use phases in radians on $\mathbb T^{m+1}$ and the uniform average $\langle\cdot\rangle$ on the $p$ points $\theta_i=2\pi a x^i/p$ for $a\bmod p$. Write $f=\prod_{i<m}\cos^2(\theta_i/2)$, so that $\langle f\rangle=W$ and $\langle f\cos\theta_m\rangle=Wq$. For any real vector $v$ write $\partial$ for differentiation on the torus in direction $v$. Although the average is discrete, we have

~~~math
       \frac1W\left\langle f(\partial\ln f)^2\right\rangle
                                 \le\sum_{i\lt m}v_i^2 .                    \tag{2}
~~~

Indeed $f>0$ at the sampled points. Use $f(\partial\ln f)^2=\partial^2f-f\partial^2\ln f$. The average of $\partial^2 f$ is nonpositive since $f$ has nonnegative Fourier coefficients and the average keeps just the returning frequencies. Also

~~~math
              -\partial^2\ln f=\tfrac12\sum_{i\lt m}v_i^2\sec^2(\theta_i/2).
~~~

Removing one factor from $f$ at most doubles its average, because the removed factor has constant coefficient $1/2$ and all Fourier coefficients are nonnegative. This proves (2).

The average derivative of $f\sin\theta_m$ need not vanish. Its exact size is controlled by the full collision matrix. Let $D$ be the difference of two independent binary words of length $m+1$. Fourier expansion of the sine gives

~~~math
 \begin{aligned}
 \langle\partial(f\sin\theta_m)\rangle
    &=2\,\mathbb E\left[D_m(v\cdot D)\mathbf1_{D(x)=0}\right],
   \\ \mathbb E[D_m^2\mathbf1_{D(x)=0}]&=Wq/2 .
 \end{aligned}
~~~

The factors of two follow from the probabilities $1/4$ of each sign. By Cauchy–Schwarz the absolute derivative average is at most $`\sqrt{2Wq\,v^{\mathsf T}Kv}`$. Expanding the derivative by the product rule and using (2) with $\langle f\sin^2\theta_m\rangle/W\le1-q^2$ yields

~~~math
            q|v_m|\le\sqrt{1-q^2}\,\|v_{\lt m}\|_2+
                                  \sqrt{2q\,v^{\mathsf T}Kv/W}.
~~~

Normalize $`\|v\|^2+L v^{\mathsf T}Kv=1`$ and maximize $v_m^2$, giving $1-z$. Cauchy–Schwarz in the last display gives $q^2(1-z)\le z(1-q^2+2q/(LW))$, proving (1).

## Exact relations and a single frequency

Take $v$ orthogonal to every returning difference of length $m+1$. The second term in the preceding inequality vanishes, so

~~~math
                q^2\le1-\frac{v_m^2}{\|v\|_2^2}\qquad(v\ne0).
~~~

Suppose all these differences are divisible by a monic integer polynomial $P$ with $H=\ln M(P)>0$. The projection argument in the [proof of (4)](the-mahler-infimum-in-a-matrix-of-ordinary-binary-collisions.md#a-bound-outside-an-exponentially-small-exceptional-set) gives $q\le e^{-H}$. If $\deg P>m$ this follows from $q=0$. This also holds for ordinary binary sums in $\mathbb Z[T]/(P)$ when $P$ has unit ends. Use the full character torus of this free abelian group instead of the finite average. There each power is nonzero, the zero sets of the cosine factors have Haar measure zero, and after cancellation the terms in (2) are integrable. Thus

~~~math
          \boxed{\displaystyle \frac{W_{m+1}}{W_m}\le
                            \frac{1+e^{-H}}2 .}                        \tag{3}
~~~

Here $W_j$ denotes the collision probability at width $j$. This is an individual step bound, even when successive ratios are not monotone.

Here is a sufficient condition using only **one frequency**. Let $m$ now be the bit length of $p$, assume $\mathop{\rm ord}_p(x)\ge m$, and suppose there is $\xi\ne0$ with

~~~math
                t_i=[\xi x^i]_p/p,\qquad
                \sum_{i=0}^{2m} t_i^2\le m^{-3} ,                     \tag{4}
~~~

using centered representatives. Then at sufficiently large $m$ all binary differences through length $m+1$ vanish at $x$ exactly when they vanish at one fixed nontorsion algebraic unit of degree at most $\ln p/\ln m$, provided there is a nonzero vanishing difference. If there is none then $q=0$.

To prove this let $r$ be the real rank of $(t_{i+j})_{0\le i,j\le m}$. Each nonzero minor has magnitude at least $1/p$ because the matrix is integral plus a rational rank-one matrix with denominator $p$. Hadamard gives $1/p\le m^{-3r/2}$, hence $r\le2\ln p/(3\ln m)$. Every returning difference annihilates every row exactly. Each pairing is integral and has magnitude at most $`\sqrt{m+1}\,m^{-3/2}<1`$.

Let $V$ be the rational kernel of this matrix, viewed as polynomials of degree at most $m$. The primitive gcd of $V$ vanishes at $x$ modulo $p$. Indeed the vector $t$ annihilates shifts $0,\ldots,m$ of all these polynomials. Their rational span after shifting contains the gcd by the [bounded Bézout argument](one-edge-at-every-multiplier-with-a-frequent-return.md#extracting-a-polynomial-from-the-short-rows). Reducing its zero pairing modulo one proves the assertion as $\xi\ne0$. The gcd has degree at most $r$ by dimension.

Take an irreducible factor $P$ vanishing at $x$. It has unit ends since it divides a nonzero ternary word and cannot be $T$. A cyclotomic factor of order $s$ would have $s\ge m$ and degree $\varphi(s)\gg s/\sqrt{\ln(2s)}$, impossible by the rank bound. The elementary totient estimate is given in the same reference. Thus $P$ supplies the claimed unit, and converse vanishing follows by reduction. In particular $q\le e^{-H}$ at the original prime.

## The minimum at every large bit length

Let $E_n$ be the minimum of $1-q$ over all $n$-bit primes and $x$ of order at least $n$ satisfying (4) with $m=n$. For $h$ the infimum of log measures of nontorsion units,

~~~math
  \boxed{\displaystyle
       1-e^{-h}\le\liminf_n E_n\le\limsup_n E_n\le 2(1-e^{-h}).}        \tag{5}
~~~

In particular if the gap fails, $E_n$ tends to zero along **all** bit lengths. The lower bound has just been proved. For the upper bound we need to make a good individual step occur at an arbitrarily prescribed length, as successive collision ratios need not be monotone.

Fix a nontorsion unit $\beta$ of degree $d$ and log measure $H<(\ln2)/2$. Let $C_i$ be the collision probability for length $i$ at $\beta$. By the [embedding count](opposite-roots-of-one-random-polynomial-and-a-consecutive-ratio.md#why-the-strict-inequality-is-the-growth-question), $C_i\ge e^{-iH}(6i)^{-d}$. Telescope the negative log ratios between $\lceil n^{1/4}\rceil$ and $\lfloor n^{1/3}\rfloor$. There is an $m$ in this interval with

~~~math
                         C_{m+1}/C_m\ge e^{-H-o(1)} .
~~~

We will arrange $x^\ell=y$ at a reduction $y$ of $\beta$, with $\lfloor n/\ell\rfloor=m$. We first specify how to choose the prime and $\ell$.

For the fixed field $K=\mathbb Q(\beta)$ choose a constant $B$ so that no unit of $K$ has positive log measure at most $dH/B$. This is possible since the coefficients of the possible minimal polynomials of degree at most $d$ are bounded at bounded measure. If all prime factors of $\ell$ exceed $B$, then any $\alpha$ with $\alpha^\ell=\beta$ has degree $\ell$ over $K$. Indeed for $e=[K(\alpha):K]$ take $g=\gcd(e,\ell)=a\ell+be$. Then

~~~math
        \gamma=\beta^a N_{K(\alpha)/K}(\alpha)^b\in K,
                 \qquad \gamma^\ell=\beta^g .
~~~

If $e<\ell$, then $\ell/g>B$. Hence $\gamma$ is a nontorsion unit of log measure at most $gH/\ell$, by summing the log positive parts over the embeddings of $K$, a contradiction.

There are $\gg_\beta 2^n/n$ primes in the bit interval admitting a reduction $y$ of order at least $n$ by the [fixed-field argument](opposite-roots-of-one-random-polynomial-and-a-consecutive-ratio.md#why-the-strict-inequality-is-the-growth-question). Choose one with $2^{\omega(p-1)}\le n^4$, where $\omega$ counts distinct prime factors. Indeed the sum of $2^{\omega(k)}$ through $2^n$ is at most the sum of the divisor counts there, bounded by $2^n(1+n\ln2)$.

In the interval $(n/(m+1),n/m]$ avoid all primes dividing $p-1$ and all those up to $B$. Here are details that do not require prime distribution in short intervals. There are $s=O_\beta(\ln n)$ forbidden primes, their reciprocal sum is at most $\ln(s+1)$ and the product of one minus their reciprocals is at least $1/(s+1)$, by comparison with $2,\ldots,s+1$. Truncate inclusion-exclusion for the avoiding count at the first odd integer $t\ge20\ln\ln n$, giving a lower bound. The density error from the full product is at most

~~~math
           \frac{(\ln(s+1))^{t+1}}{(t+1)!}=o(1/\ln n)
~~~

by the next Bonferroni term. The total rounding error is at most $(s+1)^{t+1}=n^{o(1)}$, whereas the interval length is $\gg n^{1/3}$. Hence we may choose such an integer $\ell$ and solve $x^\ell=y$, as $\ell$ is coprime to $p-1$. We have $\mathop{\rm ord}_p(x)\ge n$.

The minimal polynomial of $\alpha$ is $P(T^\ell)$ for $P$ the minimal polynomial of $\beta$, by the degree just proved. Its log measure is $H$ and it vanishes at $x$ modulo $p$. Every ternary difference through degree $n$ vanishes at $x$ exactly when it vanishes at $\alpha$. Otherwise a nonzero norm divisible by $p$ has magnitude at most $(n+1)^{d\ell}e^{nH}<p$, since $\ell\le n^{3/4}$. At $\alpha$ the sums split into independent residue classes of exponents modulo $\ell$, because $1,\alpha,\ldots,\alpha^{\ell-1}$ are linearly independent over $K$. The class gaining a bit at exponent $n$ has exactly $m$ earlier bits. The ordinary ratio at $x$ is therefore exactly $C_{m+1}/C_m$.

Finally (4) holds at this same pair. A sum of $n^6$ independent binary words on $2n+1$ sites has at most $\exp((2n+1)H+O(d\ell\ln n))$ distinct values by the same embedding count at $\alpha$, since the coefficient sum is at most $(2n+1)n^6$. Reduction can only decrease this number. Thus its collision probability is at least $e^{-2nH-o(n)}$. By Fourier inversion, in the absence of a nonzero frequency satisfying (4) the probability is at most

~~~math
                  1/p+\exp(-\pi^2 n^3)
~~~

using $\cos^{2n^6}(\pi t)\le\exp(-\pi^2 n^6 t^2)$ on centered turns. This contradicts $2H<\ln2$. Hence $E_n\le 2(1-e^{-H-o(1)})$ for every sufficiently large $n$. Letting $H$ decrease to $h$ proves (5). The remaining issue is a positive lower bound independent of the bit length.
