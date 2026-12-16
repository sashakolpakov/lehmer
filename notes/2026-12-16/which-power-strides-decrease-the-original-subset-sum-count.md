# Which power strides decrease the original subset-sum count?

Write $n=\lceil\log_2 p\rceil$, $D=(\ln n/\ln\ln n)^3$, and $Y_m(x)$ for the number of ordinary subset sums of $1,x,\ldots,x^{m-1}$ in the prime field. Set $g=n^{-1}\ln Y_n(x)$. All comparisons below use the same width $n$.

On a density-one set of primes take any $x$ of order above $2n^2$ with $Y_n(x)\le\sqrt p/(\sqrt{\ln p}\,\ln\ln p)$. There is an integer $s<n$ such that for **every** $2\le j\le n^2$ coprime to $p-1$ with least prime factor at least $D/5$,
~~~math
 \begin{array}{ll}
 j\mid s:     & \displaystyle \ln\frac{Y_n(x)}{Y_n(x^j)}
                         \ge c j Y_n(x)^{-1/j}>0,\\[4pt]
 j\nmid s:    & Y_n(x^j)>p^{0.51}.
 \end{array}                                                         \tag{1}
~~~
Here $c>0$ is absolute. The first line holds for **every** divisor $j\ge2$ of $s$, without coprimality or size restrictions on its prime factors. Thus each tested stride either strictly decreases the count or increases it beyond the square-root scale. The tests recover the full part of $s$ supported on the allowed prime factors, including their exponents.

There is also an **all-prime** statement at the lower edge of the current estimate. Take any sequence of primes and multipliers of order at least $n$ with $gD\to9/4$. There is a single algebraic unit $\alpha$ at each mark such that, writing $e_j=[\mathbb Q(\alpha):\mathbb Q(\alpha^j)]$,
~~~math
             \frac{\ln Y_n(x^j)}{\ln Y_n(x)}
                   =(1+o(1))\frac{j}{e_j}.                          \tag{2}
~~~
The error is uniform for $1\le j\le J(n)$ whenever $J(n)g\to0$. In particular, the only possible limits for a fixed $j$ are in $\{j/e:1\le e\le j\}$. Under $j\mid s$ the ratio tends to one from below for each fixed $j\ge2$, where $s$ is the exponent gcd of the minimal polynomial of $\alpha$. The theorem does not presume any sequence attains the coefficient $9/4$.

## Two comparisons of finite native words

For a nonzero algebraic integer $\alpha$ let $K_m(\alpha)$ count its native binary endpoints. Over $\mathbb Q(\alpha^j)$ the powers $1,\ldots,\alpha^{e_j-1}$ are linearly independent and $e_j\le j$. Use $e_j$ disjoint classes of positions modulo $j$ in a width-$jn$ word. Their choices of endpoints at $\alpha^j$ give distinct full endpoints. On the other hand $j$ contiguous length-$n$ blocks give an upper bound. Hence
~~~math
                    K_n(\alpha^j)^{e_j}\le K_{jn}(\alpha)
                                          \le K_n(\alpha)^j.          \tag{3}
~~~

For a sharper comparison when $e_j=j$, put $n=jh+r$ with $0\le r<j$. Write $A_i=K_i(\alpha^j)$ and $K=K_n(\alpha)$. The full partition splits into $j$ independent lanes, giving $K=A_h^{j-r}A_{h+1}^r$. Suppose $K\le2^{(1/2+o(1))n}$ and the minimal polynomial $P$ of $\alpha$ has degree below $n$ and is a nontorsion unit polynomial. We use $e_j=j$, equivalently $P(T)=R(T^j)$: one direction follows by degree, and in the other $R$ must be the minimal polynomial of $\alpha^j$. In particular $j\le\deg(P)/2$, since a nontorsion unit has degree at least two. If $A_h=2^h$, then $K\ge2^{jh}\ge2^{2n/3}$ since $h\ge2$, a contradiction. Choose a shortest signed binary difference at $\alpha^j$, of degree $k<h$ and weight $t\le k+1$, with its initial power of $T$ removed. At width $k$ the endpoint count is $2^k$, so $K\ge2^{jk}$ and $2^{-t}\ge K^{-1/j}/2$.

At the boundary of contiguous blocks of lengths $u,v\in\{h,h+1\}$ shift the difference so its constant coefficient lies at the last bit of the first block. Freeze the $t$ occupied sites to the digits of one side of this relation. Among the other positions one can realize at least $2^{-t}A_u A_v$ distinct endpoint pairs: freeing the $t$ frozen sites adds at most a factor $2^t$, and fixing them merely translates the choices on the other sites. Flipping the frozen digits to the other side gives the same joined endpoint with a nonzero change in its first coordinate. All these edges on the pairs are translates by one nonzero vector in a characteristic-zero vector space and have distinct starting points. They form disjoint paths. The number of joined endpoints is therefore at most $(1-2^{-t})A_u A_v$. Pair off the $j$ contiguous blocks, allowing one unpaired block. Each pair gives this saving and the product of all the separate counts is $K$. Thus
~~~math
       \ln K-\ln K_n(\alpha^j)
           \ge \lfloor j/2\rfloor\,2^{-t}
           \ge (j/6)K^{-1/j}.                                        \tag{4}
~~~
[Boundary comparison for exact native minimizers](../../research/lehmer-mahler-measure/why-exact-subset-sum-minimizers-mix-exponent-classes.md#counting-a-relation-across-a-boundary)

## From native words to a strict comparison in the prime field

Use the square-root inverse, its density-one discriminant sieve, and its list of $p^{o(1)}$ bounded-measure polynomials on each dyad. It supplies a marked unit $P$ with $P(x)=0\bmod p$, degree $d<n$ and log measure $H$. Put $s=\gcd\{i>0:[T^i]P\ne0\}$. For every tested $j$ coprime to $p-1$ the known degree identity is $e_j=\gcd(j,s)$. The identity $e_j=j$ whenever $j\mid s$ needs no condition on $p-1$. [Square-root inverse and composite degree identity](how-prime-stride-failures-determine-the-exponents-of-one-polynomial.md#the-degree-of-a-power-at-a-prime-of-residue-degree-one)

The native representative sieve yields, at every marked root on a density-one set, simultaneously over the list,
~~~math
        1/K\le 1/Y_n(x)\le 1/K+p^{-1+o(1)} .
~~~
Indeed choose one representative word per native endpoint and average collisions of pairs of different representatives over dyadic primes. Each different pair costs only dyadic prime divisors of a nonzero norm of log absolute value $O(n\ln n)$. The same estimate works for $\alpha^j$ for all $j\le n^2$ at $x^j$: a nonzero difference there has absolute log norm at most $d\ln n+n jH$ taken from $\mathbb Q(\alpha)$. Each prime carries at most $d$ marked roots per source. Summing over the list and the strides costs $p^{o(1)}$ in the dyadic sum of excess probabilities, giving the simultaneous error by Markov's inequality. [Representative sieve, (2)](../2026-12-15/the-full-width-binary-count-at-radicals-of-the-golden-ratio.md#comparing-full-width-supports-at-many-polynomials-at-once)

The original square-root upper bound gives $K/Y_n(x)\le1+p^{-1/2+o(1)}$. If $j\mid s$, apply (4) and $Y_n(x^j)\le K_n(\alpha^j)$. The $p^{-1/2+o(1)}$ loss is smaller than the gain $\gg j K^{-1/j}\gg p^{-1/4-o(1)}$ for every $j\ge2$. This proves the first line of (1).

If a tested $j$ does not divide $s$, $j/e_j\ge D/5$. Louboutin's bound gives $H\ge(9/4-o(1))/D$, so $M(\alpha^j)^2=\exp(2jH/e_j)>12/5$. The native fair collision probability is at most $2^{-n}\vartheta((\ln2)M(\alpha^j)^2)^n$, with $\vartheta(v)=\sum_{a\in\mathbb Z}e^{-va^2}$. For $z=2^{-12/5}<0.19$ the theta factor is at most $1+2z/(1-z^3)<7/5$, by bounding consecutive positive-square gaps below by three. Thus the native support exceeds $(10/7)^n$. Since $\log_2(10/7)>0.51$, the representative sieve at $j$ proves the second line of (1). [Native Gaussian and degree estimates](how-prime-stride-failures-determine-the-exponents-of-one-polynomial.md#transfer-at-the-first-two-possible-widths)

For $g\to0$ there is a smaller cutoff. Fix $\epsilon>0$ and allow primes at least $(4/9)(1+\epsilon)gD$. For the resulting tested $j\nmid s$ the log measure $u=jH/e_j$ is at least $(1+\epsilon/2)g$. The native log support per site is at least $I(u)=(1-e^{-2u})/2$. This function increases and $I(u)\sim u$ as $u\downarrow0$. Thus $g_n(x^j):=n^{-1}\ln Y_n(x^j)\ge(1+\epsilon/4)g$ eventually, by the representative sieve. Indeed the sieve gives $g_n(x^j)\ge\min(I(u),\ln2-o(1))-(\ln2)/n$, and $ng\to\infty$ by the degree lower bound together with the measured-rate inverse. The strict-decrease criterion for divisors is unchanged. [Native atom bound at every width](the-ordinary-growth-rate-and-cubic-valuation-from-one-short-binary-collision.md#the-marked-factor-and-the-protected-widths)

## The terminal generator

Allow moves $x\mapsto x^\ell$ for primes $D/5\le\ell\le n$ coprime to $p-1$, keeping a move only when it decreases $Y_n$. Write $s_*$ for the part of $s$ supported on the allowed primes. Every path that takes decreasing moves until none remains terminates at the **same** element $x^{s_*}$. In fact the exponents reachable from $x$ by decreasing moves are precisely the divisors of $s_*$. To check a move from $x^a$ with $a\mid s_*$, use the native source $\alpha^a$ of that mark. Its minimal polynomial has exponent gcd $s/a$, its degree is $d/a$, and its log measure is $H$. If $a\ell\mid s_*$, its native count at width $n$ is at most $K$ by the lane comparison. Equations (4) and the simultaneous sieve prove the strict drop from $x^a$ to $x^{a\ell}$. If $a\ell\nmid s_*$, apply the second line of (1) to $a\ell\le n^2$ at the original mark. The order is unchanged at each step.

It suffices to bound the original support rate uniformly below by a positive constant at the high-order marks admitting no decreasing move. Indeed a slow mark in the order range descends to a terminal mark with a count at most as large; any mark initially above the square-root threshold already has a positive exponent. It suffices to work at orders $\sqrt p<r\le (p-1)/2$ on density-one primes by reduction of a fixed hypothetical small unit to a high-order square. Thus the remaining case can be required to have $Y_n(x^\ell)>p^{0.51}$ for every allowed prime move. This maximality of neighboring counts still allows the original count to be much smaller. [Fixed-source reduction to this order interval](how-prime-stride-failures-determine-the-exponents-of-one-polynomial.md#prescribing-the-failing-strides-in-advance)

## All-prime readings at the lower edge

Suppose more generally $gD$ is bounded on a sequence at order at least $n$. The measured-rate inverse supplies a marked nontorsion unit $\alpha$ of degree $d$ and log measure $H$ with
~~~math
 H\le g+O(e^{-c/g}),\qquad d\ll ng/\ln(1/g).
~~~
In particular $d\ln n=o(n)$. For $jg=o(1)$ a nonzero signed difference of width $n$ at $\alpha^j$ has nonzero integral norm bounded above by $n^d e^{njH}<p$. Thus the entire binary partition at $x^j$ agrees with the native partition, simultaneously for every such $j$, including $j=1$. For $e_j=[\mathbb Q(\alpha):\mathbb Q(\alpha^j)]$ the native atom bound at height $u=jH/e_j=o(1)$ and (3) give
~~~math
       (1-o(1))\frac{jH}{e_j g}
       \le \frac{\ln Y_n(x^j)}{\ln Y_n(x)}\le\frac{j}{e_j}.           \tag{5}
~~~
The norm bound uses a minimal polynomial marked at $x$ and does not require an unramified prime. By Louboutin, $H\ge(9/4-o(1))/D$. At $gD\to9/4$ this gives $H/g\to1$ and hence (2). For $e_j=j$ the proof of (4) now transfers directly to the exact native partitions. [Measured-rate degree and measure estimates, (1)](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md)

For example if the ratio at $j=2$ tends to $3/2$, then $\liminf gD\ge3$. Along any subsequence with bounded $gD$, the upper bound in (5) forces $e_2=1$ eventually, so the lower bound gives $g\ge(4/3-o(1))H$. Unbounded $gD$ cannot reduce the lower limit. More generally for a ratio tending to $R>0$ at fixed $j$, the lower limit of $gD$ is at least $(9/4)a/R$ where $a$ is the smallest member of $\{j/e:1\le e\le j\}$ at least $R$, provided this set has such a member. The estimate approaches a positive uniform growth exponent only if one can independently control the readings as the strides grow. The existence of a uniform positive exponent for all eligible multipliers is open.

## The first stride reaching a larger rate

Let $j_u$ be the least positive stride at which $n^{-1}\ln Y_n(x^{j_u})\ge u$. Along any sequence at the all-prime lower edge $gD\to9/4$, if $u\to0$ and $u/(g\ln n)\to\infty$, then
~~~math
                          j_u\sim u/g.                                \tag{6}
~~~
For every fixed $0<u<3/8$ one has instead
~~~math
    u\le\liminf g j_u\le\limsup g j_u\le -\tfrac12\ln(1-2u).
~~~
For small fixed $u$ the upper bound improves to $u+O(u e^{-c/u})$ for an absolute $c>0$. At the other end, for any $u<\ln2-\ln\vartheta(4\ln2)$ one still has $\limsup g j_u\le\ln2$. For instance at every sufficiently large prime of such a sequence some stride below $(\ln2)/g$ gives more than $p^{0.82}$ ordinary sums.

For the lower bound at every prime, taking every $j$th site in a width-$jn$ word and splitting the latter into contiguous length-$n$ blocks gives $Y_n(x^j)\le Y_n(x)^j$. For the upper bound, in a window $[V,(1+\epsilon)V]$ with $V/\ln n\to\infty$ and fixed $\epsilon>0$, a proportion tending to one of the primes $\ell$ satisfy $e_\ell=1$. In fact when $e_\ell=\ell$ one has $\ell\mid d$. When $1<e_\ell<\ell$, the relative norm $b$ of $\alpha$ satisfies $b^\ell=(\alpha^\ell)^{e_\ell}$. Bézout then gives another $\ell$th root of $\alpha^\ell$ in $\mathbb Q(\alpha^\ell)$, so $\mathbb Q(\alpha)$ contains a primitive $\ell$th root of unity. The compositum over all such primes has degree the product of their $\ell-1$, at most $d$. These two types cost $O(\ln n/\ln V)$ primes, compared with $\asymp_\epsilon V/\ln V$ primes in the window. Take $V=(1+\epsilon)u/g$ for (6), use (2), and then send $\epsilon$ to zero. [Power-degree exceptions in a prime window](../../research/lehmer-mahler-measure/prime-strides-with-nearly-all-binary-positions-independent.md#the-exceptional-prime-strides-of-a-single-unit)

For fixed $u$, choose $t<\ln2$ with $I(t)>u$ and take $V=t/g$. For sufficiently small fixed $\epsilon>0$ the width-$n$ norm is below $p$ throughout the window because $d\ln n=o(n)$ and $(1+\epsilon)t<\ln2$. The same proof at a degree-preserving prime gives native rate at least $I(\ell H)>u$ eventually. Let $\epsilon$ decrease to zero and then $t$ decrease to $I^{-1}(u)$. The stronger native lower bound $t(1-O(e^{-c_0/t}))$ valid at small $t$ permits $t=u+O(u e^{-c/u})$ with a smaller positive absolute $c$. Finally the native theta estimate gives a lower rate of $\ln2-\ln\vartheta((\ln2)e^{2t})$ at a powered log measure $t$. This continuous expression exceeds $0.82\ln2$ for $t$ sufficiently close to $\ln2$ from below, since $\vartheta(4\ln2)\le1+(2/16)/(1-16^{-3})<2^{0.18}$. [Small-measure binary collision estimate](../2026-12-12/the-mahler-exponent-of-the-zero-sector-for-adjacent-swaps.md#a-fair-collision-on-independently-retained-sites)
