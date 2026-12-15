# A gap from one strict power saving for ordinary binary subset sums

For each odd prime $p$, set $n=\lceil\log_2 p\rceil$. Write $`A_j(y)=\{\sum_{i<j}b_i y^i:b_i\in\{0,1\}\}`$ in $\mathbb F_p$. In a maximum over $x$ require only $x\in\mathbb F_p^\times$ and $`\mathop{\mathrm{ord}}_p(x)\ge n`$. For each fixed positive integer $m$ define

~~~math
       C_m=\limsup_{p\to\infty}\max_x
              \frac{\log|A_n(x^m)|}{\log|A_n(x)|}.
~~~

**Theorem.** Either $C_m=m$ at every positive integer, or $\sup_m C_m<\infty$. The bounded case is equivalent to a uniform positive lower bound for $n^{-1}\log|A_n(x)|$ over the eligible marks at sufficiently large primes. Thus it suffices to prove **one** strict power saving $C_m\le m-\delta$ for a fixed integer $m$ and fixed $\delta>0$. Such a saving implies that every nontorsion algebraic unit has log Mahler measure at least

~~~math
                       \min\{(\log2)/m,\ \delta/m^2\}.                  \tag{1}
~~~

The first four values are exactly $C_m=m$. For $m\ge5$ one has $C_m\ge\log2/\log(1.1762808\ldots)>4.26$, where the denominator uses the exact Salem root of the degree-ten Lehmer polynomial. The first possible test is $m=5$. Each $C_m$ still involves unbounded primes.

The degree-ten example and the block upper bound already appear in the earlier five-powers calculation. Here the strict-saving criterion concerns the extremum over **all** eligible multipliers and converts any saving into the numerical height bound (1). The simultaneous comparison for a chosen algebraic source and the actual prime is proved separately. [Degree-ten example and block bound](../2026-12-11/the-first-five-powers-of-a-lehmer-root-at-a-density-of-primes.md) · [Comparison at individual passing marks](which-powers-can-preserve-the-binary-subset-sum-rate-at-one-prime.md)

## The dichotomy and the quantitative implication

Padding a word at $x^m$ into the positions divisible by $m$ and splitting it into $m$ consecutive blocks of width $n$ gives $|A_n(x^m)|\le |A_n(x)|^m$. If all eligible marks eventually have $\log|A_n(x)|\ge cn$, the numerator is at most $n\log2$, so $C_m\le(\log2)/c$ uniformly in $m$.

Conversely, failure of the uniform rate supplies nontorsion algebraic units of arbitrarily small log Mahler measure by the single-multiplier inverse theorem. For any such unit, group its conjugates according to whether their quotients are roots of unity and multiply within each class. The products form the conjugates of a unit with the **same** log measure $H$ and no torsion quotient between distinct conjugates. Use that unit $\alpha$ below. In particular $\alpha^m$ has the same degree and log measure $mH$. [All-prime inverse, (1)](how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md) · [Proof of the conjugacy-class reduction](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md)

Fix the unit and $m$ with $mH<\log2$. At arbitrarily large completely split primes there is a scalar reduction $x$ of order at least $n$. Indeed the logarithm of the product of the nonzero norms of $\alpha^j-1$ for $j\le\lceil\log_2(2X)\rceil$ is $O_\alpha((\log X)^2)$, which excludes a vanishing proportion of dyadic primes. At every sufficiently large such prime, reduction preserves the whole binary partition both at $\alpha$ and at $\alpha^m$. At either source a nonzero signed word has nonzero norm of magnitude at most $n^d e^{(n-1)mH}<p$. Over the number field, the archimedean box count gives $\log|A_n(\alpha)|\le nH+O_\alpha(\log n)$. At $\alpha^m$ the degree-independent binary bound gives $n^{-1}\log|A_n(\alpha^m)|\ge f(mH)$, where $f(t)=(1-e^{-2t})/2$. Consequently

~~~math
                         C_m\ge f(mH)/H\qquad(mH<\log 2).              \tag{2}
~~~

Letting $H\downarrow0$ proves that failure forces $C_m=m$ for every fixed $m$. More quantitatively $f(t)\ge t-t^2$ for all $t\ge0$. Equation (2) gives (1), including the alternative $mH\ge\log2$. For small $mH$ the refined native estimate also gives $C_m\ge m(1-C\exp(-\sigma/(mH)))$ with an absolute $C$ and $\sigma=\pi^2/(2e)$. A relative saving $\delta/m$ therefore gives $mH\ge\sigma/\log(Cm/\delta)$ in that small-height range after enlarging $C$. [Elementary native binary bound](an-explicit-all-prime-bound-for-ordinary-binary-words.md) · [Refined pressure bound](how-many-distinct-subset-sums-survive-at-the-predicted-covering-width.md#the-unconditional-rate-on-the-passing-set)

For the explicit lower bounds on $C_m$, the degree-ten Salem root $\tau$ has $\tau^4<2<\tau^5$. At a positive proportion of primes with eligible root $x$, the logarithms of the counts at $x^m$ divided by $n$ tend to $\min(m\log\tau,\log2)$ for every fixed $m$. Appending one binary position changes a log count by at most $\log2$, so the earlier floor-width estimate applies at the ceiling width here. This proves the claimed bounds. [Simultaneous prime estimates, (1)](../2026-12-11/the-first-five-powers-of-a-lehmer-root-at-a-density-of-primes.md)

## Two sums of dilates of the same subset

For a fixed $m$, let $W=m\lfloor n/m\rfloor$ and $B=A_{W/m}(x^m)$. At all sufficiently large primes the two sums in the following identities use unrestricted, independent choices from the same set $B$.

~~~math
               A_W(x)=\sum_{j=0}^{m-1}x^jB,\qquad
               A_W(x^m)=\sum_{j=0}^{m-1}x^{jW}B .                      \tag{3}
~~~

The first groups positions by their residues modulo $m$. The second splits the powered word into $m$ consecutive blocks. Passing from $n$ to $W$ changes each log count by at most $(m-1)\log2$. Each denominator at width $W$ is at least $\log(W+1)$, since addition of a nonzero two-point set gains at least one point before saturation in a prime group. The block upper bound therefore gives a uniform $o(1)$ error in the ratio. In particular the two-scale ratio in (3) has exactly the same limiting extremum $C_m$.

Writing $U=A_W(x)$ and $V=A_W(x^m)$, the defect from the block bound is exactly

~~~math
         m\log|U|-\log|V|
                 =m\log(|U|/|B|)+\log(|B|^m/|V|).
~~~

Both terms are nonnegative. To prove a power saving it suffices to bound their sum below by a fixed positive multiple of $\log|U|$ at one $m$. This allows either expansion in the first sum or repeated representations in the second.

For **every** fixed $m\ge2$, unrestricted choices of $B$ can make the two-scale exponent tend to $m$, even for $x=2$ at almost every prime and precisely the prescribed $W$. Fix $0<\kappa<1/m$, take $X<p\le2X$, and put $N=\lfloor X^\kappa\rfloor$, $`B=\{0,\ldots,N-1\}`$. Here $`\mathop{\mathrm{ord}}_p(2)\ge n`$ since $`2^{\mathop{\mathrm{ord}}_p(2)}\ge p+1`$. The short sum is the entire interval with $(2^m-1)(N-1)+1$ elements for sufficiently large $X$. Over the integers, the translates at successive binary weights overlap or touch because $N\ge2$. Its length is less than $p$.

For each possible $W$ in this dyad, any collision in the long sum gives a nonzero integer polynomial $F$ of degree less than $m$ and coefficients of magnitude less than $N$ with $p\mid F(2^W)$. The leading term dominates the lower terms since $2^W>N$. Also $\log|F(2^W)|=O_m(\log X)$, so each such integer costs $O_m(1)$ primes in the dyad. There are $O_m(N^m)$ polynomials and at most two possible widths. Outside $O_m(N^m)=o(X/\log X)$ primes the long sum has exactly $N^m$ elements. The ratio of log counts tends to $m$.

Thus a strict saving must use a property of the specific coupled set $B=A_{W/m}(x^m)$. The sharp algebraic-dilate lower bound of Conlon and Lim is linear in the cardinality at each fixed tuple of algebraic dilates. Their prime-field estimates treat dilates at specified density. The interval calculation above rules out a uniform exponent saving from the general two-sum configuration (3) alone. [Conlon and Lim, algebraic dilates](https://arxiv.org/abs/2508.18586) · [Conlon and Lim, sums of dilates modulo a prime](https://arxiv.org/abs/2409.17112)

## The limit on marks with exact algebraic binary counts

Let $s(z)=\lim_{j\to\infty}j^{-1}\log|A_j(z)|$ for a nontorsion algebraic unit $z$, counting over the number field. The limit is the infimum by submultiplicativity. Let $`s_*`$ be the infimum of $s(z)$ over all such units, and let $`g_*=\liminf_{p\to\infty}\min_x n^{-1}\log|A_n(x)|`$. For the unrestricted marks the following inequalities hold in the extended reals.

~~~math
       \frac{\log2}{s_*}\le\liminf_{m\to\infty}C_m
       \le\limsup_{m\to\infty}C_m\le\frac{\log2}{g_*}.                \tag{4}
~~~

For an exact limit, let $C_m^{\rm box}$ use the additional two finite measurements $|nA_n(x)|\le\sqrt p$ and $|2nA_n(x)|\le n|nA_n(x)|$. At every sufficiently large passing mark the ordinary count equals its native count at a nontorsion algebraic unit, whence $`n^{-1}\log|A_n(x)|\ge s_*`$. Then

~~~math
                     \lim_{m\to\infty} C_m^{\rm box}
                                     = \frac{\log2}{s_*} .             \tag{5}
~~~

Indeed $`s_*\le\log\tau<0.17`$. Take fixed sources $z$ arbitrarily close to the infimum with $s(z)<0.18$. The bound $s(z)\ge f(H)$ implies $H\le-\tfrac12\log(1-2s(z))<\tfrac12\log2$. The finite measurements thus hold at every sufficiently large eligible reduction of each fixed source, and $n^{-1}\log|A_n(x)|\to s(z)$ there. [Recovery from the two measured sumsets, (6)–(7)](a-degree-and-count-bound-from-adding-the-ordinary-subset-sums-to-themselves.md#recovering-the-exact-degree-from-two-larger-sumsets-at-one-prime)

Some conjugate of $z$ has modulus greater than one. Once $m$ is large enough for its $`m`$th power to have modulus at least two, the leading different bit strictly dominates all earlier bits in a finite word at this conjugate. Thus all the powered binary words are distinct over the number field. For each such fixed $m$, most primes in any large dyad preserve the full *exponent* at every reducing root. To see this, draw two independent fair words. For each possible width and each distinct pair, the norm of its nonzero difference at $z^m$ has logarithm $O_{z,m}(\log X)$, so it can vanish at a reducing root at $O_{z,m}(1)$ primes in $X<p\le2X$. Sum over primes and average pairs. Outside $O_{z,m}(X/\log^2X)$ primes the probability of such an unequal-word collision at any root is at most $(\log X)^2/X$. The equal-word probability is $2^{-n}\le1/p$. The reciprocal collision bound gives $\log|A_n(x^m)|/n\to\log2$. Intersect with the positive-density completely split primes and exclude the low orders as in the proof of (2).

For every sufficiently large $m$ depending on this fixed $z$ we now have $C_m\ge C_m^{\rm box}\ge(\log2)/s(z)$. Taking the infimum over sources proves the lower ends of (4) and (5). Their upper ends follow from $|A_n(x^m)|\le p$ and the respective denominator bounds. For the restricted limsup one can take it over the primes carrying a passing mark, or assign zero when no mark passes. The unconditional bounds (4) leave open whether the positive constants $`g_*`$ and $`s_*`$ agree if a gap exists.

Finally the ordinary generating function $F(r)=\sum_{m\ge1}C_m r^m$ converges for $0<r<1$. If the gap fails then $F(r)=r/(1-r)^2$ identically. If the gap holds then $F(r)=O((1-r)^{-1})$. Even a strict deficit $F(r)<r/(1-r)^2$ at one radius is equivalent to the gap, since the coefficient deficits $m-C_m$ are nonnegative. No strict saving at any fixed $m$ or radius is established here.

## One finite integer comparison at radius one half

The series can also be evaluated before taking any maximum over multipliers. At an eligible $p,x$ let $Y_m=|A_n(x^m)|$, $Y=Y_1$ and $`r=\mathop{\mathrm{ord}}_p(x)`$. Define

~~~math
       D(p,x)=\sum_{m\ge1}2^{-m}\left(m-\frac{\log Y_m}{\log Y}\right)
          =2-\frac{\sum_{j=1}^{r}2^{r-j}\log Y_j}{(2^r-1)\log Y}.
~~~

The identity follows by summing the periodic sequence $\log Y_m$ by residue class modulo $r$. For positive integers $a,b$ with $a<2b$, the assertion $D(p,x)\ge a/b$ is precisely the integer comparison

~~~math
                \left(\prod_{j=1}^{r}Y_j^{\,2^{r-j}}\right)^b
                               \le Y^{(2b-a)(2^r-1)} .                 \tag{6}
~~~

A uniform positive lower bound on $D(p,x)$ is equivalent to the original gap. In the positive-rate case $\log Y_m/\log Y\le M$ for an absolute $M$ at every sufficiently large eligible prime. The terms with $m>M$ then give a positive uniform contribution. If the gap fails, take fixed normalized units of arbitrarily small $H$ as in (2). At every sufficiently large eligible reduction of each such unit all the bounds $\log Y_m/\log Y\ge f(mH)/H-o_{H,m}(1)$ hold simultaneously on any fixed finite range with $mH<\log2$. The tail of the deficit past $L$ is at most $(L+2)2^{-L}$. Taking $L$ first, $H$ second, and the prime last gives arbitrarily small deficits. This proves the equivalence at radius one half while keeping the same mark for all readings.

In fact let $\sigma=\pi^2/(2e)$ and let $t_0<\log2$ be any sufficiently small fixed positive constant for the refined native pressure estimate. At a fixed normalized source of log measure $H\downarrow0$, the limsup of $D(p,x)$ over its sufficiently large eligible scalar reductions satisfies

~~~math
        \limsup_{p\to\infty}D(p,x)
        \ll H^{-2}\exp\!\left(-2\sqrt{\sigma\log2/H}\right).
~~~

For $m\le t_0/H$ the contribution in the prime limsup is at most $Cm\exp(-m\log2-\sigma/(mH))$ by the same exact transfers used in (2). At fixed $H$ this involves only finitely many exponents. Each of the exponential factors is at most $\exp(-2\sqrt{\sigma\log2/H})$ by the arithmetic-geometric mean inequality, and the sum of the $m$ is $O(H^{-2})$. The remaining contribution is $O(H^{-1}\exp(-t_0\log2/H))$. In particular each individual test (6) is finite, but proving it with a common positive $a/b$ still requires an estimate uniform over primes.
