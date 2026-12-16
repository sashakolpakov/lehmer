# Simultaneous approximation of every binary generator from its subset sums

Let $`u_1,\ldots,u_n`$ be any list in a finite abelian group $`A`$. Let $`Y`$ be the number of distinct sums $`\sum_i b_i u_i`$ with $`b_i\in\{0,1\}`$, and let $`C`$ be the probability that two independent fair binary words have the same sum. Write $`\chi(u)=\exp(2\pi i t_\chi(u))`$ for a character of $`A`$, and let $`\|t\|`$ denote distance to the nearest integer. For $`0<\eta<1/2`$ form the simultaneous Bohr set

~~~math
 B_\eta=\{\chi\in\widehat A:\ \|t_\chi(u_i)\|\le\eta\text{ for every }i\},
 \qquad k=\lceil\log_2(2/\eta)\rceil .
~~~

At every dimension and every group order,

~~~math
 \frac{C}{Y^k}\ \le\ \frac{|B_\eta|}{|A|}
          \ \le\ \frac{C}{\cos^{2n}(\pi\eta)} .                         \tag{1}
~~~

In particular $`|A|/|B_\eta|\le Y^{1+k}`$. The coefficient of $`\log_2(1/\eta)`$ in this exponent is optimal even for one generator of a prime cycle. In that example $`Y=2`$ and the proportion is $`(2\lfloor p\eta\rfloor+1)/p`$, tending to $`2\eta`$ as $`p`$ tends to infinity at fixed $`\eta`$.

## A digit distribution with Fourier support in the prescribed interval

On $`\mathbb R/\mathbb Z`$ take the continuous function

~~~math
 f(t)=\sqrt{2/\eta}\,\cos(\pi t/\eta)\,\mathbf 1_{\{\|t\|\le\eta/2\}},
~~~

where $`t`$ in the cosine is represented in $`[-1/2,1/2)`$. It has squared integral one and square-integrable weak derivative of squared norm $`\pi^2/\eta^2`$. Define an integer-valued random variable $`Z`$ by $`\Pr(Z=j)=|\widehat f(j)|^2`$ with characters $`e^{2\pi ijt}`$. Parseval and the translation formula give

~~~math
 \mathbb E Z^2=\frac{1}{4\eta^2},\qquad
 \psi(t)=\mathbb E e^{2\pi itZ}=\int f(v+t)f(v)\,dv .
~~~

Thus $`\psi(t)=0`$ when $`\|t\|>\eta`$, and $`|\psi(t)|\le1`$ everywhere. For independent copies $`Z_i`$, character orthogonality gives the collision probability of their endpoint as $`\mathbb E_{\chi}\prod_i|\psi(t_\chi(u_i))|^2`$. It is at most $`|B_\eta|/|A|`$.

## Controlling every integer digit by a bounded remainder and one fair bit

Put $`K=2^k`$ and write $`Z=KQ+R`$ with $`-K/2\le R<K/2`$. If $`Q\ne0`$ then $`|Z|\ge K/2`$ and $`|Q|\le 2|Z|/K`$. Consequently $`\mathbb E Q^2\le 1/(K^2\eta^2)\le1/4`$. For $`s=\sin^2(\pi t)`$ the integer inequality $`|\sin(\pi jt)|\le |j|\,|\sin(\pi t)|`$ yields

~~~math
 \Re\mathbb E e^{2\pi itQ}\ge 1-2s\mathbb E Q^2
          \ge 1-s/2\ge\sqrt{1-s}=|\cos(\pi t)| .
~~~

The right side is the modulus of the characteristic function of a fair bit. Character orthogonality applied at $`K u_i`$ shows that the quotient endpoint $`U=\sum_i K Q_i u_i`$ has collision probability at least the fair binary collision probability on the list $`K u_i`$. Multiplication by $`K`$ preserves every equality of endpoints, so this last probability is at least $`C`$.

The remainder endpoint $`V=\sum_i R_i u_i`$ takes at most $`Y^k`$ values. Indeed, each $`R_i+K/2`$ is a $`k`$-bit integer, and the contribution from each bit position takes at most $`Y`$ values after dilation. For each $`a\in A`$, Cauchy–Schwarz gives

~~~math
 \sum_b\Pr(U=a,V=b)^2\ge Y^{-k}\Pr(U=a)^2 .
~~~

Equality of two joint endpoints implies equality of their sums. Hence the collision probability of $`U+V=\sum_i Z_i u_i`$ is at least $`C/Y^k`$. This proves the lower bound in (1), including the dependence between a quotient and its remainder. The upper bound follows by restricting the fair collision formula $`C=\mathbb E_\chi\prod_i\cos^2(\pi t_\chi(u_i))`$ to $`B_\eta`$. Finally $`C\ge1/Y`$ by Cauchy–Schwarz.

## Equivalence of exponential growth for the original powers

For $`A=\mathbb F_p`$ and $`u_i=x^{i-1}`$, the request that all phases be small is precisely $`\|\xi x^j/p\|\le\eta`$ for $`0\le j<n`$. At any widths, $`|B_\eta|/p\le e^{-\delta n}`$ implies $`\ln Y\ge\delta n/(1+k)`$. Conversely, a uniform bound $`\ln Y\ge cn`$ forces a uniform exponential upper bound on $`|B_\eta|/p`$ at every fixed radius $`0<\eta<1/2`$ as $`p`$ increases.

Let $`D`$ be a largest set of sites with distinct subset sums and put $`d=|D|`$. Choose the lexicographically first binary word for each endpoint. Its restriction to any set of sites is the first word for that partial endpoint, since a smaller restriction could replace it while keeping the complementary bits fixed. Consequently a set shattered by the chosen words has all its subset sums distinct. The Sauer–Shelah bound gives $`Y\le\sum_{j\le d}\binom nj`$. If $`\ln Y\ge cn`$, choose $`0<\gamma<1/2`$ with $`-\gamma\ln\gamma-(1-\gamma)\ln(1-\gamma)<c`$. The binomial sum bound implies $`d\ge\gamma n`$. Restricting the defining constraints of $`B_\eta`$ to $`D`$ and applying (1) to that sublist, whose fair collision probability is $`2^{-d}`$, gives

~~~math
        \frac{|B_\eta|}{|A|}\le [2\cos^2(\pi\eta)]^{-d}.
~~~

This gives exponential decay at every fixed $`\eta<1/4`$ in every finite abelian group. For example the same radius $`1/8`$ works for all positive support exponents. [Support and dissociation for arbitrary binary lists](../../research/lehmer-mahler-measure/binary-subset-sums-on-arbitrary-masks-of-geometric-powers.md#support-size-and-dissociation)

For the rest of the radii in prime cycles, let $`M=\lceil 2/\cos^2(\pi\eta)\rceil`$ and assume $`p>M`$. The Fejér polynomial $`F_M(t)=M^{-1}|\sum_{j=0}^{M-1}e^{2\pi ijt}|^2`$ has mean one. For $`\|t\|\le\eta`$, the geometric series bound gives $`F_M(t-1/2)\le 1/(M\cos^2(\pi\eta))\le1/2`$. Write $`1-F_M(t-1/2)=\sum_{j=1}^{M-1} a_j\cos(2\pi jt)`$, so $`\sum_j|a_j|=M-1`$. Define $`S_j(\chi)=\sum_{i\in D}\cos(2\pi j t_\chi(u_i))`$. Since $`j`$ is invertible modulo $`p`$, the dilated sites $`j u_i`$ on $`D`$ still have distinct subset sums. Hence for real $`v`$

~~~math
         \mathbb E_\chi e^{v S_j(\chi)}\le(\cosh v)^d\le e^{d v^2/2}.
~~~

Indeed $`e^{vy}\le\cosh v+y\sinh v`$ on $`[-1,1]`$. On multiplying these bounds, every nonconstant product of cosines has mean zero, since an equality between distinct subset sums would be required for a constant Fourier term. Convexity of the exponential with weights $`|a_j|/(M-1)`$ now bounds the exponential moment of $`\sum_j a_j S_j`$ at $`v`$ by $`\exp(d v^2(M-1)^2/2)`$. On $`B_\eta`$ this sum is at least $`d/2`$. Taking $`v=1/(2(M-1)^2)`$ gives

~~~math
               \frac{|B_\eta|}{p}\le \exp\!\left(-\frac{d}{8(M-1)^2}\right).
~~~

In particular, along any sequence of primes and widths tending to infinity, and for any one prescribed $`0<\eta<1/2`$, the condition $`\ln Y=o(n)`$ is equivalent to $`\ln(p/|B_\eta|)=o(n)`$. Inequality (1) gives the explicit upper bound $`(1+k)\ln Y`$ even when $`\eta`$ varies with $`n`$.

## The width and the exceptional primes in the cyclic question

At an odd prime put $`n=\lceil\log_2p\rceil`$ and $`T_p=(\log_2p)(\log_2\log_2\log_2p)`$. In Theorem 4(c) of Breuillard and Varjú a prime is $`\delta`$-bad if some $`x`$ of multiplicative order at least $`T_p`$ has at most $`p^\delta`$ binary polynomial values at every integer degree cutoff $`d\le\log_2p`$. These supports are nested. The largest degree cutoff is $`\lfloor\log_2p\rfloor=n-1`$, so the condition is exactly $`Y\le p^\delta`$ at the single width $`n`$. The theorem asks that for every $`\epsilon>0`$ some $`\delta>0`$ leave $`O_\epsilon(X^\epsilon)`$ such primes up to $`X`$. [Published definition and Theorem 4](https://arxiv.org/pdf/1810.13363#page=3)

Equivalently, **for every $`\epsilon>0`$ there should exist $`s>0`$ such that at most $`O_\epsilon(X^\epsilon)`$ primes $`p\le X`$ admit an $`x`$ of order at least $`T_p`$ with $`|B_{1/8}|\ge p^{1-s}`$ at this width**. Indeed $`Y\le p^\delta`$ implies $`p/|B_{1/8}|\le p^{5\delta}`$ by (1). In the other direction, $`p/|B_{1/8}|\le p^s`$ implies $`d\le s\ln p/\ln(2\cos^2(\pi/8))`$ for the largest dissociated set. The binomial sum bound above then gives $`Y\le p^{b(s)}`$ at all sufficiently large primes, where $`b(s)\to0`$ as $`s\downarrow0`$. This transfers the exceptional-prime quantifiers in both directions.

A separate sufficient target is one $`s>0`$ with $`|B_{1/8}|<p^{1-s}`$ for every eligible multiplier on a set of relative prime density one. To see the converse implication to a positive Mahler gap, (1) gives $`Y>p^{s/5}`$ on that set. Choose $`0<\delta<\min(s/5,1/2)`$. For every $`\epsilon>0`$ a sufficiently large $`(\delta,\epsilon)`$-very bad prime in the definition of Theorem 4(b) must be $`\delta`$-bad: its order threshold $`\sqrt{p/\log_2p}`$ exceeds $`T_p`$, its degree range includes $`n-1`$, and its coefficient range includes the binary digits. Thus the very bad primes have relative density zero for every $`\epsilon>0`$, as required by Theorem 4(b). Conversely, the positive gap gives the density-one target by Theorem 4(c) and the comparison above, for example with $`\epsilon=1/2`$. The existence of this uniform Bohr exponent remains open. [Theorem 4(b) and (c)](https://arxiv.org/pdf/1810.13363#page=3)
