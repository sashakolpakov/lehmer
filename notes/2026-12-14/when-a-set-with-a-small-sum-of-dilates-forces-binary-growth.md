# When a set with a small sum of dilates forces binary growth

For a prime $p$ write $n=\lceil\log_2 p\rceil$, $a=\lfloor\log_2 n\rfloor$. Take $x\in\mathbb F_p^\times$ of order at least $n$, and let $Y_a(x)$ count distinct ordinary subset sums of $1,x,\ldots,x^{a-1}$. The auxiliary set $A\subseteq\mathbb F_p$ below can be anywhere in the field. It need not contain any of those powers.

**At every sufficiently large prime**, for fixed $K\ge1$ and $0<\eta<1$, suppose some $A$ satisfies

~~~math
     N_K\le m=|A|\le p^{1-\eta},\qquad |A+xA|\le K m.
~~~

Then $Y_a(x)\ge e^{c_K a}$, where $c_K>0$ and $N_K$ depend only on $K$. One can take $\log N_K=O((\log(2K))^7)$. In fact, any nontorsion algebraic unit supplied by a short binary collision at this $x$ has degree $O((\log(2K))^6)$. A quantitative expansion estimate holds throughout this size range, with no fixed doubling parameter: if there is a binary collision and $d$ is the degree of such a unit, then

~~~math
  \log\!\left(2\frac{|A+xA|}{m}\right)
       \gg \min\{(\log m)^{1/7},d^{1/6}\}
       \qquad(1\le m\le p^{1-\eta}).
~~~

The implied constant is absolute, and the onset can depend on $\eta$.

**A restriction equivalent to the full positive-exponent conjecture.** Fix any $K\ge1$ and any function $f(p)\to\infty$. It suffices to prove exponential binary growth on multipliers satisfying

~~~math
  |A+xA|>K|A|\quad\text{for every }A\subseteq\mathbb F_p
           \text{ with }N_K\le |A|\le p/f(p).
~~~

Failure of the full conjecture would give a single sequence with $\log Y_a(x)/a\to0$ on which the restriction eventually holds for each fixed $K$, for the prescribed $f$. Proving exponential growth under this restriction remains open. An earlier test bounds how many individual powers can belong to any one set of small additive doubling. The present test concerns the action of the multiplier on every set. [Full-row visit test](binary-growth-when-small-doubling-sets-contain-only-boundedly-many-powers.md)

## A progression inside four copies

Write $K=|A+xA|/m$ in the proof, or use any upper bound $K\ge1$ for that ratio. Set $B=2A-2A$. Plünnecke–Ruzsa with base $xA$ gives $|A+A|\le K^2m$. Sanders' Bogolyubov–Ruzsa theorem gives a proper coset progression in $B$ of rank at most $r=r_K\ge1$ and size at least $\gamma m$, where $0<\gamma\le1$ and

~~~math
        r\ll(\log(2K))^6,\qquad
        \log(1/\gamma)\ll(\log(2K))^6\log\log(3K).
~~~

If $B\ne\mathbb F_p$, the subgroup in the progression is trivial. For $\gamma m>1$ the longest side supplies a translated ordinary arithmetic progression with nonzero step and length at least $(\gamma m)^{1/r}$. If $B=\mathbb F_p$ itself one may take a full progression of length $p$. [Sanders, Theorem 1.1](https://msp.org/apde/2012/5-3/apde-v5-n3-p05-s.pdf#page=1)

We also need an upper bound for every number $t$ of dilates,

~~~math
             \left|\sum_{i=0}^{t-1} x^i B\right|\le D_K^t m,
             \qquad D_K=2(3K^2)^{12}.
~~~

Here is a proof with explicit constants. Translate $A$ to contain zero, which preserves $B$ and the hypothesis, and take $S=A\cup xA$. Then $m\le|S|\le2m$ and $|S+S|\le (2K^2+K)m\le3K^2|S|$. Plünnecke–Ruzsa bounds $|6S-6S|\le D_Km$. This bounds $|B|$, $|B+xB|$ and $|2B+xB|$ since $0\in S$. Also $|B|\ge m$. To append the next dilate use

~~~math
    |X+U+V|\le |X+U|\frac{|V+U-U|}{|U|},
~~~

which is Ruzsa's triangle inequality with intermediate set $-U$. Put $U=x^{j-1}B$, $V=x^jB$. Since $B=-B$, the numerator is $|xB+2B|$ and $|U|=|B|$. Appending each dilate costs at most $D_K$. This is the progression and iterated-dilate argument used by Conlon and Lim, applied here with a variable number of powers. [Conlon and Lim, Lemma 3.2 and proof of Theorem 3.1](https://www.its.caltech.edu/~dconlon/dilates-Zp.pdf#page=6)

## A short polynomial which cannot vanish natively

Suppose $x$ is a reduction of a nontorsion algebraic unit $\alpha$ of degree $d$ and Mahler measure $M$. This paragraph needs no width or prime size restriction. Put $N_K=\lceil\gamma^{-2}(4D_K)^{2r}\rceil$. If $m\ge N_K$ and $d\ge2r$, the progression above has at least $4D_K m^{1/d}$ terms. With $h=\lceil D_Km^{1/d}\rceil$, use its first $h+1$ terms in each dilate $x^i B$, $0\le i<d$. There are $(h+1)^d>D_K^d m$ choices. Two give the same sum. Subtract and cancel the common nonzero step. This gives

~~~math
     \sum_{i=0}^{d-1} c_i x^i=0,\qquad
        (c_0,\ldots,c_{d-1})\ne0,\qquad
                |c_i|\le2D_Km^{1/d}.
~~~

The first $d$ native powers are independent. The same polynomial at $\alpha$ is therefore a nonzero algebraic integer whose absolute norm is divisible by $p$. At each embedding its magnitude is at most $2dD_K m^{1/d}\max(1,|\sigma\alpha|)^{d-1}$. Consequently

~~~math
                      p\le m(2dD_K)^d M^{d-1}.                     \tag{1}
~~~

The choice of exactly $d$ dilates gives only the first power of $m$ on the right.

At a binary collision the exact short-row transfer takes for $\alpha$ a root of any irreducible factor marked at $x$ in a trimmed signed return. Its degree is $d<a$ and $M\le\sqrt a$. The first $d$ sites have $2^d$ different binary sums and the entire partition through width $a$ agrees with the one at $\alpha$. If $m\le p^{1-\eta}$, (1) is impossible at large $p$ for fixed $K$, since $a=O(\log\log p)$. Thus $d<2r$ if there is a collision. Voutier's Corollary 2 gives $\log M>2/(\log(6r))^3$, and the binary rate is at least $(1-M^{-2})/2$. A row with no collision has rate $\log2$. This proves the positive conclusion. [Exact transfer and binary rate](testing-binary-growth-on-one-growing-prime-stride.md#the-full-test-and-its-endpoint) · [Voutier's effective height bound](https://arxiv.org/pdf/1211.3110#page=4)

**A finite catalogue for all such multipliers.** For fixed $K,\eta$ and sufficiently large $p$, every eligible $x$ with a binary collision and a set $A$ in the stated range is the reduction of a root of one of the following integer polynomials. Take the monic irreducible unit polynomials of degree $1\le d<2r_K$ having a nontorsion root and sum of absolute coefficients less than $3^d$. The list is simultaneous over all $p,x,A$. Indeed a trimmed signed return is monic up to sign, and its leading term strictly dominates the sum of the lower terms when $|z|\ge2$. Every root of every marked factor has modulus less than $2$. The sum of the absolute coefficients of a monic factor $P$ is at most $\prod_{P(z)=0}(1+|z|)<3^d$. Counting integer coefficient choices and then roots modulo $p$ shows that the total number of eligible colliding multipliers with even one such auxiliary set at any sufficiently large prime is at most

~~~math
             \sum_{1\le d<2r_K}d\,(2\cdot3^d+1)^d.
~~~

This counts an explicit superset. Full binary injectivity covers every remaining multiplier that admits such a set. The unrestricted problem still includes multipliers expanding every set in the size range.

For the variable-$`K`$ estimate let $u=\log(2K)$. One has $r\ll u^6$, $\log N_K\ll u^7$, and $\log D_K\ll u$. If $u\ge d^{1/6}$ the claimed estimate already holds. Otherwise the logarithm of the factor multiplying $m$ in (1) is $O(a\log(2a)+a^{7/6})=o(\log p)$, uniformly in $x,K$. Thus $d<2r$ or $m<N_K$. These alternatives prove the displayed lower bound.

A wider pointwise size range still gives a positive binary rate. For every fixed $\tau>0$ replace the upper bound on $m$ by $p\exp(-\tau a\log a)$. If $d\ge\min(1/2,\tau/4)a$, distinctness on the first $d$ sites already gives such a rate. Otherwise the log factor in (1) is at most $d((3/2)\log a+\log(2D_K))<\tau a\log a$ for large $a$, a contradiction when $d\ge2r$. The resulting positive exponent may depend on $K$ and $\tau$.

## Fixed sources and an arbitrarily slow density cutoff

If uniform growth fails, there are fixed nontorsion algebraic units with native limiting binary growth rate arbitrarily close to zero. Their degrees are unbounded even after selecting a subsequence whose rate tends to zero, by the positive binary lower bound and bounded-degree finiteness. At stage $j$ take one with rate below $1/j$ and degree at least $2\max_{1\le k\le j}r_k$. A positive proportion of primes split completely in its normal closure. At all but a density-zero subset of these primes every reduced root has order at least $n$: in a dyad $(X,2X]$ exceptions divide one of the nonzero norms of $\alpha^i-1$ through $\lceil\log_2(2X)\rceil$, whose total log magnitude is $O_\alpha((\log X)^2)$. At stage $j$, the factor $(2dD_k)^d M^{d-1}$ is fixed for each integer $1\le k\le j$. On sufficiently large split primes $f(p)$ exceeds all these factors and the native support at width $a$ has rate below $2/j$. Reduction can only decrease this support. Inequality (1) now excludes a set of size between $N_k$ and $p/f(p)$ with dilation ratio at most $k$ for any such integer $k$. Choose the rank bounds nondecreasing, the progression fractions nonincreasing, and use $N_{\lceil K\rceil}$ as $N_K$ for real $K$. The diagonal choice of primes proves the simultaneous restriction. [Native infimum and prime realization](testing-binary-growth-on-one-growing-prime-stride.md#primes-realizing-every-failed-exponent)

The restriction also has a density-one version for positivity: a uniform positive exponent on its allowed multipliers outside a relative density-zero set of primes suffices. For a proposed exponent choose one fixed source below it of degree at least $2r_K$. At all the sufficiently large eligible split primes just used, that source violates the exponent while satisfying the restriction. The published finite-field criterion uses binary polynomials through degree $\lfloor\log_2 p\rfloor$ and controls exceptional primes. The every-prime implication above uses the exact transfer at the shorter width $a$. [Breuillard and Varjú, Theorem 4](https://arxiv.org/pdf/1810.13363#page=3)

## Simultaneous expansion at all strides up to a power of the prime

Fix $K\ge1$ and $0<s<1/4$. Use $R=r_K$, $N_K$ and $D=D_K$ from the progression argument and take $\delta_K=1/(2D^{R+1})$. Call $x$ admissible for this test if $`\mathop{\mathrm{ord}}_p(x)\ge n`$ and

~~~math
    |A+x^k A|>K|A|
       \quad\text{for all }1\le |k|\le p^s
       \text{ and all }A\subseteq\mathbb F_p
       \text{ with } N_K\le |A|\le\delta_K p .
~~~

It suffices to find a positive uniform binary exponent on admissible multipliers at any fixed set of primes of relative density one. This gives an equivalence for the **existence** of a positive exponent in the original full-row problem. The assertion that admissible multipliers have such an exponent remains open.

Here is the quantitative exceptional-prime estimate behind the reduction. Fix a nontorsion algebraic unit $\alpha$ of degree $d$, let $e$ be the number of classes of its conjugates modulo roots of unity, and assume

~~~math
        e>2R,\qquad q=\frac{e}{2e-R},\qquad q+2s<1.
~~~

Among primes in $(X,2X]$, at most $O_{\alpha,K,s}(X^{q+2s})$ admit even one reduction $x\in\mathbb F_p$ of $\alpha$ failing the displayed dilation inequality. This count covers every choice of reduction, stride and auxiliary set simultaneously. The threshold on $e$ can be met for any fixed $s<1/4$, since $q$ tends to $1/2$ as $e$ grows.

For the proof write $m=|A|$. It is enough to use $k>0$, since multiplication by $x^k$ identifies $A+x^{-k}A$ with $A+x^k A$. Fix such a $k$, put $\beta=\alpha^k$, $y=x^k$ and $b=\deg\beta$. Then $e\le b\le d$ because representatives of distinct classes have distinct powers. A failure produces a nonzero integer polynomial $L$ of degree below $b$ with $L(y)=0$ modulo $p$. For each $k$, at most $O_{\alpha,K}(X^q)$ candidate polynomials are needed over all the possible sets and primes in the dyad. The following three size ranges prove this bound.

1. For $m\le X^q$, the progression collision giving (1), applied to $y$ in degree $b$, gives $`\|L\|_\infty\le 2D X^{q/b}`$. There are $O_{\alpha,K}(X^q)$ integer vectors of length $b$ in this box.
2. For $m>X^q$ and $D^b m\le p/2$, let $r\le R$ be the actual progression rank and use $b$ common Fourier factors. The resulting polynomial has degree below $b$ and coefficient bound $O_{\alpha,K}((p/m)^{1/(b-r)})$. The number of candidates here is $O_{\alpha,K}(X^{(1-q)b/(b-r)})$. Its exponent is at most $q$, since $b/(b-r)\le e/(e-R)$.
3. For $m>X^q$ and $D^b m>p/2$, the rank-$`r`$ Fourier argument with $r+1$ factors applies since $m\le\delta_Kp$. Its relation has degree at most $r<b$ and coefficient bound $O_K(p/m)=O_{\alpha,K}(1)$. This adds only a bounded number of candidates. [Fourier coefficient boxes for both choices of length](a-dilate-expansion-bound-at-every-set-size-for-slow-binary-multipliers.md#a-single-test-at-any-one-of-many-powers-of-the-multiplier)

For each candidate the integer $N_{\mathbb Q(\beta)/\mathbb Q}(L(\beta))$ is nonzero because $\deg L<b$. A prime realizing this relation divides that integer. Its logarithmic absolute value is at most

~~~math
 b\log\big(b\|L\|_\infty\big)+(b-1)\log M(\beta)
       \ll_{\alpha,K} \log X+k ,
~~~

since $\log M(\alpha^k)\le k\log M(\alpha)$. Thus each candidate accounts for $O_{\alpha,K}(1+k/\log X)$ primes in the dyad. Summing over the candidate list and $k\le (2X)^s$ gives the claimed bound. In particular the excluded count is $o(X/\log X)$.

Finally, if the original uniform positive exponent fails, there are fixed native sources with limiting binary rate arbitrarily close to zero. Their measures approach one by the binary lower bound. The counts $e$ must tend to infinity because the product in one conjugate class has degree $e$ and the same measure, and the bounded-degree height lower bound applies to that product. Given an exponent claimed for the admissible multipliers, take a source with both smaller limiting rate and $e$ large enough for $q+2s<1$. A positive proportion of primes in each sufficiently large dyad split completely in its normal closure. The exceptional-prime estimate and the earlier order estimate leave a positive proportion where every reduction is admissible, including primes in the prescribed density-one set. Its modular binary count is at most the native count and so violates the claimed exponent at all sufficiently large such primes. Conversely, a uniform bound on the full row immediately gives the same bound on admissible multipliers. [Native rate and split-prime realization](testing-binary-growth-on-one-growing-prime-stride.md#primes-realizing-every-failed-exponent) · [Measure of the conjugate class product](one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md#why-the-last-determinant-ratio-suffices)
