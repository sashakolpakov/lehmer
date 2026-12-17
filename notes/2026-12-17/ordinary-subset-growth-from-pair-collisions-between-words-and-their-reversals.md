# Ordinary subset growth from pair collisions between words and their reversals

For a prime $`p`$, put $`n=\lceil\log_2 p\rceil`$. Let $`Y_n(x)`$ be the number of different sums of subsets of $`1,x,\ldots,x^{n-1}`$ at $`x\in\mathbb F_p^\times`$. Write $`\rho_n(x)`$ for the probability that two independent fair binary words on these sites have equal sums. Cauchy–Schwarz gives $`Y_n(x)\ge1/\rho_n(x)`$.

Take a binary word $`U(T)=\sum_{j=0}^{m-1}u_jT^j`$ and its reversal $`U^*(T)=T^{m-1}U(T^{-1})`$, retaining the specified width $`m`$ even when the end bits vanish. Use the ratio $`u=U(x)/U^*(x)`$ only if both evaluations are nonzero. Different words may have different widths. The ratios include powers of $`x`$ by using single-site supports. Distinct unordered pairs below means distinct multisets of field elements. Repeated entries within a pair are permitted.

**Theorem.** There is a set of primes of relative natural density one with this property. At any multiplier, one of the following two equalities between distinct unordered pairs gives $`Y_n(x)\ge1/\rho_n(x)\ge p^{0.40361289-o(1)}`$.

- Four word ratios give $`u+v=w+z\ne0`$.
- Four word ratios and a fifth ratio $`a`$ give $`(a+u)(a+v)=(a+w)(a+z)\ne0`$.

The estimate holds simultaneously for words of width at most $`\lfloor n/9\rfloor`$, with arbitrary bits. It also holds for words of width at most $`n`$ with at most $`\lfloor n/128\rfloor`$ runs of consecutive ones in each word. There is no multiplicative-order condition. The exponent is for the original $`n`$-site count, including when the witness words use fewer sites.

## Why such a collision excludes every reciprocal marked factor

In a field with an involution $`\iota`$, consider the group $`G`$ of elements $`y\ne0`$ with $`\iota(y)=y^{-1}`$. A nonzero sum $`s=u+v`$ of two members determines their product as $`s/\iota(s)`$, so it determines the unordered pair. Similarly $`P=(1+u)(1+v)\ne0`$ determines $`uv=P/\iota(P)`$ and $`u+v=P-1-uv`$. Dividing $`u,v,w,z`$ by any $`a\in G`$ gives the translated statement. These arguments also work if the involution is the identity. The multiplicative uniqueness is related to the classical quadratic-extension construction of Sidon sets. [Bose–Chowla construction](https://www.sciencedirect.com/science/article/pii/S0022314X21002985)

Fix a tuple of words specifying one of the tests. Clearing the denominators in the additive test gives an integral polynomial $`F`$ of degree at most $`4(m-1)`$ and coefficient norm at most $`4m^4`$, where $`m`$ is the largest width. For the translated product test first cancel $`a^2`$ to obtain $`a(u+v-w-z)+uv-wz`$. Each term can be put over the product of all five denominators, one occurrence per label, even for repeated words. Thus $`\deg F\le5(m-1)`$ and $`\lVert F\rVert_1\le6m^5`$. A tuple giving a nontrivial test at some mark has $`F\ne0`$. Otherwise the norm-one argument with the involution $`T\mapsto T^{-1}`$ in $`\mathbb Q(T)`$ forces either a zero tested value or an equality of unordered pairs as rational functions, which survives every defined reduction.

Suppose a monic irreducible unit polynomial $`P`$ dividing $`F`$, whose roots are preserved by inversion, has $`P(x)=0\bmod p`$ at a mark passing the nontriviality conditions. At a complex root $`\alpha`$ of $`P`$, the map $`\alpha\mapsto\alpha^{-1}`$ is an involution and all ratios above belong to $`G`$. The numerators, denominators and designated nonzero sum or product stay nonzero at $`\alpha`$, since their reductions at $`x`$ are nonzero. Thus the equality at $`\alpha`$ is a permutation identity and reduces to that same permutation at $`x`$. This contradicts the test. The argument includes the cyclotomic case (also $`\alpha=\pm1`$). Consequently every monic irreducible unit factor of $`F`$ marked at $`x`$ is nonreciprocal.

## Counting ordinary collisions in a test that can be chosen at the prime

On a dyad $`X<p\le2X`$ with $`X`$ a power of two, $`n`$ is constant for the odd primes. Choose any probability distribution on tuples for the two tests, independent of $`p,x`$. Allow either test and widths at most $`m`$. For each $`x`$, let $`q_p(x)`$ be the probability that the tuple witnesses a nontrivial equality of its indicated kind. Put $`s_0=0.40361289`$ and

~~~math
 b=2^{-n}+5m\,2^{-s_0 n},\qquad
 E=n\ln(6m^5)+\tfrac52 m\ln n.
~~~

Then the following estimate holds without an order restriction:

~~~math
 \sum_{X\lt p\le2X}\max_{x\in\mathbb F_p^\times}
 q_p(x)\,[\rho_n(x)-b]_+ \ \le\ E/\ln X.                              \tag{1}
~~~

Choose the maximizing $`x`$ separately at each prime. Independently of the tuple, sample two fair binary words of length $`n`$. An identical pair has probability $`2^{-n}`$. Otherwise trim their difference at both ends and change sign as needed to get a monic unit polynomial $`D`$. It has degree below $`n`$ and $`\ln M(D)\le\tfrac12\ln n`$ by Parseval. For a fixed tuple witnessing a collision at the chosen $`x`$, the probability that $`D`$ contains an irreducible factor of $`F`$ marked there is at most $`5m\,2^{-s_0n}`$. Indeed any such factor dividing $`D`$ must be a monic unit factor, all the marked ones are nonreciprocal, and there are at most $`5m`$ of them. At a fixed complex root of each, the native binary collision probability is at most $`2^{-s_0n}`$. This last bound holds at every width. [Native collision bound for nonreciprocal units](../2026-12-12/optimizing-the-gaussian-bound-for-a-failure-of-digit-reversal.md)

For a nonidentical pair and a tuple with $`F\ne0`$, remove from $`D`$ every factor it shares with $`F`$, with full multiplicity in $`D`$, obtaining $`D_0`$. If the sampled binary words collide at $`x`$ and no common factor is marked there, then $`D_0(x)=F(x)=0`$. Hence $`p`$ divides the nonzero integer $`\mathrm{Res}(D_0,F)`$. Multiplying $`F`$ over the roots of the monic $`D_0`$ gives

~~~math
 \ln|\mathrm{Res}(D_0,F)|
 \le (\deg D_0)\ln\lVert F\rVert_1+(\deg F)\ln M(D_0)\le E,
~~~

since $`M(D_0)\le M(D)`$. Thus a fixed pair and a fixed tuple contribute to at most $`E/\ln X`$ primes by this last alternative. Null tuples and identical word pairs contribute zero to it. At each prime the joint probability of a witness and a binary collision is exactly $`q_p(x)\rho_n(x)`$ by independence. The other alternatives cost at most $`q_p(x)b`$. Taking the positive part and then averaging the count of resultant primes proves (1).

For $`m\le n`$, outside $`o(X/\ln X)`$ primes the left-hand summand is at most $`X^{-1}\exp(\sqrt{\ln X})`$, by Markov's inequality. This holds for every mark at a remaining prime. In particular a witness drawn with probability at least $`p^{-\theta-o(1)}`$ gives

~~~math
          \frac{1}{\rho_n(x)}\ge
             p^{\min(s_0,1-\theta)-o(1)} \qquad (0\le\theta<1).       \tag{2}
~~~

The dyadic exceptions combine to relative natural density zero. At a mark with $`\rho_n(x)=p^{-o(1)}`$ at a remaining prime, the probability of a nontrivial witness is at most $`p^{-1+o(1)}`$, even for a distribution on full-width dense words. The distribution must be prescribed on the dyad; success may depend on the mark.

## Two families with a positive exponent

Use the uniform distribution on all labeled tuples in a prescribed family. One successful tuple among $`T`$ costs at most $`\theta=(\ln T)/\ln p`$ in (2). Through width $`m\le n/9`$ the number of binary words including all choices of width is at most $`2^{m+1}`$. Thus for either test $`\theta\le5/9+o(1)<1-s_0`$.

A binary word of width at most $`n`$ with $`j`$ runs of ones can be specified by its width and $`2j`$ boundaries among at most $`n+1`$ positions. For $`j\le n/128`$ the total number of words is at most $`2^{(H_2(1/64)+o(1))n}`$, where $`H_2`$ is binary entropy in bits. The inequality $`-(1-t)\ln(1-t)\le t`$ gives $`5H_2(1/64)\le5(6+1/\ln2)/64<1-s_0`$. Hence the full-width family also has exponent $`s_0`$ in (2). Use the intersection of the finitely many density-one sets for these tests.

Taking single-site words recovers the powers themselves. Allowing words with linearly many runs gives a larger collection of simultaneous tests on a single prime set. Proving exponential growth at the multipliers where all such equalities are trivial remains open.

## A test on products of ordinary endpoints themselves

In a common even window of width $`2r`$, choose exactly one site from each reflected pair. Every resulting word $`U`$ has $`U+U^*=Q=1+T+\cdots+T^{2r-1}`$. At a nonzero mark with $`Q(x)\ne0`$, suppose that two different unordered pairs of **endpoints** of these words have the same product. On a density-one set of primes this gives the same lower bound $`1/\rho_n(x)\ge p^{s_0-o(1)}`$ through every width $`2r\le(1-s_0)n/2`$. The hypothesis on $`Q(x)`$ holds, for example, if $`\mathrm{ord}_p(x)\ge n`$ in this width range.

Take $`F=U_1U_2-U_3U_4`$. At a reciprocal native root $`\alpha`$, inversion sends $`U_i(\alpha)`$ to $`\alpha^{-(2r-1)}(Q(\alpha)-U_i(\alpha))`$. Inverting the equality and subtracting it from the original product comparison yields equality of the two pair sums, since $`Q(\alpha)\ne0`$. Thus the endpoint multisets agree, contradicting the nontrivial modular witness. This proof allows zero endpoints. The same argument with $`T`$ indeterminate excludes a formally zero $`F`$ for a nontrivial witness. There are at most $`2^{4r}`$ labeled word quadruples at a given width, and at most $`n`$ choices of width. Their degrees and norms satisfy the bounds used in (1). Consequently $`\theta\le1-s_0+o(1)`$ in (2), which proves the assertion.

There is an all-prime estimate when the whole window is allowed. If $`2r\le n`$, $`\mathrm{ord}_p(x)\ge n`$ and $`Q(x)\ne0`$, a nontrivial product collision forces

~~~math
 \liminf_{p\to\infty}
     \frac{\ln Y_n(x)}n\,\frac{\ln n}{\ln\ln n}\ \ge\ \frac{\ln2}{2}   \tag{3}
~~~

along any sequence of such collisions. To prove (3) set $`g=(\ln Y_n(x))/n`$ and restrict to a subsequence where its left-hand expression is bounded. Then $`g\to0`$. The all-prime inverse provides a reciprocal nontorsion unit $`\alpha`$ marked at $`x`$ with log measure $`H=O(g)`$ and degree $`d/n\le(1+o(1))g/\ln(1/g)`$. The product difference above is nonzero at $`\alpha`$. Its norm is a multiple of $`p`$, while its degree is at most $`2n`$ and its coefficient norm is at most $`2n^2`$. Hence

~~~math
 \frac{\ln p}{n}\le 2H+\frac d n\ln(2n^2)
 \le o(1)+(2+o(1))\frac{g\ln n}{\ln(1/g)} .
~~~

Boundedness of the left-hand expression in (3) gives $`\ln(1/g)\ge(1-o(1))\ln\ln n`$, and $`\ln p/n\to\ln2`$. This proves (3). When all four words have a bounded number of runs, the same argument gives a positive constant lower bound on $`g`$ at all eligible primes. Indeed $`(1-T)^2F`$ has bounded coefficient norm and degree at most $`2n+2`$, because $`(1-T)U_i`$ has two signed boundary terms per run. Its native value is still nonzero, so a sequence with $`g\to0`$ would give $`\ln p=o(n)`$. [All-prime inverse, simultaneous degree and measure bound](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md#the-simultaneous-cost-of-the-degree-and-measure)
