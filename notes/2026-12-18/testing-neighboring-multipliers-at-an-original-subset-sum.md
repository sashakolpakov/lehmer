# Testing neighboring multipliers at an original subset sum

For a prime $p$ put $n=\lceil\log_2 p\rceil$ and let $S_n(x)$ consist of the sums of subsets of $1,x,\ldots,x^{n-1}$, including zero. Write $Y_n(x)=|S_n(x)|$. Use each nonzero endpoint $b\in S_n(x)$ as a new multiplier and ask whether both $b$ and $bx$ give substantially fewer than $p$ sums. The same estimates hold on the larger set of ratios of differences of original endpoints,
~~~math
 R_n(x)=\{u/v:\ u,v\in S_n(x)-S_n(x),\ uv\ne0\}.
~~~
Indeed $0,1\in S_n(x)$, so every nonzero endpoint belongs to $R_n(x)$.

**Theorem.** Fix $0<\epsilon<1$. There are $c_\epsilon>0$ and a set of primes of relative density one on which the following holds for every sufficiently large $p$. Suppose $x$ has order at least $n$ and $Y_n(x)\le e^{c_\epsilon n}$. Put
~~~math
 B_t(x)=\{b\in R_n(x):Y_n(bx^i)\le p^{1-\epsilon}
                    \text{ for every }0\le i<t\}.
~~~
Uniformly over these $x$,
~~~math
 |B_2(x)|\le \exp\!\left(O_\epsilon\!\left(\frac{\ln(2n)}{\ln\ln(5n)}\right)\right)=n^{o(1)},\qquad
 |B_t(x)|\ll_\epsilon t\,(\ln(2n))^8\, n^{1/t}
                     \quad(2\le t\le\lceil\ln n\rceil).                \tag{1}
~~~

Thus more than $n^\delta$ distinct pairs of this kind, for **any fixed** $\delta>0$, forces $Y_n(x)>e^{c_\epsilon n}$ at sufficiently large retained primes. For runs of $\lceil\ln n\rceil$ tests, more than $C_\epsilon(\ln(2n))^9$ starting values suffices. These implications give growth at the original multiplier. All counts are at the original word width.

## Transfer at every ratio of differences

Write $h$ for absolute logarithmic Weil height and $H(z)=[\mathbb Q(z):\mathbb Q]h(z)$ for log Mahler measure. For sufficiently small $g=(\ln Y_n(x))/n$, the marked inverse supplies a nontorsion unit $\alpha$ of degree $d\le n$ reducing to $x$, with
~~~math
 H(\alpha)\ll g,\qquad \ln Y_n(\alpha)\le n(g+C e^{-c/g}).
~~~
Every endpoint at $x$ is the reduction of a native endpoint at $\alpha$. [Marked unit and native support estimates](excluding-short-relations-at-a-power-of-the-original-slow-multiplier.md#passing-to-a-power-without-losing-the-original-width)

Fix a cap $U(p)=p^{o(1)}$, enlarged to at least $2\lceil\ln n\rceil$. On a dyad $X=2^{n-1}<p<2X$ take all minimal polynomials of units of degree at most $n$ with $H(\alpha)\le1$ and $Y_n(\alpha)\le X^{\epsilon/32}$. The bounded-measure catalogue has $X^{o(1)}$ entries. Choosing $c_\epsilon$ small includes the marked polynomial. For one root of each polynomial form all pairs of nonzero native differences $u,v\in S_n(\alpha)-S_n(\alpha)$, and all readings $\gamma=(u/v)\alpha^i$ through the dyadic maximum of $U$. There are at most $X^{\epsilon/8+o(1)}$ entries, including the representation of each reading. Conjugation covers all choices of root. [Bounded-measure catalogue](../2026-12-11/bounded-mahler-polynomial-count-for-the-prime-stride-proof.md)

Here are the details of transfer with denominators. For each entry take one binary word per distinct native endpoint at $\gamma$ and sample two representatives independently and uniformly. If distinct, their difference polynomial $W$ satisfies $W(\gamma)\ne0$. At any reduction where $v$ survives and the representatives coincide, the prime divides the nonzero integer norm from $\mathbb Q(\alpha)$ of $v^{n-1} W((u/v)\alpha^i)$. Its absolute logarithm is at most
~~~math
 d n\ln n+(n-1)(n-1+i)H(\alpha).
~~~
Indeed at each embedding the absolute values of $u,v$ are at most $n\max(1,|\sigma\alpha|)^{n-1}$. Clearing the denominator multiplies together $n-1$ such factors per term, with at most $n$ terms. A given pair of distinct representatives can thus merge at some admissible reduction at only $X^{o(1)}$ primes of the dyad. Averaging over representatives and summing over entries bounds the sum, over primes and entries, of the probabilities of such accidental coincidences by $X^{\epsilon/8+o(1)}$. Outside at most $X^{1-\epsilon/8+o(1)}$ primes, the sum at each prime is at most $X^{-1+\epsilon/4}$. The omitted primes have relative density zero. At every admissible reduction $y$ of every entry, Cauchy–Schwarz and the probability of sampling the same representative now give
~~~math
 1/Y_n(y)\le 1/Y_n(\gamma)+X^{-1+\epsilon/4}.
~~~
This is the representative-word argument with a common denominator cleared before taking norms. [Full-width representative-word comparison](../2026-12-15/the-full-width-binary-count-at-radicals-of-the-golden-ratio.md#comparing-full-width-supports-at-many-polynomials-at-once)

If $Y_n(y)\le p^{1-\epsilon}$, the last bound gives $Y_n(\gamma)\le2p^{1-\epsilon}$ for large $p$. Any nonzero algebraic number with fewer than $2^n$ sums must be an algebraic unit: trimming the zero ends of a binary collision gives a monic signed relation with constant coefficient $\pm1$. The native support bound for units gives $n^{-1}\ln Y_n(\gamma)\ge I(H(\gamma))$, where $I$ increases to $\ln 2$. It follows that $H(\gamma)\le A_\epsilon$ for a constant depending only on $\epsilon$, including at torsion readings. For any $b\in R_n(x)$, represent $b$ by nonzero differences at $x$ and use the same words at $\alpha$. Its denominator survives at the marked reduction. Thus the conclusion holds simultaneously at every such phase. [Native support bound](../2026-12-11/when-all-strides-follow-the-original-growth-rate-on-the-same-binary-word.md#the-native-rate-on-an-arbitrary-set-of-sites)

## Two consecutive tests force multiplicative dependence

Put $K=\mathbb Q(\alpha)$ and $A=A_\epsilon$. If $\gamma\in K$ with $H(\gamma)\le A$ is multiplicatively independent of $\alpha$, then
~~~math
 h(\gamma)h(\alpha)\ge\frac{1}{d(33600\ln(3d))^{36}},\qquad
 [\mathbb Q(\gamma):\mathbb Q]\le A H(\alpha)(33600\ln(3d))^{36}.        \tag{2}
~~~
If $z$ is independent of $\alpha$, so is $z\alpha$. Two deficient readings give (2) for both. But $\alpha=(z\alpha)/z$, so $d$ is at most the product of their degrees. This forces $\sqrt d\le A H(\alpha)(33600\ln(3d))^{36}$, which bounds $d$ in terms of $A$ when $H(\alpha)\le1$. In bounded degree nontorsion units have a positive measure gap by finiteness. Decreasing $c_\epsilon$ excludes this possibility. Thus every tested pair in (1) lifts to the rational line through the class of $\alpha$ modulo roots of unity. [Amoroso and Viada, Corollary 1.6](https://iris.unito.it/retrieve/0630f714-d1ca-4a2c-bf92-9b8e6623c880/Commentarii3.pdf#page=5)

Let $w=|\mu(K)|$. Intersect the rational line through $\alpha$ with the free abelian group $\mathcal O_K^\times/\mu(K)$ inside its rational vector space. Lift a generator of this intersection to $\rho\in\mathcal O_K^\times$. Then $\alpha=\xi\rho^v$ and $z=\zeta\rho^u$ with $\xi,\zeta\in\mu(K)$, $v\ne0$. The same $\rho,v$ work for all tested endpoints.

Set $B=\mathbb Q^{\rm ab}$ and $L(d)=(\ln(2d)/\ln\ln(5d))^4$. The relative height theorem gives $[B(\rho):B]h(\rho)\gg1/L(d)$, since the relative degree is at most $d$ and the displayed function is eventually increasing. Also $[B(\rho):B]\le d/\varphi(w)$, since $K$ contains $\mathbb Q(\mu_w)$. Hence
~~~math
 |v|\varphi(w)\ll H(\alpha)L(d),\qquad
 w|v|\ll H(\alpha)L(d)\ln\ln(10d).                                    \tag{3}
~~~
Indeed $w\le2\varphi(w)^2$ and $w/\varphi(w)\le1+\omega(w)$ by bounding the factor for the $i$th smallest prime divisor by $(i+1)/i$. Here $\omega(w)\le\log_2 w$ and $H(\alpha)\le1$. [Rovera, Theorem 1.2](https://arxiv.org/html/2612.08848v1)

Let $m$ be the gcd of the positive exponents in the minimal polynomial of $\rho$. For $e\ne0$ put $h_0=\gcd(m,|e|)$. The cyclotomic containment for powers gives $B(\rho^e)=B(\rho^{h_0})$. For every $\eta\in\mu(K)$ this yields
~~~math
 H(\eta\rho^e)\ge [B(\rho^{h_0}):B]h(\rho^{h_0})\,|e|/h_0
                  \gg \frac{|e|}{h_0 L(d)}.                            \tag{4}
~~~
Negative exponents follow by inversion. [Cyclotomic containment](the-cyclotomic-field-between-a-unit-and-its-powers.md#proof-of-the-containment)

## Counting possible starting values

Put $L_0=C_\epsilon L(d)$. Once dependence is known, (4) at the first reading restricts nonzero $|u|$ to a divisor of $m$ times a positive integer at most $L_0$. There are at most $w(1+2L_0\tau(m))$ native starting values including torsion. Since $m\le d\le n$, the divisor bound proves the first part of (1). In detail, for $m=\prod\ell^a$, primes $\ell\le\sqrt{\ln n}$ contribute $O(\sqrt{\ln n}\ln\ln(3n))$ to $\ln\tau(m)$. For larger primes use $\ln(a+1)\le a\ln2$ and $\sum a\le2\ln n/\ln\ln n$.

For a run of length $t$, write $g_0=\gcd(|u|,|v|)$, $u'=u/g_0$ and $v'=v/g_0$. If one $u+iv$ vanishes then $|u|\le t|v|$. Otherwise
~~~math
 \prod_{i=0}^{t-1}\gcd(m,|u'+iv'|)\le m(t-1)! .
~~~
Primes dividing $v'$ divide none of the terms. For $\ell^a\mid m$ with $\ell\nmid v'$, the indices of multiples of $\ell^a$ lie in a single residue class. There are at most $1+\lfloor(t-1)/\ell^a\rfloor$ such indices. Summing over $a$ gives the stated prime valuation bound. At some $i$ the gcd is therefore at most $(m(t-1)!)^{1/t}$. Since $\gcd(m,|u+iv|)\le g_0\gcd(m,|u'+iv'|)$, deficiency there and (4) imply
~~~math
 |u|\le t|v|+L_0g_0(m(t-1)!)^{1/t}\le t|v|(1+L_0 d^{1/t}).
~~~
Multiply the number of possible signed integers $u$ by $w$. From (3), $w|v|L_0\ll_\epsilon L(d)^2\ln\ln(10d)\ll_\epsilon(\ln(2d))^8$. This proves (1). Reduction can only decrease the number of distinct starting values.

## Two separated tests after removing a power substitution

At the same retained primes, if $x$ is slow as in (1), there exists $1\le m_0\le d$ such that $y=x^{m_0}$ satisfies $n^{-1}\ln Y_n(y)\le g+C e^{-c/g}$. For **every** $b\in R_n(y)$ the integers $0\le i\le U(p)$ with $Y_n(by^i)\le p^{1-\epsilon}$ lie in one interval of length $O_\epsilon(L(n))$. The interval may depend on $b$.

Indeed take $m_0$ to be the exponent gcd of the polynomial of $\alpha$. Then $\beta=\alpha^{m_0}$ has exponent gcd one, $H(\beta)=H(\alpha)$ and $Y_n(\beta)\le Y_n(\alpha)$. The support inequality follows by splitting the sites at $\alpha$ modulo $m_0$, using independence of $1,\alpha,\ldots,\alpha^{m_0-1}$ over $\mathbb Q(\beta)$, and concatenating the resulting lane lengths at $\beta$. Thus $\beta$ belongs to the same catalogue and the transfer applies to all its ratios of endpoint differences. Put $D=[B(\beta):B]$ and $d'=\deg\beta$. Exponent gcd one gives $B(\beta^s)=B(\beta)$ for all $s\ne0$. The relative height bound gives $D\gg d'/(H(\beta)L(d'))$. [Removal of the power substitution](excluding-short-relations-at-a-power-of-the-original-slow-multiplier.md#passing-to-a-power-without-losing-the-original-width)

Let $z$ be a native ratio representing $b$ at the chosen reduction. If readings at $i\ne j$ are deficient, both $z\beta^i$ and $z\beta^j$ are units of measure bounded in logarithmic units by $A$. If $z$ and $\beta$ were independent, (2) would bound both degrees by $A H(\beta)(33600\ln(3d'))^{36}$. The product of those degrees is at least $D$, since their quotient generates $B(\beta^{j-i})$ over $B$. The two bounds on $D$ force bounded $d'$ when $H(\beta)\le1$. Again sufficiently small $H(\beta)$ excludes this. Write $z$ and $\beta$ as roots of unity times $\rho^u,\rho^v$, taking the generator of the saturated line in $\mathbb Q(\beta)$. For any $k$ with $u+kv\ne0$, we have $B(z\beta^k)=B(\beta)$: its $v$th power is $\beta^{u+kv}$ up to torsion, and the other containment follows from $\rho\in\mathbb Q(\beta)$. At a zero exponent the height vanishes. Consequently
~~~math
 |j-i|D h(\beta)\le D\big(h(z\beta^i)+h(z\beta^j)\big)\le2A .
~~~
The relative height theorem gives the asserted diameter. All constants are uniform over $b$, and the cap may be any prescribed subpower of $p$.

## An unbounded count of individual multipliers would suffice

For the positive uniform gap even one reading per starting value suffices if the number of distinct values can be forced to grow without bound. It suffices to prove the following statement for **some fixed** $0<\epsilon<1$ and $c>0$. On a density-one set of primes, for every fixed integer $B_0$, all sufficiently large primes have the property
~~~math
 \operatorname{ord}_p(x)>p^{1/3},\quad Y_n(x)\le e^{cn}
                    \quad\Longrightarrow\quad |B_1(x)|>B_0 .           \tag{5}
~~~
Here $B_1(x)$ counts all $b\in R_n(x)$ with $Y_n(b)\le p^{1-\epsilon}$. There is no prescribed rate of divergence. A second sufficient condition replaces $|B_1(x)|>B_0$ in (5) by the existence of one $b\in R_n(x)$ and $0\le i<j\le n$ with $j-i>B_0$ and $Y_n(bx^i),Y_n(bx^j)\le p^{1-\epsilon}$. Either condition would suffice; the thresholds $c,\epsilon$ stay fixed as $B_0$ grows.

There is an unconditional lower count in (5). Write
~~~math
 J=\min\left(n-1,\left\lfloor\frac{(1-\epsilon)\ln p}{\ln Y_n(x)}\right\rfloor\right).
~~~
If the order exceeds $4n$, then $|B_1(x)|\ge4J+2$ for sufficiently large $p$. Indeed $R_n(x)$ contains $\pm x^k$ for every $|k|\le J$, as ratios of differences of original powers from zero. All $4J+2$ values are distinct under this order assumption. For $1\le k\le J$, a width-$n$ word at $x^k$ embeds in $kn$ positions at $x$. Splitting into $k$ successive blocks gives $Y_n(x^k)\le Y_n(x)^k$. Reversing the positions preserves the count at the inverse, and complementing the odd-position bits preserves it under a sign change. The two torsion values have at most $n+1$ sums each. This proves the lower bound. It grows as the measured rate tends to zero. For (5) one must force unboundedly many values at a **fixed** rate ceiling as the prime grows.

To see why, suppose the gap fails and choose a **fixed** nontorsion unit of arbitrarily small positive log measure. Remove the exponent gcd of its minimal polynomial, obtaining a fixed $\beta$ of the same log measure and exponent gcd one. The elementary native packing bound $Y_n(\beta)\le(1+2n)^{\deg\beta}e^{nH(\beta)}$ puts its native word inside the transfer catalogue, and below $e^{cn}$, for every sufficiently large $n$ if $H(\beta)$ is chosen small enough in terms of $c,\epsilon$. Make it small enough for the two multiplicative-dependence arguments above as well. The primes splitting completely in its normal closure have positive density. At all but a relative density-zero set of these primes, each reduction $x$ has order above $p^{1/3}$. Indeed on a dyad the primes obstructing this are divisors of nonzero norms of $\beta^l-1$ for $l\le(2X)^{1/3}$, of total log absolute norm $O_\beta(X^{2/3})$. Intersect also with the density-one transfer and test sets. [Fixed-unit packing and positive-density implication](excluding-short-relations-at-a-power-of-the-original-slow-multiplier.md#a-sufficient-problem-about-one-finite-cyclic-group)

At all those reductions the **same** field $K=\mathbb Q(\beta)$ works. Every $b\in B_1(x)$ lifts to a unit of $K$ with $H(z)\le A_\epsilon$. There are only finitely many such units: their degrees are bounded by $[K:\mathbb Q]$ and the elementary symmetric functions bound each minimal-polynomial coefficient in magnitude by $2^{[K:\mathbb Q]}e^{A_\epsilon}$. Distinct residues require distinct lifts at the chosen place. Hence $|B_1(x)|$ is bounded independently of $p$. For two readings the preceding rank-one argument gives the sharper finite-width bound (1). In the second test every deficient pair at a common phase has distance at most $2A_\epsilon/(D h(\beta))$, again independent of the prime and of the phase. Taking $B_0$ above the relevant constant contradicts the proposed condition. Conversely a uniform positive gap bounds $Y_n(x)$ below exponentially at eligible orders by the marked inverse, so both implications hold for sufficiently small $c$. The open combinatorial step is to force either the unbounded count of individual multipliers or unbounded separation at one phase from the small original count.
