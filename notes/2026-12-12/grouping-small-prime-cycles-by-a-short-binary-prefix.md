# Grouping small prime cycles by a short binary prefix

The extremal exponential rates for ordinary binary subset sums and for three-word coincidences can both be read using only primes at most one fifth of the word length. Multipliers in different prime cycles are grouped by the labeled equalities they give on a short prefix. A count on that prefix and the product of the primes in the group determine, before the full words are examined, which groups to retain. Every fixed source near either extremal rate eventually has its full labeled binary partition reproduced by one of these groups.

## The finite counting rule

At length $n$ let $k=\max(2,\lfloor\log\log n\rfloor)$. Use all primes $\sqrt n<p\le n/5$. At each such prime use the multipliers $y$ of multiplicative order greater than $2k^2$. A word with bits $b_j$ gives the ordinary endpoint $\sum_j b_j y^j$ in $C_p$. Put two marks $(p,y)$ in the same group $\mathcal C$ when they give precisely the same labeled partition of the $2^k$ width-$`k`$ words. Thus two short words agree at one mark in the group exactly when they agree at every mark in it.

Write $f_A$ for the size of a prefix class $A$ in that partition. Keep $\mathcal C$ when both of the following integer comparisons hold (rational powers with integral exponents are cleared by multiplication):
```math
 8^{-k}\sum_A f_A^3\ \ge\ (50/59)^{2k},
 \qquad
 \prod_{(p,y)\in\mathcal C}p\ >\ n^k(17/14)^n.
```
Each distinct multiplier counts once in the product, including when several belong to the same prime. The first quantity is the probability that three independent fair short words agree. The second test counts how much information about an integer norm is supplied by the group.

For a retained group form the vector of ordinary endpoints of a width-$`n`$ word over all its marks. Let $K_n(\mathcal C)$ count the distinct vectors and let $\rho_n(\mathcal C)$ be the probability that three words have equal vectors. Write $B_n$ for the least $K_n(\mathcal C)$ and $A_n$ for the largest $\rho_n(\mathcal C)$ over retained groups. One can assign $2^n$ and $4^{-n}$ on an empty menu. The menu is nonempty for all sufficiently large $n$.

For a nontorsion algebraic unit $\alpha$ let $h(\alpha)$ be the limiting log support size per bit, and $\lambda_3(\alpha)$ the limiting negative log of the triple coincidence probability per bit. The counts above satisfy
```math
 \lim_{n\to\infty}\frac{\log B_n}{n}=\inf_\alpha h(\alpha),
 \qquad
 \lim_{n\to\infty}\frac{-\log A_n}{n}=\inf_\alpha\lambda_3(\alpha).
```
The three words can also be sampled only once, counting success if they agree at every mark of **some** retained group. The negative normalized log probability has the same limit, since there are fewer than $n^2$ groups. This test of a given triple takes polynomially many arithmetic operations in $n$ by direct enumeration of the marks and the short words. Computing the full support or the exact probability by enumerating the long words costs more. Each individual prime has at most $n/5$ possible endpoints. It is their joint reading that preserves the full partitions. [Earlier extremal three-word rate](three-ordinary-words-at-every-superlinear-degree-window.md) · [Prime packets chosen by an order constraint](the-optimal-three-word-exponent-in-prime-cycles-of-nearly-linear-size.md)

The published single-prime criterion has a different set of quantifiers. With base-two logarithms, call $p$ bad at exponent $\delta$ when some $y$ of order at least $(\log p)\log\log\log p$ has at most $p^\delta$ binary endpoints at every polynomial degree up to $\log p$. Theorem 4(c) states that Lehmer is equivalent to the assertion that for every $\epsilon>0$ there exists $\delta>0$ such that the number of these primes up to $X$ is $O_\epsilon(X^\epsilon)$. The count here instead fixes the word length, uses all primes in the displayed interval, and combines marks with the same short partition. [Published single-prime criterion, Theorem 4(c)](https://arxiv.org/pdf/1810.13363#page=3)

## What the prefix certifies at finite width

For a monic unit-constant polynomial $G$, write $H(G)=\log M(G)$. The independent binary remainder modulo $G$ has maximum atom at most $\exp[-kI(H(G))]$, where
```math
 I(s)=v\mathop{\mathrm{arctanh}}(v)-s,\qquad v=\sqrt{1-e^{-2s}}.
```
This works for products and repeated factors. The triple probability is at most the square of the maximum atom. We use the rational constants above because
```math
 I(\log(17/14))>\tfrac16>\log(59/50),
 \qquad \log(17/14)<\tfrac15.
```
For the first inequality use the first two terms of $I(s)=\sum_{j\ge1}v^{2j}/[2j(2j-1)]$ with $v^2=93/289$. The remaining inequalities follow by bounding the exponentials from below by the first three terms of their series. [Binary remainder estimate](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

For all sufficiently large $n$, $\sqrt n>k^{3k/2}$. Each group passing the first test has a nonzero prefix difference $W$ which vanishes at all its marks, because an injective prefix has triple probability $4^{-k}$. Remove its initial monomial and normalize its sign. Every irreducible factor of $W$ is monic integral with unit constant coefficient. At each mark choose a factor $Q$ which reduces to zero there. It is noncyclotomic since $\varphi(r)\ge\sqrt{r/2}$ and the order of the mark exceeds $2k^2$. Indeed a reduced root of $\Phi_j$ has order dividing $j$ and $\varphi(j)<k$ implies $j\le2k^2$.

For **any** signed prefix difference $V$ which is nonzero at a root of this $Q$, its nonzero integral norm is at most
```math
 k^{\deg Q}M(Q)^{k-1}\le k^{3k/2}\lt p .
```
Here $M(Q)\le M(W)\le\sqrt k$ by Jensen and Parseval. Consequently each chosen $Q$ gives exactly the group's prefix partition over the integers. Take the product $G$ of all distinct chosen $Q$. It divides $W$, so $\deg G<k$. Its own prefix partition is the same, since divisibility by all these coprime factors is equivalent to agreement in each of their identical partitions. The triple bound and the first test give $I(H(G))\le\log(59/50)$, and thus $H(G)<\log(17/14)$.

For each $Q$ let $\Theta_Q$ be the sum of $\log p$ over its assigned marks. The second test and additivity of log measure ensure that at least one $Q$ satisfies
```math
             \Theta_Q>(\deg Q)\log n+(n-1)H(Q).
```
Every width-$`n`$ signed word $V$ vanishing at all the marks of the group must vanish at this $Q$. Otherwise the nonzero resultant $`\mathop{\mathrm{Res}}(Q,V)`$ has absolute value at most $n^{\deg Q}e^{(n-1)H(Q)}$. Each assigned root at a prime $p$ contributes a factor of $p$ to this integer. Indeed evaluation at the distinct assigned roots gives independent quotients of the finite algebra $\mathbb F_p[T]/Q$. Multiplication by $V$ has image in their common kernel, so its matrix loses at least that many ranks modulo $p$. Its integral determinant is the resultant, and its Smith invariants give the claimed divisibility. This contradicts the displayed bound.

Thus every full equality at a retained group is an equality at one fixed nontorsion unit of degree below $k$, simultaneously for all words and all their pairs. In particular, writing $\eta_k$ for the smallest log measure among nontorsion units of degree at most $k$, one has
```math
 K_n(\mathcal C)\ge e^{nI(\eta_k)},\qquad
 \rho_n(\mathcal C)\le e^{-2nI(\eta_k)} .
```
Dobrowolski gives $I(\eta_k)\gg(\log\log(3k)/\log(3k))^3$. The degree in this bound is the short prefix length, even though the words being counted have length $n$. This estimate still tends to zero as a bound on the per-bit rate. [Dobrowolski's degree bound](https://doi.org/10.4064/aa-34-4-391-401)

## Why a fixed source is reproduced exactly

Fix a nontorsion unit $\alpha$ with $\lambda_3(\alpha)/2<\log(59/50)$, and denote its minimal polynomial by $P$. The limit defining $\lambda_3$ exists by supermultiplicativity of triple agreement under concatenation. A nonzero finite signed relation $W_0$ at $\alpha$ exists since the collision-free value would give $\lambda_3=\log4$.

At every sufficiently large $n$, each reduction of $P$ to a scalar root in the selected prime interval has the same labeled width-$`k`$ partition as $\alpha$. For instance the norm of each nonvanishing signed prefix at $\alpha$ is at most $k^{\deg P} e^{kH(P)}<\sqrt n$. Also every such reduction has order greater than $2k^2$: for $1\le j\le 2k^2$, the nonzero norm of $\alpha^j-1$ has logarithm at most $(\deg P)\log2+jH(P)=o(\log n)$. All these roots belong to a single group, denoted by $\mathcal C_n$.

If $a_p$ counts distinct scalar roots of $P\bmod p$, the prime ideal theorem in the fixed number field $\mathbb Q(\alpha)$ gives
```math
  \sum_{\sqrt n\lt p\le n/5} a_p\log p=(1/5+o_\alpha(1))n.
```
Away from the finitely many primes dividing the index of the power order or the discriminant, scalar roots are the prime ideals of residue degree one. The contribution of prime ideals of higher degree up to $n/5$ is $O_\alpha(\sqrt n\log n)$. This also explains why several roots at one prime must be counted separately. The strict margins in both tests now guarantee that $\mathcal C_n$ is retained. [Prime ideal theorem](https://personal.science.psu.edu/rcv4/personal/Publications/MNTI/10.0_pp_168_198_The_Prime_Number_Theorem.pdf#page=27)

There may be additional marks in $\mathcal C_n$. From $k>\deg W_0$ onwards, their chosen native factors can all be taken from the **fixed finite** factorization of $W_0$. The exact prefix-transfer argument applies also with $W_0$ as the host: each of its factors has fixed degree and measure. A factor in that list whose full binary partition differs from the one at $\alpha$ has a first finite width at which they differ. Zero-padding the two distinguishing words rules that factor out of this group at every larger $k$. Hence eventually every mark of $\mathcal C_n$ is a reduction of a factor giving the same native binary equalities as $\alpha$ at every width. Any native equality at $\alpha$ therefore holds at every mark of the group. Conversely, repeat the finite weight argument with the choices from $W_0$ (their product has degree below $k$ and they have the same prefix partition). It forces every joint equality to hold at one of these native factors, and hence at $\alpha$. The group reproduces the whole width-$`n`$ partition exactly.

The support limit $h(\alpha)$ exists by submultiplicativity. At each unit, the finite normalized log support and finite negative normalized log triple probability bound their respective limits from above, by the block inequalities. The finite comparison therefore gives the required bound on each side of the two extremal identities. For the opposite bounds test fixed sources approaching the respective infima. The condition on $\lambda_3$ permits this in both cases: $\lambda_3(\alpha)/2\le h(\alpha)$ by the support bound for a triple, and the degree-ten Salem unit has $h(\alpha)\le\log M(\alpha)<\log(59/50)$. The latter support bound follows from the usual embedding box estimate. [Lehmer's Salem number](https://www.maths.ed.ac.uk/~chris/papers/Salem_survey290115.pdf#page=5) · [Embedding bound and extremal exponents](three-ordinary-words-at-every-superlinear-degree-window.md#the-rate-at-one-unit)

## How small the primes can be in this test

More generally take $\sqrt n<p\le a n$ for any fixed $a>0$. Replace the first threshold by $e^{-2tk}$ and the second by $n^k e^{sn}$, where $0<s<a$ and $0<t<I(s)$. The same finite comparison holds, and every fixed source with $\lambda_3(\alpha)<2t$ is reproduced exactly for all sufficiently large $n$. In particular, for **each** fixed $a>0$, uniform exponential decay of the probability that three ordinary words agree on some retained group is equivalent to Lehmer's conjecture. Under a gap the finite comparison gives it after a union bound over the groups. If the gap fails, sources with log measure tending to zero have $\lambda_3(\alpha)\le2\log M(\alpha)\to0$, each eventually reproduced by the test. This converse takes $n\to\infty$ at a fixed source before taking smaller sources. The test can use any $k\to\infty$ satisfying $k^2=o(\log n)$ in place of the displayed choice.

## How much each collection of prime readings contributes

There is a finite lower bound after arbitrarily many coordinates have been erased. Fix a nontorsion unit $\alpha$ of degree $d$ and log measure $H$. Let $S$ be any set of distinct prime–root pairs $(p,y)$ of its minimal polynomial, with no interval restriction. Put $w=\sum_{(p,y)\in S}\log p$. Write $K_n(S)$ for the number of jointly attained binary tuples and $\rho_n(S)$ for their triple coincidence probability. Put $E_3(S)=-\tfrac12\log\rho_n(S)$ and
```math
 l=\min\left(n,\max\left(0,\left\lfloor\frac{w-d\log n}{H}\right\rfloor\right)\right).
```
When $l\ge1$ the whole length-$`l`$ binary partition at $\alpha$ is preserved by $S$. Indeed a nonzero difference at $\alpha$ has norm of absolute value at most $l^d e^{(l-1)H}<e^w$. Vanishing at all these roots would force its norm to be divisible by a product of size $e^w$, including the number of distinct roots at each prime. The same partition assertion is trivial for $l=0$. Adding the remaining $n-l$ independent sites increases support and contracts the endpoint $\ell^3$ norm. Thus for **every** choice of $S$ one has
```math
 l h(\alpha)\le\log K_n(S),\qquad
 l\lambda_3(\alpha)/2\le E_3(S)\le\log K_n(S)
    \le\min\{w,\,nH+d\log(2n+1)\}.
```
In particular at small $H$, $\lambda_3(\alpha)/2\ge H-H^2/3-O(H^3)$. Up to the displayed degree and rounding errors, every subcollection retains at least a fraction $1-H/3-O(H^2)$ of $\min(w,nH)$ in triple entropy. The bounds hold simultaneously along any order in which coordinates are read. [Projected three-word bound](quadratic-excess-in-three-word-binary-collisions.md)

For a fixed Salem number $1<\beta<2$ this gives the sharper finite support formula
```math
 \left|\log K_n(S)-\min\{w,n\log\beta\}\right|
       \le d\log(2n+1)+\log\beta .
```
Indeed the subset sums of $1,\beta,\ldots,\beta^{l-1}$ have gaps at most one: adjoining $\beta^j$ joins two translated copies of a set with gaps at most one, and $\beta^j-\sum_{i<j}\beta^i\le1$ by $\beta\le2$. Their range plus one is at least $\beta^l$, giving $K_l(\beta)\ge e^{lH}$ and the claimed bound. Therefore if $S_1\subseteq S_2$ and $w(S_2)\le nH$, then
```math
 \log\frac{K_n(S_2)}{K_n(S_1)}
       \ge w(S_2)-w(S_1)-d\log n-H .
```
This is an additive gain in log support from the added readings, regardless of their order or individual primes. The guaranteed range of this accumulation is $nH$. A lower bound on its length proportional to $n$, uniformly over the small sources, is still missing. [Sharp sampling cost at a fixed Salem number](the-optimal-three-word-exponent-in-prime-cycles-of-nearly-linear-size.md)

## Checking the grouping on a finite example

For a small illustration use a length-three pilot, length-twelve words, and primes from 5 through 71. These sizes illustrate the grouping and the lifting argument, with a larger prime range than the asymptotic rule. Take the pilot partition at a root of $T^2-T-1$. Its eight words give six singletons and one pair. Checking the order cutoff $18$ gives exactly the following marks in its group:
```math
 (31,13),\ (41,7),\ (41,35),\ (59,26),\ (59,34),
 \ (61,18),\ (61,44),\ (71,9),\ (71,63).
```
Starting from the zero vector, at each site add the current endpoint multiplicities to their translate by the tuple of current powers. The resulting 4,096 words give 609 distinct vectors and 337,168 ordered coincident triples. Computing instead in the integral basis $1,\alpha$ with $\alpha^2=1+\alpha$ gives the same counts. Every mark is a root of the polynomial, so all native equalities persist; equality of the support sizes then certifies equality of the entire labeled partitions. At the first mark by itself all 31 residues occur. Checking all 36 ways to retain just two of the nine marks gives all 609 endpoints in every case, including pairs at the same prime.
