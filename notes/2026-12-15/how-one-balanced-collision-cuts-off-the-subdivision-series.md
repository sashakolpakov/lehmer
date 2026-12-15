# How one balanced collision cuts off the subdivision series

Let $\alpha$ be a nontorsion algebraic unit of degree $d$ and put $K_0=\mathbb Q(\alpha)$, $H=\log M(\alpha)$. Suppose two distinct multisets of $j$ nonnegative integers have equal sums of the corresponding powers of $\alpha$. There is an explicit last index for the generating function whose coefficient at $T$ counts the solutions of $u^T=\alpha$ in $K_0$. This cutoff depends only on $j$, even when the power indices, the field and its degree are unrestricted.

Set $K=2j$, $D=(K-1)\log K$. For each prime $q$ define

~~~math
 b_q=\max\{b\ge0:q^{bq}\le K^{q+K-1}\},\qquad
 B_K=\prod_{q\le 2K^2}q^{b_q}.
~~~

Then every successful index satisfies

~~~math
                 T\le 4K!\,D B_K.                                      \tag{1}
~~~

Thus at arity three the series is a polynomial of degree at most 2,069,286,912,000 in every dimension. This generous bound comes from $B_6=2^9 3^4 5^2\cdot7\cdot11=79{,}833{,}600$ and $\log6<9/5$. Without a known collision arity, the [finite-group test for subdivisions](how-many-subdivision-orders-can-share-one-calibrated-multiplier.md) instead has a cutoff that grows with $d$.

## Descent to every divisor at once

Subtract the multisets, cancel common terms, take an inclusion-minimal vanishing subset of the resulting nonzero monomials with their integer coefficients, and shift the smallest exponent to zero. Write $W$ for this polynomial and $N$ for its degree. Its coefficient one-norm is at most $K$ and it has at most $K$ terms. Splitting at each gap of its exponents and taking the norm of the nonzero upper part gives $Nh(\alpha)\le D$, where $h(\alpha)=H/d$. Indeed, for a gap of length $v$ the upper part shifted to start at zero has modulus at most $K$ at the inside conjugates and at most $K|z|^{-v}$ at each outside conjugate $z$. Its norm is a nonzero integer. Summing $vh(\alpha)\le\log K$ over the gaps proves the bound. [Gap argument and power-polynomial congruence](a-prime-power-test-for-sparse-relations-in-the-determinant-degree-series.md#propagating-one-vanishing-polynomial-down-a-power)

Fix a solution $u^T=\alpha$ in $K_0$. For every $w\mid T$, $\mathbb Q(u^w)=K_0$, since $\alpha$ is a power of $u^w$. Put $g=\gcd(T,B_K)$ and $U=T/g$. Then

~~~math
                    W(u^{gv})=0\qquad(v\mid U).                        \tag{2}
~~~

To prove this, start at $v=U$ and remove one prime factor $q$ at a time. In a step from $qv$ to $v$, $u^{gv}$ has absolute height at most $h(\alpha)/q$. The norm of $W(u^{gv})$, raised to the power $1/d$, is at most $K\exp(D/q)$. The minimal polynomials of $u^{gqv}$ and $u^{gv}$ agree modulo $q^{1+\nu_q(gv)}$. This follows from the congruence for characteristic polynomials of powers of integer matrices, applied to the companion matrix of $u^{gv/q^{\nu_q(gv)}}$. All the powers involved have degree $d$ by the field inclusion above. Since $W$ is divisible by the monic minimal polynomial at the preceding step, $W(u^{gv})$ is divisible by $q^{1+\nu_q(gv)}$ in the ring of integers. Every prime removed has $\nu_q(g)=b_q$, including primes larger than $2K^2$, for which $b_q=0$. For those primes $D/q<\log 2$ and $2K<q$. Hence in all cases
$q^{1+\nu_q(gv)}>K\exp(D/q)$. An integral norm divisible by the $`d`$th power of this modulus and smaller in absolute value must vanish. This proves (2).

At $v=1$, the degree-$`d`$ minimal polynomial of $u^g$ divides $W$. The sparse-factor estimate gives $M(u^g)\ge1+0.31d/(K!N)$. Since $d\le N$ and $\log(1+0.31x)\ge x/4$ for $0\le x\le1$, this gives $Nh(u^g)\ge1/(4K!)$. But $Nh(u^g)=Nh(\alpha)/U\le D/U$. Thus $U\le4K!D$. Multiplication by $g\le B_K$ proves (1). [Dobrowolski, Lemma 1](https://www.impan.pl/shop/publication/transaction/download/product/83526#page=3)

## The cost of many simultaneous orders

The minimal polynomials in (2) are all distinct because their roots have distinct positive heights. Their product divides $W$. Counting degrees and multiplying their measures gives the stronger pair of constraints

~~~math
    d\,\tau(U)\le N,\qquad
    H\sum_{v\mid U}\frac1v\le\log\|W\|_2\le\log K.                    \tag{3}
~~~

Here $\tau$ counts positive divisors. The second inequality uses $\log M(u^{gv})=vH/U$, integrality of the remaining factor, and $`M(W)\le\|W\|_2`$ by Jensen and Parseval. In particular $\tau(U)\le D/H$.

Suppose that every index $1,\ldots,m$ succeeds and that $H\ge h_0>0$. Then, as $m\to\infty$, every balanced collision satisfies

~~~math
           \liminf \frac{2j\log m}{m\log\log m}\ge1.                   \tag{4}
~~~

Indeed $T=\mathop{\rm lcm}(1,\ldots,m)$ succeeds. Prime-power roots exist by assumption, and roots of coprime orders $a,b$ combine by choosing integers $i,j'$ with $ib+j'a=1$ and taking the product of the $`i`$th power of the $`a`$th root and the $`j'`$th power of the $`b`$th root. If $K\le(1-\epsilon)m\log\log m/\log m$ for fixed $0<\epsilon<1$, every prime $q$ in $[(1-\epsilon/2)m,m]$ has $K\exp(D/q)=o(m)<q$ uniformly. This follows by bounding $D/q$ by $((1-\epsilon)/(1-\epsilon/2)+o(1))\log\log m$. Hence $b_q=0$ for all these primes and each divides $U$. The prime number theorem gives at least $c_\epsilon m/\log m$ such primes at large $m$. Their squarefree products give exponentially more divisors of $U$ than the upper bound $D/h_0=O_{h_0}(m\log\log m)$ in (3). This proves (4).

At the calibrated multipliers in the linked finite-group test, $H$ is bounded below by an absolute positive constant. A collision supported in the first $n$ sites with $2j\le Q$ lifts by its norm bound, so the estimates apply to those measured equal sums. The [bound for the first balanced collision](a-short-balanced-collision-from-the-large-digit-count-at-one-prime.md) in the separate narrow size window still grows with the input. A cutoff on all determinant degrees would require a uniform arithmetic estimate beyond these fixed-arity results.
