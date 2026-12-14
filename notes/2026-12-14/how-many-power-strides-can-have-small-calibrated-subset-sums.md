# At almost every power stride all the binary subset sums are distinct

At a prime $p$ put $n=\lceil\log_2p\rceil$ and $a=\lfloor\log_2n\rfloor$. Write $S_a(y)$ for the subset sums of the first $a$ powers of $y$, starting with $1$. For a multiplier $x$ of order at least $n$, count the strides at which two different binary words have the same reading:
```math
        B(x)=\#\{1\le j\le a: |S_a(x^j)|\lt 2^a\}.
```
For **every** such multiplier at **every** sufficiently large prime,
```math
\begin{aligned}
 \log(1+B(x))&\le(2\log2+o(1))\frac{\log a}{\log\log a},
 \\ |S_a(x)|\lt 2^a\quad\Longrightarrow\quad
 \log(1+B(x))&\le(\log2+o(1))\frac{\log a}{\log\log a}.
\end{aligned}                                                        \tag{A}
```
Here $\log$ denotes the natural logarithm and both errors are uniform. Thus all $2^a$ ordinary subset sums are distinct at $a-a^{o(1)}$ or more of the first $a$ strides. Both constants are attained to leading order at a positive proportion of the primes in every sufficiently large dyad, without any hypothesis on small Mahler measures. In particular the actual number of exceptional strides can grow faster than every fixed power of $\log a$.

The injective strides read $1,x^j,\ldots,x^{(a-1)j}$. They can extend beyond the original $a$ positions at stride one; (A) does not assert that those original sums are all distinct.

## A test at smaller digit-sum growth

Fix $1<T\le6/5$. Let $C_T(p)$ consist of $y\in\mathbb F_p^\times$ of order at least $n$ having a binary collision of width $a$ and satisfying
```math
                       |q_y S_a(y)|\lt T^a.
```
Here $q_y$ is two less than the least number of positions on which two equal readings differ, and $q_y S_a(y)$ consists of sums of $q_y$ elements of $S_a(y)$. One can also take the subset $E_T(p)$ in which the 19-position sums at $y^k$ are all distinct for every $1\le k\le(a-1)/10$. We use $E_T(p)$ for the set here. The earlier test uses the same symbol for its cardinality. [The 19-position test](a-19-position-test-for-the-high-degree-mahler-count.md)

For either choice $\mathcal C=C_T(p)$ or $E_T(p)$ count the indices
```math
                N(x)=\#\{1\le j\le a:x^j\in\mathcal C\}.
```
Uniformly as $p\to\infty$,
```math
\begin{aligned}
 x\in\mathcal C:\qquad &\log(1+N(x))\le(\log 2+o(1))\frac{\log a}{\log\log a},
 \\ x\in\mathbb F_p^\times:\qquad &\log(1+N(x))\le(2\log 2+o(1))\frac{\log a}{\log\log a}.
\end{aligned}                                                     \tag{1}
```
For $C_T$, both constants are attained to leading order at a positive proportion of the primes in every sufficiently large dyad if a nontorsion algebraic unit has measure below $T$. For $E_T$, the same holds if a unit of stable degree above 55 has measure below $T$. The stable degree is the least degree of a positive power. In the absence of the corresponding source, the set is empty at every sufficiently large prime by the lifting test. The existence condition for $C_T$ holds at $T=6/5$ by the degree-ten Salem example. Existence for $E_T$ at this threshold remains open.

There is a complementary result about the ordinary binary support. For $x\in C_T(p)$ let $d$ be the degree of its lifted irreducible factor. At every integer stride satisfying
```math
               j\ge4d,\qquad a^d T^{j(a-1)}\lt p,                          \tag{2}
```
all $2^a$ binary sums at $x^j$ are distinct. The lower endpoint is at most $4a\log T/\log4$. For $x\in E_T(p)$ the weaker exclusion $x^j\notin C_T(p)$ already holds from $j\ge a/24$ while $a^{2a}T^{j(a-1)}<p$.

## What the power of a unit can cost

Let $Q$ be the minimal polynomial of a nontorsion algebraic unit $\beta$, let $D=\deg Q$, and put $H=\log M(Q)$. Factor out the largest substitution $Q(X)=B(X^h)$. Write $s$ for the stable degree of $\beta$ and $t=\deg B/s$. For $j\ge1$ put $e_j=D/[\mathbb Q(\beta^j):\mathbb Q]$. Then
```math
 \log M(\beta^j)=jH/e_j,\qquad e_j\le t\gcd(h,j),\qquad
                 t\ll H(\log(2s))^{13}.                               \tag{3}
```

The first identity follows from absolute height. Partition conjugates by their quotient being a root of unity. A power killing all those quotients gives exactly $s$ classes, each of size $D/s$. The class of $\beta$ consists of $t$ complete cosets of $\mu_h$, the $h$-th roots of unity. Those conjugates with $j$-th power equal to $\beta^j$ belong to $\beta\mu_j$. Its intersection with each coset has at most $\gcd(h,j)$ elements.

For the last inequality take $\gamma=\beta^h$, and let $K$ be its stable field, obtained by the same procedure. Its class norm is $\xi\gamma^t\in K$ for a root of unity $\xi$. Over $F=K(\xi,\mu_t)$ the extension $F(\gamma)/F$ is Galois and its orbit is $\gamma\mu_v$ for some $v\mid t$. Conjugating this orbit shows that every root of $B$ occurs with all its $\mu_v$ rotations, forcing $B$ to be a polynomial in $X^v$ since its constant is nonzero. Maximality of $h$ gives $v=1$. In particular $\gamma$ has relative degree at most $s$ over the cyclotomic field $\mathbb Q(\xi,\mu_t)$. The relative height bound of Amoroso and Zannier gives absolute logarithmic height $\gg 1/[s(\log(2s))^{13}]$. Multiplication by $st$ proves (3), since $M(B)=M(Q)$. [Amoroso and Zannier, Theorem 1.1](https://www.numdam.org/item/ASNSP_2000_4_29_3_711_0/) · [Stable class calculation](one-rotated-gcd-pattern-remains-after-removing-finitely-many-signed-factors.md#the-degree-relevant-to-a-signed-relation)

Consequently all $j$ with $M(\beta^j)<T$ belong to the list
```math
        j=g u,\qquad g\mid h,\qquad 1\le u\ll(\log T)(\log(2s))^{13}.    \tag{4}
```
Indeed take $g=\gcd(h,j)$ in (3). The count is at most the divisor count $\tau(h)$ times the upper bound on $u$. Uniformly for $h\le U$, one has $\log\tau(h)\le(\log2+o(1))\log U/\log\log U$. To see the upper bound directly, split prime divisors at $z=\log U/(\log\log U)^3$. The primes through $z$ contribute at most $z\log(1+\log_2 U)$ to $\log\tau(h)$. For the remaining primes use $v+1\le2^v$ and $\sum_{\ell>z}v_\ell(h)\le\log U/\log z$. The first contribution is $o(\log U/\log\log U)$.

## The lift for one or several tested strides

We first prove (A). For each colliding stride $j\le a$, normalize a signed collision $W_j$ of degree below $a$ by removing a power of $X$ and choosing the leading coefficient $+1$. Its constant term is $\pm1$. A monic irreducible factor $P_j$ vanishes at $x^j$ modulo $p$ and satisfies $M(P_j)\le M(W_j)\le\sqrt a$ by Jensen and Parseval. Its roots are units. They are nontorsion: $\mathrm{ord}(x^j)\ge n/a>2a^2$ for large $p$, whereas any cyclotomic polynomial of degree below $a$ has conductor below $2a^2$, by $\varphi(k)\ge\sqrt{k/2}$. The order of its residue root divides that conductor.

Choose any colliding $i\le a$ and take an irreducible factor $Q$ of $P_i(X^i)$ vanishing at $x$ modulo $p$. Every root $\beta$ of $Q$ is a nontorsion unit, $D=\deg Q<ia$ and $M(Q)\le M(P_i)\le\sqrt a$. For every colliding $j\le a$, the norm of $W_j(\beta^j)$ is divisible by $p$ and has magnitude at most
```math
                a^D M(Q)^{j(a-1)}\le a^{3a^2/2}\lt p .
```
The last inequality holds uniformly at large natural widths because $\log p>(2^a-1)\log2$. Hence $W_j(\beta^j)=0$, so the minimal polynomial of $\beta^j$ divides $W_j$ and $M(\beta^j)\le\sqrt a$. In (4) use $T=2\sqrt a$ for the strict upper bound. The factor $\log(2\sqrt a)$ contributes only $O(\log\log a)$ to the logarithm of the count. With $h,s\le D<a^2$ the divisor estimate proves the first bound of (A). If $x$ itself collides, take $i=1$ and $D<a$, proving the second. If there are no colliding strides the conclusion holds directly.

For $x\in C_T(p)$ the 19-position note gives a unique monic irreducible unit polynomial $P$ dividing the signed returns and vanishing at $x$ modulo $p$. Its root $\alpha$ is nontorsion, $d=\deg P<a$, $M(P)<T$, and $q_x\ge3$. The equality partition of $q_x$-digit sums agrees with the partition at $\alpha$, so the independent first $d$ coordinates give $(q_x+1)^d<T^a$.

Suppose $y=x^j\in C_T(p)$ and $a^{2a}T^{j(a-1)}<p$. Any difference $V$ of its digit words of width $a$, with digits from $0$ to $q_y$, has
```math
              |N_{\mathbb Q(\alpha)/\mathbb Q}V(\alpha^j)|
                   \le(aq_y)^d M(P)^{j(a-1)}\lt p .
```
If it vanishes at $y$, this norm is divisible by $p$ and hence zero. Conversely vanishing at $\alpha^j$ implies vanishing modulo $p$ at $y$. The signed word defining $q_y$ lifts, so the sharp digit-alphabet inequality gives $M(\alpha^j)^a\le|q_y S_a(y)|<T^a$. Every $j\le a$ is inside this window for large $p$. Applying (4) with $h,s<a$ proves the first upper bound in (1). [Sharp digit-alphabet theorem](../../research/lehmer-mahler-measure/the-sharp-digit-alphabet-from-one-integral-relation.md)

For arbitrary $x$ and a nonempty set of passing strides choose one $i\le a$. Obtain $P_i$ as above for $x^i$, and choose any monic irreducible factor $Q$ of $P_i(X^i)$ vanishing at $x$ modulo $p$. It defines a nontorsion unit $\beta$, has degree below $a^2$, and has $M(Q)\le M(P_i)<T$. For every other passing $j\le a$ one has $Q\mid P_j(X^j)$. Otherwise the resultant is divisible by $p$ but has absolute value at most $2^{a^4}T^{2a^2}<p$ for large $a$, by the product of root differences. Thus $P_j$ is the minimal polynomial of $\beta^j$ for every passing $j$, including $i$. Use (4) with $h,s<a^2$. The divisor exponent doubles and the polylogarithmic factor still contributes $o(\log a/\log\log a)$. This proves the second upper bound.

For (2), Dimitrov's house bound gives a conjugate of $\alpha$ of modulus at least $2^{1/(4d)}$. At its $j$-th power of modulus at least two, the leading term of any nonzero signed word strictly dominates the sum of all preceding terms in modulus. Its norm is at most $a^d M(P)^{j(a-1)}$, so it cannot vanish at $x^j$ within (2). [Dimitrov's theorem](https://annals.math.princeton.edu/articles/22975)

For the earlier exclusion at $x\in E_T(p)$, the stable degree satisfies $s\ge56$. The norm to the stable field is a nontorsion unit of degree $s$ and measure $M(P)$, since its conjugates are the products in the torsion classes. Products from different classes have nontorsion quotient. Voutier's bound gives
```math
 sH\ge \frac{s}{4}\left(\frac{\log\log s}{\log s}\right)^3>0.578.
```
The right-hand expression increases for $s\ge56$, by logarithmic differentiation. At 56 use $\log56<4.026$ and $\log\log56>1.392$. If $x^j$ also passes within the indicated window, $jsH/d\le\log M(\alpha^j)<\log T$. Together with $d<a\log T/\log4$ this implies $j/a<(\log T)^2/(0.578\log4)<1/24$ using $\log(6/5)<0.1824$ and $\log4>1.386$. [Voutier's explicit height bound](https://doi.org/10.4064/aa-74-1-81-95)

## Attaining the divisor exponents at primes

Fix a source of the relevant type and replace it by its stable class norm. Its minimal polynomial $P$ now has fixed degree $d$ preserved by every power, and the same measure below $T$. Every sufficiently large prime $p$ splitting completely in its fixed splitting field has a scalar root $z$. Every such $z$ has order at least $n$: for $1\le r<n$, the nonzero norm of $\alpha^r-1$ is at most $2^d M(P)^r<p$ for large $p$, since $M(P)<2$.

There is a fixed signed collision word $W$ at $\alpha$ since the number of binary sums at width $k$ is at most $(10k)^d M(P)^{k-1}$. Put $`q_0=\|W\|_1-2`$. The analogous bound $(10q_0 k)^d M(P)^{k-1}<T^k$ holds for all sufficiently large $k$. These bounds follow by counting digit sums in the embedding box of the fixed unit. A constant depending on $P$ in the box estimate also suffices. [Fixed-alphabet bound](../../research/lehmer-mahler-measure/the-sharp-digit-alphabet-from-one-integral-relation.md#rounding-a-word-at-its-two-ends)

Let $A=\lfloor\log_2\lceil\log_2 X\rceil\rfloor$ for the prime dyad $(X,2X]$, so $a=A+O(1)$. For $b=1,2$ form the longest initial product of primes bounded by
```math
                  A^b\exp[-(\log A)^{2/3}].
```
The largest prime $y$ in the product satisfies $y\sim b\log A$ by the prime number theorem, and $\pi(y)=(b+o(1))\log A/\log\log A$. Delete the prime factors of $p-1$ from that product to obtain $h$. Averaged over the primes in the dyad, the number of deletions is $O(\sum_{\ell\le y}1/(\ell-1))=O(\log\log(3y))$ by Brun–Titchmarsh. Outside a density-zero subset of the dyad there are at most $\sqrt{\pi(y)}$ deletions, simultaneously for $b=1,2$. Chebotarev gives a positive proportion of completely split primes in what remains. At each such prime,
```math
              \log\tau(h)=(b\log2+o(1))\frac{\log a}{\log\log a}.
```
[Dyadic sieve and splitting estimates](counting-common-refinements-of-binary-sums-at-prime-roots.md#realizing-a-positive-fraction-of-the-indices-at-genuine-scalar-roots)

Take $x$ to be the unique $h$-th root of $z$ modulo $p$. For any $j\mid h$ put $u=h/j$. The multiplier $y_j=x^j$ has the same order as $z$ and satisfies $y_j^u=z$. If $u=o(a)$ uniformly, the relation $W(X^u)$ fits within width $a$ and gives $q_{y_j}\le q_0$. Split the $a$ positions into congruence classes modulo $u$. Each class has length tending to infinity uniformly, and its digit sums reduce from those at $\alpha$ up to a scalar prefactor. Multiplying the bounds $<T^k$ for the separate lengths $k$ gives $|q_{y_j} S_a(y_j)|<T^a$. If $d>55$, each $y_j$ also passes the 19-position screen. Indeed every root $\beta$ of $P(X^u)$ has $\deg(\beta^v)\ge d$ for every $v$ since $(\beta^v)^u$ has degree $d$. For a signed word $V$ of width 19 and $1\le v\le a$, the resultant with $V(X^v)$ is therefore nonzero and bounded by $19^{du}M(P)^{18v}<p$.

For $b=1$ all $j\mid h$ satisfy $j\le a$ and $u\le A\exp[-(\log A)^{2/3}]$. The choice $j=1$ ensures that $x$ itself passes. For $b=2$ choose a uniformly random divisor $j$ of $h$. Its logarithm has mean $\frac12\log h$ and variance $\frac14\sum_{\ell\mid h}(\log\ell)^2\le\frac14(\log h)\log y$. By Chebyshev, a fraction $1-o(1)$ of the divisors have their logarithm within $\frac14(\log A)^{2/3}$ of its mean. For these divisors both $j$ and $u$ are at most $A\exp[-(\log A)^{2/3}/4]$. This supplies the lower bound in each line of (1), with possibly different multipliers $x$ at the same prime.

For (A) alone take $\alpha=(1+\sqrt5)/2$ and use the primes that split in $\mathbb Q(\sqrt5)$. Its measure is less than two, so the same order argument gives $\mathrm{ord}(z)\ge n$. For every selected divisor, the ordinary signed return $X^{2u}-X^u-1$ already fits inside the $a$ positions and vanishes at $x^j$. No digit-alphabet estimate is needed. This proves unconditional attainment of both constants in (A).
