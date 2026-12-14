# A 19-position test for the high-degree Mahler count

For a prime $p$, put $n=\lceil\log_2p\rceil$, $a=\lfloor\log_2n\rfloor$. For a nonzero residue $x$, let $S_t(x)$ be the sums of subsets of $1,x,\ldots,x^{t-1}$. Fix $1<T\le6/5$. The following count uses only arithmetic in the prime field and cardinalities of ordinary sumsets.

* Take $x$ of multiplicative order at least $n$ with two different subsets of the first $a$ positions having the same sum. Let $k$ be the minimum size of the symmetric difference of any two such subsets, and put $q=k-2$. For the primes considered below, $k\ge3$.
* Retain $x$ if $|qS_a(x)|<T^a$, where $qS_a(x)$ is the sum of $q$ copies of the subset-sum set.
* Count a retained $x$ in $E_T(p)$ when $|S_{19}(x^j)|=2^{19}$ for every $1\le j\le\lfloor(a-1)/10\rfloor$.

The stable degree of a unit is the least degree of any of its positive powers. The following alternatives are exhaustive.

1. If every nontorsion unit of stable degree greater than 55 has Mahler measure at least $T$, then $E_T(p)=0$ for every sufficiently large prime.
2. If one such unit has measure less than $T$, then there are constants $c,\delta>0$ such that in **every** sufficiently large dyadic interval $(X,2X]$, at least a proportion $\delta$ of the primes have $E_T(p)\ge c a$.

In particular the residual degree-weighted Abel limit at $T$ is zero exactly when
```math
 \liminf_{X\to\infty}\frac{1}{\pi(2X)-\pi(X)}
              \sum_{X\lt p\le2X}\frac{E_T(p)}{a(p)}=0.                    \tag{1}
```
The same equivalence holds after deleting any fixed density-zero set of primes from the sum. The criterion gives a literal finite reduction at any threshold where (1) can be proved. At $6/5$ the low-degree calculation is already complete. No estimate proving (1) for the unrestricted count at any fixed $T>1$ is known here. [Degree-weighted Abel limit](reading-the-degree-cutoff-from-a-determinant-count.md) · [Four signed templates through stable degree 55](the-rational-degree-series-at-bounded-stable-degree.md#the-exact-series-at-stable-degree-55-and-threshold-65)

## What one prime certifies

A shortest-support collision gives a polynomial $W$ with $k$ nonzero coefficients in $`\{-1,1\}`$, degree below $a$ and $W(x)=0$. Trim zero end coefficients and choose the sign to make the leading coefficient positive. One or two terms cannot vanish, since a binomial would give $x^{2h}=1$ for some $0<h<a$ while $n>2a$. An irreducible monic factor $P$ with $P(x)=0$ modulo $p$ has degree $d<a$, constant term $\pm1$ and $M(P)\le\sqrt a$ by Jensen and Parseval. Its root $\alpha$ is nontorsion because a cyclotomic conductor with degree $d$ is at most $2d^2<n$.

Each difference $V$ of digit words of width $a$ and alphabet $0,\ldots,q$ has coefficients of magnitude at most $q\le a$. If $P\nmid V$, its nonzero resultant has magnitude at most $(qa)^d M(P)^{a-1}\le a^{5a/2}<p$. Thus all equalities among the $q$-fold sums lift exactly, including the signed return $W$. The sharp digit-alphabet theorem applied to $W$ gives
```math
         M(P)^a\le |qS_a(\alpha)|=|qS_a(x)|\lt T^a.                     \tag{2}
```
This inference has no error term. The bounds above hold, for example, whenever $a\ge8$, since $\log p>(2^a-1)\log2$. Any other factor of a trimmed binary collision vanishing at $x$ gives the same $P$: two distinct monic factors of degrees below $a$ and measures at most $\sqrt a$ have nonzero resultant at most $2^{a^2}a^a<p$ for all sufficiently large $p$. [Sharp digit alphabet and all-width inequality](../../research/lehmer-mahler-measure/the-sharp-digit-alphabet-from-one-integral-relation.md) · [Exact lifting at this width](testing-binary-growth-on-one-growing-prime-stride.md#the-full-test-and-its-endpoint)

If the stable degree is at most 55, the classification at $6/5$ says $P=B(X^s)$, where $B$ is one of $L(X),L(-X),S(X),S(-X)$. Here $L$ and $S$ are the signed polynomials of degrees 10 and 18 with respective positive exterior roots $1.176280818\ldots$ and $1.188368147\ldots$. Hence $s\le(a-1)/10$ and $B(x^s)=0$ gives two equal 19-position subset sums. Conversely if the stable degree is greater than 55, no power of $\alpha$ can satisfy any nonzero polynomial of degree at most 18. For a signed polynomial $V$ of degree at most 18,
```math
     |N_{\mathbb Q(\alpha)/\mathbb Q}V(\alpha^j)|
             \le 19^d M(P)^{18j}.
```
If $V(x^j)=0$, that positive integer is divisible by $p$. Using (2), it follows that $S_{19}(x^j)$ is injective for **every** integer
```math
       1\le j\le J(p,T)
       =\left\lfloor\frac{\log p-a\log19-1}{18\log T}\right\rfloor .  \tag{3}
```
For large primes this exceeds $(a-1)/10$. Thus among the retained multipliers the first failing stride is either at most $(a-1)/10$ or strictly greater than (3), allowing infinity. The short test identifies the stable-degree alternative exactly. In the high-degree case the stable field contains a unit of the same measure whose every power generates that field: take the relative norm of $\alpha$ to the field of a power that kills all torsion ratios. Its conjugates are the products within those classes. This gives a polynomial on the original admissible list. [Relative norm and stable degree](the-rational-degree-series-at-bounded-stable-degree.md#the-finite-list-of-polynomials-before-substitution)

## How a single exception forces linearly many multipliers

Fix a unit of stable degree greater than 55 and measure below $T$. By the class norm we may take a root $\alpha$ of a fixed polynomial $P$ whose powers all have the same degree $d>55$. Write $H=\log M(P)$. Binary sums at $\alpha$ have at most $(1+2m)^d e^{(m-1)H}$ different values at width $m$, by boxing their embeddings. As $M(P)<T<2$, some fixed nonzero signed word $W$ vanishes there. Put $`q_0=\|W\|_1-2\ge1`$. The same bound with $2m$ replaced by $2q_0m$ shows that
```math
                  |q_0 S_m(\alpha)|\lt T^m\qquad(m\ge m_0)
```
for some fixed $m_0$. [Embedding bounds for fixed alphabets](../../research/lehmer-mahler-measure/the-sharp-digit-alphabet-from-one-integral-relation.md#rounding-a-word-at-its-two-ends)

Consider a prime in $(X,2X]$ with an eligible root $z$ of $P$. Let $a_X=\lfloor\log_2\lceil\log_2 X\rceil\rfloor$. Fix $0<c_0<1/(m_0+\deg W+2)$ and take all $s\le c_0 a_X$ coprime to $p-1$. Each has a unique $s$-th root $y$ of $z$ in the prime field, of order at least that of $z$. Different $s$ give different $y$, since the order of a common root would divide the difference of the indices. The return $W(X^s)$ fits inside width $a$ and gives $q(y)\le q_0$. Split the positions into residue classes modulo $s$. Every class has length at least $m_0$ and its scalar reading uses consecutive powers of $z$, up to an invertible prefactor. Multiplying the upper bounds on their numbers of possible values gives $|q(y)S_a(y)|\le|q_0 S_a(y)|<T^a$.

For a signed $V$ of degree at most 18, the polynomials $P(X^s)$ and $V(X^j)$ are coprime in characteristic zero. For every root $\beta$ of the former, $\mathbb Q(\beta^j)$ contains $\mathbb Q((\beta^s)^j)$ of degree $d$. Their resultant has absolute value at most $19^{ds}M(P)^{18j}<p$ uniformly for $s,j\le a$ once $p$ is sufficiently large. Consequently none of the 19-position readings at the required strides can collide at $y$. This proves all the constructed $y$ count in $E_T(p)$.

A positive proportion of every large prime dyad both splits in the fixed splitting field of $P$ and has $\gg a_X$ integers through $c_0a_X$ coprime to $p-1$. For clarity, start with integers free of prime factors through a fixed $Q$, of density $b_Q=\prod_{\ell\le Q}(1-1/\ell)\gg1/\log Q$, the product over primes. An additional prime divisor $\ell>Q$ of $p-1$ removes at most $c_0a_X/\ell$ integers. Brun–Titchmarsh, summed over $Q<\ell\le c_0a_X$, bounds the total loss across the dyad by $O(c_0a_X X/(Q\log X))$. Taking $Q$ sufficiently large, Markov's inequality leaves a positive fraction of the completely split primes with the required count. Primes where some root has order below $\lceil\log_2(2X)\rceil$ divide the product of the nonzero norms of $\alpha^i-1$ through that bound. Its logarithm is $O_P((\log X)^2)$, excluding only $O_P(\log X)$ primes. This proves the stated alternatives and (1). [Dyadic sieve and fixed-field splitting estimates](counting-common-refinements-of-binary-sums-at-prime-roots.md#realizing-a-positive-fraction-of-the-indices-at-genuine-scalar-roots)

## Each fixed alphabet can be tested separately

Let $E_{T,q}$ count just the marks in $E_T$ with the specified value of $q$. To prove (1) it suffices to prove its analogue separately for every fixed integer $q\ge3$, at the same $T$. Both the sequence of dyads realizing the lower limit and the discarded density-zero set may depend on $q$. This implication does not require exchanging a sum and a limit.

Indeed, in the construction choose $W$ having **minimum weight among all nonzero signed multiples** of $P$, without a width bound. Put $`q_*=\|W\|_1-2`$. In the free unit group modulo torsion of $K=\mathbb Q(\alpha)$, let $m$ be the gcd of the coordinates of $\alpha$. Restrict $s$ also to indices coprime to $m$. These still have positive density in the sieve: include the finitely many prime divisors of $m$ in the initial set of excluded prime factors. The polynomial $P(X^s)$ is irreducible. If $\beta^s=\alpha$ with $[K(\beta):K]=e\le s$, its norm gives $N(\beta)^s=\alpha^e$, so $s\mid em$ and hence $e=s$.

Any signed word $U$ of width $a$ with $U(y)=0$ is divisible by $P(X^s)$, since otherwise their nonzero resultant is at most $a^{ds} M(P)^{a-1}<p$. Writing $U(X)=\sum_{r<s}X^r U_r(X^s)$ shows that each nonzero $U_r$ is a signed multiple of $P$ by monic division. Thus $U$ has weight at least $`\|W\|_1`$. The word $W(X^s)$ attains it. All the exhibited marks therefore have exactly the fixed value $`q=q_*`$, at a positive proportion of every sufficiently large dyad. [Irreducible substitutions via the norm and the fixed-factor sieve](counting-common-refinements-of-binary-sums-at-prime-roots.md#realizing-a-positive-fraction-of-the-indices-at-genuine-scalar-roots)

The strata $q=1,2$ are empty for large $p$. The lifted unit is reciprocal by (2) and Smyth's bound. Three or four distinct signed powers of a reciprocal nontorsion unit cannot sum to zero. Their inverses would also sum to zero. In the three-term case the first two elementary symmetric functions vanish, forcing the cubes of the signed powers to coincide. In the four-term case the first and third vanish, pairing opposite signed powers. Either contradicts nontorsion. Also, the first $d$ powers are linearly independent over the rationals, so $(q+1)^d\le |q S_a(x)|$ for every retained mark. In the residual case this gives $a>56\log 4/\log T$. [Short reciprocal signed relations](exponentially-many-common-targets-in-every-largest-fiber.md)

There is also an explicit positive range in which the $q=3$ stratum is empty. For $1<T\le1+31/840000$, a mark in this stratum would give a five-term signed multiple of a nontorsion unit of measure $<T$, contradicting the uniform factor bound for five signed terms. At $T\le 1+0.31/(70\cdot12!)$, a mark in the next stratum requires a reciprocal or antireciprocal six-term word built from a signed trinomial and its reversal. These exclusions apply at every sufficiently large prime. [Five-term bound](../../research/lehmer-mahler-measure/a-uniform-gap-for-factors-of-signed-five-term-polynomials.md) · [Six-term bound and exceptional form](../../research/lehmer-mahler-measure/a-factor-gap-for-six-signed-terms-outside-reciprocal-trinomial-pairs.md)

## Why nineteen positions matter

At $T=6/5$ the degree-18 unit from $S$ has measure strictly below $T$, and its positive powers all have degree 18 because there is exactly one expanding conjugate. Its eligible reductions at sufficiently large split primes pass the $q$-fold sumset test. Indeed $S$ supplies a fixed upper bound on $q$, and the fixed-alphabet embedding estimate applies. The polynomial $S$ itself gives a 19-position collision at stride one. At every stride $j\le a$ all 18-position readings are injective, by the same resultant estimate with degree at most 17. Thus shortening the screen to 18 positions would retain a known low-degree source even in characteristic zero.

The strict threshold permits shorter tests in two ranges. For $\lambda<T\le M(S)$ only the signed degree-ten templates can occur, so 11 positions suffice. For $1<T\le\lambda$ the calibrated sumset inequality itself excludes stable degrees through 55. Here $\lambda=M(L)$. The degree-ten case shows sharpness of 11 in the middle range by the same argument with degrees at most nine. [Source polynomials and exact threshold comparisons](the-rational-degree-series-at-bounded-stable-degree.md#the-exact-series-at-stable-degree-55-and-threshold-65)

For a fixed-width illustration, $p=S(5)=3173624671771$ is prime. At $x=5$ the widths 18 and 19 give respectively $262144$ and $524272$ distinct binary sums. The missing 16 values from full support at width 19 correspond to the four positions where the signed relation has coefficient zero. The natural width $a$ for this example is five. The following code checks the two fixed-width counts.

```python
p = 3173624671771
values = {0}
digit = 1
for width in range(1, 20):
    values |= {(v + digit) % p for v in values}
    digit = 5 * digit % p
    if width in (18, 19):
        assert len(values) == {18: 262144, 19: 524272}[width]
```
