# Opposite roots of one random polynomial and a consecutive ratio

Draw $2n$ independent integer coefficients, each zero with probability $1/2$ and each of $1,-1$ with probability $1/4$. Write the resulting polynomial in its even and odd parts,

~~~math
            P(T)=F(T^2)+T G(T^2),\qquad \deg F,\deg G\lt n .
~~~

Let $u_n$ be the probability that $F,G$ are both nonzero polynomials and **$`P`$ has two roots $z,-z$ with $|z|>1$**. The root condition is equivalent to $F,G$ having a common root $\beta=z^2$ outside the closed unit disk.

**The remaining inequality.** Prove that for some $c>0$,

~~~math
                       u_n\le e^{-cn}
                     \quad\text{for infinitely many }n .             \tag{1}
~~~

There is no choice of signs, evaluation point, or prime before drawing the polynomial. Each coefficient is the difference of two independent fair bits.

## A limit from finite rational numbers

Use $a_n$ for the same probability with the additional condition that some such $\beta$ has degree at most $\lfloor n^{1/3}\rfloor$ over the rationals. Set $a_0=1$ and put

~~~math
       B_m=2^{-m}\sum_{j=0}^m\binom mj a_j .
~~~

The coefficients are rational. One can take the polynomial gcd of $F$ and $G$, remove powers of $T$ and look for a noncyclotomic irreducible factor of the indicated degree. After removing a possible monomial, a nonzero part has unit leading and constant coefficients up to sign. Hence each nonzero root is a unit, and Kronecker's theorem gives the stated test.

**Theorem.** The limit of $B_{m+1}/B_m$ exists. Each of the following is equivalent to uniform exponential growth of the ordinary binary sums in prime cycles.

1. Inequality (1).
2. Inequality (1) with $a_n$ in place of $u_n$.
3. For some $\epsilon>0$ and infinitely many $m$,

~~~math
                    B_{m+1}\le (1-\epsilon) B_m .                    \tag{2}
~~~

A drop at one finite index does not imply (2). The needed fixed saving remains open.

For any complex $\beta$ of modulus greater than one put

~~~math
        C_j(\beta)=\Pr(F_j(\beta)=0),\qquad
        \rho=\sup_{|\beta|>1,\ j\ge1} C_j(\beta)^{1/j},
~~~

where $F_j$ has $j$ coefficients of the stated law, and the zero polynomial is included in $C_j$. Then

~~~math
 \boxed{\displaystyle
         \lim_{n\to\infty}a_n^{1/n}=\rho^2,\qquad
         \lim_{m\to\infty}\frac{B_{m+1}}{B_m}
                              =\frac{1+\rho^2}{2}.}                 \tag{3}
~~~

In fact $a_n\le u_n\le n\rho^n$. When uniform growth fails, **both** $a_n^{1/n}$ and $u_n^{1/n}$ tend to one over the full sequence of integers.

## The two polynomial parts

Condition on a nonzero $F$. It supplies at most $n$ possible values of $\beta$. The other part is independent and vanishes at any one of them with probability at most $\rho^n$. This proves the upper bound for $u_n$.

For the marked event the degree restriction gives a second upper bound. Every root of any nonzero part has modulus at most two by the geometric sum bound on its lower coefficients. This holds for all conjugates. Consequently in degree $d$ the monic minimal polynomial has integer coefficients bounded by $3^d$, by expansion over its roots. There are at most

~~~math
             \sum_{1\le d\le n^{1/3}} d(2\cdot3^d+1)^d=e^{o(n)}
~~~

possible marked roots. For each one, independence bounds the probability of simultaneous vanishing by $\rho^{2n}$. This proves the upper bound for the first limit in (3).

Conversely $C_{i+j}(\beta)\ge C_i(\beta) C_j(\beta)$ by vanishing on two separate blocks. Thus $C_n(\beta)^{1/n}$ tends to $\rho_\beta=\sup_{j\ge1} C_j(\beta)^{1/j}$, by writing $n$ as complete blocks of length $j$ and a remainder. We have $\rho>1/2$, since a root of $T^2-T-1$ outside the disk admits a nonzero vanishing word of length three as well as the zero word. For any fixed $\beta$ with $\rho_\beta>1/2$, a nonzero vanishing word exists, so the algebraic degree is finite and eventually qualifies. We get

~~~math
                 a_n\ge (C_n(\beta)-2^{-n})^2 .
~~~

Taking the lower limit of $n$-th roots, then the supremum over these fixed roots, proves the first limit. Any integer cutoff tending to infinity and $o(\sqrt n)$ works by the same proof.

## Why the strict inequality is the growth question

Use uniform growth in the following sense. At an $N$-bit prime $p$ and any $x$ of order at least $N$, the first $N$ powers have at least $\exp(cN)$ distinct ordinary subset sums, for one $c>0$ and all large $N$.

Assume this growth and fix any $\beta$ with $\rho_\beta>1/2$. It is a nontorsion algebraic unit, as above. There are arbitrarily large eligible reductions. Indeed use the [prime ideal theorem](https://www.mit.edu/~asah/papers/1907.02914.pdf#page=3) in the fixed field $\mathbb Q(\beta)$. Between $X$ and $2X$ there are asymptotically $X/\ln X$ prime ideals by norm. Those of residue degree at least two contribute $O_\beta(\sqrt X)$, and the rational primes dividing a norm of $\beta^i-1$ for $1\le i\le\lceil\log_2(2X)\rceil$ contribute at most $O_\beta((\ln X)^2)$ ideals, by bounding the log product of those nonzero integer norms. Any remaining degree-one prime ideal supplies the desired reduction.

Let $Y_j$ be the number of distinct binary sums on the first $j$ powers of $\beta$. Reduction cannot increase this count, so $Y_N\ge e^{cN}$ at unbounded lengths $N$. Splitting into blocks gives $Y_N\le Y_j^{\lfloor N/j\rfloor}2^j$, hence $Y_j\ge e^{cj}$ at **every** length with the original constant $c$.

Keep the lexicographically first binary word of each sum. If this family realizes every binary pattern on a set $I$, the powers on $I$ have distinct subset sums. Otherwise an occurrence of the lexicographically later of two patterns with the same sum could be replaced by the earlier one. By the [binary shattering inequality](../2026-12-19/one-step-loss-of-the-signed-walk-and-uniform-binary-growth.md#from-the-independent-set-to-the-full-support), if the largest such set has size $r$, then

~~~math
                    e^{cj}\le Y_j\le\sum_{i\le r}\binom ji
                                          \le (ej/r)^r .
~~~

Thus $r\ge\eta j$ for some $\eta>0$ depending only on $c$. Given the second binary word and the first word off $I$, at most one choice of the remaining bits gives equality of the two sums. This gives $C_j(\beta)\le2^{-\eta j}$, proving $\rho<1$.

Conversely if growth fails, the [small-support lift](../2026-12-19/a-common-lift-from-a-single-sparse-binary-count.md#statement) gives nontorsion units with $H=\ln M(\beta)$ tending to zero. Choose a conjugate outside the disk. For each fixed unit of degree $d$, the [embedding count](../2026-12-19/sparse-poisson-digits-carry-the-full-entropy.md#the-entropy-budget) and Cauchy–Schwarz give

~~~math
          C_j(\beta)\ge 1/Y_j\ge e^{-jH}(6j)^{-d}.
~~~

For the factor $6j$, at each real embedding and at each real or imaginary coordinate of one embedding per conjugate pair the absolute value is bounded by $R=j\max(1,|\sigma\beta|)^j$. Partition $[-R,R]$ into at most $6R$ intervals of length at most $1/2$. If two values share all cells, their difference has absolute value less than one at every embedding, hence vanishes by integrality of the norm. Multiplying the interval counts proves the bound.

Take $j$ to infinity first to see $\rho_\beta\ge e^{-H}$. Then take the units along the sequence to obtain $\rho=1$. These arguments prove the two exponential criteria.

## Recovering an adjacent ratio

The Abelian step is the transform of the power series $A(z)=\sum_{j\ge0}a_j z^j$,

~~~math
                \sum_{m\ge0} B_m z^m
                      =\frac{2}{2-z} A\left(\frac z{2-z}\right).
~~~

The Tauberian step uses the full root limit, since a radius of convergence alone need not control successive coefficients. Give $J$ the probability law proportional to $\binom mj a_j$ on $[0,m]$. Binomial cancellation gives

~~~math
                \frac{B_{m-1}}{B_m}=2(1-\mathbb E J/m).             \tag{4}
~~~

Write $t=\rho^2$. The probability of any fixed positive deviation of $J/m$ from $t/(1+t)$ is exponentially small. Indeed for any $0<\delta<t$, $a_j$ lies between $(t-\delta)^j$ and $(t+\delta)^j$ for all sufficiently large $j$. The finitely many earlier terms contribute at most a polynomial in $m$. The normalizing sum is at least $(1+t-\delta)^m$ less such a polynomial. At fixed distance from $t/(1+t)$, the upper comparison is $(1+t+\delta)^m$ times an exponentially small binomial tail, plus a polynomial. Choose $\delta$ small enough that the binomial parameter $(t+\delta)/(1+t+\delta)$ stays within half the tolerance and the exponential tail absorbs the ratio of these two bases. This proves the concentration claim. Now (4) gives the second limit of (3).

Equivalently the remaining assertion is that the weighted average of $j/m$ with the explicit weights $\binom mj a_j$ stays a fixed distance below $1/2$ along some unbounded sequence. All coefficients through $m$ are finite counts. This does not supply a finite upper cutoff on $m$.

## Related random polynomial estimates

[Kozma and Zeitouni](https://arxiv.org/abs/1109.2316) study common roots for random Bernoulli polynomials. [Kogler, Theorems 1.1 and 1.2](https://arxiv.org/pdf/2609.26771#page=2) gives an almost exponential bound for failure of a prescribed factorization in a binary coefficient model with fixed endpoints. An upper bound with exponent of order $n/(\ln n)^4$ would still have $n$-th root tending to one. The law here uses differences of two binary words, and the strict rate in (1) remains to be proved.

There is also a [version with an exact number of nonzero coefficients](opposite-roots-at-an-exact-number-of-random-positions.md), in which the exponents themselves are random.
