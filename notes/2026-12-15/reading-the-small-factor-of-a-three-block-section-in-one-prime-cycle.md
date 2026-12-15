# Reading the small factor of a three-block section in one prime cycle

Let $P$ be a monic reciprocal irreducible polynomial of degree $2d\ge4$ with $0<H=\log M(P)\le1/32$. Take its canonical three-block section $S_N$, with $N\ge\lceil2500d^2\log(2d)\rceil$. Thus $P(X)=X^dQ(X+X^{-1})$ and
~~~math
 S_N(X)=X^{2N}-X^N C_N(X+X^{-1})+1,
 \qquad C_N=D_N\bmod Q,\qquad D_N(z+z^{-1})=z^N+z^{-N}.
~~~
The annulus theorem gives $P$ with multiplicity one. Every noncyclotomic irreducible factor of $S_N/P$ has logarithmic measure greater than $1/24$. All roots of $S_N$ have modulus below $2$. [Uniform complementary-factor and house bounds](isolating-the-common-factor-of-three-block-sections-at-a-polynomial-spacing.md#a-uniform-gap-for-every-noncyclotomic-complementary-factor)

Here is a criterion involving only binary sums in the additive group of a prime field. Write $Y_m(x)$ for the number of distinct sums of subsets of the first $m$ powers of $x$, starting with $1$. For an integer $m\ge8192d\lceil\log_2(2d)\rceil$, take the primes $2^{m-1}<p<2^m$ and their scalars $x$ of multiplicative order greater than $8N^2$. Except for fewer than $8N2^{m/20}$ pairs $(p,x)$ in the **entire** dyad,
~~~math
              P(x)=0
               \quad\Longleftrightarrow\quad
              S_N(x)=0\quad\text{and}\quad Y_m(x)^{20}\le 2^m.             \tag{1}
~~~
Every eligible reduction of $P$ passes. All exceptions in (1) are extra passing roots. The same threshold and the same exponent $1/20$ work in every degree and signature covered by the hypothesis.

## Two distinct rates at the same width

At a complex root of $P$, count each real embedding once and one embedding from each complex pair twice in the dimension. Every binary endpoint has absolute value at most $m\max(1,|\alpha_i|)^{m-1}$ at embedding $i$. Partition a real coordinate, or each Cartesian coordinate of a complex embedding, into intervals of length $1/2$. Two endpoints in the same cells at every embedding have difference of absolute norm below one, so coincide. Counting cells gives
~~~math
                    Y_m(\alpha)\le(6m)^{2d} e^{mH}.
~~~
With $l=\lceil\log_2(2d)\rceil$ we have $\log(6\cdot8192 d l)<8l$. The function $\log(6m)/m$ decreases thereafter. Thus the normalized log support is at most $1/32+1/512<(\log2)/20$. Reduction can only identify more endpoints.

For an integral unit of positive logarithmic measure $v$, the characteristic-zero binary atom bound gives at least $\exp(m I(v))$ endpoints at **every** width $m$. Here $z=\sqrt{1-e^{-2v}}$ and $`I(v)=z\,\mathop{\mathrm{arctanh}}z-v`$. Expanding the entropy formula gives $I(v)\ge z^2/2\ge v/(1+2v)$, where the last inequality is $e^{2v}\ge1+2v$. In particular each nontorsion complementary factor $V$ has at least $\exp(m/26)$ different native endpoints. This exceeds $\lceil2\cdot2^{m/20}\rceil$ at the stated widths. [Native atom estimate and binary support](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

## How many reductions can lose that separation

Put $T=2^{m/20}$ and $K=\lceil2T\rceil$. For a complementary noncyclotomic factor $V$ of degree $f$, fix $K$ ordinary words taking different native values. Each difference $W$ of two such words has
~~~math
       1\le|\mathop{\mathrm{Res}}(V,W)|\le m^f M(V)^{m-1}
                         \le \exp\big(f(\log m+m\log2)\big).
~~~
All $V$ are monic unit polynomials. At a prime each distinct root of $V$ at which the two words agree consumes at least one factor $p$ in this integer: the nullity modulo $p$ of multiplication by $W$ on $\mathbb Z[X]/(V)$ is the degree of the modular gcd. Consequently each pair of words agrees at at most $2f$ prime–scalar pairs in the dyad, since $\log m\le(m-2)\log2$ for $m\ge4$. [Resultant multiplicities from the modular gcd](three-position-sets-that-test-cyclic-subset-sum-growth-at-all-large-primes.md#the-third-set-removes-the-remaining-primes)

If $Y_m(x)\le T$ at a reduction of $V$, Cauchy–Schwarz on the multiplicities of the chosen $K$ words gives at least $(K^2/T-K)/2\ge K/2$ colliding unordered pairs. The number of such reductions is therefore at most $2f(K-1)$. Summing over distinct noncyclotomic complementary factors, whose degrees sum to at most $2N$, gives at most $4N(K-1)<8NT$ pairs. Every cyclotomic section factor has degree at most $2N$, so its order $j$ satisfies $j\le 2\varphi(j)^2\le8N^2$. Its reductions have order dividing $j$. This proves (1).

## Recovering the integer polynomial from the counts

For fixed $P,N$ and all sufficiently large dyads there exists a single prime where this test recovers all of $P$. If $m\ge8N^2+2d+3$, for every $1\le j\le8N^2$ the nonzero resultant of $P$ with $X^j-1$ has log magnitude at most $2d\log2+jH<(m-1)\log2$. Thus every reduction of $P$ automatically meets the order test. Completely split primes of the splitting field of $S_N$ have positive density in these dyads, giving $\gg_{S_N}2^m/m$ choices. For large $m$ the bound in (1) removes a smaller number; discard also the finitely many primes dividing the discriminant of the squarefree part. [Chebotarev in the binary prime windows](selecting-one-prime-multiplier-from-a-short-ordinary-subset-count.md#upper-comparison-on-every-interval-of-primes)

There is a terminating procedure given the section and the promised degree $2d$. Enumerate sufficiently large primes, testing that its monic squarefree part splits into distinct linear factors. Keep those roots with order greater than $8N^2$ and $Y_m(x)^{20}\le2^m$, using each prime's own bit width $m$. Stop as soon as exactly $2d$ roots pass. Every root of $P$ is among them; at that stopping time the product of the $2d$ linear factors is exactly $P$ modulo $p$. Taking centered integer coefficients recovers $P$, since $|[X^j]P|\le\binom{2d}{j}e^{1/32}<p/2$. The search uses rational polynomial arithmetic and finite-field counts and requires no choice between competing subsets of the passing roots. It can be expensive. Excluding the slow growth of the marked factor itself at arbitrarily large degrees is still open.
