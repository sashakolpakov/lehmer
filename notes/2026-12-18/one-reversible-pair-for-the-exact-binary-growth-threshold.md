# One reversible pair for the exact binary growth threshold

Let $p$ be a prime, $n=\lceil\log_2 p\rceil$, and put
~~~math
           J=\left\lfloor\frac{\sqrt{\log_2 n}}4\right\rfloor .
~~~
If $J<2$ there is no test. Otherwise set the single displacement
~~~math
           m=1+2^{\lceil\log_2(2J)\rceil}
                          \prod_{a=1}^{2J}(2^a-1).
~~~
The value of $m$ is fixed before choosing the multiplier or the two blocks. For $2\le j\le J$ take two polynomials $A,C$ of degree below $j$ with signed integer coefficients, and put $`D=\max(\|A\|_1,\|C\|_1)`$, using the sum of absolute coefficient values. A **pair** at $x\in\mathbb F_p^\times$ means
~~~math
 \begin{aligned}
         A(x)&=x^m C(x)\ne0,& A(x^{-1})&=x^{-m}C(x^{-1})\ne0,
         \\ C_0&\equiv C_{j-1}\equiv1\pmod2,& A_{j-1}&\equiv0\pmod2 .
 \end{aligned}                                                         \tag{1}
~~~
Thus one equality must hold in both directions. Only three parities are prescribed. Subscripts denote coefficients, including zero coefficients.

**Exact test.** Fix any real $1<\theta\le2^{1/3}$. The following statements are equivalent.

1. Every nontorsion algebraic unit has Mahler measure at least $\theta$.
2. At **every** prime, for every $x$ of order at least $n$, each pair in (1) satisfies
~~~math
                             D^j>\theta^{m-j}.                           \tag{2}
~~~
3. Inequality (2) holds for all sufficiently large primes in a density-one set, just for $`\sqrt p<\mathop{\mathrm{ord}}_p(x)\le(p-1)/2`$.

A single violation at one tested prime would therefore certify a unit of measure **strictly below** the proposed threshold. The equality case in statement 1 is included. In particular we can take $\theta$ to be the largest real root of
~~~math
       T^{10}+T^9-T^7-T^6-T^5-T^4-T^3+T+1 ,
~~~
the [degree-ten benchmark](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#a-coefficient-below-the-lehmer-branch-certifies-a-smaller-measure). For $\theta=2^{1/K}$, $K\ge3$ an integer, the inequality is simply $D^{Kj}>2^{m-j}$. Establishing it for any one such $K$ would prove uniform exponential growth of the ordinary binary subset sums, by the [inverse estimate (4)](counting-slow-ordinary-multipliers-with-a-power-saving-at-every-prime.md#transferring-the-largest-probability). No such $K$ is proved here.

The [constant-term test](constant-terms-of-two-short-blocks-separated-by-a-power.md) used $j$ rows to retain the exact threshold. Its single-pair version lost a factor of up to two in the inferred degree. Our choice of $m$ removes this loss.

## One power works in every small binary matrix group

Every invertible matrix $W$ over $\mathbb F_2$ of size at most $2J$ satisfies
~~~math
                              W^m=W .                                   \tag{3}
~~~
Indeed every eigenvalue has degree at most $2J$ and hence order dividing one of $2^a-1$ in the product. Raising to that product leaves a unipotent matrix. In characteristic two the remaining power of two kills its nilpotent part, since it is at least $2J$.

The displacement is short compared with the ambient bit length. For $J\ge2$,
~~~math
       2J\lt m,\qquad \log_2 m\le1+\lceil\log_2(2J)\rceil+J(2J+1)
                     \le4J^2,\qquad m\le n^{1/4}.                       \tag{4}
~~~
The large starting size of the primes is only for the elementary uniform estimates in this choice of parameters.

## A single pair detects a smaller unit

Suppose a pair violates (2). Write $`F^*(T)=T^{j-1}F(T^{-1})`$ for a block of width $j$. Then
~~~math
             G=AA^*-CC^*,\qquad G(x)=0,\qquad G(0)\equiv1\pmod2 .
~~~
The vanishing follows by multiplying the forward and reverse equalities. The parity follows from the three prescribed bits. In particular $G$ is nonzero. Also $\log_2D\le (m-j)/(3j)\le m/6$, so $`\log_2\|G\|_1\le1+m/3<m`$. Its content is prime to $p$ by (4). Some primitive irreducible factor $P$ with positive leading coefficient has $P(x)=0$ modulo $p$, degree $d\le2j-2$ and $`\log_2 M(P)\le\log_2\|G\|_1<m`$.

Take a root $\alpha$ of $P$. The forward equality lifts to
~~~math
                       A(\alpha)=\alpha^m C(\alpha)\ne0 .
~~~
Indeed $F=A-T^m C$ has degree below $2m$ and $`\log_2\|F\|_1<m`$. A nonzero resultant with $P$ would be divisible by $p$ but would satisfy
~~~math
       \log_2|\mathop{\mathrm{Res}}(P,F)|<3m^2\le3\sqrt n\lt n-1<\log_2p .
~~~
Thus $P\mid F$, and a zero on either side would reduce to a zero at $x$ by Gauss's lemma.

The [height inequality (4), including nonmonic factors](constant-terms-of-two-short-blocks-separated-by-a-power.md#two-independent-constant-terms-force-a-small-unit) gives
~~~math
             (m-j+1)\ln M(P)\le d\ln D\le(d/j)(m-j)\ln\theta .           \tag{5}
~~~
In particular $M(P)<\theta^2<2$, so $P$ is monic with constant coefficient $\pm1$. It is not cyclotomic since an index $s$ would be at least $n$ and $\varphi(s)\ge\sqrt{s/2}>2J$.

Now apply (3) to multiplication by $T$ on $\mathbb F_2[T]/(\overline P)$. It is invertible even if $\overline P$ has multiple roots. From $P\mid F$ we obtain
~~~math
                     \overline P\ \mid\ \overline A-T\overline C .
~~~
The polynomial on the right has degree exactly $j$ because $C_{j-1}$ is odd. Thus $d\le j$. Substitution in (5) gives $M(P)<\theta$, proving the first implication. Statement 2 implies statement 3 at once.

## Every smaller unit gives a pair

Conversely suppose $1<M(\alpha)<\theta$ for an algebraic unit. By [Smyth's nonreciprocal bound](https://doi.org/10.1112/blms/3.2.169), its monic minimal polynomial $P$ is reciprocal since $2^{1/3}$ is below the plastic number. Its degree $d$ is at least three, since nontorsion reciprocal quadratics have measure at least $(3+\sqrt5)/2$. Write $H=\ln M(\alpha)$.

Use $j=d$ at every sufficiently large bit length $n$, so $J\ge d$. By [short vectors in the graph of multiplication, (5)](constant-terms-of-two-short-blocks-separated-by-a-power.md#why-a-fixed-small-unit-realizes-every-row), there are integral blocks satisfying
~~~math
       A(\alpha)=\alpha^m C(\alpha),\quad
       D\le C_\alpha e^{mH/d},\quad
       C(T)\equiv 1+T^{d-1}+P_{d-1}T^{d-2}\pmod2 .
~~~
The constant $C_\alpha$ is independent of $m$. By (3), $\overline A$ is the remainder of $T\overline C$ modulo $\overline P$. Its coefficient at $d-1$ vanishes, and both end coefficients of $C$ are odd. Since $m\to\infty$ with $n$,
~~~math
               d\ln D\le mH+O_\alpha(1)<(m-d)\ln\theta .
~~~
The two values at $\alpha$ are nonzero by the power basis and the parity of $C$. Reciprocity gives the reversed equality at $\alpha^{-1}$ as well. Nonzero values stay nonzero at every reduction in the dyad for large $n$, since their absolute norms have logarithms at most $d\ln D+(d-1)H=O_\alpha(m)=o(\ln p)$.

In each sufficiently large prime dyad a positive proportion of primes admit a reduction in the order interval of statement 3. Use the [fixed-field order count](../2026-12-14/one-order-interval-for-near-maximal-exponential-sums.md#putting-roots-in-the-order-interval) adjoining a square root, with relative degree at most two and $2H<1$. Here $n,J,m$ and the two blocks can all be fixed before choosing a prime in the dyad. A density-one set of primes omits only a vanishing proportion of each dyad by the prime number theorem. This contradicts statement 3.

## The value of the minimum in every dyad

For each bit length $n$ minimize $D^{j/(m-j)}$ over all pairs in (1) and all primes and multipliers of statement 3 at that bit length, using the order interval and no prime deletion. Cap the minimum at $2^{1/3}$, also using this value for an empty family. This calculation is finite since larger $D$ can be discarded. Denote the result by $z_n$.

The proof gives the ordinary limit
~~~math
                    \lim_{n\to\infty} z_n
                        = \inf_{\alpha}\ M(\alpha)
~~~
over nontorsion algebraic units. Indeed the infimum is below $2^{1/3}$ by the degree-ten example. A value of $z_n$ strictly below the infimum would violate (2) at some threshold between them. Conversely every threshold strictly above the infimum up to the cap admits a fixed smaller unit, whose pairs have score below that threshold in every sufficiently late dyad. This reasoning survives deletion of a density-zero set of primes or enlargement to all eligible orders. It gives no fixed upper bound on the bit lengths needed to detect a decrease.
