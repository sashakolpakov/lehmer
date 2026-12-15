# The exponential rate of a large gcd of random digit words

The following experiment uses independent uniform integers and has no input polynomial, field or multiplier. All logarithms are natural except $\log_2$. Take $n\ge8$, $m=\lfloor\log_2 n\rfloor$, $B=2^{3\lceil\log_2(2n)\rceil}$ and $R=2^{n^2}$. Draw two independent uniform integers from $[0,2^m)$. Subtract their binary digits position by position and read the differences in radix $R$, obtaining $A(R)$. Independently draw two integers uniformly from $[0,B^n)$, subtract their radix-$`B`$ digits position by position, and read the resulting $n$ differences in radix $R$, obtaining $W(R)$. Use leading zeros to give all four words their stated widths. If $A(R)=0$, reject. Otherwise put

~~~math
 T_m(R)=R^m\prod_{j=1}^{2m^2}(R^j-1)^m,\qquad
 V=\frac{|A(R)|}{\gcd(|A(R)|,T_m(R))}.
~~~

Accept when $\gcd(V,|W(R)|)^2>R$, and denote the probability by $G_n$. Thus $G_n$ is an exact rational fraction of a finite set of bit strings; its denominator divides $4^mB^{2n}$. It has the rate

~~~math
       \lim_{n\to\infty}-\frac{\ln G_n}{n}
        = H_*:=\inf_\alpha\ln M(\alpha)
~~~

over all nontorsion algebraic units. In particular the power series $\sum_{n\ge8}G_n z^n$ has radius exactly $`\exp(H_*)`$. Convergence at just one real $z>1$ would establish the uniform unweighted ordinary subset-sum bound in prime cycles. An exponential upper bound for $G_n$ remains open. The result also holds with the *long* input words binary, using $B=2$ in the draw; in that version the exact exponent is the infimum of the binary collision entropy rates, and positivity of that exponent is equivalent to the same gap. [Subset-sum transfer and the binary atom bound](../2026-12-14/the-sharp-logarithmic-weight-for-ordinary-subset-sums-in-a-prime-cycle.md)

## What the two integer gcds detect

Write $A,W$ for the polynomials whose digits are the respective differences. For all sufficiently large $n$, acceptance is equivalent to $A\ne0$ and the existence of a common irreducible factor other than $X$ or a cyclotomic polynomial. If $W=0$, every factor of $A$ divides it. Common roots of unrestricted random polynomials have been studied by Kozma and Zeitouni. The statistic here removes all roots of unity, samples a much shorter first word, and measures an exponential rate. [Kozma and Zeitouni, *On common roots of random Bernoulli polynomials*](https://arxiv.org/abs/1109.2316)

Normalize the sign of $A$ to make it monic. Write $A=CH$, where $C$ contains all monomial and cyclotomic factors with multiplicity. Then $C\mid T_m$ in $\mathbb Z[X]$. Indeed a cyclotomic factor of order $j$ has degree $\varphi(j)\ge\sqrt{j/2}$, and every multiplicity is below $m$. All roots of $A$ have absolute value at most two, and $M(H)\le M(A)\le\sqrt m$ by Jensen and the coefficient square norm. The integer $V$ equals $|H(R)|$ divided by $\gcd(|H(R)|,|(T_m/C)(R)|)$. This divisor is at most $|\mathop{\rm Res}(H,T_m)|$. The latter is nonzero, the monomial contribution is one, and

~~~math
 \ln|\mathop{\rm Res}(H,T_m)|\le
       m\sum_{j\le 2m^2}\left(m\ln2+\frac j2\ln m\right)
       =O(m^5\ln(2m)).
~~~

We have used the fact that the gcd of two integer polynomial values divides their nonzero resultant, by the integral Bézout identity for the resultant. If $P\mid H,W$ is monic irreducible, $|P(R)|\ge R-2$ for $R>3$. The final gcd is at least $|P(R)|/|\mathop{\rm Res}(H,T_m)|>\sqrt R$ for large $n$. If $H$ and $W$ are coprime and $W\ne0$, the gcd divides their resultant, whose absolute value is at most $M(H)^n(nB)^m<\sqrt R$ for large $n$. If $H=1$ the gcd is one, including at $W=0$. This proves exact detection at both digit caps.

## A finite-width estimate with a uniform error

Let $\mu_m$ be the least $\ln M(P)>0$ among the irreducible factors of all nonzero signed polynomials of width $m$, ignoring monomials. This finite list is nonempty for $m\ge3$. For the growing cap $B=2^{3\lceil\log_2(2n)\rceil}$ one has, for every sufficiently large $n$,

~~~math
  4^{-m}(8nB)^{-m} e^{-n\mu_m}
       \ \le\ G_n\ \le\ m e^{-n\mu_m}.                               \tag{1}
~~~

In particular $-\ln G_n/n$ recovers the finite minimum to within $O((\ln n)^2/n)$, uniformly through every change of the minimizing factor.

For the upper bound, fix one such $P$ of degree $d<m$ and write $M=M(P)$ and $`S=\|P\|_1\le 2^dM\le2^m\sqrt m`$. The integer kernel of evaluation modulo $P$ on words of width $n$ has basis the first $n-d$ coefficient shifts of $P$, by monic division. The volume of its fundamental cell in their real span is at least $M^{n-d}$. To see this directly, orthogonalize the coefficient shifts in increasing order. Each residual is the coefficient vector of $P$ times a monic polynomial. Its coefficient Euclidean norm is at least its Mahler measure by Jensen, and hence at least $M$. Multiply the residual norms. [Gram determinant estimate](../2026-12-14/what-is-finite-in-the-determinant-gap.md)

In a fiber of the evaluation map place a centered fundamental cell at each integer digit word in $[0,B-1]^n$. The cells have disjoint interiors in this affine space and their union lies in a cube of side at most $B+S$, since the total absolute contribution of the shift columns to a given coefficient is at most $S$. A $k$-dimensional affine section of a cube of side $L$ has volume at most $\binom nk^{1/2}L^k$. Indeed an orthonormal matrix for the linear part has the sum of its squared maximal minors equal to one. Project to coordinates where the absolute minor is largest and bound the projected volume by $L^k$. It follows that the largest point probability of a uniform radix-$`B`$ word modulo $P$ is at most

~~~math
       M^{-n}\binom nd^{1/2} (M/B)^d(1+S/B)^{n-d}
       \ \le\ M^{-n}.
~~~

For the last inequality use $\binom nd^{1/2}\le n^{d/2}$, $d\ge1$, $B\ge(2n)^3$, and $S\le n\sqrt m$. The probability that two independent words coincide modulo $P$ is bounded by their largest point probability. Conditional on any nonzero first word, there are fewer than $m$ factors to try. This proves the upper side of (1).

For the lower side, fix a signed host of a minimizing factor $P$. It occurs as the first difference with probability at least $4^{-m}$. The number of distinct radix-$`B`$ word values at a root of $P$ is at most $(8nB)^d M^n$. In the real and complex embeddings of its power-basis order each word coordinate has modulus at most $nB\max(1,|\alpha_i|)^{n-1}$. A centered fundamental cell on the first $d$ powers has coordinate radii at most half this value. Count translates inside the resulting real intervals and complex disks, using covolume $2^{-r_2}\sqrt{|\mathop{\rm disc}P|}\ge2^{-r_2}$ for the $r_2$ complex pairs. The stated factor $8$ bounds the resulting constants in each real dimension. Cauchy–Schwarz gives collision probability at least the reciprocal of the number of values. This proves (1).

Every fixed nontorsion unit with $M<2$ eventually occurs on the finite list: the same upper count for binary digits is less than $2^n$ at large $n$, forcing a nonzero signed relation. The golden ratio supplies one such unit. Thus $\mu_m$ decreases to $`H_*`$ and (1) gives the claimed limit.

## A binary-only version and the unconditional tail bound

For uniform binary words let $q_j(P)$ be the collision probability at a root of $P$, and write $h_2(P)=\inf_j(-\ln q_j(P))/j$. Independent collisions concatenate, so this is the limit in $j$. Conditional on the short word, a union bound gives $G_n^{\rm bin}\le m\exp(-n\inf_P h_2(P))$. Conversely every fixed $P$ with $h_2(P)<\ln2$ has a signed host. For all large $m$ a padded copy has probability at least $4^{-m}$, giving $G_n^{\rm bin}\ge4^{-m} q_n(P)$. Such factors exist by the golden-ratio example and the embedding box bound. This proves the exact binary exponent. The binary point probability bound gives $h_2(P)\ge I(\ln M(P))$, where $I$ is increasing, positive for positive arguments and $I(t)/t\to1$ as $t\downarrow0$. The same box bound gives $h_2(P)\le\ln M(P)$. This proves equivalence of positivity and also bounds the binary probability above by $m\exp(-nI(\mu_m))$. [Point probability bound and its rate function](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

For both experiments let $F(t)=(\ln t/\ln\ln t)^3$ at large $t$. With $\mathcal D=\liminf_{\deg\alpha\to\infty}F(\deg\alpha)\ln M(\alpha)$ one has

~~~math
       \liminf_{n\to\infty}F(\ln n)\frac{-\ln G_n}{n}=\mathcal D
                          \quad\text{in }[9/4,\infty].
~~~

Indeed $F(m)\mu_m$ has lower limit at least $\mathcal D$: along any bounded subsequence the realizing degrees tend to infinity by finiteness in bounded degree, and $F$ is eventually increasing. If $\mathcal D$ is finite, choose degrees $d$ realizing it. Their measures tend to one. The binary box bound at $N=\lceil10d\ln(2d)\rceil$ gives fewer than $2^N$ values for large $d$, so each source has a signed host of width $N$. Now $F(N)/F(d)\to1$ and every integer $m$ occurs as $\lfloor\log_2 n\rfloor$. For binary digits the lower bound on $G_n$ in (1) still applies with $B=2$, and $I(t)/t\to1$ gives the other side at a finite lower limit. In both cases $F(\ln n)/F(m)\to1$. In particular both probabilities are at most $`\exp(-(9/4-o(1))\,n/F(\ln n))`$, which implies convergence of every derivative of the respective probability series at one. Obtaining a radius greater than one is the remaining issue. [Louboutin's lower coefficient as stated by Smyth, section 2.1](https://www.maths.ed.ac.uk/~chris/papers/Smyth240707.pdf#page=5)

## The test can use only prime divisors of large multiplicative order

One can change the radix so that every prime $q$ dividing $V$ has $\mathop{\rm ord}_q(R)>L$, for any prescribed $L\ge 2m^2$. For $L$ polynomial in $n$, constructing the radix and evaluating the test take polynomially many bit operations per sampled tuple. The acceptance decisions agree exactly with the first experiment for all sufficiently large $n$.

For a nonzero short word, remove its monomial and normalize the sign to get $A_0$. In the constant case reject. Let $C_0$ be its integral companion matrix. For $1\le j\le L$ let $D_j$ be the absolute value of the first nonzero coefficient in ascending order in $\det(ZI-(C_0^j-I))$. It is the absolute product of all $\alpha^j-1\ne0$ over the roots of $A_0$, counted with multiplicity; the empty product is one. In particular $D_j\le 2^m m^{j/2}$. Take

~~~math
             R=\left(2\prod_{j=1}^{L}D_j\right)^{2n^2}.
~~~

If a prime $q$ divides $H(R)$ it cannot divide $R$ since $|H(0)|=1$. Should $R^j=1\bmod q$ at any $j\le L$, the common modular root gives $q\mid\mathop{\rm Res}(H,X^j-1)$. That nonzero integer divides $D_j$, so $q\mid R$, a contradiction. It follows also that $H(R)$ is coprime to $T_m(R)$, giving $V=|H(R)|$ exactly. The same resultant bound with $W$ now proves the gcd test directly. For a radix fixed before either draw one may multiply the bases $2\prod D_j$ over all nonzero short words before raising to $2n^2$. There are only $3^m$ signed words, polynomial in $n$. The bit bounds follow from the bound on $D_j$, from repeated squaring for the companion powers (their entry bit sizes are polynomial in $m,j$), and from integer characteristic polynomials. No prime factorization is required. [Small example and exact integer checks](verify_random_digit_gcd.py)
