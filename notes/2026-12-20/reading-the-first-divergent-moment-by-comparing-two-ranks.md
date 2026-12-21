# Reading the first divergent moment by comparing two ranks

At a prime, form one integer matrix from the short relations between powers. Compare its rank over the rationals with its rank modulo the prime. The least nullity among inputs where the ranks agree recovers the first divergent moment of the generating series, with an integer answer at **every sufficiently large bit length**.

## The matrix and the result

Fix an integer $L\ge68$. For every odd prime $p$ of bit length $n$ put $m=Ln$, and use every $x\in\mathbb F_p^\times$ of order at least $m$. Form the matrix $U=U_m(p,x)$ with $2m-1$ columns as follows.

* List all integer vectors $a\in[-6,6]^m$ with $\sum_{i<m}a_i x^i=0$ modulo $p$.
* For each such vector insert all $m$ rows obtained by putting $j$ zeroes before it and $m-1-j$ zeroes after it, $0\le j<m$.

Write $k_0$ and $k_p$ for the nullities over $\mathbb Q$ and $\mathbb F_p$, respectively. Thus $k_p\ge k_0$ and $k_p\ge1$ by the column of powers. Define

~~~math
    r_L(n)=\min_{p,x:\,k_0=k_p} k_0,\qquad
    d_L=\min_{\beta:\, M(\beta)<2^{1/L}}[\mathbb Q(\beta):\mathbb Q],
~~~

using nontorsion algebraic units $\beta$ and giving both empty minima the value infinity.

**Theorem.** For every $n$, $r_L(n)\ge d_L$. For every sufficiently large $n$,

~~~math
                       \boxed{r_L(n)=d_L.}                            \tag{1}
~~~

There is a more precise assertion. For each fixed positive integer $K$, at every sufficiently large bit length the inputs with $k_0=k_p\le K$ are exactly the roots of the monic irreducible nontorsion unit polynomials of degree at most $K$ and measure below $2^{1/L}$. At each such root the common nullity equals the degree. For each fixed $k$, the mean number of inputs per prime with $k_0=k_p=k$ therefore tends to the number of these polynomials of degree exactly $k$.

By the [integer exponent theorem](an-integer-decay-exponent-for-repeated-subset-sums-before-coverage.md#when-the-series-of-finite-maxima-is-a-polynomial) the first divergent moment of the finite maxima has order $d_L-1$ when finite. If there is no such moment, the ranks differ at **every** input. In particular the open assertion has the following form entirely in finite linear algebra.

~~~math
 \boxed{\begin{gathered}
       \text{Does one integer } L\ge68 \text{ ensure that}
       \\ \mathop{\mathrm{rank}}_{\mathbb F_p} U
              <\mathop{\mathrm{rank}}_{\mathbb Q} U
        \quad\text{at every eligible } p,x\ ?
 \end{gathered}}
~~~

It suffices to prove that the minimum common nullity tends to infinity on an unbounded sequence of bit lengths.

## The short rows contain the minimizing lattice

Put $\lambda=1/10$. At each width $j$ take the integer kernel $\Lambda_j$ of reading at $x$ modulo $p$. Take a greatest-rank minimizing sublattice $N_j$ in

~~~math
 B(j)=\min_{N\subseteq\Lambda_j}
               \big(\ln\det N+(j-\mathop{\mathrm{rank}}N)\lambda\big).
~~~

Determinants are covolumes in the real spans. Every rank-$`s`$ orthogonal quotient of $N_j$ has determinant at most $e^{s\lambda}$, by comparing with the kernel. Thus the dual of $N_j$ in its span $V$ has every normalized sublattice determinant at least $e^{-\lambda}$. These are the [minimizing span inequalities](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans).

We claim that $N_j$ is generated over the integers by its elements of coefficient height at most six. The claim is immediate for rank zero. For nonzero rank the [cube covering argument](five-copies-and-one-residue-in-every-prime-cycle.md#the-covering-estimate) needs a central section because the sup norm uses the original coordinates. Use [Letwin, Reis and Rothvoss, Corollary 4.2](https://hexagonmath.org/pdf/2612.01564v1#page=12) with differentiated space $V$. On $[-\pi/2,\pi/2]^j$ take the probability density proportional to the product of the squared cosines and extend by zero. Its mean is zero. Its directional Fisher information is $`4\|v\|^2`$ since the coordinate scores have mean zero and second moment four.

For smoothness convolve with a symmetric smooth probability density supported in $[-\epsilon,\epsilon]^j$. This preserves the mean and cannot increase the directional bound. Indeed for density $f$ and smoothing kernel $h$, Cauchy–Schwarz bounds the Fisher integrand of $`f*h`$ by the convolution of the Fisher integrand of $f$ with $h$, with value zero at density zero. The corollary gives representatives of $V/N_j$ in the central section of the enlarged cube dilated by $2e^\lambda$. Choose $\epsilon$ so small that

~~~math
                 (\pi+2\epsilon)e^{1/10}<7/2 .
~~~

The intersecting chain argument inside $V$ now generates $N_j$ by integer vectors of sup norm strictly below seven. This proves the claim.

## From equal ranks to a polynomial at the prime

If $B(m)=\ln p$, then $N_m=\Lambda_m$ by the tie rule. The short vectors then span $\mathbb Q^m$, so their padded rows span $\mathbb Q^{2m-1}$ and the ranks differ. Hence equality requires $B(m)<b=\ln p$.

Use the [last equal pair argument](gaussian-expansion-from-one-binary-set-in-every-prime-cycle.md#a-determinant-criterion-at-all-ranks) starting from this strict inequality. Its hypotheses hold since $\lambda>2b/m$. At some $w$ with $m-w\le D<m/2$, $N_w$ is generated by the $w-D$ fitting shifts of a monic integral polynomial $F$ of degree $D$ with unit constant coefficient. In particular

~~~math
              F(x)=0\bmod p,\qquad H=\ln M(F)\lt b/m.                    \tag{2}
~~~

No cyclotomic factor of $F$ vanishes at $x$, by the cycle estimate in that argument. By the generation claim, after zero padding the coefficient vector of $F$ is an integer combination of the original short relations at width $m$.

Here is the elementary reason for the extra columns. View the original rows as polynomials of degree at most $a=m-1$. They include a polynomial $f$ monic of degree $a$. Indeed a binary collision exists already on the first $n$ sites since $2^n>p$. Change sign and shift it up to the last position. Let $G$ be the monic gcd of the original rows over $\mathbb Q$, integral since $f$ is monic. Then $G\mid F$. Write $k=\deg G$.

The padded rational row span consists of **all** multiples of $G$ of degree at most $2a$. In fact the rows include $f$ times all monomials through degree $a$. Modulo $f$ their images span the ideal generated by the original rows since the available monomial multipliers include a basis modulo $f$. That ideal is generated by $G$ modulo $f$. Lifting back proves the assertion. In particular $k_0=k$. Over $\mathbb F_p$ the same reasoning gives the degree of the modular gcd, which is divisible by both $\bar G$ and $T-x$. Since $G$ is monic, equality of the ranks forces $G(x)=0$.

An irreducible factor $P$ of $G$ vanishing at $x$ is therefore a nontorsion unit polynomial by (2) and the cycle estimate. Necessarily

~~~math
       d_L\le\deg P\le k_0,\qquad \ln M(P)\le H\lt b/m<(\ln2)/L .        \tag{3}
~~~

This proves the lower bound at every bit length. Comparing with the modular rank is what ensures that a common factor can be chosen to vanish at the original multiplier.

## Exact recovery at every reduction of a fixed unit

Fix an irreducible nontorsion unit polynomial $P$ with degree $d$ and $h=\ln M(P)<(\ln2)/L$. At every sufficiently large prime with $P(x)=0$, the order condition holds and every short relation at width $m$ is divisible by $P$ by the [fixed norm test (4)](five-copies-and-one-residue-in-every-prime-cycle.md#why-one-failure-propagates). Consequently $N_m$ has rank less than $m$ by the generation claim. Thus $B(m)<b$, and the polynomial $F$ at width $w$ above has $P\mid F$. We show that $F=P$ for all sufficiently large $n$.

Let $N_w(R)$ consist of the integer multiples of a monic polynomial $R$ fitting at width $w$. The shifts give an integer basis. By optimality against $N_w(P)$,

~~~math
        (w-D)h +D\lambda
          \le\ln\det N_w(F)+D\lambda
          \le\ln\det N_w(P)+d\lambda
          \le (w-1)h+\tfrac d2\ln w+d\lambda .                        \tag{4}
~~~

The first bound uses Gram–Schmidt and Jensen on the shifts of $F$. Each residual is $F$ times a monic polynomial and has coefficient norm at least $M(F)\ge M(P)$. For the last bound take the matrix of the first $w$ powers at the $d$ conjugates of a root of $P$. It is the Vandermonde matrix on the first $d$ powers times the matrix of remainders modulo $P$. The absolute Vandermonde determinant is at least one by the nonzero integer discriminant. The row volume of the remainder matrix is $\det N_w(P)$ by the [complementary volume identity (5)](../2026-12-19/lifting-masks-at-the-actual-log-support.md#estimates-from-the-minimum). Hadamard on the conjugate rows gives (4).

Since $\lambda>h$, (4) gives $D=O_P(\ln w)$. Suppose $F=PQ$ with $r=\deg Q=D-d>0$. Set $u=w-d$ and let $C$ be the matrix of multiplication by $P$ from coefficient space of length $u$ into length $w$. Its operator norm is at most $K_P=\sum_i|P_i|$ by the triangle inequality on shifts. Its full volume factor is $\det N_w(P)$. On the span of $N_u(Q)$ its volume factor is at least $\det N_w(P)/K_P^r$. Indeed complete an orthonormal basis of that span to a full orthonormal basis, and bound each of the $r$ additional Gram–Schmidt lengths by $K_P$. As $C N_u(Q)=N_w(F)$,

~~~math
     \frac{\det N_w(F)}{\det N_w(P)}
         \ge K_P^{-r}\det N_u(Q)
         \ge\left(\frac{\sqrt{\lfloor u/r\rfloor}}{K_P}\right)^r .    \tag{5}
~~~

For the second inequality, the remainder matrix modulo $Q$ contains $\lfloor u/r\rfloor$ disjoint square blocks of consecutive powers, each unimodular as $Q$ has unit constant term. Concavity of log determinant applied to the block Gram matrices gives the bound on row volume. This is the [disjoint block estimate (6)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#a-bound-for-the-slope-at-the-original-width).

Optimality in (4) bounds the same ratio above by $e^{-r\lambda}$. But $w>m/2$ and $r=O_P(\ln w)$, so (5) is greater than one eventually. This forces $F=P$.

The generation claim now places the coefficient vector of $P$ itself in the integer span of short rows at width $m$. Every such row is already divisible by $P$ over the integers. Hence both gcds have degree exactly $d$, even if reduction splits $P$. In fact the short relations generate **all** fitting multiples of $P$ at width $m$. Use the short generators of $N_w(P)$ in each translated window of length $w$ to obtain every fitting shift of $P$.

## The eventual counts

In (3) there are only finitely many candidates of degree at most $K$, since measure below two bounds the coefficient of position $i$ in degree $d$ by $2\binom di$. The preceding recovery works for all of them at once at sufficiently large primes. Different polynomials in the list have disjoint roots there by their nonzero resultants. Each fixed polynomial has mean $1+o(1)$ roots per prime at bit length $n$ by the [prime ideal argument](an-exact-finite-list-for-adding-positions-instead-of-repeating-the-set.md#equality-with-the-list). This proves the mean assertion. Taking $K=d_L$ when finite proves (1), since the least-degree polynomial has roots at some prime of every sufficiently large bit length. The infinite case follows already from (3).

The argument gives a one-sided conclusion from a single equality of ranks. A finite run of strict inequalities does not bound the first bit length at which equality might occur.
