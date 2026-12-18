# Simultaneous recovery of all binary collision multiplicities at slow multipliers

Let $p$ be an odd prime, $n=\lceil\log_2p\rceil$ and $x\in\mathbb F_p^\times$ have order at least $n$. For independent fair binary digits write
~~~math
        a_n(x)=-\frac1n\ln\max_y\Pr\left(\sum_{i=0}^{n-1}B_i x^i=y\right).
~~~
In particular, at most $\exp(gn)$ distinct sums implies $a_n(x)\le g$.

**Theorem.** Let $g>0$ be sufficiently small, take integers $N\ge n$ and $B\ge1$ for the width and digit bound, and put $u=\ln(B/g)$. Assume $gu\le1$. Outside a set of at most
~~~math
                   \exp\!\left(CN\sqrt{g\ln(B/g)}\right)               \tag{1}
~~~
primes of bit length $n$, the following holds simultaneously for **every** eligible $x$ with $a_n(x)\le g$. There is a minimal polynomial $P$ of a nontorsion algebraic unit, with $P(x)=0\bmod p$ and $\ln M(P)\ll g$, such that
~~~math
       \boxed{\displaystyle
         \mathop{\mathrm{ord}}_{T=x}\overline Z
                     =\mathop{\mathrm{ord}}_{P} Z}                       \tag{2}
~~~
for **every** nonzero $Z\in\mathbb Z[T]$ of degree below $N$ and coefficient absolute values at most $B$. The left side is multiplicity modulo $p$. The right side is the exponent of $P$ in the integer factorization. Moreover $P'(x)\ne0\bmod p$, and no other irreducible factor of any such $Z$ vanishes at $x$. The constants are absolute and $n$ is sufficiently large. When (1) exceeds the number of primes the assertion about exceptions is vacuous.

In particular, at $N=n$, $B=1$ and any $g=o(1)$, at most $\exp(o(n))$ primes need to be discarded. This works however slowly $g$ tends to zero. It also allows any prescribed fixed number of original widths or any fixed bounded integer alphabet. There is no restriction such as $\deg P\ln n=o(n)$. At a small **fixed** $g$ we can cover length $\lfloor c n/\sqrt{g\ln(1/g)}\rfloor$ for binary words, with at most $2^{n/2}$ exceptional primes, choosing $c$ sufficiently small.

Thus the partitions of all binary words by their first $b$ Hasse derivatives at $x$ agree with those by the remainders modulo $P^b$ **at every depth $b$**, including the ordinary partition at $b=1$. The first $b$ derivatives mean the coefficients of $U(x+v)\bmod v^b$. This sharpens the [short-width recovery of multiplicities](../../research/lehmer-mahler-measure/reading-mahler-measure-from-repeated-binary-collisions.md#the-marked-multiplicity-of-every-relation) and complements the [all-prime result for norm-bounded individual relations](exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md).

After dividing a word by a high power of $P$, the remaining coefficients may be large. We count only the possible values of this quotient modulo $P$, uniformly in the exponent removed.

## The number of possible next readings

For a monic integer polynomial $Q$ with $Q(0)\ne0$ let $T_Q(v)$ denote the Euclidean volume of its first $v$ shifts in coefficient space, with $T_Q(0)=1$. Suppose a monic divisor $P$ of $Q$ has positive degree and
~~~math
                      D+\ln T_Q(2N)\le C_0 gN,\qquad D=\deg Q.         \tag{3}
~~~
Here $C_0$ may be any fixed positive constant, and the constants in the bounds may depend on it. For $b\ge0$ set
~~~math
   \mathcal R_b=\left\{(Z/P^b)\bmod P:
          Z\in\mathbb Z[T],\ \deg Z\lt N,\ \|Z\|_\infty\le B,\ P^b\mid Z\right\},
~~~
including the zero class. We claim
~~~math
        \boxed{\displaystyle
      \ln|\mathcal R_b|\ll N\min\left\{\sqrt{gu},\ (b+u)g\right\}
                         \quad(b\ge0).}                               \tag{4}
~~~
Only the first bound is needed for (1). Here $P$ may be reducible. Differences within any one fiber of reduction modulo $P^b$ on the digit box have coefficients bounded by $2B$, so (4) with $2B$ also bounds the number of ways it can split at the next reading when $g\ln(2B/g)\le1$.

### Projection at one extra power

At width $w$ let $\Lambda_b(w)$ be the lattice of integer multiples of $P^b$ in degrees below $w$. It is saturated by monicity. In this lattice minimize
~~~math
       (w-h(M))u+\ln\det M
~~~
over sublattices $M$, denoting the minimum by $C_b(w)$. Here $h$ is rank, $\det$ is covolume in the span and $\det 0=1$. Use a greatest-rank minimizer.

Choose a width $N\le w\le2N$ at which either the minimizer is zero or it consists of the first $h$ shifts of a primitive integer polynomial $F$ with $P^b\mid F$. To justify this, if the minimizer is nonzero at $N$, the two zero paddings embed it into the next minimizer. This follows from the sum and intersection determinant bound and the tie rule. Dividing by $T$ on rows with zero constant coordinate preserves divisibility since $P(0)\ne0$. The same holds for removing a last zero. Thus each nonzero minimizing span uses both endpoints and the codimension is nonincreasing. It starts below $N$ and so is equal at two consecutive widths by $2N$. At that step the [consecutive shift lemma](a-positive-power-of-the-width-per-degree-in-ordinary-binary-growth.md#a-span-generated-by-consecutive-shifts) gives the stated structure at the smaller width. Saturation gives the full integer shift basis by Gauss's lemma. This includes codimension zero with $F=1$. See also the [two-padding argument](exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans).

Inside the chosen minimizer $M$ take the sublattice $R$ of the first $h-D$ shifts of $FQ$ if $h>D$, and take $R=0$ otherwise. It is saturated by primitivity and contained in $\Lambda_{b+1}(w)$. Write
~~~math
              E=(w-h(R))u+\ln\det R-C_b(w)\ge0 .
~~~
For the orthogonal projection $\Gamma$ of $\Lambda_b(w)$ off the span of $R$, every sublattice $J$ satisfies
~~~math
                        \ln\det J\ge u h(J)-E .                        \tag{5}
~~~
Indeed its full preimage in $\Lambda_b(w)$ has rank $h(R)+h(J)$ and determinant $\det R\det J$, so the comparison follows by minimality. Projection has kernel precisely $R$ on the lattice. Two possible words in (4), padded with zeros, giving the same projection therefore have the same quotient modulo $P$. We need only bound the number of points of $\Gamma$ in the ball of radius $B\sqrt N$.

### A determinant estimate independent of the power removed

If $h\le D$ then $E\le Du$. Otherwise put $v=h-D$. For an integer $m\ge2$, Hölder's inequality gives
~~~math
     T_{FQ}(v)\le T_F(v)^{1-2/m} T_{F^2}(v)^{1/m} T_{Q^m}(v)^{1/m}.
~~~
Indeed by expanding a determinant and integrating the monomials, $T_A(v)^2$ is the integral of $\prod_{i=1}^v |A(z_i)|^2$ over the unit circles against the common probability density $|\prod_{i<j}(z_i-z_j)|^2/v!$ relative to Haar measure. The three functions with the indicated exponents give exactly the integrand for $FQ$.

By the [finite Toeplitz power inequality (4)](a-positive-power-of-the-width-per-degree-in-ordinary-binary-growth.md#a-finite-toeplitz-inequality-for-a-power-of-one-polynomial),
~~~math
             \ln T_{A^m}(v)\le m^2(\ln T_A(v)+\deg A/2).
~~~
The volumes increase weakly with the number of shifts since the leading coefficient is a nonzero integer. Using $C_b(w)\le wu$ and $\deg F=w-h$, we obtain
~~~math
       E\le Du+\ln T_{FQ}(v)-\ln T_F(h)
             \ll guN+\frac{C_b(w)}{m}+mgN.                             \tag{6}
~~~
Here $u\ge1$, so $C_b(w)$ controls both $\ln T_F(v)$ and $\deg F$. Taking $m=\lceil\sqrt{u/g}\rceil$ yields $E\ll N\sqrt{gu}$.

Also $C_b(w)\ll Ng(b^2+bu)$ by testing the shifts of $Q^b$ and using the same power inequality. For $b=0$ use the whole integer lattice, and for $bD\ge w$ use $C_b(w)\le wu\le bDu$. Hence $m=\lceil b+u\rceil+1$ in (6) gives $E\ll Ng(b+u)$.

### Counting points in the projection

Write $`\rho_s(L)=\sum_{v\in L}\exp(-\pi\|v\|^2/s^2)`$. From (5) and [Letwin, Reis and Rothvoss, Corollary 4.4, equation (4.6)](https://arxiv.org/pdf/2610.29238#page=19) we get
~~~math
         \rho_s(e^{-u}\Gamma)\le e^E
                          (1-\exp(-1/(2\mathrm e s^2)))^{-2N}.         \tag{7}
~~~
Start with $L=e^{-u}\Gamma$. If there is a sublattice of determinant below one, remove a primitive sublattice $A$ minimizing $\ell=(\det A)^{1/h(A)}$, and continue in the orthogonal quotient. The minimum exists by discreteness in the exterior powers. The Gaussian sum is bounded by the product of the sums for the pieces, since on each fiber any translate has mass at most the centered mass by Poisson summation. For a removed piece $A$, every sublattice of $A/\ell$ has determinant at least one. Poisson summation gives
~~~math
               \rho_s(A)\le\ell^{-h(A)}\rho_s(A/\ell)
~~~
by monotonicity on the dual. The product of the removed determinants is the determinant of their successive preimage in $L$, hence at least $e^{-E}$ by (5). The normalized pieces and the final quotient all satisfy the weak stability hypothesis of the cited result. Their dimensions sum to at most $2N$, proving (7).

Take $s^{-2}=4\mathrm e\ln(1/g)$. The image of our ball after scaling has radius $g\sqrt N$. Each point in it contributes at least $\exp(-\pi g^2N/s^2)$ to (7), so
~~~math
                    \ln|\mathcal R_b|\le E+O(Ng^2\ln(1/g)).
~~~
Together with (6) this proves (4).

## Finding the auxiliary multiple from the ordinary words

Assume $a_n(x)\le g$. The [exact lattice comparison (1)–(4)](exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md) supplies a nontorsion unit $\alpha$ with monic minimal polynomial $P$ reducing to zero at $x$. At width $n$, in the kernel of evaluation at $\alpha$, the minimum of
~~~math
           (n-h(M))\ln\sqrt2+\ln\det M
~~~
is at most $48ng$. This kernel consists of the multiples of $P$.

At every width $w$ from $n$ to $2n$ the corresponding minimum is at most $96ng$. Indeed use disjoint juxtaposition of minimizers at $n$ and at $w-n$. The minimum increases weakly with width by restricting to rows having last coordinate zero, since a rank-one loss has quotient length at least one by integrality. In particular for small $g$ the minimizer has rank at least $n/2$ throughout. At equal consecutive codimensions as above it consists of the shifts of a primitive $Q$ divisible by $P$, with $Q(0)\ne0$, $\deg Q\ll ng$ and $\ln T_Q(\lfloor n/2\rfloor)\ll ng$. Each shift contributes at least $\ln M(Q)$ to log volume by Jensen and Parseval. Hence $\ln M(Q)\ll g$, forcing the end coefficients to have modulus one. Choose the leading sign positive. Subadditivity of $\ln T_Q$ by splitting consecutive shifts into blocks gives $\ln T_Q(2N)\ll Ng$. This proves (3) at every $N\ge n$, with the **same** $Q$.

We need a common list of possible $P$ before choosing the prime. It suffices to use all monic noncyclotomic irreducibles with
~~~math
                 \deg P\le C_1 ng,\qquad \ln M(P)\le C_1 g
~~~
that have such an auxiliary multiple. Their number is at most $\exp(O(ng))$ by the [bounded-measure count (1)](../2026-12-11/counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md). Use $M(P)\le2$ and enlarge the constant for bounded degrees. In the nonempty case $ng\gg1$.

## Excluding primes simultaneously

For each $P$ on this list, each integer $0\le b<N$ and each nonzero class in $\mathcal R_b$, choose **one** representative word $Z=P^b A$ producing that class. Include the nonzero integers
~~~math
                  \mathrm{disc}(P),\qquad \mathrm{Res}(P,A)
~~~
in a list of integers whose prime divisors will be discarded. Only the class of $A$ modulo $P$ matters for the resultant. Thus one representative suffices even across all words in its class.

Write $s=\deg P$. For any such word $M(A)\le M(Z)\le B\sqrt N$. Bounding the sum of the absolute coefficients of $A$ by $2^N M(A)$ using its roots gives
~~~math
            \ln|\mathrm{Res}(P,A)|
                 \le s(N\ln2+\ln B+\tfrac12\ln N)+N\ln M(P).
~~~
The log absolute discriminant is at most $s\ln s+2s\ln M(P)$ by the Vandermonde bound. Consequently each integer excludes at most polynomially many primes in $N$, since $u\le1/g\ll n$ in the nonempty case. Multiplying this polynomial, the number of choices of $P$, the $N$ multiplicities and the bound (4) gives (1). Indeed $N\sqrt{gu}\gg\sqrt N$ since $ng\gg1$.

For a remaining prime and a multiplier supplied by the theorem, write any nonzero word as $Z=P^b A$ with $P\nmid A$. The root $x$ of $P$ is simple modulo $p$ and $A(x)\ne0\bmod p$ by the two exclusions. This proves (2), including when $b=0$. A binary collision always exists at width $n$, so $P$ is uniquely determined by any such collision at the pair.

## Growth at several derivatives at the same prime

An estimate in the other direction needs no exclusions. For $t\ge1$, let $Y_{N,t}(x)$ be the number of distinct vectors of the first $t$ Hasse derivatives of binary words of width $N$ at $x$ modulo $p$. For every eligible multiplier with $a_n(x)\le g$,
~~~math
              \ln Y_{N,t}(x)\ll N\min\{1,t^2g\}.                       \tag{8}
~~~
Indeed every multiple of $Q^t$ vanishes to order at least $t$ at $x$ modulo $p$. If $tD<N$, take the $N-tD$ shifts of $Q^t$. The [projected cube upper bound (1)](the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#counting-the-projected-cube) gives
~~~math
        \ln Y_{N,t}(x)\le tD\ln2+2\ln T_{Q^t}(N-tD)\ll Nt^2g
~~~
by (3) and the power inequality. If $tD\ge N$, then $t^2 g\gg1$ and the trivial upper bound suffices. The same argument applies to binary endpoints modulo $p^t$ at **every** integer lift of $x$, since $Q$ vanishes modulo $p$ there.

Thus along any sequence with $a_n(x)\to0$, even a growing number $t=o(a_n(x)^{-1/2})$ of simultaneous readings has subexponential support at that same multiplier. Conversely a uniform lower bound $\ln Y_{n,t}(x)\ge c n$ at one fixed $t$ would give $a_n(x)\gg c/t^2$. The estimates leave open whether such a fixed depth suffices.

## Consequence for the first derivative crossing

There are absolute $c,\kappa>0$ such that outside at most $2^n\exp(-\kappa n)$ primes in the dyad, **all** nontorsion unit polynomials $P$ that are monic irreducible with
~~~math
                  s=\deg P\le c n/\ln n,\qquad H=\ln M(P)\le\ln\sqrt2
~~~
have property (2) for $B=1$, $N=n$, at all their nonzero roots modulo $p$. There is no condition on the order here. In particular every choice of a binary collision and every choice of its irreducible factor vanishing at such a multiplier give the same $P$.

To prove this, fix a sufficiently small constant $\gamma>0$. First take $H\le\gamma$, $c\le\gamma$. The [Vandermonde estimate](one-short-orbit-and-the-exact-exponential-threshold.md#thresholds-and-the-converse) gives
~~~math
           \ln T_P(2n)\le (s/2)\ln(2n+s)+(2n+s-1)H\ll\gamma n .
~~~
Hence the proof using (3)–(7) applies directly with $Q=P$ and $g=\gamma$, starting with this list of polynomials independently of the multiplier. Its size is at most $\exp(O(\gamma n))$ by the same bounded-measure count. Choose $\gamma$ small enough that the number of excluded primes is at most $2^{n/2}$. If $H>\gamma$, choose $c\le\gamma/10$ and apply the [ternary count and its extended condition (4)](forced-factors-for-all-collisions-using-the-ternary-alphabet.md#excluding-primes-and-allowing-more-degrees). This proves the assertion.

Use $H_d$ for the smallest positive log measure among nontorsion units of degree at most $d$, and $G_d=(\exp(2H_d)-1)^{-1}$. In the [first crossing problem](the-first-derivative-to-reach-one-for-an-arbitrary-binary-collision.md) take **any** $d\to\infty$ with $d=o(n/\ln n)$. The inequalities
~~~math
 \begin{aligned}
           c_j&\ge 2^{-n}\exp(-O(d\ln n)-2jH_d),
           \\ U_k&\ge 2^{-n}\exp(-O(d\ln n))G_d^k,
           \\ b_n&\le \frac{n\ln2+O(d\ln n)}{\ln G_d}+1
 \end{aligned}                                                         \tag{9}
~~~
hold throughout $0\le j\le 2n\lceil(\ln n)^3\rceil$, $1\le k\le 2n$, uniformly over **both arbitrary choices**. Indeed a polynomial attaining $H_d$ has roots of order above $2n^2$ at a proportion at least $\exp(-O(d\ln(2d)))$ of the primes by the [moving prime count](the-size-of-the-abel-endpoint-ratio-at-growing-degree.md#one-polynomial-for-the-moving-lower-bound). The simultaneous exceptions cost a vanishing fraction of these primes. Apply the same Vandermonde bound at $j$ shifts and sum as in the [derivative lower bound (7)](the-first-derivative-to-reach-one-for-an-arbitrary-binary-collision.md#lower-bound-for-the-derivatives). In particular the degree $d=\lfloor n/(\ln n\ln\ln n)\rfloor$ is available without selecting a factor by a determinant threshold. The linear **lower** bound on $b_n$ is still open.
