# Deleting one short interval from a prime cycle

There is a version of the growth problem in which we know that the full cycle covers the group. Only a short interval is removed. We prove an upper bound on the loss by projection. **Any fixed proportional improvement** of this bound in the worst case, for one fixed sufficiently large block count, would imply a positive gap.

## A question on a finite abelian group

Take a large prime $r$ and put

~~~math
                 t=\lceil(\ln r)^2\rceil,\qquad m=r-t .
~~~

Fix an integer $L\ge68$. Use all finite abelian groups $G$ with an automorphism $T$ and $a\in G$ satisfying

~~~math
 \begin{gathered}
        T^r=1,\quad a_i=T^i a,\quad \sum_{i=0}^{r-1}a_i=0,\quad
                G=\langle a_0,\ldots,a_{r-1}\rangle,
             \\ \gcd(r,|G|)=1,\qquad \ln|G|\le m(\ln2)/L .
 \end{gathered}
~~~

The cycle length is prime. The additive group can have several cyclic factors. The trivial group is allowed. For $1\le j\le r$ let $A_j$ be the ordinary subset sums on the first $j$ positions and put $C_j=5A_j$, using sums of five copies. Thus the digits in $C_j$ are $0,1,\ldots,5$. The count is the same on every interval of $j$ positions. Define the finite maximum

~~~math
            E_L(r)=\max_{G,T,a}\frac1t\ln\frac{|G|}{|C_m|}.
~~~

**Theorem.** For every sufficiently large prime $r$ the following estimates hold.

~~~math
       \boxed{\displaystyle
              C_r=G,\qquad
              \ln\frac{|G|}{|C_m|}
                   \le\frac tr\ln|G|,\qquad
                  0\le E_L(r)\le\frac mr\frac{\ln2}{L}.}              \tag{1}
~~~

The two implications below concern the worst case.

* If every nontorsion algebraic unit has measure at least $2^{1/L}$, then $C_m=G$ at every input for all sufficiently large $r$.
* If nontorsion units have measures arbitrarily close to one, then for **every fixed** $L\ge68$,

~~~math
       \boxed{\displaystyle
        \lim_{R\to\infty}
          \max_{\substack{R\le r\le2R\\ r\ {\rm prime}}}
                    E_L(r)=\frac{\ln2}{L}.}                           \tag{2}
~~~

Thus the positive gap is equivalent to finding one fixed $L\ge68$, one $\epsilon>0$ and unbounded $R$ for which

~~~math
           |C_m|\ \ge\ |G|\exp\left(-(1-\epsilon)t(\ln2)/L\right)      \tag{3}
~~~

at every input in the prime interval $[R,2R]$. It also suffices to improve the factor $t/r$ in (1) to $(1-\epsilon)t/r$. The fraction of positions removed tends to zero.

## Covering the full cycle

The case $G=0$ is immediate. Write $b=\ln|G|$. For each $j$ let $\Lambda_j$ be the kernel of $\mathbb Z^j\to G$ on the first $j$ positions. A prefix that fails to grow upon adding the next generator is already $T$-invariant and hence generates $G$. Until that happens each new generator at least doubles the subgroup size. Thus the first $\lceil b/\ln2\rceil$ positions suffice.

At width $r$, $\Lambda_r$ has determinant $|G|$. Write $V$ for the subspace of coordinate sum zero and $\mathbf 1$ for the all-ones vector. The dual lattice has

~~~math
          \Lambda_r^*\cap\mathbb R\mathbf 1=\mathbb Z\mathbf 1,
       \qquad
             \det(\Lambda_r^*\cap V)=\sqrt r/|G| .                    \tag{4}
~~~

Indeed $\mathbf 1\in\Lambda_r$, and every dual vector has coordinates in $|G|^{-1}\mathbb Z$. A constant dual vector therefore has integral entries by coprimality. The orthogonal projection of the dual to the constant line has spacing $1/\sqrt r$, since coordinate sums are integers and the dual contains $\mathbb Z^r$. This proves (4).

Every rank-$`s`$ sublattice of the dual has determinant at least $e^{-bs/(r-1)}$. To see this, minimize $\ln\det N+s b/(r-1)$ over dual sublattices of variable rank $s$, choosing greatest rank at a tie. The minimizer is unique by the [projection comparison for minimizing lattices](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans). The comparison works at any real threshold, using only the quotient and projection determinant bounds. Hence its rational span is invariant under cyclic shift. The rational representation splits as the constant line and the irreducible summand $V$ since the prime cyclotomic polynomial is irreducible. Neither summand gives negative cost by (4), and the full lattice has cost $-b+rb/(r-1)>0$. The zero lattice has cost zero. This proves the bound.

The [cube covering theorem](five-copies-and-one-residue-in-every-prime-cycle.md#the-covering-estimate), from [Letwin, Reis and Rothvoss, Theorem 4.1](https://hexagonmath.org/pdf/2612.01564v1#page=12), gives covering radius in the sup norm at most

~~~math
                  \pi e^{b/(r-1)}\le \pi\,2^{1/L}<7/2 .
~~~

Apply this to an integer representative of any element of $G$ minus $(5/2)\mathbf 1$. Subtract the resulting lattice point from the original representative. The new entries are integers strictly between $-1$ and $6$. This proves $C_r=G$.

## Projecting off the interval

Take the lexicographically first word in digits zero through five for each element of $G$. On any prescribed set of sites the restriction is again the first word for its partial sum, since any improvement on those sites improves the full word. This is the [projection method of Balister and Bollobás](https://arxiv.org/abs/0711.1151). In particular the projection onto each of the $r$ cyclic intervals of length $m$ has at most $|C_m|$ images.

Choose a word uniformly in this list. Its entropy in nats is $b$. The entropy on each interval is at least the sum over its sites of the conditional entropy at the site given **all** earlier sites in the original order. This follows by the chain rule and decreasing conditional entropy upon adding conditioning variables. Sum over the intervals. Each site occurs $m$ times, giving

~~~math
                       r\ln |C_m|\ge m b .
~~~

This proves (1). The argument uses no independence of the digits.

## The shorter interval under a measure bound

Suppose $C_m\ne G$. For $m/2\le j\le m$, $\det\Lambda_j=|G|$ by the prefix argument. At each width choose a greatest-rank minimizing lattice $N_j$ in

~~~math
           B(j)=\min_{N\subseteq\Lambda_j}
              \big(\ln\det N+(j-\mathop{\mathrm{rank}}N)\lambda\big),
                         \qquad \lambda=1/10 .
~~~

If $B(m)=b$, comparison with the full kernel gives $`\tau(\Lambda_m^*)\ge e^{-\lambda}`$ by the orthogonal quotient bound. Here $\tau$ is the least normalized determinant of a positive-rank sublattice. The covering radius is then at most $\pi e^{1/10}<7/2$, contradicting $C_m\ne G$. Thus $B(m)<b$.

We spell out the change needed in the [last equal pair argument](gaussian-expansion-from-one-binary-set-in-every-prime-cycle.md#a-determinant-criterion-at-all-ranks) for a group of composite order. The costs are nondecreasing by intersecting with the zero last coordinate. If the rank drops, the discarded quotient has length at least one because the last coordinate is integral. Throughout the indicated range the codimensions are positive and at most $b/\lambda<m/2$. Both paddings preserve relations, so the minimizing spans are nested under both by the projection comparison. Their dimensions grow by at least one by considering highest degrees, and the codimensions are nonincreasing.

There must be an equal consecutive pair. At the last such pair $w,w+1$ of codimension $D$ we have $m-w\le D$ by subsequent strict decreases. The [equal span argument](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans) gives a primitive integral polynomial $F$ of degree $D$ with nonzero constant term such that the saturation $S$ of $N_w$ in $\mathbb Z^w$ is generated by the $w-D$ fitting shifts of $F$. For the endpoint argument, shifting a relation back through a zero first coordinate is allowed since $T$ is invertible.

We have $N_w=S\cap\Lambda_w$ by optimality. Since $w-D\ge m-2D\ge\lceil b/\ln2\rceil$ for large $m$, the image of $S$ in $G$ is exactly $F(T)G$. In particular

~~~math
    [S:N_w]=|F(T)G|,\qquad
       (m-2D)\ln M(F)+D\lambda\le\ln\det S+D\lambda
                       <\ln|G/F(T)G|\le b .                          \tag{5}
~~~

The first inequality uses Gram–Schmidt and Jensen on the shifts. The strict inequality uses $B(w)\le B(m)<b$ and the index identity. Thus $F(T)$ is not onto. Also $\ln M(F)<b/m$ because $\lambda>2b/m$, so after a sign change $F$ is monic with unit constant term.

Every cyclotomic factor of $F$ has conductor $s$ coprime to $r$, since otherwise its degree is at least $r-1>D$. Now $T-1$ is invertible. A fixed point is annihilated by $r$ because $1+T+\cdots+T^{r-1}$ kills the generating orbit. By coprimality that fixed point is zero. Since $T^s$ generates the same group of automorphisms as $T$, also $T^s-1$ is invertible, so every factor of it acts invertibly. Therefore $F$ has a nontorsion irreducible factor of log measure below $b/m\le(\ln2)/L$. This proves the first implication.

## A degree bound in terms of the deleted interval

The determinant bound on the full cycle also controls every sublattice after deletion. For any rank-$`s`$ sublattice $N$ of $\Lambda_r$,

~~~math
              \ln\det N\ge b-(r-s)b/(r-1).                            \tag{6}
~~~

Indeed saturate in $\Lambda_r$, which can only decrease the determinant. The orthogonal projection of $\Lambda_r$ off the span of $N$ has as dual the intersection of $`\Lambda_r^*`$ with the perpendicular space. Apply the full cycle bound to this intersection and multiply complementary covolumes.

Pad $N_w$ by zeroes and apply (6) with $s=w-D$. Since $\ln\det N_w+D\lambda<b$ and $r-w\le t+D$,

~~~math
                D\lambda < (t+2D)b/(r-1).
~~~

Using $b/(r-1)\le(\ln2)/L$ and $\lambda=1/10$ gives the finite implication

~~~math
    \boxed{\displaystyle C_m\ne G
       \ \Longrightarrow
          \ d_L\le D<\frac{t\ln 2}{L/10-2\ln 2}<\frac{9t}{L} .}          \tag{7}
~~~

Here $d_L$ is the least degree of any nontorsion unit of measure below $2^{1/L}$, with infinity allowed. The last inequality holds for $L\ge68$. The proof up to (7) works for any $1\le t<r$ with $m$ sufficiently large under the same size bound. In particular five copies still cover after any $t\le L/9$ consecutive deletions, unconditionally.

For the prescribed $t=\lceil(\ln r)^2\rceil$, the [degree-dependent bound with Louboutin's constant](https://arxiv.org/pdf/1211.3110#page=2) now gives $C_m=G$ unconditionally for every fixed $\delta>0$, all sufficiently large $r$ and

~~~math
       L\ge\left(\frac{32\ln2}{9}+\delta\right)
               \left(\frac{\ln\ln r}{\ln\ln\ln r}\right)^3 .
~~~

Indeed for degrees through $9t$ one uses
$\ln(9t)/\ln\ln(9t)=(2+o(1))\ln\ln r/\ln\ln\ln r$ in the bound, treating bounded degrees by finiteness. This still allows $L$ to grow.

## Sharpness if the gap vanishes

First note that failure of the positive gap would give nontorsion units with log measure arbitrarily close to **any** prescribed $u>0$ from below. For arbitrarily small $\eta>0$ choose a unit $\alpha$ of least degree with $0<h=\ln M(\alpha)<\eta$. Every positive power has the same degree. Otherwise the norm of $\alpha$ down to $\mathbb Q(\alpha^k)$ for a degree-dropping power would be a nontorsion unit of smaller degree and measure at most $M(\alpha)$. Indeed its $`k`$th power equals $(\alpha^k)^{[\mathbb Q(\alpha):\mathbb Q(\alpha^k)]}$, and bounding each product of conjugates by the product of the corresponding maxima proves the measure comparison. Therefore $\ln M(\alpha^k)=kh$, so the largest multiple strictly below $u$ suffices.

Fix such a unit $\beta$ with $H=\ln M(\beta)$ strictly below $u=(\ln2)/L$. Let $P$ be its minimal polynomial of degree $d$. At each large prime $r$ form

~~~math
      G=\mathbb Z[\beta]/\Phi_r(\beta)\mathbb Z[\beta],\qquad
      T:z\longmapsto\beta z,\qquad a=1 .
~~~

Here $\Phi_r(X)=1+X+\cdots+X^{r-1}$. The relations on the orbit hold by construction. Multiplication by $\Phi_r(\beta)$ on the power basis shows that

~~~math
                 |G|=\prod_{P(\gamma)=0}
                         \left|\frac{\gamma^r-1}{\gamma-1}\right| .
~~~

Also $r\nmid |G|$ for all sufficiently large primes $r$, since $\Phi_r(X)=(X-1)^{r-1}$ modulo $r$ and $P(1)$ is a fixed nonzero integer.

For all but at most $d$ primes $r$ in each sufficiently large interval $[R,2R]$,

~~~math
                         \ln |G|=rH+O_P(\ln r).                       \tag{8}
~~~

Indeed conjugates off the unit circle contribute $rH+O_P(1)$ together. For a conjugate $e^{2\pi i\theta}$ on the unit circle with $0<\theta<1$, at most one prime in the interval has $`\|r\theta\|_{\mathbb R/\mathbb Z}<r^{-2}`$. Otherwise two distinct fractions with prime denominators would differ by at most $2/R^3$, but their separation is at least $1/(4R^2)$. The fractions are reduced for large $R$ since the nearest numerators are strictly between zero and the denominators. This proves (8).

For the remaining primes, $G$ satisfies the size bound eventually because $H<u$ and $t=o(r)$. At every embedding the unreduced words for $C_m$ have modulus at most $5m\max(1,|\gamma|)^m$. Distinct algebraic integer readings differ by at least one in some embedding by the norm. Packing in the real coordinates and the complex planes therefore gives

~~~math
                          \ln|C_m|\le mH+O_P(\ln r) .
~~~

Combining with (8) gives $E_L(r)\ge H-O_P((\ln r)/t)$. The prime number theorem ensures a prime remains in each sufficiently large interval. Let $R$ tend to infinity first, then let $H$ approach $u$. This proves (2) by (1).

The proof works unchanged for any prescribed integer $t=t(r)$ with $\ln r=o(t)$ and $t=o(r)$. The missing estimate in (3) is uniform in the group, the orbit and the prime period. The proof supplies full coverage before deletion and the projection bound after deletion.

## The exact worst loss with eleven copies

A second application of the section covering bound gives an unconditional formula at **each** fixed $L$. For fixed integers $q\ge11$ replace $C_j$ by $qA_j$ in the definition of $E_L(r)$, calling the result $E_{L,q}(r)$. Put

~~~math
     h_*(L)=\sup\{\ln M(B): B\in\mathbb Z[X]\text{ monic},
                  \ |B(0)|=1,\ \ln M(B)<(\ln2)/L\}.
~~~

Products and repeated factors are allowed, so this takes the supremum of finite sums of log measures below the threshold. It includes zero. For the same $t$ as above,

~~~math
       \boxed{\displaystyle
         \lim_{R\to\infty}
           \max_{\substack{R\le r\le 2R\\ r\ {\rm prime}}}
                     E_{L,q}(r)=h_*(L).}                              \tag{9}
~~~

**Upper bound.** We can assume $C_m\ne G$. Use the polynomial and lattices in (5). Every class of $S/N_w$ has an integral representative of sup norm at most three. In fact the [central section covering proof](reading-the-first-divergent-moment-by-comparing-two-ranks.md#the-short-rows-contain-the-minimizing-lattice) applies to $N_w$ without any assumption of prime index. The orthogonal quotient bounds for $N_w$ follow from its minimizing property. Apply the radius strictly below $7/2$ in its span to the given integral representative in $S$ and subtract a lattice vector.

It follows that $F(T)G$ is contained in $3A_m-3A_m$. Put $G'=G/F(T)G$, with the induced orbit, and denote the image of $C_m$ there by $C'_m$. The latter quotient satisfies all the original assumptions, since $F(T)G$ is invariant under $T$. The preimage of $C'_m$ is $C_m+F(T)G$, contained in a translate of $11A_m$. Thus by (1),

~~~math
          \ln\frac{|G|}{|qA_m|}
              \le\ln\frac{|G'|}{|C'_m|}
              \le \frac tr\ln |G'| .                                 \tag{10}
~~~

The orbit generator gives an additive surjection
$\mathbb Z[X]/(F,\Phi_r)\to G'$ by evaluation on the generator. The source has order $`|\mathop{\mathrm{Res}}(F,\Phi_r)|`$ by multiplication by $\Phi_r$ modulo $F$. The resultant is nonzero since $D<r-1$. For every complex $z$ one has $|\Phi_r(z)|\le r\max(1,|z|)^{r-1}$, so

~~~math
         \ln |G'|\le (r-1)\ln M(F)+D\ln r .
~~~

Combining (5), (7) and (10) gives the pointwise estimate

~~~math
         \boxed{\displaystyle
           \frac1t\ln\frac{|G|}{|qA_m|}
                \le h_*(L)+\frac{9t\ln r}{Lr}.}                       \tag{11}
~~~

**Lower bound.** Take any fixed $B$ in the supremum with positive log measure $h$ and discard its cyclotomic factors. Use $\mathcal O=\mathbb Z[X]/(B)$, $\beta=X\bmod B$, and again $G=\mathcal O/\Phi_r(\beta)\mathcal O$ with $a=1$ and $T$ multiplication by $\beta$. The determinant calculation for (8) works with multiplicities, by triangularizing multiplication by $\beta$. Coprimality holds for primes outside the divisors of $B(1)$. Thus $\ln |G|=rh+O_B(\ln r)$ for all but a bounded number of primes per interval, and the size condition holds eventually.

For the count before taking the quotient use real and complex coordinates consisting of the values $W^{(i)}(\gamma)/i!$ for $0\le i<e_\gamma$ at each root of multiplicity $e_\gamma$, taking one root per complex pair. This gives an invertible real linear map on the real remainder space, since vanishing at all those derivative orders means divisibility by $B$. The image of the integer power basis generates a fixed full lattice. Each coordinate on words of length $m$ with digits through $q$ is bounded by $q m^{i+1}\max(1,|\gamma|)^m$ using the binomial formula. Packing translates of a fixed fundamental cell gives

~~~math
                         \ln |qA_m|\le mh+O_{B,q}(\ln r).
~~~

Consequently the lower limit in (9) is at least $h$. Take the supremum to prove (9), including the zero case by (11). The same formula holds whenever $\ln r=o(t)$ and $t\ln r=o(r)$.

In particular the exact worst loss equals zero if and only if $d_L=\infty$. This identifies the quantity that would have to vanish. The unconditional upper bound in (1) still permits equality in the limit when the positive gap fails.
