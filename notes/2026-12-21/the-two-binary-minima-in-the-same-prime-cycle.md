# The two binary minima in the same prime cycle

## A comparison at the original bit length

For a prime $p$ put $n=\lceil\log_2 p\rceil$ and use all multipliers $x$ of order at least $n$ in $\mathbb F_p^\times$. For the distribution $P_x$ of the sum of a uniform subset of the first $n$ powers, starting at exponent zero, put

~~~math
       a(x)=-\frac1n\ln\sum_y P_x(y)^2,\qquad
       s(x)=\frac1n\ln|\mathop{\mathrm{supp}}P_x|.
~~~

Write $t(x)$ for the least log covolume per rank of a nonzero sublattice of the integer relations on these powers modulo $p$. Write $a_p,s_p,t_p$ for the three separate minima **at this same prime**.

**Theorem.** Let $\tau_n,\eta_n>0$ be any sequences tending to zero. Outside a set of $o(2^n/n)$ primes of bit length $n$, at all primes with $t_p\le\tau_n$,

~~~math
          \boxed{\displaystyle s_p\sim a_p\sim t_p .}                \tag{1}
~~~

The errors tend to zero uniformly over these primes. Every multiplier with any one statistic within a factor $1+\eta_n$ of its respective minimum has all three statistics asymptotic to $t_p$. The condition $t_p\le\tau_n$ may instead be put on $a_p$ or $s_p$.

There is also a bound on repeated sums. Let $S$ be the ordinary set of subset sums at such a multiplier, and let $bS$ denote the sum of $b$ copies of $S$. For every fixed $C>0$,

~~~math
             \ln|bS|=(1+o(1))nt_p
                    \qquad (1\le b\le t_p^{-C}).                     \tag{2}
~~~

The theorem is conditional on the minimum being small. The exceptional set may depend on the cutoff sequences. At an individual prime the proof gives the following sufficient condition. For $L_p=\ln(1/t_p)\to\infty$, suppose a dyadic $Q$ with $L_p^8\le Q<2L_p^8$ has at least $L_p^6$ primes $q\in[Q,2Q)$ at which $p$ is a primitive root modulo $q$. Then all conclusions hold there.

The [global comparison](the-global-binary-minima-agree-to-first-order.md#the-comparison) allows the multiplier and the prime to change. Its argument tests a new algebraic root when cutting a polynomial into two parts. At a fixed prime we must ensure that the new root still has an eligible reduction in that prime field. We use Frobenius on the preimages of the power maps and an exact lifting argument for intersections of rotations.

## Which roots can be used at a fixed prime

Take a sequence with $t=t(x)\sim t_p\to0$ satisfying the individual prime condition, and take $m=\lceil L_p^6\rceil$ of the indicated primes. Put $L=\ln(1/t)\sim L_p$. By the [exact lift (2)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word) and the [first-slope comparison](the-full-mask-transition-at-the-original-width.md#comparing-the-first-slope-with-the-collision-count) there is a nontorsion unit $\alpha$ reducing to $x$ with the same first slope and greatest-rank minimizer. Denote the primitive gcd of its rows by $G$ with positive leading coefficient. Use the notation

~~~math
      D=\deg G,\qquad h=\ln M(G),\qquad Y=n(t-h).
~~~

For monic integral $P$ with unit constant term put $d_P=\deg P$, $H_P=\ln M(P)$ and write $E_P(v)$ for the log volume of its first $v$ coefficient shifts minus $vH_P$. Abbreviate $E_P(n)$ to $E_P$. Use zero for the constant polynomial one. The [width estimates (3)](the-global-binary-minima-agree-to-first-order.md#injectivity-at-the-selected-primes) give $0<h<t$, $DL\ll Y$, $E_G=Y+o(Y)$ and $E_G(nL^C)\le Y+o(Y)$ for any fixed $C>0$.

We will show $DL=o(nt)$. Suppose to the contrary that $DL\gg nt$ along a subsequence. Then $Y\gg nt$, so $n(t-t_p)=o(Y)$. If $P$ of degree at most $D$ has even one root modulo $p$ of order at least $n$, its fitting shifts at that multiplier give

~~~math
                E_P\ge n(t-H_P)-o(Y).                               \tag{3}
~~~

Indeed the fitting log covolume is at least $(n-d_P)t_p$ and $Dt_p=o(Y)$. This replaces the test on arbitrary nontorsion roots.

Fix a prime of a common splitting field above $p$ at which $\alpha$ reduces to $x$. Use bars for reduction there. Call a root $z$ of $G$ marked if it is nontorsion and $\bar z\in\mathbb F_p$. The set of marked roots is nonempty. Every marked root has reduction of order at least $c n/t$. In fact, if the order is $r$, the nonzero norm of $z^r-1$ is divisible by $p$ and has absolute value at most $2^D e^{rh}$. Thus even $\bar z^q$ has order at least $n$ for all our $q$.

## When the rotated polynomials retain their common roots

For one of the selected primes $q$ let $G_{q,i}$ put at $y$ the $`i`$th largest multiplicity in $G$ among the $q$ preimages of $y$, including zeros. By [interleaving](../2026-12-18/interleaving-the-local-depths-at-a-powered-multiplier.md#distributing-the-excess-over-all-powered-polynomials),

~~~math
       \sum_i d_{G_{q,i}}=D,\qquad
       \sum_i H_{G_{q,i}}=qh,\qquad
       \sum_i E_{G_{q,i}}(2qn)
                    \le E_G(4q^2n)+Dqh\le Y+o(Y).                    \tag{4}
~~~

We claim that the layer operation commutes with reduction at $p$ for these $q$. The proof allows distinct roots of $G$ to coincide modulo $p$.

Let $\zeta$ be a primitive $`q`$th root of unity. Sort the $q$ monic rotations $\zeta^{-iD}G(\zeta^i X)$ by replacing pairs by monic lcm and gcd in a fixed sorting network. Over $\mathbb Q(\zeta)$ the resulting list is $G_{q,i}(X^q)$ for $1\le i\le q$. All coefficients throughout are algebraic integers by monicity. At the common width $n$ every intermediate polynomial fits since $qD=o(n)$. For a pair $A,B$ with $J=\gcd(A,B)$, the [Hermitian volume inequality (3)](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md#sorting-the-rotations) gives in each embedding

~~~math
   V(A)+V(B)\ge V(J)+V(\mathop{\mathrm{lcm}}(A,B))
                                +\ln|\mathop{\mathrm{Res}}(A/J,B/J)| ,
~~~

where $V$ is the log volume of all fitting shifts. Sum over the network and over the $q-1$ embeddings. Every final log volume is nonnegative and each resultant contributes the log absolute norm of a nonzero algebraic integer. The initial total is $q(q-1)V(G)=O(q^2nt)=o(\ln p)$. Hence no resultant in the network is divisible at the chosen prime. This ensures that both operations commute with reduction at every step. Since $p\ne q$ the reduced rotations use all $q$ distinct $`q`$th roots of unity. This proves the claim.

Suppose a nonzero $y\in\mathbb F_p$ of order at least $n$ has a $`q`$th preimage outside $\mathbb F_p$ among the roots of the reduction of $G$. The power map is bijective on $\mathbb F_p^\times$ since $p$ is primitive modulo $q$ and $q>2$. Frobenius permutes the other $q-1$ preimages transitively, by multiplying their root-of-unity indices by $p$. Thus all those preimages are roots. The claim gives $G_{q,i}(y)=0\bmod p$ through $i=q-1$. By (3) and (4),

~~~math
        Y+o(Y)\ge(q-1)nt-nqh-o(qY)=qY-nt-o(qY),
~~~

which is impossible since $Y\gg nt$ and $q\to\infty$.

It follows that if $z$ is marked, **every** root $w$ of $G$ satisfying $w^{q'}=z^q$ for selected $q,q'$ is marked. Indeed the common image has reduction of order at least $n$ and $w$ cannot be torsion. In addition, a marked root is the only distinct root of $G$ over its own $`q`$th power. Distinct preimages of the same algebraic value differ by a nontrivial $`q`$th root of unity, which stays nontrivial after reduction. Both assertions concern actual roots. We only used commutation of the layers to exclude an orbit of reduced roots.

## Two cuts allowing collisions at unmarked roots

The [global proof](the-global-binary-minima-agree-to-first-order.md#one-sparse-output-at-every-prime) has injectivity at all nontorsion roots. Here we have it only at marked roots. We give the details that allow the remaining coincidences.

Set $K=\lceil\sqrt{\ln m}\rceil$. For each $q$, by harmonic averaging in (4) take an integer $\sqrt K\le k_q\le K$ with

~~~math
         k_q(E_{G_{q,k_q}}+d_{G_{q,k_q}})\ll Y/\ln K.
~~~

Let $F_q=G/\gcd(G,G_{q,k_q}(X^q))$. Every marked root of $G$ survives with all its multiplicity, since $k_q>1$. The [one-prime comparison (3)–(4)](removing-dense-fibers-at-one-prime-without-a-degree-cutoff.md#the-two-divisors-at-one-cut) gives

~~~math
            d_{F_q}=D-o(Y/L),\qquad E_{F_q}=Y+o(Y).                  \tag{5}
~~~

For the lower bound use (3) at the marked root. At any output fewer than $K$ distinct preimages survive in $F_q$, since their original multiplicities have to exceed the $`k_q`$th largest.

Let $P_q$ be the **first** powered layer of $F_q$, using the maximum multiplicity over each fiber. For each $q$ some marked root $z$ of $G$ has $z^q$ occurring in $P_q$ alone among the selected primes. Indeed fix a marked $z_0$ and among the marked roots with positive rational ratio of absolute logarithmic heights $\mathfrak h(z)/\mathfrak h(z_0)$ maximize the $q$-adic valuation of this ratio. Any root $w$ of $G$ with $w^{q'}=z^q$ and $q'\ne q$ in our list would be marked by the preceding section and its height ratio would be $q/q'$ times as large, violating maximality of the valuation.

Sort the $P_q$ by multiplicities and take the $`j`$th polynomial $J$ where

~~~math
           m^{1/8}\le j\le m^{1/4},\qquad
                       j(E_J+d_J)\ll mY/\ln m .                       \tag{6}
~~~

The [sorting estimate and harmonic averaging](the-global-binary-minima-agree-to-first-order.md#a-single-rank-across-the-different-primes) apply without change, since $P_q$ is the first layer, $\sum_q d_{P_q}\le mD$ and $\sum_q H_{P_q}\le 2mQt$. Set

~~~math
         A_q=J(X^q),\qquad R_q=\gcd(F_q,A_q),\qquad B_q=F_q/R_q .
~~~

The marked root selected for $q$ survives in $B_q$ since $j>1$. In particular (3) gives $E_{B_q}\ge Y-o(Y)$. The first powered layer $W_{q,1}$ of $B_q$ has multiplicity at $y$ given by

~~~math
      \big(\mathop{\mathrm{mult}}_{P_q}(y)-\mathop{\mathrm{mult}}_J(y)\big)_+ .
~~~

Indeed subtraction of the common threshold commutes with taking the maximum. Hence any $y$ occurs for fewer than $j$ primes. We keep **all** powered layers $W_{q,i}$ of $B_q$ in the energy estimate. At any $y$ there are fewer than $Kj$ pairs $(q,i)$ with positive multiplicity.

### The interaction estimate

We detail the changes to the [density estimate (9)–(14)](the-global-binary-minima-agree-to-first-order.md#bounding-the-total-interaction-at-the-cut). Use the pairing $\mathcal B$ with kernel $-\ln|2\sin(\pi x)|$, its quadratic form $\mathcal E$, and $\mu_P$ the Poisson measures of the roots as there. Take the optimizing density $\nu_q$ of $B_q$ at $\lfloor n/2\rfloor$, with potential error $\delta_q\ll E_{B_q}/n$. Put

~~~math
      Z=\sum_q E_{B_q}\ge m(Y-o(Y)),\qquad
         \rho=\sum_q\pi_q\nu_q
~~~

where $\pi_q$ pushes forward by multiplication by $q$ on the circle. Sort the **combined** list of the $W_{q,i}$ to get $U_i$. At most $Kj$ are nonconstant. The total degree is at most $mD$ and the total log measure at most $2mQt$. With $w=mn$, interleaving at each $B_q$ gives

~~~math
  \sum_i E_{W_{q,i}}(2w)
             \le E_{B_q}(4qw)+Dqt\ll E_{B_q}+Dqt.
~~~

Here $4qw\le8n/t$ eventually. Sorting at width $2w$ costs at most $2m^2DQt=o(mY)$, so the sum of the variational upper bounds $\mathcal L_{U_i}(w)$ in (10) there is $O(Z)$. The degree correction is $O(mD)=o(mY)$.

The pushed Poisson measures correspond to **summed** multiplicities, exactly the product of the combined list. Thus $`V*\rho\le\sum_i V*\mu_{U_i}+\sum_q q\delta_q`$ for the circle kernel $V$. Integrating against $\rho$ of mass at most $mD$ and density at most $w$, (11) there gives

~~~math
        \mathcal E(\rho)\ll
          \sqrt{KjZ\mathcal E(\rho)}+Z+mDQZ/n,
             \qquad \mathcal E(\rho)\ll KjZ.
~~~

Consequently the lower bound at the common layer is

~~~math
  \sum_q\mathcal B(\nu_q,\mu_{A_q})=\mathcal B(\rho,\mu_J)
       \ge -O\left(\sqrt{KjZ(E_J+d_J)}+
                       \frac{mD}{n}(E_J+d_J)\right)=-o(Z).
~~~

The first error uses $K=o(\ln m)$ in (6). The second uses $mD/n=o(1)$. As $B_q$ and $A_q/R_q$ are coprime, the [resultant subtraction and the test of the two densities](the-global-binary-minima-agree-to-first-order.md#testing-the-common-layer) now apply verbatim. The resultant errors sum to $O(m^2QDt+mQD Z/n)=o(Z)$ even if $R_q$ and $B_q$ share roots. With (5) this gives

~~~math
           mY+o(mY)\ge(1-o(1))\left(Z+\sum_q E_{R_q}\right).
~~~

Thus $\sum_q E_{R_q}=o(mY)$. The degree bound $d_{R_q}L\ll E_{R_q}$ for divisors of $G$ yields $\sum_q d_{B_q}\sim mD$ by (5) and the contradiction hypothesis.

### The degree contradiction

Each $W_{q,i}$ divides $G_{q,1}$. Summing the multiplicities at a root costs at most $Kj$ times the maximum. Therefore

~~~math
        \deg\mathop{\mathrm{lcm}}_q G_{q,1}\ge(1-o(1))mD/(Kj).
~~~

The [successive resultant bound (2)](../2026-12-18/a-fourth-root-bound-from-successive-resultants-at-prime-strides.md#the-degree-of-the-union-of-the-powered-roots) applied to $G$ with shift count $n$ bounds the smaller of $n/Q$ and this lcm degree by $O(\sqrt m(D+nt/\ln Q))$. The first entry exceeds this bound as $t$ decays exponentially in $L$. For the second use $DL\gg nt$ and

~~~math
           \frac{m^{1/4}\ln Q}{K L}\longrightarrow\infty
~~~

by $m\asymp L^6$, $Q\asymp L^8$. This proves $DL=o(nt)$.

## Binary counts and repeated sums

Let $M$ be the lattice of fitting multiples of $G$ at width $n$, of log covolume $nt+o(nt)$ by the interval theorem. Project orthogonally off its span to dimension $D$. The image lattice of $\mathbb Z^n$ has determinant $1/\det M$ since $M$ is saturated by monic division. The image $Z_0$ of the unit cube has volume at most $\binom nD^{1/2}$ by the zonotope formula and Cauchy–Binet on the minors of the projection in orthonormal coordinates.

Digits from $0$ through $b$ give points in $bZ_0$. Pick any $D$ independent projected coordinate vectors, giving a sublattice with a fundamental parallelepiped contained in $Z_0$. In each coset of this sublattice, translate its parallelepiped by the points to be counted. They have disjoint interiors and lie in $(b+1)Z_0$. Summing over cosets bounds the count by $`(b+1)^D\mathop{\mathrm{vol}}(Z_0)\det M`$. Equal projections give equal readings since $G(x)=0$ modulo $p$. Thus for $1\le b\le t_p^{-C}$,

~~~math
       na(x)\le\ln|bS|\le nt+o(nt)+D\ln(b+1)+\tfrac D2\ln(en/D)
                        =nt+o(nt).
~~~

Here $DL=o(nt)$ and $D\ln(en/D)=o(nt)$ by writing $D/(nt)=u=o(1/L)$ and using $u\ln(1/u)=o(1)$. The first-slope comparison gives $a(x)\sim t$. This proves (2) at relative near minimizers of $t$. Applying the result to a minimizer and using $a(x)\le s(x)$ and $a(x)\sim t(x)$ whenever either tends to zero proves (1) and all the relative near minimizer statements. The same comparison and $t_p\le t(x)$ at a minimizing $x$ for $a$ or $s$ justify replacing the smallness cutoff by one on either binary minimum, enlarging $\tau_n$ by a factor of two if necessary.

## How many primes need to be excluded

For $t_p\to0$ the lift supplies a nontorsion unit of degree less than $n$ and log measure at most $t_p$. The [degree estimate (2)](a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution) gives $L_p=O(\ln\ln n)$. Thus only dyadic $Q$ up to $O((\ln\ln n)^8)$ are needed.

For one such $Q$ let $M_Q$ be the product of the primes in $[Q,2Q)$. It is at most $\exp(O(Q\ln Q))=2^{o(n)}$. For a uniform invertible residue modulo $M_Q$ the primitive-root tests are independent by the Chinese remainder theorem. The success probability at $q$ is $\varphi(q-1)/(q-1)\ge 1/(1+\log_2(q-1))$, by bounding the successive distinct prime divisors below by $2,3,\ldots$. Thus by the prime number theorem the mean number of successes is $\gg Q/(\ln Q)^2$. The variance is at most the mean. The proportion of invertible classes with fewer than $Q^{3/4}$ successes is $O((\ln Q)^2/Q)$ by Chebyshev.

By the [Brun–Titchmarsh inequality, Theorem 2.5](https://personal.math.ubc.ca/~dghioca/papers/plane_curves_giving_rise_to_blocking_sets.pdf#page=6), each invertible class contains at most $O(2^n/(n\varphi(M_Q)))$ primes of bit length $n$. Hence the number of exceptional primes for this $Q$ is $O(2^n(\ln Q)^2/(nQ))$. For $t_p\le\tau_n$ we need only $Q\ge(\ln(1/\tau_n))^8$. Summing over the dyadic range gives $o(2^n/n)$. At the selected $Q$ we have $Q^{3/4}\ge L_p^6$, proving the individual prime condition outside this exception.

This comparison does not prove that the minima have a positive lower bound. It also leaves open the same comparison along arbitrary exceptional sequences of primes.
