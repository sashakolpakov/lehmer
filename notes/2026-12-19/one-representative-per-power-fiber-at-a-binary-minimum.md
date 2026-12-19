# One representative per power fiber at a binary minimum

If the map $z\mapsto z^p$ for an odd prime $p$ identifies even two distinct nontorsion roots of the common polynomial, the minimum must decrease. Here we give a bound polynomial in $p$ for this decrease. It applies to the union of the factors, including the auxiliary ones.

## Statement

Use the [ordinary dyadic minimum](the-joint-count-at-two-consecutive-minima.md#a-test-using-only-finite-counts) in width $n=2^j$, lifted to any minimizing nontorsion algebraic unit $\alpha$. Write $S=\ln Y_n(\alpha)$ for the minimum log support, $s=S/n$, and assume $s$ sufficiently small. Let $F$ be the monic gcd of the rows of the greatest-rank minimizing relation lattice at threshold $\ln\sqrt2$. Write $P$ for the product of its nontorsion factors with multiplicities, and put

~~~math
             H=\ln M(F)=\ln M(P),\qquad X=S-nH,\qquad a=X/S .
~~~

Here $M$ is Mahler measure. Let $Z$ be the set of distinct roots of $P$. Write $b=1-(\ln Y_{2n}(\alpha))/(2S)$ at the same multiplier. Then $0<a\le(2+o(1))b$ by the [two-block bound (21)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#retaining-the-full-support-excess-at-every-later-width).

**Theorem 1.** There is an absolute $c>0$ such that if an integer $q\ge2$ satisfies

~~~math
                         q^6 a\le c ,                                  \tag{1}
~~~

every nonempty fiber of $z\mapsto z^q$ on $Z$ has the same size $r$ and constant multiplicity within it. Moreover

~~~math
                         r\mid q.                                     \tag{2}
~~~

If $q$ is an odd prime then $r=1$. By the stronger estimate (11) below, any coincidence between distinct roots at an odd prime exponent $p$ implies

~~~math
                       b\gg p^{-1}.                                   \tag{3}
~~~

There is no restriction on $p$ relative to $1/s$ in (1) or (3). Every choice at a tie is covered. We also exclude full substitution by a square at small $b$ and prove injectivity at every odd prime power with $qa$ sufficiently small.

For a monic polynomial $R$ with unit constant term put $d_R=\deg R$, $h_R=\ln M(R)$ and let $E_R(w)$ be log volume of the first $w$ coefficient shifts minus $wh_R$. Use the Hermitian norm for complex coefficients. Write $D=d_P$. When $a$ is small we have

~~~math
 \begin{aligned}
 D+E_P(n)&\ll X,
 \\ S&\le n h_R+C(d_R+E_R(n))
 \quad\text{if }R\in\mathbb Z[T],\ d_R\le n,\ h_R\le1
     \text{ and }R\text{ has a nontorsion root}.
 \end{aligned}                                                        \tag{4}
~~~

These are the [removal of cyclotomic factors and comparison (6)](the-nontorsion-factors-at-a-minimum-and-their-overlap-at-every-short-power.md). The removal proof there only uses small $X/S$ and $d_F+E_F(n)\ll X$, the latter from the [full gcd comparison](the-peak-pays-for-the-entire-excess-of-a-single-binary-reading.md#passing-to-support-for-the-actual-gcd). We also use that $P(T)=R(T^k)$ implies $k\le2$ by [the substitution bound (14)](the-nontorsion-factors-at-a-minimum-and-their-overlap-at-every-short-power.md#at-most-a-double-substitution-for-the-actual-gcd).

## Averaging the cost over rotations

Work over the field of $q$-th roots of unity, with a chosen primitive root $\zeta$. All polynomials considered here are monic with algebraic integer coefficients and unit constant term. Put

~~~math
           e(A)=\mathbb E_\sigma E_{\sigma A}(n),\qquad
           h(A)=\max_\sigma h_{\sigma A},
~~~

where $\sigma$ ranges over the embeddings of this cyclotomic field. All excesses are nonnegative, nondecreasing and subadditive in the shift count by Jensen on the orthogonalized monic shifts and projection.

We record two rules. If $J=\gcd(A,B)$ and $`C=\mathop{\mathrm{lcm}}(A,B)`$, with the sum of degrees at most $n$, then

~~~math
             e(J)+e(C)\le 2 e(A)+2 e(B)
                      +(d_A+d_B)(h(A)+h(B)).                           \tag{5}
~~~

Use the [shift volume inequality (3)](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md#sorting-the-rotations) at common width $2n$ and average. The logarithm of the absolute nonzero resultant of $A/J$ and $B/J$ has nonnegative average by the norm of an algebraic integer. In each embedding the sum of log measures is preserved. Subtracting their multiples by $2n$ costs at most the last term in (5). Both output shift counts are at least $n$ and the input counts at most $2n$, proving the claim. The same argument applies to an entire sequence of sorting comparisons with total degree at most $n$, using subadditivity only at the input and output of the whole sequence.

For a signed linear combination of centered log moduli put $f_A(t)=\ln|A(e^{2\pi i t})|-h_A$. Suppose $f_{\sigma U}=\sum_i c_i f_{\sigma A_i}$ at every embedding, and all the individual degrees are sufficiently small compared with $n$. Then

~~~math
 e(U)\ll
     \left(\sum_i |c_i|\sqrt{e(A_i)+d_{A_i}}\right)^2+
               \sum_i |c_i|(e(A_i)+d_{A_i}).                          \tag{6}
~~~

Indeed use the [variational bounds (2)–(3)](../2026-12-18/removing-all-cyclotomic-factors-from-a-small-shift-volume.md#testing-a-quotient-of-coprime-polynomials) with test density for $\sigma U$. They use only the complex roots for this calculation. The variational quantity $L_R$ lies in $[E_R(n),E_R(n)+d_R/2]$. Testing gives

~~~math
          L_{\sigma U}\le\sum_i |c_i|
           (2\sqrt{L_{\sigma U} L_{\sigma A_i}}+3L_{\sigma A_i}).
~~~

Absorb the square root and average using Cauchy–Schwarz. This also proves (6) for fractional coefficients.

## All fibers have the same size

Take the $q$ monic rotations $P_i(T)=\zeta^{-iD}P(\zeta^iT)$ for $0\le i<q$. They all have excess $E_P(n)$ since rotation acts isometrically. Sort them by multiplicity using lcm and gcd comparisons. Denote the outputs in decreasing order by $U_1,\ldots,U_q$. At any $z\ne0$ their multiplicities are the sorted multiplicities at $\zeta^i z$ in $P$, including zeros. These polynomials are integral by Galois invariance. By (5) over the whole sorting,

~~~math
        \sum_i e(U_i)\le 2q E_P(n)+q^2DH\ll q^2 X.
~~~

Here and below all degrees even up to a fixed multiple of $q^2 D$ are sufficiently small compared with $n$ by (1) and (4).

For each $i$ put $J_i=\gcd(P,U_i)$. By (5) and (6) for the quotient we have

~~~math
                e(J_i)+e(P/J_i)\ll q^2 X.
~~~

Neither $J_i$ nor $P/J_i$ can be a nonconstant proper factor in such a splitting. Otherwise (4) applied to both gives $2S\le nH+O(q^2 X)$, impossible by (1) for a sufficiently small $c$. If $r$ is the largest number of distinct roots in a fiber then $J_r$ is nonconstant and hence equals $P$. This forces every nonempty fiber to have exactly $r$ roots all of its highest multiplicity.

Let $U=U_1$. The first $r$ outputs equal $U$ and the others equal one. In particular

~~~math
      \prod_{i=0}^{q-1}P_i=U^r,\qquad
                d_U=qD/r,\qquad h_U=qH/r .
~~~

## The sum of the positions in a fiber

The preceding uniformity holds simultaneously for every divisor $v$ of $q$, with common fiber size $r(v)$ and $r(1)=1$. Suppose (2) fails and take the smallest such $q$. For every prime $p\mid q$ the ratio $r(q)/r(q/p)$ is an integer from $1$ through $p$, by partition into the smaller fibers. If it were $1$ or $p$ then divisibility for $q/p$ would imply divisibility for $q$. Thus $q$ must be odd.

Write $r=r(q)$ and $g=\gcd(q,r)<r$. For any $z$ in the root set of $U$ let

~~~math
          A_z=\{i\in[0,q)\cap\mathbb Z:\zeta^i z\in Z\},
            \qquad w(z)=\sum_{i\in A_z} i.
~~~

We claim that $g$ divides $w(z)$. Fix $p^k\mid g$ for a prime $p$ and $k\ge1$. For every $0\le t\le k$ the nonempty classes of $A_z$ modulo $p^t$ have size $m_t=r(q/p^t)$ by the smaller-fiber assertion. The successive ratios $m_t/m_{t+1}$ are integers at most $p$, so $p^{k-t}$ divides $m_t$.

Count the contribution of digit $t$ in base $p$, starting at digit zero, for $t<k$. Within one occupied class modulo $p^t$, if all $p$ next classes occur, the sum of the digits there is $m_{t+1}p(p-1)/2$, divisible by $p^{k-t}$ since $p$ is odd. Otherwise $m_t/m_{t+1}$ is prime to $p$, and $m_{t+1}$ itself is divisible by $p^{k-t}$. Thus multiplying the digit sum by $p^t$ gives a multiple of $p^k$ in either case. This proves the claim.

Since $w(\zeta^jz)\equiv w(z)-rj\bmod q$, each orbit of $q$ candidate points has exactly $g$ positions at which $w$ is zero modulo $q$. Equivalently if $z_1,\ldots,z_r$ are the occupied points, we select the points $y$ of that orbit satisfying

~~~math
                           y^r=z_1\cdots z_r .                          \tag{7}
~~~

The criterion is intrinsic. Give the selected points the common multiplicity of the occupied points of the orbit. This forms a monic integer polynomial $R$ since the rule is Galois invariant and all the points are algebraic units. Every root is nontorsion. As each orbit has constant absolute value,

~~~math
                 d_R=(g/r)D,\qquad h_R=(g/r)H\le H/2 .                \tag{8}
~~~

The gain in measure will contradict minimality once we control the excess for this new polynomial.

## Recovering the selected polynomial at polynomial cost

Form the weighted product $W=\prod_{i=0}^{q-1}P_i^i$ and let $B_l=\gcd(W,U^l)$ for $0\le l\le rq$. The degree and log measure of either input are at most $q^2 D$ and $q^2 H$ in every embedding. The coefficients of the linear combination for $f_W$ have absolute sum at most $q^2$. By $f_U=r^{-1}\sum_i f_{P_i}$ the same holds for $f_{U^l}$. Thus (4)–(6) give, uniformly in $l$,

~~~math
                   e(W)+e(U^l)+e(B_l)\ll q^4 X .
~~~

At a point $z$ with common orbit multiplicity $m$, its multiplicity in $B_l$ is $m\min(w(z),l)$. Since $r>1$, $0<w(z)<rq$. Taking the second differences of that minimum gives the exact identity

~~~math
                    R=\prod_{i=1}^{r-1}
                \frac{B_{iq}^2}{B_{iq-1}B_{iq+1}} .                    \tag{9}
~~~

The signed combination in (9) has absolute coefficient sum at most $4r$. Even though individual factors may have small resultants at particular embeddings, (6) gives

~~~math
                    E_R(n)=e(R)\ll r^2 q^4 X\le q^6 X .
~~~

Finally (4) and (8) imply $S\le nH/2+O(q^6 X)$, impossible for small enough $c$ in (1). This proves (2). For an odd prime $q$ the only other possibility besides injectivity would be $r=q$, giving $P(T)=U_0(T^q)$ by uniform multiplicity. The substitution bound excludes this. This proves Theorem 1.

## Excluding the sign pairing

For this step assume that $b$ is sufficiently small. In particular $a$ is small. We show that $P$ cannot be a polynomial in $T^2$.

Write $L_v[R]$ for the logarithm of the number of width-$`v`$ binary remainders modulo a monic integral polynomial $R$, and $L_v(\gamma)=\ln Y_v(\gamma)$. The [higher threshold argument (8)–(9)](the-same-excess-at-the-previous-width-and-the-cost-of-changing-minimizers.md#the-higher-threshold-preserves-all-nontorsion-factors) applies since $\alpha$ minimizes at $n$ and the loss $b$ is small. Its polynomial $G$ is divisible by $P$, and its codimension error is $O(X/\ln(1/s))$. Consequently

~~~math
                 S\le L_n[P]\le S+o(X).                              \tag{10}
~~~

Suppose $P(T)=Q(T^2)$. Set $m=n/2$ and $\beta=\alpha^2$. The two parity classes give separate remainders modulo $Q$, by monic division. As $Q(\beta)=0$, minimality and (10) give

~~~math
      S\le L_{2m}(\beta)\le2L_m(\beta)\le2L_m[Q]=L_n[P]\le S+o(X).
~~~

Let $B$ be the actual gcd at threshold $\ln\sqrt2$ for $\beta$ in width $m$. The log support per bit there tends to zero with $s$. By the [two-block theorem and gcd estimate (1)–(3)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md),

~~~math
       0\le L_m(\beta)-m h_B=o(X),\qquad
                d_B+E_B(n)=o(X)
~~~

using subadditivity for the excess. In particular $nh_B=S+o(X)$. On the other hand $h_Q=H$ and $d_Q+E_Q(n)\ll X$, since $2E_Q(n)=E_P(2n)$ by the orthogonal parity classes.

The gcd of $Q,B$ has $\beta$ as a root. By the [quotient estimate (7)](the-nontorsion-factors-at-a-minimum-and-their-overlap-at-every-short-power.md#estimates-for-taking-a-quotient), this gcd and both complementary factors have degrees plus excesses at $n$ bounded by $O(X)$. If either complementary factor has a nontorsion root, apply (4) to it and the gcd. Then $2S\le S+O(X)$, impossible for sufficiently small $b$. Thus $h_B=h_Q=H$, contradicting $S-nH=X>0$ and $nh_B=S+o(X)$. This proves the exclusion.

## All odd prime powers at linear cost

For odd prime powers we strengthen the hypothesis from $q^6a\le c$ to

~~~math
                  q a\le c,\qquad q=p^k,\quad p\text{ odd prime}.      \tag{11}
~~~

We will prove injectivity on the entire set $Z$ under (11). This gives $b\gg 1/p$ for any failure at exponent $p$.

### Counting ratios at each occupied position

We first prove uniformity for any integer $q$ with $qa\le c$. The bound on the total degree in (5) holds since $qD\ll qX\ll c S$.

For each $i\bmod q$ take $J_i=\gcd(P,P_i)$ and sort these $q$ inputs by lcm and gcd as before. The inputs have degrees at most $D$, log measures at most $H$ in every embedding, and $e(J_i)\ll X$ by (5). Every output divides $P$, and their log measures sum to at most $qH$. Thus in the common-width proof of (5) the terminal degree correction is at most $qDH$. More explicitly, for sorting inputs $A_i$ to outputs $B_l$ the bound is

~~~math
          \sum_l e(B_l)\le 2\sum_i e(A_i)+
                             \mathbb E_\sigma\sum_l d_{B_l} h_{\sigma B_l}.
~~~

Every output is integral since the list is Galois invariant. Each has excess $O(qX)$, and the same holds for its complement in $P$ by (6). Applying (4) to any proper nontrivial splitting contradicts $qa\le c$ for small enough $c$. As with $J_r$ above, the last nonconstant output equals $P$. This again gives a uniform fiber size $r$ and equal multiplicity within each fiber.

Now fix any unit $t\bmod q$. Repeat with $J_i=\gcd(P,P_i,P_{ti})$. Each input again has cost $O(X)$ by (5) twice. The list is Galois invariant since multiplication of indices by $t$ commutes with the action on $\zeta$. Again every nonconstant output equals $P$. Therefore the number

~~~math
          D_x(t)=\#\{i\ne0:x+i,\ x+ti\in A\}
~~~

is independent of the occupied position $x$ and of the orbit. Here we write one orbit as $`\{\zeta^i z\}_{i\bmod q}`$ and its occupied indices as $A$. Indeed the number of outputs containing an occupied root equals $1+D_x(t)$.

### A fiber with fewer than $p$ positions

Take the first failing power $q=p^k$ at a fixed odd prime $p$ satisfying (11). All smaller powers satisfy the same hypothesis. Distinct elements of each $A$ have differences prime to $p$ by injectivity at $q/p$, so $2\le r\le p$.

Suppose first $r<p$. Work in $\mathbb Z/q\mathbb Z$. For any $x\in A$ we have

~~~math
        \sum_{t\ {\rm unit}}tD_x(t)
              =\left(\sum_{y\in A}y-rx\right)
                      \sum_{y\in A,\ y\ne x}(y-x)^{-1}.
~~~

Indeed each ordered pair of nonzero differences from $x$ contributes its ratio. Let $f(T)=\prod_{y\in A}(T-y)$, $u=\sum_{y\in A}y$. The left side is constant in $x$. Using $f''(x)/(2 f'(x))=\sum_{y\ne x}(x-y)^{-1}$ gives

~~~math
                         (rT-u) f''(T)=C f'(T)
~~~

at all $r$ points for some constant $C$. It is a polynomial identity since both degrees are below $r$ and the Vandermonde determinant is a unit. Leading coefficients give $C=r(r-1)$. Expanding at $c_A=u/r$ gives

~~~math
                             f(T)=(T-c_A)^r+d .
~~~

Indeed the coefficients of degrees $1\le j<r$ are annihilated by the units $j(j-r)$. All differences $y-c_A$ for $y\in A$ are units, since otherwise all roots coincide modulo $p$.

Choose two distinct occupied positions $y,y'$ in one orbit and put $t=(y-c_A)/(y'-c_A)$. Then $t^r=1$ and $t-1$ is a unit. In **every** orbit multiplication by $t$ around its center $c_A$ permutes $A$. It preserves the polynomial just found, whose $r$ roots modulo $q$ exhaust the solutions. Indeed a solution agrees modulo $p$ with one of the $r$ positions. All other linear factors are then units, forcing that factor to vanish modulo $q$. The center is unique by summing the positions and using invertibility of $r(t-1)$.

Sort $V_i=\gcd(P_i,P_{ti})$ over all indices, now allowing unoccupied candidate centers. Each input costs $O(X)$ by (5). The $r$-th output selects exactly the unique center in every orbit, with the common multiplicity. In fact the number of inputs containing $\zeta^x z$ counts the indices $i$ with $x+i,x+ti\in A$, which equals $r$ exactly for those centers. The output is integral by Galois invariance.

Each output divides $U$, of degree $qD/r$. The sum of log measures of the inputs is $rH$, since every ordered pair of occupied points determines exactly one candidate center and index by invertibility of $t-1$. Thus the degree correction in sorting is at most $qDH$. The center polynomial has excess $O(qX)$ and log measure $H/r$. This contradicts (4) for small enough $c$.

### A fiber with exactly $p$ positions

At $q=p$ this is a full substitution, excluded above. Otherwise reduce the occupied positions modulo $p^2$. There is one per residue modulo $p$. Write this set as the image of the function

~~~math
            f(x)=x^p+p g(x)\pmod {p^2},\qquad x\in\mathbb F_p ,
~~~

where $x^p$ uses any integer lift and $g$ is represented by a polynomial of degree at most $p-1$ over $\mathbb F_p$. For $i\in\mathbb F_p^\times$ define $u_x(i)\in\mathbb F_p$ by

~~~math
                  f(x+i)-f(x)=i^p(1+p u_x(i))\pmod{p^2}.
~~~

For each $v\in\mathbb F_p^\times$ the multiset of $u_x(vi)-u_x(i)$, as $i$ varies, is independent of $x$. Indeed the ratios of differences in question reduce to $v^p(1+p(u_x(vi)-u_x(i)))$. The counts of these ratios are the sums of $D_{x'}(t)$ over the corresponding classes modulo $p^2$, with $x'$ the occupied position above $x$. All differences are units and reduction modulo $p$ fixes the ratio $v$.

Multiply the second moment of each multiset by $v$ and sum over $v$ in $\mathbb F_p^\times$. Expanding the square and using $\sum_v v=0$ shows that

~~~math
              -2\left(\sum_i i u_x(i)\right)
                  \left(\sum_i i^{-1} u_x(i)\right)
~~~

is constant in $x$. But binomial expansion gives

~~~math
       i u_x(i)=\sum_{j=1}^{p-1}
           \frac{\binom pj}{p}x^{p-j}i^j+g(x+i)-g(x)
                       \quad\text{in }\mathbb F_p.
~~~

Summing gives $\sum_i i u_x(i)=\sum_y g(y)-x$ by the term $j=p-1$. Dividing first by $i^2$ and summing gives $\sum_i i^{-1}u_x(i)=-(p-1)x^{p-2}/2-g''(x)/2$, by the coefficient of $i^2$. These calculations use $\sum_i i^a=-1$ if $p-1$ divides $a$ and zero otherwise, over nonzero $i$. The product has degree exactly $p-1$, since $\deg g''\le p-3$ when nonzero. It cannot be constant on all $p$ points. This excludes the remaining case and proves (11).

## Distinct powers and the degree with multiplicities

**Theorem 2.** At the same minimum suppose $s$ and $a$ are sufficiently small. Put

~~~math
             R=\min\{a^{-1},\,s^{-2/3}\ln(1/s)\}.
~~~

Then with no bound on the number of irreducible factors or their multiplicities,

~~~math
       \boxed{\displaystyle
              D=\deg P \ll \frac{X}{\sqrt{R\ln R}} .}                 \tag{12}
~~~

This counts the nontorsion part only. We first bound coincidences between two different powers, then charge every occurrence of every root in one resultant calculation.

### Comparing two powers

For $v\ge1$ let $G_v$ put at $z^v$ the largest multiplicity in that fiber of $P$. These are monic integer polynomials of degree at most $D$ and log measure at most $vH$. For $1\le v\le 1/s$ we have

~~~math
                       E_{G_v}(n)\ll X .                              \tag{13}
~~~

Indeed use the [interleaving bound (8)](../2026-12-18/interleaving-the-local-depths-at-a-powered-multiplier.md#distributing-the-excess-over-all-powered-polynomials) for $P$ with block width $2n$ to get $E_{G_v}(n)\le E_P(2vn)+DvH$. The [angular width comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) bounds $E_P(2vn)+D$ by a constant times

~~~math
                  (E_P(n)+D)(1+\ln(2v)/\ln(n/D))\ll X
~~~

since $n/D\gg1/s$.

In fact if $1\le u<v\le1/s$ and $va$ is sufficiently small then

~~~math
                         \gcd(G_u,G_v)=1 .                            \tag{14}
~~~

Otherwise take $J=\gcd(G_u,G_v)$. Its excess is $O(X)$ by (5). For $t=u,v$ the polynomial $J(T^t)$ has degree at most $tD$ and excess at most $t E_J(n)$ by the orthogonal residue classes. It shares a root with $P$, so applying (5)–(6) to its gcd with $P$ and the complementary factor of $P$ gives cost $O(v X)$ for each, including degree. Here $vD\ll va S$ is small compared with $n$ and $vH\le1$. If the complementary factor were nonconstant then (4) on both parts of $P$ would give $2S\le nH+O(vX)$, a contradiction. Thus $P\mid J(T^t)$, so $G_t\mid J$ by the multiplicity definition. This would give $G_u=G_v$, impossible since the maximum root modulus of $P$ exceeds one and the two powers of that maximum are different.

### Charging the whole degree

Choose $Q=c_1 R$ with a sufficiently small absolute $c_1>0$. There are $k\asymp Q/\ln Q$ primes in $[Q,4Q]$ for $Q$ sufficiently large, by the [elementary prime estimates](../2026-12-18/a-positive-power-of-the-width-per-degree-in-ordinary-binary-growth.md#the-index-forced-by-the-selected-prime-strides). They are all odd, satisfy (11) and are at most $1/s$. By (14) the corresponding $G_p$ and $P$ are pairwise coprime. By (11) each $G_p$ now keeps every root with its full multiplicity. Therefore

~~~math
            G_p\equiv P\bmod p,\qquad
                  \ln|\mathop{\mathrm{Res}}(P,G_p)|\ge D\ln p .          \tag{15}
~~~

The congruence follows by applying Frobenius to the elementary symmetric functions. For the resultant, write $G_p=P+pB$ with $B$ integral and evaluate on all $D$ roots of $P$, including repetitions. The leftover product is a nonzero integer.

Take $l=\lceil\sqrt k\rceil$. Adjoin the $G_p$ to $P^l$ by successive products. The final polynomial has degree $d=(l+k)D$ and log measure $h\le(l+4kQ)H$. Since $D\ll X$ and $Q\le c_1 a^{-1}$, $d\le n$ for small $a,s$. At common width $2n$ apply the same volume inequality as in (5), now retaining the resultants. All other nonzero integer resultants have modulus at least one. Subtracting the linear terms in the shift counts and discarding the nonnegative final excess gives

~~~math
             l k D\ln Q
             \le 2e(P^l)+2\sum_p e(G_p)+d h
             \ll kX+k^2 Q D s .                                      \tag{16}
~~~

Here $e(P^l)\ll l^2 X$ by (6). The ratio of the last error to the left side is bounded by an absolute constant times

~~~math
               \frac{s Q^{3/2}}{(\ln Q)^{3/2}}.
~~~

Since $Q/\ln Q$ increases for large $Q$ and $Q\le c_1 s^{-2/3}\ln(1/s)$, this ratio is below $1/2$ on taking $c_1$ small enough. Now $D\sqrt k\ln Q\ll X$, proving (12).
