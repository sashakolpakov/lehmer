# Independent tests on the rows of an odd stride

## Independent tests on the rows

Take a nontorsion algebraic unit $\alpha$ with $H=\ln M(\alpha)$ small. Assume the gcd of the positive exponents in its minimal polynomial is one and every nontorsion unit of at most its degree has log measure greater than $H/2$. For a finite set of integer positions $A$ and independent fair bits $`X_i`$ put

~~~math
    P(A)=-\ln\max_z\Pr\left(\sum_{i\in A}X_i\alpha^i=z\right).
~~~

Take any positive integer stride $m$ and set

~~~math
 y=\alpha^m,\quad e=[\mathbb Q(\alpha):\mathbb Q(y)],\quad
 t=m/e,\quad a=\text{exponent gcd of the minimal polynomial of }y,
 \qquad \gamma=y^a,\quad b=tH.
~~~

Here $t$ is an integer. For odd $t$, including every odd stride $m$, we test every modulus in the range given below. For even $t$ we restrict the tests to powers of two. Write

~~~math
 A_r=\{j:r+mj\in A\},\qquad A_{rs}=\{k:s+ak\in A_r\}
               \qquad (0\le r\lt m,\ 0\le s\lt a).
~~~

When $a=1$ use just the original rows $`A_r`$. [Many prime strides](#many-primes-need-no-further-splitting) have $e=a=1$.

For a small absolute $c\gt0$ define

~~~math
  \mathcal Q(b)=\exp\big(c b^{-1/3}\ln(1/b)\big),\qquad
  \mathrm e(u)=\exp(2\pi\mathrm i u).
~~~

Call $q$ admissible if $t$ is odd or $q$ is a power of two. In (1) and (2) restrict the maxima to admissible integer moduli and use integer frequencies.

**Theorem.** For $t$ sufficiently large and $b$ sufficiently small, with absolute constants $`C,c_0\gt0`$, put

~~~math
             D_t(A)=P(A)-(1-C\exp(-c_0t))H|A|.
~~~

This is nonnegative. Uniformly in the positions and the stride,

~~~math
 \boxed{\displaystyle
 H\sum_{r,s}
   \max_{\substack{2\le q\le\mathcal Q(b)\\ v\not\equiv0\bmod q}}
     \left|\sum_{k\in A_{rs}}\mathrm e(vk/q)\right|
                                      \ll D_t(A).}                    \tag{1}
~~~

Each row chooses its own modulus, frequency and phase. If $A\subseteq F$ for an integer interval $F$, one may also choose an interval $`I_{rs}`$ independently on each row, replacing $`A_{rs}`$ by $`A_{rs}\cap I_{rs}`$ on the left and using $`D_t(A)+D_t(F)`$ on the right. All estimates hold also with the [submodular integral](a-binary-count-at-growing-periods-by-averaging-over-prime-rows.md#a-submodular-lower-bound-for-negative-log-peak) $f$ in place of $P$.

There is a total variation version. On nonempty $V$ let $`z_q(V)`$ denote the total variation distance to uniform of a random element of $V$ modulo $q$. In (1) or its interval version, one may use as the test of a row $V$

~~~math
       |V|\max_{2\le q\le\mathcal Q(b)}
                   \frac{z_q(V)}{\sqrt{(1+qb)\ln(2+qb)}} .           \tag{2}
~~~

Use zero on empty rows. The proof also gives a [larger cutoff on the original word](#the-larger-cutoff-for-the-original-word), by choosing a prime independently of the tested modulus.

## The integral and the lattice costs of the rows

For a unit $\beta$ let $`C_\beta(V)`$ be the [lattice cost](covering-periodic-masks-by-translates-of-their-relations.md#a-bound-beyond-the-inverse-of-the-log-measure) of its powers at $V$. This minimizes $`\ln\det M+(\ln\sqrt2)(|V|-\mathrm{rank}\,M)`$ over all sublattices of the integer relations, with Euclidean covolume in the span and $\det0=1$.

With Haar probability on the character group of $`\mathbb Z[\alpha]`$ put

~~~math
  \chi(\alpha^i)=\mathrm e(x_i),\qquad
  f(A)=-\ln\int\exp\left(-\frac14\sum_{i\in A}
                                     (1-\cos(2\pi x_i))\right)d\chi .
~~~

Fourier inversion gives $P(A)\ge f(A)$ since $`|\cos(\pi x)|\le\exp(-(1-\cos(2\pi x))/4)`$. We claim

~~~math
       f(A)\ \ge\ \frac{1-C\exp(-c_0t)}{t}
                                     \sum_{r,s} C_\gamma(A_{rs}).    \tag{3}
~~~

Choose $e$ cyclically consecutive labels modulo $m$, with uniform starting point. Their row powers $\alpha^r$ form a basis over $\mathbb Q(y)$, by multiplying the power basis by a common scalar and adjusting by powers of $y$ at wraps. Thus the subgroups $`\alpha^r\mathbb Z[y]`$ for those labels form a direct sum. The restrictions of the Haar character to these subgroups are independent Haar characters, by integrating the characters of the product dual. Negative powers belong to the rings by the unit condition.

Each label has inclusion probability $1/t$. In the exponent defining $f$ average over the selected labels with coefficient $t/4$ on each selected site. By convexity of the log integral of the exponential, the negative log integral is at least the average of the separate negative log integrals. For a fixed selection they add over its rows by independence. The [large parameter estimate (4)](../2026-12-20/random-binary-masks-recover-the-lattice-cost-for-every-list.md#large-parameters) at $t/4$ gives at least $`(1-C\exp(-c_0t))C_y(A_r)`$ on each selected row.

The minimal polynomial of $y$ has the form $G(T^a)$, where $G$ is irreducible with exponent gcd one. In particular $`[\mathbb Q(y):\mathbb Q(\gamma)]=a`$ and $\ln M(\gamma)=\ln M(y)=b$ by counting embeddings. Thus the relation lattice at $y$ splits as an orthogonal direct sum on the $a$ subrows by independence over $\mathbb Q(\gamma)$. As in the [projection argument for prime rows](a-binary-count-at-growing-periods-by-averaging-over-prime-rows.md#combining-the-rows-in-fourier-inversion), the cost is additive. This proves (3).

## A rank gain for every power of the new unit

**Lemma.** For any stride, without size restrictions, (4) holds at every admissible $d\gt1$ and (5)–(6) at every admissible $j$. In particular, for even $m$ all three statements apply to the stripped unit $\gamma$ at every power of two.

For $d\ge1$ set $`l_d=[\mathbb Q(\gamma):\mathbb Q(\gamma^d)]`$. The [tiling argument](comparing-shift-laws-for-a-unit-and-its-powers.md#tiling-the-roots-over-each-conjugate) gives an abelian Galois extension $\mathbb Q(\alpha)/\mathbb Q(\alpha^u)$ of degree dividing $u$ at every $u$. This shows $e\mid m$. At $u=mad$ it shows $`ea l_d\mid mad`$, so $`l_d\mid td`$. The intermediate extension $\mathbb Q(\gamma)/\mathbb Q(\gamma^d)$ is also abelian Galois.

Write $`G_d`$ for its group, and $`\mu_d`$ for the complex $d$-th roots of unity. Write

~~~math
      \xi_\sigma=\sigma(\gamma)/\gamma,\qquad
      F_d=\{\xi_\sigma:\sigma\in G_d\}\subseteq\mu_d .
~~~

The action of $`G_d`$ on the subgroup generated by $`F_d`$ is faithful. Indeed if $\sigma$ fixes that subgroup, then the identity $`\xi_{\sigma\tau}=\xi_\sigma\sigma(\xi_\tau)`$ gives $`\xi_\sigma F_d=F_d`$. This makes the full set of conjugates of $\gamma$ invariant under the group generated by $`\xi_\sigma`$, since embeddings preserve that group. A nontrivial such symmetry would contradict exponent gcd one. Thus $`\xi_\sigma=1`$ and $\sigma$ is the identity.

In particular $`l_d\mid\varphi(d)`$, by faithfulness on the subgroup of roots of unity, whose order divides $d$. We obtain

~~~math
              l_d\le d/2\qquad(d\gt1\text{ admissible}).             \tag{4}
~~~

For even $d$ this follows immediately. For admissible odd $d\gt1$, we have odd $t$ and the divisor $`l_d`$ of $td$ is odd and $\varphi(d)$ is even.

For any admissible $j$ and $`1\ne\lambda\in\mu_j`$ we claim

~~~math
                       |F_j\cap\lambda F_j|\le(5/6)l_j.               \tag{5}
~~~

Suppose the overlap is positive. Put $d=\mathrm{ord}(\lambda)$, so $`\mu_d\subseteq\mathbb Q(\gamma)`$ since $\lambda$ is a ratio. The fibers of $`F_j`$ modulo $`\mu_d`$ are the sets $`\xi_\tau\tau(F_d)`$ for cosets $`\tau G_d`$ in $`G_j`$. Indeed two images of $\gamma$ have the same $d$-th power exactly when the embeddings agree on $\mathbb Q(\gamma^d)$. If the fraction of overlap exceeds $5/6$, on some fiber it also exceeds $5/6$. Pulling back gives a generator $\lambda'$ of $`\mu_d`$ with $`|F_d\cap\lambda' F_d|\gt5l_d/6`$.

All shifts in the $`G_d`$-orbit of $\lambda'$ have the same overlap, since $`\xi_\sigma\sigma(F_d)=F_d`$. The orbit has $`l_d`$ members by faithfulness. Adjoin $1$ to this orbit to form $U$. For every shift in $UU$, overlap with $`F_d`$ exceeds $`2l_d/3`$ by the triangle inequality on symmetric differences. But

~~~math
                   |UU|\ge\min(d,3|U|/2)\ge3l_d/2 .
~~~

To see the first bound, if $`|UU|\lt 3|U|/2`$, any two translates of $U$ by elements of $U$ intersect in more than half the set size. Thus all shifts in $UU^{-1}$ have overlap with $U$ greater than $`|U|/2`$. Any product of two such shifts has positive overlap and is again in $UU^{-1}$. This subgroup contains $\lambda'$ and equals $`\mu_d`$. Summing the overlaps gives $`|U|^2\gt d|U|/2`$, so $`UU=\mu_d`$. The second bound uses (4). Now the overlaps of $`F_d`$ summed over all shifts total $`l_d^2`$, contradicting the strict lower bound on $UU$. This proves (5).

For labels $J\subseteq\mathbb Z/j$ and their rank $r(J)$ over $\mathbb Q(\gamma^j)$ we conclude

~~~math
              r(J)\ge\frac{l_j |J|}{j}
                     \left(1+\frac{1-|J|/j}{6}\right).              \tag{6}
~~~

Indeed use the [projection proof of the rank bound](equidistribution-of-predicted-positions-at-all-powers-of-bounded-measure.md#the-rank-of-a-set-of-rows) with (5). The projection onto the normalized character rows of $`F_j`$ has diagonal $`l_j/j`$ and principal rank $r(J)$ on $J$ by the embedding matrix. The matrix of squared entry magnitudes multiplied by $`j/l_j`$ is stochastic with eigenvalues $`|F_j\cap\lambda F_j|/l_j`$. The trace of the principal projection submatrix minus its square is therefore at least $`(l_j/j)|J|(1-|J|/j)/6`$. This trace is bounded above by the rank minus the trace of the principal submatrix, proving (6).

## Applying the periodic lattice estimate

For finite $V$ write $`E(V)=C_\gamma(V)-b|V|`$. We use the [lattice proof for periodic masks](covering-periodic-masks-by-translates-of-their-relations.md#a-bound-beyond-the-inverse-of-the-log-measure) at $\gamma$, with (4) and (6). **For every admissible modulus through $\mathcal Q(b)$, both tests in (1) and (2) on $V$ are bounded by $O(E(V)/b)$** whenever $b$ is sufficiently small, without a lower bound on $t$. Each divisor of an admissible modulus remains admissible. Here are the changes in constants to justify this application.

* In the [basis law (4)](equidistribution-of-predicted-positions-at-all-powers-of-bounded-measure.md#the-rank-of-a-set-of-rows) use denominator $12$ in place of $4$ for the perturbation. The greedy basis argument still works by (6). The [finite lattice bound (13)](equidistribution-of-predicted-positions-at-all-powers-of-bounded-measure.md#a-finite-inequality-for-integer-relations-at-any-stride) then has gain $`z_j/6`$.
* In the [full formal rank estimate (5)](covering-periodic-masks-by-translates-of-their-relations.md#the-formal-rank-of-an-optimizing-lattice), (6) gives factor $1/6$ in place of $1/2$. In the [progression proof (6)](covering-periodic-masks-by-translates-of-their-relations.md#progressions-and-fourier-coefficients) suppose the excess per period is below $lb/40$ for progression length $l$ at most half the modulus. Use finite cost per period at most $21lb/20$. This still contradicts the full formal rank bound, which would give excess at least $lb/12$. In the other case (4) supplies the same degree bound used there. The factor and height estimates apply unchanged with $b$ in place of $H$ and sufficiently small $c$ in $\mathcal Q(b)$.
* Thus the [periodic Fourier bound (8)](covering-periodic-masks-by-translates-of-their-relations.md#progressions-and-fourier-coefficients) holds with absolute constants. The [random covering argument](covering-periodic-masks-by-translates-of-their-relations.md#random-translates-of-the-mask-and-the-relations) only needs positive absolute factors in the preceding estimates. The [multiplicity levels (14)](covering-periodic-masks-by-translates-of-their-relations.md#arbitrary-sets-of-positions) give both tests by summing over the levels. For the Fourier test this uses the triangle inequality on the exponential sums of the levels.

These steps use the original height hypothesis only at $\alpha$. In particular $\gamma$ need not minimize log measure at its degree.

By (3),

~~~math
       \sum_{r,s} E(A_{rs})\le
           \frac{t}{1-C\exp(-c_0t)}
                      \big(f(A)-(1-C\exp(-c_0t))H|A|\big).           \tag{7}
~~~

This proves (1) and (2) since $b=tH$. The excess $E$ is nonnegative, translation invariant and submodular by the [lattice minimization argument](covering-periodic-masks-by-translates-of-their-relations.md#passing-to-the-cost-of-one-period). Thus it increases with interval length, since the increments are nonincreasing and a negative increment would violate nonnegativity at large lengths. Each $`F_{rs}`$ is an interval. Therefore

~~~math
          E(A_{rs}\cap I_{rs})\le E(A_{rs})+E(F_{rs})
~~~

by intersecting first with $`I_{rs}\cap F_{rs}`$ and dropping the union excess. Applying (7) to both sets proves the assertion for independent intervals.

## Many primes need no further splitting

Write $K=\mathbb Q(\alpha)$. For an odd prime $p$ we have $\mathbb Q(\alpha^p)=K$, since the degree loss divides $p$ and full loss would force the minimal polynomial of $\alpha$ to be a polynomial in $T^p$. Let $`a_p`$ be the exponent gcd of $\alpha^p$. We show that

~~~math
        a_p\mid p-1,\qquad \gcd(a_p,a_{p'})=1
                      \quad\text{for distinct odd primes }p,p'.      \tag{8}
~~~

For $`u=p a_p`$ the extension $K/\mathbb Q(\alpha^u)$ has degree $`a_p`$ by substitution. Put $`a=a_p`$ in this paragraph. The [tiling argument](comparing-shift-laws-for-a-unit-and-its-powers.md#tiling-the-roots-over-each-conjugate) gives a cyclic group of order $a$, with ratios $\sigma(\alpha)/\alpha$ generating $`\mu_M`$ for $a\mid M\mid pa$. The group fixes $`\mu_a`$ pointwise and acts faithfully on $`\mu_M`$ by the same argument used above for $\gamma$. If $a\gt1$, necessarily $M=pa$. Thus $a$ divides the order $\varphi(pa)/\varphi(a)$ of the kernel of restriction of automorphisms from $`\mu_{pa}`$ to $`\mu_a`$.

If $p\mid a$, this forces $a=p$. For a generator $\sigma$ of the group its ratio must then generate $`\mu_{p^2}`$ by the cocycle identity. If $\sigma$ acts by exponent $v$ on $`\mu_{p^2}`$, we have $v\equiv1\bmod p$. Since $\sigma^p=1$, the ratio raised to $1+v+\cdots+v^{p-1}$ equals one. Yet the exponent is $p\bmod p^2$ by binomial expansion and oddness of $p$. This is impossible, so $a\mid p-1$.

Every nonidentity element in this group has ratio of order divisible by $p$. Otherwise its ratio belongs to $`\mu_a`$ and is fixed by the whole group. The cocycle identity then makes the ratio set invariant under multiplication by this ratio, contradicting exponent gcd one at $\alpha$. Now take $p\lt p'$ and a common multiple $N$ of $`p a_p`$ and $`p'a_{p'}`$. Both groups embed as subgroups of the cyclic Galois group of $K/\mathbb Q(\alpha^N)$. A nonidentity element of their intersection would have ratio of order divisible by $p'$ and dividing $`p a_p`$, impossible. Their orders are therefore coprime, proving (8).

Each odd prime $p\le x$ with $`a_p\gt1`$ now uses a distinct prime divisor of $`a_p`$ at most $x/2$ for $x\ge4$, since $`a_p\mid p-1`$ and $p-1$ is even. Thus at most $\pi(x/2)$ such primes occur. By the prime number theorem there are $\gg T/\ln T$ primes $p$ with $`a_p=1`$ in $`[T,4T]`$ for every sufficiently large $T$, uniformly in $\alpha$.

## The larger cutoff for the original word

For all sufficiently large $T$ with $4TH$ sufficiently small we obtain

~~~math
 \boxed{\displaystyle
 H\max_{\substack{2\le q\le\mathcal Q(4TH)\\ v\not\equiv0\bmod q}}
          \left|\sum_{i\in A}\mathrm e(vi/q)\right|
                  \ll f(A)-(1-C\exp(-c_0T))H|A| .}                  \tag{9}
~~~

Indeed take two distinct primes as above in $`[T,4T]`$. For any tested frequency one of them has $pv\not\equiv0\bmod q$. Apply (1) with $m=p$, $e=a=1$ and frequency $pv/q$ on each row. Sum by the triangle inequality and use $\mathcal Q(pH)\ge\mathcal Q(4TH)$.

For each fixed $R\ge1$, taking $T$ a sufficiently large multiple of $\ln(1/H)$ depending on $R$ gives relative error $`O_R(H^R)`$ and permits every modulus up to

~~~math
         \boxed{\displaystyle
          q\le\exp\left(c_R H^{-1/3}\ln(1/H)^{2/3}\right).}          \tag{10}
~~~

The [missing classes and total variation theorem (1)](how-many-residue-classes-can-a-low-cost-binary-word-miss.md#the-bound-for-arbitrary-positions) also holds throughout (10). Use (9) in place of its Fourier estimate (2) and increase the coefficient of $H^R$ in the relative error if needed for the Gaussian truncation. The later cutoff use in [the bound on the number of large increments (9)](how-many-residue-classes-can-a-low-cost-binary-word-miss.md#leaving-a-prescribed-fraction-of-the-gaps) only requires $H\ln(2+qH)=o(1)$, which holds here. The same reasoning applies with error $o(1)$ through any cutoff satisfying $`\ln q_0=o(H^{-1/3}\ln(1/H))`$, by letting $T$ tend to infinity sufficiently slowly.

## Varying tests at the minimizing prime

If uniform growth fails, use the [retained dyadic indices and minimizing inputs](a-binary-count-at-growing-periods-by-averaging-over-prime-rows.md#local-equidistribution-at-the-retained-indices) with width $n$, prime multiplier $x$, and lift $\alpha$. Then $P$ agrees with the negative log largest binary atom at $x$ on subsets of $`F=[0,n)`$, and $P(F)\le nH+O(nH^{1+33/100})$.

Fix $K\gt0$ and take every $A\subseteq F$ with $`P(A)\le H|A|+K nH^{1+33/100}`$. For all strides of the theorem with $`t\ge C_1\ln(1/H)`$ for sufficiently large absolute $`C_1`$, all row intervals, and all separate choices of nonzero frequencies at admissible moduli $`2\le q_{rs}\le\mathcal Q(tH)`$,

~~~math
           \sum_{r,s}\left|
              \sum_{k\in A_{rs}\cap I_{rs}}\mathrm e(v_{rs} k/q_{rs})
                           \right|\ll_K nH^{33/100}.                 \tag{11}
~~~

This follows directly from (1). For example, write $L=\ln(1/H)$ and fix $D\gt0$. One may use any admissible moduli up to $H^{-D}$ simultaneously in (11) throughout

~~~math
          C_1 L\le t\le c_D H^{-1}\left(\frac{\ln L}{L}\right)^3
~~~

by choosing $`c_D`$ sufficiently small in the definition of this range. At $t$ of order $L$ the moduli may reach (10) with a suitable constant. On the positive proportion of prime strides above, these are tests on the original unsplit rows. This constrains the distributions of positions under slow growth. A positive lower bound on the full binary rate remains open.
