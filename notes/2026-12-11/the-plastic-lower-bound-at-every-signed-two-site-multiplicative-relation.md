# The plastic-number lower bound for a signed two-site multiplicative relation

Let $`\theta=1.324717957\ldots`$ be the real root of $`T^3-T-1`$. Let $`\alpha`$ be a nontorsion algebraic unit and $`j\ge1`$ an integer. Suppose that, for $`\varepsilon\in\{1,-1\}`$ and integers $`u,v`$ with $`(u,v)\ne(0,0)`$,

```math
                  \alpha^u(1+\varepsilon\alpha^j)^v\in\{1,-1\}.          \tag{1}
```

For every width $`n\ge1`$, the ordinary binary sums of $`1,\alpha,\ldots,\alpha^{n-1}`$ satisfy

```math
                |S_n(\alpha)|\ge\theta^n.                               \tag{2}
```

The bound is uniform in $`j`$, both exponents, and their common divisor. At $`\alpha=\theta`$, $`j=1`$, one has $`1+\alpha=\alpha^3`$ and $`\lim_n n^{-1}\ln |S_n(\alpha)|=\ln\theta`$. Thus the exponent of (2) is sharp. [Trinomial support theorem and equality at the plastic number](../../solved-conjectures/research/lehmer-mahler-measure/why-signed-trinomials-attain-the-mahler-rate-for-binary-sums.md)

## A coefficient bound over a cyclotomic subfield

Write $`K=\mathbb Q(\alpha)`$. Suppose that a nonreal root of unity $`\zeta`$ belongs to $`K`$, and put $`E=\mathbb Q(\zeta)`$, $`f=[E:\mathbb Q]\ge2`$. Let $`P`$ be the degree-$`d`$ monic minimal polynomial of $`\alpha`$ over $`E`$, with constant coefficient $`c`$. Its coefficients are algebraic integers and $`c`$ is a unit, as follows from the relative norm. Complex conjugation on $`E`$ commutes with all its embeddings. For an embedding $`\sigma:E\hookrightarrow\mathbb C`$, let $`M_\sigma=M(P^\sigma)`$; their product is $`M(\alpha)`$.

If $`c`$ is nontorsion then $`\nu=c\bar c`$ is a totally positive unit different from one, by Kronecker's theorem. At a positive real number $`t`$ one has
```math
            |1-t|\sqrt t\le \frac{2}{3\sqrt3}\max(1,t)^2.
```
For $`t\le1`$ this follows by maximizing $`(1-t)\sqrt t`$. For $`t\ge1`$ substitute $`1/t`$. Multiply over all embeddings at $`t=\sigma(\nu)=|\sigma(c)|^2`$. The left side is at least one since $`N(\nu)=1`$ and $`N(1-\nu)`$ is a nonzero integer. In terms of the absolute logarithmic Weil height $`h`$, we get $`h(\nu)\ge\tfrac12\ln(3\sqrt3/2)`$ and $`h(\nu)=2h(c)`$. Since $`M_\sigma\ge\max(1,|\sigma(c)|)`$,

```math
            M(\alpha)\ge (3\sqrt3/2)^{f/4}\gt 3/2 .                     \tag{3}
```

If $`c`$ is torsion, put $`P^\sharp(T)=cT^d\overline{P}(1/T)`$. This is monic and has the same constant term $`c`$. If $`P^\sharp\ne P`$, let $`D`$ be the first nonzero coefficient in $`P-P^\sharp`$, at some degree $`l\ge1`$. For each embedding we have $`|(P^\sharp)^\sigma|=|P^\sigma|`$ on the unit circle. Construct $`O_\sigma`$ by writing $`P^\sigma(T)=\prod_i(T-z_i)`$ and replacing every factor with $`|z_i|\lt1`$ by $`1-\bar z_i T`$. Choose a unimodular constant giving $`O_\sigma(0)=M_\sigma`$. Then $`|O_\sigma|=|P^\sigma|`$ on the unit circle, and $`O_\sigma`$ has no zero in the open disk. The quotients $`U=P^\sigma/O_\sigma`$ and $`V=(P^\sharp)^\sigma/O_\sigma`$ are analytic in the disk and bounded there by one. Common roots on its boundary cancel with their full multiplicities. We have $`U(0)=V(0)=\sigma(c)/M_\sigma`$.

For any such disk function $`U`$, its Taylor coefficient satisfies $`|[T^l]U|\le1-|U(0)|^2`$. Indeed average its rotations by the $`l`$th roots of unity to obtain $`H(T^l)`$, then apply Schwarz–Pick at zero to $`H`$. The coefficient of $`U-V`$ at the first difference is $`\sigma(D)/M_\sigma`$, giving
```math
           |\sigma(D)|\le 2(M_\sigma-M_\sigma^{-1}).
```
Each $`M_\sigma>1`$ since $`D\ne0`$. Use $`|N(D)|\ge1`$ and concavity of $`t\mapsto\ln(2\sinh t)`$ on $`t>0`$ to take geometric means of the right sides. With $`Y=M(\alpha)^{1/f}`$ this gives $`1\le2(Y-Y^{-1})`$. Consequently
```math
              M(\alpha)\ge\left(\frac{1+\sqrt{17}}4\right)^f
                    \gt 3/2.                                            \tag{4}
```

In particular (3) or (4) holds whenever $`\alpha`$ is nonreciprocal. Indeed $`P=P^\sharp`$ would make $`1/\bar\alpha`$ a rational conjugate of $`\alpha`$, and conjugating once more would give $`1/\alpha`$ as a rational conjugate.

## The reciprocal case

The element $`B=1+\varepsilon\alpha^j`$ is nonzero, as $`\alpha`$ is nontorsion. We have $`v\ne0`$, since $`\alpha^u=\pm1`$ would force $`u=0`$. It follows that $`B`$ is an algebraic unit: a nonzero integral power of $`B`$ or its inverse is a unit by (1).

If $`1/\alpha`$ is a conjugate, it defines a rational automorphism $`\tau`$ of $`K`$ sending $`\alpha`$ to $`1/\alpha`$. Then $`\tau(B)=\varepsilon\alpha^{-j}B`$. Comparing the two sides of (1) under this automorphism gives $`\alpha^{2u+jv}=\varepsilon^v`$, hence $`2u+jv=0`$. The element
```math
            \zeta=\frac{B^2}{\alpha^j}
                 =\alpha^j+\alpha^{-j}+2\varepsilon
```
satisfies $`\zeta^v=1`$ and $`\tau(\zeta)=\zeta`$.

If $`\zeta`$ is nonreal, use $`E=\mathbb Q(\zeta)`$ in the coefficient bound. The automorphism $`\tau`$ fixes $`E`$, so $`P(\alpha^{-1})=0`$. If $`c`$ is torsion and $`P=P^\sharp`$, then $`\overline P(\alpha^{-1})=0`$ as well. Monicity and irreducibility over $`E`$ give $`P=\overline P`$. It would follow that $`P`$ is defined over $`E^+`$, the maximal real subfield of $`E`$. This is impossible because $`[K:E^+]=2d`$ and $`K=E^+(\alpha)`$. We again obtain $`M(\alpha)>3/2`$.

If $`\zeta=\pm1`$, put $`z=\alpha^j`$. Its trace $`z+z^{-1}=\zeta-2\varepsilon`$ belongs to $`\{-3,-1,1,3\}`$. The middle two values force torsion, so $`z`$ is a real quadratic unit with trace $`3`$ or $`-3`$. For $`L=\mathbb Q(z)`$, $`e=[K:L]`$ and $`w=N_{K/L}(\alpha)`$, one has $`w^j=z^e`$. Thus $`w`$ is a nontorsion real quadratic unit, and $`\ln M(\alpha)=2e h(\alpha)=2h(w)=\ln M(w)`$. Such a unit satisfies $`M(w)\ge(1+\sqrt5)/2`$, by taking its integral trace and norm $`\pm1`$. This is again greater than $`3/2`$.

## Reduction to a signed trinomial in the remaining case

We can therefore assume $`\alpha`$ is nonreciprocal. Put $`g=\gcd(|u|,|v|)`$, $`a=u/g`$, $`b=v/g`$. Then $`\xi=\alpha^a B^b`$ is a root of unity. If it is nonreal, the coefficient bound has already given $`M(\alpha)>3/2`$. Otherwise $`\xi=\pm1`$. Choose integers $`r,s`$ with $`br-as=1`$ and put $`\gamma=\alpha^rB^s`$. We have
```math
           \alpha=\xi^{-s}\gamma^b,\qquad
           1+\varepsilon\alpha^j=\xi^r\gamma^{-a}.
```
The unit $`\gamma`$ is nontorsion since $`b\ne0`$ and $`\alpha`$ is nontorsion. The three exponents $`0,jb,-a`$ in the resulting signed relation are distinct. Indeed $`jb\ne0`$. If $`a=0`$, then $`1+\varepsilon\alpha^j=\pm1`$, forcing $`\alpha^j`$ to be zero or a rational integer of absolute value two. If $`-a=jb`$, combining the two signed terms gives a unit times an integer in $`\{0,-2,2\}`$ equal to one. Both alternatives are impossible. Clearing the Laurent monomial now exhibits $`\gamma`$ as a nontorsion root of a signed trinomial.

At this root the signed trinomial theorem and Smyth's bound give $`|S_{|b|n}(\gamma)|\ge M(\gamma)^{|b|n}\ge\theta^{|b|n}`$. Split a binary word of that length into its $`|b|`$ residue classes of positions modulo $`|b|`$. Each contributes a scalar times a length-$`n`$ binary sum at $`\gamma^{|b|}`$. Consequently $`|S_n(\gamma^{|b|})|^{|b|}\ge |S_{|b|n}(\gamma)|`$. Reversing the sites handles $`b<0`$. Changing the sign of a multiplier preserves cardinality by complementing the bits at odd sites and translating. Thus $`|S_n(\alpha)|\ge\theta^n`$ in this case. [Trinomial theorem, including the finite-width inequality](../../solved-conjectures/research/lehmer-mahler-measure/why-signed-trinomials-attain-the-mahler-rate-for-binary-sums.md) · [Smyth's nonreciprocal minimum](https://doi.org/10.1112/blms/3.2.169)

In all other cases we found $`M(\alpha)>3/2`$. The finite native atom bound gives $`|S_n(\alpha)|\ge\exp(nI(\ln M(\alpha)))`$, with
```math
         I(\ln M)=\sum_{k\ge1}
                     \frac{(1-M^{-2})^k}{2k(2k-1)} .
```
At $`M=3/2`$ the first two terms give $`295/972>47/162\ge\ln(4/3)>\ln\theta`$. The middle inequality follows from the first three terms of the alternating logarithm series at $`1/3`$. This completes (2). [Finite native atom estimate](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

## The sharp ordinary support bound on a density-one set of primes

Let $`p`$ be prime, $`n=\lfloor\log_2p\rfloor`$, and let $`S_n(x)\subseteq\mathbb F_p`$ denote the same binary word set at a nonzero residue $`x`$. There are an absolute $`A>0`$ and a set of primes of relative natural density one with the following property at every sufficiently large prime in the set. Suppose $`\mathop{\rm ord}_p(x)>n^2`$. For any $`j\ge1`$, signs $`\varepsilon,\eta`$, and $`(u,v)\ne(0,0)`$, a relation
```math
   x^u(1+\varepsilon x^j)^v=\eta,\qquad
   j(1+|u|)(1+|v|)(1+|u|+j|v|)
        \le p\exp\!\left(-A\frac{\ln p}{\ln\ln p}\right)                \tag{5}
```
implies $`|S_n(x)|\ge\theta^n`$. A factor with exponent zero is omitted; every negative power in (5) requires its base to be nonzero. The prime set is simultaneous for all these parameters. At $`j=1`$ it gives the sharp ordinary support exponent $`\log_2\theta`$ whenever $`|u|,|v|\le p^{1/3-\epsilon}`$ for fixed $`\epsilon>0`$. The plastic-number reductions attain that exponent on a set of primes of density $`2/3`$ after a density-zero deletion. [Root-prime density and matching upper bound](short-multiplicative-relations-between-two-bit-sums-force-ordinary-binary-growth.md#an-explicit-exponent-for-a-relation-between-the-first-two-sums)

To see why the original word count transfers, fix $`\delta=9/20`$, a dyad $`X\lt p\le2X`$, and $`L=\ln X`$. There are at most two widths on the dyad. For $`|S_n(x)|\le p^\delta`$ the fair collision probability is at least $`p^{-\delta}`$. Except for $`X^{2\delta+o(1)}`$ pairs, the averaged collision estimate supplies a monic irreducible algebraic unit polynomial $`P`$ of degree below $`n`$ with $`P(x)=0\bmod p`$ and native fair collision probability at least $`(2X)^{-\delta}/2`$. The order bound excludes cyclotomic factors, since $`\varphi(t)\gg t/\ln\ln(3t)`$ and a cyclotomic polynomial marked at $`x`$ has index divisible by the order of $`x`$. The native Gaussian estimate bounds $`M(P)`$ by an absolute constant here. The bounded-measure census therefore provides a list of at most $`\exp(C_0L/\ln L)`$ polynomials for both widths, for an absolute $`C_0`$. [Averaged collision lift](../../solved-conjectures/research/lehmer-mahler-measure/an-averaged-resultant-bound-for-full-length-prime-field-collisions.md) · [Binary collision estimate and its application](a-subexponential-count-of-bounded-mahler-polynomials-and-slow-prime-field-multipliers.md#apply-the-count-to-a-single-cyclic-group) · [Bounded-measure census](counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md)

At each of the two widths choose one binary word per distinct native value at each label, and draw two of these representatives uniformly and independently. A distinct pair gives a nonzero native difference with log absolute norm $`O((\deg P)\ln n+n\ln M(P))=O(L\ln L)`$. It can coincide after reduction at only $`O(\ln L)`$ dyadic primes, with at most $`n`$ possible marked residues at each prime. Averaging shows that, for a label and width, the sum over all marked pairs of the collision probability in excess of the native contribution $`1/|S_n(\alpha)|`$ is at most $`O(n\ln L)`$, where $`\alpha`$ is a root of $`P`$. If $`|S_n(x)|\le p^\delta`$ and $`|S_n(\alpha)|>2p^\delta`$, the excess at this pair is at least $`p^{-\delta}/2`$. Thus after excluding $`X^{\delta+o(1)}`$ further primes, every contributing label has $`|S_n(\alpha)|\le2(2X)^\delta`$. For every label and width below this native cutoff, compare all its pairs of representatives. Their norms discard at most $`X^{2\delta+o(1)}`$ primes across the list. At every remaining small-support mark the modular and native partitions of all words agree, and $`|S_n(x)|=|S_n(\alpha)|`$. [Representative sieve and exact partitions](../../solved-conjectures/research/lehmer-mahler-measure/counting-small-binary-supports-at-a-fixed-positive-exponent.md#exact-partitions-and-a-disjoint-union-of-reduced-root-sets)

For the signed relation, let $`u_+=\max(u,0)`$, $`u_-=\max(-u,0)`$ and similarly for $`v`$. Clear denominators to get
```math
 G(T)=T^{u_+}(1+\varepsilon T^j)^{v_+}
           -\eta T^{u_-}(1+\varepsilon T^j)^{v_-}.
```
This is nonzero. When $`v\ne0`$ a complex zero of $`1+\varepsilon T^j`$ is nonzero and occurs in just one term. When $`v=0`$ the exponents on $`T`$ differ. Its one-norm is at most $`2^{1+|v|}`$ and its degree is at most $`|u|+j|v|`$. For each label with $`G(\alpha)\ne0`$ the absolute norm of $`G(\alpha)`$ thus has logarithm at most
```math
 d(1+|v|)\ln2+(|u|+j|v|)\ln M(P),\qquad d=\deg P .
```
A prime where the label and the relation meet divides this integer. It follows that each label and test costs $`O(1+|u|+j|v|)`$ dyadic primes.

Fix a cost cap $`V\le2X`$. Group $`j,1+|u|,1+|v|,1+|u|+j|v|`$ separately into dyadic bins with upper endpoints $`J,U,B,D`$. There are $`O((1+L)^4)`$ choices of bins. A box contains at most $`O(JUB)`$ tests, including all signs, and each test costs at most $`O(D)`$ primes per label. A box containing a tuple of cost at most $`V`$ satisfies $`JUBD\le16V`$. The total count of exceptional primes across all labels and tuples is therefore at most
```math
             O\!\left(V(1+L)^4\exp(C_0L/\ln L)\right).
```
Choose $`V=X\exp(-(C_0+2)L/\ln L)`$ so this count is $`o(X/L)`$, and take a larger absolute $`A`$ in (5) to pass from $`X`$ to $`p`$. At each surviving mark any admissible relation must hold at the algebraic root. It gives (2), and the exact partition transfers that inequality to $`x`$. The excluded prime counts for the partition also satisfy $`X^{2\delta+o(1)}=o(X/L)`$. Finally, if $`|S_n(x)|>p^\delta`$, the conclusion holds since $`\theta\lt4/3\lt 2^{9/20}`$. Summing over successive dyads proves the relative-density-one assertion.
