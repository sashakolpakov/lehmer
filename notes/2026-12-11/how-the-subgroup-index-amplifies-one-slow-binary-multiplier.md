# How the subgroup index amplifies one slow binary multiplier

Let $`x\in\mathbb F_p^\times`$ have order $`q`$ and subgroup index $`I=(p-1)/q`$. For a positive integer $`J`$ let $`\mathcal C_J(x)`$ consist of all $`y\in\mathbb F_p^\times`$ for which there exist positive integers $`A,B`$ satisfying

```math
           y^A=x^{\pm B},\qquad A\lceil B/A\rceil\le J .
```

For $`q>2J^2`$ the exact count in the full multiplicative group is

```math
       |\mathcal C_J(x)|=2\sum_{j=1}^J j\gcd(j,I).                      \tag{1}
```

Exactly $`2j\gcd(j,I)`$ new multipliers appear at budget $`j`$. Each has order at least $`q/j`$. At every width $`n\ge1`$ let $`K_n(z)`$ denote the number of distinct binary sums on $`1,z,\ldots,z^{n-1}`$. Each new multiplier satisfies $`K_n(y)\le K_n(x)^j`$. This controls the ordinary word at the same width and the same prime.

In particular, a primitive multiplier yields exactly $`J(J+1)`$ certified multipliers. At the other extreme, if $`\mathrm{lcm}(1,\ldots,J)\mid I`$, the number is exactly $`J(J+1)(2J+1)/3`$. For each fixed $`J`$ this upper endpoint occurs at arbitrarily large primes with unbounded original order. Take primes congruent to one modulo the least common multiple and raise a primitive root to that exponent. The number of additional multipliers outside the original subgroup is $`2\sum_{j\le J}j(\gcd(j,I)-1)`$, by applying the same argument in the cyclic group of order $`q`$. [Earlier count within the original subgroup](../../solved-conjectures/research/lehmer-mahler-measure/how-many-powers-of-one-multiplier-inherit-small-binary-support.md#counting-the-exponents-on-the-order-cycle)

## Counting each signed rational exponent once

Fix a sign and write $`B/A=b/a`$ in lowest positive terms. For such a slope a mark $`y`$ occurs precisely when $`y^a/x^{\pm b}`$ has finite order $`e`$ with $`ea\lceil b/a\rceil\le J`$. This is the minimum cost for the given slope. Distinct signed slopes have disjoint sets of marks in this range. Two certificates at the same mark give $`q\mid (\pm BA'\mp B'A)`$, with absolute value at most $`2J^2`$. Our hypothesis forces equality of the signed rational numbers.

Let $`c(a,e)`$ count the marks at one reduced slope for which the quotient has order exactly $`e`$. This count is independent of $`b`$ coprime to $`a`$ and of the sign. To see this, the count for order dividing $`u`$ asks for $`y^{au}=x^{\pm bu}`$. Choose a primitive element $`g`$ with $`x=g^I`$. Such an element exists since a unit modulo $`q`$ can be lifted to a unit modulo $`p-1`$ by the Chinese remainder theorem. Set $`G=\gcd(au,p-1)`$. The last equation has exactly $`G`$ solutions if $`G\mid Ibu`$ and none otherwise. This condition is equivalent to $`a\mid Ib(au/G)`$, hence to $`a\mid I(au/G)`$. Möbius inversion in $`u`$ gives the claimed independence.

For fixed $`a,e`$ there are $`\varphi(a)\lfloor J/(ae)\rfloor`$ possible positive numerators $`b`$, by grouping the allowed integers into complete blocks of length $`a`$. The newly counted positive slopes and marks at budget $`j`$ therefore number

```math
                \sum_{a\mid j}\varphi(a)\sum_{e\mid j/a}c(a,e).
```

In the inner sum take $`G=\gcd(j,p-1)`$ and $`u=j/a`$ in the preceding equation. It is $`G`$ if $`a\mid Ij/G`$, and zero otherwise. Summing the totients gives $`G\gcd(j,Ij/G)=j\gcd(G,I)=j\gcd(j,I)`$. Doubling for the two signs proves (1).

## Support and entropy at every terminal mark

Partition the word at $`y`$ by position modulo $`A`$. Each of the at most $`A`$ nonempty classes gives a scalar multiple of a binary sum on a stride $`B`$ in the powers of $`x`$, with reversal for the negative sign. If $`B\le A`$ this list fits into one interval of $`n`$ consecutive powers. If $`B\ge A`$ it fits into at most $`\lceil B/A\rceil`$ such intervals, since its span in sites is at most $`1+B\lfloor(n-1)/A\rfloor\le Bn/A`$. Each occupied subset of an interval represents at most $`K_n(x)`$ choices. Multiplying over all parts gives the asserted support bound. Since the order of $`y^A`$ is $`q/\gcd(q,B)`$, one has $`\mathrm{ord}(y)\ge q/B\ge q/j`$.

The same multiplication of costs holds for the negative logarithm of the largest fair binary atom, the negative logarithm of the collision probability, and the Shannon entropy. Deleting independent bits from the word does not increase any of these costs. Adding the independent parts costs at most the sum of their separate costs. For collisions, agreement on every part suffices. For the largest atom, select the most probable value on each part.

## Converting an aggregate multiplier count into a prime count

Let $`\mathcal P`$ be any finite set of primes and let $`u_p\ge0`$ and $`q_p>2J^2`$ be prescribed at each prime. Use any of the four costs just proved, including $`H_p(z)=\ln K_{n_p}(z)`$ at any prescribed width $`n_p`$. Count the pairs $`(p,y)`$ with $`p\in\mathcal P`$, $`\mathrm{ord}(y)\ge q_p/J`$, and $`H_p(y)\le Ju_p`$, and call this total $`T`$. At each prime let $`\mathcal B_p`$ consist of marks $`x`$ of order at least $`q_p`$ and cost at most $`u_p`$. With an empty maximum interpreted as zero, (1) gives

```math
 \sum_{p\in\mathcal P}\max_{x\in\mathcal B_p}
      2\sum_{j\le J} j\gcd\!\left(j,\frac{p-1}{\mathrm{ord}(x)}\right)
          \le T.                                                        \tag{2}
```

For instance, among these primes the number with a slow seed of index divisible by $`\mathrm{lcm}(1,\ldots,J)`$ is at most $`3T/[J(J+1)(2J+1)]`$. Without an index restriction the analogous denominator is $`J(J+1)`$. A seed of order just above $`p^{1/3}`$ guarantees terminal orders above $`p^{1/3}/J`$. For the terminal marks all to exceed $`p^{1/3}`$, it suffices to start above $`Jp^{1/3}`$. Formula (2) still requires an upper bound on the aggregate number of pairs to give a scarcity estimate for exceptional primes.

## Transferring one observed small support to other primes

Take a single sufficiently large prime $`p`$, put $`n=\lfloor\log_2p\rfloor`$, and suppose $`x`$ has order at least $`\kappa n`$ for a fixed $`\kappa>0`$. Let $`h=n^{-1}\ln K_n(x)`$ be sufficiently small and $`b=\ln(1/h)`$. Put $`F(b)=b^{3/2}/\sqrt{\ln b}`$. There is a fixed monic irreducible polynomial $`P`$ of a nontorsion unit, marked at this very $`x`$, of degree

```math
       d\le C_\kappa nh/F(b).
```

For a complex root $`\alpha`$ of $`P`$, let $`\widehat h=n^{-1}\ln K_n(\alpha)`$. There are absolute positive constants such that

```math
          h\le\widehat h\le h+C\exp(-c/h).                              \tag{3}
```

Fix any function $`\omega(\ell)\to\infty`$ along the primes. At every prime $`\ell`$ with a scalar root of $`P`$, outside a set of relative density zero among all primes, there are at least $`(\ln\ell)/\omega(\ell)`$ distinct $`z\in\mathbb F_\ell^\times`$ with

```math
  \mathrm{ord}_\ell(z)>\ell^{1/3},\qquad
  \frac{\ln K_{n_\ell}(z)}{n_\ell}\le\widehat h,\qquad
                         n_\ell=\lfloor\log_2\ell\rfloor .              \tag{4}
```

The lower relative density of primes satisfying (4) is at least the density of the root primes of this specific polynomial. In particular it is at least $`1/d\ge F(b)/(C_\kappa nh)`$. The witness prime is fixed before the future primes grow. The threshold from which (4) holds may depend on that witness and on $`\omega`$.

The marked-factor theorem gives the asserted degree bound since the original peak exponent is at most $`nh`$. Its collision construction at width $`n+1`$ has lattice slope $`w_0\gg 1/h`$, as the collision cost at width $`n+1`$ is at most $`\ln(2K_n(x))`$. Project the first $`n`$ sites at the plateau. A modular binary fiber has at most $`\exp[Cn(1+w_0)e^{-2w_0}]`$ distinct projections, and equal projections have identical native value at $`\alpha`$. Summing over the $`K_n(x)`$ fibers gives (3). Reduction of native sums gives its lower bound. When $`\sqrt n<e^{w_0}`$, every modular binary difference projects to zero, because its length is at most $`\sqrt n`$ and every nonzero projected relation has length above $`e^{w_0}`$. In that case $`\widehat h=h`$. [Uniform degree bound (2)](how-many-high-order-multipliers-have-a-small-binary-set-at-one-prime.md#the-degree-and-height-of-a-factor-at-a-slow-multiplier) · [Counting projected values in a single fiber](../../solved-conjectures/research/lehmer-mahler-measure/what-many-simultaneous-power-relations-cost-in-one-binary-word.md#bounding-codimension-from-the-word-itself)

There is a strict margin at twice the observed native width. Indeed $`K_n(\alpha)<2^n`$ by (3) for small $`h`$. Trim a nonzero signed binary relation at these sites so that its constant coefficient is nonzero, and multiply it by $`X^{n-1}`$. This is a collision in width $`2n`$ between two pairs of length-$`n`$ endpoints whose first endpoints differ by $`\pm\alpha^{n-1}\ne0`$. Consequently $`K_{2n}(\alpha)\le K_n(\alpha)^2-1`$, so $`h'=(2n)^{-1}\ln K_{2n}(\alpha)<\widehat h`$.

If $`x_\ell`$ is any root of $`P`$ and $`z^a=x_\ell`$, split the $`n_\ell`$ sites into residue classes modulo $`a`$. Tile each class into intervals of length at most $`2n`$ at $`x_\ell`$. Each interval has at most $`K_{2n}(\alpha)`$ endpoints. Thus $`\ln K_{n_\ell}(z)\le(n_\ell+2na)h'`$. Fix a positive $`\lambda`$ so small that $`(1+2n\lambda)h'\le\widehat h`$. Every exponent $`a\le B_\ell=\lfloor\lambda n_\ell\rfloor`$ coprime to $`\ell-1`$ gives a unique such root in the prime field.

Outside a density-zero set of primes, every root of $`P`$ has order exceeding $`\ell^{2/5}`$. In a dyad $`X<\ell\le2X`$, every exception divides the nonzero product of the norms of $`\alpha^j-1`$ for $`j\le(2X)^{2/5}`$. Its logarithm is $`O_P(X^{4/5})`$. For a fixed $`x_\ell`$ of this order the roots indexed by different $`a\le B_\ell`$ are distinct. A repetition would make the order of the same root divide their nonzero difference, whereas that order is at least the order of $`x_\ell`$.

Finally, fix $`Z\ge2`$ and write $`V_Z=\prod_{r\le Z}(1-1/r)`$ over primes. A fixed sieve removes all primes at most $`Z`$ from the possible indices, leaving $`B_\ell V_Z+O_Z(1)`$ choices. Larger primes $`r\mid\ell-1`$ remove at most $`B_\ell\sum_{r\mid\ell-1,\ r>Z}1/r`$ more. The upper dyadic prime mean of this reciprocal sum is $`O(1/Z)`$ by Brun–Titchmarsh up to $`\sqrt X`$ and direct counting above it. Outside upper relative density $`O(1/(ZV_Z))`$ at least $`B_\ell V_Z/2-O_Z(1)`$ indices survive. This exceeds $`(\ln\ell)/\omega(\ell)`$ for every sufficiently large $`\ell`$ with $`Z`$ fixed. Let $`Z\to\infty`$, using $`V_Z\gg1/\ln(2Z)`$, to get the density-zero exclusion. Chebotarev identifies the root-prime density with the fixed-point proportion in the transitive action on the $`d`$ roots of $`P`$. The mean number of fixed points is one, and any group element fixes at most $`d`$. This gives the claimed lower bound. [Reciprocal prime-divisor estimate used for power preimages](../../solved-conjectures/research/lehmer-mahler-measure/how-many-exceptional-multipliers-come-from-power-preimages.md#the-average-number-of-preimages)

## Preserving the finite native threshold in the stable power field

Let $`L=\mathbb Q(\alpha)`$. Take $`u`$ divisible by the orders of all roots of unity occurring as ratios of conjugates of $`\alpha`$, and put $`K=\mathbb Q(\alpha^u)`$, $`D=[K:\mathbb Q]`$ and $`e=[L:K]`$. Every positive power of $`\alpha^u`$ generates $`K`$. The relative norm $`\beta=N_{L/K}(\alpha)`$ has the form $`\zeta\alpha^e`$ for a root of unity $`\zeta`$. It has degree $`D`$ and log Mahler measure $`H=\ln M(\alpha)`$. [Stable power field and norm identity](../../solved-conjectures/research/lehmer-mahler-measure/how-binary-occupancy-in-one-interval-controls-mahler-measure.md#congruences-between-powers-and-their-binary-zonotopes)

Suppose $`\alpha^e\in K`$ and take $`\gamma=\alpha^e`$. Every positive power $`\gamma^v`$ generates $`K`$, since $`(\gamma^v)^u=(\alpha^u)^{ev}`$ does. In particular $`\ln M(\gamma)=H`$. This hypothesis holds whenever $`\alpha`$ has a real embedding. At that embedding both $`\beta`$ and $`\alpha^e`$ are real, so their quotient $`\zeta`$ is $`1`$ or $`-1`$.

For each $`0\le r<e`$ let $`j_r`$ count the indices $`i<n`$ congruent to $`r`$ modulo $`e`$, and put $`K_0(\gamma)=1`$. The elements $`1,\alpha,\ldots,\alpha^{e-1}`$ form a basis of $`L`$ over $`K`$. Grouping the original powers by these classes yields the exact identity

```math
             K_n(\alpha)=\prod_{r=0}^{e-1}K_{j_r}(\gamma).              \tag{5}
```

Consequently some positive $`j=j_r`$ has $`j^{-1}\ln K_j(\gamma)\le\widehat h<\ln2`$. There is a native binary collision at this width. Translating it across a block boundary as above gives $`K_{2j}(\gamma)\le K_j(\gamma)^2-1`$, hence $`h''=(2j)^{-1}\ln K_{2j}(\gamma)<\widehat h`$. Choose $`\lambda>0`$ with $`(1+2j\lambda)h''\le\widehat h`$. The tiling proof of (4) now applies at all scalar root primes of the minimal polynomial of $`\gamma`$, with every denominator $`a\le\lambda n_\ell`$ coprime to $`\ell-1`$. Thus the threshold in (4) is still exactly $`\widehat h`$. The root-prime density $`\Delta_\gamma`$ now has the stronger lower bound

```math
        \Delta_\gamma\ge\max\{D^{-1},(2+C H^2(\ln(3D))^{26})^{-1}\}.
```

For every fixed $`0<\theta<1`$, a set of primes of lower relative density at least $`(1-\theta)\Delta_\gamma`$ gives at least $`c\lambda n_\ell/\ln(2+\ln(2/(\theta\Delta_\gamma)))`$ such marks, by the coprime-exponent estimate. The coefficient $`\lambda`$ here uses the measured finite native margin. [Density from pairs of conjugates](how-often-a-slow-binary-sum-at-one-prime-forces-many-at-other-primes.md#the-density-from-pairs-of-conjugates) · [Coprime-exponent estimate](how-often-a-slow-binary-sum-at-one-prime-forces-many-at-other-primes.md#how-many-exponents-are-coprime-to-the-order-of-the-prime-field)

There is a second case in which the original modular threshold $`h`$ itself is available. Suppose $`\beta=\xi\eta^k`$ for a root of unity $`\xi\in K`$, a unit $`\eta\in K`$ and an integer $`k\ge2`$. One may take $`\eta`$ primitive on this line in the group of units modulo roots of unity. Every positive power of $`\eta`$ generates $`K`$, because after raising to a multiple of the order of $`\xi`$ it contains a positive power of $`\beta`$. Its log Mahler measure is $`H_\eta=H/k`$. The native rate recovery from (3) gives $`H\le h+C_\kappa\exp(-c_\kappa/h)`$, so for sufficiently small $`h`$ one has $`H_\eta+h/4<h`$.

The native box bound $`K_j(\eta)\le(C(j+1))^D e^{j H_\eta}`$ gives $`K_j(\eta)\le e^{hj}`$ for all $`j\ge J_0=\lceil C'(D/h)\ln(2+D/h)\rceil`$. At each scalar root of this source use all coprime denominators $`a\le n_\ell/(2J_0)`$. Every lane then contains at least $`J_0`$ sites and has the required exponent $`h`$. The density and multiplicity statement just proved applies with $`\lambda=1/(2J_0)`$, with $`H_\eta`$ in the root-density bound, and with the actual observed rate $`h`$ in (4). [Native rate recovery](how-often-a-slow-binary-sum-at-one-prime-forces-many-at-other-primes.md#passing-from-the-observed-support-to-a-polynomial-of-controlled-measure) · [Native box bound and lane count](how-often-a-slow-binary-sum-at-one-prime-forces-many-at-other-primes.md#distinct-multipliers-at-each-target-prime)
