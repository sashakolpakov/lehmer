# How many small ramified fields represent residues at one prime?

At a prime $`p`$ call a multiplier eligible if its order in $`\mathbb F_p^\times`$ is at least $`(\log_2p)^2`$. A witness for $`x`$ is a unit $`\theta`$ in the field $`K=\mathbb Q(\theta)`$ with residue $`x`$ at a ramified prime of residue degree one over $`p`$. Fix constants $`C,B>0`$, and require $`n=[K:\mathbb Q]\le C\log p`$ and $`M(\theta)\le(\log p)^B`$. Put $`L=\log\log p`$.

**Unconditionally, appropriate absolute budgets give at least $`\gg p/L^7`$ pairwise nonisomorphic witness fields at each sufficiently large prime.** Each such field is nongalois, and its normal closure has degree at least $`\exp(c_{C,B}\log p/L)`$. There are two further equivalent formulations of Lehmer's conjecture. One may allow $`O(\log p/\log\log p)`$ exceptional eligible residues at every prime outside a density-zero set. Alternatively, one may test one computable multiplier at each of those primes. The budgets in these equivalences are fixed absolute constants. [The ramified-unit criterion and its unconditional exceptions](prescribing-a-ramified-residue-with-a-small-mahler-primitive-element.md).

## Counting units from one field

Suppose $`K`$ has a witness in the fixed budget. Mahler's discriminant bound gives

```math
  1\le v_p(\Delta_K)\le
  \frac{n\log n+2(n-1)\log M(\theta)}{\log p}\ll_{C,B}L.
```

In particular $`n\gg_{C,B}\log p/L`$. All ramification over $`p`$ is tame because $`p>n`$. Each ramified prime contributes at least one to the discriminant exponent. For a Galois field with ramification index $`e\ge2`$ the exponent would be $`n(1-1/e)\ge n/2`$.

Consider every unit $`\gamma\in K`$ with $`\log M(\gamma)\le BL`$ whose own field $`\mathbb Q(\gamma)`$ ramifies at $`p`$. Its degree is $`\gg_{C,B}\log p/L`$ by the same discriminant bound, so $`n h(\gamma)\ll_{C,B}L^2`$ for the absolute logarithmic height. For generators of $`K`$ this improves to $`n h(\gamma)\le BL`$. None is torsion, since ramification at $`p`$ in a cyclotomic field requires degree at least $`p-1`$. All belong to a single rank-one subgroup modulo roots of unity. Indeed two multiplicatively independent elements in a common field of degree at most $`n`$ have maximum height $`\gg n^{-3/4}`$ by the two-dimensional height theorem. This exceeds $`O_{C,B}(L^2/n)`$ for large $`p`$. [Amoroso's survey, Theorem 1.4](https://www.numdam.org/item/JTNB_2007__19_1_27_0.pdf#page=5).

Write $`w=|\mu(K)|`$ and take a generator $`\eta`$ of the saturated line in the free part of the unit group. The units on it are precisely $`\zeta\eta^a`$, $`\zeta\in\mu(K)`$, $`a\in\mathbb Z`$. Over the abelian base $`\mathbb Q(\mu(K))`$ the degree of $`\eta`$ is at most $`n/\varphi(w)`$. The relative Dobrowolski inequality implies

```math
       n h(\eta)\gg\frac{\varphi(w)}{(\log(2n))^4}.
```

Thus the number of nontorsion elements on the line with $`n h(\gamma)\le T`$ is $`2w\lfloor T/(n h(\eta))\rfloor\ll T L^5`$. Here $`w/\varphi(w)\le1+\log_2w\ll\log(2n)`$ by ordering the distinct prime divisors and telescoping the product of $`q/(q-1)`$. Also $`w\le2\varphi(w)^2\le2n^2`$ by the prime-power totient formula. [Amoroso–Delsinne, Theorem 1.3](https://amoroso.users.lmno.cnrs.fr/files-height/CRM.pdf). [The rational-base inequality in Jenvrin, Theorem 2.2](https://jtnb.centre-mersenne.org/item/10.5802/jtnb.1329.pdf#page=5).

Every prime ramifying in a subfield stays ramified at every prime of $`K`$ above it. There are $`O_{C,B}(L)`$ possible host primes. A given unit has at most one residue at each, with the prime field canonically embedded even if the host residue degree exceeds one. Thus $`K`$ supplies $`O_{C,B}(L^7)`$ residues by its generators, or $`O_{C,B}(L^8)`$ allowing all its subfields. Isomorphic fields yield the same residues when all generators and primes are counted. All but $`O((\log p)^4)`$ elements of $`\mathbb F_p^\times`$ are eligible by the elementary order count. The unconditional criterion with at most $`p^{1/2}`$ omissions now gives the number of nonisomorphic fields above.

At any prime supplied by the criterion, a unit $`\theta=\zeta_0\eta^b`$ has $`\theta-z`$ a uniformizer for $`z\equiv x\bmod p`$. For $`n h(\gamma)\le T=O_{C,B}(L^2)`$, put $`J=\lfloor T/(n h(\eta))\rfloor`$ and let $`o`$ be the order of $`\bar\eta`$ in $`\mathbb F_p^\times/\overline{\mu(K)}`$. For large $`p`$, both $`J`$ and $`|b|`$ are less than $`p`$. Every $`\zeta\eta^a`$ with $`0<|a|\le J`$ generates the same local field. Torsion units have order prime to $`p`$, reduce injectively and are Teichmüller lifts. Raising a principal unit to any of these exponents preserves the valuation of its difference from one. Thus the difference of $`\zeta\eta^a`$ from its Teichmüller lift in $`\mathbb Q_p`$ again has valuation $`1/e`$. This forces local degree $`e`$, since the ambient local field is totally ramified of degree $`e`$. The exact number of residues from this line and this prime in the stated height budget, including low orders, is

```math
              w\big(\min(2J,o-1)+\mathbf{1}_{J\ge o}\big).
```

The cosets have indices $`\pm1,\ldots,\pm J\bmod o`$. The nonzero classes contribute $`\min(2J,o-1)`$. The zero class first occurs at $`J=o`$.

## The size of the normal closure

Let $`G`$ act on the $`n`$ embeddings of $`K`$. Since $`p>n`$, inertia in the normal closure is tame and cyclic. An inertia generator moves $`m`$ embeddings. Above a prime of index $`e`$ and residue degree $`f`$ it has $`f`$ cycles of length $`e`$, so $`m\le 2\sum f(e-1)=2v_p(\Delta_K)`$. Every set of points with trivial pointwise stabilizer meets every conjugate of this support. By transitivity a random conjugate meets any given $`r`$ points with probability at most $`rm/n`$. A minimal set with trivial pointwise stabilizer therefore has at least $`n/m`$ points. The successive stabilizers when fixing those points each have index at least two. Hence

```math
      |G|\ge 2^{n/m}
        \ge 2^{\log p/(2\log n+4\log M(\theta))}.
```

If $`K`$ has no proper intermediate fields, in particular if its degree is prime, $`G`$ is primitive. Its nonidentity inertia generator has support $`O_{C,B}(L)=o(\sqrt n)`$. Babai's minimal-degree bound gives $`A_n\subseteq G`$ for large $`p`$. [Babai's bound, Theorem 3.1 in the survey on primitive permutation groups](https://link.springer.com/article/10.1007/s00013-023-01905-7).

## How many arbitrary exceptions the equivalence permits

Suppose Lehmer fails. Given $`C`$, fix a nontorsion unit polynomial $`P`$ with $`C\log M(P)<1`$. There is a $`\delta=\delta(P,C)>0`$ such that for all sufficiently large primes unramified in the splitting field of $`P`$ and all roots $`x_0`$ of $`P\bmod p`$, every witness $`\beta`$ at $`x_0`$ of degree $`\le C\log p`$ satisfies $`\log M(\beta)>\delta\log p`$. Otherwise take successively $`\delta=1/i`$ at primes tending to infinity. The fixed-polynomial resultant estimate from Bilu's theorem gives $`\log|\mathrm{Res}(P,Q_\beta)|<\log p`$, although the resultant is nonzero and divisible by $`p`$. Ramification distinguishes $`Q_\beta`$ from $`P`$. [The fixed-polynomial estimate](prescribing-a-ramified-residue-with-a-small-mahler-primitive-element.md#the-converse-with-varying-leading-coefficients).

If $`y^b=x_0`$ and $`1\le b\le V=\delta\log p/(2B\log\log p)`$, a putative witness $`\theta`$ at $`y`$ gives $`\theta^b`$ at $`x_0`$. Over $`\mathbb Q_p(\theta^b)`$ the polynomial $`X^b-\theta^b`$ has simple residual root $`y`$. Its unique lift is $`\theta`$, so their local fields agree. But $`\log M(\theta^b)\le b\log M(\theta)\le\delta\log p/2`$. Hence every such $`y`$ fails.

Choose a fixed primorial $`m`$ and require $`p`$ to split completely in the splitting field $`N`$ of $`P(X^m)`$. This has positive density, $`m\mid p-1`$, and every root $`x_0`$ of $`P\bmod p`$ is an $`m`$th power. All these roots are eligible outside a density-zero set by the norm bound for $`\alpha^j-1`$ in the ramified-unit criterion. We count the exponents $`b=tu`$, with $`t\mid m`$ and $`\gcd(u,p-1)=1`$.

Take $`z`$ equal to the larger of the largest prime divisor of $`m`$ and a fixed sufficiently large constant covering the prime divisors of $`\mathrm{disc}(P)`$. For primes $`q>z`$, $`N`$ is unramified at $`q`$. The polynomial discriminant of $`P(X^m)`$ is supported on $`m\,\mathrm{disc}(P)`$, as follows by differentiating and using $`P(0)=\pm1`$. Therefore $`N\cap\mathbb Q(\zeta_q)=\mathbb Q`$ by total ramification in the cyclotomic field. The limiting mean of $`\sum_{q>z,\,q\mid p-1}1/q`$ conditional on completely split $`p`$ is $`\sum_{q>z}1/(q(q-1))\le 1/\lfloor z\rfloor`$. Chebotarev gives each fixed summand. Unconditionally the upper mean of the tail for $`q>Y`$ is $`O(1/Y)`$ by Brun–Titchmarsh for $`q\le\sqrt X`$ when averaging over primes $`p\le X`$. Each $`p`$ contributes $`O(\log X/\sqrt X)`$ from larger divisors. Division by the fixed splitting density still lets the tail tend to zero as $`Y\to\infty`$. [Montgomery and Vaughan, *The large sieve*](https://doi.org/10.1112/S0025579300004708).

On a positive lower density set of split primes the sum is at most $`3/\lfloor z\rfloor`$. Among $`1\le u\le U`$ the fixed wheel of primes $`q\le z`$ leaves $`U\prod_{q\le z}(1-1/q)+O_z(1)`$ integers. At most $`3U/\lfloor z\rfloor`$ more are removed by larger prime divisors of $`p-1`$. Mertens' product estimate leaves $`\gg U/\log z`$ integers for large $`U`$, with an absolute implied constant. For each $`t\mid m`$ use $`U=V/t`$. Each resulting $`b`$ yields exactly $`t`$ roots because $`\gcd(b,p-1)=t`$. Different $`t`$ give different $`b`$, and different $`b`$ yield disjoint sets of roots because $`\mathrm{ord}(x_0)>V`$. Every root is eligible. There are in total $`\gg V\tau(m)/\log z`$ failed multipliers.

As the fixed primorial grows, $`\tau(m)/\log z`$ grows without bound. For any fixed $`C,B,A>0`$, failure of Lehmer therefore gives a set of primes of positive lower density on which more than $`A\log p/\log\log p`$ eligible multipliers fail. The density can depend on all three constants and the chosen polynomial. This proves the claimed relaxation of the all-residue criterion.

## One computable multiplier per prime

Fix an effective list $`P_1,P_2,\ldots`$ of all monic irreducible nontorsion unit polynomials. At an odd prime $`p`$ set $`j=v_2(p-1)`$ and $`i=1+v_2(j)`$. Take $`x_p`$ to be the least positive eligible root of $`P_i\bmod p`$ if one exists, and otherwise the least positive primitive root modulo $`p`$. Only sufficiently large primes matter.

Each fixed index $`i`$ occurs on infinitely many $`j`$. For its splitting field $`N_i`$, at all sufficiently large $`j`$ the extension $`N_i(\zeta_{2^{j+1}})/N_i(\zeta_{2^j})`$ has degree two. Indeed $`[N_i(\zeta_{2^j}):\mathbb Q(\zeta_{2^j})]`$ is a nonincreasing sequence of positive integers and eventually stabilizes. Chebotarev applied to the nonidentity element of the quadratic kernel gives a positive-density set of primes splitting in $`N_i`$ with $`v_2(p-1)=j`$. Removing low-order reductions costs density zero. If Lehmer fails, choose $`i`$ with $`C\log M(P_i)<1`$. The prescribed $`x_p`$ fails on this set by the same resultant argument. Conversely, Lehmer's conjecture gives witnesses everywhere by the all-residue criterion. This single-selector equivalence also permits the weaker measure budget $`\log M=o(\log p)`$ in the converse.
