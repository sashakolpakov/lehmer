# Prescribing a ramified residue with an algebraic unit of small Mahler measure

Call $`x\in\mathbb F_p^\times`$ eligible when its multiplicative order is at least $`(\log_2 p)^2`$. Write $`M(\theta)`$ for the Mahler measure of the primitive integral minimal polynomial of $`\theta`$, including the absolute value of its leading coefficient.

**Lehmer's conjecture is equivalent to the following assertion.** There is an absolute $`C`$ such that for every sufficiently large prime $`p`$ and every eligible $`x`$ there is an algebraic unit $`\theta`$ with

```math
    [\mathbb Q(\theta):\mathbb Q]\le C\log p,\qquad
    M(\theta)\le C(\log p)^2
```

and a ramified prime of residue degree one in $`\mathbb Q(\theta)`$ over $`p`$ at which $`\theta`$ is integral and has residue $`x`$. In the forward direction the prime is tame, and $`\theta-z`$ is a uniformizer for every integer $`z\equiv x\bmod p`$. For the converse one may allow arbitrary algebraic numbers and require only that $`\log M(\theta)=o(\log p)`$ uniformly over the eligible residues. One may also discard a set of primes of density zero.

Unconditionally, given $`\varepsilon>0`$, the stronger realization holds for all but $`p^\varepsilon`$ eligible $`x`$ at every sufficiently large prime, with $`C`$ now depending on $`\varepsilon`$. The obstruction to the remaining uniform assertion is the same small-measure problem as in the marked subset-sum test. [The marked criterion and exception count](the-half-eigenspace-of-the-binary-subset-sum-link.md#a-gcd-test-and-the-unconditional-length-bound).

## From a singular polynomial to a uniformizer

In the absence of an integral marked lift at length $`n`$, the single-polynomial criterion provides an integer polynomial $`U`$ of degree $`O(n)`$ and coefficient height $`O(n^{3/2})`$ such that for an integer representative $`z`$ of $`x`$,

```math
             v_p(U(z))=1,\qquad U'(z)=0\bmod p.                      \tag{1}
```

Under Lehmer's conjecture one may take $`n=\lceil C_0\log p\rceil`$ simultaneously for all eligible multipliers. The unconditional exception count uses the same criterion with $`C_0=C_0(\varepsilon)`$. [A single polynomial detecting failure modulo the prime square](a-single-polynomial-detects-the-marked-obstruction-modulo-p-squared.md).

We can require a monic witness with constant term one. Take $`m=\lceil\log_2 p\rceil+1`$. Two length-$`m`$ binary words agree at $`x`$. Trimming the difference gives a ternary return $`T`$ with leading and constant coefficients in $`\{-1,1\}`$, since $`x\ne0`$. Its square vanishes modulo $`p^2`$ at every lift of $`x`$. Choose $`a=2\deg T+1`$ and $`b=a+\deg U+1`$. Then

```math
            W=T^2+X^aU+X^bT^2
```

has disjoint coefficient blocks, leading and constant coefficients one, degree $`O(\log p)`$, and coefficient height $`O((\log p)^{3/2})`$. At $`z`$ it still has valuation one, and its derivative is zero modulo $`p`$.

Exactly one monic irreducible factor $`Q`$ of $`W`$ vanishes at $`x`$ modulo $`p`$. It has multiplicity one, satisfies $`v_p(Q(z))=1`$, and has constant term $`\pm1`$. Thus its roots are algebraic units. Differentiating gives $`Q'(x)=0\bmod p`$. Its degree is $`O(n)`$ and Parseval and Jensen give

```math
              M(Q)\le M(W)\le\|W\|_2\ll n^2,
```

where $`\|W\|_2`$ is the Euclidean coefficient norm. If $`k`$ is the multiplicity of $`x`$ in the reduction, Hensel factorization separates a monic degree-$`k`$ factor congruent to $`(X-x)^k`$ from a factor nonzero at $`x`$. The first factor at $`z`$ still has valuation one. Translating it by $`z`$ therefore gives an Eisenstein polynomial. For a root $`\theta`$ of $`Q`$ the corresponding completion of $`\mathbb Q(\theta)`$ is totally ramified of degree $`k`$ over $`\mathbb Q_p`$, with uniformizer $`\theta-z`$. Since $`2\le k\le\deg Q<p`$, ramification is tame.

Mahler's discriminant inequality gives $`|\mathrm{disc}(Q)|\le E^E M(Q)^{2E-2}`$, where $`E=\deg Q`$. The Eisenstein factor has discriminant of valuation $`k-1`$: at its uniformizer the leading derivative term of valuation $`(k-1)/k`$ is strictly smaller in valuation than the others. Thus $`p^{k-1}`$ divides the polynomial discriminant, since the leading coefficient is a local unit. It follows that $`E\gg_C\log p/\log\log p`$, $`k\ll_C\log\log p`$, and the witnesses have absolute logarithmic Weil height $`O_C((\log\log p)^2/\log p)`$. [Mahler's discriminant inequality](https://ems.press/books/dms/252/4993).

## The converse with varying leading coefficients

Fix a monic irreducible nontorsion unit polynomial $`P`$ of degree $`d`$. For primitive irreducible $`Q\ne\pm P`$ with $`E=\deg Q\le C\log p`$ and $`\log M(Q)=o(\log p)`$, we claim

```math
        \log|\mathrm{Res}(P,Q)|
                 \le E\log M(P)+o_{P,C}(\log p).                     \tag{2}
```

Here the little-oh is along any sequence satisfying the measure hypothesis. When $`E=o(\log p)`$, the elementary upper bound $`d\log M(Q)+E\log\|P\|_1`$ suffices. On a subsequence with $`E\gg\log p`$, the roots of $`Q`$ have Weil height $`\log M(Q)/E\to0`$ and degree tending to infinity. Their conjugates equidistribute on the unit circle by Bilu's theorem. The function $`g(z)=\log|P(z)|-d\log^+|z|`$ is bounded above and upper semicontinuous on the Riemann sphere, with value zero at infinity and value $`-\infty`$ at a root. If $`a_Q`$ is the leading coefficient, then

```math
 \log|\mathrm{Res}(P,Q)|
    =d\log|a_Q|+\sum_{Q(\gamma)=0}\log|P(\gamma)|
    =d\log M(Q)+\sum_{Q(\gamma)=0}g(\gamma).
```

The limiting upper bound for the last sum divided by $`E`$ is the circular mean $`\log M(P)`$, by upper semicontinuity and Jensen's formula. This argument on subsequences proves (2), including unbounded leading coefficients. [Bilu, *Limit distribution of small points on algebraic tori*, Theorem 1.1](https://people.math.harvard.edu/~demarco/Math295/Bilu_equidistribution.pdf).

If Lehmer fails, choose the fixed $`P`$ with $`0<C\log M(P)<1`$. On a positive-density set of sufficiently large primes it splits completely, is unramified, and has eligible roots. The high-order condition follows by discarding primes dividing the norms of $`\alpha^j-1`$ with $`j\le(\log_2 p)^2`$, as in the marked criterion. Choose such a root $`x`$. For a proposed realization the minimal polynomial $`Q`$ satisfies $`Q(x)=0\bmod p`$ by reduction at the prescribed prime. Its field ramifies at $`p`$, so $`Q\ne\pm P`$. Their nonzero integer resultant is divisible by $`p`$, contradicting (2). [Splitting primes and the order estimate](the-half-eigenspace-of-the-binary-subset-sum-link.md#producing-the-threshold-eigenfunction-from-small-measure).

For an explicit unit take $`Q=X^4-4X^3+3X^2+1`$ at $`p=83`$. The multiplier $`8`$ has order $`82`$, and $`Q`$ is irreducible modulo five. Direct evaluation gives $`Q(8)=27\cdot83`$ and $`Q'(8)=16\cdot83`$. Its reduction is $`(X-8)^2(X^2+12X+48)`$ and its discriminant is $`-16\cdot83`$. The prime at residue $`8`$ has ramification degree two and residue degree one.
