# A prime average using only cardinalities of subset sums

## The problem

For each prime $p$, put $a=\lfloor\log_2\lceil\log_2 p\rceil\rfloor$. Use primes with $a\ge3$. For a nonzero residue $x$ let $Y_m(x)$ be the number of distinct sums of subsets of $1,x,\ldots,x^{m-1}$ modulo $p$, including the empty sum. Put $Y_0(x)=1$. Fix $0<t<\ln2$. Count the residues $x$ that satisfy all three requirements below, calling their number $N_t(p)$.

1. $x^u\ne1$ for $1\le u\le2(a-1)^2$.
2. $Y_a(x)<e^{ta}$.
3. For every prime $\ell<a$, write $a=\ell m+r$, $0\le r<\ell$, and require

```math
      Y_a(x)\lt Y_m(x^\ell)^{\ell-r}\,Y_{m+1}(x^\ell)^r .
```

**Prove that there are constants $t>0$ and $C<\infty$ and an unbounded sequence of $X$ for which**

```math
     \frac{1}{\pi(2X)-\pi(X)}
        \sum_{X\lt p\le2X} N_t(p)\le C .
```

Here $\pi(X)$ counts the primes up to $X$. Every test at $p$ uses powers, additions, and comparisons of finite cardinalities. Both the choice of $t$ and the bound $C$ must be independent of the primes. The equivalent version averaging all primes up to $X$ has the same limiting value. An upper bound of order $o(a)$ on the average alone would allow growth to infinity.

There is now a necessary numerical restriction on a working threshold. Put $H=0.22748122\ldots$, the torus mean of the logarithmic absolute value of $(1+X)(1+XY^2)+(1+X+X^2)Y$. At $t=H$ the prime average is at least a constant times $(A/\ln A)^{4/5}$ for all sufficiently large dyads, where $A=\lfloor\log_2\lceil\log_2 X\rceil\rfloor$. Thus a bounded mean requires $t<H$. For each fixed $0<t<\ln2$ the count at every sufficiently large prime is at most $\exp(O_t(a/\ln(2a)))$. The outstanding estimate is a bound independent of $a$ at one fixed positive $t$. [Lower bound from seven-term relations](how-many-prime-stride-failures-occur-at-the-seven-term-limit.md) · [Upper bound from agreements at a multiplier and its inverse](how-often-two-binary-words-agree-at-a-multiplier-and-its-inverse.md)

## What the strict comparison detects

In requirement 3 the right side counts all tuples of subtotals from the classes of positions modulo $\ell$. Multiplication by $x^j$ accounts for the starting position in class $j$ and preserves its number of values. The addition map from tuples of subtotals onto the full set of sums is surjective. Strict inequality means two different tuples give the same total.

A minimal signed return is a nonempty sum of different powers with signs $\pm1$ that is zero, for which no proper nonempty subset of its signed terms has sum zero. Every signed return decomposes into disjoint minimal returns by removing a minimal zero subsum successively. Equality in the comparison for $\ell$ holds precisely when each minimal return is contained in a single position class modulo $\ell$. Indeed, a minimal return meeting more than one class equates two binary sums with different subtotals. In the reverse direction the decomposition of any difference into single-class returns makes its subtotals equal in each class.

Requirement 2 guarantees a collision and hence at least one minimal return. The gcd of all positive position differences in all such returns is then between $1$ and $a-1$. Requirement 3 says exactly that this gcd equals one. It tests the extent to which the sums separate along arithmetic progressions by measuring the sumsets themselves.

For example, $p=131$ gives $a=3$. At $x=12$ the powers are $1,12,13$, so there are seven sums. The only prime stride to check is two. Its even and odd positions give four and two sums, respectively. Thus $7<4\cdot2$ because $13=1+12$ uses both classes. The order test also passes. This residue is counted exactly for $t>(\ln7)/3$ in the prescribed range.

## Why boundedness is sufficient

For clarity, attach to each nontorsion algebraic unit $z$ the characteristic-zero version $Y_m(z)$ of the same count. Write $h(z)=\inf_m m^{-1}\ln Y_m(z)$, which is also the limit by concatenation. Define its intrinsic spacing by taking the gcd over the minimal returns of all finite widths, using zero if there is no return. The prime average above has a limit in the nonnegative integers or $+\infty$. Precisely,

```math
   \lim_{X\to\infty}\frac{\sum_{X\lt p\le2X}N_t(p)}{\pi(2X)-\pi(X)}
       =\#\{\text{conjugacy classes of }z:h(z)\lt t,\ \text{intrinsic spacing}=1\}.                 \tag{1}
```

To see the upper implication, take one counted $x$ and normalize a colliding signed polynomial $P$ of degree $<a$ to be monic with nonzero constant coefficient. Some irreducible factor $f$ vanishes at $x$ modulo $p$. It has degree $d<a$, constant coefficient $\pm1$ and Mahler measure $M(f)\le\sqrt a$ by the circle mean-square bound for $P$. If $f$ were cyclotomic of order $u$, we would have $\varphi(u)=d$, hence $u\le2d^2$, contradicting requirement 1. The inequality follows by prime-power factorization of $\varphi(u)^2/u$, where only the factor at 2 can be below one. For every signed polynomial $Q$ of degree $<a$, the integer resultant satisfies $|\mathop{\mathrm{Res}}(f,Q)|\le a^dM(f)^{a-1}<p$ for all sufficiently large $p$. Thus $Q(x)=0$ precisely when $f$ divides $Q$. All the binary sums and minimal returns at this width agree with those at a complex root $z$ of $f$. The finite tests give $h(z)<t$ and intrinsic spacing one.

Conversely fix finitely many classes on the right of (1). Each eventually satisfies $Y_a(z)<e^{ta}$, and finitely many minimal returns already certify spacing one. The same resultant estimate with its fixed $f$ lifts the tests exactly for every sufficiently large reducing prime. Each reduction eventually passes requirement 1 at **every** such prime. For all $u\le2(a-1)^2$ the nonzero resultant against $T^u-1$ has magnitude at most $2^dM(f)^u<p$. Distinct fixed polynomials have distinct root sets modulo all sufficiently large primes by their pairwise resultants. The mean number of roots of each fixed irreducible polynomial tends to one on ordinary prime dyads and over all primes up to $X$. This is the fixed-field Frobenius theorem and the orbit-counting lemma on a transitive root set. [Frobenius and the mean number of roots](https://websites.math.leidenuniv.nl/algebra/chebotarev.pdf#page=7)

It follows that the lower limit is at least the size of any finite family on the right. If there are only finitely many classes, the upper implication bounds the count by the total root count of precisely those fixed polynomials. This proves (1) in both cases. The strict inequality in requirement 2 matters because every finite rate is at least its limiting infimum.

For the equivalence to the weighted subset problem, let $b(z)$ be the limiting largest fraction of positions that can be kept under the cap of one at each sum, with a nonempty subset $S$ contributing $2^{-|S|}$. If $B$ is the optimum and $D$ the largest size with distinct subset sums at width $m$, then

```math
       (3/2)^B-1\le Y_m(z)\le\sum_{i=0}^D\binom mi,\qquad D\le B.
```

The first bound sums weights. For the second take the lexicographically least binary word for each sum. On any shattered set of coordinates the binary patterns must have distinct sums, since replacing a larger pattern by a smaller one of equal sum, with outside bits fixed, contradicts the choice of representative. The Sauer–Shelah bound proves the inequality. Consequently $b(z)\ln(3/2)\le h(z)$, and for $b(z)<1/2$ one also has $h(z)\le -b(z)\ln b(z)-(1-b(z))\ln(1-b(z))$, with the continuous convention at zero.

Thus finiteness in (1) at some $t>0$ is equivalent to finiteness, at some $s>0$, of the number of spacing-one classes with $b(z)<s$. For instance choose $s<1/2$ so small that the binary entropy at $s$ is less than $t$. Conversely one may take $t=s\ln(3/2)$. The spacing-one count criterion then gives precisely a uniform positive retained fraction for the original admissible multipliers. Boundedness of the arithmetic mean in the problem above is the outstanding estimate. [Weighted-count equivalence and quantitative bounds](counting-weighted-failures-with-return-spacing-one.md)
