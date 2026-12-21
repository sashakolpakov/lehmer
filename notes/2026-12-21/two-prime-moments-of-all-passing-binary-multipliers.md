# Prime moments of all passing binary multipliers

The probability of seeing a passing multiplier and the mean number of passing multipliers can behave quite differently. At degrees $D=j!$, even one polynomial can give a contribution tending to zero to the former and tending to one to the latter. The latter has an exact limit with no restriction on degrees of powers.

## A count in the prime cycle

Fix sufficiently large integers $A,b$, and put $\rho=(\ln 2)/b$. At even degree $D\ge2$ take

```math
                    v=D^{A\lceil\sqrt D\rceil},\qquad m=v^2.
```

Choose a prime $p$ uniformly from $[2^{m-1},2^m)$. For each $`y\in\mathbb F_p^\times`$ of order at least $m$, partition $`\{0,1\}^v`$ by equality of the sums of the bits against $1,y,\ldots,y^{v-1}$. Let $W$ count the classes and let $L$ be the rational span of all differences of words in the same class. Write $`Z_D(p)`$ for the **number of multipliers** satisfying

```math
                   W^b\le 2^v,\qquad \dim L=v-D.                      \tag{1}
```

These are exactly the inputs of the [earlier degree test](abel-and-tauberian-limits-for-the-degrees-of-small-binary-partitions.md). That test used $`q_D=\Pr(Z_D>0)`$. Here set

```math
          a_j=\mathbb E Z_{j!},\qquad
          b_j=\frac{\mathbb E[Z_{j!}^2]}{\tau(j!)}\qquad(j\ge2),
```

where $\tau$ counts positive divisors. No division by $p-1$ occurs in these moments.

**Theorem.** Let $\mathcal R$ consist of the monic irreducible integer polynomials $R$ of nontorsion algebraic units with

* $`0<\ln M(R)<\rho`$,
* gcd of the positive exponents with nonzero coefficient equal to one,
* $R(X^n)$ irreducible over $\mathbb Q$ for every positive integer $n$.

Then, allowing an infinite limit,

```math
        \boxed{\displaystyle\lim_{j\to\infty} a_j=\#\mathcal R.}       \tag{2}
```

If the right side is finite, $`a_j=\#\mathcal R+O_N((j!)^{-N})`$ for every fixed $N>0$ and $`b_j=O(1)`$. If it is infinite then $`b_j\to\infty`$ as well. Thus either moment bounded on **any infinite subsequence**, at one fixed sufficiently large $b$, would imply uniform exponential growth of ordinary binary subset sums. The bound is open.

For clarity, a finite answer at this particular $\rho$ permits some measures below the threshold. It forces a positive lower bound for all positive log measures. Conversely if there is such a lower bound, both counts vanish eventually for every sufficiently large $b$.

## Which polynomials contribute

Write $H(\alpha)=\ln M(\alpha)$ and $`S_v(\alpha)`$ for the log number of binary sums of length $v$ at $\alpha$. Let $`\mathcal F_D`$ consist of the monic minimal polynomials of degree $D$ nontorsion units with $`H(\alpha)<\rho`$ and $`S_v(\alpha)\le\rho v`$. At every sufficiently large $D$,

```math
               Z_D(p)=\sum_{P\in\mathcal F_D}
                         \#\{y\in\mathbb F_p:P(y)=0\}.                \tag{3}
```

Indeed the [rank and count theorem (7)–(8)](the-degree-at-the-salem-cutoff-of-one-binary-partition.md#a-shorter-test-using-counts-and-ranks) gives a lift of degree exactly $D$ and $H\le\rho$. Equality is impossible since $M(\alpha)$ is an algebraic unit and $M(\alpha)^b$ cannot equal two. Conversely a root modulo $p$ of such a polynomial gives the identical partition. The norm of a nonzero signed reading has log absolute value at most $`vH+D\ln(2v)<\ln p`$. The same argument with $\alpha^i-1$, $`1\le i<m`$, gives order at least $m$ since $`iH+D\ln 2<\ln p`$. The [rational rank theorem](a-uniform-width-for-the-rank-of-the-binary-relations.md#a-smaller-width-for-rank) gives the required rank. The span of the differences is then exactly the space of multiples of $P$ of degree below $v$, so no two polynomials contribute the same multiplier.

Write uniquely $P(X)=R(X^n)$ with $n$ maximal. Then $R$ is irreducible, the gcd condition holds, and $\lambda=\alpha^n$ has degree $d=D/n$ and $H(\lambda)=H(\alpha)$. Conversely for any fixed $R\in\mathcal R$ and all large multiples $D$ of $d=\deg R$, the polynomial $R(X^{D/d})$ belongs to $`\mathcal F_D`$. This follows from the full degree, the strict slack in $`H(\lambda)<\rho`$ and the bound $`S_v(\alpha)\le vH(\lambda)+D\ln(8v)`$ by norm packing. Different $R$ give distinct polynomials by maximality of the substitution exponent.

## Why transient contributions stop when the limit is finite

For a nontorsion unit put $`e(\alpha)=\min_{k\ge1}\deg(\alpha^k)`$. Taking any positive power preserves $e$, as is seen by taking common multiples of exponents. In particular units with equal positive powers have the same $e$.

Start with **any** nontorsion unit of log measure below $\rho$. Remove the maximal substitution from its polynomial as above. If the resulting polynomial $R$ fails the last condition of $\mathcal R$, some $`n`$th root of its root $\lambda$ has relative degree below $n$. The [relative norm calculation (5)](abel-and-tauberian-limits-for-the-degrees-of-small-binary-partitions.md#propagation-with-the-same-threshold) gives a nontorsion unit $w\in\mathbb Q(\lambda)$ with

```math
            w^n=\lambda^g,\qquad
            H(w)\le H(\lambda)/2,\qquad e(w)=e(\lambda).
```

Here $g$ is the gcd of the relative degree and $n$. Repeat with $w$. Degrees never increase and a strict decrease of measure occurs at every such step. Finiteness in bounded degree and bounded measure proves termination. Thus each initial unit leads to a member of $\mathcal R$ with the same $e$ and no larger measure. This already proves the assertion about a positive gap when $\mathcal R$ is finite, taking the minimum together with $\rho$. The [fixed-unit reduction](an-integer-denominator-for-a-small-abel-average-at-double-length.md#the-remaining-divergence-question) gives the assertion about ordinary binary sums.

If $\mathcal R$ is finite then $e$ is bounded on **all** the units in question. The [finite-list argument](removing-the-totient-from-the-prime-fractions-of-binary-partitions.md#reduction-to-finitely-many-polynomials) bounds the degrees after removal of the maximal substitution in terms of this bound and $\rho$. Thus only finitely many polynomials $R$ can occur even before the irreducibility condition for all $n$ is imposed. For each discarded member fix a bad exponent $u$ with $R(X^u)$ reducible. At $D=j!$ eventually $u\deg R$ divides $D$, so $R(X^{D/\deg R})$ is reducible too. Consequently for all sufficiently large $j$ the list in (3) is **exactly** the list obtained from $\mathcal R$. If $\mathcal R$ is infinite, every fixed finite sublist still contributes for all sufficiently large $j$.

## Computing the moments of a fixed finite sublist

Fix a finite sublist of $\mathcal R$. At $D=j!$ each $R$ on it, of degree $d$, contributes the reduced roots of $P=R(X^n)$ with $n=D/d$. Work in the compositum of their splitting fields. For any nonnegative class function bounded by a fixed power of $D$, its mean on the Frobenius classes of the primes in (1) equals its group mean up to $`O_N(D^{-N})`$ for every $N$. Indeed the [prime transfer in (4)](removing-the-totient-from-the-prime-fractions-of-binary-partitions.md#galois-probabilities) applies to any fixed finite list of these families. The field degree, root discriminant and log discriminant are polynomially bounded in $D$, while $m$ dominates every such power. The class estimate can be summed with the indicated weights. All reductions are separable for large $D$ by the polynomial discriminant bound. The number of scalar roots is the number of fixed roots under Frobenius.

Burnside's lemma gives mean one for each root count since $P$ is irreducible. Using the finite list in the finite case, and arbitrary finite sublists and positivity in the infinite case, proves (2) with its error estimate.

The second moment for a single $P$ is the number of orbits on ordered pairs of roots, up to the same error. This orbit count is at least $2\tau(n)$. For each divisor $t$ of $n$ take pairs $(x,y)$ with $y/x$ a root of unity of exact order $t$. These exist by rotation of the roots. Also take pairs with $xy$ of exact order $t$, using inversion as well as rotation. Inversion is available by [reciprocity at small measure](a-single-binary-partition-and-the-number-of-roots-off-the-unit-circle.md#why-the-relations-lift-at-this-prime). The two sets are disjoint since $x$ is nontorsion. Each order is invariant. For fixed $d$,

```math
                       \frac{\tau(j!/d)}{\tau(j!)}\longrightarrow 1
```

by considering the finitely many prime factors of $d$. Thus each fixed sublist of size $s$ gives $`\liminf b_j\ge 2s`$.

For the upper bound, choose one of the $d$ fibers of the $`n`$th power map on the roots. The stabilizer of that fiber acts on it as a subgroup of the full affine group on $\mathbb Z/n\mathbb Z$ of index $`O_R(1)`$ by the [affine index estimate (3)](the-prime-fraction-of-one-radical-family.md#affine-action-and-a-bounded-index). The full group has exactly $\tau(n)$ orbits on ordered pairs, classified by the additive order of their difference. Each orbit splits into at most the index many subgroup orbits. Conditional on fixing the fiber, the mean square of its fixed point count is therefore $`O_R(\tau(n))`$. Otherwise it contributes zero. Cauchy–Schwarz over the $d$ fibers, then over a fixed finite list, bounds the full second moment by $O(\tau(D))$ in the finite case.

## An Abel test and its converse

There is a series converging throughout the open unit disk without any growth assumption on $`a_j`$. Define

```math
                    F_b(z)=\sum_{j\ge2}\frac{z^j}{1+a_j}.
```

By (2) and elementary Abel summation,

```math
         \boxed{\displaystyle
          \lim_{r\uparrow1}(1-r)F_b(r)=\frac{1}{1+\#\mathcal R}.}       \tag{4}
```

The right side is zero for an infinite list. A **positive upper limit** for a single fixed $b$ would therefore suffice. Conversely any such positive upper limit forces $`F_b(z)-1/((1+\#\mathcal R)(1-z))`$ to be entire, by the factorial error estimate. This conclusion uses the arithmetic of (2). Positivity of the coefficients alone would not give convergence of the coefficients from their Abel means.

One can also use the unmodified series $`\sum a_jz^j`$, interpreting the sums on $`0<z<1`$ in $[0,\infty]$. Either it is $`\#\mathcal R/(1-z)`$ plus an entire function, or its product with $1-z$ tends to infinity as $z\uparrow1$, since then every sufficiently late coefficient exceeds any prescribed constant. The same boundedness test works with $`\sum b_jz^j`$ without the assertion about the entire remainder.

The factorials can be replaced throughout (2) and the moment bounds by any sequence $`D_j`$ eventually divisible by each fixed integer. The errors in the finite case are then $`O_N(D_j^{-N})`$. For the entire remainder as stated above we used $`D_j=j!`$.

## A local continuation criterion

A small change makes it enough to decide the **type of the singularity**, without assuming a value for its residue. Set

```math
          G_b(z)=\sum_{j\ge2}
            \frac{z^j}{1+\ln(1+\ln(1+a_j))}.
```

For one fixed sufficiently large $b$, the following are equivalent.

1. $\mathcal R$ is finite.
2. $`G_b`$ extends meromorphically to a neighborhood of $1$.
3. $`G_b`$ is a positive constant times $1/(1-z)$ plus an entire function.

In the finite case the same error estimate as in (4) proves the third assertion, which implies the second. In the infinite case the coefficients tend to zero, so $`(1-r)G_b(r)\to0`$. Yet $`G_b(r)\to\infty`$. Indeed by (3) there are at most $D$ roots per polynomial and at most $\exp(O(D^2))$ polynomials since each coefficient has magnitude at most $2^D e^\rho$. Hence $`\ln(1+\ln(1+a_j))=O(j\ln j)`$ for $D=j!$. The coefficients dominate a positive multiple of $1/(j\ln j)$ and their sum diverges. These two radial limits exclude both a removable singularity and a pole of every order. In particular both cases have radius one. The double logarithm ensures divergence at one even under the elementary upper bound for the number of polynomials.

Thus uniform growth is equivalent to local meromorphic continuation of $`G_b`$ at one for **some** sufficiently large $b$. The arithmetic supplies the convergence of the coefficients and identifies the finite case. No continuation theorem for this series is assumed or proved here.

## Uniform moment formulas at a longer bit length

There is also a quantitative statement at individual degrees which does not start by fixing a finite list of families. Use the [full word test (1)](the-degree-at-the-salem-cutoff-of-one-binary-partition.md#one-length-and-one-rank-per-degree). Fix an integer $k\ge1$. Take

```math
            m=D^{kD/2},\qquad v=m,\qquad D\text{ even}.
```

Use (1) and impose the extra comparison $\det G\le W^2m^D$, where $G$ is the Gram matrix of an integral basis of the integer span of the same differences. Write $`Z_D^*`$ for this count, and use $`\mathcal F_D^*`$ as in (3) with $v=m$. For $1\le t\le k$ and an ordered tuple $`P_1,\ldots,P_t`$ let $`o(P_1,\ldots,P_t)`$ count Galois orbits on the Cartesian product of their complex root sets. There is $c>0$ such that

```math
   \boxed{\displaystyle
        \mathbb E[(Z_D^*)^t]=
             \sum_{P_1,\ldots,P_t\in\mathcal F_D^*} o(P_1,\ldots,P_t)
                       +O_k(\exp(-\exp(cD))).}                        \tag{5}
```

In particular the first moment rounds to the exact number of qualifying polynomials. At $k=2$ the bit length is $D^D$ and the second moment rounds to the sum, over ordered pairs $P,R$, of the number of irreducible factors of $R$ over the field of one root of $P$. Indeed the first coordinate is transitive, and its stabilizer acts on the second coordinate with exactly those orbits.

The proof of (3) applies to this test by the full word theorem. In detail, the saturation bound is $`2\ln W+2D\ln m<\ln p`$. The [integral rank estimate](a-uniform-width-for-the-rank-of-the-binary-relations.md) applies since $\ln m\ge (D/2)\ln D$ and $\rho$ is sufficiently small. This also covers $k=1$ for the lift and rank, without needing the formula for rounding the number of conjugates off the circle. In the reverse direction the same norm bound transfers all readings, and the [volume and count estimates](the-degree-at-the-salem-cutoff-of-one-binary-partition.md#one-length-and-one-rank-per-degree) give $\ln\det G\le 2mH+D\ln m$ and $\ln W\ge mH$, verifying the extra comparison.

### The uniform prime estimate

For a single tuple let $F$ be the compositum of the splitting fields, $N=[F:\mathbb Q]$ and $\Delta$ its absolute discriminant. Each polynomial is reciprocal with $D/2$ pairs under inversion. Its Galois group permutes these pairs and can switch the two roots in each pair. Hence

```math
 \begin{aligned}
 N&\le \big(2^{D/2}(D/2)!\big)^k
                 \le m\exp(-kD/2+O_k(\ln D)),
 \\ \ln\Delta&\le N\ln N+2Nk(D-1)\rho .
 \end{aligned}                                                        \tag{6}
```

For the second estimate take a rational basis of $F$ among monomials in the roots with individual exponents below $D$. They span by reduction using the monic equations and are integral. At each embedding each monomial has modulus at most $\exp(k(D-1)\rho)$ by the product defining the measures. The absolute discriminant divides that of the basis, so Hadamard gives (6).

At $x=2^{m-1},2^m$ the two relative errors in [Thorner and Zaman, Theorem 1.1](https://arxiv.org/pdf/1803.02823#page=2) are $`O_k(\exp(-\exp(cD)))`$ for a sufficiently small $c>0$. Indeed both $\ln x/\ln(\Delta N^N)$ and $\sqrt{\ln x/N}$ exceed $\exp(2cD)$ by (6). The remaining term involves a possible real zero $\beta$ of $`\zeta_F`$. If $1-\beta\ge1/(16\ln\Delta)$ then $(1-\beta)\ln x\ge\exp(cD)$ as well. If it is closer, [Stark's descent as stated in Zykin, Theorem 6](https://arxiv.org/pdf/math/0411099#page=4) applies since $F$ is Galois. It gives a quadratic subfield $E$ with $`\zeta_E(\beta)=0`$.

To bound the discriminant of $E$, write $P(X)=X^{D/2}Q(X+X^{-1})$ with $Q$ monic integral, by symmetry of the Laurent coefficients. Factoring into quadratics $X^2-uX+1$ over the roots $u$ of $Q$ gives

```math
         |\mathop{\mathrm{disc}}P|
            =|\mathop{\mathrm{disc}} Q|^2\,|P(1)P(-1)|.
```

Indeed each pair of distinct quadratics has resultant $(u-u')^2$, and the product of the absolute quadratic discriminants is $`|P(1)P(-1)|`$. If $`\mathop{\mathrm{rad}}`$ denotes the product of distinct prime divisors, this gives

```math
 \begin{aligned}
   \mathop{\mathrm{rad}}|\mathop{\mathrm{disc}}P|
    &\le\sqrt{|\mathop{\mathrm{disc}}P|\ |P(1)P(-1)|}
    \\ &\le \exp\big((D/2)\ln D+O(D)\big).
 \end{aligned}
```

The last bound uses Hadamard on the Vandermonde matrix, giving $`|\mathop{\mathrm{disc}}P|\le D^D\exp(2(D-1)\rho)`$, and $`|P(\pm1)|\le2^D e^\rho`$. Only primes dividing some polynomial discriminant can ramify in $F$. In a quadratic discriminant every odd prime has exponent at most one and the exponent at two is at most three. Consequently

```math
       |\Delta_E|\le 8\prod_{i=1}^t
            \mathop{\mathrm{rad}}|\mathop{\mathrm{disc}}P_i|
                      \le m\exp(O_k(D)).
```

The [quadratic case of the zero estimate (1.4)](https://arxiv.org/pdf/1803.02823#page=1) now gives $`1-\beta\gg|\Delta_E|^{-1/2}`$. If the zero lies outside the exceptional range for $E$, the elementary lower bound of constant times $`1/\ln|\Delta_E|`$ already suffices. Thus $(1-\beta)\ln x\ge\exp(cD)$ in this case too. The ratio of the exceptional logarithmic integral to the ordinary one is $O(\exp(-\exp(cD)))$ after reducing $c$.

Subtract the two endpoint estimates and normalize by the number of primes in the interval, obtained also by summing over the classes. This gives the asserted relative precision on every conjugacy class. The individual discriminant bound above ensures all primes in the interval are unramified and each reduction is separable. Apply the estimate to the product of the fixed point counts and use Burnside's lemma. The product is at most $D^k$ and there are at most $`\exp(O_k(D^2))`$ tuples by the coefficient bound. Summing the errors and decreasing $c$ proves (5).

In particular (2) and the boundedness alternatives apply to the full word test with $k=2$ as well. Only the argument with fixed finite lists was needed for the shorter test.
