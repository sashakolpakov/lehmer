# Where asymmetric subset-sum collisions at one prime must have large Fourier values

Take $`n=\lfloor\log_2p\rfloor`$ and $`y\in\mathbb F_p^\times`$ of order at least $`\kappa n`$, for fixed $`\kappa>0`$. Let $`h=n^{-1}\ln |S_n(y)|`$, where $`S_n(y)`$ is the set of ordinary binary sums of the first $`n`$ powers. Call an integer polynomial $`V`$ an asymmetric return if $`V(y)=0`$ and $`V(y^{-1})\ne0`$ modulo $`p`$. For a signed polynomial these two tests compare two ordinary binary words and their reversals. All circle lengths below are normalized to give the circle length one.

Suppose there is a single asymmetric signed return of degree below $`n`$ with $`|V|\le B`$ on the unit circle outside a union of $`J`$ arcs of total length $`\ell`$. For every fixed $`B,C\ge1`$, the conditions

```math
       \ell\le C/\ln n,\qquad J\le Cn/[(\ln n)^4\ln\ln n]             \tag{1}
```

force $`|S_n(y)|\ge\exp(c_{\kappa,B,C}n)`$ at every sufficiently large prime. There is no restriction on the number of sites in the collision. Another sufficient condition allows any finite collection of asymmetric returns. If each has degree at most $`C n`$, supremum at most $`U\ge2`$ on the circle and modulus at most $`B\le U`$ outside its own peak set, and no point belongs to more than a $`C/\ln U`$ fraction of the peak sets, the same positive bound holds. The second condition uses no information about the number of arcs in a peak set. Both tests concern the support at the original multiplier.

## One circle measure for every actual return

Write $`F(b)=b^{3/2}/\sqrt{\ln b}`$ for $`b\ge3`$. When $`h`$ is sufficiently small in terms of $`\kappa`$, the original-word inverse estimate supplies a monic irreducible nontorsion unit polynomial $`P`$ with $`P(y)=0`$ modulo $`p`$ and

```math
       d=\deg P\ll_\kappa nh/F(\ln(1/h)),\qquad H=\ln M(P)\ll_\kappa h. \tag{2}
```

Decreasing the admissible $`h`$ gives $`H<\ln(1.3247)`$, so Smyth's theorem makes $`P`$ reciprocal. Thus $`P(y^{-1})=0`$, and $`P`$ cannot divide any asymmetric return. The resultant of $`P`$ and each such $`V`$ is a nonzero integer divisible by $`p`$. [Every-prime degree and height bound, (2)](how-many-high-order-multipliers-have-a-small-binary-set-at-one-prime.md#the-degree-and-height-of-a-factor-at-a-slow-multiplier) · [Smyth's nonreciprocal bound](https://doi.org/10.1112/blms/3.2.169)

For each root $`z_i`$ of $`P`$ put $`w_i=z_i`$ if $`|z_i|\le1`$, and $`w_i=1/\overline{z_i}`$ otherwise. Average the harmonic measures on the circle with poles $`w_i`$ and call the resulting probability $`\nu`$. A pole on the circle contributes its point mass. For every asymmetric return of degree $`m`$,

```math
       \int \ln|V|\,d\nu\ \ge\ \frac{\ln p-mH}{d}.                      \tag{3}
```

Indeed the logarithm of the modulus is subharmonic. For $`|z_i|<1`$ its harmonic boundary majorant at $`w_i`$ dominates $`\ln|V(z_i)|`$. For $`|z_i|>1`$ apply the same inequality to the coefficient-reversed polynomial at $`1/\overline{z_i}`$. It has the same boundary modulus and contributes $`\ln|V(z_i)|-m\ln|z_i|`$ there. At a boundary atom $`V`$ is nonzero since $`P\nmid V`$. Summing and using the resultant gives (3). The proof also applies to any return known to be nonzero at the roots of $`P`$ by another test.

For $`m\le Cn`$ and sufficiently small $`h`$, the right side of (3) is at least $`c_\kappa F(\ln(1/h))/h`$. Any probability weights on any finite list of these returns give the same lower bound for the circle supremum of the weighted mean of their logarithmic moduli. For the collection in the opening statement that supremum is at most $`\ln B+(C/\ln U)\ln(U/B)\le\ln B+C`$. This proves the collection assertion. The same argument applies after multiplying an asymmetric return by any monic product of cyclotomic polynomials, since the result still vanishes at $`y`$ and is nonzero at every root of $`P`$. The degree in (3) includes the product used. For instance, if a long signed word consists of $`r`$ disjoint constant runs, multiplication by $`1-T`$ bounds the coefficient one-norm by $`2r`$ regardless of the lengths of the runs. [Earlier asymmetric return bound for bounded-digit coverage](../../solved-conjectures/research/lehmer-mahler-measure/when-reversing-a-subset-sum-collision-certifies-coverage.md)

## A discrepancy bound for a union of arcs

Let $`d\ge2`$, $`a=1-1/d`$ and $`\widehat\nu(k)=\int e^{-ik\theta}\,d\nu(\theta)`$. The nonzero integral discriminant gives

```math
    \mathcal E=\sum_{k\ge1}\frac{a^k}{k}|\widehat\nu(k)|^2
                 \le\frac{2H+\ln d+2}{d}.                                \tag{4}
```

To verify this, for $`i\ne j`$ one has

```math
  \frac{|z_i-z_j|}{\max(1,|z_i|)\max(1,|z_j|)}
                         \le |1-w_i\overline{w_j}| .
```

For two points of the disk this follows on subtracting the squares. The difference is $`(1-|w_i|^2)(1-|w_j|^2)`$. For two exterior points first invert them, and for one point on each side the displayed bound is an equality. The ordered off-diagonal log sum on the right is therefore at least $`-2(d-1)H`$. Replacing $`w_i\overline{w_j}`$ by $`a w_i\overline{w_j}`$ costs at most $`-\ln a`$ per term since $`|1-au|\ge a|1-u|`$ for $`|u|\le1`$. The diagonal contributes at least $`-d\ln d`$. Expand $`-\ln|1-au|`$ in its absolutely convergent real Fourier series and use $`\overline{\widehat\nu(k)}=d^{-1}\sum_i w_i^k`$ to get (4).

For every union $`A`$ of $`1\le J\le d`$ arcs, writing $`|A|`$ for Haar measure,

```math
 \nu(A)\le |A|+C\sqrt{J/d}
                   +C\sqrt{\mathcal E J\ln(2d/J)}.                         \tag{5}
```

Here are the smoothing details. Let $`P_a`$ be the Poisson probability kernel with Fourier multiplier $`a^{|k|}`$. Translation through $`t`$ turns changes the indicator of a union $`E`$ of at most $`J`$ arcs on a set of measure at most $`\min(1,2J|t|)`$ for $`|t|\le1/2`$. The kernel is bounded by $`C d^{-1}/(d^{-2}+t^2)`$. Parseval and integration against $`P_a(t)`$ consequently give

```math
 \sum_{k\ge1}(1-a^k)|\widehat {1_E}(k)|^2
                         \ll (J/d)\ln(2d/J).
```

Since $`k a^k\le(1-a^k)/(1-a)`$, Cauchy–Schwarz with (4) bounds $`|(\nu*P_a)(E)-|E||`$ by $`C\sqrt{\mathcal E J\ln(2d/J)}`$. Enlarge $`A`$ by $`\delta=1/\sqrt{dJ}`$ in both directions to make $`E`$. The Haar cost is at most $`2J\delta`$, and for each point of $`A`$ the probability of a Poisson displacement outside $`E`$ is at most $`C/(d\delta)`$. Therefore $`\nu(A)\le (\nu*P_a)(E)+C/(d\delta)`$. This proves (5), also when the enlarged intervals merge or cover the circle.

## Applying the bound to one dense collision

For a signed return of degree below $`n`$ we have $`|V|\le n`$ on the circle. At small $`h`$, (3) already implies $`d\gg n/\ln n`$. Bound the integral in (3) above by $`\ln B+\nu(A)\ln n`$ for $`A`$ the exceptional arcs, where we can assume $`1\le B\le n`$. For $`J`$ as in (1) one has $`J\le d`$, $`\sqrt{J/d}\ln n=O_C(1)`$, and

```math
 (\ln n)^2(\ln d+2H+2)\frac Jd\ln(2d/J)=O_C(1).
```

For example $`J/d\ll_C1/[(\ln n)^3\ln\ln n]`$, and $`x\ln(2/x)`$ is increasing near zero. Inserting (1), (4) and (5) into (3) now bounds $`F(\ln(1/h))/h`$ by a constant in terms of $`\kappa,B,C`$, proving the claimed lower bound. More generally any admissible upper bound for $`\ln B+\nu(A)\ln n`$ gives a quantitative test at varying parameters.

## A test on actual collisions even when every reversal returns

Collect any nonempty family of nonzero signed returns at the original $`y`$ for which the degree is below $`n`$ and the separate Fourier bounds (1) hold with common fixed constants. Each member may have a different exceptional set. Ignore its reversed value. Let $`G`$ be the monic gcd over the rationals after removing initial monomials and leading signs. Among the reciprocal irreducible nontorsion unit polynomials $`Q`$ dividing $`G`$ with $`Q(y)=0`$ modulo $`p`$, let $`a_p(G)`$ be the least log Mahler measure. Set it to $`+\infty`$ when the list is empty. Then

```math
                   h\ge c_{\kappa,B,C}\min(1,a_p(G)).                       \tag{6}
```

Indeed let $`P`$ be the single inverse label in (2). Every returning word whose polynomial is nonzero at its roots satisfies (3) since its resultant is a nonzero multiple of $`p`$. If $`h`$ lies below the positive constant already proved, (1) excludes (3) for each word separately. Thus $`P`$ divides all of them, is visible at the prescribed residue and has $`H\ll_\kappa h`$. This proves (6). In particular, if the observed returns have no common nontorsion reciprocal factor visible at $`y`$, they force positive-rate growth even when all their reversals return. Conversely, any fixed nontorsion unit with log measure below $`\ln2`$ has a fixed nonzero signed return. The conjugate box gives $`|S_j(\alpha)|\le e^{jH+O_\alpha(\ln j)}<2^j`$ for large enough $`j`$. This single return has bounded circle supremum and only finitely many nontorsion factors, so (6) detects a positive exponent at its high-order reductions with constants depending on the word. [Conjugate-box count](../../solved-conjectures/research/lehmer-mahler-measure/why-exact-subset-sum-minimizers-mix-exponent-classes.md#how-often-a-minimizer-can-descend-to-a-smaller-measure)

There is a genuine obstruction to requiring an asymmetric return at every multiplier. Let $`\alpha`$ be a fixed root of a reciprocal irreducible nontorsion unit polynomial with $`0<H<\ln2`$, for instance Lehmer's Salem polynomial. At a reduction root $`y`$, every signed word of degree below $`n`$ that vanishes at $`y`$ vanishes at $`\alpha`$ for sufficiently large $`p`$. A nonzero resultant would have absolute value at most $`n^d\exp(nH)<p`$. Reciprocity therefore makes all these returns vanish at $`y^{-1}`$ as well. The high-order reductions occur at positive density for this fixed source. These reductions illustrate the case with no asymmetric witnesses. The gcd test can still apply there. For varying multipliers the lower bound remains open when every available collection has an arbitrarily small marked factor or has large Fourier values on too much of the circle. [Fixed-source reductions of high order](../../solved-conjectures/research/lehmer-mahler-measure/the-exact-worst-exponents-for-reversing-binary-power-sums.md#uniform-bounds-and-dyadic-realization)
