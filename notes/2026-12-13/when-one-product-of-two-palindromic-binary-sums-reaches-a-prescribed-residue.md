# When one product of two palindromic binary sums reaches a prescribed residue

Let $`\alpha`$ be a reciprocal nontorsion unit, $`d=[\mathbb Q(\alpha):\mathbb Q]`$, $`H=\ln M(\alpha)`$ and $`Q=\ln p`$. Along any sequence with $`H\to0`$ and $`d\ln(2+Q/H)=o(Q)`$, take any scalar reduction $`x`$ at $`p`$ with $`x\ne x^{-1}`$. Write $`C_N(x)`$ for the ordinary width-$`N`$ binary palindromes reflected about the index $`N-1`$. At each fixed $`1/2<\theta<1`$ set $`r=\lceil\theta Q/H\rceil`$ and $`N=2r+1`$. Then at **every** such reduction the following hold.

For the product $`P`$ of two independent **fair binary palindromes**, the distribution on the entire field satisfies

```math
            \frac1p\sum_t|p\Pr(P=t)-1|^2\le p^{1-2\theta+o(1)}.        \tag{A}
```

In particular at most $`p^{2-2\theta+o(1)}`$ values are missing from the single product set. For two independent products $`P_1,P_2`$, simultaneously at every $`t\in\mathbb F_p`$,

```math
        p\Pr(P_1-P_2=t)=1+O\big(p^{1-2\theta+o(1)}\big).               \tag{B}
```

The same estimate holds for $`P_1+P_2`$. Thus four fair palindromes give nearly equal probabilities to every determinant, including the prescribed normalized one.

If $`\theta>3/4`$, the single product set $`C_N(x)C_N(x)`$ itself is all of $`\mathbb F_p`$. If $`\theta>2/3`$, three independent fair palindromes conditioned to be nonzero give nearly equal product probabilities to all nonzero targets. Four such factors suffice throughout $`\theta>1/2`$.

Both (A) and (B), and the assertions about two, three and four factors, hold as stated when each factor is an independent **ordinary fair binary sum at width $`r`$**, without reflection. This gives a result for the positive sums of the original consecutive powers. At width $`r`$ the logarithmic parameter is $`rH/Q\to\theta`$.

In particular, the first width $`N_\times`$ for which $`2ab=x^{N-1}`$ with $`a,b\in C_N(x)`$ satisfies

```math
             (1-o(1))Q/H\le N_\times\le(3/2+o(1))Q/H.                   \tag{1}
```

The lower bound holds for both parities. With $`j=N-1`$, a witness lifts to a nonzero algebraic integer $`w=2a(\alpha)b(\alpha)-\alpha^j`$, nonzero because $`\alpha^j`$ is a unit. The palindrome identity shows that $`w`$ vanishes at the two distinct marks $`x,x^{-1}`$ modulo $`p`$. Hence $`p^2`$ divides its norm and $`2Q\le2jH+d\ln(2N^2+1)`$. The upper bound follows by letting the fixed $`\theta`$ decrease to $`3/4`$. Whether the single prescribed product is attained at $`(1+o(1))Q/H`$ remains open here. [Two-reduction norm bound](when-one-palindromic-subset-sum-of-small-order-forces-binary-growth.md#the-first-width-for-a-prescribed-sum-of-eight-products)

## A binary digit split with two large trace supports

In $`K=\mathbb Q(\alpha)`$ put $`F=\mathbb Q(\alpha+\alpha^{-1})`$, and write $`\iota`$ for the involution taking $`\alpha`$ to $`\alpha^{-1}`$. At the chosen reduction consider the trace digits $`t_i=x^i+x^{-i}`$ for $`1\le i\le r`$. There is a partition of these positions into two masks such that their respective fair binary laws $`f,g`$, with supports $`B,C`$, satisfy

```math
         \|f\|_\infty,\|g\|_\infty\le p^{-\theta+o(1)},\qquad x^r(B+C)\subset C_N(x).    \tag{2}
```

For the partition choose $`s=2e`$ with $`e=[K:\mathbb Q(\alpha^s)]`$. Starting with $`s_0=2`$ and iterating $`s_{j+1}=2[K:\mathbb Q(\alpha^{s_j})]`$ produces a divisibility chain bounded by $`2d`$, hence a fixed point. Put $`\beta=\alpha^s`$. The measure identity gives $`\ln M(\beta)=2H`$. Partition the positions according to whether their residue in $`\{1,\ldots,s\}`$ lies in its first or second consecutive group of length $`e`$. For either mask, the corresponding $`e`$ consecutive powers of $`\alpha`$ are linearly independent over $`\mathbb Q(\beta)`$. Within each residue class the ordinary digit choices form consecutive binary powers of $`\beta`$ up to a nonzero factor. If their length is $`l`$, they have at least $`\exp(l I(2H))`$ distinct native values with $`I(z)=z+O(z^2)`$ as $`z\to0`$. By independence the counts multiply. The same native atom bound gives largest mass at most $`\exp(-l I(2H))`$ in each residue class. Independence in the power basis makes these atom bounds multiply as well. Each mask contains at least $`r/2-s`$ positions, and $`s\le2d`$. Each ordinary mask therefore has at least $`\exp(rH-o(Q))`$ native values. [Congruence classes and power degrees](../2026-12-09/how-many-subset-sums-a-slow-multiplier-reaches-at-longer-widths.md#choosing-separated-positions-for-every-lift) · [Finite binary atom bound](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

Sending each value $`u`$ to $`u+\iota u`$ costs at most $`(2r+1)^{d/2}`$ elements per fiber, since each mask lies in the ordinary support on $`\alpha,\ldots,\alpha^r`$. A nonzero difference of native trace digits has log absolute norm in $`F`$ at most $`rH+(d/2)\ln(2r)`$. This follows by using the bound $`2r\max(|\sigma\alpha|,|\sigma\alpha|^{-1})^r`$ at each embedding of $`F`$, with either extension $`\sigma`$ to $`K`$. At $`\theta<1`$ this norm is below $`p`$, so reduction preserves each trace support. Since $`d\ln(2r)=o(Q)`$, the reduced trace masks have the atom bounds in (2). Palindromization pairs positions $`r-i,r+i`$. Assign the independent central bit to the first mask, which preserves its atom bound and yields the ordinary fair palindrome law after multiplication by $`x^r`$. For unreflected fair sums at width $`r`$ use the same masks on $`0,\ldots,r-1`$ and omit the trace map. Their native differences have log absolute norm at most $`rH+d\ln(2r)<Q`$ eventually, so the same peak bounds hold. [Trace fiber packing](../../solved-conjectures/research/lehmer-mahler-measure/binary-subset-sums-of-the-reciprocal-trace-powers.md#how-many-native-sums-have-one-trace)

## The product probabilities

Use the fair mask laws $`f,g`$ of (2), and let $`\nu=f*g`$ denote their additive convolution on $`\mathbb F_p`$. This describes the law in the normalized trace coordinates of (2). Multiplying each sample by the common factor $`x^r`$ permutes nonzero product targets. We have $`\|\nu\|_\infty\le p^{-\theta+o(1)}`$. Its additive transform uses $`\widehat\nu(h)=\sum_z\nu(z)\exp(2\pi i h z/p)`$. Cauchy–Schwarz and additive Plancherel give

```math
       \sum_h |\widehat\nu(h)|\le
       \left(\sum_h|\widehat f(h)|^2\sum_h|\widehat g(h)|^2\right)^{1/2}
       \le p(\|f\|_\infty\|g\|_\infty)^{1/2}\le p^{1-\theta+o(1)} .                        \tag{3}
```

For a nonzero target $`t`$, the probability that two independent samples have product $`t`$ is $`\rho(t)=\sum_{z\ne0}\nu(z)\nu(t/z)`$. Expand both factors by additive inversion. The pair of zero frequencies contributes $`(p-1)/p^2`$. The other complete Kloosterman sums have absolute value at most $`2\sqrt p`$; with exactly one zero frequency their value is $`-1`$. Combining with (3) gives, uniformly in $`t\ne0`$,

```math
            p\rho(t)=1+O\left(p^{-1}+p^{3/2-2\theta+o(1)}\right).      \tag{4}
```

For $`\theta>3/4`$ every nonzero target therefore has positive probability, and zero has an explicit binary representation. [Weil's Kloosterman bound, Theorem 11.11](https://people.math.ethz.ch/~kowalske/ik-ant-exp-sums.pdf#page=14)

## Counting lifts in one modular quotient class

In trace coordinates work in $`E=F`$, and for unreflected digits take $`E=K`$. Write $`b=[E:\mathbb Q]\le d`$. All the native digits lie in a box $`|\sigma z|\le U_\sigma`$ with $`V=\prod_\sigma U_\sigma=p^{\theta+o(1)}`$, including both members of each complex pair. For traces one may use $`U_\sigma=(2r+1)\max(|\sigma'\alpha|,|\sigma'\alpha|^{-1})^r`$ with either extension $`\sigma'`$; for ordinary digits use $`U_\sigma=(r+1)\max(1,|\sigma\alpha|)^r`$. The width hypothesis absorbs $`d\ln(2r+1)`$. A prime ideal $`\mathfrak p`$ of the full ring of integers over the chosen scalar reduction has norm at least $`p`$.

A translate of a fractional ideal $`\mathfrak a`$ in an embedding box of radii $`W_\sigma`$ has at most $`C^b\max(1,\prod W_\sigma/N\mathfrak a)`$ points for an absolute $`C`$. Indeed every nonzero difference has absolute norm at least $`N\mathfrak a`$. Subdivide all real intervals and both dimensions at complex places by the common linear factor $`C'\max(1,(\prod W_\sigma/N\mathfrak a)^{1/b})`$. Two points in one cell would violate that norm bound.

Fix $`s\in\mathbb F_p^\times`$ and consider all pairs of nonzero native digits whose nonzero reductions satisfy $`u=sv`$. If the pairs span a plane over $`E`$, their number is at most $`C_2^b V^2/p`$. To see this, fix one pair $`(u_0,v_0)`$, put $`\mathfrak g=(u_0,v_0)`$ and set

```math
             D_\sigma=\max(|\sigma u_0|,|\sigma v_0|),\qquad
             G=\prod_\sigma D_\sigma/N\mathfrak g\le V .
```

The determinant $`w=u v_0-v u_0`$ lies in $`\mathfrak p\mathfrak g`$ because $`\mathfrak g`$ is coprime to $`\mathfrak p`$. Its embedding bounds are $`2U_\sigma D_\sigma`$. At least one $`w`$ is nonzero by the plane condition, giving $`2^b VG/p\ge1`$. The box bound now gives at most $`C_3^b VG/p`$ values of $`w`$. For each fixed $`w`$, differences of solutions are $`t(u_0,v_0)`$ with $`t\in\mathfrak g^{-1}`$ and $`|\sigma t|\le 2U_\sigma/D_\sigma`$. The same box bound yields at most $`C_4^b V/G`$ solutions at that determinant. Multiplication proves the count. Any nonempty class where this plane argument does not apply has a single exact quotient $`u/v`$ in $`E`$.

We also need a native bound. For every fixed nonzero $`z`$ the number of pairs of native digits with $`uv=z`$ is $`\exp(o(Q))`$. Indeed $`\ln |N(z)|\le 2\ln V=O(Q)`$. Split the prime divisors of its ideal at norm $`Z=(Q/(b\ln(2Q)))^{1/2}\to\infty`$. At most $`b Z`$ smaller prime ideals occur, with each exponent $`O(Q)`$. The sum of the exponents on all larger primes is $`O(Q/\ln Z)`$. Consequently the number of possible ideals $`(u)`$ has logarithm $`O(b Z\ln(2Q)+Q/\ln Z)=o(Q)`$. For fixed $`(u)`$, the integers $`\lfloor\ln(U_\sigma/|\sigma u|)\rfloor`$ are nonnegative and at most $`O(Q)`$, since $`|N(u)|\ge1`$. There are $`\exp(o(Q))`$ such lists. Two generators in a given list differ by a unit factor of modulus at most $`\mathrm e`$ at every embedding. The box count on the unit ideal gives at most $`C^b`$ such factors. Once $`u`$ is fixed, $`v`$ is determined.

## From quotient probabilities to product probabilities

Condition the fair law $`\nu`$ on nonzero digits to get $`\lambda`$ on $`\mathbb F_p^\times`$. The discarded mass is at most $`p^{-\theta+o(1)}`$. Extending $`\lambda`$ by zero at the origin preserves the additive Fourier bound $`\sum_h|\widehat\lambda(h)|\le p^{1-\theta+o(1)}`$, since removing $`\nu(0)`$ costs at most $`p\nu(0)`$ before normalizing. Each nonzero digit still has a unique native lift, now sampled with maximum probability $`p^{-\theta+o(1)}`$.

The quotient law of two independent samples is $`q(s)=\sum_z\lambda(sz)\lambda(z)`$. Additive Plancherel gives $`p q(s)-1=\sum_{h\ne0}\widehat\lambda(h)\overline{\widehat\lambda(sh)}`$ up to interchanging the conjugate factors. For each fixed $`h\ne0`$ the argument $`sh`$ ranges over the whole multiplicative group. Thus (3) gives

```math
  \sum_{s\ne0}|q(s)-1/(p-1)|
     \le p^{-1}\left(\sum_{h\ne0}|\widehat\lambda(h)|\right)^2+p^{-1}
     \le p^{1-2\theta+o(1)}.                                           \tag{5}
```

In the plane classes the count of lifts times the squared peak mass bounds $`q(s)`$ by $`p^{-1+o(1)}`$. Hence the contribution of these classes to $`(p-1)\sum_s|q(s)-1/(p-1)|^2`$ is at most $`p^{1-2\theta+o(1)}`$ by (5). Classes with $`q(s)\le 1/(p-1)`$, including empty classes, obey the same estimate. In the remaining classes all pairs at a given $`s`$ have the same exact native quotient. Their total $`\sum q(s)^2`$ is bounded by the collision probability of native quotients of two independent conditioned digits. Interchanging the middle factors in the cross-product equality gives exactly the collision probability of native products. The native pair count bounds the largest product probability by $`p^{-2\theta+o(1)}`$, and hence also the collision probability. Multiplying by $`p-1`$ proves the same bound on the squared relative error contributed by these remaining classes.

Let $`a_\chi=\sum_z\lambda(z)\chi(z)`$ for the multiplicative characters. Quotient and product laws have multiplicative transforms $`|a_\chi|^2`$ and $`a_\chi^2`$, respectively. Multiplicative Plancherel therefore gives both laws the same mean-square relative error,

```math
                    \sum_{\chi\ne1}|a_\chi|^4\le p^{1-2\theta+o(1)}.    \tag{6}
```

For the unconditioned product the probability of zero is at most $`2p^{-\theta+o(1)}`$ and the nonzero part is a constant multiple of the conditioned law. Including the zero target therefore gives (A). Subtract the uniform distribution from this product law. Its squared Euclidean norm is at most $`p^{-2\theta+o(1)}`$ by (A). The convolution of the centered law with itself or its reflection has maximum absolute value at most that squared norm, proving (B) with either sign. Scaling all traces by $`x^r`$ just permutes the targets. In particular the first width for the normalized determinant $`2(ad-bc)=x^{N-1}`$ is $`(1+o(1))Q/H`$ by (B) and the two-reduction norm lower bound. This argument also gives the probabilities for independent **fair** words on each entry.

Finally $`\sum_\chi|a_\chi|^2=(p-1)\sum_z\lambda(z)^2\le p^{1-\theta+o(1)}`$. Cauchy–Schwarz between this bound and (6) gives $`\sum_{\chi\ne1}|a_\chi|^3\le p^{1-3\theta/2+o(1)}`$. Multiplicative Fourier inversion gives a relative error at most this quantity at every nonzero target for three factors, and at most the right side of (6) for four factors. These give the claimed uniform individual-prime statements.

## Triangles at every prescribed binary point

Let $`D`$ be the ordinary binary support at width $`r`$ or the palindromic support at width $`2r+1`$, with the fair law in either case. Fix **any** point $`P_0\in D^2`$. For two independently sampled points $`P_1,P_2`$ with independent fair coordinates, uniformly in both the anchor and $`t\in\mathbb F_p`$ one has

```math
         p\Pr\big(\det(P_1-P_0,P_2-P_0)=t\big)
                    =1+O\big(p^{1-2\theta+o(1)}\big).                   \tag{7}
```

Thus the signed doubled area of a triangle has the same leading probability at every prescribed vertex, including for nonzero prescribed areas. To see this, translate each coordinate law by the corresponding coordinate of the anchor. In trace coordinates divide the common scale $`x^r`$ out first. A translated native digit still has embedding radii at most $`2U_\sigma`$; the extra factor in their product is $`2^b=p^{o(1)}`$. The peak bound and the absolute values of the additive Fourier coefficients are unchanged by translation. The quotient-class and native divisor estimates therefore prove (6) uniformly for the nonzero-conditioned version of **each** translated law. The product of samples from the two different translated laws has nonprincipal multiplicative Fourier mass bounded by Cauchy–Schwarz between their two fourth-moment bounds. Adding the zero mass back gives (A) for this mixed product. Conditional on the fixed anchor, the two terms of the determinant are independent copies of that product. The convolution estimate proving (B) gives (7).

## An unconditional example at every prime reduction of Lehmer's number

Fix a Salem number $`1<\alpha\le\sqrt2`$, so $`H=\ln\alpha`$. The same support conclusions hold at every sufficiently large scalar reduction of this fixed number, with (A), (B), and (7) for the following choice of binary words. Split the consecutive positions into even and odd exponents. Each mask of length $`l`$ uses powers of $`\beta=\alpha^2\le2`$ up to a common nonzero factor, with $`l=r/2+O(1)`$. For each integer $`0\le j<\lfloor\beta^l\rfloor`$ choose its greedy binary approximation from below using powers $`1,\ldots,\beta^{l-1}`$. At each descending exponent $`i`$ the current remainder is below $`\beta^{i+1}`$, so after using $`\beta^i`$ when it fits the remainder is below $`\beta^i`$. The final sum belongs to $`(j-1,j]`$, giving different values for different $`j`$. Use the uniform law on these representatives, independently on the two masks. Its peak on either native mask is $`\exp(-rH+O_\alpha(1))`$. Trace folding loses at most a polynomial factor in $`r`$, since the field is fixed. Give the central bit either a fair or a fixed value. Thus (2) and the proof after it apply with $`d\ln(2r)=O_\alpha(\ln Q)=o(Q)`$. These laws are supported on actual binary words throughout.

In particular, at Lehmer's degree-ten number the first width at which a normalized four-palindrome determinant equals $`1/2`$ and the first width at which all determinant values occur both equal $`(1+o(1))\ln p/\ln\alpha`$ at **every** sufficiently large scalar reduction. The normalized target means $`2(ad-bc)=x^{N-1}`$ before dividing the entries by their common central power at odd widths. The norm argument excludes all earlier widths of either parity. The first corresponding ordinary width for a difference of two products to attain $`1/2`$ or cover the field is $`(1+o(1))(\ln p)/(2\ln\alpha)`$, using $`p\mid N_{K/\mathbb Q}(2D-1)`$ for the lower bound. These fixed-source probability estimates use the greedy distribution on each mask.

## Even widths and nonsplit reciprocal reductions

The trace-coordinate statements (A)–(B) and (7) also apply at even palindrome width $`N=2r`$. The common field scale is then $`x^{r-1}(1+x)`$. For a binary word on indices $`0\le i<r`$ with ordinary native value $`u`$, the normalized palindrome equals $`(\alpha u+\iota u)/(1+\alpha)`$. Its individual coefficients are $`\alpha^{-i}(\alpha^{2i}-\alpha^{2i-1}+\cdots-\alpha+1)`$, invariant integral Laurent polynomials and hence polynomials in $`\alpha+\alpha^{-1}`$ with integer coefficients. Radii $`(2r+2)^2\max(|\sigma'\alpha|,|\sigma'\alpha|^{-1})^r`$ suffice, still giving $`V=p^{\theta+o(1)}`$. Differences of ordinary mask values in a common folded fiber satisfy $`\iota v=-\alpha v`$. At $`|\sigma'\alpha|\le1`$ the direct expansion gives $`|\sigma' v|\le r`$; at the other embeddings apply the same bound to $`\iota v`$ and divide by $`|\sigma'\alpha|`$. The differences lie in a line over $`F`$ with real Minkowski dimension $`d/2`$, so the same integral norm packing gives the loss $`(2r+1)^{d/2}`$. This preserves both mask peak estimates and the quotient-class proof. [Even-width normalized coefficients and trace fibers](how-many-sites-a-difference-of-two-products-of-binary-words-needs.md#word-probabilities-and-the-number-of-native-factorizations)

The odd and even proofs take place entirely in the scalar reduction of the trace field. They therefore give the same statements for normalized palindrome values at nonsplit roots $`x\in\mathbb F_{p^2}`$ with $`x^p=x^{-1}\ne x`$, where $`x+x^{-1}\in\mathbb F_p`$. To read actual products or areas multiply their scalar targets by the square of the common field scale. This extension concerns the normalized palindromic laws; the ordinary sum assertions above use scalar reductions of the unit itself.
