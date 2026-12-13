# Every mixed product of two Lehmer conjugates separates binary words

Let $`\lambda=1.1762808\ldots`$ be Lehmer's degree-ten Salem number. Pair its conjugates by inversion. If $`\alpha`$ is the product of conjugates chosen from **different** pairs, every finite binary word has a different value at $`\alpha`$ from every other word of the same width. For every sufficiently large prime and every degree-one reduction $`x`$ of $`\alpha`$, all $`2^m`$ ordinary subset sums of $`1,x,\ldots,x^{m-1}`$ are distinct at $`m=\lfloor(\log_2p)/2\rfloor`$.

The eight contracting conjugates of $`\alpha`$ even separate infinite binary sequences. A finite decoder uses six linear tests and at most six successive digits per candidate prefix. For comparison, the infimum of the absolute tail among individual real linear tests normalized to one at the initial site lies strictly between $`1.0225`$ and $`1.0228`$. [Exact rational verifier](verify_lehmer_pair_product_decoder.py)

## The degree and the contracting places

Write $`q=1/\lambda`$. The degree-ten Salem polynomial is $`L(X)=X^5 R(X+X^{-1})`$ with $`R(s)=s^5+s^4-5s^3-5s^2+4s+3`$. Its trace quintic is irreducible modulo two. Sign changes at the endpoints of the intervals $`(-2,-3/2),(-3/2,-1),(-1,0),(0,1),(2,3)`$ give all five trace conjugates. At a real embedding sending a trace to the interior of $`(-2,2)`$ its square minus four is negative. Thus adjoining a root of $`X^2-sX+1`$ gives degree two, and $`L`$ is irreducible. [Trace and Salem root certificates](verify_three_power_decoder.py)

Modulo three the trace polynomial factors as $`X\Phi_5(X)`$. The quartic is irreducible because three has order four modulo five. The trace Galois group is transitive and contains a four-cycle fixing one point. The stabilizer of that point acts transitively on the other four, proving double transitivity. Complex conjugation in the splitting field of $`L`$ flips the members of all four circle pairs and fixes the two real roots individually. Its Galois conjugates flip every pair except any chosen one. Composing such flips generates all even-parity pair flips, so either of two specified pair signs can be changed by compensating at a third pair. The forty formal mixed-product labels therefore form one orbit. [Dedekind's factorization and cycle-type theorem](https://kconrad.math.uconn.edu/blurbs/gradnumthy/galois-Q-factor-mod-p.pdf#page=1)

No two labels in this orbit have equal value. Move the first label to $`q\xi`$, where $`\xi`$ is a specified circle conjugate. Every mixed label of modulus $`q`$ consists of $`q`$ and one circle conjugate, and these eight products are distinct. Hence $`[\mathbb Q(\alpha):\mathbb Q]=40`$. Eight conjugates have modulus $`q`$, eight have modulus $`\lambda`$, and twenty-four have modulus one. In particular $`M(\alpha)=\lambda^8<4`$.

## Six tests on the ternary difference of two words

List the four nodes $`z_1,\ldots,z_4`$ in the upper half-plane among the eight contracting conjugates, in increasing order of real part. For a real vector $`v\in\mathbb R^8`$ put

```math
 K_i(v)=\sum_{h=1}^4\big(v_h\Re z_h^i+v_{h+4}\Im z_h^i\big).
```

If a signed binary difference vanishes at $`\alpha`$, all its conjugate values vanish. Strip the first zero digits of the difference and normalize the first remaining digit to one. The following table excludes all possible continuations using only the four upper nodes. In a row the initially specified coefficients are $`b_0=\cdots=b_{k-1}=1`$, followed by the indicated candidate $`b_k`$. The exact inequality for every listed digit is

```math
             \sum_{i=0}^{k-1}K_i(v)+b_k K_k(v)
                       > \tfrac1{100}+\sum_{i>k}|K_i(v)|.                \tag{1}
```

| $`k`$ | Excluded $`b_k`$ | Real weights | Imaginary weights |
| --- | --- | --- | --- |
| 1 | −1, 0 | 2, 2, 1, 1 | −1, 0, 1, 0 |
| 2 | −1, 0 | 0, 1, 2, 1 | 1, 1, 2, 1 |
| 3 | −1, 0 | 2, 0, −1, 1 | −1, 0, 1, 1 |
| 4 | −1, 0 | 0, 1, 1, 0 | 1, 1, 0, 0 |
| 5 | −1, 0 | 1, 1, 2, −1 | 0, 1, 0, 1 |
| 5 | 1 | 1, 3, 0, 2 | 2, 1, 0, 0 |

In succession the first four rows force $`b_1=b_2=b_3=b_4=1`$. The last two exclude all three values at site five. A finite word is padded with zeros. The same inequalities hold for convergent infinite differences with these signed coefficients. Since each vector has coefficient one-norm at most nine, if two sequences first differ at site $`j`$, their values on at least one of the four upper nodes differ by more than $`q^j/900`$ in complex modulus.

The verifier isolates the five relevant real algebraic roots by rational bisection, forms enclosing complex rectangles for the $`z_h`$, and computes their powers to index 80 on a grid of mesh $`10^{-9}`$. Each complex power has error below $`48\cdot10^{-9}`$ by the contracting recurrence. Beyond index 80 the total omitted absolute tail is at most $`\|v\|_1(0.851)^{81}/(1-0.851)`$. The script subtracts both errors before checking the rational margin in (1).

For an explicit first-bit decoder, try the 64 candidate prefixes of length six on the four complex readings. Under each of the six tests subtract the candidate prefix contribution. The remaining reading must belong to the interval with endpoints $`\sum_{i>5}\min(0,K_i(v))`$ and $`\sum_{i>5}\max(0,K_i(v))`$. A genuine prefix passes. Two passing prefixes with different initial bits would violate (1) on their difference: adding the intervening digits up to site five reduces the left side by at most the corresponding part of the absolute tail. Thus the surviving candidates agree on bit zero. Subtract that bit from each reading, divide by the respective node, and repeat.

## The best individual linear test

Let $`T_*`$ be the infimum of $`\sum_{i\ge1}|K_i(v)|`$ over vectors normalized by $`K_0(v)=1`$. To certify a lower bound, put $`s=q+q^{-1}`$ and

```math
                H(Z)=\left.\frac{L(U)}{1-sU+U^2}\right|_{U=Z/q}.
```

This is a constant-one polynomial of degree eight whose roots are precisely the contracting nodes. The verifier supplies a constant-one rational cofactor of degree 52 such that its product with $`H`$ has all nonconstant coefficients of magnitude less than $`0.97794`$. Applying any normalized test to this zero relation shows $`T_*\ge1/0.97794>1.0225`$. For the upper bound use the following weights divided by $`999999`$:

```math
               (178691,320763,297146,203399,8070,-19035,146187,229989).
```

The initial response is one. The same interval estimates through site 80 and the geometric remainder put the absolute tail below $`1.0228`$. Thus the restriction to three possible signed differences at each site is essential to the six tests in (1).

## Products in one prime field

A nonzero signed difference at the mixed product has norm at most $`m^{40}\lambda^{8(m-1)}`$ at width $`m`$. Since $`8\log\lambda<2\log2`$, this bound is less than $`p`$ for all sufficiently large primes at the stated width. The characteristic-zero separation thus transfers to every degree-one reduction. The same proof applies at any width $`n`$ with $`40\log n+8(n-1)\log\lambda<\log p`$.

In particular take a sufficiently large prime splitting completely in the splitting field. Among the 55 unordered products of the ten conjugates, allowing repetition, the five reciprocal pairs give the multiplier one and exactly $`m+1`$ subset sums. For the ten squares, the logarithm of the support size is $`2m\log\lambda+O(\log m)`$. Each of the forty remaining product labels gives exactly $`2^m`$ subset sums, while each individual constituent has log support $`m\log\lambda+O(\log m)`$.

For the square estimate, $`\lambda^2`$ is the sole expanding conjugate of its unit and $`1<\lambda^2<2`$. The infinite binary fractional-digit expansion covers the full interval $`[0,1/(\lambda^2-1)]`$. Truncation after $`m`$ positions gives at least $`\lambda^{2m}`$ distinct finite values. The embedding box contributes at most a polynomial factor in $`m`$ beyond that, and the elementary signed-difference norm bound transfers the partition. The identical argument at $`\lambda`$ gives the constituent estimate. [Real interval and embedding bounds](how-a-square-root-acts-on-the-slow-fourier-modes-at-one-prime.md#consequences-for-an-improvement-at-fixed-spacing-two)

## All mixed pairs of a bounded Salem number at sufficiently large degree

Fix $`B>0`$. There is a degree $`d_0(B)`$ such that the following holds for every Salem number $`\lambda`$ of degree $`d\ge d_0(B)`$ and $`H=\log\lambda\le B`$. For **every** product $`\alpha`$ of two conjugates from different reciprocal pairs, a single real linear reading of its contracting conjugates separates the first binary digit from all later digits. Its binary words of every finite width are distinct. Infinite binary sequences have distinct vectors of values on those contracting conjugates.

To see this, send the first conjugate to $`q=\lambda^{-1}`$ by a Galois automorphism. The second becomes a circle conjugate $`\xi`$, since the only conjugates off the unit circle are $`q`$ and its inverse. Put $`N=[\mathbb Q(q,\xi):\mathbb Q(q)]`$. The stabilizer of $`q`$ fixes both real conjugates. It therefore supplies $`N\le d-2`$ distinct circle conjugates $`\xi_1,\dots,\xi_N`$ and equally many distinct conjugates $`z_i=q\xi_i`$ of $`\alpha`$. The two numbers $`q,\xi`$ are multiplicatively independent. In a relation $`q^a\xi^b=1`$, absolute values force $`a=0`$, and $`\xi`$ has infinite order.

Both numbers have absolute logarithmic Weil height $`H/d`$, and their joint degree is $`dN`$. The two-dimensional Amoroso–David height bound with $`\varepsilon=1/6`$ gives $`H/d\ge c(dN)^{-2/3}`$ for an absolute $`c>0`$. Consequently $`NH\ge c^{3/2}\sqrt{d/H}`$. Uniformly for $`H\le B`$, this exceeds $`(1+\log(d+1))/2`$ for all sufficiently large $`d`$. In particular

```math
  2NH>(N+1)\log(N+1)-N\log N .
```

Here we used $`N\log(1+1/N)<1`$. [Amoroso, *Small points on a multiplicative group and class number problem*, Theorem 1.4](https://www.numdam.org/item/JTNB_2007__19_1_27_0.pdf#page=5)

Set $`r^2=N/(N+1)`$. The strict inequality gives $`q^{2N}<r^{2N}(1-r^2)`$, in particular $`q<r`$. For $`w_i=z_i/r`$, consider sequences $`f_k=\sum_i c_iw_i^k`$ normalized by $`f_0=1`$. Their Gram matrix $`G_{ij}=(1-w_i\overline w_j)^{-1}`$ is positive definite by the Vandermonde determinant on the first $`N`$ sites. The identity $`G-\mathbf{1}\mathbf{1}^*=\mathop{\mathrm{diag}}(w_i)G\mathop{\mathrm{diag}}(\overline w_i)`$ and the matrix determinant lemma give $`\mathbf{1}^*G^{-1}\mathbf{1}=1-(q/r)^{2N}`$. Minimizing the quadratic form subject to $`f_0=1`$ yields a sequence for which

```math
 \sum_{k\ge0}|f_k|^2=\frac1{1-(q/r)^{2N}}.
```

Let $`K_k=\Re(r^kf_k)`$. The reading $`L((a_i)_i)=\Re\sum_i c_i a_i`$ has responses $`K_k=L((z_i^k)_i)`$ and $`K_0=1`$. Cauchy–Schwarz gives

```math
 \sum_{k\ge1}|K_k|
 \le \sqrt{\frac{r^2}{1-r^2}}\,
       \sqrt{\frac{(q/r)^{2N}}{1-(q/r)^{2N}}}<1.
```

The possible first-bit-zero readings and first-bit-one readings lie in disjoint closed intervals since the length of the interval of tail readings is at most this sum. After decoding one bit, subtract it in all coordinates, divide each coordinate by its node, and iterate. For finite words a collision at $`\alpha`$ would also hold at all its conjugates, contradicting this decoder.

## Simultaneous reduction at primes

For a fixed Salem source covered by the preceding theorem, every mixed product retains all $`2^m`$ binary sums at every degree-one reduction outside a set of $`O_\lambda(X^{(\log_2 3)/2})`$ primes in $`[X,2X)`$, where $`m=\lfloor(\log_2 p)/2\rfloor`$. In particular, among primes splitting completely in its fixed splitting field the surviving primes have relative density one. The preceding degree-ten result has the stronger conclusion for every sufficiently large prime.

More generally, fix $`B>0`$ and take any integer degree cutoff $`D=D(X)=o(\log X)`$. One exceptional set of at most $`X^{(\log_2 3)/2+o(1)}`$ primes in $`[X,2X)`$ suffices simultaneously for every Salem source with $`d_0(B)\le d\le D`$, $`H\le B`$, every mixed product and every degree-one reduction. The same bound allows lower-degree sources whenever the native binary injectivity for the products in question is known separately.

Indeed, pad all signed words in the dyad to width $`n=\lfloor(\log_2(2X))/2\rfloor`$. If $`F`$ is a nonzero signed difference, then $`F(\alpha)`$ is a nonzero algebraic integer. With $`d_\alpha=[\mathbb Q(\alpha):\mathbb Q]\le d^2`$ and $`\log M(\alpha)=d_\alpha h(\alpha)\le 2dH`$, its absolute norm satisfies

```math
 \log |\mathop{\mathrm{Norm}} F(\alpha)|\le d^2\log n+2dB(n-1).
```

A prime in the dyad with a collision divides this integer, which has at most its displayed logarithmic bound divided by $`\log X`$ such prime divisors. For a fixed source this is $`O_\lambda(1)`$. In the varying catalogue it is a polynomial in $`\log X`$. There are fewer than $`3^n`$ nonzero signed words, $`O(D^2)`$ choices of a pair per source, and $`\exp(O_B(D))`$ possible minimal polynomials. The last bound follows by summing formula (5) of Dubickas and Konyagin over the degrees at the fixed cap $`M\le e^B`$. Multiplication gives the asserted count. [Dubickas and Konyagin, *On the number of polynomials of bounded measure*, formula (5), p. 328](https://matwbn.icm.edu.pl/ksiazki/aa/aa86/aa8643.pdf#page=4)

## Which products of arbitrarily many conjugates have a collision

After increasing $`d_0(B)`$, there is a classification for the entire multiplicative group generated by the conjugates of each Salem number of degree $`d\ge d_0(B)`$ and log measure $`H\le B`$. A group element has a collision between two ordinary finite binary words of the same width precisely when it is the identity or a power $`u^a`$ of one conjugate with $`0<|a|H<\log2`$. Every element using two or more distinct reciprocal pairs has a single real linear first-bit decoder on its contracting conjugates. Both the exponent sizes and the number of pairs in this statement are unrestricted.

Choose representatives $`u_1,\ldots,u_{d/2}`$ for the reciprocal pairs. They are multiplicatively independent. Indeed, to test the exponent of $`u_i`$ in any multiplicative relation send $`u_i`$ to $`\lambda`$ by an embedding. Every other pair then gives a number of modulus one, forcing that exponent to vanish. Thus the group elements have unique exponent vectors. Write $`\alpha=\prod_i u_i^{a_i}`$ and let $`t`$ be the number of nonzero $`a_i`$. If $`D_\alpha=[\mathbb Q(\alpha):\mathbb Q]`$, its log measure is exactly

```math
 \log M(\alpha)=D_\alpha h(\alpha)
               =\frac{D_\alpha H}{d}\sum_i|a_i|.
```

Indeed, averaging over the full Galois group, each $`u_i`$ maps to each individual real conjugate with probability $`1/d`$. At either such event all other representatives have modulus one. The positive part of the logarithm of the product therefore has the stated average.

For $`t\ge2`$ orient every active pair so its exponent is positive. Mark two ordered active representatives. The Galois orbit of the marked pair has size $`dN`$, where $`NH\ge c_B\sqrt d`$ by the preceding two-number height estimate after sending the first to $`q`$. Given any conjugate of $`\alpha`$, uniqueness of its exponent vector permits at most $`t(t-1)`$ ordered images of the marks. Therefore $`D_\alpha\ge dN/[t(t-1)]`$, and

```math
 \log M(\alpha)\ge\frac{c_B\sqrt d}{t-1}.
```

There is also a bound independent of $`H`$. Complex conjugation flips the signs at all pairs except the real one. By transitivity its conjugates realize such a flip with any prescribed omitted pair. Composing two of them flips just their two omitted pairs. All even sign changes thus occur. At least $`2^{t-1}`$ changes have distinct restrictions to the active pairs, so $`D_\alpha\ge2^{t-1}`$. The two-number height estimate and $`N\le d`$ also give $`H\ge c' d^{-1/3}`$ with an absolute $`c'>0`$.

For $`2\le t\le8\log d`$, the first bound on $`\log M(\alpha)`$ grows faster than $`\log D_\alpha\le t\log d`$, uniformly in $`t`$. For $`t>8\log d`$, the exact formula and the sign-change bound give $`\log M(\alpha)\ge c'2^{t-1}t/d^{4/3}`$, which grows faster than $`d\log d\ge\log D_\alpha`$. Here $`D_\alpha\le d^t`$ since the images of the $`t`$ ordered active representatives specify the product. For large enough $`d`$, in both ranges

```math
 2\log M(\alpha)>(D_\alpha+1)\log(D_\alpha+1)-D_\alpha\log D_\alpha.
```

For completeness, set $`r^2=D_\alpha/(D_\alpha+1)`$ and keep as nodes precisely the conjugates $`z`$ of $`\alpha`$ with $`|z|<r`$. Since $`\alpha`$ is a unit, its log measure is the sum of $`-\log |z|`$ over all contracting conjugates. Thus $`\sum_{|z|<r}\log(r/|z|)\ge\log M(\alpha)+D_\alpha\log r`$. The last strict inequality shows that $`P=\prod_{|z|<r}|z/r|^2<1-r^2`$. The same Gram argument applied to these nodes gives a real test with initial response one and absolute tail at most $`\sqrt{r^2P/((1-r^2)(1-P))}<1`$. This proves the assertion for every mixed product.

It remains to check one active pair. At a real conjugate of its power or inverse the positive multiplier is $`R=\lambda^{|a|}`$. If $`R\ge2`$, the highest differing site strictly dominates the preceding sites in a finite signed word. If $`1<R<2`$, the number of width-$`n`$ native sums is $`O_{\lambda,a}(n^d R^n)`$ by the fixed embedding lattice argument above. This is less than $`2^n`$ for all sufficiently large $`n`$. For the identity, the width-two words with a single one already collide.

One prime transfer works simultaneously for a growing number of these group elements. Fix $`B`$ and let $`D=D(X)`$ and $`Q=Q(X)\ge1`$ be positive integer bounds with $`D\log(2Q+1)=o(\log X)`$. Outside $`X^{(\log_2 3)/2+o(1)}`$ primes in $`[X,2X)`$, the entire width-$`m`$ native binary partition is preserved for every covered source of degree $`d\le D`$ and every vector with $`\max_i|a_i|\le Q`$, at every degree-one reduction of the associated unit. In particular all mixed products in this box retain $`2^m`$ distinct sums. To see this, both the number of possible vectors per source and the degree of each associated unit are at most $`(2Q+1)^{d/2}`$. The exact height formula gives $`\log M(\alpha)\le D_\alpha BQ/2`$. The preceding signed-word norm argument, applied only to nonzero native differences and summed over the fixed-cap catalogue, gives the exceptional set. Native zero differences always remain zero upon reduction.

For a fixed single-pair power below the threshold, its collision occurs at every sufficiently large width, with the threshold allowed to depend on the source and the power. For varying sources the transfer preserves exactly the collisions already present at the specified width.
