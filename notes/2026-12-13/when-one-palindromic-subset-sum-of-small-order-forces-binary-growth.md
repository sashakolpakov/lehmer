# When one palindromic subset sum of small order forces binary growth

For $`n=\lceil\log_2 p\rceil`$, take a multiplier $`x\in\mathbb F_p^\times`$ of multiplicative order greater than $`\sqrt p`$. Write $`Y`$ for the number of ordinary binary subset sums of $`1,x,\ldots,x^{n-1}`$. A palindrome here is a zero-one polynomial $`W`$ of degree below $`n`$ satisfying $`W(T)=T^jW(T^{-1})`$ for some $`1\le j\le2n-2`$. Its reflection center is $`j/2`$. This includes every sum of two distinct sites. Set $`s=\log_2 3`$, and let $`B=\log_2(1.176280818\ldots)=0.2342325\ldots`$, using Lehmer's number in this definition.

On one density-one set of primes, for every such $`x`$ with $`Y\le p^B`$ and **every** palindrome with $`W(x)\ne0`$,

```math
        \ln\mathop{\rm ord}_p W(x)
            \ge \tfrac12\ln p-\tfrac{s}{4}\ln Y
                  -O\!\left(\ln(2n)+\frac{\ln Y}{\ln\ln(3Y)}\right).   \tag{1}
```

Consequently if **one** nonzero palindromic sum has order at most $`p^{1/2-\eta}`$ for fixed $`0<\eta<1/2`$, the original, unrestricted binary subset sums satisfy

```math
                         Y\ge p^{\min(B,\,4\eta/s)-o(1)} .              \tag{2}
```

For instance an order at most $`p^{0.45}`$ certifies at least $`p^{0.12618-o(1)}`$ ordinary sums. For two-site words the stronger conclusion is $`Y>p^B`$ whenever the order is at most $`p^{1/2-\eta}`$. Along a sequence with $`Y=p^{o(1)}`$, every nonzero palindromic sum has order at least $`p^{1/2-o(1)}`$. The existence of a palindrome meeting the premise of (2) at the outstanding multipliers remains open.

## Counting possible palindromic values before reduction

On a density-one set the low-support factor theorem for $`Y\le p^B`$ gives a marked nontorsion reciprocal unit $`\alpha`$ of degree $`d\le n`$ with $`M(\alpha)<2`$. Its minimal polynomial vanishes at $`x`$ modulo $`p`$ and the whole binary partition at width $`n`$ lifts, so the number $`R`$ of distinct binary values at $`\alpha`$ is exactly $`Y`$. This uses the proven low-support implication at the specified threshold. The threshold refers to the known algebraic number and does not assume its minimality. [Factor theorem and explicit threshold](../../solved-conjectures/research/lehmer-mahler-measure/how-many-multipliers-can-have-binary-support-below-the-lehmer-number-threshold.md)

Write $`\iota(\alpha)=\alpha^{-1}`$ for the resulting field involution. For any palindromic value $`b=W(\alpha)`$ at index $`j`$ one has $`\iota(b)=\alpha^{-j}b`$. If $`b\ne0`$ were a root of unity, the quotient $`b/\iota(b)=\alpha^j`$ would also be a root of unity. This is impossible since $`j\ge1`$. A zero native value reduces to zero and hence never enters (1).

Let $`C_j`$ be the set of native values of all these palindromes with fixed $`j`$. The map $`(u,v)\mapsto u+\alpha v`$ is injective on $`C_j^2`$. Indeed differences $`U,V`$ of elements of $`C_j`$ obey the same involution law. If $`U+\alpha V=0`$, applying $`\iota`$ and multiplying by $`\alpha^j`$ gives $`U+\alpha^{-1}V=0`$, so $`U=V=0`$. All the sums lie in $`2A_{n+1}(\alpha)`$, where $`A_m(\alpha)`$ denotes the native binary support of width $`m`$. For any binary cube image $`A`$ in an abelian group the face-count inequality gives $`|2A|\le |A|^s`$. Thus

```math
                 |C_j|\le |A_{n+1}(\alpha)|^{s/2}\le(2R)^{s/2}.        \tag{3}
```

Here a factor two accounts for the one extra position. For the cube inequality, each lexicographically first ternary representative of a sum in $`2A`$ gives a distinct face in the family of first binary representatives by splitting its digits coordinatewise. Every binary vertex of that face is first, since replacing it by an earlier representative would also improve the ternary word. A binary family with $`a`$ vertices contains at most $`a^s`$ faces by slicing one coordinate and induction. For slice sizes $`v\ge w`$, the induction bound is $`v^s+2w^s\le(v+w)^s`$. [Binary cube face count](../../solved-conjectures/research/lehmer-mahler-measure/how-many-multipliers-can-have-binary-support-below-the-lehmer-number-threshold.md#how-many-signed-differences-a-binary-support-can-have)

## Primes at which a palindromic value has small order

Work on dyads $`X=2^k<p\le2X`$ of fixed width $`n=k+1`$. For each polynomial of the indicated degree and measure fix a complex root, its support size $`R`$, and all the nonzero palindromic values. Split the possibilities into bands $`T/2<R\le T`$ with dyadic $`T\le 2(2X)^B`$. The first $`d`$ powers form a rational basis, so $`2^d\le R`$. The number of candidate polynomials in this band is at most $`\exp(C_0\ln T/\ln\ln(3T))`$, by the bounded-measure count in degrees through $`\log_2 T`$. [Bounded-measure polynomial count](../2026-12-11/bounded-mahler-polynomial-count-for-the-prime-stride-proof.md)

Choose an absolute $`D>C_0+2`$ and let $`K= X^{1/2}T^{-s/4}n^{-5}\exp(-D\ln T/\ln\ln(3T))`$. For any selected value $`b`$ and positive integer $`e\le K`$, the algebraic integer $`b^e-1`$ is nonzero. Its norm satisfies

```math
              \ln |N(b^e-1)|\le d\ln2+e\{d\ln n+(n-1)\ln M(\alpha)\}.
```

Every prime giving order $`e`$ at any reducing root divides this norm, and each such prime costs at least $`\ln X`$ in its logarithm. Summing over $`e\le K`$ costs $`O(n^2K^2)`$ primes per nonzero candidate when $`K\ge1`$. By (3) there are at most $`2n(2R)^{s/2}`$ candidates. The choice of $`K`$ cancels both the factor $`T^{s/2}`$ and the polynomial count in the band. Summing over the $`O(n)`$ bands excludes $`O(X/n^6)=o(X/\ln X)`$ primes. For $`K<1`$ the exclusion is empty. Outside these exceptions substitute $`Y=R`$, $`T<2Y`$ and $`X\ge p/2`$ to obtain (1). Formula (2) then follows, including the alternative $`Y>p^B`$.

For any preassigned family $`\mathcal F_n`$ of such polynomials the number of candidates per source is also at most $`|\mathcal F_n|`$. The same argument, taking $`K=X^{1/2}|\mathcal F_n|^{-1/2}n^{-5}\exp(-D\ln T/\ln\ln(3T))`$ for a nonempty family, replaces the deduction $`(s/4)\ln Y`$ in (1) by $`\tfrac12\ln|\mathcal F_n|`$. A fixed power of $`n`$ many preassigned families may be used simultaneously by enlarging the power in the factor $`n^{-5}`$. The two-site words number at most $`n^2`$, proving the stated stronger conclusion. It even holds when the witnessing palindrome has $`o(n)`$ ones along a sequence: apply the test simultaneously to the $`n+1`$ individual weight classes and use $`\ln\binom nw=o(n)`$ for $`w=o(n)`$.

The same proof distinguishes **ratios of palindromes with different reflection centers**. Take nonzero $`b=W(\alpha)`$, $`a=V(\alpha)`$ with indices $`j\ne i`$. Then $`(b/a)/\iota(b/a)=\alpha^{j-i}`$, so every $`b^e-a^e`$ is nonzero. Counting pairs using (3) and testing those norms gives, on the same density-one set after intersecting the two sets, uniformly whenever $`V(x)W(x)\ne0`$ and $`Y\le p^B`$,

```math
         \ln\mathop{\rm ord}_p(W(x)/V(x))
                  \ge \tfrac12\ln p-\tfrac{s}{2}\ln Y
                    -O\!\left(\ln(2n)+\frac{\ln Y}{\ln\ln(3Y)}\right). \tag{4}
```

This includes an observed equality between two nonzero palindromic sums with different centers, since that ratio has order one.

For any prescribed function $`\rho(X)\to0`$, one can raise the order conclusion to **strictly above** $`\sqrt p`$ for every nonzero palindromic value and every such ratio at marks satisfying $`Y\le X^{\rho(X)}`$. The density-one set in this refinement may depend on $`\rho`$. Indeed (1) and (4) give a common lower bound $`y=\sqrt X\exp(-C[1+\rho(X)\ln X+\ln(2n)])`$. Increase $`C`$ so $`2y\le z=\sqrt{2X}`$. Any remaining order at most $`\sqrt p`$ would divide $`p-1`$ in $`(y,z]`$, decreasing $`y`$ by a factor two if necessary to include an endpoint. Ford's estimates for shifted primes exclude $`o(X/\ln X)`$ such primes since $`\ln(z/y)/\ln y\to0`$ and $`2y\le z\le y^2`$. [Ford, Theorems 1(v) and 6](https://ford126.web.illinois.edu/wwwpapers/hxyz.pdf#page=12)

There is an elementary limit on the frequency of the certificate in (2). At each prime at most $`p^{1-\eta+o(1)}`$ multipliers of any order can have such a palindrome. There are at most $`2n\,2^{\lceil n/2\rceil}`$ words, since reflection pairs determine their bits. There are at most $`p^{1/2-\eta}\tau(p-1)`$ eligible nonzero values, by summing the sizes of the order classes over the divisors of $`p-1`$. For each word and value the polynomial equation has at most $`n`$ roots, since the nonzero admissible words are nonconstant. Meanwhile all but $`o(p)`$ multipliers have order above $`\sqrt p`$ and $`Y\ge p^{1/3}`$: the low-order count is at most $`\sqrt p\,\tau(p-1)`$, and the short-word collision average bounds the small-support count by $`O(p^{1/3}\ln p)`$. So the certificate cannot occur at every high-order multiplier with exponential binary support. [Short-word collision count](the-diameter-of-the-matrix-group-generated-by-binary-sums-and-inversion.md#a-common-offset-for-all-the-multipliers)

## Four palindromes give a single determinant test equivalent to the gap

For width $`N`$ put $`C=\{W(x):W(T)=T^{N-1}W(T^{-1}),\ W\text{ binary of width }N\}`$. All four entries in the following criterion use the **same** reflection center. Lehmer's conjecture is equivalent to the existence of a constant $`K>0`$ such that, on a density-one set of primes, every $`x`$ of order above $`\sqrt p`$ satisfies

```math
             1\in CC-CC,\qquad N=\lceil K\log_2p\rceil .               \tag{5}
```

In other words, a single $`2\times2`$ matrix with entries from these ordinary palindromic subset sums must have determinant one. No division of endpoints is needed.

For the forward direction use the joint binary-support consequence of a positive Mahler gap at the two distinct eligible multipliers $`x,x^{-1}`$. At a width $`r=\lceil K_0\ln p\rceil`$ the joint set of pairs $`(U(x),U(x^{-1}))`$ from the same binary word can be made to have size at least $`p^{7/4+1/16}`$, with one absolute $`K_0`$ under the gap. Choose $`K`$ so $`N\ge2r`$. The binary palindrome $`U(T)+T^{N-1}U(T^{-1})`$ uses disjoint positions. The linear map on the two readings has fibers of size $`p`$, so $`|C|\ge p^{3/4+1/16}`$. [Joint binary support bound under a positive gap, equation (1)](../../solved-conjectures/research/lehmer-mahler-measure/one-binary-collision-tests-the-mahler-gap.md#why-a-positive-gap-forces-both-collisions)

Take the point set $`E=C^2`$ and the lines $`a v-b u=1`$ indexed by nonzero $`(a,b)\in E`$. The lines are distinct. For any family of affine lines $`\mathcal L`$ their incidence count differs from $`|E||\mathcal L|/p`$ by at most $`\sqrt{p|E||\mathcal L|}`$. Indeed summing the squared deviation of the number of points per line from $`|E|/p`$ over **all** lines gives $`p|E|-|E|^2/p`$, by counting points and ordered pairs of distinct points. Cauchy–Schwarz gives the claim on the selected lines. Here $`|E|(|E|-1)>p^3`$ for large $`p`$, so at least one incidence exists. Its two rows give (5).

Conversely fix any nontorsion reciprocal algebraic unit $`\alpha`$ of degree $`d`$ and write $`H=\ln M(\alpha)`$. There are arbitrarily large primes in the density-one set with a scalar reduction $`x`$ of $`\alpha`$ of order above $`\sqrt p`$. Lift each entry from (5) using its binary word, obtaining a determinant $`D\in\mathbb Z[\alpha]`$. Then $`\iota(D)=\alpha^{-2(N-1)}D`$, so $`D\ne1`$ in the number field. Its reduction is one. Consequently

```math
          \ln p\le\ln|N_{\mathbb Q(\alpha)/\mathbb Q}(D-1)|
                       \le 2(N-1)H+d\ln(2N^2+1).
```

Taking the reducing primes to infinity with the unit fixed gives $`H\ge\ln2/(2K)`$. Smyth's bound covers nonreciprocal units, and nonunits with nonzero constant term have Mahler measure at least two when their irreducible primitive polynomial is nonmonic or has constant term of magnitude at least two. This proves the equivalence. In particular the degree-ten Lehmer unit forces $`K\ge\ln2/(2\ln(1.176280818\ldots))>2.13`$. A universal proof of (5) for any fixed $`K`$ remains open. [High-order scalar reductions](../../solved-conjectures/research/lehmer-mahler-measure/when-small-strongly-connected-affine-graphs-lift-to-characteristic-zero.md#the-exact-limit-at-fixed-reductions-and-over-high-order-marks) · [Smyth's nonreciprocal bound](https://www.research.ed.ac.uk/files/1874954/Smyth240707.pdf#page=8)

At the original width $`N=n`$, a determinant-one witness already forces $`Y>p^B`$ on a density-one set. At a marked source with $`R=Y\le(2X)^B`$, (3) bounds the number of determinants at the single center by $`(2R)^{2s}`$. Each nonzero $`D-1`$ has logarithmic norm $`O(n^2)`$ by the preceding estimate. Over the bounded-measure polynomial list and the whole dyad the number of potentially offending primes is at most $`X^{2sB+o(1)}`$. Here $`2sB<0.75`$. Intersecting the complement with the low-support factor theorem proves the assertion.

## An unconditional width for all determinant values at every prime

Set $`Q=\ln p`$ and $`R_0=\ln Q/\ln\ln Q`$. There is an absolute integer width $`N_0(p)=O(QR_0^3\ln(2R_0))`$ such that for every sufficiently large prime, every $`x`$ of order greater than $`\sqrt p`$, and **every** integer $`N\ge N_0(p)`$, the palindrome set $`C`$ at reflection center $`(N-1)/2`$ has size at least $`p^{1-1/(50R_0)}`$. In particular $`CC-CC=\mathbb F_p`$. For every $`u\ne0`$ the number of matrices with entries in $`C`$ and determinant $`u`$ is

```math
                  \frac{|C|^4}{p}\left(1+O\left(p^{-1/2+1/(25R_0)}\right)\right).
```

Here the width and error bound hold simultaneously for all these multipliers and target values.

To see this, apply the joint evaluation lattice filtration to the two distinct multipliers $`x,x^{-1}`$ at cutoff one. Let $`t_0=\lceil A Q R_0^3\rceil`$ for a sufficiently large absolute $`A`$. If no prefix through $`t_0`$ has full low space, the last equal pair of codimensions gives a primitive integral polynomial of degree at most $`2Q`$, vanishing at one of these multipliers, whose logarithmic Mahler measure is less than $`2Q/(t_0-4Q)`$. An irreducible marked factor has at most this measure and is a unit polynomial for large $`p`$. A marked cyclotomic factor would have degree at least $`\varphi(\mathop{\rm ord}_p x)\ge\sqrt{\mathop{\rm ord}_p x/2}>2Q`$. For a nontorsion factor of degree at most $`2Q`$, Dobrowolski's bound, including bounded degrees, is at least an absolute constant times $`R_0^{-3}`$ for the logarithmic measure. The choice of $`A`$ rules out this alternative. Hence there is a full low prefix of length $`t\le t_0`$. [Joint filtration and the last equal pair](../../solved-conjectures/research/lehmer-mahler-measure/how-many-multipliers-can-preserve-the-same-binary-collisions.md#joint-binary-support-in-a-product-of-prime-cycles) · [Dobrowolski's inequality](https://doi.org/10.4064/aa-34-4-391-401)

Let $`a=1/(\pi\mathrm e^3)`$ and $`j=\lceil a^{-1}\ln(100t_0R_0/Q)\rceil`$. At a full low prefix the joint Fourier estimate bounds the largest atom of the fair two-coordinate binary law after $`jt`$ positions by $`p^{-2}(1-\exp(-aj))^{-t}`$. Indeed the shifted length-$`t`$ blocks permute the frequency vectors, so Hölder reduces their Fourier product to the Gaussian mass of the same scaled dual lattice. Since $`t\exp(-aj)\le Q/(100R_0)`$ and $`\exp(-aj)\le1/2`$, this largest atom is at most $`p^{-2+1/(50R_0)}`$. The joint support therefore has at least $`p^{2-1/(50R_0)}`$ points. [Joint fair-bit Fourier estimate](../../solved-conjectures/research/lehmer-mahler-measure/one-binary-collision-tests-the-mahler-gap.md#obstructions-as-the-polynomial-varies)

Take $`N_0(p)=2jt_0`$. For every $`N\ge N_0(p)`$ a binary word $`U`$ of length $`jt`$ occupies the first $`jt`$ positions, and $`T^{N-1}U(T^{-1})`$ occupies the last $`jt`$. Their positions are disjoint for either parity of $`N`$, including equality $`N=2jt`$. Leaving any intervening positions zero gives a palindrome. Its value is the image of the joint pair under $`(b,c)\mapsto b+x^{N-1}c`$, with fibers of size $`p`$. This proves the lower bound on $`|C|`$. For each $`u\ne0`$ the lines indexed by nonzero $`(a,b)\in C^2`$ and defined by $`a v-b w=u`$ are distinct. The incidence estimate above gives the main term $`|C|^2(|C|^2-1)/p`$ with absolute error at most $`\sqrt p\,|C|^2`$, proving the stated count. The zero determinant is represented by two equal rows.

## The first width for a prescribed sum of eight products

At an odd prime write $`C_N`$ for the same width-$`N`$ palindrome set. Let $`N_8(p,x)`$ be the first width for which

```math
               x^{N-1}/2\ \in\ 8(C_N C_N),                              \tag{6}
```

where the right side consists of sums of eight products of two palindromic binary values. Each factor uses the same width and center. The test is finite and uses the ordinary subset sums. Its first width measures the logarithmic Mahler measure in the following sense. Suppose $`x,x^{-1}`$ are distinct scalar reductions of a reciprocal nontorsion unit $`\alpha`$, write $`Q=\ln p`$, $`H=\ln M(\alpha)`$, $`d=\deg\alpha`$, and assume along the sequence that

```math
                H\longrightarrow0,\qquad d\ln(2+Q/H)=o(Q).
```

Then at **every** such reduction,

```math
                        N_8(p,x)=(1+o(1))Q/H .                           \tag{7}
```

The first width at which the eightfold sum covers the entire field has the same asymptotic. This is a conditional statement about how a sequence of units tending to measure one would appear in prime fields. It gives no existence assertion for such units.

For the lower bound let $`D(T)`$ be the sum of the eight products witnessing (6) and $`j=N-1`$. It satisfies $`D(T)=T^{2j}D(T^{-1})`$. The congruence $`2D(x)=x^j`$ therefore holds also at $`x^{-1}`$. The algebraic integer $`w=2D(\alpha)-\alpha^j`$ is nonzero since $`\alpha^j`$ is a unit and is not divisible by two. The two distinct scalar reductions give a surjection $`\mathbb Z[\alpha]/(w)\to\mathbb F_p^2`$ by interpolation. Consequently

```math
                      2Q\le\ln|N(w)|\le2jH+d\ln(16N^2+1).
```

This excludes every width below $`(1-\epsilon)Q/H`$ eventually, for each fixed $`\epsilon>0`$. The same argument with two signed products shows that the alternative determinant target $`2(ad-bc)=x^{N-1}`$ has the same lower bound.

For the upper bound take $`0<\epsilon<1/2`$, $`r=\lceil(1/2+\epsilon)Q/H\rceil`$, and $`N=2r+1`$. In the fixed field $`F=\mathbb Q(\alpha+\alpha^{-1})`$, form the trace sums $`T_r=\{\sum_{i=1}^r e_i(\alpha^i+\alpha^{-i}):e_i\in\{0,1\}\}`$. The native width-$`r`$ binary support has at least $`\exp(r I(H))`$ values where $`I(H)/H\to1`$. The trace map from those sums, after multiplying them by $`\alpha`$, loses a factor at most $`(2r+1)^{d/2}`$ in cardinality. Thus $`\ln |T_r|\ge(1/2+\epsilon-o(1))Q`$. [Native binary atom bound](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber) · [Trace fiber bound](../../solved-conjectures/research/lehmer-mahler-measure/binary-subset-sums-of-the-reciprocal-trace-powers.md#how-many-native-sums-have-one-trace)

Every nonzero difference $`v`$ of two trace sums has $`\ln|N_{F/\mathbb Q}(v)|\le rH+(d/2)\ln(2r)`$. Indeed at each embedding of $`F`$ the enclosing radius is $`2r\max(|\sigma\alpha|,|\sigma\alpha|^{-1})^r`$, using either extension $`\sigma`$. The sum of these logarithmic expansion factors before multiplying by $`r`$ is exactly $`H`$, since the extensions pair reciprocal conjugates. This norm is below $`p`$ eventually. The trace polynomials lie in $`\mathbb Z[\alpha+\alpha^{-1}]`$, so all the values survive distinctly at the chosen scalar reduction. Multiplication by $`x^r`$ puts the reduced trace set inside $`C_N`$. In particular $`|C_N|^2\ge2p`$ eventually. Glibichuk's product-set theorem gives $`8(C_N C_N)=\mathbb F_p`$. Letting $`\epsilon`$ decrease proves (7), including the covering claim. [Glibichuk, *Additive properties of product sets in an arbitrary finite field*](https://arxiv.org/abs/0801.2021)

The relative error in (7), for both first widths, is $`O(H+d\ln(2+Q/H)/Q)`$. For the upper bound take $`r=\lceil(Q+C d\ln(2+Q/H)+C)/(2I(H))\rceil`$ with a sufficiently large absolute $`C`$. The native fiber estimate gives $`|T_r|^2\ge2p`$ while $`rH+(d/2)\ln(2r)<Q`$ eventually, using $`I(H)=H+O(H^2)`$. The two-reduction norm bound gives the stated lower error at all earlier widths.

Both the normalized determinant test and the eight-product test are equivalent to Lehmer when required at $`N=\lceil K\log_2p\rceil`$ for some fixed $`K`$ and all high-order marks on a density-one set of primes. The affirmative direction follows from the same large palindrome support and incidence or product-set estimates as above. Conversely, fixing a reciprocal unit first in the two-reduction norm inequality gives $`H\ge\ln2/K`$. Thus the degree-ten Lehmer unit already forces $`K\ge\ln2/\ln(1.176280818\ldots)>4.26`$ in these normalized tests. Uniform boundedness of this width multiplier is open.

## Removing one logarithmic factor on a density-one set of primes

There are absolute constants $`A_1,A_2>0`$ and a single density-one set of primes such that, with $`Q_p=\ln p`$ and $`R_p=\ln Q_p/\ln\ln Q_p`$, **every** multiplier $`x`$ of order above $`\sqrt p`$ and **every** integer width $`N\ge\lceil A_1 Q_p R_p^3\rceil`$ satisfy

```math
                  |C_N(x)|\ge p^{1-A_2\ln(2R_p)/R_p^3}.                 \tag{8}
```

Thus $`C_N(x)C_N(x)-C_N(x)C_N(x)=\mathbb F_p`$ throughout this range. For every nonzero target the determinant count is $`|C_N(x)|^4/p`$ with relative error $`O(p^{-1/2+2A_2\ln(2R_p)/R_p^3})`$, by the same incidence estimate.

On the dyad $`X=2^k<p\le2X`$, put $`Q=\ln X`$, $`R=\ln Q/\ln\ln Q`$ and $`\delta=\ln(2R)/R^3`$. Choose a sufficiently large absolute $`A`$ and set $`m=\lceil A Q R^3\rceil`$. Only two widths will enter the prime count, $`N=2m+2`$ and $`N=2m+3`$. With the absolute Fourier constant $`a`$ above, put $`j=\lceil6a^{-1}\ln R\rceil`$ and $`t_1=\lfloor m/j\rfloor`$. Apply the joint filtration to $`x,x^{-1}`$. If a prefix of length $`t\le t_1`$ has full low space, the fair joint law after $`jt\le m`$ bits has largest atom at most

```math
            p^{-2}\exp(2t_1 R^{-6})\le p^{-2+O(\delta)}.
```

Reflecting these words as above works at both widths, giving $`|C_N(x)|\ge p^{1-O(\delta)}`$. Otherwise the inverse at the last equal pair supplies an irreducible factor $`P`$ of degree $`d\le2\ln p\le3Q`$ and log measure $`H\le2\ln p/(t_1-4\ln p)\ll\delta`$, marked at $`x`$ or $`x^{-1}`$. The order assumption excludes cyclotomic factors as before. The small measure implies that $`P`$ is a unit polynomial and Smyth's bound forces it to be reciprocal, so it is marked at both roots. The constants in these estimates are uniform across the dyad. [Joint marked-factor inequality](../../solved-conjectures/research/lehmer-mahler-measure/how-many-multipliers-can-preserve-the-same-binary-collisions.md#joint-binary-support-in-a-product-of-prime-cycles) · [Smyth's nonreciprocal lower bound](https://doi.org/10.1112/blms/3.2.169)

For each candidate polynomial fix a root $`\alpha`$ and its involution $`\iota(\alpha)=\alpha^{-1}`$. Write $`\mathcal C_N`$ for the distinct native palindrome values and $`B_m`$ for the ordinary native binary values at width $`m`$. For every $`u\in B_m`$ the two entries

```math
         u+\alpha^{N-1}\iota(u),\qquad
         \alpha u+\alpha^{N-2}\iota(u)
```

belong to $`\mathcal C_N`$. In the second palindrome the low half occupies positions $`1,\ldots,m`$ and the high half occupies $`N-1-m,\ldots,N-2`$, which are disjoint also at $`N=2m+2`$. The two entries determine $`u`$ because their coefficient determinant is $`\alpha^{N-2}(1-\alpha^2)\ne0`$. Hence $`|\mathcal C_N|^2\ge |B_m|`$. The native binary atom estimate gives $`\ln|B_m|\ge m I(H)`$ with $`I(H)/H\to1`$ as $`H\to0`$. Dobrowolski's bound gives $`H\gg R^{-3}`$ uniformly at degrees at most $`3Q`$. Thus $`|\mathcal C_N|\ge X^3`$ for both widths once $`A`$ is chosen large enough. [Native binary atom estimate](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber) · [Dobrowolski's lower bound](https://doi.org/10.4064/aa-34-4-391-401)

For fixed $`P,N`$ sample two independent uniform elements of $`\mathcal C_N`$. At a reducing root let $`e_{p,x}`$ be the probability that these elements differ natively but coincide after reduction. Their nonzero difference $`v`$ has $`\ln|N_{\mathbb Q(\alpha)/\mathbb Q}(v)|\le d\ln(2N)+(N-1)H=O(Q^2)`$. For each such pair at most $`O(Q)`$ primes in the dyad divide the norm, with at most $`3Q`$ reducing roots apiece. Averaging gives $`\sum_{p,x}e_{p,x}=O(Q^2)`$. The number of candidate polynomials of degrees through $`3Q`$ and $`H\ll\delta`$ is at most $`\exp(C_1Q\delta)`$. Indeed the uniform measure count at degree $`d`$ has logarithm $`O(d\delta+\sqrt d)`$, and the terms $`\sqrt Q+\ln(3Q)`$ are $`o(Q\delta)`$. [Uniform polynomial count](../../solved-conjectures/research/lehmer-mahler-measure/how-many-algebraic-sources-can-explain-a-small-dissociated-rank.md#a-lattice-cutoff-from-the-measured-rank) · [Dubickas and Konyagin, equation (5)](https://matwbn.icm.edu.pl/ksiazki/aa/aa86/aa8643.pdf#page=4)

Take $`q=X^{-1}\exp((C_1+2)Q\delta)`$. Removing every prime with $`e_{p,x}>q`$ at even one candidate, reducing root or tested width costs at most $`O(Q^2X\exp(-2Q\delta))=o(X/Q)`$ primes on the dyad. At every remaining mark explained by such a candidate, Cauchy–Schwarz gives $`|C_N(x)|\ge(|\mathcal C_N|^{-1}+q)^{-1}\ge p^{1-O(\delta)}`$. Apply this selection on successive dyads. Since there are only two widths per dyad, the resulting set has relative natural density one, uniformly over all multipliers. Finally $`T^bW(T)`$ moves both ends of a palindrome out by $`b`$ positions and multiplies its value by $`x^b`$. Hence $`|C_{N+2b}(x)|\ge |C_N(x)|`$ for all $`b\ge0`$. The two tested parities cover every $`N\ge2m+2`$. Uniformly on the dyad $`Q_p/Q\to1`$ and $`R_p/R\to1`$, giving (8) after taking $`A_1>2A`$ and enlarging $`A_2`$.
