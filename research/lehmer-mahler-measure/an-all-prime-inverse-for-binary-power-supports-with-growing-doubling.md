# An all-prime inverse for binary power supports with growing doubling

Let $`A=S_n(x)`$ consist of the binary sums of $`1,x,\ldots,x^{n-1}`$ in $`\mathbb F_p`$, with $`x\ne0`$ and $`n\ge C\log p`$ for fixed $`C>0`$. Write $`s=|A|`$, $`K=|A+A|/s`$ and $`R=\max(1,\lceil7\log_2 K\rceil)`$. Fix $`0<\epsilon<1`$. Assume

```math
           s\le p^{1-\epsilon},\qquad R\log\log p\le\epsilon(\log p)/1000 .  \tag{1}
```

For every sufficiently large prime there is a primitive irreducible integral polynomial $`P`$ with positive leading coefficient, nonzero constant term and $`P(x)=0\bmod p`$ such that

```math
    \deg P\le5R/\epsilon+1,\qquad \log M(P)\le(1+o(1))(\log p)/n .               \tag{2}
```

Here $`M(P)`$ is multiplicative Mahler measure and the error is uniform under (1). On the first $`n-O(R/\epsilon)`$ sites, evaluation at a root of $`P`$ and evaluation at $`x`$ give the same partition into equal sums for digits from zero to $`\lfloor p^{\epsilon/(4R)}\rfloor`$. For any upper bound $`K_0`$ on doubling, (1) thus admits at most $`(2K_0)^{O_{C,\epsilon}(1)}`$ multipliers per prime, even after taking the union over all qualifying window lengths. On the full window, all word equalities lift for digits up to $`\lfloor c_C p^{\epsilon/(4R)}/(\log p)^2\rfloor`$, which tends to infinity. The same residue has one simple source across all qualifying windows, and $`\deg P\le\log K/\log(3/2)`$. This gives an $`O(\log p)`$ count for doubling up to a fixed positive power of $`\log p`$. [Polynomial growth of binary sumsets](polynomial-growth-and-rectification-of-binary-subset-sums.md) · [The fixed-doubling progression theorem](bounded-rank-progressions-containing-slow-binary-power-sums.md)

## Rectifying an enlarged digit box

The polynomial growth estimate gives $`|tA|\le t^R s`$ for every positive integer $`t`$. Put $`L=\lceil300\log p\rceil`$, $`b=\lfloor p^{\epsilon/(4R)}\rfloor`$ and $`U=bA`$. By (1), $`|(L^2b)A|\le(L^2b)^R s<p/2`$ for all large $`p`$. Some $`1\le j\le L`$ has $`|(j+1)U|\le1.01|jU|`$, since otherwise telescoping gives $`|(L+1)U|>1.01^L>p`$.

Write $`\mu`$ for the uniform probability on $`E=jU`$ and $`\widehat\mu(\xi)=\sum_a\mu(a)e^{2\pi i\xi a/p}`$. Its $`L`$-fold convolution is supported on $`LE`$, of size at most $`p/2`$. Cauchy–Schwarz and Parseval give $`\sum_{\xi\ne0}|\widehat\mu(\xi)|^{2L}\ge p/|LE|-1\ge p/(2|LE|)`$, while $`\sum_\xi|\widehat\mu(\xi)|^2=p/|E|`$. Some $`\xi\ne0`$ thus has $`|\widehat\mu(\xi)|\ge(1/(2p))^{1/(2L-2)}>1/2`$. For $`u,v\in U`$ the translates $`E+u`$ and $`E+v`$ lie in $`(j+1)U`$, so their symmetric difference has size at most $`0.02|E|`$. Subtract their character sums to get $`|e^{2\pi i\xi(u-v)/p}-1|\le0.04`$.

As $`0\in U`$, every $`\xi u`$ has centered representative of magnitude at most $`p/100`$, using $`|e^{2\pi i t}-1|\ge4\|t\|_{\mathbb R/\mathbb Z}`$. Let $`z_i`$ be the centered representative of $`\xi x^i`$. Form any word with digits through $`b`$ by adding its individual powers one at a time. Each partial sum stays in $`U`$. The current centered representative and the increment both have magnitude at most $`p/100`$, so their integer sum already equals the next centered representative. Use coefficient $`b`$ on all positive $`z_i`$ and zero elsewhere, then do the same on all negative sites. This gives

```math
                          b\sum_{i=0}^{n-1}|z_i|\le p/50 .               \tag{3}
```

## Recovering the recurrence

Set $`k=\lceil5R/\epsilon\rceil`$. The $`(b+1)^k>p`$ words on the first $`k`$ sites give a nonzero difference $`Q`$ with coefficients in $`[-b,b]`$ and $`Q(x)=0\bmod p`$. Trim initial zeros. The resulting polynomial has nonzero endpoints and degree less than $`k=o(n)`$. It still vanishes at $`x`$. At every shift inside the given window its scalar product with the shifted integer sequence $`z`$ is zero by divisibility by $`p`$ and (3). Extend the sequence bilaterally over $`\mathbb Q`$ by this recurrence. Its primitive minimal recurrence $`D`$ has degree $`1\le r<k`$, nonzero endpoints and $`D(x)=0\bmod p`$ by the first $`r+1`$ terms.

For $`h=n-2r+1`$, form the $`r`$-by-$`r`$ matrices $`B=(z_{i+j})`$ and $`B_h=(z_{h+i+j})`$ starting indices at zero. The matrix $`B`$ is nonsingular, since a column relation on these $`r`$ consecutive rows would extend everywhere and contradict minimality. All columns reduce into one line modulo $`p`$, so $`p^{1-r}\det(YB-B_h)`$ is integral coefficientwise. Its primitive part, up to sign, is the power resultant of $`D`$ with $`X^h-Y`$, by the companion-matrix identity $`B_h=T^hB`$. The resultant is primitive even for nonmonic $`D`$, since over any residue field a nonzero polynomial with constant coefficients cannot share a root with $`X^h-Y`$ over the rational function field in $`Y`$. Its measure is $`M(D)^h`$. On the unit circle the column norms are at most $`2\|z\|_2`$. Hadamard's inequality and (3) give

```math
               M(D)^{n-2r+1}\le p^{1-r}(2\|z\|_2)^r\le p(25b)^{-r}.      \tag{4}
```

Choose a primitive irreducible factor $`P`$ of $`D`$ vanishing at $`x`$. Since $`M(P)\le M(D)`$, (4) proves (2). Sum the Dubickas–Konyagin bound $`\exp(O_T(d))`$ for degree-$`d`$ polynomials of fixed measure at most $`T>1`$ and allow at most $`d`$ roots per polynomial. This proves the count following (2). Primitivity ensures a nonzero reduction. [Hankel determinant and the primitive resultant](the-relative-kazhdan-constant-of-translation-and-one-dilation.md#long-intervals-with-small-translation-displacement) · [Dubickas and Konyagin, inequality (5)](https://matwbn.icm.edu.pl/ksiazki/aa/aa86/aa8643.pdf#page=4)

Every word difference $`W`$ with coefficients in $`[-b,b]`$ and degree at most $`n-r`$ vanishing at $`x`$ gives $`r`$ consecutive zero scalar products against $`z`$ by (3). The bilateral sequence of scalar products satisfies $`D`$ and hence vanishes identically. Minimality gives $`D\mid W`$ over the rationals and therefore $`P\mid W`$. Conversely, divisibility by $`P`$ gives vanishing at $`x`$ by Gauss's lemma. This proves the stated partition agreement. If $`x`$ has order at least $`(\log_2p)^2`$, $`P`$ cannot be cyclotomic for large $`p`$. A cyclotomic label of degree $`d`$ has order $`O((d+1)^{3/2})`$ by $`\varphi(v)\gg v^{2/3}`$, and reduction can only decrease its order.

Whenever $`P`$ is nontorsion, (4) and Dobrowolski also bound the last possible window. With $`V=3+\log(2K)`$ one has

```math
       n\ll_\epsilon R+(\log p)\left(\frac{\log V}{\log\log V}\right)^3 .
```

For a nonunit use $`M(P)\ge2`$ and for bounded degrees use Kronecker’s theorem and finiteness of bounded-measure polynomials. In particular $`\log n=(1+o(1))\log\log p`$ uniformly for these windows. [Dobrowolski’s theorem](https://doi.org/10.4064/aa-34-4-391-401)

## A unique simple source across window lengths

Fix $`C`$. At a given sufficiently large prime, the reductions of all primitive irreducible polynomials with positive leading coefficient, degree at most $`\log p/(3\log\log p)`$ and $`\log M\le2/C`$ are squarefree and pairwise coprime. Indeed let $`F`$ be one such polynomial or the product of two distinct ones. Its degree $`m`$ is at most $`2\log p/(3\log\log p)`$, and $`\log M(F)\le4/C`$. For roots $`\alpha_i`$ and leading coefficient $`a`$, Hadamard's inequality on the Vandermonde matrix gives

```math
  1\le|\mathop{\mathrm{disc}}(F)|\le m^m M(F)^{2m-2}
       \le p^{2/3+o(1)}\lt p .
```

The factor $`|a|^{2m-2}`$ in the discriminant accounts for the leading coefficient even when $`F`$ is nonmonic. Since $`|a|\le M(F)<p`$, its reduction has full degree. A repeated root, including any common root of the two factors, would force $`p\mid\mathop{\mathrm{disc}}(F)`$. By (1) and (2) every qualifying window length for the same $`x`$ supplies a polynomial in this class. Its identity and the simplicity of its root at $`x`$ therefore hold simultaneously over all these lengths. This separates cyclotomic, nontorsion unit, and nonunit sources as well.

## Full-window recovery for a growing alphabet

Write $`d=\deg P`$ and $`H=\log M(P)`$. For a nonzero resultant with a word difference $`W`$ of height at most $`J`$ and degree less than $`n`$, the root product and (4) give

```math
  |\mathop{\mathrm{Res}}(P,W)|\le(Jn)^d e^{nH}
  \le p\left(\frac{Jn\,e^{4/C}}{25b}\right)^r .
```

Indeed $`d\le r`$, $`H\le2/C`$ for all large $`p`$, and $`n-(n-2r+1)\le2r`$. Thus every such difference vanishing modulo $`p`$ vanishes at the native root if $`J\le b e^{-4/C}/n`$. Conversely, Gauss's lemma again preserves all native equalities on reduction. For nontorsion $`P`$ the last-window bound gives $`n\le(\log p)^2`$ for large $`p`$, so this transfers an alphabet growing uniformly under (1).

For a cyclotomic label a long window can be handled without a bound on $`n`$. Put $`k'=n-r+1`$. The recovered $`b`$-digit prefix has at least $`(1+b\lfloor k'/d\rfloor)^d`$ distinct native values and at most $`p`$ modular values. For the lower bound, repeat each power $`b`$ times and regard these as binary generators in rational power-basis coordinates. Their list contains $`b\lfloor k'/d\rfloor`$ disjoint bases. Deleting a generator and adding it back gains at least one point for each nonempty fiber along its direction. By induction the number of subset sums is at least the number of linearly independent sublists. From $`l`$ disjoint bases any independent $`i`$-tuple has at least $`l(d-i)`$ choices of next entry, giving at least $`(1+l)^d`$ independent sublists after summing over their sizes. As $`r,d=o(n)`$, this gives $`p^{1/d}\ge bn/(2d)`$. Here $`H=0`$, so $`(Jn)^d<p`$ whenever $`J\le b/(4d)`$. This proves the universal full-window alphabet in the introduction, since $`b\ge (\log p)^{250}-1`$ and $`d=O_\epsilon(R)=o(\log p)`$. [Independent sublists of a native power window](counting-small-binary-supports-at-a-fixed-positive-exponent.md#bounding-the-degree-and-counting-its-polynomials)

In particular the full native binary support and its double have exactly their modular sizes. The rational rank is $`d`$ since the first $`d`$ powers are independent, so the native box doubling bound gives $`K\ge(3/2)^d`$ even for nonmonic $`P`$. For a nonunit label all $`2^n`$ binary sums are distinct, since any nonzero signed relation after trimming would have both extreme coefficients of magnitude one. [Native box doubling, (5)](bounded-binary-doubling-recovers-every-native-quinary-relation.md)

## A sharper count at a small support exponent

Assume $`s\le p^\delta`$, with fixed $`\delta\le1/10`$ and $`u=\delta/C`$ sufficiently small, and use (1) with $`\epsilon=1/2`$. If $`x`$ has order at least $`(\log_2p)^2`$, its label is nontorsion by the order bound and is a unit since $`p^\delta<2^n`$. The sharper ordinary binary comparison on the full window gives, uniformly for small fixed $`u`$,

```math
 d\le\frac{\log K}{\log(3/2)},\qquad
 H\le u+\frac{113}{2940}u^3+O(u^4)+o(1).                              \tag{5}
```

The error in $`u`$ has an absolute constant. [Native box doubling](bounded-binary-doubling-recovers-every-native-quinary-relation.md) · [Binary collision bounds and height inversion](counting-small-binary-supports-at-a-fixed-positive-exponent.md#bounding-the-degree-and-counting-its-polynomials)

For $`K\le K_0`$ with $`K_0\to\infty`$, the number of qualifying multipliers at **every** sufficiently large prime is at most

```math
 K_0^{\,[u+113u^3/2940+O(u^4)]/(2\log(3/2))+o(1)} .                  \tag{6}
```

Indeed for fixed $`1<T<1.324717\ldots`$ below the plastic number, Dubickas and Konyagin bound the number of normalized degree-$`d`$ integer polynomials of measure at most $`T`$ by $`T^{d(1/2+o(1))}`$ as $`d\to\infty`$. Take a fixed log cap just above (5), sum over its permitted degrees, allow at most $`d`$ roots and then decrease the cap. The outer limit in (6) is at fixed $`C,\delta`$. One may also impose the independent native degree bound $`s\ge(1+\lfloor n/d\rfloor)^d`$. [Dubickas and Konyagin, Theorem (ii)](https://matwbn.icm.edu.pl/ksiazki/aa/aa86/aa8643.pdf#page=3)

Even without a prescribed small $`\delta`$, the near-full prefix agreement gives a growth bound under (1) for every high-order multiplier. For a nonunit the recovered binary words are distinct. For a nontorsion unit apply Dobrowolski's degree bound to $`P`$ and the ordinary binary atom estimate to that prefix. With absolute changes for bounded degrees this gives

```math
 \log s\gg_{C,\epsilon} n
 \left(\frac{\log\log(3+\log(2K))}{\log(3+\log(2K))}\right)^3 .
```

The dependence on doubling enters here through $`d=O_\epsilon(\log(2K))`$. The proof of (1)–(6) uses the restriction $`R\log\log p\ll_\epsilon\log p`$ to keep a long iterated digit box smaller than the ambient field. [Dobrowolski's degree bound](https://doi.org/10.4064/aa-34-4-391-401) · [Uniform binary atom rate](the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)
