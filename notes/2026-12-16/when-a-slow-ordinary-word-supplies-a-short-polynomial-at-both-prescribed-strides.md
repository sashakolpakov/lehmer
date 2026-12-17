# When a slow ordinary word supplies a short polynomial at both prescribed strides

For a prime $`p`$, put $`n=\lceil\log_2 p\rceil`$, $`r=4\lfloor\sqrt n/6\rfloor`$, and let $`h,k`$ be the largest two distinct primes at most $`(n-1)/r`$. In what follows $`n`$ is sufficiently large. Both primes are asymptotic to $`n/r`$ and exceed $`r+1`$. For $`1<t\le\sqrt2`$, let $`V_t(x)`$ count the nonzero integer polynomials $`A`$ of degree below $`r`$, of Euclidean coefficient norm less than $`R=t^{h+k}`$, such that $`A(x^h)=A(x^k)=0`$ modulo $`p`$. For the original word with independent fair bits at $`1,x,\ldots,x^{n-1}`$, write $`E_n(x)`$ for minus the log of its largest atom, and $`Y_n(x)`$ for its support size. [The two prescribed power readings](a-single-short-polynomial-on-two-prescribed-readings-of-the-prime-word.md)

There are two different conclusions for a single multiplier.

**A deficit on a short mask.** Suppose $`\mathop{\mathrm{ord}}_p(x)\ge n`$, $`g=E_n(x)/n\to0`$, and there is a fixed per-bit peak entropy deficit on some nonempty binary mask contained in an ordinary interval of length $`w\le r/2`$. Then $`V_t(x)>0`$ for every fixed $`t>1`$ in the indicated range, eventually along the sequence. If $`w\le\theta r`$ for some fixed $`\theta<1/2`$, then

~~~math
    \frac{\log V_t(x)}{\log p}\ge 2(1-2\theta)\log_2t-o(1).             \tag{1}
~~~

The deficit means that the mask of $`m`$ positions has peak entropy at most $`(\log2-\eta)m`$ for a fixed $`\eta>0`$. A deficit of the same size in log support suffices as well. These statements hold at every prime. Equivalently, for fixed $`t,\eta`$ and any fixed slack in (1), a sufficiently small positive bound on $`g`$ and a sufficiently large lower bound on $`p`$ suffice, uniformly in the mask.

**Two generators of one subgroup.** Fix any nontorsion algebraic unit $`\beta`$ of Mahler measure $`\mu<\sqrt2`$. On a set of primes of positive lower density there are two generators $`x,z`$ of the **same** multiplicative subgroup, of order at least $`n`$, with identical limiting per-bit ordinary log support. They even have identical limiting per-bit Rényi entropies of every fixed order. Yet $`V_{\sqrt2}(x)=0`$ and, for each fixed $`\mu<t\le\sqrt2`$,

~~~math
        \frac{\log V_t(z)}{\log p}\longrightarrow 2\log_2(t/\mu).   \tag{2}
~~~

The common log-support rate is at most $`\log\mu`$. At the real Lehmer number it equals $`\log\mu`$. In particular, should units with measures tending to one exist, the ordinary rates in this separation can be arbitrarily small. The two-stride test at a prescribed multiplier can distinguish generators with the same order and ordinary growth rate.

## Producing a short relation from the observed deficit

The observed-atom lift provides a monic irreducible nontorsion unit polynomial $`P`$ marked at $`x`$, with $`H=\log M(P)\ll g`$. Within a modular fiber on any mask of $`m`$ bits in the original window, at most $`\exp(O(m e^{-c/g}))`$ different native values occur at a complex root $`\alpha`$ of this same $`P`$. These two estimates only use $`\mathop{\mathrm{ord}}_p(x)\ge n`$. The degree lower bound specific to small-totient orders is unnecessary here. If $`w\le d=\deg P`$, all native words on the mask are distinct by linear independence of $`d`$ consecutive powers. Translation of the mask preserves the fiber sizes. A fixed per-bit modular deficit therefore forces $`d<w`$ once $`g`$ is small. [Moving-cutoff lift](../../research/lehmer-mahler-measure/binary-growth-from-the-order-or-a-moving-rational-return.md#lifting-with-the-observed-atom) · [Projection with the rank of the observed mask](how-late-a-binary-entropy-deficit-must-start-at-small-totient-orders.md#the-same-polynomial-at-every-mask)

In fact $`2d<r`$ and $`H\to0`$ alone suffice to construct the relation. Let $`Q=P^{[h]}P^{[k]}`$, where powers of the roots are counted with multiplicity. This polynomial vanishes at both prescribed readings modulo $`p`$. Its degree is $`2d`$ and

~~~math
                      \log\|Q\|_1=o(h+k).                                \tag{3}
~~~

To prove (3), if $`d=o(r)`$ the direct bound $`\|Q\|_1\le 4^d e^{(h+k)H}`$ suffices. On subsequences with $`d\gg r`$, the primes $`h,k>d+1`$ ensure that each power of $`\alpha`$ still generates $`\mathbb Q(\alpha)`$. Indeed for a prime $`\ell`$ and $`e=[\mathbb Q(\alpha):\mathbb Q(\alpha^\ell)]>1`$, either $`e=\ell`$, or the norm identity $`N(\alpha)^\ell=(\alpha^\ell)^e`$ and Bézout give an $`\ell`$th root of $`\alpha^\ell`$ in the smaller field. The ratio with $`\alpha`$ is then a nontrivial $`\ell`$th root of unity in the larger field. Either case gives $`\ell\le d+1`$. For each of the tested powers $`j=h,k`$, its degree is thus $`d\to\infty`$ and its absolute height $`jH/d`$ tends to zero. [Prime powers and preservation of degree](a-single-short-polynomial-on-two-prescribed-readings-of-the-prime-word.md#why-a-common-factor-has-degree-at-most-half-the-tested-width)

For monic unit polynomials $`B`$ of degree $`d\to\infty`$ and absolute root height tending to zero, assume $`B`$ irreducible. Then $`\log\|B\|_1/d\to0`$. Reflect its conjugates $`z_i`$ outside the unit circle to $`1/\overline{z_i}`$, leaving the others fixed, and denote the resulting points by $`v_i`$. Their empirical measures tend to Haar measure on the unit circle by small-height equidistribution. On that circle,

~~~math
 \frac1d\log|B(e^{it})|=\frac1d\log M(B)+
                              \frac1d\sum_i\log|e^{it}-v_i|.
~~~

Choose maximizing angles and pass to a subsequence on which they converge. Cap the logarithmic kernel below at $`-T`$ to obtain a bounded continuous majorant on the closed disk, uniformly continuous also in the angle. Its integral against Haar measure tends to zero as $`T\to\infty`$ by the circle integral of $`\log|1-e^{it}|`$. Parseval and Cauchy–Schwarz give $`\|B\|_1\le\sqrt{d+1}\max_{|z|=1}|B(z)|`$. This proves the assertion and (3) on these subsequences. The two subsequence cases imply uniform (3) along the original sequence. [Bilu, Theorem 1.1](https://people.math.harvard.edu/~demarco/Math295/Bilu_equidistribution.pdf)

For every integer polynomial $`D`$ of degree below $`r-2d`$ with coefficient magnitudes at most $`\lfloor R/(2\sqrt r\,\|Q\|_1)\rfloor`$, convolution gives $`\|QD\|_2\le\|Q\|_1\|D\|_2<R`$. All such products are distinct. The cutoff grows as $`\exp((h+k)(\log t-o(1)))`$. Counting the nonzero products and using $`r(h+k)=(2+o(1))n`$ proves (1) and the existence assertion when $`2d<r`$.

## Recovering a relation at another multiplier of the same prime

For a marked unit polynomial $`P`$ with $`H\to0`$, partition its conjugate roots into classes in which two roots have root-of-unity quotient. Let $`D`$ be the number of classes and $`e`$ their common size. At every prime where $`p\nmid\mathop{\mathrm{disc}}(P)`$, if $`2D<r`$ there is an eligible multiplier $`y\in\mathbb F_p^\times`$ of the same prime with $`V_t(y)>0`$ for every fixed $`t>1`$, eventually. When $`D\le\theta r`$ with $`\theta<1/2`$, it contributes at least the exponent in (1). Thus the prime sum can register a slow source even when its degree greatly exceeds the number of tested positions.

Indeed let $`\beta`$ be the product of all roots in the class of $`\alpha`$. The stabilizer of $`\alpha`$ fixes this product, so $`\beta\in\mathbb Q(\alpha)`$. Transitivity gives a single orbit of class products. Products from distinct classes cannot have torsion quotient, since each product is its representative to the power $`e`$ times a root of unity. Thus $`\beta`$ is a unit of degree $`D`$. All roots in one class have the same modulus, giving $`\log M(\beta)=H`$. Since $`p\nmid\mathop{\mathrm{disc}}(P)`$, the index of $`\mathbb Z[\alpha]`$ in the full ring of integers is prime to $`p`$. The marked degree-one reduction therefore extends to the full ring, giving $`y=\overline\beta\in\mathbb F_p^\times`$. A residue order $`j<n`$ would imply $`p\le |N(\beta^j-1)|\le2^D e^{nH}<p`$. Now apply (3) and its multiple count to the degree-$`D`$ minimal polynomial at $`y`$.

The discriminant condition holds simultaneously for every moving-cutoff polynomial on a density-one set of primes. On the dyad $`X=2^{n-1}<p<2X`$ the relevant polynomials have bounded Mahler measure and degree $`\le n`$. Their number is $`\exp(O(n/\log(2n)))`$ by the bounded-measure census. Each irreducible polynomial has nonzero discriminant of log absolute value $`O(n^2)`$ by the product of differences of roots and the measure bound. Their discriminants together can therefore exclude at most $`X^{o(1)}`$ primes in the dyad. In the special case $`P(T)=P_0(T^e)`$ one can use $`y=x^e`$ at **every** prime if $`2\deg P_0<r`$, since $`P_0(y)=0`$ and $`M(P_0)=M(P)`$. [Bounded-measure census, equation (1)](../2026-12-11/counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md)

## Two generators on opposite sides of the degree cutoff

Write $`P_0`$ for the minimal polynomial of $`\beta`$, $`d_0=\deg P_0`$, and $`K=\mathbb Q(\beta)`$. Choose $`\delta>0`$ so small that $`(1+2\delta)\log\sqrt2+\log\mu<\log2`$. On the dyad $`2^{n-1}<p<2^n`$ take a prime $`q\sim (1/2+\delta)r/d_0`$, depending only on $`n`$. Such a choice follows from the prime number theorem. Let $`\gamma^q=\beta`$ and $`D_0=q d_0`$. For large $`n`$ the polynomial $`P_0(T^q)`$ is the minimal polynomial of $`\gamma`$ and has Mahler measure $`\mu`$. Indeed $`\beta`$ is not a $`q`$th power in $`K`$ for all large $`q`$ by finiteness of bounded-degree algebraic numbers of bounded height. A sequence of such roots would have positive absolute heights tending to zero in the fixed field. The prime binomial criterion gives irreducibility of $`T^q-\beta`$ over $`K`$ and $`K\subseteq\mathbb Q(\gamma)`$. [Vahlen–Capelli criterion, Theorem 8.2](https://arxiv.org/pdf/0904.3057#page=27)

For $`j=h,k`$ we likewise have $`\mathbb Q(\beta^j)=K`$ since $`j>d_0+1`$. Also $`q\ne j`$ for large $`n`$ (take $`\delta<1/4`$). If $`\beta^j`$ were a $`q`$th power in $`K`$, Bézout and $`(j,q)=1`$ would make $`\beta`$ a $`q`$th power as well. Hence $`\gamma^j`$ has degree $`D_0`$. The powers $`\gamma^h,\gamma^k`$ have distinct positive absolute heights and are not conjugate. Their two minimal polynomials have total degree $`2D_0>r`$.

Take **any** prime in the dyad and **any** $`x`$ with $`P_0(x^q)=0`$ in the prime field. If $`A`$ were counted by $`V_{\sqrt2}(x)`$, at least one $`j\in\{h,k\}`$ would have $`A(\gamma^j)\ne0`$ by the degree calculation. Then $`\mathop{\mathrm{Res}}(P_0(T^q),A(T^j))`$ is a nonzero multiple of $`p`$, but its log absolute value is at most

~~~math
 D_0\log\!\left(\sqrt r\,(\sqrt2)^{h+k}\right) + (r-1)j\log\mu
 \le n\big[(1+2\delta)\log\sqrt2+\log\mu+o(1)\big]<\log p .
~~~

This proves $`V_{\sqrt2}(x)=0`$. Both $`x`$ and $`z=x^q`$ have order at least $`n`$, since an order $`i<n`$ at $`z`$ gives $`p\le |N_{K/\mathbb Q}(\beta^i-1)|\le2^{d_0}\mu^i<p`$, and the order of $`z`$ divides that of $`x`$.

At $`z`$, every $`A`$ counted by $`V_t(z)`$ must vanish at both $`\beta^h,\beta^k`$. Otherwise the same nonzero resultant with $`P_0`$ in the first argument has log at most $`d_0\log(\sqrt r R)+n\log\mu<\log p`$. Thus these $`A`$ are exactly the native multiples of the monic product $`Q_0`$ of the two distinct powered minimal polynomials. Its degree is $`2d_0`$, $`M(Q_0)=\mu^{h+k}`$ and $`\|Q_0\|_1\le4^{d_0}\mu^{h+k}`$. For $`t\le\mu`$, there are no such nonzero multiples because $`\|A\|_2\ge M(A)\ge M(Q_0)`$. For $`t>\mu`$ the preceding coefficient-box construction gives the lower half of (2). For the upper half write $`A=Q_0D`$ by monic division. Upon fixing the higher coefficients of $`D`$, any two admissible values for the next coefficient differ by at most $`2R/M(Q_0)`$. The leading coefficient of the difference of the two cofactors is at most its Mahler measure, while the coefficient norm of the difference of the products is at most $`2R`$. Thus there are at most $`(1+2R/M(Q_0))^{r-2d_0}`$ choices, proving (2).

## Exact binary partitions and positive density

At $`x`$ the whole modular binary partition equals the partition at $`\gamma`$. A signed difference of width $`n`$ vanishing only after reduction would give a nonzero resultant of log at most $`D_0\log n+(n-1)\log\mu<\log p`$. The same statement holds at $`z`$ and $`\beta`$ with $`d_0`$ in place of $`D_0`$. Since $`1,\gamma,\ldots,\gamma^{q-1}`$ are independent over $`K`$, the native word at $`\gamma`$ splits as a Cartesian product of $`q`$ independent words at $`\beta`$ of lengths $`\lfloor n/q\rfloor`$ or $`\lceil n/q\rceil`$. For each fixed Rényi order $`s\in[0,\infty]`$, the width-$`m`$ native entropy $`H_s(m,\beta)`$ is subadditive in $`m`$. Concatenation merges outcomes of a product law, which can only reduce Rényi entropy. Therefore $`H_s(m,\beta)/m`$ has a limit by subadditivity. Since $`n/q\to\infty`$, the two generators have this same per-bit limit.

For log support the limit is at most $`\log\mu`$ by the algebraic-integer box bound $`\log Y_m(\beta)\le m\log\mu+d_0\log(6m)`$. For the real Lehmer number $`1<\beta=\mu<2`$, the intervals $`\beta^{-1}[0,1/(\beta-1)]`$ and $`\beta^{-1}(1+[0,1/(\beta-1)])`$ cover $`[0,1/(\beta-1)]`$. Iterating gives a cover of the same interval by $`Y_m(\beta)`$ intervals of length $`\beta^{-m}/(\beta-1)`$, so $`Y_m(\beta)\ge\beta^m`$. In this example $`\log Y_n(z)=n\log\mu+O(\log n)`$ and $`\log Y_n(x)=n\log\mu+O(\sqrt n\log n)`$ by the product over the $`q`$ lanes. [Native box bound](the-ordinary-growth-rate-and-cubic-valuation-from-one-short-binary-collision.md#the-marked-factor-and-the-protected-widths)

Finally, primes splitting completely in the normal closure of $`K`$ have positive density. At those primes every reduced root $`z`$ of $`P_0`$ has a unique $`q`$th root $`x`$ whenever $`p\not\equiv1\pmod q`$. In each dyad the excluded arithmetic progression has $`O(2^n/(qn))`$ primes by Brun–Titchmarsh. As $`q\to\infty`$ their union has relative density zero by summing the dyads. On the remaining splitting primes the $`q`$th-power map is an automorphism of $`\mathbb F_p^\times`$, giving equality of the subgroups generated by $`x`$ and $`z`$. [Chebotarev density theorem](https://math.mit.edu/classes/18.785/2021fa/LectureNotes28.pdf#page=6) · [Brun–Titchmarsh inequality](https://dlmf.nist.gov/27.7)
