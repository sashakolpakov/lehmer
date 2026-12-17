# The first ordinary binary collisions at Salem roots near two

Let $`w\ge8`$ be any even integer and put

~~~math
 R_w(T)=T^w-2T^{w-1}+2T-1,\qquad P_w(T)=R_w(T)/(T^2-1).
~~~

For a prime $`p`$, a scalar root $`x`$ of $`P_w`$ modulo $`p`$, and $`n=\lceil\log_2 p\rceil`$, write $`Y_n(x)`$ for the number of sums of subsets of the first $`n`$ powers, starting with $`1`$. A collision is a nonzero polynomial with coefficients in $`\{-1,0,1\}`$ vanishing at the multiplier. Its **weight** counts its nonzero coefficients. A set of positions is **dissociated** if every choice of its bits has a different sum.

* At the real root $`\beta_w>1`$ of $`P_w`$ the minimum collision weight, over words of **arbitrary length**, is exactly $`w`$. Every minimum collision is a shift, up to sign, of $`1-T-\cdots-T^{w-2}+T^{w-1}`$. If $`w\le n`$ and $`w2^w\ln(2w)=o(n)`$, this describes all minimum collisions in the original $`n`$ positions at **every** prime root $`x`$. The description also holds for each fixed $`w`$ when $`p`$ is sufficiently large.
* At every prime root, if $`w\to\infty`$ and $`w=o(n/\ln n)`$, a prescribed set of $`n-o(n)`$ of the original positions is dissociated. The fair binary sum therefore has min-entropy $`n\ln2-o(n)`$. For any fixed $`C`$, even $`w\le Cn`$ give $`Y_n(x)\ge e^{c(C)n}`$ for a positive constant at every sufficiently large prime root of order at least $`n`$. For $`w\le31n`$ one has $`Y_n(x)>e^{n/55}`$ at every eligible prime.
* For fixed finite Rényi order, the entropy deficit per bit at the real root has order $`2^{-w}`$, whereas at order infinity it is asymptotic to $`(\ln2)/w`$ as $`w\to\infty`$ and $`w=o(n)`$. These two estimates hold for the original $`n`$-bit fair sum at every prime root if $`w2^w\ln n=o(n)`$.
* For a dyad $`2^{n-1}<p<2^n`$, all but $`O_C(n^5)`$ primes satisfy the following simultaneously for every even $`8<w\le Cn`$ and every root $`x`$ of $`P_w`$. No five distinct power positions of span at most $`24n`$ support two rationally independent integer relations of coefficient one-norm at most $`32`$. Thus the near-full rate can be realized on sequences with $`\sqrt p<\mathop{\mathrm{ord}}_p(x)\le(p-1)/2`$ which fail the entire five-position test.

## The real root and its field

Write $`k=w/2-1`$. On the unit circle, $`R_w(e^{it})/(2i e^{iwt/2})=\sin((k+1)t)-2\sin(kt)`$. Its signs alternate at $`t=(j+1/2)\pi/k`$ for $`0\le j<k`$. This gives $`k-1`$ distinct roots with $`0<t<\pi`$ and their conjugates. The endpoints $`1,-1`$ are also roots. Since $`R_w'(1)=4-w<0`$ and $`R_w(2)=3`$, there is a real root $`1<\beta_w<2`$. Antireciprocity gives its inverse. This accounts for every root with multiplicity one.

If $`\zeta`$ is a root of unity with $`R_w(\zeta)=0`$, then $`1-\zeta^w=2(\zeta-\zeta^{w-1})`$. If nonzero its absolute norm in $`\mathbb Q(\zeta)`$ is at least $`2^{[\mathbb Q(\zeta):\mathbb Q]}`$ by divisibility, and at most that number since all conjugates have modulus at most two. Thus $`\zeta^w=-1`$ and $`\zeta+\zeta^{-1}=1`$. A primitive sixth root can have $`w`$th power $`-1`$ only for $`w\equiv3\pmod6`$. If $`\zeta^w=1`$, the same equation gives $`\zeta=\zeta^{-1}`$. These account for both torsion roots. Every monic irreducible factor has constant term a unit, so the factor containing $`\beta_w`$ must also contain the only contracting root $`\beta_w^{-1}`$. Any remaining factor has all roots on the unit circle and is cyclotomic by Kronecker's theorem. Hence $`P_w`$ is irreducible of degree $`d=w-2`$, reciprocal, with Mahler measure $`\beta_w`$.

In what follows write $`\beta=\beta_w`$, $`q=w-2`$ and $`t=q-1`$. Dividing $`R_w`$ by $`T-1`$ gives

~~~math
 \beta^{q+1}+1=\sum_{i=1}^q\beta^i,\qquad
 \sum_{j=1}^q\beta^{-j}=1+\beta^{-q-1},\qquad
 \sum_{j=1}^{q-1}\beta^{-j}<1.                                      \tag{1}
~~~

For later bounds, $`(2-\beta)\beta^t=(2\beta-1)/\beta^2<1`$, while $`(2-\beta)\beta^q=2-\beta^{-1}>1`$. For $`t\ge5`$, the function $`s^t(2-s)`$ increases from $`1`$ at $`s=1`$ to its unique maximum and then decreases to $`0`$ at $`2`$. Its value at $`s=2-2^{1-t}`$ is $`2(1-2^{-t})^t\ge 2(1-t2^{-t})>1`$. Consequently

~~~math
                 2^{-q}<2-\beta<2^{1-t},\qquad \beta>\sqrt2.          \tag{2}
~~~

## Minimum weight and all its occurrences

Normalize a collision by its sign and shift so its highest coefficient is $`+1`$ and its lowest exponent is zero. At $`\beta`$, equation (1) implies that at least $`q`$ negative sites are needed to cancel the highest term, since even the $`q-1`$ largest available lower weights fall short. There is at least one other positive site. Otherwise at $`\beta^{-1}`$ the highest term would already be smaller than any negative term, contradicting the equality there. Thus the weight is at least $`q+2=w`$. The polynomial $`R_w/(T-1)`$ attains it.

At weight $`w`$ there are exactly two positive and $`q`$ negative sites. The lowest sign must be positive by applying the preceding argument at $`\beta^{-1}`$ with the sites reversed, since there are fewer than $`q`$ positive sites. Let $`D`$ be the highest exponent. The $`q`$ largest lower weights in units of $`\beta^D`$ sum to $`1+\beta^{-(q+1)}`$. If the negative sites omit $`D-j`$ for some $`1\le j\le q-1`$, their sum is at most the sum of those $`q`$ largest weights minus $`\beta^{-j}-\beta^{-(q+1)}`$. The loss is at least $`(\beta^2-1)\beta^{-(q+1)}>\beta^{-(q+1)}`$. This would fail to cancel even the highest term. Consequently the negative sites contain $`D-q+1,\ldots,D-1`$. Reversing using $`\beta^{-1}`$ forces them also to contain $`1,\ldots,q-1`$. If $`D\ge q+2`$, these two intervals have union of size at least $`q+1`$ since $`q\ge6`$. Thus $`D=q+1`$ and (1) is the unique minimum pattern.

At a prime root, a collision $`E`$ of width at most $`b`$ and weight $`K`$ with $`P_w\nmid E`$ forces $`p`$ to divide the nonzero integer $`\mathop{\mathrm{Res}}(P_w,E)`$. The conjugate product gives

~~~math
                  \ln|\mathop{\mathrm{Res}}(P_w,E)|
                    \le d\ln K+(b-1)\ln\beta .                        \tag{3}
~~~

For $`b=n`$, $`K\le w`$, this is below $`\ln p`$ as soon as $`d\ln w<(n-1)(\ln2-\ln\beta)`$. By (2), $`\ln2-\ln\beta\ge(2-\beta)/2>2^{-q-1}`$, proving the asserted transfer of every minimum collision, including its entire support and signs.

## A prescribed dissociated set at every prime root

Any two finite binary words each avoiding $`t`$ consecutive ones have different values at $`\beta`$, unless the words coincide. At their highest differing digit, the lower digits of the other word, in blocks of $`t`$ read from highest to lowest, are bounded after normalization by

~~~math
       \frac{\sum_{j=1}^{t-1}\beta^{-j}}{1-\beta^{-t}}<1.
~~~

The strict inequality is equivalent to the last inequality in (1). Among $`b`$ consecutive sites erase one residue class modulo $`t`$. Thereafter every word avoids a run of $`t`$ ones, so the retained sites are dissociated. More generally any subset $`J`$ of these sites can use its own least frequent residue class and retain at least $`(1-1/t)|J|`$ dissociated sites.

In (3) use $`K\le b`$ and take, for example, $`b=\max(0,\lfloor n-2w\log_2(2n)\rfloor)`$. If $`b\ge1`$ its whole binary equality partition transfers to $`x`$ because $`d\ln b+(b-1)\ln\beta<(n-1)\ln2`$. Thus the same explicit sublist is dissociated at $`x`$. Conditioning on all unselected bits bounds the largest fair atom by $`2^{-\lceil(1-1/t)b\rceil}`$ when the least frequent class is removed. If $`w2^w\ln n=o(n)`$, use (3) and (2) directly at $`b=n`$. In that case *every* submask $`J`$ of the full word retains at least $`(1-1/t)|J|`$ dissociated sites at every prime root.

The support alone also satisfies $`Y_n(x)\ge\beta^b`$ at every transferred width. A uniform proof uses the interval $`I=[0,1/(\beta-1)]`$. The two sets $`\beta^{-1}I,\beta^{-1}(1+I)`$ cover $`I`$ since $`\beta<2`$. At level $`b`$ this cover consists of intervals of length $`\beta^{-b}|I|`$ indexed by the distinct binary evaluations. Hence there are at least $`\beta^b`$ of them.

For $`w\le31n`$, assume $`n\ge256`$, $`\mathop{\mathrm{ord}}_p(x)\ge n`$ and $`\ln Y_n(x)/n\le1/55`$. The all-prime inverse estimate supplies a monic irreducible nontorsion unit polynomial $`F`$ vanishing at $`x`$, of degree at most $`(\ln p)/12`$ and $`H=\ln M(F)<3/160`$. If $`F\nmid R_w`$, the resultant is nonzero, divisible by $`p`$ and satisfies

~~~math
 \frac{\ln|\mathop{\mathrm{Res}}(F,R_w)|}{\ln p}
  \le \frac{\ln6}{12}+\frac{31\cdot3}{160}\frac{256}{255\ln2}<1.
~~~

Thus $`F\mid R_w`$ and, by nontorsion and irreducibility, $`F=P_w`$. This contradicts (2). For $`n\le255`$, successive addition of nonzero directions gives $`Y_n\ge\min(p,n+1)>e^{n/55}`$. For any fixed $`C`$, a sequence of eligible roots with $`w\le Cn`$ and $`\ln Y_n/n\to0`$ would similarly have irreducible marks $`F`$ of degree $`o(n)`$ and $`H=o(1)`$. The same resultant has logarithm at most $`\deg(F)\ln6+CnH=o(n)`$ and gives the same contradiction. [Explicit inverse estimate](../2026-12-15/erasing-binary-positions-to-separate-the-two-halves-of-an-ordinary-sum.md#positive-ordinary-growth-from-a-relation-beyond-the-word) · [Inverse estimate as the observed exponent tends to zero](the-span-of-a-sparse-relation-at-a-large-fair-binary-atom.md#the-arithmetic-cost-of-a-relation)

## Counting the collisions across all full words

Write $`H_s`$ for the Rényi entropy, using natural logarithms, of the sum of a uniform binary word of length $`b`$ at $`\beta`$. Thus $`H_1`$ is Shannon entropy and $`H_\infty`$ is minus the logarithm of the largest atom. For $`1<s<\infty`$ and $`b\ge w`$,

~~~math
 (b-w+1)2^{-w}\ln2
 \ \le\ b\ln2-H_s\ \le \frac{b}{s-1}\ln\bigl(1+(2^{s-1}-1)2^{3-w}\bigr).                   \tag{4}
~~~

The limit of the upper bound at $`s=1`$ is $`b2^{3-w}\ln2`$. The largest atom obeys a different estimate,

~~~math
 \left\lfloor\frac bw\right\rfloor\ln2
 \ \le\ b\ln2-H_\infty\ \le \left\lfloor\frac b{w-3}\right\rfloor\ln2.                           \tag{5}
~~~

For $`w\to\infty`$ and $`w=o(b)`$, the entropy deficit per bit has order $`2^{-w}`$ at each fixed finite order. At order infinity it is asymptotic to $`(\ln2)/w`$. Both estimates hold without change at every prime root at every width where (3) transfers the whole partition, in particular on the original $`n`$ sites if $`w2^w\ln n=o(n)`$.

To prove the upper bound in (4), consider any native collision at its highest differing site. The total of *all* available lower weights, normalized by the highest, is $`1/(\beta-1)`$. Omitting any one of the first $`q-1`$ negative digits leaves less than one. Indeed it suffices that $`\beta^{-(q-1)}>(2-\beta)/(\beta-1)`$, equivalently $`\beta(\beta-1)>(2-\beta)\beta^q=2-\beta^{-1}`$, which follows from $`31/16<\beta<2`$ by (2). Thus at the highest differing site, each word must have a bit followed downwards by $`q-1`$ bits of the opposite value.

For a binary word $`a`$ let $`N(a)`$ count these patterns of length $`q`$. Build the prefix tree of each sum fiber $`F`$, reading from high powers to low. A branch on the path to $`a`$ requires membership of $`a`$ in a pattern at that position by the preceding argument. Assign each of the two edges at a branch conditional probability $`1/2`$ and each forced edge probability one. The leaf probabilities sum to one, so $`\sum_{a\in F}2^{-N(a)}\le1`$. Hölder's inequality gives $`|F|^s\le\sum_{a\in F}2^{(s-1)N(a)}`$.

For uniform bits a single pattern has probability $`2^{1-q}`$. Two specified pattern starts at distance less than $`q-1`$ are incompatible. Starts spaced by at least $`q-1`$ have joint probability $`(2^{1-q})^j`$ for $`j`$ starts. In reading order a new pattern overlaps at most its first bit with previous ones, and its conditional probability is still $`2^{1-q}`$ for either value of that bit. Expanding $`\mathbb E(1+v)^{N}`$ in subsets of starts therefore bounds it by $`(1+v2^{1-q})^b`$ for $`v\ge0`$. Take $`v=2^{s-1}-1`$, sum the fiber inequality over all fibers, and divide by $`2^{bs}`$ to obtain (4)'s upper bound. Taking $`s\downarrow1`$ gives the Shannon assertion.

For the lower bound, let $`A(a)`$ count length-$`w`$ blocks with both ends one and every interior bit zero, or their complements. Swapping either block for the other preserves the sum by (1). Starts of such blocks are separated by at least $`w-2`$ because a start requires the next bit to switch. Hence every other occurrence gives disjoint blocks and $`|F(a)|\ge2^{A(a)/2}`$. Averaging $`\ln|F(a)|`$ over the words gives $`b\ln2-H_1`$. Since $`\mathbb EA=(b-w+1)2^{1-w}`$, this proves the lower bound in (4) for Shannon entropy, and hence for every $`s>1`$ by monotonicity. One can arrange $`\lfloor b/w\rfloor`$ disjoint switchable blocks in one word. This proves the lower bound in (5), while the dissociated sites already give the upper bound.

## Excluding the five-position certificate on the full search interval

For every positive integer $`a`$ one has $`[\mathbb Q(\beta^a):\mathbb Q]=w-2`$. Otherwise two embeddings fixing $`\beta^a`$ would give distinct conjugates of $`\beta`$ of modulus $`\beta>1`$. For $`w>8`$ this degree exceeds six. The rational five-power lemma now implies that any five distinct powers of $`\beta`$ span at least four dimensions over $`\mathbb Q`$. [Five powers over the rationals](two-independent-relations-on-five-power-positions-force-ordinary-binary-growth.md#five-powers-over-the-rationals)

Normalize the smallest exponent of the five to zero. There are $`O(n^4)`$ lists of span at most $`24n`$, and an absolute constant bounds the number of allowed pairs of rows of one-norm at most $`32`$. For each pair of independent rows on each list, choose one row polynomial $`E`$ nonzero at $`\beta`$. Its nonzero integer resultant with $`P_w`$ has logarithm at most $`d\ln32+24n\ln\beta=O_C(n)`$ for $`w\le Cn`$. Thus it has $`O_C(1)`$ prime divisors in the dyad. Any pair of rows actually vanishing at any reduction root forces such a divisor. Summing over the $`O_C(n)`$ eligible lengths proves the $`O_C(n^5)`$ bound. For a single $`w`$ the bound is $`O_C(n^4)`$.

These conclusions occur together in the strict order interval. For any fixed even $`w>8`$ there is a positive proportion of primes at which $`P_w`$ has a root and all its scalar roots have orders strictly greater than $`\sqrt p`$ and at most $`(p-1)/2`$. Indeed choose primes splitting completely in the Galois closure with square roots of the roots adjoined. The fixed-unit order bound excludes $`o(X/\ln X)`$ primes of a dyad up to $`2X`$ where some root has order at most $`\sqrt p`$. The complete splitting also makes every root a square. Removing the $`O_C(n^5)`$ primes above preserves positive proportion for fixed $`w`$. Applying this successively to even $`w\to\infty`$ and choosing each dyad sufficiently far out gives a sequence with the exact minimum weight and signs, near-full ordinary min-entropy, and no five-position certificate throughout span $`24n`$. The density assertion is for each fixed $`w`$. [Fixed-unit order bound and the splitting condition](../2026-12-15/the-full-width-binary-count-at-radicals-of-the-golden-ratio.md#the-interval-for-a-fixed-unit-and-for-the-degree-ten-salem-number)
