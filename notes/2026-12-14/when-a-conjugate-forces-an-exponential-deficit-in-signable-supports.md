# When a conjugate forces an exponential deficit in signable supports

For a nonzero algebraic unit $\alpha$ write $S_n(\alpha)$ for the number of subsets of the first $n$ power positions whose entire support admits signs summing to zero. Include the empty support. Fix $u>\sqrt{2}$. If some conjugate $z$ satisfies $\max(|z|,|z|^{-1})\ge u$, there is a constant $\eta(u)>0$ such that, in every degree and at every length,
```math
                  S_n(\alpha)\le 2^{(1-\eta(u))n}.
```
This includes Salem numbers in $[u,2)$, with any number of conjugates on the unit circle. For $u=\sqrt{3}$ one can take $\eta=1/32$. The same bounds hold at every root of every irreducible substitution $P(T^h)$ of the original minimal polynomial. A two-test construction below covers all these substitutions simultaneously at each sufficiently large width. Bounding signable supports when all conjugates have two-sided modulus near one remains open.

Passing to a conjugate preserves every signed equality. Passing to the inverse reflects the support by $i\mapsto n-1-i$ and preserves its count. We can therefore work directly with $|z|\ge u$. At $|z|\ge2$ the largest nonzero term of a signed word exceeds the sum of the other moduli, so only the empty support is possible. The rest of the proof uses the compact range $u\le|z|\le2$.

## Counting supports by a four-word collision

Take two independent uniformly random binary words on all $n$ sites. Their digitwise difference has independent digits that are zero with probability $1/2$ and take each sign with probability $1/4$. Its support $U$ is a uniform subset, and conditional on $U$ all its signs are fair. Let $p_n$ be the probability that this signed word returns to zero. For every $v>1/2$,
```math
  2^{-n}S_n(z)\le 2^{vn}p_n + \Pr(|U|>vn).
```
Indeed a signable support of size at most $vn$ returns with conditional probability at least $2^{-vn}$.

Put $R=z^2$ and $r=\lfloor n/2\rfloor$. Let $\mu$ be the probability law of a binary sum of $1,R,\ldots,R^{r-1}$ and let $\nu$ be the law of the difference of two independent such sums. Its squared $\ell^2$ norm is the probability $E_r$ that four independent binary sums satisfy $X+Y=Z+W$. For the first $2r$ sites, the signed return law is the convolution of $\nu$ and its dilation by $z$. Cauchy–Schwarz gives mass at most $E_r$ at every point. An extra independent digit also preserves this upper bound. Thus $p_n\le E_r$.

## A uniform gain over the bound from separated binary words

Write $q=1/R$ and $`C_q=\{\sum_{j\ge0}b_jq^j:b_j\in\{0,1\}\}`$. Scaling and reversing the digits permits computation of $E_r$ using the first $r$ powers of $q$. For $u\le|z|\le2$ the parameter $q$ lies in the compact annulus $1/4\le|q|\le u^{-2}<1/2$. Distinct length-$`i`$ binary prefixes are separated by at least $\sigma |q|^{i-1}$, where $\sigma=(1-2u^{-2})/(1-u^{-2})>0$. This follows by taking the first unequal digits and summing the remaining tail. The sets $C_q$ vary continuously in Hausdorff distance by uniform convergence of the digit series.

**No finite union of translates of $C_q$ contains $C_q+C_q-C_q$.** Indeed $0\in C_q$, so such a covering would cover $C_q+C_q$ and, by induction, every finite sum of copies of $C_q$ by finitely many translates of $C_q$. The set $C_q$ has Hausdorff dimension at most $\ln2/\ln(1/|q|)<1$, by its $2^i$ cylinder cover. On the other hand some finite sum of copies of $C_q$ has interior in the real line for real $q$, or in the complex plane for nonreal $q$. Here is an elementary proof of the latter assertion. For nonreal $q$ use the real basis $1,q$ of the plane. Rounding in this basis approximates any point with error at most $(1+|q|)/2$. In the closed disk of radius $D=(1+|q|)/(2|q|^2)$ the rounded integer coefficients are bounded in magnitude by a fixed $K$. Every point in the disk thus has the form $b+cq+q^2w$ with $|b|,|c|\le K$ integers and $|w|\le D$. Iteration places the disk in the digit set with coefficients from $-K$ through $K$, a translate of the sum of $2K$ copies of $C_q$. For real $q$, round in the real line with error at most $1/2$ on the interval of radius $1/(2|q|)$ and use one digit per step. This proves the assertion.

To count four-word equalities, first draw the three words $X,Y,Z$ from the low powers of $q$ upwards. At a prefix length $i$, let $p_i$ be the partial sum $X_i+Y_i-Z_i$. For any fourth prefix $w_i$ that can still complete an equality, the offset $(p_i-w_i)/q^i$ has modulus at most $4A$, where $A=(1-u^{-2})^{-1}$. Retain all prefixes meeting that bound. Separation of fourth prefixes in the disk of radius $4A|q|^i$ bounds their number by a constant $M(u)$, by packing disks; the empty prefix at $i=0$ is included.

There are $k$ and $\epsilon>0$ depending only on $u$ such that, for any list of at most $M(u)$ offsets in this disk of normalized radius $4A$, a block of $k$ digits of the three input words has probability at least $\epsilon$ of eliminating every retained prefix. To see this, pad the list to length $M(u)$ if nonempty. The maximum, over $y\in C_q+C_q-C_q$, of its distance from the union of the translates $C_q$ by the negatives of these offsets is positive by the covering assertion. This maximum is continuous in $q$ and in all offsets and hence has a positive minimum $b$ on their compact parameter space. Choose $k$ with $7A u^{-2k}<b$. Represent a maximizing $y$ by three infinite words and prescribe their first $k$ digits. Their sum differs from $y$ by at most $3A|q|^k$. For any old offset, completing a new retained prefix would put that block sum within $4A|q|^k$ of one of the indicated translates, because the next $k$ digits of the fourth word give a member of $C_q$. This is impossible. The prescribed triple has probability $2^{-3k}$. For the survival calculation it suffices to track descendants of prefixes retained at each preceding cut, since a full equality must meet every bound.

Successive blocks are independent conditional on the prefixes already read. The probability that any matching fourth word is possible is at most $(1-2^{-3k})^{\lfloor r/k\rfloor}$. When possible, there is just one matching fourth word by binary separation. It follows that
```math
                    E_r\le 2^{-r}(1-2^{-3k})^{\lfloor r/k\rfloor}.
```
Taking $v>1/2$ sufficiently close to $1/2$ in the support bound and using Hoeffding's inequality gives exponential decay of $2^{-n}S_n$ uniformly for large $n$. At the remaining finitely many positive lengths the singleton support cannot return, giving a uniform positive deficit there as well.

For a real $z$ this four-word estimate also follows directly from the additive-energy theorem of Dyatlov and Zahl. At $R=z^2>2$ the Bernoulli Cantor set is regular of dimension $\ln2/\ln R$ by first-digit separation and cylinder masses. The theorem gives an improvement over the scale-$`R^{-r}`$ probability bound $2^{-r}$. Extending a finite four-word equality by independently sampled infinite tails incurs a displacement at most a constant times $R^{-r}$. The elementary argument above gives the required gain for all complex phases. [Dyatlov and Zahl, Theorem 6](https://arxiv.org/abs/1504.06589)

For nonreal parameters, the same proof applies on any compact family with $|q|<1/\sqrt2$ for which the two first-digit sets $qC_q$ and $1+qC_q$ are disjoint. Their positive separation is then uniform and gives the same prefix packing bound. The cylinder dimension is below two, so a finite union of translates cannot contain a disk. In particular this gives regions below the real threshold: at purely imaginary $q$ with $|q|<1/\sqrt2$, the real part of the tail of a signed difference after its first digit has magnitude at most $|q|^2/(1-|q|^2)<1$, since odd powers are imaginary. Separation persists in an open neighborhood. Thus along the rays where $z^2$ is purely imaginary, every compact interval of moduli $|z|>2^{1/4}$ has a uniform signable-support deficit that persists in a neighborhood of those rays.

## A numerical exponent from ternary separation

If $|z|\ge\sqrt3$, then $|R|\ge3$. The digits $-1,0,1$ give distinct sums at $R$, since the leading coefficient of a difference has magnitude at least one and all earlier coefficients have magnitude at most two. Consequently the four-word probability is exactly
```math
                         E_r=(3/8)^r .
```
This is the product of the one-site squared probabilities $(1/4)^2+(1/2)^2+(1/4)^2$. Take $v=16/25$. The bound $\log_2(8/3)>7/5$ and Hoeffding's inequality give
```math
    2^{-n} S_n(z)\le\sqrt{8/3}\,2^{-3n/50}+e^{-49n/1250}
                \le (8/3)2^{-7n/125}.
```
Here $\ln 2<7/10$. For $n\ge64$ the last expression is at most $2^{-n/32}$. For $1\le n\le64$, the minimal polynomial has degree at least two. Its binary reduction divides every signable support polynomial. This leaves at most $2^{\max(n-d,0)}\le2^{31n/32}$ choices when $d\ge2$ and $n\le64$. This proves the explicit all-length bound. These rational comparisons check the constants.
```python
from fractions import Fraction
assert Fraction(8, 3)**5 > 2**7
assert Fraction(8, 3)**125 < 2**198   # 64*(7/125-1/32) = 198/125
```

## Sparse supports at every expanding modulus

For all $u>1$ one obtains a finite estimate for a random support of density $p$. This includes a Salem number arbitrarily close to one, and the constants are independent of its degree. Let $k=\lceil\ln3/\ln u\rceil$ and let $Z_n(t)$ be the sum of $t^{|F|}$ over all signed zero words on the $n$ sites, including zero, with $|F|$ the number of nonzero coefficients. For $0\le t\le1/2$ one has
```math
             Z_n(t)\le \big((1+2t)^k-2kt\big)^{n/k}.
```

To prove this, let $p=2t/(1+2t)$ and give an independent digit law mass $1-p$ at zero and $p/2$ at each sign. The normalized signed count is its return probability. On the compact character group dual to the discrete additive group of the powers, its site characteristic function is $1-p+p\cos v\ge0$. Partition the sites into their $k$ residue classes. Hölder bounds the average of the product by the product of the $`k`$th moments of the separate class products, each taken to the power $1/k$. A class of length $L$ has $`k`$th moment equal to the return probability for independent digits $D$ on its $L$ sites, where each $D$ is a sum of $k$ independent sparse signed digits.

Condition on the positions having $|D|\ge2$ and their values. The vector of digits from $-1,0,1$ on the remaining positions that would achieve a return is uniquely determined if it exists, since $|z|^k\ge3$. The largest atom of $D$ is at zero, for example because its characteristic function is nonnegative. Summing over the exceptional positions bounds the class return probability by
```math
        \big(\Pr(|D|\ge2)+\Pr(D=0)\big)^L
        =\big(1-\Pr(|D|=1)\big)^L
        \le\big(1-kp(1-p)^{k-1}\big)^L .
```
The last inequality counts outcomes with exactly one occupied digit. The class lengths sum to $n$. Undoing the normalization gives the stated estimate.

Consequently a Bernoulli-$`p`$ support $U$ satisfies, for $0<p\le1/3$,
```math
 (1-p)^n\ \le\ \Pr(U\text{ admits a zero signing})
     \ \le\ (1-p)^n Z_n\big(p/(1-p)\big)
     \ \le\ \big[(1+p)^k-2kp(1-p)^{k-1}\big]^{n/k}.
```
The lower bound is the empty support. Each signable support contributes at least one signing to the middle bound. As $kp\to0$ the logarithm of the ratio to the empty-support lower bound is at most $(2+o(1))(k-1)np^2$. For $p\le1/(10k)$ the probability is at most $\exp(-2pn/3)$ at every width. Indeed for $t=p/(1-p)\le10p/9$,
```math
 k^{-1}\ln((1+2t)^k-2kt)\le2(k-1)t^2 e^{2kt}
                 \le (200/63)(k-1)p^2 .
```
This uses the binomial tail and $e^{2/9}\le9/7$. Since $n\ln(1-p)\le-pn$, the asserted bound follows. For Salem numbers $u$ tending to one the allowed density has order $\ln u$. These finite bounds are uniform in the width, including at varying degree. Earlier asymptotic moment results give finer weight-conditioned exponents under the scaling assumption $d\ln(2n)=o(n\ln u)$. [Sparse signings and the asymptotic moment formula](../2026-12-13/which-sparse-supports-carry-many-zero-signings-at-a-near-one-unit.md)

A related positive statement concerns how much of a thin mask can actually be kept. Let $b(U)$ be its largest number of independent sites and fix $0<p\le1/(2\sqrt e)$. Remove disjoint signed zero supports until the remainder is independent. The union removed is signable, so $|U|-b(U)$ is bounded by the largest size $D(U)$ of a signable subset contained in $U$, with $D(U)=0$ when only the empty support qualifies. Counting all contained signed zero words and taking expectations gives $`\mathbb E\exp(D(U)/2)\le Z_n(\sqrt e\,p)`$. Jensen and the signed-count estimate therefore give
```math
  \mathbb E b(U)\ge pn-\frac{2n}{k}
        \ln\big[(1+2\sqrt e\,p)^k-2k\sqrt e\,p\big] .
```
In particular when $kp\to0$ the expected fraction of the $pn$ mean number of sites lost is at most $(4e+o(1))(k-1)p$. This uses actual ordinary sums on the sampled sites.

## Measuring the independent fraction within the original cyclic group

For the $n$ powers of a nonzero multiplier in an odd prime field, let $b$ be the largest number of independent positions. For a Bernoulli-$`p`$ support write $A(p)$ for the probability of admitting some signing with sum zero in that field. The following numerical measurement uses only the finite cyclic group:
```math
 p_* = \sup\{0\lt p\le1/2:A(p)\le e^{-pn/2}\},
 \qquad \frac{b}{128n}\le p_*\le \frac{4(\ln8)b}{n}.
```
In fact every density $p\le b/(128n)$ meets the displayed probability test. The finite signed-return bound for geometric lists is $Z_n(t)\le\exp(16n^2t^2/b)$ for $0\le t\le b/(8n)$. It follows by covering the list exactly $b$ times with the translates of an independent $b$-set and applying Hölder to the character products. Put $t=p/(1-p)\le2p$. Then $A(p)\le(1-p)^n Z_n(t)\le e^{-pn/2}$ throughout the stated range. [Signed-return bound for original prime lists, equation (1)](two-binary-polynomial-divisibility-tests-at-each-original-width.md#a-random-pair-at-one-known-positive-rank)

Conversely every subset contains a signable subset obtained by deleting at most $b$ sites: greedily collect disjoint signed returns until only an independent remainder remains, then take the union of the collected returns. The mass of the supersets obtained from any given signable set by adding at most $b$ sites is at most its own Bernoulli mass times $\sum_{j\le b}\binom nj t^j$. For $p\le1/2$ this sum is at most $8^b(1+t/8)^n\le8^b e^{pn/4}$. The covering gives $1\le A(p)8^b e^{pn/4}$. Hence a passing density has $b\ge pn/(4\ln8)$. In particular a fixed positive density passing the finite probability test at every sufficiently large eligible prime input is equivalent to the requested uniform fraction. For the sparse analytic estimate above the only group property required by its Hölder proof is that ternary sums be distinct on every residue class of the stride-$`k`$ list. That hypothesis can also be tested directly on the finite cyclic input.

## One full-width divisor after testing an initial interval

At a root of an irreducible $P(T^h)$ the $h$ residue classes of powers are independent over the field generated by its $`h`$th power. The number of signable supports is the product of the $S_L(P)$ for the residue classes of lengths $L$. Thus the same bound $2^{(1-\eta)a}$ holds at width $a$, regardless of $h$ and the degree of $P$.

Take $m=\lfloor c a\rfloor$ with $0<c<\eta/(1+\log_2 3)$. Test the first $m$ sites for any signed relation. Passing already gives $2^m$ distinct ordinary subset sums. A failure leaves at most $m3^m$ possible irreducible marked factors from the signed words of degree below $m$. For the second test choose a single monic irreducible $Q$ of degree $a-m$ over $\mathbb F_2$ for all $a$ sites. At each candidate belonging to the class above, at most $2^{(1-\eta)a}$ nonempty supports can be signed to zero. For each such support the chance of divisibility by a random $Q$ is at most $`2a\,2^{-(a-m)}`$. The expected number of missed candidates is therefore at most
```math
          2a m\,3^m\,2^{m-\eta a},
```
which tends to zero. Some single second divisor therefore suffices for all original widths large enough, with the divisor chosen separately at each width. At a passing input, an endpoint together with its binary remainder distinguishes all $2^a$ words. This supplies at least $2^m$ actual endpoints. At $u=\sqrt3$ one can take $m=\lfloor a/84\rfloor$. The same tests transfer to eligible prime-field marks having these signed collision partitions. [Divisor probability, endpoint readings and the every-prime lift](two-binary-polynomial-divisibility-tests-at-each-original-width.md)

A single full-width divisor with growing surplus necessarily misses members of this class. If $Q$ is irreducible of degree $a-r$ with nonzero constant term, choose the binary cofactor of degree below $r$ uniquely so that the first $r$ coefficients of its product with $Q$ are all one. This is inversion modulo $T^r$. Give the integer lift of that support a minus sign at the constant coefficient and plus signs elsewhere. For $r\ge3$ the lift has a unique positive zero $x<1$; its signed word witnesses failure at $x$. For any fixed $1<v<2$, once $r$ is large we have $\sum_{j=1}^{r-1}v^{-j}>1$, so $x<1/v$. The zero is a nontorsion algebraic unit, since the extremal coefficients are units. Thus its inverse exceeds $v$, with the miss witnessed on the prescribed full-width support. Every such native partition is realized at an eligible prime input of the same sufficiently large width. [Prime realization](../2026-12-13/realizing-the-worst-weighted-subset-masks-in-every-prime-dyad.md)
