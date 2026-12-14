# Weighted subset sums within a constant of the counting bound

Let $p$ be a sufficiently large prime. In any interval of at least $\exp(57\ln p/\ln\ln p)$ distinct consecutive powers modulo $p$, one can select

```math
 m=\left\lfloor\frac{\ln(p/10000)}{\ln(3/2)}\right\rfloor
```

positions so that **every** subset-sum fiber has total weight at most one. A subset $S$ has weight $2^{-|S|}$, including the empty subset. In fact the selected powers have positive integer representatives of total sum strictly below $p$. The zero fiber therefore has weight exactly one, and the maximum weight at a nonzero residue is at most $0.95+o(1)$.

Summing all fiber weights gives the upper bound $\lfloor\ln p/\ln(3/2)\rfloor$. The difference between the two integer bounds is at most **23 positions**. The length hypothesis still exceeds the original prefix of $\lfloor\log_2\lceil\log_2 p\rceil\rfloor$ positions. The theorem below also determines the minimum total size of a system of positive integer weights up to an absolute factor.

## Sampling in intervals of different lengths

The proof applies to any finite list of distinct nonzero residues whose uniform distribution has maximum nontrivial additive Fourier coefficient $o((\ln p)^{-6})$. The stated progression has this property by Garaev's multilinear estimate and smoothing the exponent interval. [Power-interval estimate, equation (2)](weighted-packing-on-incomplete-power-progressions-of-subpower-length.md#fourier-bias-of-the-original-interval) · [Garaev, Theorem 4.1 and Corollary 4.2](https://www.mathnet.ru/links/ad27d33a54917f2c93d0a5ac9ef792ae/rm9367_eng.pdf#page=34)

More generally assume $\lambda=(3/2)^m/p$ stays in a fixed compact subinterval of $(0,1/10000]$. Independently for $1\le i\le m$, choose a list entry $w_i$ conditionally on its positive representative belonging to $[1,L_i]$, where $L_i=\lfloor p/(4i^2)\rfloor$. Their total is at most $\pi^2p/24<p$. Write $e_p(y)=\exp(2\pi i y/p)$, $|t|_p$ for the absolute value of the centered representative, $\nu_i$ for the $`i`$th conditional law and $\widehat\nu_i(t)=\mathbb E e_p(tw_i)$.

Uniformly in $i,t$, its Fourier coefficient differs from the uniform interval coefficient by $o(m^{-3})$. Indeed the indicator of the interval and any of its modulations have normalized Fourier coefficients of total absolute value $O(\ln p)$ by the finite geometric sum. The conditioning probability is $L_i/p+o((\ln p)^{-5})$, with $L_i/p\gg m^{-2}$. Division proves the bound. Set $M=m^5$. For $|t|_p>M$, the uniform interval coefficient is at most $p/(2L_i|t|_p)$. Consequently

```math
 \mu=\max_{i,\ |t|_p>M}|\widehat\nu_i(t)|=O(m^{-3}).
```

The few low frequencies can have large coefficients. We keep their joint contribution.

## Controlling all targets outside the low frequencies

For a function on the cycle use the unnormalized transform $\widehat F(t)=\sum_y F(y)e_p(ty)$ and inverse with factor $1/p$. Let $P_M F$ retain only frequencies $|t|_p\le M$. Write $F$ for the full weighted endpoint function of the $m$ sampled sites. Put $l=\lfloor m/100\rfloor$, $n=m-l$, $s=\lceil n/25\rceil$. A word is light if fewer than $s$ of its first $n$ sites are present. Denote by $U(y)$ the mass of the nonempty words. With probability tending to one,

```math
 U(y)=(P_M F)(y)+\sum_{\substack{S\ {\rm light},\ S\ne\varnothing
                                      \\ \sum_{i\in S} w_i=y}}2^{-|S|}
                +O(e^{-m/2000})\qquad\text{for every }y.                 \tag{1}
```

On this event at most one light word, counting the empty word, hits each target. Here are the details extending the small-bias fiber estimate to a band of exceptional frequencies. [Uniform fiber estimate and suffix argument](the-largest-weighted-fiber-of-randomly-selected-powers-in-a-prime-cycle.md)

* A nonzero signed difference of support size $j$ has return probability at most $(2M+1)/p+\mu^j$ by Fourier inversion, since multiplying a frequency by either sign preserves the band. There are at most $\exp((0.99H_2(0.04)+0.01\ln2+o(1))m)$ light words, where $H_2(v)=-v\ln v-(1-v)\ln(1-v)$. Twice this exponent coefficient is strictly less than $\ln(3/2)$. The squared count times $(2M+1)/p$ tends to zero. Summing the second term over distinct nonzero signed differences costs at most $(1+2\mu)^m-1=o(1)$. This proves the simultaneous injection, including distinctness of all sampled positions.
* Put $r=250$ and $D=\lceil(r+4)\ln p/\ln(1/\max(\mu,1/p))\rceil=o(m)$. Consider $k\le r$ independent rows over $\mathbb F_p$ in at most $m$ coordinates, such that every nonzero vector in their span has more than $D$ nonzero coordinates. At a Fourier vector $\xi\in\mathbb F_p^k$, call a column $v$ low when $|\xi\cdot v|_p\le M$. If at most $D$ columns are outside the band, the low columns span $\mathbb F_p^k$, since otherwise a nonzero combination of rows is supported on at most $D$ sites. Prescribing a basis of low columns and its $k$ inner products fixes $\xi$. Thus there are at most $\binom{m}{k}(2M+1)^k$ such vectors. Every other summand in Fourier inversion has magnitude at most $\mu^D$. Every specified joint reading has probability at most $p^{-k}\binom{m}{k}(2M+1)^k+\mu^D=p^{-k}\exp(o(m))$, uniformly for $k\le r$. The same bound applies after conditioning on sites outside the matrix.
* Let $V$ be the first $n$ sites' weighted function with only subsets of size at least $s$. In a tuple of $r$ of these indicators, erase the support of any nonzero row combination with at most $D$ nonzeros and repeat on the remaining columns. Each erasure lowers the rank. There are at most $rD=o(m)$ erased sites, with $\exp(o(m))$ possible choices of their union. On the remaining sites select $k$ independent rows, condition on the erased samples, and use the previous joint bound. The pivot rows have total weight at most $(3/2)^{nk}$ over all choices. Each other row has weight at most $2^{-s}$ and at most $2^{k+rD}$ possibilities, since its restriction lies in the $k$-dimensional span. Expanding the moment and summing over $k$ and the pivot indices gives

```math
 \mathbb E\sum_y V(y)^r
 \le p\exp(o(m))\left((3/2)^n/p+2^{r+rD-s}\right)^r.
```

  Hence $`\|V\|_\infty\le e^{-0.001m}`$ with probability tending to one, since $\ln(3/2)-250(0.01\ln(3/2)-0.001)<-0.35$. Also $`\|P_M V\|_\infty\le(2M+1)(3/2)^n/p=\exp((-0.01\ln(3/2)+o(1))m)`$ deterministically.

* For each $|t|_p>M$, expand $\mathbb E|\widehat V(t)|^2$ in pairs of subsets. At each differing coordinate the expectation factor is at most $\mu$ in absolute value, by independence and the two possible signs. Enlarging the sum of absolute upper bounds to all pairs gives $(5/4+\mu)^n$. Parseval therefore gives $\mathbb E\sum_y |V(y)-(P_M V)(y)|^2\le(5/4+\mu)^n$. Except on an event of probability $o(1)$ the set $E$ where the pointwise error exceeds $e^{-0.006m}$ has size at most $e^{0.235m}$, since $0.99\ln(5/4)+0.012<0.233$.
* Condition on this prefix. For three suffix words $A,B,C$ whose differences $B-A,C-A$ are independent and have row-span minimum support greater than $D$, the joint bound shows that the probability their sums lie in any common translate of $-E$ is at most $|E|^3p^{-2}\exp(o(m))$. Summing over $8^l$ triples still tends to zero since $0.01\ln8+3(0.235)-2\ln(3/2)<-0.08$. On the complementary event, in any fixed translate of $-E$ the suffix words occupy at most two Hamming balls of radius $D$. Indeed take two $A,B$ at distance greater than $D$ if they exist. For each other $C$, outside at most $D$ coordinates it equals $A+t(B-A)$ for a scalar $t$. A surviving coordinate where $A,B$ differ forces $t=0$ or $1$. This also covers dependent differences, and when no distant pair exists one ball suffices. There are $\exp(o(m))$ words in the two balls.

Let $G$ be the full suffix mass. In $`(V-P_MV)*G`$ the ordinary suffix terms contribute at most $e^{-0.006m}(3/2)^l$ in absolute value. The exceptional words contribute at most $`\exp(o(m))(\|V\|_\infty+\|P_MV\|_\infty)`$. Their sum is $O(e^{-m/2000})$ uniformly over targets. Since projection commutes with convolution, $`(P_M V)*G`$ differs from $P_M F$ by the band projection of the light-word mass. The latter has maximum absolute value at most $(2M+1)/p$ times the count of light words, which is exponentially small with rate greater than $1/2000$. Adding the actual nonempty light-word mass proves (1).

## Bounding the low frequencies together

For $1\le k\le M$ and $i\le\min(m,\lfloor\sqrt{k}/4\rfloor)$, the interval bound with $L_i\ge p/(5i^2)$ gives $|\widehat\nu_i(k)|\le 5i^2/(2k)+o(1)<1/4$. Thus

```math
 \frac{\mathbb E|1+e_p(kw_i)/2|}{3/2}
 \le\frac{\sqrt{5/4+\mathop{\rm Re}\widehat\nu_i(k)}}{3/2}
 \le\sqrt{2/3}<5/6 .
```

Every remaining normalized factor has magnitude at most one. By independence $\mathbb E|\widehat F(k)|/(3/2)^m\le(5/6)^{\min(m,\lfloor\sqrt{k}/4\rfloor)}$. For fixed $j$ there are at most $16(2j+1)$ positive integers with $\lfloor\sqrt{k}/4\rfloor=j$. Including both signs and zero gives

```math
 \mathbb E\frac{\sum_{|k|_p\le M}|\widehat F(k)|}{(3/2)^m}
 \le 1+32\sum_{j\ge0}(2j+1)(5/6)^j+2M(5/6)^m=2113+o(1).
```

With probability greater than $1/2$ for all sufficiently large $p$, this normalized sum is at most $4500$. Intersect with the probability-$`1-o(1)`$ event in (1). At any positive target the single possible light word has weight at most $1/2$. The low-frequency contribution is at most $4500\lambda\le0.45$. The zero fiber is exactly the empty subset by positivity and the total sum bound. This proves the assertion.

## A finite integer packing problem and the real-radix bound

Let $B_m$ be the least possible sum of $m$ distinct positive integers such that every integer subset-sum fiber has full weight at most one. Then, with absolute constants,

```math
 \frac32\big((3/2)^m-1\big)\ \le\ B_m\ \ll\ (3/2)^m .                 \tag{2}
```

For the upper bound take a prime between $10000(3/2)^m$ and $20000(3/2)^m$ by Bertrand's postulate. Apply the construction to the list of all nonzero residues. For the finitely many smaller $m$, distinct powers of two suffice. For the lower bound put $A=(3/2)^m$. The normalized endpoint distribution is the sum of independent digits with inclusion probability $1/3$, hence its mean is $B_m/3$. With unnormalized mass $A$ and at most one at each nonnegative integer, the first moment is at least $A(A-1)/2$. To see this, fill the lowest integers first, with the fractional part of $A$ at the last site. Dividing by $A$ proves (2).

For a finite example the prime $983$ admits fifteen positions in $487$ consecutive powers of $90$ with the full cap and positive representatives totaling $980$. Sixteen positions with positive representatives totaling less than $983$ are impossible by the lower bound in (2). The integer counting bound allowing wraparound is sixteen. The following calculation checks every weighted fiber using integer numerators.

```python
from fractions import Fraction

p = 983
weights = [1, 2, 3, 4, 5, 8, 14, 16, 28, 41, 65, 92, 144, 219, 338]
available = {pow(90, i, p) for i in range(958, 958 + 487)}
assert len(available) == 487 and set(weights) <= available
assert sum(weights) == 980
numerators = [1]
for w in weights:
    updated = [0] * (len(numerators) + w)
    for y, mass in enumerate(numerators):
        updated[y] += 2 * mass
        updated[y + w] += mass
    numerators = updated
assert numerators[0] == max(numerators) == 2**15
assert Fraction(3, 2) * (Fraction(3, 2)**16 - 1) > p - 1
```

This gives an all-width estimate on the short list when its equalities lift to a positive real radix $z=e^h$, $h\to0$. Put $L=\ln(1/h)$, take $m=\lfloor L\rfloor$ and positive integer labels $w_i$ from (2), with total $B=O((3/2)^m)$. Round $\ln(w_i)/h$ down to exponents $t_i$. Their powers differ from the labels by a total of at most $hB=o(1)$, so all $t_i$ are distinct. Repeat them every $b=\lceil\ln(8B)/h\rceil$ positions. After dividing by the starting power of the highest block, all earlier periods together contribute at most $B/(e^{bh}-1)<1/4$ for large $B$. The current subtotal lies within $hB$ of its integer label sum. The target therefore determines a unique current integer subtotal. Its choices have total weight at most one. Inducting on earlier blocks after subtracting each actual choice proves the full weighted cap. Averaging translated periods retains at least $\lceil am/b\rceil$ sites at every width $a$. In particular the guaranteed fraction is

```math
 \frac{h}{\ln(3/2)}
       \left(1-O\!\left(\frac1{\ln(1/h)}\right)\right).
```

For a Salem number $e^h$ the upper bound is $h/\ln(3/2)$ by counting native endpoints. This sharpens the relative error in this case and applies on the original prime positions whenever the complete signed equality partition has this real lift. The estimate still scales with $h$. Uniform positivity over all eligible short prime prefixes remains open. [Endpoint counting and exact lifting](../2026-12-13/a-local-weighted-subset-test-on-arbitrarily-short-prime-power-prefixes.md#a-choice-of-prefix-that-works-at-every-prime)
