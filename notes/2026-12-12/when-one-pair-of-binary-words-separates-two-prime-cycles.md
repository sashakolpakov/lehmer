# When one pair of binary words separates two prime cycles

For a prime $p$ and $x\in\mathbb F_p^\times$, label each binary word of width $n$ by $\sum_{i<n}\epsilon_i x^i$ in the additive cycle $C_p$. Its partition identifies any two words with the same label. On the deterministic prime and multiplier sequence selected by short ordinary binary sums, let $K_n$ count the distinct labels. Define $r_n$ to be the smallest prime at which some multiplier gives exactly the same partition of the same words. The primary prime itself is admissible. The comparisons below use all $n$ original binary positions with their original order. A related least-prime result for triangular blocks uses an enlarged digit alphabet. [Ordinary input selection](one-ordinary-multiplier-per-width-with-half-the-bits-in-each-block.md#what-a-short-minimizer-guarantees-at-full-width) · [Triangular block result](../../solved-conjectures/research/lehmer-mahler-measure/the-smallest-prime-realizing-an-optimal-triangular-block-partition.md)

## Bounds for the smallest prime with the same word partition

Write $P$ for the recovered irreducible unit polynomial of degree $d< w\le\ln n$, where $w$ is the prefix width used in selecting $x$. Put $H=\ln M(P)$, so $0<H\le (25/44)\ln 2$. At every sufficiently large selected width,
```math
                K_n\ \le\ r_n\ \le\ 2n^d e^{(n-1)H}.                  \tag{1}
```
The first inequality counts labels. For the upper bound, every difference between binary words is a polynomial $F$ of degree below $n$ with signed coefficients in $`\{-1,0,1\}`$. If $\alpha$ is a root of $P$ and $F(\alpha)\ne0$, then
```math
         1\le |N(F(\alpha))|\le n^d e^{(n-1)H}=:Y_0.                 \tag{2}
```
Indeed at each conjugate $\gamma$ the value is at most $n\max(1,|\gamma|^{n-1})$. For every prime $q>Y_0$ with a root $y$ of $P$ modulo $q$, this root realizes the exact native partition. A new collision would make $q$ divide the nonzero resultant of $P$ and $F$, contrary to (2). Selection already identifies the primary partition with the native one.

Every dyad $(Y,2Y]$ for $Y\ge n^d$ contains a prime having a root of $P$, uniformly at sufficiently large widths. Here are the details needed as degree varies. The field $K=\mathbb Q(\alpha)$ has $\ln |\Delta_K|\le d\ln d+(2d-2)H$ by Hadamard on its power-basis Vandermonde. Thus $\ln Y/\ln(|\Delta_K|d^d)\to\infty$ uniformly. Apply the relative prime-ideal asymptotic of Thorner and Zaman to the trivial extension $K/K$. In the absence of an exceptional zero the dyadic main term has size $Y/\ln Y$. With an exceptional zero $\beta$ it has size comparable to $(Y/\ln Y)\min(1,(1-\beta)\ln Y)$, by integrating $(1-t^{\beta-1})/\ln t$ on that dyad. The main term at either endpoint is bounded by a constant times this increment, since $`\mathop{\mathrm{Li}}(X)-\mathop{\mathrm{Li}}(X^\beta)=\int_{X^\beta}^X du/\ln u\le X(1-X^{\beta-1})/(\beta\ln X)`$, and $1-(2Y)^{\beta-1}\le 2(1-Y^{\beta-1})$ for $Y\ge2$ and $\beta\ge1/2$. Therefore the relative error tends uniformly to zero after subtraction. The lower bound for $1-\beta$ is $\exp[-O(d\ln(2d))]$ here. The resulting number of prime ideals dominates $O(d\sqrt{2Y})$, an upper bound for those in the dyad of residue degree at least two. A degree-one prime ideal gives the required root by reduction of $\alpha$. Taking $Y=Y_0$ proves (1). [Thorner and Zaman, Corollary 1.2 and (1.4)](https://arxiv.org/pdf/1803.02823)

For small $H$ the native maximum-atom bound gives $\ln K_n\ge nH(1-Ce^{-c/H})$ with absolute constants. In particular, along a hypothetical selected family with $H\to0$,
```math
                         \frac{\ln r_n}{nH}\longrightarrow1.            \tag{3}
```
Indeed $d\le\ln n$ and $1/H\ll(1+d)^2$ by Dobrowolski, so $d\ln n=o(nH)$. Thus (1) measures the amount of prime-cycle compression even if the exponent tends to zero. [Maximum-atom estimate](../../solved-conjectures/research/lehmer-mahler-measure/total-variation-cutoff-at-degree-one-primes-of-a-fixed-algebraic-unit.md#high-fourier-moments-and-disjoint-complete-binary-sums) · [Dobrowolski's bound](https://doi.org/10.4064/aa-34-4-391-401)

## A single collision in a second prescribed prime cycle

Fix a positive rational $t<1/2$. At each selected width, recover a polynomial using only arithmetic modulo the primary prime. Among monic integer polynomials of degree less than $w$ with coefficient magnitudes at most $B_w=2^w w$ that vanish at $x$ modulo $p$, take one of least degree. This rule returns $P$ uniquely for all sufficiently large widths. Indeed $P$ lies in the box by the elementary-symmetric coefficient bound $2^d e^H$. For each polynomial $R$ in the search box, $|N(R(\alpha))|\le (w B_w)^d e^{(w-1)H}<p$ since $w\le\ln n$ and $p>2^n$. Vanishing at $x$ makes this norm divisible by $p$, hence zero. Every such $R$ therefore contains $P$ as a factor.

Put $Y=2^{\lfloor tn\rfloor}$. Take the least prime $q\in(Y,2Y]$ at which the recovered polynomial has a root, and its least nonnegative root $y$. These searches succeed at every large width by the dyadic result, since $d\ln n=o(n)$. Both multipliers are units since $P(0)=\pm1$. The following finite group assertion is equivalent to Lehmer's conjecture. For **some fixed** rational $t\in(0,1/2)$ and infinitely many widths there is one signed word with
```math
    F(T)=\sum_{i\lt n}a_i T^i,\qquad a_i\in\{-1,0,1\},\qquad
                  F(y)=0\pmod q,\qquad F(x)\ne0\pmod p.                \tag{4}
```
The positive and negative positions specify two ordinary subsets. Only their two sums in each cycle enter the witness. There are two useful finite thresholds. If $q<K_n$, any multiplier in $C_q$ identifies some two distinct primary labels by pigeonholing one word per primary label. If $q>Y_0$, every root of $P$ in $C_q$ preserves the whole partition by (2). These are strict inequalities and the argument does not decide the entire intermediate interval.

If Lehmer holds, the selected sequence has $`\ln K_n/n\to h_*>0`$ by the ordinary subset-sum comparison. Choose $`t\ln2<h_*`$; then $q<K_n$ and (4) holds at every large width. Conversely any witness gives $F(\alpha)\ne0$ and $q\mid N(F(\alpha))$. Thus
```math
                 H\ge\frac{\lfloor tn\rfloor\ln2-d\ln n}{n-1}.
```
If Lehmer fails, the prefix minima have vanishing logarithmic rate. The uniform binary growth comparison bounds the selected $H$ by a constant times that rate, so $H\to0$ and (4) eventually fails for each fixed $t$. This argument also proves that $\limsup (\ln r_n)/n>0$ is equivalent to Lehmer. The unresolved part is the existence of the absolute positive scale $t$ in (4). [Prefix selection and growth comparison](one-ordinary-multiplier-per-width-with-half-the-bits-in-each-block.md#what-a-short-minimizer-guarantees-at-full-width)

## How large a second cycle already has a separating pair

For an absolute $c_0>0$ let
```math
             f(d)=\left(\frac{\ln\ln(3d)}{\ln(3d)}\right)^3.
```
At every sufficiently large selected width, the least prime with a root in $(\exp(c_0 n f(d)),2\exp(c_0 n f(d))]$ and every root there give a witness in (4). Indeed the native word counts are submultiplicative, so each finite normalized logarithm is at least its limiting rate. Consequently $\ln K_n\ge 0.44n\min(H,\ln2)$. Dobrowolski gives $H\ge c_1 f(d)$ for an absolute $c_1>0$, including bounded degrees after decreasing the constant. Choose $c_0<0.44c_1$. The dyad lies below $K_n$ at large widths and above $n^d$ for the prime existence estimate. This proves existence of separating pairs at an explicit moving scale. The factor $f(d)$ can still tend to zero. [Binary growth comparison, Theorem 1](https://arxiv.org/pdf/1810.13363) · [Dobrowolski's bound](https://doi.org/10.4064/aa-34-4-391-401)

The pair can be extracted by processing the positions once. For each occupied residue in $C_q$ keep one word and its value in $C_p$. At the next position insert both the old entry and its translate by $(y^i,x^i)$ into the next table. On encountering equal secondary residues with different primary values, the two stored paths give the witness, with zeros appended if necessary. Entries agreeing in both residues can be merged because future translates are identical. Induction shows that if the scan finishes without finding a witness, every occupied secondary residue determines a unique primary value. The decision takes $O(nq)$ modular operations and two tables of at most $q$ entries. Parent pointers for recovering the two subsets take at most $O(nq)$ storage.

For an exact example take the degree-ten Lehmer polynomial and the roots $x=4355$ modulo $65537$ and $y=16$ modulo $67$. The subsets $`\{4\}`$ and $`\{0,3\}`$ have common secondary value $10$. Their primary values are respectively $60027$ and $36869$. The difference $F(T)=T^4-T^3-1$ has resultant $67$ with Lehmer's polynomial. This exhibits a separating pair at one fixed source.

For the same polynomial, the **smallest** prime realizing its full native width-eleven binary partition is $7457$. The only nonzero native signed differences at width eleven are $\pm P$, and the two zero coefficients of $P$ allow four common assignments. The native partition thus has $2048-4=2044$ classes. Any realizing multiplier must be a root of $P$. At a root all native equalities already hold, so a support count of $2044$ suffices. In the $635$ primes from $2044$ through $7457$ inclusive, the first successful prime is $7457$, with precisely two successful multipliers $3971$ and $7211$. One computation extracted the roots from the gcd with $T^q-T$ and propagated sets. An independent computation tested every residue for the root condition and used circular bit shifts for the counts. The latter check can be reproduced using plain Python.

```python
from math import isqrt

coefficients = [1, 1, 0, -1, -1, -1, -1, -1, 0, 1, 1]
for q in range(2044, 7458):
    if any(q % divisor == 0 for divisor in range(2, isqrt(q) + 1)):
        continue
    mask = (1 << q) - 1
    for y in range(1, q):
        value = 0
        for coefficient in coefficients:
            value = (value * y + coefficient) % q
        if value:
            continue
        support = step = 1
        for _ in range(11):
            support |= ((support << step) & mask) | (support >> (q - step))
            step = step * y % q
        if support.bit_count() == 2044:
            print(q, y)
```
