# How many disjoint sparse switches fit in a single secondary fiber

Let $\beta$ be a Salem number, put $H=\log\beta$, and let $\alpha^b=\beta$ with $[\mathbb Q(\alpha):\mathbb Q(\beta)]=b$. This includes $\alpha=\beta$, $b=1$. Write $d=[\mathbb Q(\alpha):\mathbb Q]$, so $\log M(\alpha)=H$. Assume the width-$`n`$ partition of binary words at a primary multiplier $x\in\mathbb F_p^\times$ equals the native partition at $\alpha$, with $p$ odd. Take arbitrary secondary multipliers $y_t\in\mathbb F_{q_t}^\times$ and $Q=\prod_t q_t$. Along $H\to0$ and $d\log n=o(nH)$, suppose $\log Q\le anH$ for fixed $0<a<1$. Define
```math
   D=\left\lceil\frac{-\log(1-e^{-H})}{H}\right\rceil
       \sim \frac{\log(1/H)}{H}.
```

One joint secondary fiber contains a middle-layer cube formed by $r$ disjoint equal-weight switches, where the maximum such dimension satisfies
```math
                      \liminf \frac rD\ge\frac12\log(1/a).
```
All $2^r$ orientations have distinct primary readings. One can additionally require that all $3^r$ signed sums of their primary increments are different. The switches can have different shapes. Using a common translated shape still gives order $1/H$ switches in every reciprocal signature. [One translated switch in every strip](independent-binary-switches-in-one-fiber-of-several-secondary-cycles.md)

## Sparse ordinary sums after arbitrary deletions

On any $m$ remaining sites, at least $\rho_D^m$ distinct native values have representatives with at most $m/D+b$ ones, where $\rho_D^{-1}+\rho_D^{-D}=1$ and $\rho_D>1$. In one lane of exponents modulo $b$, read the entries in ascending order. Use the binary words in which successive ones are at least $D$ positions apart in the *rank order of the remaining entries*. Actual exponents after division by the stride are at least that far apart. At the largest differing exponent $i$, the lower terms in the word missing that exponent have sum strictly less than
```math
                \frac{\beta^{i-1}}{1-\beta^{-D}}\le\beta^i .
```
The first inequality is strict since the digit sum is finite. Higher common terms cancel. This proves that all allowed words in that lane have different native readings. Counts multiply across lanes by the relative basis $1,\alpha,\ldots,\alpha^{b-1}$. [Separated words at a positive expanding conjugate](../2026-12-09/how-much-ordinary-subset-growth-survives-a-minimum-space-between-ones.md)

The number $A_t$ of separated patterns on $t$ sites satisfies $A_t=A_{t-1}+A_{t-D}$ for $t\ge1$, with $A_t=1$ at $t\le0$. Thus $A_t\ge\rho_D^t$ for every $t$, including short lanes. A lane of length $t$ uses at most $t/D+1$ ones. Also $\log\rho_D\sim H$. At $s=H$, $e^{-s}+e^{-Ds}\le1$. At $s=(1-\epsilon)H$ with any fixed $0<\epsilon<1$, one has $e^{-Ds}\asymp H^{1-\epsilon}\gg1-e^{-s}$, giving the other bound on the root.

## Growing the cube in one joint secondary fiber

Suppose $j$ switches have been chosen with disjoint supports, and that all signed combinations of their increments are different at $x$. Write $V_j$ for the subset of $\mathbb F_p$ given by their combinations with coefficients in $`\{-2,-1,0,1,2\}`$. It has at most $5^j$ elements. On the $m$ unused positions choose one sparse witness per value in the preceding construction. All chosen witnesses have different primary readings. Partition them by their complete secondary tuple and their Hamming weight, at a cost of at most $Q(n+1)$ classes.

If $\rho_D^m>2\cdot5^j Q(n+1)$, a class has more than $2\cdot5^j$ witnesses. Fix one witness in it. Its primary differences $v$ from the other witnesses, including its own zero difference, are all different. At most $2\cdot5^j$ of these have $v\in V_j$ or $2v\in V_j$, since $p$ is odd. Choose any other difference. It defines a new equal-weight switch with zero increment at every secondary marking. Its primary increment obeys no relation with the preceding ones having coefficients of absolute value at most two and a nonzero new coefficient. Thus all signed primary sums remain different.

Only the positions where the two witnesses differ need be reserved. There are at most $2m/D+2b$ of them, and the restrictions of the two witnesses to them still have equal weights since all common bits were removed. Hence the number of unused sites after $j$ switches satisfies
```math
            m_j\ge (n+bD)(1-2/D)^j-bD
```
once $D>2$. We have $bD=o(n)$ from $b\le d$ and $\log(1/H)=O(\log n)$, since $nH\to\infty$. We also have $D=o(nH)$. Indeed the degree bound for nontorsion units gives $D=o(d)$ as $H\to0$, and $d\log n=o(nH)$. [Voutier's explicit degree bound](https://arxiv.org/abs/1211.3110)

For every fixed $c<\tfrac12\log(1/a)$ one has $e^{-2c}>a$. As long as $0\le j\le cD$, the unused fraction is at least $e^{-2c}-o(1)$. Thus $m_j\log\rho_D$ exceeds $\log Q+j\log5+\log(2(n+1))$ for large $n$, so the iteration reaches $\lfloor cD\rfloor$. On each switch the two orientations have the same weight, necessarily half the number of its changed bits. Fix a word with half the remaining positions rounded down. This places every orientation in one joint secondary fiber at total weight $\lfloor n/2\rfloor$.

For an exact finite example use the same Lehmer-polynomial roots $x=4355\bmod65537$ and $y=16\bmod67$ as in the translated-switch example. There are seven disjoint switches on the original 40 sites, each exchanging just two ones for two other ones. In the order used, the two sides of each switch have rank spacing at least $12$ among the remaining sites, which equals $D$ for Lehmer's number.

| First pair | Second pair | Common reading modulo 67 | Primary increment modulo 65537 |
| --- | --- | --- | --- |
| 2, 31 | 10, 32 | 27 | 54301 |
| 4, 37 | 19, 33 | 20 | 39708 |
| 7, 30 | 15, 34 | 38 | 12155 |
| 1, 29 | 5, 22 | 63 | 50495 |
| 8, 27 | 9, 25 | 57 | 42143 |
| 3, 39 | 6, 36 | 23 | 47908 |
| 0, 28 | 12, 35 | 50 | 40259 |

Fix ones at sites $11,13,14,16,17,18$ and zeros on the other unused positions. Every orientation then has exactly $20$ ones and common secondary label $37$. Iterating $A\longmapsto A\cup(A+w)\cup(A-w)$ modulo $65537$ from $`A=\{0\}`$ on the seven displayed increments gives sizes $3,9,27,81,243,729,2187$. Hence all $128$ orientations have distinct primary readings.

## Counting primes admitting a smaller switch

For compatible secondary roots, the scale $D$ can also be an upper bound. Take rational primes in an interval where $\log q=(a+o(1))nH$ uniformly, for fixed $a>0$. For each fixed $0<\epsilon<a$, at most $\exp((a-\epsilon+o(1))nH)$ such primes can have a nonzero native signed word on at most $(a-\epsilon)n/D$ sites that vanishes at any reduction of $\alpha$ to $\mathbb F_q$.

Indeed the number of candidate signed words is at most $\sum_{i\le(a-\epsilon)n/D}\binom ni 2^i=\exp((a-\epsilon+o(1))nH)$ as an upper bound, since $D\sim\log(1/H)/H$ and $\log D\sim\log(1/H)$. A nonzero native reading has nonzero integral norm at most $n^d\exp((n-1)H)$. Each candidate can therefore exclude only $O_a(1)$ primes in this interval. On any family of $\exp((a+o(1))nH)$ distinct compatible primes, a proportion tending to one has maximal disjoint switch dimension at most $(1/a+o(1))D$, by the support available on the $n$ sites and a diagonal choice of $\epsilon\downarrow0$. This last assertion is conditional on the size of the compatible family. The upper and lower estimates identify the order of disjoint packing there. A field-independent positive exponent for the original binary sums remains open.
