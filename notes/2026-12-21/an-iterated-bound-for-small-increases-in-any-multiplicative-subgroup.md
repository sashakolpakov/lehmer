# An iterated bound for small increases in any multiplicative subgroup

At an $n$-bit prime and a multiplier $x$ of order at least $n$, put

~~~math
    B=\sum_{i=0}^{n-1}\{0,x^i\},\qquad
    S=\ln|B|,\quad s=S/n,\quad L=\ln(1/s),\quad\eta=(\ln L)/L .
~~~

Assume $s$ sufficiently small and $n$ sufficiently large. For $`0<w\le(1-C\eta)S`$ with $C$ a sufficiently large absolute constant, let

~~~math
        A_w=\{a\in\mathbb F_p^\times:|B+aB|\le e^w|B|\}.
~~~

Take **any** nonempty $`A\subseteq A_w`$. Write $A^{(k)}$ for the set of products of $k$ members with repetition. There are absolute constants $`c_0,c_1>0`$ and a number $b\ll(\ln n)^6$ independent of the subset such that for

~~~math
       0\le J\le\left\lfloor\log_2(c_0 n/w)\right\rfloor,\qquad
                         U=\ln(2+w(\ln n)^3)
~~~

one has

~~~math
 \boxed{\displaystyle
     \ln|A^{(2^J)}|\ \ge
        \ (1+J/U)^{c_1}\ln(|A|/b).}                                    \tag{1}
~~~

In particular for any subgroup $G$ of order $g$ and any $u\ne0$,

~~~math
        |A_w\cap uG|\le b\,g^{(1+J/U)^{-c_1}} .                      \tag{2}
~~~

There is no requirement that $x$ belong to $G$. If $w=n^{o(1)}$ then the exponent of $g$ tends to zero for the largest allowed $J$. Even at the largest allowed threshold,

~~~math
      \frac{|A_w\cap uG|}{g}
          \ll (\ln n)^6\exp\left(-c\,\frac{L\ln g}{\ln n}\right)      \tag{3}
~~~

for an absolute $c>0$. For instance for $g\ge\exp((\ln n)^2)$ this is smaller than every fixed inverse power of $n$ as $s\to0$. The [quadratic bound for the powers of the original multiplier](where-small-sums-of-two-dilates-can-recur-in-a-full-period.md#a-quadratic-bound-from-products-of-the-selected-lifts) has no torsion factor and is useful at smaller orders.

For comparison, any $`a\in A_w`$ is a ratio of two nonzero differences from $B$, since $`|B+aB|<|B|^2`$. By the [additive comparison](where-small-sums-of-two-dilates-can-recur-in-a-full-period.md#a-large-part-of-a-dilate-inside-an-additive-sum) this bounds the count by $\exp((2+O(\eta))S)$, stronger at very large $g$. Estimate (3) gives information inside the range $g\le e^S$ where that count alone imposes no restriction.

## Growth under squaring the product set

Let $\Gamma$ be a torsion-free abelian group, written additively. For a finite nonempty $Z\subseteq\Gamma$ put $`K=|Z+Z|/|Z|`$. Suppose that the elements of $Z$ are distinct modulo $2^m\Gamma$ for a positive integer $m$. Then

~~~math
                          |Z+Z|\ge |Z|^{1+1/(3m)}.                   \tag{4}
~~~

Indeed denote by $`D_i`$ the dilation $`\{2^i z:z\in Z\}`$. The translates of $`-D_m`$ by the elements of $Z$ are disjoint and each has size $`|Z|`$. Repeated Ruzsa triangle inequalities through $`D_1,\ldots,D_{m-1}`$ give

~~~math
        |Z|^2=|Z-D_m|\le |Z|
                     \left(\frac{|Z-D_1|}{|Z|}\right)^m .
~~~

Here $`|Z-D_1|\le|Z-Z-Z|\le K^3|Z|`$. For completeness choose a nonempty $X\subseteq Z$ minimizing $`\kappa=|X+Z|/|X|\le K`$. For any finite set $T$,

~~~math
                    |T+X+Z|\le\kappa |T+X|.
~~~

Add translates $t+X$ one at a time. If the already covered part is $t+X'$ with $X'\subseteq X$, the increase after summing with $Z$ is at most $`|X+Z|-|X'+Z|\le\kappa(|X|-|X'|)`$, by minimality including the trivial empty case. Now take $T=Z$. The triangle inequality through $-X$ bounds $`|Z-Z-Z|`$ by $`|Z+X||X+Z+Z|/|X|`$, proving the claim and (4).

## Applying the estimate successively

Use the [common lifts for ordinary sums](where-small-sums-of-two-dilates-can-recur-in-a-full-period.md#separation-and-the-interval-starting-at-zero). They lie in one field $F$ of degree $d\le n$ with $d=o(n)$ as $s\to0$, and have $d h(z)\le 2w$ for absolute logarithmic height $h$. Let $\mu$ denote its roots of unity and $`b=|\mu|`$. The [relative height argument for the quadratic estimate](where-small-sums-of-two-dilates-can-recur-in-a-full-period.md#a-quadratic-bound-from-products-of-the-selected-lifts) gives $b\ll(\ln n)^6$. On $\Gamma=F^\times/\mu$ the function $\nu(z)=d h(z)$ is well defined, subadditive and homogeneous on integer multiples. Every nonidentity class satisfies

~~~math
                   \nu(z)\ge \lambda=c_2/(\ln n)^3
~~~

by the [degree bound (3)](the-second-term-in-the-fourth-root-bound.md) for units and the lower bound $\ln 2$ for nonunits, with $`c_2>0`$ small enough. The quotient is torsion-free.

Write $`Z_i`$ for the classes of products of $2^i$ lifts from $A$, using additive notation for $\Gamma$. Then $`Z_{i+1}=Z_i+Z_i`$ and $\nu(z)\le 2^{i+1}w$ on $`Z_i`$. Choose the least positive integer $`m_i`$ with $`2^{m_i}\lambda>2^{i+2}w`$. Two distinct classes in $`Z_i`$ cannot agree modulo $`2^{m_i}\Gamma`$ by the height of their difference. Since $`m_i\ll U+i`$, (4) yields

~~~math
          \ln |Z_J|\ge\ln|Z_0|\prod_{i=0}^{J-1}(1+1/(3m_i))
                    \ge\ln|Z_0|(1+J/U)^{c_1} .
~~~

The last inequality follows by summing logarithms and integrating $1/(U+t)$. There are at least $`|A|/b`$ initial classes.

Two different products as algebraic numbers cannot have the same reduction at the chosen prime. Both are integral there, and their nonzero difference would have height times $d$ at least $\ln p$ by the numerator ideal. Yet this height times $d$ is at most

~~~math
                   2^{J+2} w +d\ln 2\lt\ln p
~~~

for sufficiently small absolute $`c_0`$ and $s$. Thus $`|A^{(2^J)}|\ge |Z_J|`$, which gives (1). Products of elements of $uG$ belong to one coset, proving (2). Finally $U\ll\ln n$ and the largest permitted $J$ is at least a constant times $L$. Since $L\le\ln n$ for large $n$, (3) follows.

The same proof works for **any** set of residues with simultaneous nonzero lifts of height times $d$ at most $2w$ in the same field. In particular it applies to [ratios of individual short sums in (6)](where-small-sums-of-two-dilates-can-recur-in-a-full-period.md#returns-of-individual-powers) with $w=V>0$ and $`V\le c_0 n`$.

One positive criterion follows at the largest threshold. If a coset of a subgroup with $g\ge\exp((\ln n)^2)$ has at least $g/n^a$ multipliers with $`|B+yB|\le|B|^{3/2}`$ for a fixed $a>0$, then $`S\gg_a n`$. Indeed (3) implies $L\ll a+o(1)$ in the small-rate range. The criterion requires a lower bound for a count of such multipliers, which is still missing in general.
