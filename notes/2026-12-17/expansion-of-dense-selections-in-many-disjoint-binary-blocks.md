# Expansion of dense selections in many disjoint binary blocks

At a prime $`p`$ set $`n=\lceil\log_2p\rceil`$ and take $`x\in\mathbb F_p^\times`$ of order at least $`n`$. Let $`S_m(x)`$ consist of the distinct sums of subsets of $`1,x,\ldots,x^{m-1}`$, put $`Y_m=|S_m(x)|`$ and write $`g=(\ln Y_n)/n`$. In each of $`k`$ disjoint blocks of width $`m`$ starting at $`s_i`$ among the first $`n`$ positions, retain any set $`E_i\subseteq S_m(x)`$ of size at least $`\delta Y_m`$. The sumset counted below is

~~~math
                    Z=\sum_{i=1}^k x^{s_i}E_i\ \subseteq S_n(x).
~~~

Fix $`0<\delta\le1`$. At a prime with $`g\le(\ln2)/2`$ admitting the exact degree-$`d`$ lift specified below, let $`b=\lfloor(k+1)/2\rfloor`$. For $`k\ge2`$ and $`0<\gamma<1`$, all but at most $`ng/(\gamma\ln2)`$ integer widths in $`I_k=[\lceil n/(2k)\rceil,\lfloor n/k\rfloor]`$ satisfy

~~~math
             |Z|\ \ge\ \delta Y_m\, b^{((1-\gamma)d+\log_2\delta)_+},
             \qquad t_+=\max(0,t).                                      \tag{1}
~~~

The bound holds simultaneously for every placement and every choice of the $`E_i`$ at each retained width. For $`k=\lfloor1/(g\ln(1/g))\rfloor`$ along a sequence with $`g\to0`$, a fraction $`1-o(1)`$ of the widths have $`|Z|\ge\delta Y_m\exp((1-o(1))d\ln(1/g))`$. The earlier entropy estimate for these same independent selections gives coefficient $`1/2`$ on $`d\ln(1/g)`$. The coefficient one here applies to the cardinality of their support. [Entropy estimate (2)](the-entropy-of-many-independently-selected-blocks-inside-the-original-cyclic-word.md)

There is also an all-prime form. Let $`\mu(t)`$ be the least degree of a nontorsion algebraic unit of logarithmic Mahler measure at most $`t`$, with value $`+\infty`$ for an empty set. Put

~~~math
                B(g)=\min\{\mu(2g),\exp(g^{-2/5})\}.                      \tag{2}
~~~

Along **every** sequence of eligible pairs with $`p\to\infty`$ and $`g\to0`$, choose integers $`k\to\infty`$ with $`kg\to0`$, and any $`0<\gamma<1`$, allowed to vary along the sequence. Eventually (1) holds with $`B(g)`$ in place of $`d`$, with the same bound on the number of exceptional widths. In particular the explicit choice of $`k`$ above and $`\gamma=\sqrt{kg}`$ gives, on a fraction $`1-o(1)`$ of the widths,

~~~math
             |Z|\ \ge\ \delta Y_m\exp\big((1-o(1))B(g)\ln(1/g)\big).
                                                                         \tag{3}
~~~

## A cube section in a prescribed set

Work first in $`O=\mathbb Z[\alpha]`$ for an algebraic unit of degree $`d`$, with integral basis $`1,\ldots,\alpha^{d-1}`$ of this order. Write $`S_m=S_m(\alpha)`$ and $`a_m=\ln|S_m|`$. The next $`d`$ binary digits give the cube $`C=\alpha^m S_d`$ on another integral basis since multiplication by $`\alpha`$ is unimodular. For each nonempty $`F\subseteq S_m`$, some translate of $`C`$ meets $`F`$ in at least

~~~math
                         2^d |F|\exp(-a_{m+d})                          \tag{4}
~~~

points. Indeed, the $`2^d|F|`$ pairs $`(f,c)\in F\times C`$ have differences in $`F-C`$. Complementation of the cube makes this a translate of $`F+C\subseteq S_{m+d}`$. A difference attained this often yields (4). The section consists entirely of retained endpoints from $`F`$. Multiplying it by $`\alpha^{s_i}`$ gives a section of another unimodular cube.

For nonempty finite $`A,B\subseteq\mathbb Z^d`$ and $`V\subseteq\{0,1\}^d`$ with $`|V|>1`$, write $`r=\log_2|V|`$. For every $`0<\rho\le r`$,

~~~math
            |A+B+V|^{1/\rho}\ \ge\ |A|^{1/\rho}+|B|^{1/\rho}.          \tag{5}
~~~

To see this, Becker, Ivanisvili, Krachun and Madrid give a lower bound on $`\ln|A+B+V|`$ of $`t\ln|A|+(1-t)\ln|B|+r[-t\ln t-(1-t)\ln(1-t)]`$ for all $`0<t<1`$. Replace $`r`$ by $`\rho`$ and choose $`t=|A|^{1/\rho}/(|A|^{1/\rho}+|B|^{1/\rho})`$. The right hand side becomes $`\rho\ln(|A|^{1/\rho}+|B|^{1/\rho})`$. Translation and an integral change of basis allow (5) for the sections in (4). [Discrete Brunn–Minkowski inequality for subsets of the cube](https://arxiv.org/abs/2404.04486)

Choose any $`b`$ input sets as leaves of a binary tree in which each internal vertex has two children. Assign a different remaining input to each of its $`b-1`$ internal vertices. There are enough inputs since $`2b-1\le k`$. At each internal vertex add its assigned cube section to the sum of its two child sets. If every assigned section has at least $`2^\rho`$ points for a common $`\rho>0`$, (5) yields the following bound, also for unequal leaf sizes:

~~~math
           \left|\sum_i \alpha^{s_i}E_i\right|
                 \ge\left(\sum_{i\ {\rm a\ leaf}}|E_i|^{1/\rho}\right)^\rho
                 \ge \delta\exp(a_m)b^\rho .                            \tag{6}
~~~

Each recursive sum lies in the sum of the inputs used below that vertex. Any unused input contributes a fixed translate. For $`k\ge3`$, (4) permits $`\rho=d+\log_2\delta-(a_{m+d}-a_m)/\ln2`$ whenever this is positive. For a nonpositive exponent or $`k=2`$, retaining one input gives the factor one. This proves the native estimate without rounding $`\log_2 b`$ down.

## The exceptional widths and primes

Suppose the prime has a nontorsion unit $`\alpha`$ of degree $`d\le n`$ reducing to $`x`$ such that two binary words of length $`n`$ agree at $`x`$ exactly when they agree at $`\alpha`$. Padding with zeros gives this property for every shorter length. Then $`a_n=ng`$ and $`d\ln2\le ng`$ because the first $`d`$ powers form a basis. Take $`g\le(\ln2)/2`$, so that $`m+d\le n`$ throughout $`I_k`$. Each nonnegative increment of $`a_j`$ occurs in at most $`d`$ of the differences $`a_{m+d}-a_m`$. Their sum over $`I_k`$ is at most $`dng`$. Hence at most $`ng/(\gamma\ln2)`$ widths have $`a_{m+d}-a_m>\gamma d\ln2`$. At the others apply (6). The original disjoint positions ensure that the entire native selected sum lies in $`S_n(\alpha)`$. Exact reduction preserves its cardinality. The auxiliary next $`d`$ digits used to find (4) consume no positions in the selected sum.

For every $`0<\xi<1`$ there exists $`s(\xi)>0`$ such that, apart from $`O_\xi(X^\xi)`$ primes up to $`X`$, every sufficiently large prime and every eligible multiplier with $`g\le s(\xi)`$ admit this exact lift. Its log measure satisfies $`\ln M(\alpha)\le g+O(e^{-c/g})`$ for an absolute $`c>0`$. Thus $`d\to\infty`$ if $`g\to0`$, by finiteness of bounded-degree units of bounded measure. Also $`ng\ge\ln(n+1)`$ since zero and the first $`n`$ powers are distinct. When $`kg\to0`$, this gives $`n/k\to\infty`$ and $`|I_k|\sim n/(2k)`$. For $`\gamma=\sqrt{kg}`$ the exceptional fraction is $`O(\sqrt{kg})`$. These estimates yield the stated density-one consequence. [Exact lift and exceptional-prime count](expansion-of-two-dense-blocks-of-binary-sums-at-almost-every-slow-prime.md#one-exceptional-set-for-all-choices-at-the-prime)

## An all-prime bound from a small selected sum

Take the sequences in the all-prime assertion. If every configuration at every width in $`I_k`$ already satisfies (1) with $`B(g)`$, the assertion holds at that prime with zero exceptional widths. On the subsequence where some configuration fails, fix one such configuration per prime. Put $`E=E_1`$, $`F=x^{s_2-s_1}E_2`$, $`Q=|E+E|/|E|`$ and $`\eta=\ln|E|/\ln Y_n`$. Uniformly in $`I_k`$, we have $`Y_m\ge m+1\to\infty`$, so fixed $`\delta>0`$ gives $`|E|\ge2`$ eventually. Concatenating at most $`2k+1`$ blocks gives $`Y_n\le Y_m^{2k+1}`$. Thus $`\eta\ge1/(4k+2)`$ eventually. Scaling and translating a two-set subsum gives $`|E+F|\le|Z|`$. Plünnecke's inequality with base set $`F`$ gives $`|E+E|\le |F+E|^2/|F|`$. These two observations and the failure of (1) give the following bound. [Plünnecke’s inequality, Petridis](https://arxiv.org/abs/1101.3507)

~~~math
                  Q\le\frac{|Z|^2}{|E|\,|F|}
                      \le b^{2B(g)} .                                  \tag{7}
~~~

The all-prime lifting result applies to any $`E\subseteq S_n(x)`$ of size at least two satisfying

~~~math
        g\ln(1/g)\left[1+\ln\big((1+\ln Q)/\eta\big)\right]^2\to0 .
                                                                         \tag{8}
~~~

By (2), (7), and $`k\le1/g`$ eventually, the bracket is $`O(g^{-2/5}+\ln(1/g))`$, so (8) holds. The result supplies a marked nontorsion unit of degree $`d\le n`$ with $`\ln M(\alpha)\le(1+o(1))g`$, and lifts every signed relation of width $`n`$ simultaneously. In particular the exact binary lift holds for this prime, $`\mu(2g)`$ is finite, and $`d\ge\mu(2g)\ge B(g)`$. The preceding window count and (6) now prove (1) with (2) for all configurations outside at most $`ng/(\gamma\ln2)`$ widths. This uses the fixed witness only to obtain one lift for the entire prime and multiplier. [Small-doubling lift, condition (2)](additive-doubling-of-large-subsets-at-every-prime-by-a-degree-preserving-stride.md#recovering-the-pair-sum-equalities-at-the-original-prime)

Finally $`B(g)\to\infty`$ by bounded-degree finiteness. In (3), $`\ln b\sim\ln(1/g)`$, and the fraction of discarded widths tends to zero as above. The estimates count the endpoints retained after independent restrictions on all the blocks. They leave open a positive lower bound on $`g`$ independent of the prime and multiplier.
