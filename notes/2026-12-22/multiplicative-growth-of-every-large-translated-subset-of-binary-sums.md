# Multiplicative growth of every large translated subset of binary sums

## Almost quadratic growth for all subsets

Let $p$ be an $n$-bit prime and let $`x\in\mathbb F_p^\times`$ have order at least $n$. Write

~~~math
 \begin{aligned}
 Y&=\sum_{i=0}^{n-1}\{0,x^i\},\qquad S=\ln|Y|,\qquad
 Q=2S-\ln|Y+x^nY|,
 \\ s&=S/n,\qquad L=\ln(1/s),\qquad
 E=Q/L+S\left(s^{1/3}+1/\sqrt{\ln n}\right).
 \end{aligned}
~~~

Assume $s$ sufficiently small and $n$ sufficiently large. All implied constants are absolute. For $`A\subseteq\mathbb F_p^\times`$ let $`E_\times(A)`$ count the ordered quadruples from $A$ with $ab=cd$.

**Theorem.** For every translate and every subset $`A\subseteq (Y-u)\setminus\{0\}`$,

~~~math
                   \boxed{E_\times(A)\le |A|^2\exp(O(E)).}           \tag{1}
~~~

Consequently for any two such subsets $A,B$, even from different translates,

~~~math
             \boxed{\min(|AB|,|A/B|)\ge |A||B|\exp(-O(E)).}          \tag{2}
~~~

In particular for fixed $\delta,\epsilon>0$ the presence in any translate of a nonzero subset of size at least $`|Y|^\delta`$ with product set or quotient set of size at most $`|A|^{2-\epsilon}`$ forces $`S\gg_{\delta,\epsilon}n`$ at **every prime**. In fact $E\ll S/L$ since $Q\le S$ and $L\ll\ln\ln n$ as recalled below. The earlier [multiplicative cube argument](../2026-12-19/products-of-two-ordinary-binary-sums-at-every-prime.md#forcing-growth-in-every-large-subset) gave an exponent just above one depending on $\delta$ for subsets. Its estimate for the full set can have a smaller error when $Q$ is small.

The point of the proof is to use a common number field only for slopes having many representations. Short paths in a graph of these slopes give lifts for one part of a translate at a time. This avoids assuming that the original binary readings themselves have small height or that the original modular product equalities lift.

## Exceptional slopes in a multiplicative subgroup

Use

~~~math
       U(a)=\max_{b\in\mathbb F_p}|Y\cap(b+aY)|,\qquad
       \mathcal D=\{a\in\mathbb F_p^\times:\ln U(a)>C_0 Q/L\}
~~~

with $`C_0`$ a sufficiently large absolute constant. For any $`G\le\mathbb F_p^\times`$ and $v\ne0$ we also obtain

~~~math
 \boxed{\displaystyle
   \ln\max(1,|\mathcal D\cap vG|)
      \ll s\ln|G|+S\left(s^{1/3}+\frac{L}{\ln n}\right).}           \tag{3}
~~~

For example, if $`|G|\le |Y|^b`$ for fixed $b$ and one coset contains at least $`|Y|^\delta`$ such slopes for fixed $\delta>0$, then $`S\gg_{b,\delta}n`$. Compare the [iterated bound in any subgroup](../2026-12-21/an-iterated-bound-for-small-increases-in-any-multiplicative-subgroup.md). In the range $`\ln |G|\asymp S`$, (3) saves a factor tending to zero in the logarithm. For very small groups the error in (3) can exceed $`\ln|G|`$.

## The field and the degree

Use the [single-intersection theorem (1)–(2)](../2026-12-19/the-height-of-a-dilate-from-the-loss-in-one-affine-intersection.md#the-height-bound). It gives a nontorsion unit $\beta$ reducing to $x$ with $K=\mathbb Q(\beta)$, $d=[K:\mathbb Q]\ll Q/L$ and $\ln M(\beta)\le s$. Every $a\in\mathcal D$ has a lift $`z_a\in K^\times`$ at one common prime over $p$, with

~~~math
                           H_K(z_a)\le 2S ,
~~~

where $`H_K(z)=d h(z)`$ for absolute logarithmic height $h$. In particular these lifts are units locally at that prime. By the [degree bound (3)](../2026-12-21/the-second-term-in-the-fourth-root-bound.md), $s\gg 1/\ln^3 n$, giving $L\ll\ln\ln n$.

We need a second estimate for the degree of this same field,

~~~math
                            d\ll S s^{1/3}/L .                       \tag{4}
~~~

Indeed the [construction (7)–(8)](../2026-12-19/the-height-of-a-dilate-from-the-loss-in-one-affine-intersection.md#choosing-a-small-native-model) and its [common factor step](../2026-12-19/the-height-of-a-dilate-from-the-loss-in-one-affine-intersection.md#one-factor-for-all-the-graphs) take $\beta$ from the roots of a single monic $F$ with $`|F(0)|=1`$ and $\deg F\ll S/L$. The log volume of the first $n$ coefficient shifts of $F$ is $`n\ln M(F)+E_F(n)\ll S`$ in that notation. The [fourth root determinant bound (2)](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md) gives

~~~math
                 S\gg d(n/d)^{1/4}(\ln(n/d))^{3/4}.
~~~

Here $n/d$ is sufficiently large and $\ln(n/d)\gg L$. Rearranging proves (4).

## Factoring elements of bounded height

Use the maximal order of $K$. Suppose $Z$ is a finite set in $K^\times$ with $`H_K(z)\le W`$ on $Z$. Write

~~~math
               P(W)=d\ln(2+W/d)+W/\ln n+n^{3/4}\ln n.
~~~

The degree and the unit generating $K$ are as above. We will partition $Z$ into at most $`\exp(O(P(W)+\ln\ln(3+|Z|)))`$ classes. In each class every fixed product of $k\ge2$ elements has at most

~~~math
        \boxed{\displaystyle
          \exp\left(O\left(k\left(P(W)
                                +\frac{W\ln k}{\ln n}\right)\right)\right)}
                                                                        \tag{5}
~~~

ordered factorizations using that class. The estimates below are used for $W\le n$.

Separate a list of small prime ideals. If $d\ge\sqrt n$, take all prime ideals of norm at most $\sqrt d$. There are $O(d)$ by the [Vandermonde bound (2)](../2026-12-16/products-after-arbitrary-translations-of-ordinary-binary-sums.md#small-prime-ideals-in-the-field-generated-by-a-unit), since $\ln M(\beta)\le1$. If $`d<\sqrt n`$, take all those of norm at most $n^{1/4}$, at most $d n^{1/4}\le n^{3/4}$ by counting the rational primes below them. In both cases there are $b\ll d+n^{3/4}$ small prime ideals, and every other prime ideal has log norm at least $(\ln n)/4$.

The sum of $`|v_{\mathfrak p}(z)|\ln N\mathfrak p`$ over all prime ideals is at most $2W$, by the two heights of $z$ and $1/z$. Thus the number of nonzero valuations is at most $b+8W/\ln n$. Assign independent random signs to all prime ideals used by $Z$, finitely many in total. Each element has probability at least $2^{-b-8W/\ln n}$ of having all its nonzero valuations match the assigned signs. Repeating independently $`O(2^{b+8W/\ln n}\ln(3+|Z|))`$ times covers the set with positive probability, by a union bound. Assign each element to the first successful choice. Within each class there is no cancellation of finite valuations in any product.

Fix a product of $k$ elements of one class. Outside the small list at most $8kW/\ln n$ prime factors occur with multiplicity, counting negative valuations in absolute value. Each occurrence can be assigned to a factor in at most $k$ ways. On the small list one must specify $kb$ nonnegative exponents of total at most $2kW/\ln 2$. There are at most

~~~math
             \binom{kb+\lfloor 2kW/\ln 2\rfloor}{kb}
            \le \exp\big(O(kb\ln(2+W/b))\big)
~~~

possibilities, using one if $b=0$. This costs $\exp(O(kP(W)))$ since $W\le n$ and $b\ll d+n^{3/4}$.

For fixed finite valuations, divide an element by one choice with these valuations and height at most $W$. The quotient is a unit of relative height at most $2W$. There are at most $\exp(O(d\ln(2+W/d)))$ such units. Indeed, number the $d$ embeddings with complex conjugate embeddings counted separately. The sum of the absolute log moduli is at most $4W$. Hence the vector of signed floors $`\lfloor\ln|\sigma z|\rfloor`$ of the log moduli of a unit has at most

~~~math
                  2^d\binom{\lfloor4W\rfloor+2d}{d}
~~~

possible values. In one box, divide the embedding coordinates by the exponentials of the upper endpoints. The product of the divisors is at most $e^d$ since the unrounded logs sum to zero. The scaled points lie in the unit ball of the maximum norm, in the real space of dimension $d$ with conjugate coordinates paired. Their mutual distances are at least $e^{-1}$ by the nonzero integral norm of a difference. Packing disjoint balls gives at most $(1+2e)^d$ points in this box. Applying this argument independently to the $k$ factors finishes (5).

### Reduction of products and proof of (3)

If all elements of $Z$ reduce to nonzero residues at the common prime and

~~~math
                           2k W+d\ln2<\ln p,                         \tag{6}
~~~

then distinct products of $k$ elements have distinct reductions. The difference of two distinct products would otherwise have a numerator ideal of norm at least $p$, whereas its relative height is at most the left side of (6).

For (3) take the lifts of $\mathcal D\cap vG$, assuming this set nonempty, and use $W=2S$, $k=\lfloor c/s\rfloor$ with an absolute $c>0$ small enough for (6). We may take $k\ge2$. Choose a largest class in the partition. All its products reduce into $v^kG$. By (5) and (6),

~~~math
 \ln |Z|\le\frac{\ln|G|}{k}
    +O\left(P(2S)+\frac{S\ln k}{\ln n}+\ln n\right).
~~~

The $\ln n$ allows for the factor from covering $`|Z|\le p`$. Equation (4) gives $d\ln(2+2S/d)\ll S s^{1/3}$, using monotonicity in $d$. Since $S\gg n/\ln^3 n$, we have $n^{3/4}\ln n\ll S/\ln n$. This proves (3).

### Energy of a set with lifts

If $Z$ reduces injectively and (6) holds for $k=2$, then for its image $Z'$,

~~~math
        E_\times(Z')\le |Z'|^2\exp(O(P(W)+\ln n)).                    \tag{7}
~~~

For one class the maximum number of representations of a product times the total number of ordered pairs bounds the energy, so (5) gives this estimate for the class. To combine the classes, write $`r_C(z)`$ for the number of pairs of elements of $C$ of ratio $z$. The number of representations of a product with one factor in $C$ and one in $D$, squared and summed over products, is $`\sum_z r_C(z)r_D(z)`$. This is at most $`\sqrt{E_\times(C)E_\times(D)}`$ by Cauchy–Schwarz. By the triangle inequality for the $\ell^2$ norm of the product counts, the square root of the total energy is at most

~~~math
                   \left(\sum_C E_\times(C)^{1/4}\right)^2 .
~~~

Using $`\sum_C\sqrt{|C|}\le\sqrt{|Z'|\#\{C\}}`$ proves (7).

## Covering the pairs of a popular ratio

Take a nonempty $`A\subseteq(Y-u)\setminus\{0\}`$. Make a graph on $A$ by joining $a,b$ if $a/b\in\mathcal D$. The graph is undirected since $U(z)=U(1/z)$. For $z\notin\mathcal D$, $`r_A(z)\le U(z)\le\exp(C_0 Q/L)`$, as multiplying the translate by $z$ changes the translating constant. Hence

~~~math
               \sum_{z\notin\mathcal D} r_A(z)^2
                       \le |A|^2\exp(C_0 Q/L).                       \tag{8}
~~~

Put

~~~math
                  t=\left\lfloor\min(s^{-1/3},\sqrt{\ln n})\right\rfloor.
~~~

In the current induced graph choose any center and take successive balls of radii $0$ through $t$. Some radius $`0\le i<t`$ has a ball $C$ whose radius-$`(i+1)`$ enlargement $C^+$ satisfies

~~~math
                          |C^+|\le e^{S/t}|C|.
~~~

Otherwise the last ball has more than $e^S$ points. Record the two balls, remove just $C$ and repeat until the graph is empty. The smaller balls partition $A$, and

~~~math
                      \sum_C |C^+|\le e^{S/t}|A| .                  \tag{9}
~~~

Every edge is covered by at least one enlarged ball, namely the one from the step at which the first of its endpoints was removed. This includes a diagonal pair since each vertex is covered.

Divide the vertices in a given $C^+$ by its center. For each resulting ratio choose one path to it from the center of length at most $t$, and multiply the lifts of its successive oriented edge ratios. These elements of $K$ have relative heights at most $W=2tS$ and distinct nonzero reductions. Here $`4W+d\ln2<\ln p`$ for small $s$ since $ts\le s^{2/3}$ and $d\ll S/L$. Multiplying a set by one scalar does not change its energy. By (4) and (7),

~~~math
 \begin{aligned}
 E_\times(C^+) &\le |C^+|^2
          \exp\left(O\left(Ss^{1/3}+S/\sqrt{\ln n}\right)\right).
 \end{aligned}                                                       \tag{10}
~~~

Indeed $d\ln(2+2tS/d)\ll Ss^{1/3}$ as $t\le s^{-1/3}$, and $tS/\ln n\le S/\sqrt{\ln n}$.

For $z\in\mathcal D$ all the ordered pairs counted by $`r_A(z)`$ are covered, so $`r_A(z)\le\sum_C r_{C^+}(z)`$. By the triangle inequality applied to these ratio counts, (9) and (10) give

~~~math
 \left(\sum_{z\in\mathcal D}r_A(z)^2\right)^{1/2}
       \le \sum_C E_\times(C^+)^{1/2}
       \le |A|\exp\left(O\left(Ss^{1/3}+S/\sqrt{\ln n}\right)\right).
~~~

This uses $1/t\ll s^{1/3}+1/\sqrt{\ln n}$. Together with (8) this proves (1). For two different subsets, the product and quotient representation counts each have squared $\ell^2$ norm $`\sum_z r_A(z)r_B(z)`$. Use Cauchy–Schwarz here and then on the nonsquared counts to obtain (2).

The result rules out loss of a fixed proportion of the logarithm in products of large subsets at small $s$, even if the subsets and the translations are chosen after seeing the full binary set. Proving that such a loss must occur, or otherwise obtaining a uniform positive lower bound for $s$, remains open.
