# One symmetric set at every short power shift of ordinary subset sums

Write $`S_n(x)=\{\sum_{i=0}^{n-1}a_i x^i:a_i\in\{0,1\}\}`$. At a prime $`p`$ put $`n=\lceil\log_2p\rceil`$, $`A=S_n(x)\subset\mathbb F_p`$ and $`Y=|A|`$. Fix integers $`h\ge3`$, $`k\ge2`$, a real $`0<\theta<1`$, and $`0<\eta<1-\theta`$. Put $`J=\lfloor\theta n\rfloor`$.

**Reduction.** A uniform positive log Mahler measure gap for nontorsion algebraic units is equivalent to the following assertion. There exist $`s>0`$ and a set of primes of relative natural density one such that at every sufficiently large prime of the set with $`p\equiv1\bmod h`$, every multiplier $`x`$ of order $`\sqrt p<\mathop{\mathrm{ord}}_p(x)\le(p-1)/2`$ meeting the conditions below satisfies $`Y>p^s`$.

* There is a set $`B\subset\mathbb F_p`$ containing zero, with $`B=-B`$, $`\mu_h B=B`$ and $`|B|\ge Y^{1-\theta-\eta}`$. Here $`\mu_h`$ is the group of $`h`$th roots of unity in the prime field.
* For every ordered tuple $`(j_1,\ldots,j_k)\in\{0,\ldots,J\}^k`$, including repetitions, there is a $`c\in\mathbb F_p`$ such that

~~~math
                  c+x^{j_1}B+\cdots+x^{j_k}B\subseteq A.
~~~

The same $`B`$ must work for every tuple. The translating element may depend on the tuple. For example, take $`h=3`$, $`k=2`$, $`\theta=1/10`$ and $`\eta=1/100`$. This asks for growth only at marks with a symmetric set of size at least $`Y^{0.89}`$, invariant under cubic rotations, for which every $`x^iB+x^jB`$ with $`0\le i,j\le\lfloor n/10\rfloor`$ fits inside a translate of $`A`$. The uniform positive growth assertion on this subclass remains open.

## One fiber for every shift

Suppose that the measure gap is zero, and fix any $`s>0`$. Set $`w=2h`$ and $`Q=(2k-1)w+1`$, so $`\gcd(Q,h)=1`$. Choose a nontorsion unit $`\beta`$ of arbitrarily small positive $`H=\ln M(\beta)`$ with $`E=\mathbb Q(\beta^Q)=\mathbb Q(\beta)`$ containing a primitive $`h`$th root $`\zeta`$. To obtain it, start with a sufficiently small unit $`\alpha`$ and descend by relative norms until $`K=\mathbb Q(\alpha^{Qh})=\mathbb Q(\alpha)`$. This preserves nontorsion and never increases log measure. Then $`\beta=\zeta\alpha`$ works because $`\beta^{Qh}=\alpha^{Qh}`$ generates $`K`$ and $`\zeta^Q`$ generates $`\mathbb Q(\zeta)`$. Also $`H\le\varphi(h)\ln M(\alpha)`$. [Field and height verification](forcing-full-cyclotomic-grids-in-ordinary-prime-field-subset-sums.md#putting-the-prescribed-configuration-in-the-field)

Put $`m=n-J`$. In the $`Q`$ residue classes of exponent positions modulo $`Q`$, form $`2k-1`$ disjoint consecutive packets of $`w`$ classes and leave one spare class. Assign the $`w`$ directions $`+\zeta^a,-\zeta^a`$ for $`0\le a<h`$ to each packet and direction $`1`$ to the spare class. Choose direction $`1`$ in class zero. For class $`i`$ let $`A_i`$ be the set of native binary sums on its positions below $`m`$, and denote its direction by $`f_i`$.

There are $`b_i\in A_i`$ and a common $`T\subset E`$ containing zero such that $`b_i+f_iT\subseteq A_i`$ for every $`i`$, with

~~~math
 \ln|T|\ge m\big[I(QH)-(Q-1)H\big]-O_{\beta,Q}(\ln(2n)),
 \qquad I(v)=u\,\mathop{\mathrm{arctanh}}(u)-v,\quad u=\sqrt{1-e^{-2v}}.
~~~

Indeed the native word bound gives $`\prod_i|A_i|\ge e^{mI(QH)}`$. Each of the $`Q-1`$ coordinates $`a_i/f_i-a_0`$ of the joint difference map, for $`a_i\in A_i`$, has at most $`\exp(mH+O_{\beta,Q}(\ln(2n)))`$ values by the conjugate box count. In a largest fiber all coordinates move simultaneously by $`f_it`$ for a common scale $`t`$. Because $`I(v)=v+O(v^2)`$ at zero, the coefficient of $`mH`$ in this lower bound tends to one as $`H\downarrow0`$ for fixed $`Q`$. [Common fiber and native word estimate](forcing-full-cyclotomic-grids-in-ordinary-prime-field-subset-sums.md#a-common-center-from-disjoint-residue-classes-of-exponents)

Reduce at a degree-one prime of $`E`$ over $`p`$, writing $`x`$ for the image of $`\beta`$. For $`H<\ln2`$ and large $`p`$, reduction is injective on the entire native support at width $`n`$. A nonzero difference of two native words has nonzero integer norm of absolute value at most $`n^{[E:\mathbb Q]}e^{nH}<p`$. The same estimate gives injectivity on $`T`$, since its elements are displacements from one fixed point in $`A_0`$. Write $`\bar T,\bar\zeta`$ for their reductions. Define

~~~math
                     B=\sum_{a=0}^{h-1}\bar\zeta^a(\bar T-\bar T).
~~~

This $`B`$ is symmetric, contains zero, is invariant under $`\mu_h`$, and contains $`\bar T`$. Each packet supports a translate of the entire $`B`$ by independent choices from its $`w`$ classes. The conjugate box count gives $`\ln Y\le nH+O_\beta(\ln(2n))`$. Choose $`H`$ sufficiently small that $`H<s\ln2`$ and $`(1-\theta)[I(QH)/H-(Q-1)]>1-\theta-\eta`$. Then $`Y\le p^s`$ and $`|B|\ge Y^{1-\theta-\eta}`$ for all sufficiently large $`p`$ under consideration.

For a fixed tuple of shifts choose one packet for each shift in turn. After the current shift, its $`2k-1`$ candidate packets are disjoint cyclic intervals of length $`w`$ in $`\mathbb Z/Q\mathbb Z`$, separated by a total of one vacant residue. Each previously placed interval of length $`w`$ can meet at most two candidates. Meeting three would require traversing the entire middle interval and one point on each side. Thus at the last choice at most $`2(k-1)`$ candidates are excluded. The same original packet can be used at different shifts if its final residue classes are disjoint. Every selected position is below $`m+J=n`$. The shifted packet words therefore sum to an ordinary word, which proves the required containment for this tuple. The construction of $`B`$ preceded the choice of shifts.

One may require the reductions to be squares and their orders to exceed $`\sqrt p`$ on a positive proportion of primes in every sufficiently large dyadic interval. In $`E'=E(\sqrt\beta)`$ the degree-one prime-ideal weight over $`X<p\le2X`$ is $`X+o_{E'}(X)`$. The share with order at most $`\sqrt p`$ has weight at most $`[E':E]H X+O_{E'}(\sqrt X)`$, by summing the log norms of $`\beta^j-1`$ up to $`\sqrt{2X}`$. Choose $`2H<1`$. The remaining square reductions have order dividing $`(p-1)/2`$ and every large retained prime is $`1\bmod h`$. The field and its positive prime proportion may depend on $`s`$. This contradicts any density-one growth bound for these transformed marks. Conversely a positive gap gives the growth bound even for all sufficiently large primes and eligible multipliers by the full-width inverse theorem. [Prime weights and order restriction](forcing-full-cyclotomic-grids-in-ordinary-prime-field-subset-sums.md#keeping-the-scales-distinct-at-the-original-prime) · [Full-width inverse](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md#transfer-at-the-full-binary-width)

## An upper bound from two shifts

Let $`\beta`$ be any fixed nontorsion unit, $`d=[\mathbb Q(\beta):\mathbb Q]`$ and $`H=\ln M(\beta)`$. At a degree-one prime let $`0\le j\le n`$. Suppose $`c+B\subseteq A`$ and $`c'+x^jB\subseteq A`$. Whenever $`(2n)^d e^{(n+j)H}<p`$, one has

~~~math
                        |B|\ll_\beta n^d e^{(n-j)H}.                    \tag{1}
~~~

For nonempty $`B`$ fix $`b_0\in B`$. For each $`b\in B`$ choose differences $`W,W'`$ of native width-$`n`$ endpoints lifting $`b-b_0`$ and $`x^j(b-b_0)`$ from the two containments. The algebraic integer $`W'-\beta^jW`$ reduces to zero. Its absolute norm is at most $`(2n)^d e^{(n+j)H}`$ by bounding the signed words in every embedding. Hence it vanishes. In each expanding embedding $`\sigma`$, the equality bounds $`|\sigma W|\le n|\sigma\beta|^{n-1-j}`$. At the other embeddings $`|\sigma W|\le n`$ directly. Counting lattice points in this box gives (1), since distinct $`b`$ give distinct $`W`$.

For $`j=J`$ and $`(1+\theta)H<\ln 2`$, the norm hypothesis holds eventually. The two containments follow from the tuples with all shifts zero and all shifts $`J`$, since $`0\in B`$. Injectivity on native words and the native word lower bound give $`\ln Y\ge nI(H)`$. Thus for fixed $`\beta`$

~~~math
         \limsup_{p\to\infty}\frac{\ln|B|}{\ln Y}
                     \le (1-\theta)\frac{H}{I(H)}.                       \tag{2}
~~~

Here the limit runs over its degree-one reductions. The right side tends to $`1-\theta`$ as $`H\downarrow0`$. Together with the packet construction this pins down the limiting exponent along arbitrarily small fixed sources. The loss at fixed $`H`$ in (2) is explicit.

## An exact exponent at a fixed Salem number

Drop the rotation hypothesis on $`B`$ and retain its symmetry, zero, and all the translated $`k`$-fold sums. Take any fixed Salem number $`\lambda`$ with $`\lambda^{2k}\le2`$ and let $`x`$ be its reduction at any sufficiently large degree-one prime. For every integer $`0\le J\le n`$, let $`b_k(p,x,J)`$ be the largest cardinality of a set $`B`$ satisfying these conditions for shifts in $`\{0,\ldots,J\}`$. Uniformly in $`J`$,

~~~math
              \ln b_k(p,x,J)=(n-J)\ln\lambda+O_{\lambda,k}(\ln(2n)).
~~~

The upper bound is (1), since $`H=\ln\lambda\le (\ln2)/(2k)`$ ensures its norm condition even at $`j=n`$. For the lower bound put $`R=2k`$ and $`m=n-J`$. Use the $`R`$ residue classes of positions below $`m`$ as above, with every direction equal to $`1`$. In each class $`i`$ the support has size $`\gg_{\lambda,k}\lambda^m`$. In fact at base $`t=\lambda^R\le2`$ the ordered binary sums of width $`\ell`$ have successive gaps at most one and range from zero to $`(t^\ell-1)/(t-1)`$. Induction adds a translate by $`t^\ell`$ whose left endpoint is at most one beyond the previous right endpoint, since $`t\le2`$. Thus the cardinality is $`\gg_t t^\ell`$, and $`R\ell=m+O(R)`$ in each class.

Each difference between two class supports has at most $`O_{\lambda,k}((1+m)^d\lambda^m)`$ elements, where $`d=\deg\lambda`$, by the conjugate box count. The only expanding conjugate is $`\lambda`$. The same joint difference map now has a fiber giving a common set of scales $`T`$, containing zero, with

~~~math
                  |T|\gg_{\lambda,k}
                     \lambda^m(1+m)^{-d(R-1)}.
~~~

In every class $`i`$, the native support contains a translate of $`T`$. Complementing all bits on that class reflects its support about half its all-ones word, so it also contains a translate of $`-T`$. The reduction $`\bar T`$ retains the full cardinality as above. Set $`B=\bar T-\bar T`$. For any tuple, allocate two distinct **final** residue classes to each shift, exhausting the $`2k`$ classes. For a shift $`j`$ and an assigned final class $`r`$, use original class $`r-j\bmod R`$. One of its two classes supplies $`\bar T`$ and the other $`-\bar T`$, each up to translation. All shifted positions are distinct across the allocated classes and remain below $`n`$. This gives the required shifted sum, and $`|B|\ge|T|`$ proves the lower bound. At $`m=0`$ the singleton $`B=\{0\}`$ suffices.

For $`k=2`$ this applies to the degree-ten Salem number $`\lambda=1.176280818\ldots`$, since $`\lambda^4<2`$. Because $`\ln Y=n\ln\lambda+O_\lambda(\ln(2n))`$ by the real gap argument, injectivity and the conjugate box bound, $`J=\lfloor\theta n\rfloor`$ gives the exponent $`1-\theta`$ already at this single fixed source in the version without rotations. [Degree-ten polynomial and the real gap argument](../2026-12-14/the-sharp-logarithmic-weight-for-ordinary-subset-sums-in-a-prime-cycle.md)
