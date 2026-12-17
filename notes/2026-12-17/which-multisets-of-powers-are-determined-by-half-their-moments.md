# Which multisets of powers are determined by half their moments

Fix a prime $`p`$, a multiplier $`t\in\mathbb F_p^\times`$, and a window of exponents of integer span $`L\ge1`$. For a multiset $`E`$ in that window consider the data

~~~math
                \sum_{e\in E} e,\qquad
                \sum_{e\in E}t^{je}\quad(1\le j\le h).
~~~

The first entry is an ordinary integer and the remaining entries are in $`\mathbb F_p`$. Fix the multiset size $`2\le r\le2h+1`$, assume $`\mathrm{ord}_p(t)>L`$, and suppose

~~~math
                             L\ln(4r^3)\lt\ln p.                        \tag{1}
~~~

If $`h\ge13`$, these data distinguish **all** multisets of size $`r`$. If the entries on each side are distinct, $`h\ge6`$ suffices. More generally, if two different multisets agree, some exponent occurs at least $`\theta^{2h}/(2r)`$ times on one side, where $`\theta`$ is the real root of $`T^3-T-1`$. These conclusions apply at every multiplier satisfying the order bound. In additive terminology, $`e\mapsto(e,t^e,t^{2e},\ldots,t^{he})`$ on this window forms a $`B_r`$ set for $`h\ge13`$. The shorter case $`r=3,h=1`$ at a slow multiplier is the equal-index-sum triple test. [Previous triple theorem](../2026-12-15/when-three-points-on-a-line-force-exponential-cyclic-subset-growth.md)

## Lifting successive readings

Translate both multisets by the same integer to make their exponents nonnegative; this preserves all equalities. Subtract their two counting polynomials and remove an initial monomial to obtain a nonzero integer polynomial $`W`$ of degree at most $`L`$. It vanishes modulo $`p`$ at $`t,t^2,\ldots,t^h`$. Put $`C=\|W\|_2`$. The total positive and the total negative multiplicity in $`W`$ are each at most $`r`$, so $`\|W\|_1\le2r`$ and $`C\le\sqrt2 r`$. If the entries in each multiset are distinct then $`C\le\sqrt{2r}`$. Condition (1) implies $`r<p`$.

Choose a primitive irreducible factor $`P`$ of $`W`$ over the integers that vanishes at $`t`$ modulo $`p`$. The content of $`W`$ is prime to $`p`$, so such a factor exists. Let $`\beta`$ be a root and $`H=\ln M(P)`$, using the absolute leading coefficient in Mahler measure. If $`\beta`$ is nontorsion, the minimal polynomials $`P_j`$ of $`\beta^j`$ are distinct for positive $`j`$, because their absolute logarithmic Weil heights are $`j`$ times the same strictly positive number. Also

~~~math
 \ln M(P_j)=\frac{j[\mathbb Q(\beta^j):\mathbb Q]}
                      {[\mathbb Q(\beta):\mathbb Q]}H\ge H,
~~~

since the field extension degree over $`\mathbb Q(\beta^j)`$ is at most $`j`$. Whenever the first $`k`$ readings lift to vanishing at $`\beta`$, all $`P_1,\ldots,P_k`$ divide the same $`W`$, hence $`kH\le\ln M(W)\le\ln C`$ by multiplicativity, Jensen and Parseval.

The first reading lifts by construction. Suppose those through $`j-1`$ lift, with $`2\le j\le h`$. The resultant of $`P`$ and $`W(T^j)`$ is divisible by $`p`$ since they have the marked common root. If nonzero its log absolute value is bounded above by

~~~math
       (\deg P)\ln(2r)+jL H
                   \le L\big(\ln(2r)+2\ln C\big)\lt\ln p .
~~~

For nontorsion $`\beta`$ this uses $`H\le\ln C/(j-1)`$. For torsion $`\beta`$, $`H=0`$ gives the same conclusion directly. The norm inequality follows by multiplying $`|W(\sigma\beta^j)|\le2r\max(1,|\sigma\beta|)^{jL}`$ over the roots of $`P`$ and including its leading coefficient to the actual degree of $`W(T^j)`$. This proves that all the readings lift without a factor $`h`$ in (1).

## Recovering both ends of the root polynomial

If $`P`$ is reciprocal, inversion of $`\beta`$ is a field automorphism and the negative readings from $`-1`$ down to $`-h`$ agree as well. The elementary symmetric functions of orders $`1,\ldots,h`$ of the two multisets of powers then agree by Newton's identities, up to their full size if $`r<h`$. Their products agree by the common exponent sum. Applying the same identities to the inverse powers recovers the elementary symmetric functions of orders $`r-1,\ldots,r-h`$, since each is the product times the complementary inverse elementary symmetric function. With $`r\le2h+1`$ these determine the entire monic root polynomial. Thus the multisets of powers coincide. Distinct exponents in the window give distinct native powers: this is immediate at nontorsion $`\beta`$, and a torsion root of order $`v`$ has $`t^v=1`$ and hence $`v>L`$.

A collision therefore forces a nontorsion nonreciprocal $`P`$. Its measure is at least $`\theta`$ by Smyth for units, and at least two for a nonunit since its leading or constant coefficient then has absolute value at least two. Thus

~~~math
                             \theta^h\le C .                            \tag{2}
~~~

The largest absolute coefficient of $`W`$ is at least $`C^2/\|W\|_1`$, giving the multiplicity conclusion. For $`h=13`$ one has $`\theta^{13}>27\sqrt2`$, and for $`h=6`$ one has $`\theta^6>\sqrt{26}`$. Both follow for instance from $`\theta>331/250`$. The left side grows faster at each subsequent step than the respective bounds $`\sqrt2(2h+1)`$ and $`\sqrt{4h+2}`$. This proves the two thresholds. [Smyth's nonreciprocal bound](https://arxiv.org/abs/math/0701397)

## A positive exponent at the original binary multiplier

Consider the first-collision progression with $`n=\lceil\log_2p\rceil`$, $`\mathrm{ord}_p(x)\ge n`$, a prime $`b\ge(\ell+1)^{10}`$ and $`b\ell\le\log_2n`$. Let $`t=x^b`$ have an injective $`\ell`$-site binary prefix and a collision at the next site. The first-collision lift supplies a nontorsion unit $`\beta`$ of degree $`d\le\ell`$, marked at $`t`$, with $`H\le\tfrac12\ln(\ell+1)`$. A full-degree prime radical of $`\beta`$ has degree at most $`\log_2n`$, has the same log measure, and is marked at $`x`$. [Lifting the entire compressed partition and the radical](positive-ordinary-growth-from-two-first-collision-relations.md#lifting-the-complete-compressed-partition)

Here (1) and the order restriction on the window may be replaced by

~~~math
    \ell\ln(2r)+L\max\big(\tfrac12\ln(\ell+1),\,2\ln(\sqrt2 r)\big)
                                  \lt\ln p .                            \tag{3}
~~~

The bound for the first resultant at $`j=1`$ now uses the original height upper bound. At all later readings use $`H\le\ln C/(j-1)`$ exactly as before. The reciprocal reconstruction applies to this nontorsion unit, giving $`\ln\theta\le H\le (\ln C)/h`$ if the two multisets differ. Therefore, writing $`Y_n(x)`$ for the original ordinary subset count and $`g=\ln Y_n(x)/n`$, a collision implies

~~~math
             g\ge I(\ln\theta)
                      \min\left(1,\frac{h\ln2}{\ln C}\right)-o(1).       \tag{4}
~~~

Here $`I(H)=((1+z)\ln(1+z)+(1-z)\ln(1-z))/2`$ at $`z=\sqrt{1-e^{-2H}}`$. The bounded-height norm transfer and the finite-word maximum-atom estimate give (4); the error is uniform since $`h\le12`$ at any collision and $`r\le25`$. In particular $`g>1/10`$ for all sufficiently large primes, since $`(\ln C)/h\le\ln(3\sqrt2)`$ and $`I(\ln\theta)>0.228`$. For $`h\ge4`$ one gets $`g\ge I(\ln\theta)-o(1)`$; for ordinary subsets this latter estimate already holds at $`h\ge2`$. [Finite-width transfer (1)](positive-ordinary-growth-from-two-first-collision-relations.md#lifting-the-complete-compressed-partition)

There is also a three-sum test without the integer exponent-sum label: a collision of distinct triples simultaneously at $`t`$ and $`t^2`$ at the widths allowed by (3) forces the positive bound (4) with $`h=2`$, $`C\le3\sqrt2`$. Indeed for a reciprocal source the first two positive readings recover common elementary coefficients $`e_1,e_2`$. The first negative reading is $`e_2/e_3`$, so the products $`e_3`$ agree if $`e_2\ne0`$. If $`e_2=0`$, the three inverse powers sum to zero, and inversion forces the original powers to sum to zero as well. Their monic cubic is then $`Z^3-e_3`$, so all three pairwise ratios are cube roots of unity. All three exponents must coincide by nontorsion, which would make their sum nonzero. Thus this case is impossible. This gives uniqueness of every triple from two scalar readings throughout slow compressed windows.

The rigidity for large $`h`$ applies even at multipliers with exponential ordinary support. It therefore cannot by itself supply the uniform gap. In (4) an actual collision in the low-stride range gives the positive conclusion.

## Two powers with integer coefficients of increasing size

Let $`a,b'\in\mathbb Z\setminus\{0\}`$ and $`K=2(|a|+|b'|)`$. On a common window of span $`L`$, take two different ordered pairs $`i<j`$, $`k<l`$. If

~~~math
       a t^i+b't^j=a t^k+b't^l,\qquad
       \ell\ln K+(L/2)\ln(\ell+1)\lt\ln p,
~~~

then $`g\ge I(\ln\theta)\min(1,\ln2/\ln K)-O((\ln n)^3/n)`$. The error is absolute. In particular any fixed coefficient bound gives a constant rate at every sufficiently large prime. This statement allows all measured coefficients simultaneously.

The relation lifts by the last norm inequality, giving $`a(\beta^i-\beta^k)=-b'(\beta^j-\beta^l)`$. If either difference is zero, both are zero and the pairs coincide. If $`P`$ is reciprocal, inversion multiplies these two differences by $`-\beta^{-i-k}`$ and $`-\beta^{-j-l}`$, respectively. Their equality with the same rational coefficients forces $`i+k=j+l`$, contrary to the strict ordering. Thus $`H\ge\ln\theta`$, while the relation gives $`H\le\ln K`$. The original norm transfer works through $`q=\min(n,\lfloor(\ln p-(\ln n)^3)/\ln K\rfloor)`$ for $`q\ge1`$. Since $`\ln K\ge\ln4`$ and $`\deg\xi\le\log_2 n`$, division by $`n`$ gives the stated uniform error, also when that lower bound is nonpositive. The same inversion argument at the original multiplier previously gave injectivity for coefficients in a fixed box. [Original ordered-pair estimate](../2026-12-15/when-three-points-on-a-line-force-exponential-cyclic-subset-growth.md)

There is a stronger margin when a fixed fraction $`\delta>0`$ of the compressed binary cube overlaps its first translate. With $`B_\delta=I^{-1}((1-\delta)\ln2)`$ the native height satisfies $`H\le B_\delta`$. Thus any weighted collision as above with

~~~math
                 L\le\frac{\ln p}{2B_\delta},\qquad K\lt p^{1/(2\ell)}
~~~

forces $`g\ge I(\ln\theta)\min(1,\ln2/B_\delta)-o_\delta(1)`$. This constant is uniform even over the growing coefficient range. For a slower mark with nonzero differences the scalar $`-(t^j-t^l)/(t^i-t^k)`$ therefore has no rational representative $`a/b'`$ of the indicated size. [Height cap from the actual overlap](positive-ordinary-growth-from-two-first-collision-relations.md#differences-of-two-masks-over-the-field-of-two-elements)
