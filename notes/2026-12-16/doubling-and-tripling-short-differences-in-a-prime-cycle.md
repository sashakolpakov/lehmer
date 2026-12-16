# Doubling and tripling short differences in a prime cycle

Let $p$ be prime, $x\in\mathbb F_p^\times$, and $S_w$ the subset sums of $1,x,\ldots,x^{w-1}$. On $(S_w-S_w)\setminus\{0\}$ draw edges $v\to2v$ and $v\to3v$ whenever the other endpoint is present. Count vertices in the connected components of the underlying undirected graph. Put $n=\lceil\log_2 p\rceil$, and assume
~~~math
                         2w\log(4w)<\log p,\qquad w\ge2.                \tag{1}
~~~

* At every sufficiently large width satisfying (1), the **exact maximum** component size over all multipliers is $\Psi((3^w-1)/2)$, where $\Psi(t)=\#\{2^i3^j\le t:i,j\ge0\}$. The only maximizing multipliers are $\pm3,\pm1/3$ modulo $p$. Among all remaining multipliers the exact maximum is $w(w+1)/2$, attained only at $\pm3/2,\pm2/3$. At all eight multipliers the full-width ordinary subsets have at least $\tfrac12p^{\log2/\log3}$ distinct sums.
* Fix $\delta>0$. If a component has at least $\delta w^2$ vertices, then for all sufficiently large $w$ the multiplier is a reduction of a member of an explicitly bounded finite list of nontorsion algebraic numbers depending only on $\delta$. The fair binary sum at width $n$ has largest atom at most $e^{-c_\delta n}$, so $|S_n|\ge e^{c_\delta n}$. There is no condition on the multiplicative order.
* A path $v,2v,\ldots,2^k v$ with $k\ge\delta w$ gives the same conclusions even if the entire component has only $k+1$ vertices.

The second and third assertions hold more generally if the integer $K$ read from the component below satisfies $\log K\ge\delta w$. The existence of any of these structures at every unresolved multiplier is open. The earlier graph on the full binary support used the affine maps $v\mapsto2v,2v+1$ and a cycle or predecessor count. [Affine doubling graph](cycles-and-predecessor-mass-in-the-doubling-graph-of-ordinary-subset-sums.md)

## Lifting all edges at one prime

Choose once and for all a signed polynomial $W_v$ with coefficients in $\{-1,0,1\}$ of degree below $w$ representing each vertex $v$. For an edge $v\to av$, $a=2,3$, put $F=W_{av}-aW_v$. This polynomial is nonzero since $W_v\ne0$ and its nonzero coefficients have magnitude one. Its coefficients have magnitude at most four and $\|F\|_1\le4w$.

In the presence of at least one edge choose any primitive irreducible factor $P$ of its polynomial with $P(x)=0\bmod p$. Its degree $d$ is positive, since the nonzero content has magnitude at most four. Write $H=\log M(P)$ and $\alpha$ for a root. We have $M(P)\le4w$. For every edge polynomial $F$, if $P\nmid F$ then the nonzero integer $\operatorname{Res}(P,F)$ is divisible by $p$. On the other hand its log absolute value is at most $d\log(4w)+(w-1)H<\log p$ by (1). The bound includes the leading coefficient of $P$ in the definition of Mahler measure. Consequently all edges hold at $\alpha$. Every chosen $W_v(\alpha)$ is nonzero, since otherwise its modular value would vanish.

Along a path the values at $\alpha$ change by powers of two and three with integer exponents. Every closed path therefore has total exponent zero in both coordinates by unique factorization in $\mathbb Q$. Label a connected component by its relative exponent pairs, subtract the minimum in each coordinate, and write the resulting positive integers as $c_v=2^{i_v}3^{j_v}$. They have gcd one. Distinct vertices have distinct labels, since equal rational ratios along paths also agree modulo $p$. Write $K=\max_v c_v$. This uses only the finite graph. The choice of initial vertex has no effect. The singleton label is one. In particular
~~~math
 |\mathcal C|\le(1+\log_2 K)(1+\log_3 K).
~~~

There is a height bound for the entire component at once. At every place of $\mathbb Q(\alpha)$ the words $W_v(\alpha)$ are a common nonzero scalar times the $c_v$. The projective logarithmic height of this tuple equals $\log K$, since the integer labels are primitive. At each infinite place its largest coordinate is at most $w\max(1,|\alpha|)^{w-1}$, and at each finite place the bound holds with the prefactor one. Summing in the normalized height and using the product formula gives
~~~math
                  d\log K\le d\log w+(w-1)H .                           \tag{2}
~~~
For the uniform cardinality bound, every conjugate of $\alpha$ has modulus at most five by Cauchy's root bound on the first edge polynomial. The leading coefficient of $P$ has magnitude at most four by integer factorization. Hence $H/d\le\log20$ and $\log K\le\log w+(w-1)\log20$. At $x=2$ every positive integer below $2^w$ belongs to $S_w$ without wraparound by (1). Its component of one contains every $2^i3^j<2^w$ with $i,j\ge0$ via successive multiplications. There are $\gg w^2$ such integers.

## Degree from the integer labels

Assume $\rho=(\log K-\log w)/(w-1)>0$. Then (2) gives $H\ge d\rho$. One also has
~~~math
 d\le 2A(\rho)/\rho,\qquad H\le2A(\rho),\qquad
 A(\rho)=\log4-\tfrac12\log(1-e^{-\rho}).                              \tag{3}
~~~
To see this, use the reversed first edge polynomial $F^*$, whose nonzero constant term is the leading coefficient of $F$. For $u>0$, Jensen's formula on $|T|=e^{-u}$ and Parseval give
~~~math
 \log|\operatorname{lc}(F)|+
   \sum_{F(\beta)=0}(\log|\beta|-u)_+
       \le \log4-\tfrac12\log(1-e^{-2u}).
~~~
Zero roots make zero contribution. Each root of $P$ occurs among these roots and $|\operatorname{lc}(P)|\le|\operatorname{lc}(F)|$. Therefore $H\le du+\log4-\tfrac12\log(1-e^{-2u})$. Set $u=\rho/2$ to get (3). [Jensen's formula](https://assets.cambridge.org/97810093/88894/excerpt/9781009388894_excerpt.pdf#page=3)

If $|\mathcal C|\ge\delta w^2$, the cardinality bound gives $\log K\gg_\delta w$. Along a doubling path of length $k$, one has $K\ge2^k$. Thus in each assertion $\rho$ is bounded below by a positive constant once $w$ is sufficiently large. Formula (3) gives the finite list by the usual coefficient bounds $|[T^j]P|\le\binom dj e^H$ and excludes torsion by $H\ge d\rho>0$.

For completeness, exponential growth at the original width follows elementarily from this list. At a given $P$ transfer native binary equalities through width $m=\min(n,\lfloor\log p/(2H+2)\rfloor)$. A nonzero signed difference at $\alpha$ has nonzero resultant with $P$, of log size at most $d\log n+(m-1)H<\log p$ for all sufficiently large $p$, uniformly on the list. If $P$ is not a monic unit polynomial up to sign, all native binary words are distinct because the difference of two such words, trimmed of its initial zero coefficients, is monic with unit constant term up to sign. Otherwise some conjugate has modulus at least $e^{H/d}\ge e^\rho$. Retain the sites at multiples of $s=\max(1,\lceil\log2/\rho\rceil)$. Their successive moduli grow by at least two, so the largest differing power has modulus strictly greater than the sum of the preceding ones. These sites have distinct sums after reduction. Conditioning all other bits bounds the full-width largest atom by $2^{-\lceil m/s\rceil}$. This proves the claimed exponent.

## The largest component and its four maximizers

Write $\gamma=\tfrac54\log3-\tfrac12\log2$. Apart from the four displayed multipliers, every component satisfies the uniform upper bound
~~~math
 |\mathcal C|\le
 \max\!\left(\tfrac12,\frac{\gamma^2}{2\log2\log3}\right) w^2
                      +O(w\log(2w)).
~~~
Both candidate coefficients are strictly less than $(\log3)/(2\log2)$. In particular any component beating the displayed coefficient by a fixed positive multiple of $w^2$ identifies one of the four multipliers for sufficiently large $w$.

In the absence of a doubling edge in the component, its labels are powers of three and (2) bounds its size by $O(w)$. Otherwise take the first edge polynomial from a doubling edge, so its coefficients have magnitude at most three. The Jensen bound used in (3) applies with three in place of four. For $d\ge2$, put $u=\tfrac12\log(3/2)$. Then
~~~math
 H/d\le u+\frac{\log3-\tfrac12\log(1-e^{-2u})}{d}
       \le\gamma=\log3-\tfrac14\log(4/3)<\log3.
~~~
Counting integer lattice points under $i\log2+j\log3\le\log K$ by summing the lengths of its rows gives
~~~math
                 \Psi(K)=\frac{(\log K)^2}{2\log2\log3}
                                      +O(1+\log K).
~~~
Use $|\mathcal C|\le\Psi(K)$ and (2) to get the asserted bound.

At degree one, trim any initial powers of $T$ from the first edge polynomial. Its leading and constant coefficients have absolute values at most three. The rational root theorem therefore gives $\alpha=a/b$ in lowest terms with $1\le|a|,b\le3$. For height below $\log3$, (2) applies with $H\le\log2<\gamma$. At height $\log3$ the possibilities in addition to the four claimed maximizers are $\pm3/2,\pm2/3$. Negating the base preserves the signed word set, and replacing it by its inverse multiplies that set by a single nonzero scalar. These operations preserve the graph. For the mixed rational cases it thus suffices to consider $3/2$. The same transformations can be applied to the signed representatives at the rational root and at its reduction.

At $3/2$, the $3$-adic valuation of a signed word is its least occupied index $l_v$ and its $2$-adic valuation is minus its greatest occupied index $u_v$. In each valuation the term attaining the minimum is unique. Since $W_v(3/2)$ is proportional to $2^{i_v}3^{j_v}$ throughout the component, normalization of each coordinate at its minimum gives
~~~math
           i_v=\max_t u_t-u_v,\qquad j_v=l_v-\min_t l_t .
~~~
In particular $i_v+j_v\le w-1$, giving at most $w(w+1)/2$ distinct labels.

At $x=3$ the signed ternary words give the full integer interval $[-L,L]$ for $L=(3^w-1)/2$. Condition (1) gives $4L<p$, so multiplication by two or three connects two points of the interval precisely when their integer values have that relation. Every nonzero component is thus indexed by a sign and the part $a$ of an absolute value coprime to six. It contains exactly the numbers of that sign with absolute value $a2^i3^j\le L$. Its maximum size is $\Psi(L)$, with leading term $(\log3)w^2/(2\log2)$. The strict coefficient gap proves the extremal assertion, including uniqueness up to the stated symmetries. Finally the first $\lfloor\log_3p\rfloor$ powers of three already have distinct ordinary binary subset sums as integers below $p$. Inverting the base reverses and scales the full list. Negating it complements the bits at odd positions and translates the law. This proves the claimed full-width support bound for all four.

## The second largest value over multipliers

At $x=3/2$, multiply the signed words by $2^{w-1}$. The resulting integer weights are $2^{w-1-k}3^k$ for $0\le k<w$. For each $m\ge0$, the signed sums of $2^m,2^{m-1}3,\ldots,3^m$ contain every integer $t$ with $|t|\le2^{m+1}-1$. At $m=0$ the assertion holds. For $m\ge1$, choose $\varepsilon\in\{-1,0,1\}$ so that $t-\varepsilon2^m$ is divisible by three. The quotient has absolute value at most $\lfloor(2^{m+1}-1+2^m)/3\rfloor=2^m-1$, so the induction hypothesis supplies its remaining digits.

For $i,j\ge0$ with $i+j\le w-1$, take $m=w-1-i-j$ and use a representation of one from this construction. On the sites $j,\ldots,w-1-i$ it represents the integer $2^i3^j$ in the scaled word. These triangularly many integers are positive and distinct modulo $p$ by (1). Successive divisions by two or three inside the triangle connect them all to one. The valuation bound above is therefore attained, and the sign and inverse symmetries give the same result at all four indicated multipliers.

To separate them from every other case, put $h=H/d$ for an irreducible factor of a doubling edge. For $d\ge3$ use $u=\tfrac12\log(4/3)$ in the preceding Jensen estimate to obtain $h\le\tfrac12\log(4/3)+(\log6)/3<0.75$. At $d=2$, write the factor as $aT^2+bT+c$ with $a,c\ne0$. Both end coefficients have magnitude at most three after trimming the edge polynomial. If both roots are inside the closed unit disk or both are outside the open disk, $M(P)\le3$. Otherwise the roots are real, and with $R>1$ the absolute value of the exterior root, $M(P)=|a|R$. Cauchy's bound on the edge polynomial gives $R\le1+3/|a|$, since its leading coefficient is an integer multiple of $a$. Reversing both polynomials gives $M(P)\le |c|+3$ as well. Hence $M(P)\le5$ unless $|a|=|c|=3$.

In that remaining case $R\le2$ and the other root has absolute value $1/R$. For $ac>0$ we have $|b|=3(R+R^{-1})\le7.5$, so $|b|\le7$ and $M(P)\le(7+\sqrt{13})/2$. For $ac<0$, $|b|=3(R-R^{-1})\le4.5$ gives $|b|\le4$ and $M(P)\le2+\sqrt{13}$. Thus every nonlinear factor satisfies $h\le\tfrac12\log(2+\sqrt{13})<0.863<\sqrt{\log2\log3}$. The other rational cases have $h\le\log2$. By (2) and the estimate for $\Psi(K)$, both bounds give a leading coefficient strictly below $1/2$ in the component size, with a uniform $O(w\log(2w))$ remainder. Components without a doubling edge have size $O(w)$. This proves the claimed uniqueness for all sufficiently large $w$.

Finally at $3/2$ let $m=\lfloor\log_3p\rfloor$. After multiplying the first $m$ binary weights by $2^{m-1}$ their total is $3^m-2^m<p$. Their distinct two-adic valuations distinguish all $2^m$ subset sums as integers. Conditioning on the remaining bits gives a largest full-width atom at most $2^{-m}$ and the stated support bound. The same holds under sign and inversion.

## When the component occupies a decreasing fraction

Write $z_n$ for the negative logarithm of the largest fair width-$n$ atom divided by $n$. Along any sequence satisfying (1) with $0<\rho\to0$, one has the uniform estimate
~~~math
              z_n\gg\left(\frac{\log\log(5/\rho)}
                                     {\log(5/\rho)}\right)^3 .
~~~
For example, if $|\mathcal C|\ge w^2/(\log w)^A$ for fixed $A>0$ and $w\to\infty$, then
~~~math
               z_n\gg_A
                 \left(\frac{\log\log\log w}{\log\log w}\right)^3 .
~~~
Indeed the size bound gives $\log K\gg w/(\log w)^{A/2}$.

To transfer words uniformly when $d$ varies, (1) gives $d\log n\le w\log n\le (2/3)\log p$ for large $p$. For example, $w\le (3/5)(\log p)/\log\log p$ eventually by monotonicity of $w\log(4w)$. Take $m=\min(n,\lfloor(\log p)/(4+4H)\rfloor)$. Since $H\le\log(4w)$, $m\gg n/(1+H)$ and $d\log n+(m-1)H<\log p$. Thus modular and native binary fibers agree through $m$. For a nonunit polynomial the native atom is $2^{-m}$. For a monic unit polynomial it is at most $\exp[-m I(H)]$, where $I(H)\gg\min(H,1)$ by the binary atom estimate. For $H\ge1$ we get $z_n\gg1/(1+H)\gg1/\log(5/\rho)$ by (3). For $H<1$ in the unit case, Voutier's bound gives $H\gg(\log\log(5d)/\log(2d))^3$ and (3) gives $d\ll\rho^{-1}\log(5/\rho)$. These bounds imply the claimed estimate. Bounded degrees are covered by finiteness. [Native binary atom estimate](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber) · [Voutier's height bound](https://arxiv.org/abs/1211.3110)

## A smaller component at a calibrated width

The preceding all-prime result requires a positive lower bound for $\log K/w$. A smaller component also gives a fixed exponential bound with a subpower count of exceptional primes. Put $Q=\log p$, choose any $B=B(p)\to\infty$ with $B\le Q^{1/3}$, and set $b=\lfloor B^{1/3}\rfloor$, $w=\lceil8B\rceil$. For $q\ge2$ let $T_q$ count the residues of the $b$-site words with digits in $\{0,\ldots,q-1\}$, and use
~~~math
 q_*=\min\{2^j:j\ge1,\ T_{2^j}\ge e^B\},\qquad
 e^{B/b}\le q_*<2e^B .
~~~
One may keep only the edges at two and three, or also include the edges $v\to q_*v$. The latter graph includes the original calibrated carry as a single edge and still has consistent primitive labels, since $q_*$ is a power of two. Its edge polynomials have one-norm at most $(q_*+1)w$ and the same simultaneous resultant proof costs $O(B^2)=o(Q)$.

There is an absolute $c>0$ such that outside at most
~~~math
                 \exp\!\left(O\!\left(\frac{\log X}{\log\log X}\right)\right)
                  \quad\text{primes in }(X,2X],
~~~
simultaneously for all $x\ne0$, a component with $K\ge q_*$ implies that the largest probability of an ordinary width-$n$ endpoint is at most $e^{-cn}$. This applies without any individual edge of size $q_*$, and includes the one-edge test if those edges are used. It also implies $|S_n|>e^{n/55}$ outside the same order of exceptions at every $x$ of order at least $n$, and indeed at smaller orders as well.

For the probability assertion, if $-n^{-1}\log\max_z\Pr(S=z)$ is below a sufficiently small absolute constant, where $S$ denotes the fair width-$n$ sum, the all-order inverse supplies a marked monic unit polynomial $P$ with $d=O(n)$ and $H<1/16$, allowing cyclotomic $P$. Assume provisionally that every observed edge equation holds at its root. The norm estimate (2) then applies there, so $K\ge q_*$ forces $d=O(b)$, since $\log K-\log w\ge B/b-\log w$. The native bounded-digit packing estimate at width $b$ gives
~~~math
       B\le\log T_{q_*}\le d\log(1+2bq_*)+(b-1)H
          \le (w+b-2)H+O(b\log(2w)).
~~~
Here $d\log q_*\le d\log K\le d\log w+(w-1)H$. Thus $H\ge1/8-o(1)$, a contradiction. Some edge polynomial $F$ fails at the root of $P$ and its nonzero resultant with $P$ is divisible by $p$. [All-order inverse at the observed atom](../../research/lehmer-mahler-measure/binary-growth-from-the-order-or-a-moving-rational-return.md#lifting-with-the-observed-atom) · [Bounded-digit packing](two-ordinary-binary-differences-at-one-calibrated-integer-radix.md#growth-from-a-single-nonzero-common-difference)

On the dyad the number of possible $P$ is $\exp(O((\log X)/\log\log X))$ by the bounded-Mahler polynomial census. There are $\exp(O((\log X)^{1/3}))$ possible edge equations, counting all signed words up to the largest width and all possible dyadic labels. Each nonzero resultant has log size $O((\log X)^{4/3})$ and therefore contributes $O((\log X)^{1/3})$ prime divisors in the dyad. The product of these counts gives the assertion. For the explicit support threshold, if $|S_n|\le e^{n/55}$ and the order is at least $n$, use the fixed-scale inverse with $H<3/160$ and $d\le(\log p)/12$ instead. At smaller orders use the cyclotomic polynomial of the order, of degree below $n$ and $H=0$. The identical sieve excludes both cases under the component hypothesis. [Bounded-Mahler census](../2026-12-11/counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md) · [Fixed-scale support inverse](../2026-12-15/erasing-binary-positions-to-separate-the-two-halves-of-an-ordinary-sum.md#positive-ordinary-growth-from-a-relation-beyond-the-word)

If only the edges at two and three are used, the same calibrated condition $K\ge q_*$ yields an all-prime quantitative estimate without any order or short-support filter:
~~~math
                 z_n\gg\frac{\log\log(4w)}{\log(4w)} .
~~~
Indeed for small $z_n$ the observed-atom inverse supplies the same low-measure mark with $d\ll nz_n/\log(2+1/z_n)$. As above, at least one edge fails at this mark. Its polynomial now has one-norm at most $4w$, so $\log p\le d\log(4w)+(w-1)H$ and $wH=o(\log p)$. For $z_n\le(\log(4w))^{-1/2}$ this gives the estimate on substitution. Larger $z_n$ satisfies it directly.

Finally the enlarged graph, with the calibrated dyadic edge allowed, gives an equivalent uniform test. Replace $8$ by an arbitrary fixed $C\ge8$ in $w=\lceil CB\rceil$. A positive Mahler gap is equivalent to this assertion for some such $C$: on a relative-density-one set of primes, every $x$ of order at least $n$ with $|S_b|\le e^{b/5}$ has a component with $K\ge q_*$. With a positive gap the earlier calibrated difference theorem supplies a single $q_*$ edge at every such mark, implying the assertion. Conversely, if the gap vanishes, fix a nontorsion unit of log measure $H<1/C$. At its sufficiently large scalar reductions the order and short-support filters hold by the norm and packing comparisons in that theorem. Every edge holds at the fixed unit because its nonzero norm would have logarithm $O_{P,C}(B+\log w)=o(\log p)$. A passing component would now give $H\ge1/C-o(1)$ by the same calibration estimate. The reductions include a positive density of primes, a contradiction. For the graph restricted to two and three we have proved the forward growth implication from a passing component. A general construction of such a component from a gap is open. [Uniform calibrated difference criterion and split-prime argument](two-ordinary-binary-differences-at-one-calibrated-integer-radix.md)
