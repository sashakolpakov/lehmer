# Binary growth from the order of the projectivity through four subset sums

Four distinct ordered subset sums $v_0,v_1,v_2,v_3$ determine a projectivity $L$ over $\mathbb F_p$ that sends $v_0,v_1,v_2$ to $v_1,v_2,v_3$, respectively. Its order is intrinsic to the four readings. A collision estimate for the original multiplier depends on the totient of this order, including composite orders. For four consecutive iterates the target traces form one Galois orbit per conductor in characteristic zero. The prime sieve can therefore sum over primitive roots at each conductor, in place of all ordered triples in that group. [Four-point bound for arbitrary projective images](four-ordinary-subset-sums-in-a-projective-copy-of-a-prime-power-subgroup.md#nearly-full-growth-from-four-sparse-subset-sums)

## The order test

For a prime $p$ put $n=\lceil\log_2 p\rceil$. Write $S_n(x)$ for the ordinary subset sums of $1,x,\ldots,x^{n-1}$ in $\mathbb F_p$, and $K_n(x)$ for the reciprocal collision probability of two independent uniformly random binary words of this width. Cauchy–Schwarz gives $|S_n(x)|\ge K_n(x)$.

Fix an integer $k\ge1$. There is a constant $C_k$ and a set of primes of relative density one on which, for every sufficiently large $p$, the following bound holds simultaneously for every nonzero $x$ and every ordered quadruple of distinct subset sums at $x$ each using at most $k$ positions. With $q$ the order of $L$ and $m=\min(n,\varphi(q)/2)$,

~~~math
                      K_n(x)\ge\frac{1}{2^{-m}+q^2 n^{C_k}/p}.
                      \tag{1}
~~~

The four distinct iterates ensure $q\ge4$. In characteristic $p$ a nonidentity projectivity is semisimple or unipotent. For the unipotent case $q=p$ and (1) follows from $K_n(x)\ge1$. In the semisimple case its eigenvalues either lie in the prime field up to common rescaling or are interchanged by Frobenius. The eigenvalue ratio $t$ has order $q$ dividing $p-1$ or $p+1$, respectively.

For the cross ratio use $\lambda=(v_0-v_2)(v_1-v_3)/((v_0-v_3)(v_1-v_2))$. Over the algebraic closure the four points are projectively equivalent to $1,t,t^2,t^3$ in the semisimple case. This follows by conjugating $L$ to multiplication by $t$ and rescaling its first point, which cannot be a fixed point. Cancelling the common factors gives

~~~math
             \lambda=\frac{(1+t)^2}{1+t+t^2}
                    =\frac{s+2}{s+1},\qquad
             s=t+t^{-1}=\frac{2-\lambda}{\lambda-1}.
~~~

Thus the roots of $T^2-sT+1$ give the multiplicative order in (1). For instance, when $x\ne0,1,-1$, the ordered rectangle $0,1+x,1,x$ consists of distinct subset sums using at most two positions. It gives $\lambda=x^{-2}$ and $s=(2x^2-1)/(1-x^2)$. If the quadratic has a repeated root, use the unipotent case. These formulas also apply with $x$ replaced by $x^j$ for $1\le j<n$ when the four points are distinct, still giving a bound at the original $x$.

## Proof at all conductors and widths simultaneously

Work on the dyad $X=2^{n-1}<p<2X$. Fix a probe width $1\le b\le n$ and an upper conductor bound $R\ge4$. Sample the polynomial $W$ obtained by subtracting two independent fair width-$`b`$ binary words. It is zero with probability $2^{-b}$. Otherwise remove its power of $T$ and normalize the leading sign. The resulting monic integer polynomial has nonzero constant term, degree less than $b$, and all its complex roots $\beta$ have modulus at most two by the geometric-series bound.

Enumerate all ordered tuples of four source polynomials $F_i$ of degree less than $n$ with at most $k$ coefficients equal to one and other coefficients zero. There are $O_k(n^{4k})$ such tuples. For each root $\beta$ of the trimmed word at which the four values $F_i(\beta)$ are distinct, form the numerator $U$ and denominator $V$ of their cross ratio from the two products of differences above. For each integer $4\le q'\le R$ with $\varphi(q')/2\ge b$, take the factors

~~~math
        (s'+1)U-(s'+2)V,\qquad
        s'=t'+(t')^{-1},\qquad t'\text{ primitive of order }q'.
~~~

Each factor is nonzero. In characteristic zero $s'$ has degree $\varphi(q')/2$, since $t'$ satisfies a quadratic over the real field $\mathbb Q(s')$ and is nonreal. If the factor vanished, the inverse fractional transformation would put $s'$ in $\mathbb Q(\beta)$, whose degree is less than $b$. The cross ratio is different from one by distinctness of its four entries.

The product over the indicated data is a nonzero rational integer by Galois invariance and integrality, with empty product one. Every factor has log absolute value bounded above by $O(n+\ln(2k))$ since the four word values have modulus at most $k2^n$ and $|s'|\le2$. There are at most $n$ roots and $\sum_{q'\le R}\varphi(q')\le R^2$ primitive roots to test. Hence the sum over dyadic primes of their divisibility indicators is bounded by $O_k(R^2n^{4k+2})$ for each nonzero $W$. Give $W=0$ the product one.

Whenever an observed semisimple order $q\le R$ has $\varphi(q)/2\ge b$, each nonzero $W$ vanishing at $x$ makes this product divisible by $p$. To see this, choose a place over $p$ of a splitting field of the word and the roots of unity under consideration. Some native root reduces to $x$ because the trimmed word is monic. Its four readings are distinct since their reductions are. A primitive $`q`$th root lifts the observed eigenvalue ratio at this place because $p\nmid q$. The associated factor reduces to zero.

Averaging over $W$, the sum over the primes of the divisibility probabilities has the same $O_k(R^2n^{4k+2})$ bound. Markov's inequality excludes at most $O_k(X/n^4)$ primes at which this probability exceeds $R^2 n^{4k+6}/X$. Take the union over the $n$ probe widths and the $O(n)$ powers of two from 4 through $4X$. This excludes $O_k(X/n^2)$ primes, a vanishing proportion in the dyad, hence density zero after summation. For a surviving observation take $b=m$ and the smallest tested power of two at least $q$. Then $q\le R<2q$. Adding $2^{-m}$ bounds the whole collision probability at width $m$. Extending by independent bits cannot increase collision probability, by convexity of the squared Euclidean norm under an average of translations. Absorbing absolute constants in $C_k$ proves (1).

For example, if $\varphi(q)\ge2n$ and $q\le p^\theta$ for fixed $0<\theta<1/2$, the bound is $K_n(x)\ge p^{1-2\theta-o(1)}$. With $q\le n^A$ for fixed $A$ and the same totient condition it gives $K_n(x)\ge p/n^{C_{k,A}}$. A bound $\varphi(q)\ge c n$ for any fixed $c>0$ already gives exponential growth over $q\le p^\theta$. The orders of the projectivities are allowed to vary with the prime, the source and the four readings. Forcing an order in a range with a uniform positive exponent for every sufficiently slow multiplier remains open.

## The rectangle has one exceptional order

At the ordered rectangle $0,1+x^j,1,x^j$ there is a stronger result. On one density-one set of primes, for all $1\le j<n$ and nondegenerate rectangles simultaneously,

~~~math
 q\ne5\quad\Longrightarrow\quad
            K_n(x)\ge\frac{1}{2^{-n}+q^2 n^C/p}
~~~

with an absolute constant $C$. At $q=5$ the support instead satisfies $|S_n(x)|\ge p^{\log_2((1+\sqrt5)/2)-o(1)}$. Thus a rectangle of any order at most $p^\theta$ with fixed $0<\theta<1/2$ gives exponential growth without a lower bound on its order.

To prove this, use the product from the preceding proof with probe width $b=n$ and only the $n-1$ rectangle templates. Include every $4\le q'\le R$ except five. At a native root $\beta$ of a nonzero word giving a nondegenerate rectangle, vanishing of a factor would imply

~~~math
                   u=\beta^{2j}=\frac{s'+1}{s'+2}.
~~~

Here $s'$ is real, $s'\ne-2$, and $u$ is a unit. If $\beta$ is torsion, the only possibilities for the real $u$ are $1,-1$. The first is impossible and the second gives $s'=-3/2$, contradicting integrality. Otherwise $\beta$ is a nontorsion unit with a binary collision and its power $\beta^{2j}$ lies in a totally real field. Put $A=\mathbb Q^{\mathrm{tr}}(i)$, where $\mathbb Q^{\mathrm{tr}}$ contains all totally real numbers, and $e=[A(\beta):A]$. The extension is Galois since $A$ contains all roots of unity, and its automorphisms multiply $\beta$ by a subgroup of the $`2j`$th roots of unity. Hence $e\mid2j$. The classification of binary collisions at such radicals gives $`\beta^e\in\{\pm g,\pm g^{-1}\}`$ for $g=(1+\sqrt5)/2$. It follows that $u$ and $s'=(1-2u)/(u-1)$ belong to $\mathbb Q(\sqrt5)$. [Classification and splitting into independent blocks](../../research/lehmer-mahler-measure/the-exact-fibonacci-minimum-for-radicals-of-totally-real-and-cm-units.md#reducing-the-radical-to-independent-blocks)

Consequently $\varphi(q')\le4$. The possibilities at $q'\ge4$ are 4, 5, 6, 8, 10 and 12. The traces at 8 and 12 generate $\mathbb Q(\sqrt2)$ and $\mathbb Q(\sqrt3)$. At 4 and 6 the formula gives $u=1/2$ and $u=2/3$ respectively. At 10 the trace has minimal polynomial $T^2-T-1$, so the absolute norm of $u$ is $1/5$. Thus only order five can contribute a native zero. The same product and prime averaging estimates now give the full-width inequality.

At order five and $p>5$ the trace satisfies $(s')^2+s'-1=0$ after reduction, and the cross ratio equals $s'+1$. Thus $(x^{-1})^{2j}$ solves $T^2-T-1=0$. The full-width golden-ratio theorem applies to $x^{-1}$ at the moving index $2j\le2n$. Reversal of the $n$ positions and multiplication by $x^{n-1}$ preserve the support cardinality, proving the asserted bound at $x$. For fixed $j$ this theorem gives the limiting exponent $\log_2 g$ whenever such roots occur on the retained primes. [Full-width support at golden radicals](../2026-12-15/the-full-width-binary-count-at-radicals-of-the-golden-ratio.md)

## An estimate at every eligible prime

Assume also that the order of $x$ is at least $n$ and write $v=(\ln|S_n(x)|)/n$. Then at every sufficiently large prime an observed semisimple rectangle order satisfies

~~~math
 v\gg\min\left(1,\frac{\ln(2+\varphi(q))}{\varphi(q)},
                        \frac{n}{j\varphi(q)}\right).
~~~

In particular a bounded order suffices for exponential growth at all eligible primes, with no exceptional set. To prove this, take $v$ below a sufficiently small absolute constant. The all-prime inverse theorem supplies a nontorsion unit $\alpha$ reducing to $x$ at a marked place, with degree $d\ll nv/\ln(2+1/v)$ and log Mahler measure $H\ll v$. In particular $M(\alpha)<5^{1/4}$. No nonzero power of this unit can lie in an abelian number field, by the norm and abelian-height bound. [Inverse theorem and degree estimate](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md) · [Abelian radical bound](../2026-12-16/an-abelian-height-bound-for-sums-from-small-multiplicative-subgroups.md#no-abelian-power-at-a-small-binary-count)

Take the product of $(s'+2)\alpha^{2j}-(s'+1)$ over the $\varphi(q)/2$ distinct real traces of primitive $`q`$th roots. Each factor is nonzero by the abelian-power bound. The product is integral in $\mathbb Q(\alpha)$ and its absolute norm is divisible by $p$, by lifting the observed eigenvalue ratio at the marked place. All traces have absolute value at most two. At any embedding the factor is bounded by $7\max(1,|\sigma\alpha|)^{2j}$. Consequently

~~~math
                  \ln p\le\frac{\varphi(q)}2(d\ln7+2jH).
~~~

For $v\ge\varphi(q)^{-1/2}$ the stated estimate follows since $\ln(2+u)\ll\sqrt u$ for $u\ge2$. Otherwise $\ln(2+1/v)\gg\ln(2+\varphi(q))$. Substituting the inverse bounds in the last display gives the result.

There is also an exceptional count at the small exponent of the inverse theorem. On a dyad $X<p<2X$, all its candidate source polynomials lie on one list of size $X^{o(1)}$. Use the preceding nonzero norm for every candidate on the list of sufficiently small measure, every $j<n$ and every $4\le q\le R$ coprime to $p$ at the observation. The total logarithmic cost of including all these conductors is $R^2X^{o(1)}$ since $\sum_{q\le R}\varphi(q)\le R^2$. Hence the number of primes admitting even one eligible $x$ with $v$ below the fixed small constant and any such semisimple rectangle of order at most $R$ is at most $R^2X^{o(1)}$. [Uniform bounded-measure catalogue](../2026-12-11/bounded-mahler-polynomial-count-for-the-prime-stride-proof.md)

## A test using powers beyond the original binary word

Keep the original width $n$. For any positive integer $j$ with $x^j\ne\pm1$, compute $q$ from $0,1+x^j,1,x^j$ by the same trace formula. The test permits $j\ge n$, so the rectangle can use powers outside the word being counted. On a single density-one set, simultaneously for all $j$ and every nonzero $x$, we have

~~~math
 K_n(x)\ge\frac{1}{2^{-n}+(jq)^2 n^C/p}
       \qquad\text{if }q\ne5\text{ or }2j\ge n.                     \tag{2}
~~~

For $q=5$ and $2j<n$ the golden-ratio bound above applies. Thus for each $0<\theta<1/2$, one index with $jq\le p^\theta$ gives $|S_n(x)|\ge p^{\min(1-2\theta,\log_2((1+\sqrt5)/2))-o(1)}$ at the original width.

For $j\le J$ and $q\le R$ use the nonzero-word sieve with the factors $(s'+2)\beta^{2j}-(s'+1)$ at its nonzero roots. When $q'=5$ keep $j$ with $2j\ge n$. A native zero at order five would require $`\beta^e\in\{\pm g,\pm g^{-1}\}`$, where $e\mid2j$ and $g=(1+\sqrt5)/2$. The trace equation at five makes $\beta^{2j}$ itself either $g^{-1}$ or $-g$. Their absolute logarithms of modulus equal $\ln g$, so $e=2j$. But $e=[A(\beta):A]\le[\mathbb Q(\beta):\mathbb Q]<n$. At other orders the previous argument applies verbatim, as it placed no upper bound on $j$. Degenerate native rectangles are omitted from this product for their corresponding $j$.

The product for each nonidentical pair of words has logarithmic size $O(nJ^2R^2)$, by the house bound at its fewer than $n$ roots and $\sum_{j\le J}(j+1)=O(J^2)$. The log absolute value of each factor is bounded above by $O(j+1)$. Apply Markov at dyadic $J,R\le4X$ as above, with a sufficiently large absolute power of $n$ to absorb all the dyadic choices. Outside $O(X/n^2)$ primes every measured collision probability is at most $2^{-n}+(jq)^2n^C/p$. Larger $j$ or $q$ makes (2) immediate.

For absolute $c,L>0$, on density-one primes every eligible $x$ with $|S_n(x)|\le e^{cn}$ satisfies

~~~math
                  j q>\sqrt p\exp(-L n/\ln n)
~~~

at every nondegenerate rectangle, including order five. In fact on a dyad the number of primes permitting such a slow mark and any $jq\le T$ is $O(T^2\exp(C_0 n/\ln n))$ for $4\le T\le\sqrt{2X}$. Use the all-prime inverse and its common list of $\exp(O(n/\ln n))$ small-measure sources. For each source the nonzero norm bound costs $O(\varphi(q)(d+jH))$ for one pair. Sum over $j\le T$ and $q\le T/j$. Since $\sum_{q\le v}\varphi(q)\le v^2$, the logarithmic cost per source is $O(T^2(d+H\ln(2T)))$. Here $d\le n$ and $H=O(1)$. Counting prime divisors and summing the sources proves the estimate. Taking $L$ large gives $o(X/\ln X)$ exceptions on each dyad. Proving uniform exponential growth on the remaining inputs, where every such product is large, is open.

In the finite-field formulation, the condition on ordinary words in a $\delta$-bad prime is exactly $|S_n(x)|\le p^\delta$ at the largest allowed degree. The paper uses degree at most $\lfloor\log_2 p\rfloor=n-1$ at odd primes and the supports are nested. It also requires order at least $(\log_2 p)\log_2\log_2\log_2 p$, which eventually implies eligibility here. Its Theorem 4(c) asks, for every $\epsilon>0$, for some $\delta>0$ giving $O_\epsilon(X^\epsilon)$ such primes up to $X$. The estimate just proved supplies this count for the subclass admitting a witness with $jq\le p^{\epsilon/4}$ for $0<\epsilon<1$: choose $\delta\ln2<c$, use the dyadic bound with $T=(2X)^{\epsilon/4}$, and sum the dyads. A bad prime can still have only witnesses outside this subclass. [Breuillard and Varjú, definitions and Theorem 4](https://arxiv.org/pdf/1810.13363#page=3)
