# The cost of simultaneous multiples and shifts on one orbit

The [disjoint mask recurrence](long-progressions-in-the-binary-sums-from-disjoint-masks.md#the-recurrence-on-disjoint-sets-of-positions) puts independent multiples of a common set inside the ordinary binary sums. At sufficiently long reductions of small units we can determine the leading cost of **any primitive integer list**. The cost depends on its largest coefficient, even when many coefficients are large. We also transfer the [growth from many conjugates](signed-sums-on-shifted-intervals-and-distinct-conjugate-orbits.md#using-one-multiplier-per-site) to shifted blocks of a single orbit. Both results work at every reduction in the stated range.

Throughout, $\alpha$ is a nontorsion algebraic unit of degree $d$ and log Mahler measure $H\to0$. Let $p$ be any $n$-bit prime at which $\alpha$ reduces to $`x\in\mathbb F_p`$, and put

~~~math
             M=nH,\qquad d\ln(6n)=o(M).
~~~

All logs and entropies are in nats. Write $\Sigma$ for the binary sums of $1,x,\ldots,x^{n-1}$. We shall use the elementary [embedding count (4)](signed-sums-on-shifted-intervals-and-distinct-conjugate-orbits.md#how-much-is-lost-by-adding-coordinates). At the unit, polynomials of degree below $m$ with total absolute coefficient size at most $L$ give at most $\exp(mH+d\ln(6(1+L)))$ values. A nonzero reading has absolute norm at most $e^{mH}L^d$. In particular the prime preserves the whole binary partition at width $n$, and the order of $x$ exceeds $n$ for large inputs. By the [native support lower bound (10)](../2026-12-19/ordinary-binary-growth-at-powers-of-every-multiplier-below-the-cutoff.md#a-small-count-at-another-power),

~~~math
                M\le \ln|\Sigma|\le M+O(d\ln(2n)).
~~~

## The cost at the original width

In this section suppose $\mathbb Q(\alpha^r)=\mathbb Q(\alpha)$ for the integer $r$ used below. This holds at **every** $r$ for strict degree records by [norm descent](the-multiplicative-lattice-of-a-large-reciprocal-record.md#the-two-possible-lattices). Set $`u_0=(\ln2)/68`$ and take

~~~math
          1\le r\le u_0/H,\qquad
          a=(a_1,\ldots,a_r)\in\mathbb Z^r,\qquad
          \gcd(a_1,\ldots,a_r)=1,\qquad A=\max_i|a_i|.
~~~

Let $T(a)$ be the largest cardinality of a set $`V\subseteq\mathbb F_p`$ for which some translate satisfies

~~~math
                      z+\sum_{i=1}^r a_i V\subseteq\Sigma .
~~~

The choices of points of $V$ in the $r$ summands are independent. Uniformly for $\ln A\le 2M/d$,

~~~math
 \boxed{\displaystyle
 (M-d\ln A)_+-O(rd\ln(2n))\ \le\ \ln T(a)
                \ \le (M-d\ln A)_++O(d\ln(2n)).}                      \tag{1}
~~~

In fact $T(a)=1$ if $\ln A\gt M/d+\ln n$ in that range. The lower bound holds with each summand realized on its own prescribed residue class modulo $r$.

Consequently if $rd\ln(2n)=o(M)$ and $\ln A\sim\gamma M/d$ for fixed $0\lt\gamma\lt1$, then $\ln T(a)\sim(1-\gamma)M$. The same conclusion with fraction one holds for $\ln A=o(M/d)$. For example all Fibonacci coefficients up to $`r=\lfloor u_0/H\rfloor`$ give the full fraction as soon as $d\ln(2n)=o(nH^2)$ at strict records. This yields progressions of length $\exp(\Omega(1/H))$ from a common starting point on the first $n$ powers, in $\exp((1-o(1))M)$ different nonzero directions. Indeed fixing $w\in V$ and choosing $v$ or $w$ in each row gives every step $v-w$ with lengths as in the [Fibonacci construction](simultaneous-primitive-changes-with-one-small-correction-set.md#large-coefficients-and-long-progressions). Those lengths are less than $p$ since $1/H=o(n)$.

### Keeping one residue modulo the largest coefficient

Use the order $\mathcal O=\mathbb Z[\alpha]$. Let $`Y_i`$ be the native binary sums in the $`i`$th residue class, numbering the classes in any order. The log measure of $\alpha^r$ is $`rH\le u_0`$ by degree preservation. The native support lower bound gives

~~~math
               \ln|Y_i|\ge\lfloor n/r\rfloor rH\ge M-u_0.
~~~

After permuting labels take $`|a_1|=A`$. Among all tuples $`X_i\in Y_i`$ record

~~~math
             X_1\bmod A\mathcal O,\qquad
             a_1 X_i-a_iX_1\quad(2\le i\le r).
~~~

The first record has at most $A^d$ values. With this fixed, the difference between two possible values of any other record lies in $A\mathcal O$. After division by $A$, the difference at an embedding $\sigma$ has size at most $`4n\max(1,|\sigma\alpha|)^n`$. Fixing a reference value and applying the embedding count by its box proof bounds the number of possibilities by $\exp(M+O(d\ln(2n)))$ per row. Thus some fiber has log size at least

~~~math
               M-d\ln A-O(rd\ln(2n)).
~~~

Relative to a fixed tuple $X^0$ in that fiber all tuples are $`X_i=X_i^0+a_i v`$ with $`v=(X_1-X_1^0)/a_1\in\mathcal O`$. Distinct values of $v$ reduce distinctly because $`X_1`$ does and $A\lt p$. Summing the independently chosen rows proves the lower bound in (1), using also the trivial singleton.

### Lifting every competing set

Suppose $`z+\sum_i a_i V\subseteq\Sigma`$ and fix $`v_0\in V`$. For each $v\in V$ vary just one summand from $`v_0`$ to $v$, keeping all others at $`v_0`$. This gives native binary differences $`D_i`$ reducing to $`a_i(v-v_0)`$. For every $i,j$ the expression $`a_i D_j-a_j D_i`$ reduces to zero and its absolute norm is at most

~~~math
                       e^M(2nA)^d\lt p ,
~~~

by $\ln A\le2M/d$ and $M=o(n)$. Hence these expressions vanish exactly. Primitivity and Bézout give $`D_i=a_i D`$ for a common $D\in\mathcal O$ reducing to $`v-v_0`$.

For $`R_\sigma=n\max(1,|\sigma\alpha|)^n/A`$ we have $`|\sigma D|\le R_\sigma`$ at each embedding. The product over embeddings equals $e^M(n/A)^d$, proving the singleton assertion by integrality of the norm. To count all possible $D$, let $U=\max(1,e^{M/d}n/A)$. Partition each real axis and the two axes for one member of each complex pair into intervals of length $`R_\sigma/(3U)`$ inside this box. Two points in one cell have difference with absolute norm less than one and must coincide. This gives at most $(8U)^d$ points and proves the upper bound in (1).

## The gain from shifting one orbit

Return to the general hypotheses, with no degree condition on powers. Put

~~~math
               s=\lfloor(\ln2)/H\rfloor-1,
               \qquad E\ge1,\qquad d\ln(6nE)=o(M).
~~~

A balanced partition $c$ assigns one of $s$ colors to every $0\le i\lt n$, with class sizes differing by at most one. Draw it uniformly. For an integer $s$ by $s$ matrix $C$, use the following $n$ weights on one orbit,

~~~math
              u_i=x^i\sum_{j=0}^{s-1} C_{c(i),j} x^{jn}.
~~~

For fixed $c,C$, let $Z$ be their sum with independent fair bits. With probability tending to one over $c$, **simultaneously** for every $C$ with maximum absolute entry at most $E$ and rational rank $l\ge1$,

~~~math
 \boxed{\displaystyle
             \mathsf H(Z)=(1+o(1))lM,\qquad
             \ln|\mathop{\mathrm{supp}} Z|=(1+o(1))lM.}                \tag{2}
~~~

Rank zero gives zero exactly. The error is uniform even for rank one and for choices of the entries after seeing the partition. When $C$ is a permutation matrix the list consists of $n$ ordinary powers in $[0,sn)$, one in each residue class of the exponents modulo $n$. Every permutation of the blocks gives entropy $(1-o(1))n\ln2$. In particular one orbit achieves the full leading term from the [many-root experiment](signed-sums-on-shifted-intervals-and-distinct-conjugate-orbits.md#using-one-multiplier-per-site), at a cost of extending the range to $sn$. The length is asymptotically minimal. The embedding count at any shorter range $m$ gives log support at most $mH+O(d\ln(2n))$ for $n$ ordinary powers in that range.

### Separating selected blocks

Write $`B_i`$ for the bits. At the unit let $`U_a=\sum_{i:c(i)=a} B_i\alpha^i`$. Conditional on the partition these variables are independent. With probability tending to one each has entropy $(1+o(1))M$. Indeed the marginal positions in a class are a uniform subset of size $(1+o(1))M/\ln2$. Apply the [sampling theorem (3)](the-rank-of-translated-polynomial-spaces-and-entropy-of-paired-bits.md#the-sampling-theorem) with alphabet $`\{0,1\}`$. At each fixed positive tolerance times $M$ its failure probability is exponentially small in $M$, whereas $\ln s\le\ln n=o(M)$. A union bound and decreasing the tolerance sufficiently slowly give the simultaneous assertion.

For the rest of the proof fix a partition with this property. The native blocks $D=C^\top U$ have the scalar total

~~~math
                        T=\sum_{j=0}^{s-1}\alpha^{jn}D_j .
~~~

Its reduction preserves all equalities exactly, since a difference has absolute norm at most $e^{sM}(2nE)^d\lt p$. Here $sM\le n\ln2-M$ explains the subtraction of one in the definition of $s$.

Choose $l$ block indices determining all of $D$, using $l$ independent columns of $C$. Their joint entropy is at least $(1-o(1))lM$ by conditioning on all but $l$ independent input rows of that minor. Their joint log support is at most $l(M+O(d\ln(6nE)))$ by the embedding count. We need to charge the ambiguity of only these $l$ blocks upon observing $T$.

Fix a reference tuple in any fiber of $T$ and write $`\Delta D_j`$ for the differences of the blocks. For each cut at $hn$ the carry is

~~~math
       L_h=\sum_{j\lt h}\alpha^{(j-h)n}\Delta D_j
                   =-\sum_{j\ge h}\alpha^{(j-h)n}\Delta D_j .
~~~

This belongs to $\mathcal O$ since $\alpha$ is a unit. At each embedding use the left representation for $`|\sigma\alpha|\ge1`$ and the right one otherwise. Every conjugate is bounded by $2nE$, so each carry has $\exp(O(d\ln(6nE)))$ possibilities by the same box count. The identity $`\Delta D_j=\alpha^n L_{j+1}-L_j`$ shows that two carries determine each selected block difference. Therefore the total ambiguity costs at most $O(ld\ln(6nE))=o(lM)$ in entropy, proving (2).

This argument also gives a deterministic support version. Take $s$ replaced by $`r\le u_0/H`$ with $\mathbb Q(\alpha^r)=\mathbb Q(\alpha)$, and color by the residue modulo $r$. For every corresponding matrix of rank $l\ge1$, the log support is $(1+o(1))lM$. Simply use independent uniform values on the distinct native supports $`Y_i`$ from the first part for the entropy lower bound. The support of the scalar output is unchanged.

## Arbitrary displacements of the color classes

The uniform partition used for (2) also allows arbitrary offsets of the individual classes, with a precise penalty for overlap. Simultaneously for each nonempty subset $I$ of colors and all integer choices $`0\le t_a\le(s-1)n`$ for $a\in I$, set

~~~math
        U=\bigcup_{a\in I}[t_a,t_a+n),\qquad
        Z_t=\sum_{i:c(i)\in I}B_i x^{i+t_{c(i)}} .
~~~

With probability tending to one over the partition,

~~~math
       \boxed{\displaystyle
        \mathsf H(Z_t)=(1+o(1))H|U|,\qquad
        \ln|\mathop{\mathrm{supp}} Z_t|=(1+o(1))H|U|.}                 \tag{3}
~~~

The same estimates apply with arbitrary prescribed signs by complementing bits. All powers lie in $[0,sn)$, so scalar reduction again preserves the partition. The upper bound follows by counting each connected component of $U$ separately by the embedding estimate. Each component has length at least $n$, so the total error is at most $`O((|U|/n)d\ln(2n))=o(H|U|)`$.

For the lower bound fix a small $\epsilon\gt0$. With probability tending to one, in every class and on every subinterval of $[0,n)$ of length $m\ge\epsilon n$, the native entropy of the bits there is at least $(1-\epsilon)mH$. In fact the hypergeometric class count has mean $(1+o(1))mH/\ln2$ and deviates by a fixed relative tolerance with probability exponentially small in $mH$. Given the count its sites form a uniform subset of that interval. Translate the interval and use the sampling theorem at width $m$. To see uniformity, one can take just the first $\lfloor(1-\epsilon/2)mH/\ln2\rfloor$ sites of a uniform ordering of the subset when available. Their expected entropy is $(1-\epsilon/2+o(1))mH$ uniformly by the theorem along all sequences of such $m$. The bounded differences argument for sampling without replacement gives exponential concentration with an absolute bound on each swap, since changing one site changes entropy by at most $\ln2$. The number of classes and intervals is polynomial in $n$, and $\ln n=o(M)$.

Cover $U$ by a minimal subfamily of the intervals, deleting redundant ones. It has multiplicity at most two since among three overlapping intervals of equal length the outer two cover the middle one. Split the union into disjoint pieces, each belonging to one class of this subfamily, by assigning every position to the first covering interval in order of left endpoints. There are at most $`2|U|/n`$ pieces. Discard those shorter than $\epsilon n$, losing at most $`2\epsilon |U|`$ positions of the union. Retain solely the bits from each assigned class on the remaining pieces. The sum entropy can only decrease in this operation.

The readings on these disjoint pieces, before adding, are independent and have joint entropy at least $`(1-\epsilon)(1-2\epsilon)H|U|`$. The carry argument from (2) applies to any cut in the exponent list. For each piece the two endpoint carries determine the difference of its native reading from a reference in the fiber, now with the piece length in place of $n$ in that identity. Thus adding the pieces costs $`O((|U|/n)d\ln(2n))`$ in entropy. Taking $\epsilon$ slowly to zero proves (3).

In particular at zero displacement the same typical partition has entropy only $(1+o(1))M$ even when all colors are used. Recovering a uniform positive rate on the first $n$ consecutive powers remains open.

## The formula for every list of residues

There is a more general version of (1) which also treats arbitrary shifts and combinations of shifts inside the first $n$ powers. Use the hypotheses of (1) on $r$ and $\alpha$. Take **any** nonzero list $`\lambda\in\mathbb F_p^r`$, and write $T(\lambda)$ for the same maximum over translates of independent sums $`\sum_i\lambda_i V`$ in $\Sigma$. Let $K=\mathbb Q(\alpha)$, with full ring of integers $`\mathcal O_K`$. Fix a prime $\mathfrak p$ above the reduction map $`\mathbb Z[\alpha]\to\mathbb F_p`$. If necessary view the prime field inside the residue field of $\mathfrak p$.

For an integral vector $`a\in\mathcal O_K^r`$ whose reduction at $\mathfrak p$ represents $[\lambda]$, define

~~~math
        \mathfrak a=\sum_i a_i\mathcal O_K,\qquad
        h(a)=\sum_{\sigma:K\to\mathbb C}\ln\max_i|\sigma a_i|
                                -\ln N\mathfrak a .
~~~

This height is unchanged by common rescaling in $K^\times$, by the norm formula for principal fractional ideals. It is nonnegative since any nonzero entry generates an ideal contained in $\mathfrak a$. Let $`h_{\mathfrak p}(\lambda)`$ be the infimum over the indicated integral lifts. These exist already over the rational integers. Then

~~~math
 \boxed{\displaystyle
       \ln T(\lambda)=(M-h_{\mathfrak p}(\lambda))_+
                                     +O(rd\ln(2n)).}                 \tag{4}
~~~

If $T(\lambda)\gt1$ then $`h_{\mathfrak p}(\lambda)\le M+d\ln n`$ and there is exactly one projective lift of height at most $2M$. This recovers (1) since a primitive rational integer vector has height $d\ln A$. In particular for $`\lambda_i=x^{t_i}`$ with $`0\le t_i\le n`$ we have

~~~math
          \ln T(\lambda)=
           H\big(n-\max_i t_i+\min_i t_i\big)+O(rd\ln(2n)).
~~~

Indeed $`\alpha^{t_i}`$ are units, and the positive and negative log moduli of $\alpha$ each have total absolute mass $H$. Here the cost is the span of the shifts, even for a large number of intervening shifts.

### Uniqueness and the upper estimate

Suppose two integral lifts $a,b$ have heights at most $2M$. Each cross difference $`a_i b_j-a_j b_i`$ lies in $\mathfrak a\mathfrak b$ and vanishes at $\mathfrak p$. Neither ideal is contained in $\mathfrak p$, since each list has nonzero reduction. A nonzero cross difference would have absolute norm at least $p N\mathfrak a N\mathfrak b$, whereas the archimedean bound is

~~~math
                2^d e^{h(a)+h(b)}N\mathfrak a N\mathfrak b
                       \lt p N\mathfrak a N\mathfrak b .
~~~

Thus the vectors are proportional.

For an admissible set $V$ of size at least two, fix $`v_0`$ and take the native differences $`D_i(v)`$ as in (1). For each $`v\ne v_0`$ this is a lift of height at most $M+d\ln n$, which is less than $2M$. Hence all such lists are multiples of one lift $a$, attaining the infimum. Their scalar factors $t$ are distinct for distinct $v$ and lie in $\mathfrak a^{-1}$, including $t=0$ at $`v_0`$. They satisfy

~~~math
          |\sigma t|\le n\,\frac{\max(1,|\sigma\alpha|)^n}
                                    {\max_i|\sigma a_i|}.
~~~

The product of the right sides is $n^d e^{M-h(a)}/N\mathfrak a$. Every nonzero difference of factors has absolute norm at least $1/N\mathfrak a$ since multiplying its principal ideal by $\mathfrak a$ gives an integral ideal. Repeat the box count in (1) with $U=\max(1,n e^{(M-h(a))/d})$. The number of factors is at most $(8U)^d$, proving the upper bound with error $O(d\ln(2n))$.

### Projecting along the list of multipliers

For the lower bound take any lift $a$ and again use the native classes $`Y_i`$. Embed $K$ in $`K_{\mathbb R}=\mathbb R^{r_1}\times\mathbb C^{r_2}`$ using one embedding per complex conjugate pair, with the ordinary Euclidean metric on complex coordinates. Here $`r_1+2r_2=d`$. Scale at each place $\sigma$ by $`1/R_\sigma`$ with $`R_\sigma=\max(1,|\sigma\alpha|)^n`$, applying the same scaling to all $r$ entries. Denote the resulting lattice from $`\mathcal O_K^r`$ by $\Lambda$. Project orthogonally off the real subspace $W$ corresponding to $`K_{\mathbb R}a`$, of dimension $d$. Denote this projection by $P$.

Write $\Delta$ for the covolume of $`\mathcal O_K`$ in this metric. The scaled lattice has covolume $\Delta^r e^{-rM}$. Its intersection with $W$ is precisely the scaled image of $\mathfrak a^{-1}a$. Indeed an integral vector in $W$ is proportional over $K$ to $a$ by dividing one nonzero coordinate, and the integrality condition on the factor is exactly membership in $\mathfrak a^{-1}$. Thus the intersection has covolume

~~~math
     \frac{\Delta}{N\mathfrak a}\, e^{-M}
        \prod_{\sigma:K\to\mathbb C}
                \left(\sum_i|\sigma a_i|^2\right)^{1/2}.
~~~

Here the product includes both conjugates, giving the square of the length factor at a complex place. The ideal covolume follows from the definition of ideal norm for integral ideals and clearing a denominator for fractional ideals. Completing a basis of the intersection gives a lattice $P\Lambda$ of dimension $D=(r-1)d$ with

~~~math
   \det P\Lambda\ \ge
      \ \Delta^{r-1}e^{-(r-1)M-h(a)}r^{-d/2}.
~~~

For $r=1$ the lower bound is immediate, so suppose $r\ge2$. Each scaled tuple of readings has norm at most $n\sqrt{rd}$. We can cover the projected space to radius at most $D\sqrt d$ with $P\Lambda$. Indeed the first $d$ powers in each coordinate span before projection, and their scaled lengths are at most $\sqrt d$ since $d\le n$. Select $D$ independent projections and round in this basis. Therefore centered Voronoi cells of the projected lattice at the projected tuples fit in a ball of radius $n\sqrt{rd}+D\sqrt d$. They have disjoint interiors. Since $r,d\le n$, the volume of this ball is at most $\exp(O(rd\ln(2n)))$ by enclosing it in a cube. Also $\Delta\ge2^{-d/2}$ by the integral discriminant formula. Thus the number of distinct projections is at most

~~~math
             \exp\big((r-1)M+h(a)+O(rd\ln(2n))\big).
~~~

There are at least $`\exp(rM-ru_0)`$ tuples. In a largest fiber of the projection, relative to a reference tuple all differences equal $ta$ with $t\in\mathfrak a^{-1}$. At $\mathfrak p$ one entry of $a$ is a unit, so the factors can be reduced there. Writing the reduction of $a$ as $c\lambda$ with $c\ne0$, each reduced $ct$ lies in the prime field by reading that entry of the tuple difference. These reduced scalars are distinct since the chosen nonzero entry distinguishes the tuples and native binary readings reduce injectively. Independent choices on the separate residue classes now give $\ln T(\lambda)\ge M-h(a)-O(rd\ln(2n))$. Taking the infimum of the heights proves (4).
