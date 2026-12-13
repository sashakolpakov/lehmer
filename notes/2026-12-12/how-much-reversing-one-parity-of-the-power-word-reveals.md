# How much reversing one parity of the power word reveals

Let $F(U)=\sum_{i<n}U_i x^i$ at a nonzero multiplier in the prime field, and $Y=|S_n(x)|$ for its number of binary endpoints. In the case where full digit reversal preserves every collision, one can measure what happens upon reversing only half the positions. The resulting estimates quantify how many dyadic scales must reveal information if the ordinary support grows slowly, and how much one reversal reveals at reciprocal units.

## A bound on the ordinary support from approximate symmetries

First take $N=2^r$ positions, $r\ge2$, and $`\mathop{\mathrm{ord}}_p(x)>2N`$. Let $R$ reverse them all. For $0\le j\le r-2$, put $e=2^j$. In each of the $e$ lanes of positions congruent modulo $e$, the permutation $E_j$ reverses the even-indexed entries of that lane and fixes its odd-indexed entries. Denote the conditional entropy $H(F(\pi U)\mid F(U))$ in nats by $D(\pi)$, for the uniform binary word $U$. Choose any $s$ of the scales and list their costs in increasing order, $d_1\le\cdots\le d_s$. Then

```math
 \frac{\ln Y}{2^{s+1}}+
 (1-2^{-s-1})D(R)+\sum_{a=1}^{s}2^{-a}d_a\ \ge\ \ln 2 .                \tag{1}
```

For a reversal-preserving partition $D(R)=0$. Fix $0<\epsilon<1$ and let $K$ be the number of scales with $D(E_j)>(1-\epsilon)\ln2$. Taking the other $r-1-K$ scales gives $\ln Y\ge\epsilon 2^{-K}N\ln2$. Thus if only a bounded number of scales reveal more than the stated fraction of one bit, the ordinary support grows exponentially in the width. Conversely, a sequence with $\ln Y=o(N)$ needs at least $\log_2(\epsilon N\ln2/\ln Y)$ such scales. Exact preservation at all scales forces $Y=2^N$. For the natural width $n=\lfloor\log_2p\rfloor$ one may always use $N=2^{\lfloor\log_2 n\rfloor}>n/2$. A signed return on the prefix lifts by zero padding, and reversal of that prefix has the same vanishing test as full reversal followed by a nonzero rescaling. This gives the same conclusions on the prefix, whose support lies in the original support.

On the binary digits of the **site index**, $R$ flips all digits. The involution $E_j$ flips every digit strictly above $j$ if the digit at $j$ is zero. Its conjugate $E_j R E_j$ therefore flips just the digits from zero through $j$, independently of the index. Together with $R$ these $s$ prefix flips form independent generators of a translation subgroup of size $L=2^{s+1}$. Its orbit $C$ at index zero consists of the indices that are constant on each of the $s+1$ contiguous blocks of binary digits separated by the chosen cutoffs. All the permutations just used preserve $C$ and its complement.

Restrict the fair bits to the sites in $C$. The endpoint input bits there can all be recovered from the $L$ readings at the subgroup translations. For each block $B$ of exponent digits set $u_B=\sum_{j\in B}2^j$. The linear system on the $L$ original bits is the tensor product, up to ordering, of the two-by-two matrices with diagonal $1$ and off-diagonal $x^{u_B}$. Each determinant is nonzero since $0<2u_B<2N$. Consequently those readings have joint entropy exactly $L\ln2$.

For any permutation in use the conditional entropy on $C$ is at most its full-word cost, by conditioning on all bits outside $C$, independent of the other bits. For the fair word on $C$, the costs obey the triangle inequality under composition by the entropy chain rule and invariance of the input law. Thus each prefix flip has cost at most $2d_a+D(R)$. List the $L$ elements of the subgroup in a reflected Gray path with $R$ the fastest coordinate and the prefix flips in order of increasing cost. The first coordinate flips $L/2$ times, and the flip of cost at most $2d_a+D(R)$ occurs $L/2^{a+1}$ times. At each step the conditional entropy of the next reading given the previous one is the flip cost on $C$, since the subgroup is abelian and preserves the input law. The initial entropy is at most $\ln Y$. Summing and dividing by $L$ proves (1).

If $R,E_0,\ldots,E_{k-1}$ preserve the partition, every collision splits separately by residues modulo $2^k$. Indeed the group contains the individual index-digit flips at positions $0,\ldots,k-1$. Apply these flips to a signed return and collect its coefficients by residues. The same tensor matrix on these low digits forces every lane sum to vanish. Conversely, if the partition splits this way and $R$ preserves it, each finer lane has reversal-preserving returns by restricting $R$ to words on that lane, then translating the resulting lane. A coarser $E_j$, $j<k$, permutes these finer lanes and either reverses or preserves the order within each whole lane. It therefore preserves the partition. This gives an exact criterion at every dyadic level.

The conditional costs of arbitrary binary translations of the index have another constraint. For $g\in\mathbb F_2^r$ write $\tau_g(i)=i\mathbin{\mathrm{xor}}g$. The full $N$-row matrix of their readings is the invertible tensor matrix above, this time on all singleton exponent digits. Any chosen $T$ of its rows has rank $|T|$. Condition on all input bits outside $|T|$ independent columns. The joint readings on those rows determine the remaining fair bits, so their entropy is at least $|T|\ln2$. On the other hand their entropy is at most $\ln Y+\sum_{g\in T}D(\tau_g)$ by conditioning on $F$. Taking the rows of positive gain gives

```math
               \ln Y\ \ge\sum_{g\in\mathbb F_2^r}(\ln2-D(\tau_g))_+ .
```

In particular a subgroup of $k$ translations preserving the collision partition gives at least $2^k$ ordinary endpoints.

## Independent packets on the same dyadic orbit

Keep $D(R)=0$. For $b=2^t$ with $1\le t<r$, let $H_b$ be the Shannon entropy of the ordinary sum of $b$ fair bits at $x$. Choose $s$ scales from $t-1,\ldots,r-2$. With their costs $d_a$ arranged as above,

```math
      H_b\le 2^{-s}\ln Y+2\sum_{a=1}^s2^{-a}d_a .                      \tag{4}
```

Use the suffix translations $(E_j R E_j)R$, each costing at most $2D(E_j)$. Their translations preserve the lowest $t$ exponent digits and span a group of size $2^s$. Act on the packet of sites $0,\ldots,b-1$. Its translates are disjoint copies with the same low digits. They have independently chosen $b$-bit words and hence independent endpoints with entropy $H_b$ per packet. For each of the $s$ higher blocks of exponent digits, a translate has all zeroes or all ones on that block. Digits between the packet and the lowest such block can be fixed at zero. The tensor system in the preceding proof therefore recovers all $2^s$ packet endpoints. Bounding the entropy of the resulting Gray path as before proves (4).

Write $h=(\ln Y)/N$ and assume $N$ lies between half the natural width and the natural width. There are $r-t$ available scales. If $K_b$ of them have $D(E_j)>H_b/4$, use all the others in (4) to get

```math
                       2^{K_b}\ge H_b/(2 b h).                         \tag{5}
```

In particular when $h\to0$, both the number of scales and the amount of conditional information at each of them can diverge together. There is an elementary form requiring only estimates in the prime cycle. The fair collision probability at $b$ sites is a Fourier average of $\prod_{i<b}\cos^2(\pi a x^i/p)$. Hölder and permutation of the frequencies bound this by the average of $\cos^{2b}(\pi a/p)$, which is $4^{-b}\binom{2b}{b}$ since $p>b$. Thus $H_b\ge (\ln b)/2-O(1)$. Taking the dyadic $b$ immediately below $h^{-1/2}$ proves that at least $(1/2-o(1))\log_2(1/h)$ scales have conditional entropy at least $(1/16-o(1))\ln(1/h)$. The singletons give $Y\ge N$ at the orders here, so this packet fits.

There is a stronger form from the all-prime binary atom bound, which gives $H_b\gg b(\ln\ln b/\ln b)^3$ whenever $b\le N$ and the order exceeds $2N$. The same bound at $N$ shows $h\gg(\ln\ln N/\ln N)^3$. Take the dyadic $b$ immediately below $\exp(h^{-1/6})$; the latter is $o(N)$ by this bound. For small $h$ we have $H_b/b\gg h^{1/2}(\ln(1/h))^3$. Equation (5) now gives at least $(1/2-o(1))\log_2(1/h)$ distinct scales each with conditional entropy at least $\exp[(1-o(1))h^{-1/6}]$ nats. All these conditional entropies are measured with the original unrestricted fair bits. [Uniform lower bound on each ordinary atom exponent](../../solved-conjectures/research/lehmer-mahler-measure/lifting-small-geometric-binary-fibers-at-every-prime.md)

## What a single reversal contributes

For any even width $N=2m$ let $E$ reverse just the even-indexed positions, let $O$ reverse just the odd ones, and put $A=|S_m(x^2)|$. Suppose $R$ preserves the partition and $x^2\ne1$. The number $J$ of distinct pairs $(F,F\circ E)$ and the largest number $L_0$ of different second readings in a single forward fiber satisfy

```math
                     J\ge A^{3/2},\qquad L_0\ge A/\sqrt{Y}.                 \tag{2}
```

Write $F=a+xb$ for the two lane sums, choose $a,b$ independently uniformly on their common support, and take one representative per sum. Reversal within a lane is well-defined on these endpoints by the zero-padding argument. It acts as an involution there, so this input law on endpoints is preserved by $E,O,R$. The original reading and the one after $EO$ jointly recover $(a,b)$. Indeed applying full reversal to the latter is determined by that reading and gives $b+xa$. The matrix of this and $a+xb$ has nonzero determinant. In particular $H(F,F\circ EO)=2\ln A$. Since $R$ interchanges $E$ and $O$ by conjugation and acts by a bijection on the output of $F$, their conditional costs agree. The chain rule through $E$ bounds $2\ln A-H(F)$ by twice $H(F\circ E\mid F)$. Also $H(F)\ge\ln A$ by conditioning on $b$, and $H(F)\le\ln Y$. The joint entropy lower bound $H(F,F\circ E)\ge\ln A+H(F)/2$ and the conditional estimate give (2). At odd width leave the last bit fixed and apply (2) on the preceding even prefix.

## Reciprocal units and the size of this gain

Let $\alpha$ be a nontorsion reciprocal unit of degree $d$, put $H=\ln M(\alpha)$, and first assume $\mathbb Q(\alpha)=\mathbb Q(\alpha^2)$. Then $z=\alpha^2$ has logarithmic measure $2H$. At width $N=2m$ for ordinary fair bits let $H_\infty(F,F\circ E)$ be the negative logarithm of the largest joint atom. With $`I(t)=v\mathop{\mathrm{arctanh}}v-t`$, $v=\sqrt{1-e^{-2t}}$, one has

```math
 N[I(2H)-H/2]-O(d\ln(2N))
       \ \le\ H_\infty(F,F\circ E)\ \le\ \ln J
       \ \le\ (3N/2)H+O(d\ln(2N)).                                     \tag{3}
```

The relative error in the leading coefficient tends to zero when $H\to0$ and $d\ln(2N)=o(NH)$, because $I(t)=t+O(t^2)$. In this regime one partial reversal gives $(3/2+o(1))NH$ as the joint log support and as the negative log of the largest joint atom.

For the proof let $`*`$ take $\alpha$ to $\alpha^{-1}$ in its field. At the even lane endpoint $a$ the reversed endpoint is $`z^{m-1}a^*`$. Thus the difference of the two full readings, after multiplying by $\alpha^{1-m}$, lies in the anti-invariant subspace as $`u-u^*`$, where $u=\alpha^{1-m}a$ is integral. At an embedding sending $\alpha$ to $w$ write $B_w=\max(|w|,|w|^{-1})^{m-1}$. The coordinates of $u$ are bounded in magnitude by $mB_w$. The product of all $B_w$ over embeddings is $e^{2(m-1)H}$. Scale each real Minkowski coordinate at $w$ by $e^{2(m-1)H/d}/B_w$. These factors have product one with the embedding multiplicities. The norm of every nonzero integral difference shows that its rescaled Euclidean length is at least $\sqrt d$ by the arithmetic-geometric mean inequality. The scales commute with $`*`$ because $B_w=B_{1/w}$.

The difference $`u-u^*`$ occupies a $d/2$-dimensional real subspace in a ball of radius $`2m\sqrt d\, e^{2(m-1)H/d}`$. Disjoint-ball packing bounds its number of values by $e^{(m-1)H}(1+4m)^{d/2}$. In one fiber of that difference the values of $u$ lie in an affine translate of the fixed subspace, also of dimension $d/2$. The same bound applies there by projection of the ball center. For fixed $F$ each $a$ determines $b$. The independent fair lane endpoints each have largest atom at most $e^{-m I(2H)}$. Multiplying their maximal masses and the fiber bound gives the first inequality of (3). The ordinary support has at most $e^{(N-1)H}(1+2N)^d$ values by the same packing with bounds $N\max(1,|w|)^{N-1}$ in the full space. Multiplying by the difference count gives the last inequality. [Finite maximal atom estimate](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber) · [Packing on any affine subspace](how-many-colors-the-binary-trace-graph-at-a-salem-number-needs.md#one-integer-trace-detects-the-mahler-gap-in-every-reciprocal-signature)

If $\mathbb Q(\alpha)$ has degree two over $\mathbb Q(\alpha^2)$, the original reading determines $(a,b)$ separately. Each lane reverses within its own reciprocal field, so $E$ preserves every collision and $J=Y$. To cover all reciprocal units, take the largest dyadic $e$ with $[\mathbb Q(\alpha):\mathbb Q(\alpha^e)]=e$. Such $e$ exists since the degree is at most $d$. Every step in a dyadic power tower has degree one or two, so $\beta=\alpha^e$ generates the same field as $\beta^2$. Its log measure is $H$ by the height identity. Separate the original positions into the $e$ independent lanes over that field. On each lane perform the even-position reversal on the longest even prefix and leave a possible last bit fixed. This gives a single permutation on the original positions. Lane supports multiply across residue classes in each coordinate. The largest joint atom is bounded above by the product of the even-prefix bounds because adding independent tail bits cannot increase it. For the upper support bound each leftover bit costs at most a factor two. Summing (3) with native degree $d/e$ gives the same leading bounds and $O(d\ln(2N))$ error for bounded $H$ and $N\ge 2e$. At any reducing mark the full binary partition, hence every joint count for permutations, agrees with the native one whenever $d\ln N+(N-1)H<\ln p$. Indeed every nonzero native signed difference then has nonzero integer norm of magnitude below $p$.

For each fixed Salem number $1<\lambda\le\sqrt2$, the exact joint support exponent is $3\ln\lambda/2$. The field generated by $\lambda^2$ contains $\lambda$, since a degree-two drop would give the second expanding conjugate $-\lambda$. The positive powers of $z=\lambda^2\le2$ have consecutive subset-sum gaps at most one, by induction upon adjoining the next power. Their range from zero to $(z^m-1)/(z-1)$ therefore gives at least $z^m$ distinct endpoints. Equation (2) yields $J\ge\lambda^{3m}$, and (3) gives the matching exponential upper bound. This also applies at the natural prime width along every sufficiently large reduction of each fixed such $\lambda$.

At the two marked roots of Lehmer's degree-ten Salem polynomial at the 6144-bit prime of RFC 3526, the natural width is 6143. Reverse all the **odd-indexed** positions and keep every even position fixed. On the first 6142 positions this gives the same counts and cost as reversing the even lane by conjugation by full reversal. Equation (2) gives more than $2^{2157}$ distinct reading pairs and, within one ordinary fiber, more than $2^{651}$ different second values. All these witnesses keep the last bit zero. At all four marked square roots of the same two field elements the identical permutation preserves every collision with all 6143 bits free. Indeed the full reading in the quadratic extension determines the distinct even and odd endpoints, and the entire odd lane has been reversed. In both cases the native norm bound transfers the full partition at this prime. [RFC 3526, group 17](https://www.rfc-editor.org/rfc/rfc3526.html#section-6) · [Field degrees and root certificates](verify_rfc6144_lehmer_radical.py) · [Exact finite checks](verify_partial_lane_reversals.py)

## A second dyadic scale with twice the support exponent

For every reciprocal nontorsion $\alpha$ one can choose a single dyadic lane reversal giving an even stronger joint count. Take dyadic $k=4e$ satisfying $[K:\mathbb Q(\alpha^k)]=e$, $K=\mathbb Q(\alpha)$. Start at $k=4$ and replace $k$ by $4[K:\mathbb Q(\alpha^k)]$. Each term divides the next by the tower law, and all are at most $4d$. The sequence stabilizes. On the first $N'=km$ positions, $m=\lfloor N/k\rfloor$, perform $E_j$ with $2^j=2e$, leaving the last $N-N'$ positions fixed. Thus the first $2e$ lanes modulo $k$ reverse and the other $2e$ remain fixed. Denote the new reading by $G$.

Put $L=\mathbb Q(\beta)$ for $\beta=\alpha^k$ and let $L^+$ be its subfield fixed by inversion. Then $[K:L^+]=2e$ and $\ln M(\beta)=4H$. For the independent fair bits of the entire original word one has, at $N\ge k$,

```math
 -\ln\max_{u,v}\Pr(F=u,G=v)
    \ge N'\,[\tfrac34 I(4H)-H]-d\ln(1+2m).                             \tag{6}
```

Indeed write $a_i$ for the $m$-site ordinary endpoint at $\beta$ in lane $i$. The quantities $`a_i-\beta^{m-1}a_i^*`$ all lie in the same one-dimensional $L^+$-subspace of $L$, since the quotient of two nonzero such elements is fixed by inversion. Their weighted sum over the affected lanes is $F-G$. The scalars $1,\alpha,\ldots,\alpha^{2e-1}$ are independent over $L^+$, so this observation determines the $2e$ quantities separately. Given one such quantity the allowed $a_i$ lie in an affine rational subspace of dimension $[L:\mathbb Q]/2$: the twisted inversion $`v\mapsto\beta^{m-1}v^*`$ is an involution and both eigenspaces are lines over $L^+$. For instance $1+\beta^{m-1}$ is a nonzero fixed vector and multiplication by $\beta-\beta^{-1}$ switches the signs of its eigenvectors. The full-space packing estimate on the $m$-site list at $\beta$, restricted to that affine subspace, bounds its number of endpoints by

```math
                 B_m=(1+2m)^{d/(2e)}\exp[2(m-1)H].
```

Each affected projection therefore has maximal atom at most $B_m e^{-m I(4H)}$. On specifying all affected bits and all fixed bits except those in lanes $2e,\ldots,3e-1$, the remaining $e$ endpoints are determined separately by $F$, since their coefficients are independent over $L$. Their maximal joint atom is at most $e^{-em I(4H)}$. Multiplying these conditional bounds using independence of the lanes proves (6), also for arbitrary fixed tail bits, hence for the free tail. The support of $(F,G)$ has at most $Y^2$ values because $G$ permutes the original bits. In the regime $H\to0$ and $d\ln(2N)=o(NH)$ this gives

```math
 H(G\mid F)=(1+o(1))NH,\qquad
 -\ln\max_{u,v}\Pr(F=u,G=v)=(2+o(1))NH .
```

In particular a member of the single dyadic family recovers one more full leading ordinary entropy at these marks. At dyadic $N$ the tail disappears once $N\ge k$. The same conclusions apply to reductions under the norm condition following (3).

For each fixed Salem number $1<\lambda\le2^{1/4}$ one may take $e=1$ here. Every positive integral power of a Salem number generates its field: all conjugates above its given expanding real power would have common absolute value $\lambda$, and there is only one expanding conjugate. At the three selected lanes in the proof use distinct endpoint representatives. With $A=|S_m(\lambda^4)|\ge\lambda^{4m}$, the two affected projections give at least $(A/B_m)^2$ choices, and for each attainable difference these can be completed to at least $A$ distinct first outputs by varying a fixed lane. Hence the number of joint pairs is at least

```math
                      A^3/B_m^2
                      \ge\lambda^{8m+4}/(1+2m)^d .
```

Together with the upper bound $Y^2$, this proves the exact limiting exponent $2\ln\lambda$ per original site for this single second-scale permutation. The first-scale exponent was $3\ln\lambda/2$. At the two Lehmer marks of the 6144-bit prime the complete prefix has $4m=6140$ positions. It gives more than $2^{2761}$ joint pairs. Dividing by its upper bound $(1+8m)^{10}\lambda^{4m-1}$ on first endpoints gives more than $2^{1187}$ different second readings within one forward fiber, using all three remaining bits equal to zero. [Exact margins](verify_partial_lane_reversals.py)

Reversing the complementary $2e$ lanes instead gives a third reading $G'$. Now the three readings reveal both sets of $2e$ twisted anti-invariant projections separately, since the coefficients of the second set are just a common multiple of the first basis. Fix all endpoints in one set. Among the other $2e$ lanes, differences of endpoints with the prescribed projections belong to the common $L^+$-line defined by $`a=\beta^{m-1}a^*`$. Their weighted sum in $F$ uniquely determines them by the same basis independence. Thus one complete triple fiber contains at most $B_m^{2e}$ endpoint tuples, and all $4e$ individual endpoints have maximal atom at most $e^{-m I(4H)}$. It follows that

```math
 -\ln\max_{u,v,w}\Pr(F=u,G=v,G'=w)
       \ge N'[I(4H)-H]-d\ln(1+2m).
```

The upper support is $Y^3$, so both the maximal-atom exponent and the log support are $(3+o(1))NH$ in the same uniform small-measure range. The reading after both permutations is exactly $G+G'-F$. At the fixed Salem numbers above the fiber count gives at least $A^4/B_m^2$ distinct triples, hence exact support exponent $3\ln\lambda$. For the two degree-ten Lehmer marks the lower bound exceeds $2^{4199}$ distinct triples on the same 6140-site prefix.

The bounds identify a necessary pattern of symmetry breaking for subexponential ordinary support. A uniform positive exponent at the marks exhibiting that pattern remains open.
