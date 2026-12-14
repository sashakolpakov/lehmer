# Which short signed relations suffice for the cyclic subset-sum bound?

At an odd prime $p$, let $a=\lfloor\log_2\lceil\log_2 p\rceil\rfloor$ and take $x$ of multiplicative order at least $\lceil\log_2 p\rceil$. Let $b$ be the largest number of positions one can keep in $1,x,\ldots,x^{a-1}$ with all subset sums distinct. The question asks whether $b/a$ has an absolute positive lower bound. A single prescribed divisor at each width suffices directly in the cyclic group. A stronger sparse test at the end bounds how many terms and how much span a relevant collision needs.

## One divisor directly in the cyclic group

Set $j=\lfloor a^{1/3}\rfloor$ and prescribe the monic integer polynomial

```math
 B_a(T)=\mathop{\mathrm{lcm}}\big((T-1)^j,\ T^r-1\ (1\le r\le j)\big).
```

Let $m$ be the largest size of a selection that avoids every nonzero signed word $F$ on its positions satisfying both $F(x)=0$ in the original cyclic problem and $B_a\mid F$ in $\mathbb Z[T]$. Define $t_a=2j^2\ln(2a)$. At every eligible input,

```math
                b\le m,\qquad b\ge \frac m2-\sqrt{\frac{m t_a}{2}}.             \tag{A}
```

Consequently a single fixed positive percentage for this one prescribed divisibility condition gives a positive percentage for genuine dissociation. The polynomial can vary with the width, while the percentage has to work across all widths. More explicitly, if $m\ge\eta a$ for fixed $\eta>0$, then $b/a\ge\eta/2-o(1)$, uniformly in the prime and multiplier. This estimate works for arbitrary lists of elements of an abelian group when signed evaluation is interpreted as the signed sum of the listed elements.

To prove it, give each subset two kinds of integer records. For each $r\le j$, record its histogram of positions modulo $r$. For $1\le u<j$, record the sum of $\binom iu$ on its positions $i$. The histogram of a difference gives its remainder modulo $T^r-1$. Its moment of order $u$ is the coefficient of $(T-1)^u$ in its expansion at one. The zero-order moment is the cardinality, already recorded. Thus two subsets have identical records exactly when $B_a$ divides their signed difference. The histograms have at most $(a+1)^{j(j+1)/2}$ possible values together. Each moment has at most $1+a^{u+1}$ possible values. Taking logs gives a total at most $t_a=o(a)$.

On a passing selection the endpoint and the record together identify each of the $2^m$ subsets. In particular the number of endpoints is at least $2^m e^{-t_a}$. It is at most $\sum_{i\le b}\binom mi$ by the representative and shattering argument given below. If $b<m/2$, the binomial lower-tail inequality gives $2^{-m}\sum_{i\le b}\binom mi\le\exp(-2(m/2-b)^2/m)$, proving (A). For $b\ge m/2$ the conclusion is immediate. Every word still tested has at least $j$ terms of each sign: the first $s$ power sums of an $s$-element multiset determine it by Newton's identities, and the two supports are disjoint.

The same proof allows one finite collection of exhaustive classes at each width, with bounds $\eta_i$ for $m/a$. It suffices that $\inf_{a,i}\eta_i>0$. A fixed finite collection with fixed positive bounds meets this condition by taking its minimum. Finiteness separately at each width leaves that infimum to be proved.

## A sharp threshold on just two rows

There is also a version with an unconditional baseline and a single numerical surplus to prove. For each degree $d\ge2$, put $k=d(1+\lceil\log_2(2d)\rceil)^4$. Arrange the indices $0,\ldots,2k-1$ in two rows of $k$ columns, pairing $i$ with $i+k$. Fix a monic irreducible nontorsion unit polynomial $P$ of degree $d$ with $M(P)\le2$ and a root $\alpha$. Forbid only relations whose signed polynomial has the form

```math
           F(T)=(T^k-1)G(T),\qquad P B_k\mid G,\qquad
           \deg G\lt k,\qquad [T^i]G\in\{-1,0,1\},\qquad G\ne0.
```

In every column a forbidden relation uses both positions with opposite signs or uses neither. Let $m_2(P)$ be the largest number of positions that avoid all these supports. Keeping one position in every column always passes. In fact, if $m_1(P)$ is the largest selection passing the $B_k$ test in one row at $\alpha$, then $m_2(P)=k+m_1(P)$. Only doubly occupied columns can contribute to $G$, and singleton positions can fill every remaining column.

**A uniform positive bound in the cyclic problem is equivalent to the existence of $\epsilon>0$ such that $m_2(P)\ge(1+\epsilon)k$ for every such $P$ in every sufficiently large degree.** In particular there is no choice of the number of rows to optimize. To quantify this, with $H=\ln M(P)$ one has

```math
 \left(\frac{m_2(P)}k-1\right)\ln2
 \le H+\frac{d}{2k}\ln\big(4\pi e(k+d/12)\big)+\frac{t_k}{k}.              \tag{B}
```

Both error terms tend to zero uniformly in $P$. For a proof take fair independent binary choices on the maximum passing set in the first row. Their endpoint and their records identify the choices. The endpoint variance in each coordinate for a conjugate $z$ is at most $k\max(1,|z|)^{2(k-1)}$. The fundamental-cell entropy bound below, with $D\ge1$, therefore proves (B). Thus even a small fixed surplus yields a positive lower bound for $H$ in all sufficiently large degrees. The finitely many remaining degrees have a positive minimum among the eligible polynomials. Conversely, a positive lower bound for $H$ gives at least $ck$ genuinely dissociated first-row positions by the all-signature selection bound, and doubling just those columns realizes the required surplus. The lower bound $m_2(P)\ge k$ explains the threshold. Proving a uniform surplus remains open. [Every-prime equivalence](../2026-12-13/a-local-weighted-subset-test-on-arbitrarily-short-prime-power-prefixes.md) · [All-signature selection bound](../2026-12-13/how-many-original-power-positions-survive-deleting-disjoint-signed-returns.md)

The fourth power in the definition of $k$ gives a relative error estimate as well. The two errors in (B) are $O((\ln d)^{-3})$ and $O(k^{-1/3}\ln k)$. Both are $o(H)$ uniformly as $d\to\infty$, by Voutier's bound $H>\tfrac14(\ln\ln d/\ln d)^3$. At a positive Salem number $\alpha$ with $H=\ln\alpha$, the positions at spacing $\lceil\ln2/H\rceil$ have distinct subset sums since the powers at that spacing have ratio at least two. Doubling those columns gives $(m_2(P)-k)/k\ge1/\lceil\ln2/H\rceil$. Thus along any sequence of Salem numbers with $H\to0$ the combinatorial surplus satisfies
```math
                      \frac{(m_2(P)-k)\ln2}{kH}\longrightarrow1.
```
In every signature the all-signature selection estimate and (B) bound the normalized surplus above and below by absolute positive multiples of $H$ for $M(P)\le2$ as $d\to\infty$. [Voutier's degree bound](https://doi.org/10.4064/aa-74-1-81-95)

## One prescribed divisor per degree

Let $d\ge2$. Write $h(t)$ for the least power of two at least $t$. Define integers

```math
 L_d=1+\lceil\log_2(2d)\rceil,\qquad K_d=h(dL_d),\qquad W_d=K_dL_d,
 \qquad R(k)=\left\lfloor\sqrt{\frac{k}{1+\log_2 k}}\right\rfloor .
```

For a power of two $k$, let $C(k)$ be the monic least common multiple in $\mathbb Z[T]$ of $T^k-1$ and all $T^r-1$ with $1\le r\le R(k)$. For each monic irreducible nontorsion unit polynomial $P$ of degree $d$ and Mahler measure at most two, use the following finite test on the positions $0,\ldots,W_d-1$.

* Forbid the support of every nonzero polynomial $F$ with coefficients in $`\{-1,0,1\}`$, with at most $2K_d$ nonzero terms, such that $P C(K_d)$ divides $F$.
* Compute the largest fraction of positions one can choose without containing a forbidden support.

**The infimum of these fractions is positive if and only if the original cyclic subset-sum bound holds.** All the divisors in $C(K_d)$ and the entire window are fixed before $P$ is chosen. Each degree gives a finite test because $|[T^j]P|\le 2\binom dj$. The remaining problem is a lower bound independent of the degree.

## The entropy cost of recording residue counts

For $m$ selected positions in an interval of $n$ consecutive integers, take a uniform $k$-element subset, where $k\le m$ is a power of two. Record its histogram modulo $k$ and its histograms modulo every $r\le R(k)$. The $k$-histogram has at most $\binom{2k-1}{k}\le 4^k$ values. The other histograms together have at most $(k+1)^{R(k)(R(k)+1)/2}\le e^k$ values. Here $R(R+1)/2\le R^2$ and $\ln(k+1)\le1+\log_2 k$. The total record therefore takes at most $(4e)^k$ values.

Let $\alpha$ be a root of $P$, $`D=|\mathop{\mathrm{disc}}P|^{1/d}`$, $Q=\max(0,\ln(d/D))$ and $H=\ln M(P)$. Translate the interval to begin at zero, which rescales every endpoint by the same nonzero factor and preserves equality of histograms. Let $Z$ be the subset sum of the corresponding powers of $\alpha$. If $n\ge d$, its discrete entropy satisfies

```math
 \mathop{\mathrm{Ent}}(Z)\le(n-1)H+
 \frac d2\ln\left(\frac{4\pi e(k+d/12)}D\right).
```

Indeed, in a coordinate corresponding to a conjugate $z$, sampling without replacement gives variance at most $k\max(1,|z|)^{2(n-1)}$ even for an arbitrary set of $m$ sites. Adding independent uniform noise in a fundamental cell for the power basis adds at most $(d/12)\max(1,|z|)^{2(n-1)}$ to the variance. Distinct endpoints translate this cell disjointly up to boundaries. Its log volume is therefore the difference between the resulting differential entropy and $`\mathop{\mathrm{Ent}}(Z)`$, including when endpoints have unequal probabilities. Bounding each coordinate entropy by that of a Gaussian gives the inequality. [Variance and cell volume](how-long-the-shortest-return-can-be-at-small-dissociated-density.md#counting-one-sparse-layer)

If the endpoint together with the histograms identifies the $k$-subset, then $`\ln\binom mk\le\mathop{\mathrm{Ent}}(Z)+k\ln(4e)`$. For $u=k/d\ge1+Q$, use $4\pi e(13/12)<38$, $\ln u\le u-1$ and $Q\le u-1$ to get $\ln(4\pi e(u+1/12))+Q\le u\ln38$. Since $\binom mk\ge(m/k)^k$, this gives

```math
                  m\le 4e\sqrt{38}\, k\exp((n-1)H/k).                 \tag{1}
```

The same upper bound is immediate for $m<k$.

## Why the prescribed divisor suffices

Assume first that $H$ is bounded below by a positive constant on nontorsion units. The selection bound $b/a\ge0.67/\lceil\ln23/(2H)\rceil$ holds on every native interval as well. Its dissociated set avoids every forbidden support, so all the finite tests retain a uniform fraction. A uniform gap and the original cyclic bound are equivalent by the every-prime criterion. [Selection bound](../2026-12-13/how-many-original-power-positions-survive-deleting-disjoint-signed-returns.md) · [Every-prime criterion](../2026-12-13/a-local-weighted-subset-test-on-arbitrarily-short-prime-power-prefixes.md)

Conversely, if $H$ tends to zero along a sequence, coefficient finiteness forces $d\to\infty$. We may assume $M(P)\le2$. Set $k=K_d$ and $n=\lfloor k\min(L_d,H^{-1/2})\rfloor$. Then $d\le n\le W_d$ eventually, $n/k\to\infty$ and $nH/k\to0$. Also $D\ge1$ and $k/d\ge1+Q$. Inside any interval of length $n$ in the row, two different $k$-subsets of a surviving selection with identical endpoint and histograms would have difference $F$ divisible by $P$. Equality of the two counts in each residue class modulo $s$ means precisely that $T^s-1$ divides $F$ over the integers. Thus $C(k)$ divides $F$. It is coprime to $P$ over the rationals since $P$ is nontorsion. Hence $P C(k)$ divides $F$ and its support, of size at most $2k$, was forbidden. Applying (1) and covering the row by at most $2W_d/n$ intervals gives retained fraction at most $8e\sqrt{38}(k/n)\exp(nH/k)$, tending to zero. This proves equivalence.

For a small example take $P=T^2-T-1$. Then $K_d=8$, $W_d=24$ and $C(K_d)=T^8-1$. On the first eleven sites, exhaustive enumeration of the $2^{11}$ binary endpoints gives 88 distinct nonempty supports of ordinary collisions, with maximum avoiding size six. Requiring equal histograms modulo eight leaves the single support $`\{0,1,2,8,9,10\}`$, with maximum avoiding size ten. The three terms of $P$ alone give a collision. Its multiple $(T^8-1)P$ gives a collision that the degree test has to avoid: the positives and negatives agree class by class modulo eight, and there are only six occupied positions.

## An absolute comparison on the original prime prefix

If there is a collision on the prime prefix, take a marked nontorsion unit polynomial $P$ whose signed relations there agree exactly with those of $x$. For a native list one can use its own minimal polynomial. Put $K=h(d(1+Q))$. Forbid only signed words with $s$ positive terms and $s$ negative terms, $1\le s\le K$, equal to zero at the mark and divisible over the integers by $C(h(s))$. Let $I$ be the largest size of a set avoiding these supports. One may also require each forbidden word to have span (largest minus smallest position) strictly below $6dK$. Then

```math
                            b\le I\le 1536 b .                       \tag{2}
```

For a prefix without collisions both maxima equal $a$. The comparison allows words with proper signed subrelations. After restricting support by residue counts a shorter native relation need not satisfy the same divisibilities. [Existence of the signed lift](../2026-12-13/a-sparse-signed-span-for-every-power-when-the-weighted-rank-is-small.md#transfer-at-every-prime-for-the-prescribed-short-prefix)

For the upper bound write $\delta=b/a$. If $\delta\ge1/8$, use $I\le a$. Otherwise the selection bound gives $H\le\delta\ln23/[2(0.67-\delta)]<3\delta$. The house bound $H\ge(\ln2)/(4d)$ in the same selection estimate gives $\delta\ge0.67/\lceil2d\ln23/\ln2\rceil>1/(16d)$. [House bound for algebraic integers](https://arxiv.org/abs/1912.12545)

Take $n=\lfloor K/(3\delta)\rfloor$. Then $K/(4\delta)\le n<6dK$ and $n\ge d$. On any subinterval of length at most $n$, equality of the endpoint and histograms of two $k$-subsets, for any power of two $k\le K$, after cancellation yields $s\le k$ positions of each sign. Since $h(s)$ divides $k$ and $R(h(s))\le R(k)$, the resulting word is forbidden. Thus the joint data identify the subset. If $n\le a$, apply (1) with $k=K$ to each of at most $2a/n$ intervals, allowing overlaps to cover the end. Since $nH/K\le1$, we get $`I/a\le32 e^2\sqrt{38}\,\delta<1536\delta`$.

When $n>a$, one has $K>3b$. Take the least power of two $k\ge2b$, so $2b\le k<4b$ and $k\le K$. On a surviving set of $m$ positions there are at most $\sum_{i\le b}\binom mi$ different binary endpoints. Indeed, choose the lexicographically first subset giving each endpoint, with zero preferred to one. If these representatives shatter a set of positions with a signed collision, a representative whose restriction is the lexicographically later of the two colliding patterns could switch to the earlier one, a contradiction. The shattering dimension is therefore at most $b$, and the Sauer–Shelah inequality applies. For $m\ge k$, the endpoint count is at most $(em/b)^b$. Joint identification gives $(m/k)^k\le (4e)^k(em/b)^b$. Write $t=m/b$ and $v=k/b\in[2,4)$. Then

```math
             \ln t\le\frac{1+v\ln(4ev)}{v-1}\le1+2\ln(8e).
```

The last expression is the value at two; the derivative of the preceding ratio has numerator $v-2-\ln(4ev)<0$ on this interval. Thus $m\le64e^3 b<1536b$. The case $m<k$ is immediate. Finally every dissociated selection avoids all the prescribed supports, giving the lower inequality of (2).
