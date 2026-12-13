# Prime power steps split the failing multipliers into stars

Let $n=\lceil\log_2 p\rceil$, $a=\lfloor\log_2 n\rfloor$. At a multiplier $x$ let $B_h(x)$ be the maximum number of positions retained from $1,x,\ldots,x^{h-1}$ when the sum of the weights $2^{-|S|}$ of nonempty subsets at each target is at most one. Write $D_h$ for the largest number with distinct binary sums and $F_h$ for the weighted optimum when the empty subset contributes one at zero. Thus $D_h\le F_h\le B_h$. Fix $0<\delta<0.67$ and mark the vertices with $B_a<\delta a$.

Choose $\sqrt a\le Q=o(a)$ and a nonempty set $\mathcal P$ of primes in $[Q,2Q]$. At any exact order $R>\sqrt p$ dividing $p-1$ and coprime to these primes, draw an arrow $x\to x^q$ for every $q\in\mathcal P$. **For all sufficiently large $p$, the graph induced by the marked vertices consists of isolated vertices and stars. Every arrow points from a leaf to its center.** Write $s=|\mathcal P|$. Each center has at most $s$ leaves. These statements also hold with $D_a$ or $F_a$ as the marking rule.

A single strict eligible weighted failure at threshold $\delta$ forces at least $c a/Q$ distinct stars with **all $s$ leaves**, on one odd squarefree order $R>\sqrt p$, at a positive proportion of primes in every sufficiently large dyadic interval. Here $c>0$ may depend on the original failure. This applies even when $\mathcal P$ contains every prime in $[Q,2Q]$.

## The degree across a prime step

A marked vertex $y$ has a nontorsion unit lift $\beta$ with monic irreducible polynomial $f_y$. All binary collisions through width $a$ agree at $y$ and $\beta$. Its degree $d\le D_a(y)<\delta a$, and its logarithmic Mahler measure satisfies
```math
 H(\beta)\lt U=\frac{(\ln23)\delta}{2(0.67-\delta)}.
```
These bounds require only $D_a(y)<\delta a$. [Signed lift and height bound](the-longest-failing-run-on-a-squaring-cycle.md#lifting-the-two-ends-of-a-run-together)

For every prime $q>(U/2)\ln^3(3a)$, the polynomial $f_y(T^q)$ is irreducible over $\mathbb Q$. Indeed, choose any $\alpha^q=\beta$, put $K=\mathbb Q(\beta)$ and $e=[K(\alpha):K]\le q$. The relative norm $v$ satisfies $v^q=\beta^e$. If $e<q$, take integers $b,c$ with $be+cq=1$. The unit $w=v^b\beta^c\in K$ satisfies $w^q=\beta$. In fact $\mathbb Q(w)=K$, since it contains $\beta$. It follows that $H(\beta)=qH(w)>2q/\ln^3(3d)$, contrary to the bound on $q$. Here $d\ge2$ because $w$ is a nontorsion unit. Thus $e=q$, and $\alpha$ has the full degree $qd$. [Voutier, Corollary 2](https://arxiv.org/pdf/1211.3110#page=4)

If $z^q=y$ in the prime field and $q\le 2a$, all width-$`a`$ signed relations at $z$ transfer to $\alpha$. For a signed word $P$ of degree less than $a$, its resultant with $f_y(T^q)$ has absolute value at most $a^{qd}\exp(aU)<p$ for sufficiently large $p$. This uses $M(f_y(T^q))=M(f_y)$ and $\ln p\asymp2^a$. A modular zero forces the resultant to vanish, hence the irreducible polynomial divides the word. Conversely divisibility gives a modular zero. In particular
```math
 D_a(z)\ge\min(a,qd).
```
When $z$ is also marked it has the unique label $f_z(T)=f_y(T^q)$, and its degree is exactly $qd$.

For two distinct outgoing steps $q,q'$ from a marked source to marked targets, both primes would divide the source degree. Their product is at least $a$. Two consecutive marked edges would likewise make the degree at their source divisible by the product of the steps, including when the prime repeats. Both conclusions contradict degree less than $\delta a$. Each power map permutes the elements of order $R$. Since $2Q<R$, distinct steps give distinct outgoing neighbors and distinct incoming neighbors. These facts prove the star decomposition.

There is also a numerical consequence at every sufficiently large prime. Suppose $y$ has eligible order and $D_a(y)<0.01a$. The published degree minima through 54 give $d\ge56$ at this measure cap. Thus whenever $q$ is prime, $a/5600\le q\le 2a$, and $z^q=y$, at least $0.01a$ positions at $z$ have distinct sums. For $a/56\le q\le 2a$ all $a$ positions have distinct sums. These conclusions hold for every available root. [Degree minima and the small-height threshold](the-longest-failing-run-on-a-squaring-cycle.md#lifting-the-two-ends-of-a-run-together) · [Mossinghoff, Rhin and Wu, Table 1](https://doi.org/10.1080/10586458.2008.10128872)

There is a finite bound on the original multiplier at **every prime**. At degrees at most 55, the same table and the nonreciprocal bound give $M(\beta)>1.176$ for a nontorsion unit. Thus $\lceil(\ln23)/(2H(\beta))\rceil\le10$, and the signed-support estimate gives $D_a(y)\ge0.067a$. At larger degrees the first 56 powers are independent. Including the collision-free case,

```math
                 D_a(y)\ge\min(0.067a,56).
```

In particular the one-percent fraction holds on the original powers at **all widths $a\le5600$**, for every eligible multiplier. [All-width transfer and covering estimate](how-many-original-power-positions-survive-deleting-disjoint-signed-returns.md)

## Counting centers at one exact order

Apply the positive-proportion inverse-power theorem to the fixed failing block, prescribing the prime indices in $\mathcal P$. Their reciprocal sum is bounded, and $2Q=o(a)$. It gives one $y$ of odd squarefree order $R>\sqrt p$, coprime to all these steps, at each of the stated primes. Every $z_i=y^{1/i}$ in its subgroup for $i\le c_0a$ coprime to $R$ is marked. At least seven eighths of the indices in each such initial interval are coprime to $R$. [Positive-proportion transfer with prescribed prime indices](a-ramification-independent-factor-budget-for-the-squarefree-order-test.md#positive-density-primes-with-a-prescribed-set-of-inverse-indices)

Take the coprime $j\le c_0 a/(2Q)$. Each $z_j$ is marked along with every $z_{jq}$, and $z_{jq}^q=z_j$. The $z_j$ are distinct since their indices are distinct modulo $R$. Each is a center with $s$ incoming edges. Hence they lie in distinct complete stars. This proves the lower count, with constants uniform for $\mathcal P\subseteq[Q,2Q]$.

In the opposite direction, every center with a leaf has degree less than $\delta a/Q$ and log measure less than $U$. The fixed-measure polynomial count, including the degree factor for scalar roots, gives an unconditional upper bound
```math
  \exp\!\left(O_\delta\!\left(\frac{t}{\ln(2t)}\right)\right),
       \qquad t=a/Q ,
```
summed over all eligible orders at each sufficiently large prime. A strict failure would already require a positive multiple of $t$ complete stars at a single order. [Bounded-measure polynomial count](../2026-12-11/bounded-mahler-polynomial-count-for-the-prime-stride-proof.md)

For the killed operator $I-(2s)^{-1}\sum_{q\in\mathcal P}(S_q+S_q^{-1})$, with $S_q$ the permutation for the $`q`$th power, a star with $k\ge1$ leaves has eigenvalues $1\pm\sqrt{k}/(2s)$ and $1$ with multiplicity $k-1$. This follows by using the center vector and the normalized sum of the leaves, then taking their orthogonal complement. Isolated vertices contribute $1$. Thus the complete-star count is exactly the multiplicity of the single value $1-1/(2\sqrt s)$. For one prime step it is the multiplicity of $1/2$. An $o(t)$ upper bound on the dyadic mean of the maximum complete-star count at one odd squarefree order, even along a subsequence of dyads, would establish the uniform weighted fraction at this threshold. The lower bound above proves the implication.

## Reading all the prime steps from a short prefix

For $W=D$ or $F$, put $t_q=\lfloor a/q\rfloor$, $r=a-qt_q$. For $z^q=y$ an edge with both ends marked using $W$ occurs exactly when
```math
       (q-r)W_{t_q}(y)+rW_{t_q+1}(y)<\delta a.
```
For the upper bound, restrict a passing mask at $z$ to the $q$ residue classes modulo $q$. At $y$ partition the progression into $q$ contiguous blocks of the same lengths. Each restriction still passes. Conversely if both endpoints fail, the lift at $z$ has the full degree over the lift at $y$. The powers $1,\alpha,\ldots,\alpha^{q-1}$ are independent over $K$. Therefore two words agree exactly when their sums within each residue class agree. For $D$ this adds the optima. For $F$ the full fiber weights multiply and every lane has full weight at least one at zero, so the optima also add. The signed transfer identifies the same partitions in both fields.

For a whole interval of prime steps, one test per distinct value of $t_q$ suffices to decide whether all the leaves are present under either of these two rules. At fixed $t_q=u$, put $e=W_{u+1}(y)-W_u(y)$, which is zero or one by restriction. The interpolated rank is $ae+q(W_u(y)-ue)$. Its maximum in that interval occurs at the largest available prime when $e=0$, and at the smallest when $e=1$.

There is an exact short test for the **original nonempty cap**, including all its zero sums, on a choice of widths. Fix a rational $\delta$ with denominator $k$. For each sufficiently large integer $t$, put $L=4^t$ and partition $[L,2L]$ into $\lceil 8kt\rceil$ equal intervals (disjoint at their shared endpoints). Use the primes in an interval containing the most primes, choosing the leftmost on a tie. Call its smallest prime $q_0$ and take $a=tq_0$. These choices give $s\gg_k L/(t\ln L)$ steps by the prime number theorem, and $q_0\le q\le q_0+q_0/(8kt)$ throughout. For every eligible order $R>\sqrt p$ coprime to the steps, at all sufficiently large primes of this width, there is an exact equality of sets:
```math
 \{y\text{ of order }R:\ y\text{ is the center of a complete marked star}\}
     =\{y\text{ of order }R:\ F_t(y)<\delta t\}.
```

To verify the effect of the empty word, put $b=F_t(y)$ and $C_t=\lfloor\ln2/\ln(1+2^{-t})\rfloor$. Partition a passing nonempty mask into blocks, each consisting of at most $t$ consecutive powers of $y$ up to rescaling. Its restriction to each block passes the nonempty cap. Whenever a restricted mask fails the full cap, it therefore has a nonempty zero sum, of weight at least $2^{-t}$. Choices of zero sums in disjoint blocks together have full weight at least $(1+2^{-t})^h$ at zero if $h$ blocks fail the full cap. The whole mask has full weight at most two there, so $h\le C_t$. For $y$ itself take $q_0$ blocks of length $t$. For a $`q`$th preimage take its $q$ residue classes, each of length at most $t$. Hence
```math
             B_a(y)\le q_0 b+tC_t,\qquad
             B_a(y^{1/q})\le q b+tC_t .
```
If $b<\delta t$, integrality gives $b\le\delta t-1/k$. Also $(q-q_0)b\le q_0/(8k)$ and $tC_t<q_0/(2k)$ for sufficiently large $t$ since $q_0\ge4^t$. Both bounds are strictly below $\delta a$, so all the edges are present. Conversely a complete star includes the $q_0$ edge. Its marked center has the full-degree lift proved above, which gives $B_a(y^{1/q_0})\ge F_a(y^{1/q_0})=q_0F_t(y)$. Marking the leaf forces $F_t(y)<\delta t$.

For instance one may average over the primes in $(X_t,2X_t]$ with $X_t=2^{2^a}$, all of the prescribed width. On this schedule $t$ grows as $(\log_2 a)/2$ up to lower-order terms. The open estimate is a sublinear mean count of these short-prefix exceptions at a single order for some fixed positive rational $\delta$. The exact identity permits counting them using only the original $t$ positions at each candidate center.
