# Where translates of the ordinary endpoints can overlap along a long power orbit

Put $n=\lfloor\log_2 p\rfloor$, take $y\in\mathbb F_p^\times$ of order greater than $p^{1/3}$, and write $A$ for the ordinary binary subset sums on the first $n$ powers of $y$, with $K=|A|$. For any $c\ne0$ compare the translates

```math
        c y^i+A,\qquad 0\le i\lt L\le\mathop{\mathrm{ord}}_p(y).
```

Join $i<j$ by an edge if their translates intersect. There is a single density-one set of primes on which the following statements hold along every sequence with $K=p^{o(1)}$. The dilation $c$ may depend on the prime, the multiplier, and its entire endpoint set.

* For each fixed $\epsilon>0$ and $L\le p^{1/4-\epsilon}$, either all vertices incident to an edge lie in one interval of length at most $n^4$, or all edges have the form $(i,i+g)$ for one positive integer $g$ and their lower endpoints lie in one interval of length at most $n^4$. In the second alternative the two sets of endpoints can be taken disjoint, so the graph is a matching. All other translates are pairwise disjoint and are disjoint from these components. In particular there are at most $O(n^4)$ nonisolated translates.
* At $c=1$, all overlaps lie in the initial interval $0\le j\le n+(d/H)\ln[n(1+d/H)]$ throughout the longer range $L\le p^{1/3-\epsilon}$. Here $d$ and $H$ are the marked degree and logarithmic Mahler measure. In particular, all the later single-power translates on the unscaled forward orbit are mutually disjoint and disjoint from the earlier ones.
* If $L\le p^{1/2-\epsilon}$ and $L/n^8\to\infty$, every such dilate has $o(L)$ overlap edges. In particular its union of translates has $(1-o(1))LK$ elements.

The exact alternative also shows what a failure would certify. For each fixed $\epsilon>0$ there is $\delta_\epsilon>0$ such that witnessing any overlap configuration outside the two stated forms by length $p^{1/4-\epsilon}$ forces $K>p^{\delta_\epsilon}$ on the retained primes. This concerns translates of the actual first-$`n`$ subset sums. The earlier uniqueness theorem compares ratios of pure power differences to each other; here the target ratios run through all nonzero ratios of differences of the ordinary endpoints. [Earlier ratio theorem and the reciprocal marked-unit catalogue](how-long-ratios-of-power-differences-identify-their-exponents-at-a-slow-multiplier.md)

## Two overlap edges over a reciprocal field

Let $\alpha$ be the native marked reciprocal unit with degree $d\le n$ and $0<H=\ln M(\alpha)\le1$. Write $h_F=d h$ for the unnormalized absolute logarithmic Weil height on $F=\mathbb Q(\alpha)$ and $D=S_n(\alpha)-S_n(\alpha)$. Every $\delta\in D$ has $h_F(\delta)\le W=d\ln n+nH$ by the signed-digit bound at each place. For nonzero $\delta,\delta'\in D$, consider a native equality with $i<j$, $k<l$,

```math
     R=\frac{\delta}{\delta'}
       =\frac{\alpha^j-\alpha^i}{\alpha^l-\alpha^k},\qquad
     t=j-i,\quad u=l-k.                                                   \tag{1}
```

Since $h_F(R)\le2W$ and inversion on $\alpha$ defines a field automorphism $\iota$, applying it gives $\iota(R)/R=\alpha^{k+l-i-j}$. Hence $|i+j-k-l|\le4W/H$.

Take an embedding $\sigma$ with $g=\ln|\sigma\alpha|\ge H/d$. For every positive integer $v$ one has $1-e^{-g}\le|1-(\sigma\alpha)^{-v}|\le2$ and $(1-e^{-g})^{-1}\le1+1/g$. Taking absolute values in (1) after extracting $\alpha^{j-l}$ gives

```math
  |j-l|\le J=1+\frac{d}{H}\big[2W+\ln(2+2d/H)\big],\qquad
  |i-k|\le J+4W/H=:B.
```

There is a stronger conclusion for long edges. If $\eta=R-\alpha^{j-l}\ne0$, then

```math
 -\ln|\sigma\eta|\le h_F(\eta)\le 2W+JH+d\ln2.
```

On the other hand (1) gives $|\sigma\eta|\le 2(1+1/g)\exp((J-\min(t,u))g)$. Thus

```math
 \min(t,u)\le J+\frac dH\big[2W+JH+d\ln2+\ln(2+2d/H)\big]=:U.
```

If this inequality fails then $\eta=0$, so $\alpha^{-t}=\alpha^{-u}$ and $t=u$. Also $|t-u|\le2B$ in all cases. Dobrowolski's bound implies $H\gg (\ln(2n))^{-3}$ for these nontorsion units (adjust the absolute constant at bounded degree). This gives $B\ll n^2(\ln(2n))^4$ and $U\ll n^3(\ln(2n))^4$. In particular $U+4B+2<n^4$ for all sufficiently large $n$. [Height lower bound](https://doi.org/10.4064/aa-34-4-391-401)

If every pair of edges satisfies (1), all lower endpoints are within $B$ of one another and the same holds for the upper endpoints. When every gap is at most $U+2B+1$, all incident vertices lie in an interval of length at most $U+3B+2$. Otherwise select a longest edge. Each other gap exceeds $U$, so it equals this longest gap. Its length exceeds the span of the lower endpoints, giving the stated matching. In this case (1) reduces to $R=\alpha^{i-k}$ and the span of the lower endpoints is in fact at most $2W/H$.

## Summing normalized comparisons over primes

Work on a dyad $X=2^n\le p<2X$ and use the support level $e=\max(1,\lceil\ln K\rceil)$. For $e\le c n$ the marked-unit catalogue has at most $\exp(C(1+e^2/n))$ candidate polynomials. Work on the good primes for original-partition transfer. Keep the reciprocal unit candidates with $H\le1$ and native support at most $\exp(e)$. These conditions hold for each retained mark when $e/n$ is sufficiently small. Then $|D|\le\exp(2e)$. Fix one signed representative on the $n$ sites for each element. [Catalogue bound](how-long-ratios-of-power-differences-identify-their-exponents-at-a-slow-multiplier.md#a-dyadic-bound-for-all-lengths-and-multipliers) · [Transfer of the ordinary partition](one-algebraic-factor-controls-every-digit-box-before-its-signed-support-fills-the-prime.md)

For a comparison of two ordered edges use $r=i-k,t=j-i,u=l-k$. Only $O(L^3)$ such triples occur. Each test asks whether

```math
        \alpha^r(\alpha^t-1)\delta'-(\alpha^u-1)\delta=0.                   \tag{2}
```

Multiplying by $\alpha^{\max(0,-r)}$ gives a polynomial of degree at most $2L+n$ and coefficient one-norm at most $4n$. For a nonzero native test its absolute field norm has logarithm at most $d\ln(4n)+(2L+n)H$. The event that it vanishes at any reducing root therefore costs $O(\ln(2n)+L/n)$ dyadic primes. The native difference choices are counted as *values*, so repeated signed representatives introduce no cost.

Let $T_y(L)$ be the number of records $(r,t,u,\delta,\delta')$ for the selected native mark that vanish at $y$ but are nonzero natively, using $|r|<L$ and $1\le t,u<L$. The sum over dyadic primes of the maximum such count among the retained marks at level $e$ is

```math
     O\!\left(\exp[4e+C(1+e^2/n)]L^3\,[\ln(2n)+L/n]\right).
```

Take integer levels and dyadic lengths through $2X$. Markov's inequality and a union over $O(n^2)$ choices discard $O(X/n^3)$ primes per dyad. Rounding lengths upward costs only an absolute factor. On the resulting single density-one set,

```math
 T_y(L)\ll \frac{n^5}{X}\exp[4e+C(1+e^2/n)]L^3\,[\ln(2n)+L/n].
                                                                            \tag{3}
```

For $e=o(n)$ this is less than one at $L\le p^{1/4-\epsilon}$, and is $o(L^2)$ at $L\le p^{1/2-\epsilon}$. The former remains true at every $K\le p^{\delta_\epsilon}$ on choosing a sufficiently small fixed $\delta_\epsilon$. The nonzero modular difference from each edge has a native lift in $D$. Two chosen edges with differences $\delta,\delta'$ give exactly (2) modulo $p$, by cancelling $c y^k$. The first assertion now follows from native rigidity.

For the assertion on the number of edges, fix $c$ and choose one native lift for each modular difference. A nonnative record accounts for at most one ordered pair of actual edges at this $c$: the equation $\delta'(y)=c y^k(y^u-1)$ determines $y^k$, and then $k$ is unique in the tested window. All remaining exponents follow from the record. If the graph has $E$ edges, at most $(2B+1)^2$ other edges per edge have both endpoints within $B$ of the corresponding endpoints. All other ordered comparisons are nonnative, so $E(E-(2B+1)^2)\le T_y(L)$. Here $B^2=o(n^8)$. This proves $E=o(L)$ in the asserted range. Removing at most one vertex per edge leaves at least $L-E$ disjoint translates, each of size $K$.

At $c=1$ test each overlap individually by $\alpha^j-\alpha^i=\delta$, for $0\le i<j<L$ and $\delta\in D$. The same norm argument now costs $O(L^2\exp(2e)[\ln(2n)+L/n])$ dyadic prime hits per polynomial, because one comparison uses just two indices. Repeating the level and length union above ensures all these overlaps are native at $L\le p^{1/3-\epsilon}$. In the expanding embedding, every one satisfies $e^{jg}(1-e^{-g})\le|\sigma\delta|\le n e^{(n-1)g}$. Using $g\ge H/d$ proves the initial-interval bound.

## Both overlap patterns occur

At $c=1$, the translates indexed by $0,\ldots,n-1$ all contain the full sum $\sum_{i=0}^{n-1}y^i$, since deleting their indicated bit supplies a representative in $A$. They form a clique. For the matching example take $`g+n\le L\le\mathop{\mathrm{ord}}_p(y)`$, with $g>n^4$, and choose $c=(y^g-1)^{-1}$. For every $0\le i<n$ the centers at $i$ and $i+g$ differ by $y^i\in A-A$, so their translates meet. In the exact range all overlap edges have this same gap $g$. These examples use only the original bits of the given multiplier. They show why both possibilities are necessary; they do not establish the existence of a subpower sequence.
