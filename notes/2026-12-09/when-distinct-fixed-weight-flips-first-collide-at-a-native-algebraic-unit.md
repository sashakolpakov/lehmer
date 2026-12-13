# When distinct fixed-weight flips first collide at an algebraic unit

Let $\alpha$ be a nontorsion algebraic unit. Start with one fair independent binary tape $B$ on $[0,n)$ and flip two independent uniform $r$-subsets $M,M'$, where $1\le r\le n/2$. Evaluate the resulting two tapes at $\alpha$ and let $\mathcal C_{n,r}$ be their collision probability. Define $D_{n,r}=\binom nr\mathcal C_{n,r}$. The identical masks have probability $1/\binom nr$, so $D_{n,r}-1$ is exactly the ratio of the distinct-mask collision probability to this probability. The [prescribed-weight single-word bound](../../solved-conjectures/research/lehmer-mahler-measure/sampling-powers-at-a-prescribed-weight-in-the-prime-cycle.md) concerns a different law. Here the common center determines an exactly computable sign distribution, and the first nontrivial scale depends on the shortest signed relation.

## The finite collision formula

Let $R_s(n)$ count the signed polynomials of weight $s$ supported on $[0,n)$ that vanish at $\alpha$, counting both signs. With $(a)_j=a(a-1)\cdots(a-j+1)$,
$$
 D_{n,r}
 =1+\sum_{j=1}^r R_{2j}(n)
 \frac{\binom{2j}j}{4^j}
 \frac{(r)_j(n-r)_j}{(n)_{2j}}. \tag{1}
$$
Indeed $j=|M\setminus M'|$ has probability $\binom rj\binom{n-r}j/\binom nr$. Given $j$, the symmetric difference is a uniform $2j$-subset. Even after both masks are fixed, the signs of the difference on these sites are independent fair signs, by the independent coordinates of $B$. This proves (1), in any field and with arbitrary prescribed weights in place of the powers, upon interpreting $R_s$ accordingly.

A primitive signed relation has no nonempty proper zero subsum with its given signs. Write $P_s(n)$ for their number up to translation on $[0,n)$, normalizing the least exponent to zero, and write $P_s=\sup_nP_s(n)$. If $r<n/2$, put $w=\sqrt{r/n}/(1-2r/n)$. The coefficient of $R_{2j}(n)$ in (1) is at most $w^{2j}$. Every signed relation is a disjoint union of positioned primitive relations. Choose one such partition per signed relation. Its set of positioned signed relations determines the original, and a template has at most $n$ positions. Consequently
$$
 \ln D_{n,r}\ \le\ n\sum_{s=3}^{2r}P_s(n)w^s. \tag{2}
$$
In fact the generating bound is the product of $1+w^s$ over all positioned primitive relations with $s\le 2r$. No single site or pair is a relation at a nontorsion nonzero source.

## The first scale and its limiting law at a fixed source

Let $d=\deg\alpha$ and $H$ be its logarithmic Mahler measure. For a primitive signed relation of size $s$, every gap $g$ between consecutive exponents satisfies $gH\le d\ln s$. For the suffix following the gap, divide out its lowest power. Its evaluation is a nonzero algebraic integer by primitivity. At an expanding conjugate use the negative of the prefix divided by the same power to bound the absolute value by $s|\sigma\alpha|^{-g}$. At all other conjugates the suffix itself gives $s$. Multiplying and taking the nonzero integer norm proves the assertion. In particular
$$
 P_s\le 2^s(1+(d/H)\ln s)^{s-1}. \tag{3}
$$
If $\alpha$ has no conjugate on the unit circle, the respective bounds are $|\sigma\alpha|^{-g}/(1-|\sigma\alpha|^{-1})$ and $1/(1-|\sigma\alpha|)$ by the distinct exponents. This bounds every gap independently of $s$ and gives $P_s\le C_\alpha^s$.

If there is no nonzero signed relation, $D_{n,r}=1$ identically. Otherwise let $\ell\ge3$ be the least size, so $P=P_\ell\in[1,\infty)$. Set $r_c=n^{1-2/\ell}$. As $n\to\infty$,
$$
\begin{aligned}
 r=o(r_c)&\ \Longrightarrow\ D_{n,r}\longrightarrow1,\\
 r/r_c\longrightarrow\tau\in(0,\infty)&\ \Longrightarrow\
 D_{n,r}\longrightarrow
 \frac1{2\pi}\int_0^{2\pi}\exp\{P\tau^{\ell/2}\cos^\ell\theta\}\,d\theta,\\
 r/r_c\longrightarrow\infty&\ \Longrightarrow\ D_{n,r}\longrightarrow\infty .
\end{aligned} \tag{4}
$$
Thus $1-1/D_{n,r}$ is the conditional probability of distinct masks given a collision. In particular odd $\ell$ gives the same onset scale despite the exact even-weight restriction.

For $r=O(r_c)$, $w\ln(2r)\to0$. Equation (3) gives
$\sum_{\ell<s\le2r}P_s w^s=O_\alpha(w^{\ell+1})$: after taking out $w^{\ell+1}$ the remaining summands are bounded by $C_\alpha^{\ell+1}\ln^{\ell+1}(2s)\,2^{-(s-\ell-1)}$. Thus the total product-bound weight of families containing a longer relation is $o(1)$, since $nw^\ell=O(1)$. This proves the subcritical assertion. For fixed $k$, the number of distinct signed relations obtained as disjoint unions of $k$ shortest templates is $(nP)^k/k!+O_{\alpha,k}(n^{k-1})$. For the lower bound require their starting positions to be apart by more than twice the maximum template span. The signed components are then recovered from the gaps longer than that span. The upper bound just counts all choices of placements. For fixed $j=k\ell/2$ an integer, the coefficient in (1) is asymptotic to $(r/n)^j\binom{2j}{j}/4^j$ at the critical scale. Terms with $k\ell$ odd do not occur. Summing is justified by the exponential tail $\sum_{k>K}(nP w^\ell)^k/k!$. Averaging the power series of the exponential against the circle gives the integral. In the supercritical range use one shortest template if $\ell$ is even, and two sufficiently separated ones if it is odd. For fixed even total weight $2j$ the coefficient in (1) is then $\gg_\ell (r/n)^j$, including $r/n$ bounded away from zero. These contributions tend to infinity.

In the dilute supercritical regime the logarithm itself has a sharp main term. If $\mu=n(r/n)^{\ell/2}\to\infty$, $r/n\to0$ and $C_\alpha w\ln(2r)\le1/2$ for a sufficiently large fixed $C_\alpha$, then
$$
 \ln D_{n,r}=(P+o_\alpha(1))\mu . \tag{5}
$$
In particular $r=o(n/\ln^2n)$ suffices. With no unit-circle conjugates all $r=o(n)$ suffice, by the geometric bound on $P_s$. The upper bound follows from (2) with the same summable tail as above. For the lower bound take $k=P\mu+O(1)$ with $k\ell$ even. The number of separated collections of $k$ shortest templates is at least $(nP)^k\exp[-O_\alpha((k^2+k)/n)]/k!$, since each previous start prevents $O_\alpha(1)$ more positions. Here $k=o(r)$ since $\ell>2$. At $j=k\ell/2$, the factorial ratio in (1) is at least $(r/n)^j\exp[-O_\alpha(jr/n+j^2/r+j^2/(n-r))]$ and the central binomial factor is $\gg1/\sqrt{j+1}$. All these exponential losses have logarithm $o(k)$. Stirling's formula gives (5).

For a fixed source with $H<\ln2$ this entire law transfers to each of its degree-one reductions at sufficiently large primes, at $n=\lceil\log_2 p\rceil$. Indeed every nonzero native evaluation of a signed word on $n$ sites has norm at most $n^d e^{(n-1)H}<p$ eventually. Hence its reduction is nonzero at every marked root, and the native and modular equivalence relations coincide for these words.

## A necessary multiplicity of templates for moving slow marks

Suppose a sequence of high-order prime marks of natural width $n$ has fair binary collision entropy $E=nv$ with $v\to0$. Use the order cutoff and the marked native source of the [every-prime native construction](two-collisions-below-the-entropy-scale-in-a-prime-cycle.md). In particular $E\gg\ln^A n$ for each fixed $A$ along those marks and the marked native fair collision entropy satisfies $E'\le E+\omega$ with $\omega/r=o(1)$ at $L=\ln(1/v)$ and $r=\lceil E/L\rceil$. These are the only prime inputs here. All $P_s(n)$ below are counted at that one actual native source.

For random $B$, each flipped word is marginally fair. Convexity of squared mass for the conditional endpoint law gives $\mathcal C_{n,r}\ge e^{-E'}$. Therefore $\ln D_{n,r}\ge \ln\binom nr-E'\ge(1-o(1))r\ln L$ using $\binom nr\ge(n/r)^r$ and $E/r\le L$. Since $nw^2=(1+o(1))r$, (2) forces
$$
 \sum_{s=3}^{2r}P_s(n)w^{s-2}\ge(1-o(1))\ln L .
$$
The [uniform prescribed-sum bound (1)](../../solved-conjectures/research/lehmer-mahler-measure/how-much-two-minimal-signed-relations-can-overlap.md) gives $P_s(n)\le\exp(Cs^5\ln(2s))$, by fixing the least signed term at exponent zero in a primitive sum. Small arities $s\le s_0=\lfloor c(L/\ln L)^{1/4}\rfloor$ contribute $o(1)$: take $c>0$ small enough for the logarithmic count to be at most $(s-2)L/4$. If $P_s(n)^{1/(s-2)}w\le1-2/\ln L$ for all the remaining $s$, their geometric sum is at most $(\ln L)/2$. Hence for some $s_0<s\le2r$,
$$
 P_s(n)^{1/(s-2)}
 \ \ge\ (1-o(1))\sqrt{L/v}. \tag{6}
$$
These primitive relations all have span below the original width and their evaluations vanish at its marked reduction. Primitivity here concerns the actual algebraic source. Equation (6) requires large families at an arity $o(E)$. The fixed-source estimate (3) still permits them as the source varies, so a uniform positive entropy rate remains open.

## Removing the logarithmic restriction at every fixed source

In fact (5) holds for **every** $r=o(n)$ with $\mu\to\infty$, including sources with conjugates on the unit circle. Here is a finite estimate that also approximates the generating function to any fixed order. Write
$\Xi_n(z)=\sum_{W(\alpha)=0}z^{\operatorname{wt}W}$ including the zero word, over all signed words on $[0,n)$. Fix $K\ge\ell$ and choose an expanding conjugate $\beta$. Among nonzero sums at $\beta$ with at most $K$ signed distinct nonnegative powers there is a positive lower bound $c_K(\beta)$. Indeed in a sequence of nonzero sums tending to zero, pass to a subsequence fixing the signs and all offsets from the highest exponent that stay bounded, with the remaining offsets tending to infinity. The highest exponent must tend to infinity. Division by that power shows that the terms at bounded offsets cancel exactly. Deleting them contradicts induction on the term count. Choose an integer $g\ge1$ so that $|\beta|^{-g}/(1-|\beta|^{-1})<c_K(\beta)$. The [separation argument for random interleaved progressions](../../solved-conjectures/research/lehmer-mahler-measure/when-random-interleaved-power-progressions-first-collide.md#separation-and-counting) uses this cutoff for occupied clusters.

Partition a nonempty support at each successive exponent gap greater than $g$. Let $\Xi_{n,K}^{\rm loc}(z)$ sum the weights of all signed words every one of whose resulting clusters has at most $K$ terms and vanishes individually; include the empty word. For real $0<4gz<1$,
$$
 0\le\ln\Xi_n(z)-\ln\Xi_{n,K}^{\rm loc}(z)
 \le n\sum_{s\ge K+1}g^{s-1}(4z)^s. \tag{7}
$$
For the upper bound, retain sites independently with probability $\theta=2z$. On this random mask $A$, give signed nonzero digits weight $a=1/2$ and zero weight one. Averaging the weight of zero words gives $\Xi_n(z)$. Remove from $A$ its occupied clusters of size $>K$, calling the remaining sites good. On the good sites the weighted mass of representations of any prescribed endpoint is bounded by its mass at zero: its Fourier transform on the dual of the additive power order is the nonnegative product of factors $1+2a\operatorname{Re}\chi(\alpha^i)$. Summing all possible signed digits on the removed sites thus costs at most $\prod_{C\ {\rm removed}}2^{|C|}$. For a zero word supported on the good sites, all its own support clusters have at most $K$ sites. Each has zero sum, since the highest cluster with nonzero sum, scaled to its first site, has modulus at least $c_K(\beta)$ and all lower terms together have smaller modulus. Thus this good word belongs to the family counted by $\Xi_{n,K}^{\rm loc}$.

Expand the removed-site product by writing $2^{|C|}=1+(2^{|C|}-1)$. Each nonconstant contribution specifies a good word and a collection of distinct removed clusters. All selected sites are disjoint and must be retained, with probability at most $\theta$ to the power of their total number; this estimate discards the conditions on the other sites. The assigned weight for a good word $W$ becomes $z^{\operatorname{wt}W}$, and each chosen removed cluster of size $s$ has weight at most $(4z)^s$. There are at most $n g^{s-1}$ candidate clusters of size $s$, since all successive gaps are in $[1,g]$. Sum the resulting product bounds, allowing arbitrary collections of distinct candidates independently of the good word, to obtain (7). The lower inequality follows by evaluating each cluster separately.

For $K=\ell$ the nonempty local clusters are precisely the signed shortest patterns: a shortest pattern cannot split at a gap greater than $g$ by the same separation argument. The local sum is at most $\exp(nP z^\ell)$ by counting placements. Hence (7) gives $\ln\Xi_n(z)\le nPz^\ell+O_\alpha(nz^{\ell+1})$ uniformly in the width for sufficiently small $z$. Equation (1) gives $D_{n,r}\le\Xi_n(w)$, and the separated-placements lower bound for (5) already applied to every $r=o(n)$. This proves the extension.

For example, the [exact shortest-support enumeration for Lehmer's Salem number](../../solved-conjectures/research/lehmer-mahler-measure/when-random-interleaved-power-progressions-first-collide.md#six-minimum-supports-for-lehmers-number) gives six supports of weight five, each with two opposite signings. Here $r_c=n^{3/5}$, $P=12$, and throughout $n^{3/5}\ll r\ll n$ in the sense $r/n^{3/5}\to\infty$, $r/n\to0$, one has $\ln D_{n,r}\sim12r^{5/2}/n^{3/2}$. For general varying units the separation cutoff $g$ in (7) may grow; the resulting uniform question remains the one in (6).
