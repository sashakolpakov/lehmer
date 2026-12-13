# How many ordinary Salem products have many factorizations?

Fix a Salem number $1<\lambda<\sqrt2$, let $H=\log\lambda$, and let $A_n$ consist of all distinct values of $\sum_{j=0}^{n-1}\epsilon_j\lambda^j$ with binary digits. For $A\subseteq A_n$ and $t\ne0$, write $r_A(t)$ for the number of ordered pairs in $A^2$ with product $t$. Fix $0<\theta<1$ and put
```math
 L_n=\exp\!\left(2\theta(\log2)H\,n/\log n\right).
```
Let $T_n$ count the nonzero products with $r_{A_n}(t)\ge L_n$. Let $D_n$ be the minimum number of endpoints whose deletion leaves $r_A(t)<L_n$ at every nonzero product. Then
```math
 \lim_{n\to\infty}\frac{\log T_n}{n}=2(1-\theta)H,
 \qquad
 \lim_{n\to\infty}\frac{\log D_n}{n}=(1-\theta)H.
```
These limits also hold at every sequence of degree-one prime reductions of this fixed source with $p\to\infty$ and $n=\lfloor\log_2p\rfloor$. Both assertions concern products of the original binary endpoints. The normalization uses the leading coefficient of the logarithm of the largest fiber. [Largest multiplicity and exact transfer](the-largest-multiplicative-fiber-of-the-ordinary-salem-subset-sums.md)

## Counting ideals with many divisors

In a fixed number field $K$, let $\tau(\mathfrak a)$ count the integral ideal divisors of a nonzero integral ideal. For $0<\gamma<1$, the number of ideals satisfying
```math
 N\mathfrak a\le e^B,\qquad
 \log\tau(\mathfrak a)\ge\gamma(\log2) B/\log B
```
is at most $\exp((1-\gamma+o_K(1))B)$ as $B\to\infty$ with $\gamma$ fixed. To prove this, fix $0<\delta<1$ and $s>1$. Take $v=(1-\delta)\log B/\log2$. The logarithm of the Euler product for $\sum_{\mathfrak a}\tau(\mathfrak a)^v(N\mathfrak a)^{-s}$ is $o(B)$. Indeed, the $O_K(B^{1-\delta/2})$ prime ideals of norm at most $B^{1-\delta/2}$ each contribute $O_s((v+1)\log(v+2))$ to its logarithm. To see this local estimate, maximize $(e+1)^v2^{-se/2}$ over $e\ge0$ and sum the remaining geometric series. For the larger prime ideals, use $(e+1)^v\le 2^{ev}$ and $2^v(N\mathfrak p)^{-s}=o(1)$ uniformly. Their total contribution is $O_s(2^v\sum_{\mathfrak p}(N\mathfrak p)^{-s})=o(B)$. The prime sum converges by comparison with $[K:\mathbb Q]\sum_{j\ge2}j^{-s}$. Weighting the indicated ideals in this Euler product bounds their count by $\exp((s-(1-\delta)\gamma)B+o(B))$. Let $s\downarrow1$ and $\delta\downarrow0$.

Take $K=\mathbb Q(\lambda)$. For each first-factor ideal dividing $(t)$, at most $n^{O_K(1)}$ of its generators can be endpoints. Each nonzero endpoint has all archimedean logarithms bounded in absolute value by $O_\lambda(n)$, by the word bound at every embedding and the lower bound one for its absolute norm. Ratios of generators are units, and the unit logarithms form a fixed lattice with finite torsion. Products satisfy the same $O_\lambda(n)$ bound and hence the same generator-count estimate. Consequently
```math
 r_{A_n}(t)\le n^{O_K(1)}\tau((t)),\qquad
 \log |N(t)|\le2nH+O_K(\log n).
```
Apply the ideal estimate with $B=2nH+O_K(\log n)$ and any fixed $\gamma<\theta$. Counting generators of the product ideals costs a polynomial factor. Letting $\gamma\uparrow\theta$ proves the upper bound on $T_n$. [Unit theorem, Chapter 5](https://www.jmilne.org/math/CourseNotes/ANT.pdf)

For $0<\eta<\theta$ delete every nonzero endpoint $u$ with $\log\tau((u))\ge(\theta-\eta)(\log2)nH/\log n$. Applying the same estimate at $B=nH+O_K(\log n)$ bounds the logarithmic deletion rate by $(1-\theta+\eta)H$, allowing an arbitrarily small slack in $\gamma$. For each product $t=uv$ of two retained endpoints the prime exponents give $\tau((t))\le\tau((u))\tau((v))$. Thus $r_A(t)<L_n$ for all large $n$, since $O_K(\log n)=o(n/\log n)$. Let $\eta\downarrow0$ for the upper bound on $D_n$.

## Building independent families of binary factors

Fix $\theta<\rho<1$. Take the largest even $k\le2\rho nH/\log n$. As in the construction for the largest fiber, choose $k$ distinct principal prime ideals in the narrow identity class with norms $O_K(k\log(2k))$, and totally positive generators $a_i$. They can be chosen with modulus at most one at each neutral place and with each real modulus bounded by $C_K\sqrt{N((a_i))}$. This follows by prescribing fixed negative neutral logarithms, sharing the remaining norm logarithm equally at the two real places and adjusting by totally positive units. The two real logarithms are each within $O_K(1)$ of half the prime norm logarithm. For $|I|=k/2$ write $b_I=\prod_{i\in I}a_i$. The sum of its two real logarithms is at most $(\rho+o(1))nH$, uniformly in $I$.

Group the $b_I$ by the two unit-length intervals containing their real logarithms. There are $O_K(n^2)$ boxes, so one family $\mathcal F$ has size at least $\binom{k}{k/2}/O_K(n^2)>L_n$ for all large $n$. The complements occupy intervals of the same length, since $b_Ib_{I^c}=\prod_i a_i$. In either family write $h_+,h_-$ for the lower endpoints of the intervals. The two bounds $h_++h_-\le(\rho+o(1))nH$ apply separately to the two families.

For each family we need many possible common scalars $g$ that put *all* its elements into $A_n$. Put $D=[\mathcal O_K:\mathbb Z[\lambda]]$ and let $R$ be a covering radius in the maximum norm for the logarithms of totally positive units. Fix $C>R+\log2+3$. Prescribe the vector of log moduli
```math
 t_+=(n-1)H-h_+-C,\qquad t_-=-h_--C,\qquad t_v=-C
```
at the expanding real, contracting real and neutral places, respectively. Its sum $S$ with the usual archimedean weights satisfies $S\ge(1-\rho-o(1))nH$. Put $X=e^S/D^{[K:\mathbb Q]}$. Choose degree-one prime ideals $\mathfrak q$ in the narrow identity class with $X\le N\mathfrak q\le2X$. The prime ideal theorem in that class gives $\gg_K X/\log X$ choices. All these primes eventually avoid $(D)$ and the original $k$ primes. [Landau's theorem in Pollack and Troupe, Theorem 2.1](https://www.pollack-math.net/irreddiv-bams.pdf#page=4)

For each such prime, choose a totally positive generator $a$ and multiply it by a totally positive unit so that $g=Da$ has logarithms within $R$ of the prescribed vector after increasing $t_+$ by $\log(N\mathfrak q/X)$. This correction lies in $[0,\log2]$ and makes the weighted sum exactly $\log|N(g)|$. Multiplication by $D$ clears the order index. For every $b$ in the family, the expanding real value of $gb$ normalized by $\lambda^{n-1}$ and the contracting real value of $gb$ now both lie in one fixed compact subinterval of $(0,1)$. The neutral moduli are bounded by one. The binary window theorem therefore gives $gb\in A_n$, uniformly over the choices within this construction for all sufficiently large $n$. [Native binary window at both real places](../2026-12-09/exact-parity-omissions-and-littlewood-multiples-at-a-small-salem-number.md#reaching-the-midpoint-in-both-real-places)

Let $G,G'$ be the scalar sets for the retained family and its complements. Both have size at least $\exp((1-\rho-o(1))nH)$. Each pair $g,g'$ gives $|\mathcal F|$ distinct ordered binary factorizations of
```math
                  gg'\prod_i a_i .
```
Equality of two such products forces equality of the unordered pair of large prime ideals from their scalars, by ideal factorization and cancellation of the common ideal. There is at most one chosen scalar per prime per side. Thus at least $|G||G'|/2$ distinct products exceed the threshold, proving the lower bound on $T_n$ after $\rho\downarrow\theta$.

Within the first family the sets $`\{g b_I:I\in\mathcal F\}`$ are disjoint as $g$ varies. The large prime belonging to $g$ divides no endpoint in another such set. Disjointness holds within the complementary family for the same reason. Fewer than $\min(|G|,|G'|)$ deletions would leave a whole first set and a whole complementary set intact. Their common product would still have at least $|\mathcal F|>L_n$ representations. Letting $\rho\downarrow\theta$ proves the lower bound on $D_n$. At the stated prime reductions the endpoints and the entire product table embed injectively, preserving the deletion problem exactly.

## Summing the multiplicities at logarithmic moment order

At the same fixed Salem source and its prime reductions, let $s>0$ be fixed and sum over the represented nonzero products. Then
```math
 \lim_{n\to\infty}\frac1n\log\sum_{t} r_{A_n}(t)^{s\log n}
                 =2H\max(1,s\log2).
```
Indeed every $0<\theta<1$ contributes a lower exponential rate of at least $2H(1-\theta+s\theta\log2)$ by the counting theorem. For the upper bound divide the normalized log multiplicities $\log r_{A_n}(t)/(2(\log2)Hn/\log n)$ into intervals of fixed mesh $\delta$. Their maximum is at most $1+o(1)$ by the largest-fiber theorem. In the first interval bound the product count by $|A_n|^2$. In each subsequent interval with left endpoint below one use the upper estimate on $T_n$ at that endpoint and bound the weight by its value at the right endpoint. The last interval can extend from $1-\delta$ through $1+o(1)$. Taking the largest of the resulting exponents and letting $\delta\downarrow0$ proves the formula. The change in slope occurs at $s=1/\log2$. One counts all products, including the many individually small multiplicities below that transition.

There is a corresponding finite-group criterion. For any fixed $s>0$, Lehmer's conjecture is equivalent, using the all-prime support criterion, to the existence of $c>0$ such that $\sum_t r_{A_n(x)}(t)^{s\log n}\ge e^{cn}$ for every sufficiently large prime and every mark of order above $p^{1/3}$. In one direction, at large $n$ the sum is at least $\sum_t r_{A_n(x)}(t)=(|A_n(x)|-1)^2$. In the other direction, if Lehmer fails choose a fixed nontorsion unit $\beta$ of arbitrarily small $H=\log M(\beta)$ with $2H<\log2$. The ideal-divisor upper bounds, the norm cutoff and the polynomial generator bound used above apply in every signature with that $H$, so the moment upper rate is at most $2H\max(1,s\log2)$ at this source. The product table embeds at every sufficiently large degree-one reducing prime, and infinitely many of these reductions have order above $p^{1/3}$. This contradicts any fixed positive $c$ after choosing $H$ small enough. The universal moment lower estimate remains open. [All-prime subset-sum criterion](../../solved-conjectures/research/lehmer-mahler-measure/lifting-small-binary-supports-at-logarithmic-width-at-every-prime.md#consequence-for-the-gap) · [Upper bounds and high-order reductions](the-largest-multiplicative-fiber-of-the-ordinary-salem-subset-sums.md#a-finite-target-for-the-full-gap)

## What a density estimate can miss

Here $|A_n|=\exp(nH+O_\lambda(\log n))$. For the lower bound, the intervals with maps $x\mapsto(x+\epsilon)/\lambda$ cover their attractor interval for $1<\lambda<2$. Comparing its length with the sum of the lengths of its distinct depth-$`n`$ images gives $|A_n|\ge\lambda^n$. The upper bound follows by counting order points in the word's embedding box. Consequently deleting a proportion $\exp(-\theta nH+o(n))$ is necessary and sufficient to suppress every product above the specified threshold. In particular one can retain a proportion tending to one while suppressing every fixed positive coefficient on the $n/\log n$ scale. To see this, successively use $\theta=1/j$, $j\ge2$, choosing each width threshold so that the deletion fraction is at most $1/j$ at all subsequent widths, then pass to this diagonal sequence. The retained sets are arbitrary subsets of the ordinary endpoints. A proof of a uniform lower bound that uses closure properties of the full binary set could still distinguish them.

The constants in the construction depend on $\lambda$. The conclusion gives the complete exponential rate of this tail at a fixed source. The existence of an absolute positive lower bound at every high-order multiplier with slow ordinary growth remains open.
