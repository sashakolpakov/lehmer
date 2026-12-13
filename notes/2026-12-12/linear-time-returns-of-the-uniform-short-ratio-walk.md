# Linear-time returns of the uniform short-ratio walk

Fix any complex radical $\beta^{q_0}=\lambda$ of a Salem number $1<\lambda<\sqrt2$, with $q_0\ge1$. Write $K=\mathbb Q(\beta)$, $H=\log M(\beta)$ and $u$ for the real dimension of the neutral embeddings. Let $A_l$ be the distinct nonzero binary subset sums of its first $l$ powers, $D_m=A_m/A_m$, $\mu_m$ the uniform law on the entire list of distinct ratios, and $\rho_{n,m}$ the top eigenvalue for this walk killed on leaving $A_n$. Define
```math
        B_{n,m}(s)=\frac{\rho_{n,m}^{2s}}{\mu_m^{*2s}(1)} .
```
The denominator counts returns of the unrestricted walk. Every $B_{n,m}(s)$ bounds from below the largest multiplicity of a nonzero ordinary product at width $n$. This also holds for every finite-field multiplier.

There are positive constants $a,\epsilon$ depending on the fixed source such that the following concrete choices work. Take the largest $m$ with $X_m=e^{mH}m^u\le an$ and put $s=\lfloor\epsilon X_m\rfloor$. Then
```math
         \log B_{n,m}(s)\asymp_\beta n/\log n.
```
This holds natively and in every sufficiently large degree-one reduction at $n=\lfloor\log_2p\rfloor$, using the actual return probability in $\mathbb F_p^\times$. The prefix has length $(\log n-u\log\log n)/H+O_\beta(1)$ and the time is proportional to $n$. For this prefix, every $s=o(n)$ gives $\log B_{n,m}(s)\le o(n/\log n)$, and $B_{n,m}(s)\to0$ if $s/n\to\infty$. By comparison the best two-step result over *all* prefixes has logarithm of order $\sqrt{n/\log n}$. [Finite-time inequality](how-short-random-walk-returns-detect-products-with-vanishing-eigenvalues.md) · [Two-step result and the balanced word boxes at all radicals](the-largest-product-count-certified-by-all-ratios-from-one-prefix.md)

## Keeping the eigenvalue close to one

Write $X=X_m$. The balanced boxes give $|D_m|\asymp_K X^2$. For $y$ uniform in $D_m$ and a prime ideal $P$ of norm $q$, the packing bound on the short endpoints gives
```math
            \Pr(|v_P(y)|\ge j)\ll_K q^{-j},\quad
            \mathbb E|v_P(y)|^2\ll_K 1/q .
```
Indeed a short representative of the numerator or denominator must belong to $P^j$. All endpoints are integral after the common unit normalization, and none of their norms exceeds $C_KX$. Put $Y=C_KX$, enlarging $C_K$ if necessary. The short ratios have no valuations at norms above $Y$.

For each $P$ of norm $q\le Y$ choose a totally positive generator $b_P$ of $P J_c$, where $J_c$ is an integral ideal in the inverse narrow class, chosen once per class. Balance its archimedean logs within $O_K(1)$ of $d^{-1}\log q$ by units, where $d=[K:\mathbb Q]$. Every $y\in D_m$ can be expressed using the $b_P$ with exponents $v_P(y)$ and a fixed set of generators of the group of units outside the primes in the $J_c$. For the latter group impose positivity at the two distinguished places when the positive radical lift occurs. All the relevant ratios have those signs. The remaining factor has valuations on this fixed finite set and archimedean log moduli $O_K(m)$, since $\sum_P|v_P(y)|\log q=O_K(m)$ and the short word ratio has archimedean logs $O_K(m)$. Its free exponents in a fixed basis are consequently $O_K(m)$ by the logarithmic lattice of units outside a fixed set of primes. Allow the whole finite torsion subgroup with uniform weight.

Fix small $\eta>0$ depending on the word window. For each prime coordinate take an integer interval $[0,L_P]$ of length parameter
```math
              L_P=\left\lceil\frac{\eta n}{X}(Y/q)^{1/3}\right\rceil .
```
At the fixed additional generators take length parameter $\lfloor\sqrt n\rfloor$. On each interval use the probability proportional to $\sin^2(\pi(j+1)/(L_P+2))$. The sum of $L_P\log(2q)$ over prime ideals is $O_K(\eta n+X)$ by the prime-ideal Chebyshev bound and partial summation. Clear denominators of the fixed generators by one common integer power of log size $O_K(\sqrt n)$. All resulting products are integral, have the required real signs and have every archimedean log modulus bounded by $O_K(\eta n+X+\sqrt n)$. Taking $\eta$ small and then $a$ small, the variable-width window places the whole box inside $A_n$ by one further scalar. [The common scalar for bounded log errors](simultaneous-invariance-under-every-ratio-of-short-ordinary-words.md)

Push the product probability to these endpoints and let $f$ be its square root. On an interval the affinity under a shift of one is $\cos(\pi/(L_P+2))$. Telescoping in the square-root norm bounds the deficit at shift $j$ by $O(j^2/(L_P+2)^2)$. Affinities multiply across coordinates and can only increase under the product map. The same inequalities hold after reduction. Averaging over the short ratios gives
```math
   1-\rho_{n,m}\ll_K (X/(\eta n))^2
      \sum_{q\le Y}\frac{(q/Y)^{2/3}}q+\frac{m^2}{n}
       \ll_K \frac{(X/(\eta n))^2}{\log X}+\frac{(\log n)^2}{n}.
```
The last prime sum is over prime ideals and is $O_K(1/\log X)$ by partial summation. The constants in this estimate do not deteriorate as $a$ decreases with $\eta$ fixed.

## Counting returns in the prime field

There are two lists of short endpoints of sizes $k\asymp_K X/\log X$ and $l\asymp_K X$ whose $kl$ ordered ratios are all distinct. In the first list each numerator, up to one common scalar, generates a different prime ideal of norm comparable to $X$. These conclusions hold with constants independent of the eventual choice of $a$.

To construct them, work in the balanced inner box in maximal-order coordinates, with its common conductor and unit multiplier. Its center has moduli comparable to $X^{1/d}$ at all places, with fixed relative tolerances. Choose narrow-principal degree-one prime ideals of norm between $bX$ and $2bX$, for a sufficiently small fixed $b>0$. They have totally positive generators $a_i$ with moduli comparable to $(bX)^{1/d}$ at every place. Divide the box center componentwise by each generator and approximate by an algebraic integer from a fixed fundamental domain rounding. The allowed absolute error in these coordinates is bounded below by a fixed positive multiple of $b^{-1/d}$, greater than the lattice covering radius for $b$ sufficiently small. All rounding outputs belong to a fixed finite set. Retain $k\asymp_K X/\log X$ primes with the same correction $v$, by the prime ideal theorem in the narrow class. Hence all $v a_i$ belong to the inner box. As denominators take its integral points $z$ divisible by none of these primes. At most $O_K(X/\log X)$ points were discarded, by ideal packing; the box started with $\asymp_K X$ points. Two different tagged primes give different $v a_i/z$ by valuations, and for a fixed $i$ the ratio determines $z$. The common conductor and unit factors cancel. The finite reduction preserves this rectangle, by injectivity on ratios of short endpoints.

Its mass under $\mu_m$ is $\tau=kl/|D_m|\asymp_K k/X$. In $2s$ independent steps condition on the positions choosing the rectangle, on all the other steps, and on the denominators at the chosen positions. Inside the rectangle the pairs were uniform, so the remaining prime labels are still independent and uniform on the $k$ labels. Their number $M$ before conditioning is binomial with mean $2s\tau$. Choose a sufficiently small fixed $\epsilon>0$ so this mean lies between $c_0 k$ and $k/4$ for some fixed $c_0>0$. Outside $c_0k/2\le M\le k/2$ the probability is at most $\exp(-c_2 k)$ by binomial concentration.

Within that range a return requires a prescribed product of $M$ of the generators $a_i$. Different multisets give distinct ideals. They also give distinct products at the reducing prime, since a nonzero difference has norm at most $2^d\exp(M\log X+O_K(M))\le\exp(C_K X)<p$. Here the last inequality follows by choosing $a$ small relative to $C_K$ and $\log2$. Fixed or common factors conditioned on above are invertible. Each prescribed multiset has probability at most $M!/k^M\le2^{-M}$. Thus for another source constant $c_3>0$, independent of $a$,
```math
                       \mu_m^{*2s}(1)\le\exp(-c_3 X/\log X).
```
This argument transfers only the products of the still-random prime labels. Transferring the entire $2s$-step walk by the crude product norm bound would exceed the available prime modulus.

Finally take $a$ small enough so the loss in $2s\log\rho_{n,m}$ is at most $c_3 X/(2\log X)$. Since $X_m/X_{m-1}\to e^H$, the choice of prefix gives $X\asymp_\beta n$. Dividing by the return probability proves the lower bound. The upper bound follows from the largest product fiber. [Fixed-source upper bound](the-largest-multiplicative-fiber-of-the-ordinary-salem-subset-sums.md)

## Why the time must have this order at the chosen prefix

The entropy of the native position after $s$ unrestricted steps bounds $`-\log\mu_m^{*2s}(1)`$ above, since the return is the collision probability of the symmetric $s$-step law. Reduction can only increase this collision probability. For each prime $P$ the valuation of the position has mean zero and expected absolute value at most $C_K\min(s/q,\sqrt{s/q})$, by independence, symmetry and the single-step tail. For an integer variable of expected absolute value at most $v$, entropy is $O(v(1+\log(1/v)))$ for $v\le1$ and $O(1+\log(1+v))$ otherwise. This follows by comparing its absolute value with a geometric law of the same mean and paying at most $\Pr(Z\ne0)\log 2$ for its sign. Conditioned on all prime valuations, the archimedean logs of the position are $O_K(sm)$, so its unit ambiguity costs $O_K(\log(2+sm))$ entropy.

For $s\le\sqrt n$ the entropy is already $O_K(s\log n)$. For $\sqrt n\le s\le n$ the contribution from primes $q\le s$ is $O_K(s/\log n)$, by summing $1+\log(s/q)$ using the prime count. For $s<q\le Y$ split into dyadic intervals. Each contributes $O_K((s/\log n)(1+\log(q/s)))$ with $q$ at its lower end. The total entropy in this range of times is
```math
          O_K\left(\frac{s}{\log n}(1+\log^2(n/s))+\log n\right).
```
This proves the sublinear-time bound. For $s\ge n$ the same calculation gives entropy $O_K((n/\log n)(1+\log(s/n))+\log(2+sm))$.

At the chosen $X\asymp_\beta n$ we also have $1-\rho_{n,m}\gg_\beta1/\log n$. Indeed for a normalized nonnegative top vector $f$, project $f^2$ to the $i$-th tagged prime valuation of a native long endpoint, a nonnegative integer of mean $M_i$. Every ratio in row $i$ of the rectangle increases that valuation by one on the group. The correction $v$ is prime to the tagged primes at large $n$. The one-step affinity deficit on the half-line is at least $c/(1+M_i)^2$. To see this, at least half the probability lies below $2M_i+2$. For its square root telescope from zero at index $-1$ and apply Cauchy–Schwarz to bound this mass by $O((1+M_i)^2)$ times the one-step Dirichlet form. Projection increases affinity; equivalently, on active edges Cauchy–Schwarz by layers gives this same upper bound on the original affinity. Since $\sum_i M_i\le(nH+O_K(\log n))/\log(bX)$, the average of the $M_i$ stays bounded. The disjoint rectangle rows and convexity give deficit at least $c_\beta k l/|D_m|\gg_\beta1/\log n$. The prime graph has the same edges, since both endpoint products in any edge comparison have word widths at most $n$ and $2H<\log2$. Hence $2s\log\rho_{n,m}$ dominates the entropy upper bound negatively when $s/n\to\infty$, as asserted.

At an arbitrary high-order mark the entirely finite test can maximize $B_{n,m}(s)$ over $m,s\le n$. An absolute $b>0$ giving $\log B_{n,m}(s)\ge bn/\log n$ somewhere in this rectangle whenever the ordinary support has size below $\exp(cn)$ for an absolute $c>0$ would prove Lehmer. The theorem above establishes the required order for a specified family, with constants depending on the source. [Ordinary finite criterion](the-largest-multiplicative-fiber-of-the-ordinary-salem-subset-sums.md#a-finite-target-for-the-full-gap)

## A test using just the short endpoint list and one multiplicative moment

There is also a walk that samples directly from the binary sums. For any finite abelian group, let $S$ be a nonempty list of distinct nonzero short endpoints, $Y=|S|$, and let $\nu$ be the law of $U/V$ for independent uniform $U,V\in S$. Write $\rho$ for its top eigenvalue on the long endpoints. With $s=\lfloor Y/8\rfloor$ and $r=2s$, the denominator of the certificate is exactly
```math
         \nu^{*2s}(1)=Y^{-2r}
          \#\{(u_1,\ldots,u_r,v_1,\ldots,v_r)\in S^{2r}:
                           \prod_j u_j=\prod_j v_j\}.
```
Equivalently this is the mean over multiplicative characters of $|Y^{-1}\sum_{u\in S}\chi(u)|^{2r}$. Both the step measure and the time thus follow from the short list without selecting any directions.

Here is a finite sufficient condition for this moment to be small. Suppose $S$ contains $k$ tagged elements with $k\to\infty$. Assume that the largest atom for the product of $\lfloor k/16\rfloor$ independent uniform tags has probability at most $e^{-\gamma k}$ for some fixed $\gamma>0$. Among the $2s$ numerators, the number $M$ of tags is binomial with mean $(1/4+o(1))k$. Except with probability $e^{-c k}$, one has $M\ge\lfloor k/16\rfloor$, for an absolute $c>0$. Condition on their locations, the other numerators, and all denominators. The remaining draws are uniform on the tags, and convolution cannot increase the largest atom. Thus $`\nu^{*2s}(1)\le e^{-c k}+e^{-\gamma k}`$. For a sufficiently small $c_\gamma>0$, the bound $1-\rho\le c_\gamma k/Y$ now implies $`\log(\rho^{2s}/\nu^{*2s}(1))\gg_\gamma k`$. In particular $k\gg n/\log n$ with absolute constants suffices at a slow prime mark.

At every fixed Salem radical in the theorem, choose the *first* prefix with $|A_m|\ge a' n$ for a sufficiently small fixed $a'>0$. The doubling bound for adjoining one binary digit and the balanced boxes give $Y\asymp_K X_m\asymp_K a'n$. The same sine vector gives $1-\rho\ll_K (X_m/n)^2/\log X_m+O_K((\log n)^2/n)$ for the pair-sampling law: the probability of a valuation of magnitude at least $j$ is $O_K(q^{-j})$ by applying the short-endpoint packing bound to either independent draw. The $k\asymp_K X_m/\log X_m$ tagged numerators constructed above give tag products of length $\lfloor k/16\rfloor$ with largest atom at most $(1/16)^{\lfloor k/16\rfloor}$, by the same multiset and norm comparison. Taking $a'$ small gives the required eigenvalue bound, so this specific choice of $S$ and $s$ also certifies $\log B\asymp_\beta n/\log n$ both natively and at the natural prime width. The tags are used in the proof; the graph and the displayed moment use all endpoints with their uniform probabilities. The only source-specific choice in this prescription is $a'$, and the proven lower coefficient is still source-dependent.
