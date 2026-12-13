# Connected sets of failing pairs at every exact order

Let $p$ be prime, $n=\lceil\log_2 p\rceil$ and $a=\lfloor\log_2 n\rfloor$. Mark $y\in\mathbb F_p^\times$ if fewer than $\delta a$ of its first $a$ powers can be retained under the nonempty weighted cap. Here each nonempty subset $S$ contributes $2^{-|S|}$ to its sum, and the cap is one at every residue. Choose $\sqrt a\le Q=o(a)$, a nonempty set of primes in $[Q,2Q]$, and put $t=a/Q$. At an exact order $R>\sqrt p$ dividing $p-1$ and coprime to the steps, a center is a marked $y$ having a marked predecessor of this order under at least one of the prime power maps. One may instead require a predecessor for every step. A single step $q$ gives precisely the images of the failing pairs $z,y=z^q$. [Prime-step graph and forced centers](prime-power-steps-split-the-failing-multipliers-into-stars.md)

At each such order form a second graph whose vertices are these centers. Join distinct $y,z$ if

```math
          y^u=z^v,\qquad 1\le |u|,|v|\le\lceil t^8\rceil ,
                         \qquad u,v\in\mathbb Z .                        \tag{1}
```

Let $L_p(\delta)$ be the largest number of vertices in a connected component, maximizing over eligible odd squarefree orders, with zero for an empty maximum. The count is computable from the prime field. There is no upper cutoff on $R$ other than $R\mid p-1$.

* If one eligible input strictly fails the retention threshold $\delta$, then $L_p(\delta)\ge c t$ on a positive proportion of primes in every sufficiently large dyadic interval, for a constant $c>0$ depending on the failure. This also holds for the graph on centers with all predecessors present.
* Fix $0<\delta_0<0.67$. At every sufficiently large prime, simultaneously for every $0<\delta\le\delta_0$ and every tested order, each component is a clique. Its size is

```math
    \ll_{\delta_0}\delta t
               \exp\!\left(-c_{\delta_0}\delta^{-1/3}\ln(2/\delta)\right)
          \qquad(c_{\delta_0}>0).                                       \tag{2}
```

  The upper bound and clique assertion also hold at even and nonsquarefree orders.
* For every $D\ge2$ there is a fixed finite list of multiplicative lines, depending only on $D,\delta_0$. At a common reduction place, the largest component outside that list has size $O_{\delta_0}(t(\ln(2D))^{16}/D)$, uniformly over all orders and all sufficiently large primes. In particular the finite list approximates $L_p(\delta)/t$ with arbitrarily small uniform absolute error. A line here means the rational span of one nonzero multiplicative class of algebraic numbers modulo roots of unity.

Thus a sufficient finite-group target is to find one fixed positive $\delta<0.67$ for which the lower limit of the dyadic prime mean of $L_p(\delta)/t$ is zero. A positive uniform retention fraction implies this target with zero vertices at a smaller threshold. Bound (2) makes its pointwise upper bound arbitrarily small as $\delta$ decreases. The required vanishing at a fixed threshold remains open.

## Why one connected component is forced

The prime-step transfer supplies one $x$ of odd squarefree order $R>\sqrt p$ and the centers $y_j=x^{1/j}$ within its cyclic subgroup for all $1\le j\le c_1t$ coprime to $R$. A fixed positive fraction of these indices are coprime, and all required predecessors are present. One may decrease $c_1$ to be at most one before counting. The index one gives the center $x$ itself, and $y_j^j=x$. Thus every one of the distinct $y_j$ occurs in the same component by (1), including when an order exceeds $p^\nu$ for a prescribed $\nu<1$. This proves the prime-proportion assertion. [Inverse indices simultaneously coprime to the order](a-ramification-independent-factor-budget-for-the-squarefree-order-test.md#positive-density-primes-with-a-prescribed-set-of-inverse-indices) · [Complete predecessor count](prime-power-steps-split-the-failing-multipliers-into-stars.md#counting-centers-at-one-exact-order)

## Reading the exact multiplicative lines in the prime field

Every center has a native monic irreducible unit polynomial of degree $d\le B=\lfloor\delta t\rfloor$ and logarithmic Mahler measure $0<H<U_\delta$, where

```math
                  U_\delta=\frac{(\ln 23)\delta}{2(0.67-\delta)} .
```

These bounds are uniform through $\delta_0$. Indeed first lift the endpoints of any edge at $\delta_0$. The degree of the source is $q$ times the degree of its center and at most its actual dissociated rank. Each endpoint marked at $\delta$ has dissociated rank less than $\delta a$ and the signed-support estimate gives the displayed measure cap at this smaller threshold. [Degree across one prime step](prime-power-steps-split-the-failing-multipliers-into-stars.md#the-degree-across-a-prime-step)

Fix one reduction place on $\overline{\mathbb Q}$ over $p$ and choose for each center a root of its native polynomial above that residue. All edges in (1) lift simultaneously with these choices. Indeed for the two native polynomials take the product of $\alpha_i^u-\beta_j^v$ over all conjugate pairs on which it is nonzero, with empty product one. This is a nonzero rational integer by Galois invariance and integrality of units and their inverses. Its log absolute value is at most

```math
             B^2\ln 2+B U_{\delta_0} (|u|+|v|).
```

This follows by majorizing each factor by $2\max(1,|\alpha_i^u|)\max(1,|\beta_j^v|)$ and using the equal measures of a unit and its inverse. The upper bound is $O_{\delta_0}(1+t^9)<\ln p$ at all sufficiently large primes. This single bound applies individually to every tested pair of indices and labels. If one nonzero conjugate difference vanished at the common place, the integer would be divisible by $p$, which is impossible. Consequently any lifts of endpoints joined by (1) give the same rational multiplicative line. [Conjugate products for short power equations](which-fractional-powers-can-miss-a-determinant-at-one-exact-order.md#a-simultaneous-sieve-for-the-products-of-the-exponents)

Conversely, suppose the lifts $\alpha,\beta$ of two centers lie on the same line. In $K=\mathbb Q(\alpha,\beta)$, a field of degree at most $B^2$, the free abelian group of units modulo torsion has cyclic intersection with this rational line. Thus $\alpha=\zeta w^i$ and $\beta=\xi w^j$ for a unit $w\in K$, roots of unity $\zeta,\xi\in K$, and nonzero signed integers $i,j$. Write $h$ for absolute logarithmic height and $e=[\mathbb Q(w):\mathbb Q]$. Voutier's bound $e h(w)>2/\ln^3(3e)$ gives $h(w)>2/(B^2\ln^3(3B^2))$. As $h(\alpha),h(\beta)\le U_{\delta_0}$, this bounds $|i|,|j|$ by $O_{\delta_0}(B^2\ln^3(3B^2))$. For the order $m$ of the group of roots of unity in $K$, we have $\varphi(m)\le B^2$ and $m\le2B^4$ by $\varphi(m)\ge\sqrt{m/2}$. Hence $\alpha^{mj}=\beta^{mi}$ with both absolute exponents at most $O_{\delta_0}(B^6\ln^3(3B^2))\le t^8$ for sufficiently large $t$. Reduction gives (1). Therefore, at each order the partition by connected components agrees exactly with the partition by multiplicative lines, and all pairs of distinct vertices in each component are adjacent. [Voutier, Corollary 2](https://arxiv.org/pdf/1211.3110#page=4)

The same clique partition is already obtained by replacing $\lceil t^8\rceil$ in (1) with $\lceil t\ln^6(2t)\rceil$. To see this, write $d_\alpha=\deg\alpha$, $d_\beta=\deg\beta$. The cyclotomic field $\mathbb Q(\mu_m)$ lies in $K$, so the degree $D_m$ of $w$ over $\mathbb Q(\mu_m)$ is at most $d_\alpha d_\beta/\varphi(m)$. The relative height inequality over this abelian extension of $\mathbb Q$ gives $1/h(w)\ll D_m\ln^4(2D_m)$. Therefore
```math
       m|i|=\frac{m h(\alpha)}{h(w)}
              \ll U_{\delta_0} d_\beta\frac{m}{\varphi(m)}\ln^4(2B),
```
and the analogous bound for $m|j|$ uses $d_\alpha$. By factoring over the primes dividing $m$, we have $m/\varphi(m)\le\zeta(2)\prod_{q\mid m,\ q\ {\rm prime}}(1+1/q)\le\zeta(2)(1+\ln m)$. Since $m\le2B^4$, both absolute exponents are $O_{\delta_0}(B\ln^5(2B))$. The extra logarithm in the stated prime-field cutoff absorbs the fixed constant when $t\to\infty$. [Relative height inequality at the rational ground field](https://www.esi.ac.at/preprints/esi1848.pdf#page=4)

## Counting and uniformly approximating components

On any one line, the uniform rank-one exact-order bound gives $O_{\delta_0}(B)$ distinct reductions at a prescribed order. If a center is required to have minimum power degree $`d_*(\alpha)=\min_{j\ge1}[\mathbb Q(\alpha^j):\mathbb Q]\ge D`$, the sharper bound along the same line is

```math
             O_{\delta_0}\!\left(\frac{B}{D}(\ln(2D))^{16}\right).
```

For $D>B$ this count is zero. The minimum power degree, and even the minimum power field at the chosen embeddings, is constant on each line. Indeed two representatives have equal nonzero integer powers. Raise that common value to a further power killing all torsion ratios of conjugates of both representatives. Their resulting equal powers then generate their respective minimum fields. The constants in the count are uniform in the line, reduction place and order. The measure-preserving class product of $\alpha$ is a nontorsion unit of degree $`d_*(\alpha)`$ on the same line and with measure $H(\alpha)$. For $`d_*<D`$ there are only finitely many such products at $H\le U_{\delta_0}$, by the elementary degree and coefficient bound. Their lines, including those of all their conjugates, give the stated finite list. If a component lies outside this list every one of its members has $`d_*\ge D`$, giving the uniform approximation. In particular taking the maximum over the listed lines only can decrease the global maximum by no more than the stated error, at every prime.

Finally Voutier's main bound applied to the class product gives $`d_*\ge\exp(c_{\delta_0}\delta^{-1/3}\ln(2/\delta))`$ at sufficiently small $\delta$, since $H(\alpha)\le C_{\delta_0}\delta$. Substitution for $D$ in the rank-one bound, absorbing the logarithm into half the exponential and using $B\le\delta t$, proves (2). The estimate $O_{\delta_0}(B)$ covers the remaining compact range of thresholds. [Uniform count on a multiplicative line and measure-preserving class product](../../research/lehmer-mahler-measure/bounded-multiplicative-rank-gives-a-linear-count-at-one-exact-order.md) · [Derivation of the minimum degree from the threshold](a-linear-mean-bound-for-centers-at-orders-below-a-fixed-power-of-the-prime.md#a-uniform-saving-as-the-failure-threshold-decreases)

## Arbitrarily small maxima on a positive proportion of primes

Fix $0<\delta<1/2$. Use a single prime step $q=Q$, or every prime step in $[Q,2Q]$ with the requirement that all predecessors be present. For every fixed $\varepsilon>0$, a positive lower proportion of primes in every sufficiently large dyad satisfy

```math
                          L_p(\delta)<\varepsilon t .
```

All eligible odd squarefree orders above $\sqrt p$ are tested simultaneously, through $p-1$. One may also require an admissible scalar reduction of any one prescribed fixed nontorsion unit on those primes.

Indeed first choose $D$ so large that the bound for any line outside the finite list is less than $\varepsilon t/2$. Take the rational span $V$ of the classes on the finitely many listed lines, including all conjugates, so $V$ is finite dimensional and Galois stable. The finite-family small-maximum theorem gives a positive lower proportion of primes at which the number of complete centers with lifts in $V$ is less than $\varepsilon t/2$ at every tested order, with the stated extra condition on an anchor if desired. It enforces common divisibility of the fixed reduced seed orders by chosen small primes, reducing the proportion of allowable inverse indices. Each component either lies on a listed line or satisfies the tail estimate. This proves the assertion. The proportion may depend on the threshold, the requested tolerance and the prescribed unit. Positive-proportion small values of $L_p(\delta)/t$ are compatible with positive values of its prime mean. [Simultaneously suppressing inverse-index counts in a finite family](which-exact-order-contains-the-most-inverse-power-centers-from-one-line.md#small-maxima-in-every-fixed-finite-rank-family)
