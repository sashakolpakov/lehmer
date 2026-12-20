# Charging several grids on the same random subset

The entropy cost for a return can count several angular grids at once. A site with high posterior cosine mean need not have any one prescribed difference with high mean. We provide many choices there and average the corresponding vectors. This recovers the original direction in the continuous covariance calculation. The observation operator is the same for all the choices on its grid.

## Setup and conclusion

Use the [selected inputs](all-short-strides-at-one-near-minimum-in-the-original-prime.md#the-finite-conclusion) and the [biased mask law (2)](fractional-collision-moments-from-a-short-description-of-site-weights.md#an-inequality-under-biased-sampling). The lifting unit has degree $d$, log measure $H\to0$, $M\sim nH$ and $d\ln n=o(M)$. All the auxiliary experiments are at the unit. Take fixed $K$ and denominators $m_1,\ldots,m_K=o(n)$. There are disjoint conjugation-invariant parts of the contracting roots indexed by distinct nonempty subsets $P$ of $[1,K]$. Their respective masses are $h_P\asymp H$. Suppose

* on part $P$ the grid parameter is at most $H^\gamma$ at each $m_j$ with $j\in P$, for fixed $0<\gamma\le1$,
* at $`m_P^*=\max_{j\in P}m_j`$ the [continuous spectral measure](grid-transfer-for-the-continuous-covariance.md#statement) $\nu_P$ of that part satisfies

~~~math
           \int e^{\mathrm i l m_j y}\,d\nu_P(y)=o(1)
                 \quad(j\notin P,\ l\ge1\text{ fixed}).             \tag{1}
~~~

We construct observations to use alongside the [moving projection](a-moving-projection-for-distant-differences.md) on a disjoint group of contracting roots. The latter group can be absent. Use the same conventions for posterior means $m_i^-$ and the set $`B_J^-=\{i\in J:m_i^-\ge2\eta\}`$ at any fixed $0<\eta<1/4$. The new observations give a region $U_P$ for each part, with the following estimates for any prescribed $\epsilon>0$.

~~~math
 \boxed{\begin{aligned}
        \mathbb E|B_J^-\setminus U_P|&\le\epsilon M+o(M),
        \\ \mathbb E D_{\rm grids}
              &\ge\sum_P h_P\mathbb E|U_P|-\epsilon M-o(M).
 \end{aligned}}                                                       \tag{2}
~~~

Here $D_{\rm grids}$ is the sum of conditional relative entropies of certain positions only, in a common ordering interleaved with the probes. The regions can be chosen from a joint list depending only on a seed independent of $J$, of expected length $\exp(o(M))$. The observation rates for the grids can be arbitrarily small fixed positive multiples of $H$ per site. The estimates in (2) are in the input limit at fixed rates.

## Separating the parts with families of differences

On each part $P$ abbreviate $`m=m_P^*`$ and use its [continuous coordinates](grid-transfer-for-the-continuous-covariance.md#statement) $A_P,S_P,v_P(s)$ at that denominator. In this section only write $A,S,v(s)$ for these operators and vectors. Thus $`\|A\|\le H^\gamma`$, $S^m=e^{-A}$, $S$ is a contraction, $`\|v(s)\|^2=2`$ and the image of the reading at $i$ is $S^i v(0)=e^{-iA/m}v(i\bmod m)$, with $i$ an integer index. We use the real space of conjugation-compatible vectors. For all $j\in P$,

~~~math
                  \|I-S^{m_j}\|\le 3H^\gamma
~~~

by the [largest denominator estimate (8)](separating-finitely-many-grids-with-integer-polynomials.md#filters-and-the-estimates-between-different-parts).

Choose positive integers $r_1=1,r_2,\ldots,r_K,p$ successively with $\gamma r_{l+1}>4Kr_l+12$ and $\gamma p>4Kr_K+12$. A shape of type $P$ is

~~~math
      F(X)=\prod_{j=1}^K\prod_{l=1}^{p_{Pj}}(1-X^{m_j u_{jl}}),
       \qquad p_{Pj}=\begin{cases}
             r_{|P|}& j\in P,\\ p& j\notin P,
           \end{cases}
                \qquad 1\le u_{jl}\le C.
~~~

Here $C$ is a sufficiently large fixed integer chosen later. The probe shapes will have $p$ factors for **every** $j$, with their own fixed bound on the integers $u_{jl}$. We allow distinct lists as labels, even if their readings agree.

Use the single operator

~~~math
        L_P=(A+H^2 I)^{-1}
             \prod_{j\in P}(I-(1-H^4)S^{m_j})^{-r_{|P|}},
          \qquad G_{P,F}=L_P A F(S).
~~~

All factors commute. We have $`\|L_P\|\le H^{-2-4Kr_{|P|}}`$. For a probe shape or a shape of any other type $Q$,

~~~math
                          \|L_P F(S)\|\le H^6                         \tag{3}
~~~

eventually. Indeed if $j\in P\setminus Q$ there are $p$ small factors on grid $j$, and if $P\subsetneq Q$ there are at least $r_{|P|+1}$ on any grid of $P$. The probe has $p$ on each member grid. Each such factor costs $O(H^\gamma)$ and all other factors have norm at most two.


For type $P$ set $c_F=\prod_{j\in P,l} u_{jl}\ge1$. We have $`\|G_{P,F}\|=O_C(1)`$ and, uniformly over residues $s$,

~~~math
     c_F^{-1}G_{P,F}v(s)
          =\prod_{j\notin P,l}(I-S^{m_j u_{jl}})v(s)+o(1).           \tag{4}
~~~

Indeed for every member factor extract $(I-S^{m_j})$ and divide the remaining sum by $u_{jl}$. The normalized sum is $I+O_C(H^\gamma)$. Each remaining regularized ratio has norm at most $(1-H^4)^{-1/2}$ by the [contraction comparison](separating-finitely-many-grids-with-integer-polynomials.md#estimates-on-the-chosen-part). Their product differs from the identity by $o(1)$ on $v(s)$ by the same spectral argument. Explicitly the union of $d(m_j y)\le H^3$ for member indices, where $d$ is distance to $2\pi\mathbb Z$, has measure $O(KH^3/h_P)=o(1)$ by the [density bound](grid-transfer-for-the-continuous-covariance.md#the-spectral-density-on-the-line). Off this set each ratio differs from one by $O(H)$ on the circle. Use the [polynomial comparison](grid-transfer-for-the-continuous-covariance.md#averages-of-powers-of-the-contraction) and the estimate $`\|(I-A(A+H^2 I)^{-1})v(s)\|^2\le H^2/(2h_P)`$ from the same contraction calculation. All the other factors commute and have bounded norms. This proves (4).

Suppose at one start we have a product of lists, with $R$ distinct positive choices for each $u_{jl}$ and all combinations available. Average (4) over this product. For any nonmember factor its mean is $I-T$, where $T$ averages $R$ powers of $S$. By (1) and the polynomial comparison,

~~~math
                   \|T v(s)\|^2\le 2/R+o(1).
~~~

Indeed the cross terms in the circle integral involve nonzero bounded multiples of $m_j$. Telescoping the product of the mean factors, each of norm at most two, yields

~~~math
      \left\|\mathbb E_F[c_F^{-1}G_{P,F}v(s)]-v(s)\right\|
                           \le 2^{Kp}\sqrt{2/R}+o(1).                \tag{5}
~~~

The leading bound does not depend on $C$. We choose $R$ first.

## Observations and selection

Choose $\Delta\to\infty$ slowly enough that $H^\gamma\Delta^2=o(1)$ and $\Delta\max_j m_j=o(n)$. For each type $P$ take complete blocks of physical length $m\Delta$ in $[0,n)$, with $`m=m_P^*`$. For each block and each residue $s\bmod m$ the $\Delta$ positions form a cell $E$. For every shape $F$ of that type use the label $(P,E,F)$ with character factor

~~~math
         Y_{E,F}=\left(\frac1\Delta\sum_{i\in E}c_{i,F}\right)^2,
         \qquad c_{i,F}=\Re\chi(\alpha^i F(\alpha)).
~~~

The type index is understood throughout. Translates near the right end can extend beyond $n$. They are auxiliary labels at the unit and only their starts need fit. Include the factor $\exp(\xi H\Delta(Y_{E,F}-1))$ in the initial character density and observe a Poisson count with mean $\xi H\Delta Y_{E,F}$ given the character, independently across the list. Here $\xi>0$ is fixed. The [observation calculation](adding-grid-and-spread-contributions-at-the-ordinary-mask-threshold.md#observed-counts-and-the-remaining-digit-experiment) gives posterior powers of $Y_{E,F}$ and an initial normalizer cost $O_C(\xi M)$. The character law has nonnegative Fourier coefficients at all the stages used there, also on omitting one ordinary factor. Each observed event gives two independent uniform positions in its cell with independent fair signs in the reference digit law.

For this part use time in units of $m$ and put

~~~math
      D(u)=e^{-uA}e^{-uA^*},\quad w_s(u)=e^{-uA}v(s),\quad
      T=\Delta\lfloor n/(m\Delta)\rfloor,\quad \mu=mh_P .
~~~

For a cell ending at $t$ and a fixed sign $\sigma$, the transformed, translated vector at $i\in E$ is

~~~math
          Y=-\sigma L_P F(S)(w_s(i/m)-w_s(t)).
~~~

There is a fixed update $W_{E,F}$ such that, for $V\succeq D(t)$ and centered Gaussian densities,

~~~math
 \begin{aligned}
      \mathbb E_{i\in E}\varphi_V(z-Y)
          &\le C_0\varphi_{V+W_{E,F}}(z),
      \\ W_{E,F}&\succeq \Delta^2 G_{P,F}w_s(t)(G_{P,F}w_s(t))^*,
           \qquad \mathrm{tr}\,W_{E,F}\le C_0\Delta^2 .
 \end{aligned}                                                       \tag{6}
~~~

This is the [one-cell comparison](ordinary-random-masks-on-an-angular-grid-of-unbounded-size.md#an-observation-within-one-cell) with $G_{P,F}v(s)$ in place of $v(s)$. Indeed $Y$ is the signed integral of $e^{-uA}G_{P,F}v(s)$ from $t$ to $i/m$. After applying $V^{-1/2}$ the Taylor bounds still hold with a fixed constant by commutation, $`\|G_{P,F}\|=O_C(1)`$ and $`\|V^{-1/2}e^{-tA}\|\le1`$. The rounding error is bounded and the higher terms are $O_C(H^\gamma\Delta^2)$ in summed norm. The constant $C_0$ may depend on all fixed shape bounds.


Use the [backward selection](covering-the-occupied-sites-by-observed-grid-cells.md#the-covering-estimate) independently for each part. Start with $V=D(T)$ and move backwards with $D(u)$ plus all previously selected updates. At time $t$ examine every cell and shape in that block having positive count, in a fixed order. Select it if

~~~math
                      \|V^{-1/2}G_{P,F}w_s(t)\|\ge\Delta^{-2/3},
~~~

adding its update (6) immediately. Retain a single position from the first pair at each selection. With $V_t$ the covariance after these updates, call a label active when the tested norm with $V_t$ is at most $\Delta^{-2/3}$. Every positive count is active by (6). The number of selections is at most $l_0=O(M/\ln\Delta)$, since each increases the log determinant by at least $\ln(1+\Delta^{2/3})$, the initial log determinant is $-2\mu T$ and the end value is at most $d\ln(1+C_1 n\Delta^2)=o(M)$.

Fix a small $\zeta>0$ and define $U_P$ to consist of all positions of cells satisfying

~~~math
                            \|V_t^{-1/2}w_s(t)\|\le\zeta .           \tag{7}
~~~

The selected labels determine the active labels and $U_P$ by replaying the updates. Propose Poisson counts of means $\xi H\Delta$ independently of the mask and character before thinning as in the [short description construction](fractional-collision-moments-from-a-short-description-of-site-weights.md#a-short-description-independent-of-the-mask). There are at most $C_2 n/\Delta$ labels over all types. The expected number of candidate lists is at most $\sum_{j\le 2^K l_0}(C_2\xi nH)^j/j!=\exp(o(M))$. This uses a deterministic examination order on each grid. Proposals are auxiliary seeds excluded from the posterior and the insertion comparison.

## High means are covered

Write $m_{i,F}$ for the posterior mean of $c_{i,F}$ and $m_i$ for the ordinary site mean. We have

~~~math
           \mathbb E\sum_{(E,F)\ {\rm inactive}}\ \sum_{i\in E}
                              m_{i,F}=o(n).                          \tag{8}
~~~

Indeed at fixed character and mask let $\lambda_{E,F}=\xi H\Delta Y_{E,F}$. For each candidate selection the probability of all selected labels having positive counts and all its inactive labels having zero counts is at most the product of the selected $\lambda_{E,F}$ times the exponential of minus the sum of inactive $\lambda_{E,F}$. The products sum to $\exp(o(M))$ as an upper bound by the same factorial estimate. Thus the expected sum of inactive $\Delta Y_{E,F}$ is $o(n)$ by boundedness after division by $n$. The active flags are observed. Conditional Jensen on each cell and Cauchy–Schwarz give (8), using nonnegative means.

Apply the [box lemma](difference-boxes-with-positive-means.md#statement) to the sites $m_i\ge\eta$ with the shifts $m_j$ repeated $p_{Pj}$ times. Choose $R$ so the bound in (5) is below $\zeta/2$ eventually. Outside an arbitrarily small fixed fraction $\omega$ of the $n$ sites, every site in this high-mean set has $R$ larger choices in each coordinate of its box. Indeed take the uncovered fraction below $\omega/2$ and the side length larger than $2KpR/\omega$, dropping the last $R$ coordinate values in each direction. This fixes $C$ by the box lemma, taking the maximum over the types. Every such site $i$ has all shapes in a product as in (5) with $m_{i,F}\ge\eta^{2^{Kp}}/2$.

Apart from the incomplete block and $o(n)$ sites in expectation by (8), all those labels are active. Apply $V_t^{-1/2}e^{-tA}$ to (5). Its norm is at most one. Since $c_F\ge1$, the left vector being averaged has transformed norm at most $\Delta^{-2/3}$ for each choice. Thus (7) holds. We have shown

~~~math
                 \mathbb E\#\{i\notin U_P:m_i\ge\eta\}
                                 \le\omega n+o(n).
~~~

The [insertion comparison](fractional-collision-moments-from-a-short-description-of-site-weights.md#covering-the-positions-where-the-ordinary-cost-is-small) costs a factor at most $2bH$ for the mask constant $b$. This proves the first line of (2) by taking $\omega$ sufficiently small.


## A single order for all the information terms

First expose all signs of the grid positions, the unretained positions, and all other digits except the probes. Order each retained position by the **left** endpoint of its physical block, and each probe by its starting exponent. Process events in increasing order, taking positions before probes at ties. Within a grid block use reverse selection order and fix all remaining ties deterministically. In particular when testing any probe, the starts of all future position labels are at least the start of the probe. Every grid shape has nonnegative exponents.

Compute a separate Gaussian comparison for each $P$ in this one order. On that part apply $-L_P$ to the vector reading and add the translations for its own retained positions as in (6), known from the signs. The residual of the prescribed equality is known at every stage from the past. Other types have no translation here.

In forward order, just before processing the events of each physical block of $P$, advance the continuous clock of $P$ from $t-\Delta$ to $t$, its **right** endpoint in local units. Then freeze it there during the block. Keep the clock at $T$ on the incomplete remainder. The comparison covariance is constructed backwards, including the updates (6) on this part and the following extra updates for positions on other grids and probes.

At an event with physical scheduling index $i_0$, the clock $u$ of this part satisfies $u\le i_0/m+\Delta$. A possible actual starting exponent $i$ is at least $i_0$. Thus for a shape of any other type or a probe, the transformed vector $y=-L_P F(S)S^i v(0)$ satisfies, whenever $V\succeq D(u)$,

~~~math
             \|y\|,\ \|V^{-1/2}y\|
                    \le\sqrt2 H^6 e^{\Delta H^\gamma}\le2H^6
~~~

by (3), contractivity and commutation with $e^{-uA}$. Include the update $`H^{-3}yy^*`$ for a probe, or the sum of these updates for **every possible** starting position of a retained label of another type. There are $O_C(n)$ individual vectors in all since only one position per cell and shape is retained. The log density gain at such a step, removing its update $W$ in forward order, is bounded pointwise by

~~~math
         \ln\frac{\varphi_V(z-b' y)}{\varphi_{V+W}(z)}
               \le \tfrac12\mathrm{tr}(V^{-1} W)
                                      +\tfrac12 H^3 |b'|^2 .
~~~

This is the [quadratic splitting bound](covering-the-occupied-sites-by-observed-grid-cells.md#simultaneous-bounds-for-the-shifts), valid simultaneously for all possible choices. Here $b'$ is the sign at a position or the signed probe count. The trace terms total $O_C(nH^9)$. The other terms are $o(M)$ in mean since the expected sum of squared probe counts conditional on a return is $O_C(nH)$ by Poisson insertion. Extra updates are used only for comparison. They can only lower the norms in (7).

On the continuous segments the total log determinant decrease in forward order is bounded by

~~~math
             2\mu T-2h_P|U_P|+(\zeta+o(1))^2 n h_P .
~~~

Indeed the derivative in backwards time is $`\mu\mathbb E_s\|V^{-1/2}w_s(u)\|^2`$, at most $2\mu$. At a cell in (7) the norm throughout its continuous segment is at most $\zeta+\sqrt2(e^{H^\gamma\Delta}-1)$, since in backwards order the whole block of updates has already been included and the covariance dominates $V_t$. This accounts for exactly $\Delta$ sites in each such cell. Advancing the clock **before** the events in forward order is what makes this comparison valid with unequal block lengths.

Finally telescope the log Gaussian density of the residual, exactly as in the [interleaved entropy calculation](covering-the-occupied-sites-by-observed-grid-cells.md#the-order-of-the-comparisons). The initial covariance dominates $I$ and the final residual is zero with covariance $D(T)$, so the gain is at least $\mu T$. Continuous segments contribute at most half their log determinant decrease. For a retained position of type $P$, (6) bounds its expected gain by its conditional relative entropy against the uniform law plus $\ln C_0$. The losses $l_0\ln C_0$ and those from the other events are $o(M)$ in mean. Hence the sum of the conditional relative entropies on this type alone is at least

~~~math
                   h_P\mathbb E|U_P|-\tfrac12\zeta^2 n h_P-o(M).
~~~

These terms for different types are disjoint in the common chain rule. Sum and choose $\zeta$ sufficiently small to obtain the second line of (2). The choices in (5) and (8) were made after fixing $\zeta$ and before taking the input limit.
