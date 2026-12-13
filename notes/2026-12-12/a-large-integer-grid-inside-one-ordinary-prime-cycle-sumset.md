# A large integer grid inside one ordinary prime-cycle sumset

Let $S_m$ be the ordinary binary subset sums of $1,x,\ldots,x^{m-1}$ at an invertible multiplier in a prime field or at an algebraic unit. Take $J\ge2$ disjoint packets of $d$ sites each in those original positions. They need not exhaust the positions. For $1\le r<J$, some packet $I$ admits a translate of the evaluation of a set $`G\subseteq\{0,\ldots,r+1\}^d`$ **inside this single $S_m$**, with

```math
       |G|\ \ge\ (r+2)^{\,d-
            \frac{r^2\log|S_m|}{J(r+1)\log 2}} .                        \qquad (1)
```

Each grid point has a binary realization using the original digits. The displayed cardinality counts distinct ordinary endpoints if the evaluation on the enlarged digit box at the chosen packet is injective. In particular one may prescribe a shape with $J$ disjoint translates on which $`\{0,\ldots,r+1\}^d`$ evaluates injectively at the original prime multiplier. Translation multiplies by a nonzero scalar, so the cardinality conclusion holds at every possible packet choice. At a characteristic-zero unit of degree $d$, every packet of $d$ consecutive positions is an integral power basis up to a common unit, and all integer boxes are injective. If the original full binary partition is faithful at a reduction, every distinct *realized* native grid point also survives there, since any collision would be a collision of its two original binary representatives.

For consecutive packets with $J=\lfloor m/d\rfloor$ and $s=m^{-1}\log |S_m|$, the grid has at least $(r+2)^{(1-O(rs))d}$ points. In particular $r$ can tend to infinity if $rs\to0$ and $r<J$. The deficit in log cardinality is $O(rs\log(r+2)d)$, so $rs\log(r+2)\to0$ gives relative density $e^{-o(d)}$. These are localizations in one translated box with fixed power coordinates; a lower bound on the total cardinality of $S_m$ alone need not show where its elements lie.

## Disjoint ways to compensate changes of a whole packet

Choose one of the $J$ packets uniformly as $I$. Partition the others uniformly into labeled sets $R_1,\ldots,R_r$ of packets of fixed sizes $n_j$, differing by at most one. Assign independent fair bits to the original sites. For a realized word and partition, let $T_j$ be its subtotal on $I\cup R_j$, with the union interpreted as a union of sites. Define $`B_j\subseteq\{0,1\}^d`$ to consist of the settings of $I$ for which **some** settings on $R_j$ give that same subtotal. Write $a_j=\log(2^d/|B_j|)$.

Conditional on the collection $I\cup R_j$ of $n_j+1$ packets, the distinguished packet is uniform among them. Label their independent bit vectors $X_1,\ldots,X_{n_j+1}$. Their subtotal $T_j$ takes values in $S_m$ by padding outside sites with zero. For each possible distinguished index $i$ the conditional law of $X_i$ is supported on its compatible set, so
```math
  \mathbb E a_j\le I(X_i;T_j),\qquad
  \sum_{i=1}^{n_j+1} I(X_i;T_j)\le H(T_j)\le\log |S_m|.
```

The first expectation here fixes that distinguished index and that collection. The middle inequality follows from independence of the vectors and subadditivity of entropy conditional on $T_j$. Averaging back and using $n_j+1\ge\lceil J/r\rceil$ yields
```math
              \mathbb E\sum_{j=1}^r a_j
                  \le\log|S_m|\sum_{j=1}^r(n_j+1)^{-1}
                  \le (r^2/J)\log|S_m| .                                \qquad (2)
```

No independence between the different subtotals is needed. Fix a single realization at which the sum is no larger than this expected bound.

Write $\pi_I$ for evaluation of a coefficient vector on $I$, and $b$ for the reference bits there. Set the packet to any $`b_0\in\{0,1\}^d`$. For each $j$ independently choose $b_j\in B_j$ and use its compensating word on $R_j$, changing the total on those outside sites by $-\pi_I(b_j-b)$. These replacements are all compatible since the outside site sets are disjoint. After a fixed translation the resulting ordinary endpoint values therefore include the evaluation of
```math
 G=\{0,1\}^d+(\mathbf1-B_1)+\cdots+(\mathbf1-B_r)
                 \ \subseteq\{0,\ldots,r+1\}^d .
```

The sharp binary hypercube sumset inequality for $q$ summands gives $|A_1+\cdots+A_q|\ge(\prod_j |A_j|)^{\log(q+1)/(q\log2)}$. Apply it in the integer lattice with $q=r+1$, before evaluation. This gives the more precise exponent $d-\sum_j a_j/((r+1)\log2)$ in (1). Equation (2) finishes the proof. [Gonçalves and Radchenko, sharp lower bounds for sumsets in hypercubes](https://arxiv.org/abs/2607.01458)

## Fixing the packet in advance, including the first powers

Suppose now the $J$ packets are successive translates of the same shape by a common spacing. Then (1) holds at either **prescribed end packet** with the same constant, and at any prescribed packet with $2r^2$ in place of $r^2$. In particular the compensating sites may all lie strictly after the first consecutive power basis. The bound admits a joint version with separate compensating sites for many prescribed packets.

Here are the entropy details. Regard the independent binary vector on a packet as one random letter, and let $f(A)$ be the entropy of the sum on a set of packet indices $A$. Multiplication by a common power leaves this entropy invariant under translation. Adding a packet contributes its mutual information with the new sum; adding other independent noise can only reduce this contribution. Thus $f$ is nondecreasing and submodular. The same properties hold for $f_\theta(A)=\mathbb E f(A\cap R_\theta)$ with independent inclusion probability $\theta$. Its end marginal on a length-$`J`$ interval is at most $f_\theta([0,J))/J$: the increment from length $j-1$ to $j$ is the same at the left or right end and decreases with $j$. At a specified interior index keep only its longer one-sided interval, of length at least $J/2$, before removing it. Submodularity and monotonicity bound this marginal by $2 f_\theta([0,J))/J$. In both cases $f_\theta([0,J))\le\log|S_m|$.

For the fixed index the marginal equals $\theta$ times the expected mutual information of the full packet bit vector with its subtotal on that packet and an independent $\theta$-sample of the other packets. Color the other packets independently with $r$ labels and use $\theta=1/r$. Each color has the requisite law and the colors use disjoint sites. The same support-entropy bound as in (2) gives the stated prefixed version upon summing over colors; there is no penalty for random color sizes. This also covers $r=1$ directly. [Submodular sampling argument for prescribed single bits](../../solved-conjectures/research/lehmer-mahler-measure/how-slow-binary-growth-can-pass-every-local-independence-test.md#disjoint-ways-to-change-prescribed-bits-while-keeping-the-endpoint)

More generally prescribe $u$ disjoint packets in this translated list. Each requests $r$ private sets of compensation sites, all $ur$ sets mutually disjoint and avoiding the prescribed packets. Assign each other packet independently one of $ur$ labels, with $\theta=1/(ur)$. For a given request the sampled law is the original $\theta$-sample conditioned on avoiding the $u-1$ other prescribed packets. If $ur>1$ this increases its mean nonnegative information by a factor at most $(1-\theta)^{1-u}\le e$, using $u-1\le ur-1$. The case $ur=1$ was just proved. Summing the deficits over the requests gives, for some common partition and reference word, at most $2e(ur)^2\log |S_m|/J$. Let $G_i$ be the resulting concrete grid in packet $i$. Then one translate of the evaluation of the **Cartesian product** $G_1\times\cdots\times G_u$ lies in $S_m$, with
```math
 \prod_{i=1}^u |G_i|\ge (r+2)^{\,ud-
             2e(ur)^2\log |S_m|/(J(r+1)\log2)}.
```

Indeed all local replacements act on disjoint sites, so any combination of realized points is a single ordinary binary word. The product count gives distinct endpoints if the enlarged joint box is injective, or if the resulting native values are distinct and their original binary partition is faithful. For consecutive packets occupying essentially the whole width, the relative loss in the product's dimension is $O(urs)$.

## Full coordinate projections and their arithmetic scope

There is also an exactly filled coordinate projection. The family of coordinate sets shattered by $B_j$ (all patterns on the set occur as restrictions) has size at least $|B_j|$ by the Sauer–Shelah induction. It is decreasing under inclusion. The positive-correlation inequality for decreasing families under the fair product measure implies that their intersection has size at least $2^d e^{-\sum_j a_j}$. Comparing with the binary lower tail, this intersection contains a coordinate set of size at least $d/2-\sqrt{d\sum_j a_j/2}-1$. In particular if $r^2s\to0$ with $J=\lfloor m/d\rfloor$ and $d\to\infty$, there is a set of $(1/2-o(1))d$ basis coordinates on which $G$ projects onto the **entire** alphabet box of side $r+2$. Indeed every $B_j$ and the unrestricted packet independently realize every binary pattern there. In a native integral power basis this is an actual integer-linear projection of translated ordinary endpoint values. At a prime where only the binary packet is known to be injective, the coefficient-vector inclusion still holds, but enlarged-alphabet evaluation can identify distinct grid points.

At each local subtotal one may also sample the fair original word conditioned on its ordinary endpoint. Knowing this endpoint and the preceding packet bits leaves a definite branching count $N_i$ of completable alternatives for a next packet of $b_i$ sites. Choosing uniformly among those alternatives down the conditional tree proves $\mathbb E\prod_i(2^{b_i}/N_i)=|S_m|$ for any reading of all sites in successive packets. Thus the ordinary count controls actual simultaneous losses in branching along a typical reference word. [Bitwise identity and primitive carry directions](how-many-primitive-carry-directions-one-ordinary-word-exhibits-at-its-cuts.md)

## Keeping the localized grid at slow prime multipliers

In a dyad $X<p\le2X$ let $m$ be the binary width of $p$, and set $K=|S_m(x)|$. Take the slow marks of order greater than $m^{4/3}$ with $K\le T$, in either range of the prime merger sieve: $T=(2X)^\delta$ for fixed sufficiently small $\delta>0$, or $T\to\infty$ with $\log T=o(\log X)$. Outside $T^{1+o(1)}$ primes, every such mark admits a marked nontorsion source for which the foregoing localized grids retain a $1-o(1)$ fraction of their distinct native points. This holds simultaneously over all choices of side parameter and prescribed consecutive packets when the family of prescriptions has size polynomial in $m$. No enlarged-box injectivity assumption modulo that prime is required for this relative statement. [Lower-cost dyadic prime merger sieve](how-many-primes-can-merge-the-ordinary-cube-at-a-slow-multiplier.md#recovering-all-partners-of-a-typical-input)

Indeed the cited sieve supplies a source with native support size $K\le Y\le(1+\epsilon)K\le2T$ outside the indicated number of primes, and its candidate catalogue has $T^{o(1)}$ elements. One may take $\epsilon=(\log(2m))^{-2}$ by the quantitative proof. For each candidate of support size at most $2T$, choose one realized native grid per prescription **before** choosing the prime. For example choose the least indexed realization amongst those maximizing cardinality. Its $N\le Y$ distinct translated native values are all endpoints of width-$`m`$ binary words; fix one such word per value.

If any residue root at a given prime identifies the $N$ values into at most $(1-\epsilon)N$ distinct values, two independent uniform native grid values merge while distinct with probability at least $1/((1-\epsilon)N)-1/N\ge\epsilon/N$. For each prescribed distinct pair, every prime where a merger occurs at any scalar reduction divides the nonzero norm of the difference of its two binary representatives. Its log absolute value is $O(m\log(2m))$ uniformly over the bounded-measure catalogue, so there are only $O(\log(2m))$ such primes in the dyad for that pair. Averaging over the sampled pair shows that the number of bad primes for this grid is $O(N\log(2m)/\epsilon)$. The cost is independent of the enlarged digit range because the representatives use only ordinary binary coefficients.

Sum over all preselected grids and candidates; in the growing-cap case any dyad with eligible marks has $\log m=o(\log T)$ by the source height and degree bounds used in the same sieve. The total cost is therefore $T^{1+o(1)}$. For consecutive packets whose length is at most the native degree, (1) applies to distinct native grid values. At the surviving primes one may use $\log K$ in place of $\log Y$ in that lower bound, with an additional multiplicative $1-o(1)$ loss: $\log(Y/K)=O(\epsilon)$, $r^2/(J(r+1))\le1$, and $\epsilon\log(r+2)=o(1)$. This protects the chosen realized grids; exact preservation of the entire labeled cube is a stronger event.


## When one prescribed box accounts for the support exponent

Consider a sequence of native sources with $s=m^{-1}\log |S_m|\to0$ and degrees $d\le m$. The first $d$ binary digits are independent, so $d/m\le s/\log2$. Take $r=\lfloor1/(s\log(1/s))\rfloor$. Then $r<\lfloor m/d\rfloor$ eventually. At the first power basis the preselected-packet bound gives a single translated box portion $G$ satisfying
```math
 \log |G|\ge d\,[\log(1/s)-\log\log(1/s)-O(1)] .
```
Indeed $rs=O(1/\log(1/s))$, so the exponent loss in (1) costs $O(d)$ after multiplication by $\log(r+2)$. If $d\log(1/s)=(1-o(1))ms$, this one box accounts for $(1-o(1))\log|S_m|$ of the log cardinality. Equivalently its distinct values number $|S_m|^{1-o(1)}$. This conclusion concerns cardinality on the exponential scale. The same statement passes to the chosen scalar reductions under the preceding comparison of $Y$ and $K$ and the $1-o(1)$ survival fraction.
