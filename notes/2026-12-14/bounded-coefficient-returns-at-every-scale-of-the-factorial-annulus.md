# Bounded-coefficient returns at every scale of the factorial annulus

Let $p$ be an odd prime and let $g_0,\ldots,g_{a-1}$ be any sites in its additive group. Write $T=-\ln F$, where $F$ is the fraction of frequencies $v$ satisfying $|\sum_{j<a}e_p(vg_j)|\ge a-1$ and $e_p(t)=\exp(2\pi i t/p)$. Draw any simple graph on the positions and orient its $E$ edges arbitrarily. Write $y_e=g_j-g_i$ for the jump along edge $i\to j$, and let $\Lambda$ be the largest eigenvalue of the graph Laplacian. For every integer $q\ge2$ define

```math
 b_q=E-\mathop{\mathrm{rank}}_{\mathbb Q}\mathop{\mathrm{span}}
 \left\{u\in\mathbb Z^E:\ |u_e|\lt q,\ \sum_e u_e y_e=0\bmod p\right\}.
```

For every $Q=2^k$, $k\ge1$, and $\eta>0$, one has the finite bound

```math
 T\ \ge\ (\ln2)\sum_{i=1}^k b_{2^i}
                      -\eta E-2\Lambda Q^2/\eta^2.                     \tag{1}
```

The sum charges each missing direction at every digit scale where it is missing. On the factorial lists below it gives the full limiting exponent on radical extensions of every fixed base unit. On arbitrary lists it gives a necessary condition on small integer relations at every candidate for decay rate $1/2$.

## Counting through the residues of a digit

Fix a target for $\sum_e u_e y_e$ modulo $p$, and restrict the integer vector $u$ to a translated cube with $2^i$ consecutive allowed values per coordinate. Differences of solutions lie in the subspace in the definition of $b_{2^i}$. Its integral points form a free group of rank $E-b_{2^i}$, so the solutions occupy at most $2^{E-b_{2^i}}$ distinct parity vectors. Within each parity vector write $u=2w+\epsilon$. Since $p$ is odd, $w$ has one prescribed modular target, and its coordinates lie in a translated cube of side $2^{i-1}$. Starting with a one-point cube and iterating shows that the fraction of a $Q$-digit cube in any modular fiber is at most $2^{-\sum_{i=1}^k b_{2^i}}$.

Choose the digits independently across the edges, assigning digit $`j\in\{0,\ldots,Q-1\}`$ a probability proportional to $\rho^j$, where $\rho=\exp(-\eta/Q)$. A single digit $A$ has maximum probability at most $e^\eta/Q$. The largest endpoint probability, and hence the collision probability of two independent copies, is at most $\exp(\eta E)2^{-\sum_i b_{2^i}}$. Summing the geometric series gives, for any real $\theta$,

```math
 |\mathbb E e^{i\theta A}|^2
 \ge \frac{(1-\rho)^2}{(1-\rho)^2+2\rho(1-\cos\theta)}
 \ge \exp\left(-\frac{2Q^2}{\eta^2}(1-\cos\theta)\right).
```

The last step uses $2\rho/(1-\rho)^2=1/(2\sinh^2(\eta/(2Q)))$. At a qualifying frequency put $z_i=e_p(vg_i)$ and let $\bar z$ be their mean. Then $\sum_i|z_i-\bar z|^2\le2$. The Laplacian quadratic form therefore gives $\sum_e(1-\Re e_p(vy_e))=\frac12\sum_{i\sim j}|z_i-z_j|^2\le\Lambda$, with each edge counted once. Fourier inversion bounds the collision probability below by $F\exp(-2\Lambda Q^2/\eta^2)$. This proves (1). [Truncated geometric digits for angular tests](../../research/lehmer-mahler-measure/how-many-characters-stay-close-to-one-along-geometric-powers.md#independent-digit-costs-bound-the-number-from-above)

## What every graph must satisfy near the half rate

Take the factorial schedule $D=j!$, $a=D\lceil\ln D\rceil$ with the order, binary collision and degree tests specifying the retained prime marks $x$. The sites are the powers $x^i$. They lift to a nontorsion unit $\alpha$ of degree exactly $D$. If the graph has maximum degree at most a fixed $\Delta$, then for $q\le\sqrt D$ every bounded edge relation also holds at $\alpha$. Indeed its polynomial has degree below $a$ and each coefficient is at most $q\Delta$ in magnitude. The norm of a nonzero evaluation is at most $(a q\max(1,\Delta))^D M(\alpha)^{a-1}<p$ for all large $j$, since $M(\alpha)\le\sqrt a$ and $\ln p\gg2^a$. In particular $b_q$ is at least the rational rank of the native jumps. [Factorial schedule and digit tests](a-finite-half-rate-threshold-in-factorial-dimension.md)

Suppose the jumps span all $D$ native directions. Put $\eta=1/\ln D$, and take $Q$ to be the largest power of two at most $\sqrt D/\ln D$. For each dyadic $2\le q\le Q$, monotonicity of $b_q$ in (1) gives

```math
 (b_q-D)\ln q\ \le\ T-D\ln Q+\eta E+2\Lambda Q^2/\eta^2
             \ \le\ T-\tfrac12 a+D\ln\ln D+O_{\Delta}(D).             \tag{2}
```

Thus if $T/a\le1/2+\delta$, at every fixed $0<\theta<1/2$ one has $b_{\lceil D^\theta\rceil}\le (1+\delta/\theta+o(1))D$ for bounded $\delta\ge0$. The error is uniform over all graphs with the same degree bound and full native rank. If $T/a\to1/2$, even a single height $q=D^{o(1)}$ suffices to give $b_q=D+o(D)$ simultaneously for all these graphs. For example choose $\ln q/\ln D$ asymptotic to $\sqrt{|T/a-1/2|+\ln\ln D/\ln D}$, rounding $q$ to a power of two.

For a concrete test select any two disjoint blocks of $D$ positions inside the first $a-1$ sites. Use the lag-one edge starting at each selected position. The jumps are $(x-1)x^i$, the maximum degree is two, and either full block spans the native space. If the starts differ by $s$, equation (2) forces $D-o(D)$ linearly independent pairs of polynomials $U,V$ with degrees below $D$, coefficients of magnitude below $D^{o(1)}$, and $U(x)+x^s V(x)=0$ at any half-rate sequence. The same coefficient bound works for every such lag. More generally, join the members of each cell of any ordered partition of the positions by a path, orienting it in the specified order. On that forest the edge-to-vertex incidence map is injective. Its outputs sum to zero in each cell and their successive partial sums along the cell equal the signed edge coefficients. Whenever the jumps span $D$ directions, (2) gives at least $E-D-o(D)$ independent returns obeying all these cell constraints with subpolynomial partial sums.

## Recovering the exact exponent on all fixed-base radical lists

Fix a nontorsion algebraic unit $\beta$ of degree $d_0$ and logarithmic measure $H$. Consider the factorial lists realized from $\gamma$ with $\gamma^h=\beta$, $h=D/d_0$, and $[\mathbb Q(\gamma):\mathbb Q]=D$. Take reductions faithful for the bounded words above. These include the fixed normalized bases used to realize each variational infimum whenever they have a binary return. Choose an integer $l\ge2$ satisfying $H/(l-1)<1/2$. Put

```math
 m=\left\lfloor\frac{a-D-1}{h(l-1)}\right\rfloor .
```

Use lag-one edges at all positions in the $l$ disjoint blocks of length $D$ starting at $0,hm,\ldots,(l-1)hm$. They fit inside the first $a-1$ sites for all sufficiently large $j$. There are $lD$ edges and $m/\ln D\to d_0/(l-1)$.

For $2\le q\le D^{H/(l-1)-\epsilon}$, with any fixed $0<\epsilon<H/(l-1)$, there is no nonzero $q$-bounded edge return for all large $j$. Indeed, cancel the common factor $\gamma-1$ and split into the $h$ independent lanes over $\mathbb Q(\beta)$. In a nonzero lane the equation reads $\sum_{t=0}^b\beta^{tm}U_t(\beta)=0$, $b<l$, with $\deg U_t<d_0$, coefficients of magnitude below $q$, and $U_b(\beta)\ne0$. At each conjugate $z$ of $\beta$ we have $|U_t(z)|\le C_\beta q$. If $|z|>1$, solving the equation for $U_b(z)$ and summing a geometric series improves this to $C'_\beta q |z|^{-m}$. Consequently

```math
               1\le|N(U_b(\beta))|\le C''_\beta q^{d_0}e^{-mH},
```

which is impossible at the stated scales. Hence $b_q=lD$ below this cutoff. At every larger scale up to $Q$ we still have $b_q\ge D$. Formula (1) charges the first range at $lD$ and the remainder at $D$. It gives

```math
 \liminf \frac{T}{a}\ge
       \frac12+(l-1)\left(\frac{H}{l-1}-\epsilon\right).
```

Letting $\epsilon\downarrow0$ recovers $1/2+H$. The matching upper limit follows from the fixed-base annulus count. Thus these sparse edge sets recover the full exponent even for fixed bases chosen arbitrarily close to the variational infimum. [Fixed-base count on growing rows](the-critical-annulus-when-the-exponent-gcd-and-the-row-length-both-grow.md)

For an exact small check take $D=24$, $a=96$, $\beta=(1+\sqrt5)/2$, and $h=12$. Use the blocks starting at zero and $60=5h$. For a lane, multiplication by $\beta^5$ in its two-element power basis is the matrix with rows $(3,5)$ and $(5,8)$. For $q=2$, no nonzero integer vector and its image both have all coordinates strictly smaller than $q$ in absolute value. At $q=3$ the only such nonzero vectors are $\pm(2,-1)$. At $q=4$ the independent vectors $(2,-1)$ and $(-3,2)$ both pass. These checks enumerate at most $49$ pairs per scale. Across the twelve independent lanes, $b_2=48$, $b_3=36$ and $b_4=24$. These are native counts and hold at every faithful scalar reduction. For a general retained mark, a proof that the excess in the sum in (1) is always proportional to $a$ remains open.

## Adding the ordinary collision entropy to the degree term

Let $T=-\ln F$ at the same threshold $a-1$, and write $E_a=-\ln\Pr(S_a=S'_a)$ for two independent fair binary sums on the original powers. Put $n=a-1$. Suppose the marked unit has degree $D\le n$ and the bounded digit comparisons below lift to it. At the prescribed width these comparisons hold uniformly for all sufficiently large marks lifted from a signed return. Then
```math
 T\ge E_a+\frac D2\ln D
          -\frac D2\ln\big(1+\ln(n/D)\big)-O(D).                       \tag{3}
```
Moreover, if $\ln(n/D)\le K\sqrt D$ for any fixed $K$, then
```math
 T\ge E_a+\frac D2\ln D-O_K(D).                                         \tag{4}
```
In particular (4) applies with an absolute constant on the factorial schedule $a=D\lceil\ln D\rceil$.

Put $\delta^2=\min(1/2,D/n)$ and $L=\ln(1/\delta^2)$. On the $n$ lag-one edges choose independent digits $qA_j+B_j$. The $A_j$ are independent Bernoulli bits of mean $(1-\delta)/2$. On the first $D$ sites the independent low digits $B_j$ range from zero to $q-1$ with probabilities proportional to $e^{-b/q}$ at digit $b$. All other $B_j$ vanish. A modular collision of these edge sums is a collision of the corresponding sums of powers after division by $x-1$. It is also a native collision because a nonzero native difference would have integral norm divisible by $p$ and of magnitude at most $(2qn)^D M(\alpha)^{n-1}<p$. This holds for all $q\ll\sqrt D$ on the prescribed schedule since $M(\alpha)\le\sqrt a$ and $\ln p\gg2^a$. The same comparison transfers $E_a$.

Reduction modulo $q\mathbb Z[\alpha]$ now recovers each $B_j$ individually. Indeed the first $D$ powers form an integral basis of this order. Thus the collision probability is at most $(e/q)^D$ times the native collision probability for the biased bits. To compare with fair bits, the one-site squared characteristic function is $f_\delta(u)=\cos^2(u/2)+\delta^2\sin^2(u/2)\le f_0(u)+\delta^2$. In the Fourier integral expand the product of these upper bounds. Deleting $k$ fair sites increases their collision probability by at most $2^k$, because the two deleted words agree bitwise with probability $2^{-k}$. The biased collision is therefore at most $(1+2\delta^2)^n e^{-E_n}$. Adding one fair bit gives $E_n\ge E_a-\ln2$. The total probability is bounded above by $q^{-D}\exp(-E_a+O(D))$.

At a qualifying frequency write $t_j\in[-\pi,\pi]$ for the angular lag-one differences. The path Laplacian bound gives $\sum_j(1-\cos t_j)\le4$, hence $\sum_jt_j^2\le2\pi^2$. The low-digit Fourier product in squared modulus is at least $\exp(-C q^2)$ by the geometric digit estimate above. For the high bits the concavity chord for $\ln f_\delta(u)$ in $1-\cos u$ gives $-\ln f_\delta(u)\le L(1-\cos u)/2$. The full squared product is therefore at least $\exp[-Cq^2(1+L)]$. Integrate over the counted frequencies and use the preceding upper bound. Taking $q=\lfloor\sqrt{D/(1+L)}\rfloor$ gives (3) when this integer is at least two. Otherwise the degree contribution in (3) is $O(D)$ and $T\ge E_a-O(1)$ already follows from the fair lag-one estimate. [Fair lag-one edge bound](balanced-returns-forced-by-one-outer-annulus-on-the-original-list.md#a-bound-on-ordinary-binary-collisions-at-every-lag)

To prove (4), average the collision probability over integers $Q\le q<2Q$ with $Q=\max(2,\lfloor\sqrt D\rfloor)$. The uniform upper bound is still $Q^{-D}\exp(-E_a+O(D))$. For $t\in[-\pi,\pi]$ put $u=|t|$. The average over these integers satisfies
```math
 \mathbb E_q[-\ln f_\delta(qt)]\le C(Q^2+QL)u^2 .
```
For $u\le1/Q$, use $-\ln f_\delta(qt)\le-2\ln|\cos(qt/2)|\le Cq^2u^2$ because $qu\le2$. For $u>1/Q$, divide $[Qu,2Qu]$ at the integer multiples of $\pi$. There are $O(1+Qu)$ monotone pieces of $-\ln f_\delta$. On each, the sum over the mesh $qu$ is at most $L+2\pi\ln(2)/u$. Indeed apart from its largest sampled value the monotone sum is bounded by the integral divided by the mesh, and $-2\ln|\cos(v/2)|$ has integral $2\pi\ln2$ over each half-period. Divide the resulting bound by $Q$ and use $Qu>1$. Summing over the edges and applying Jensen to the exponential at each counted frequency gives an averaged squared product at least $\exp[-C(Q^2+QL)]$, including the low digits. Integration proves $T\ge E_a+D\ln Q-O(D+Q^2+QL)$. Since $L\le\ln2+K\sqrt D$, this proves (4).
