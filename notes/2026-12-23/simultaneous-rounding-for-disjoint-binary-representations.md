# Simultaneous rounding for disjoint binary representations

A single ordinary binary row allows a stronger test than requiring a small representation of a typical distinct sum. We can ask for many mutually disjoint representations of the **same prescribed size**. They can even be requested for different target sums, with every combination of targets from one positive fraction of the support allowed.

## The finite test

Write $`n=\lceil\log_2 p\rceil`$ for a prime $p$, and let

~~~math
          A=A_n(x)=\left\{\sum_{i\in I}x^i:I\subseteq\{0,\ldots,n-1\}\right\}
                     \subseteq\mathbb F_p,\qquad x\ne0 .
~~~

For an integer $q\ge3$ let $`R_q(p,x)`$ be the maximum of $`|B|/|A|`$ over $B\subseteq A$ with the following property. Every ordered tuple $`(b_1,\ldots,b_{q-1})\in B^{q-1}`$, **allowing repetitions**, has pairwise disjoint subsets $`I_1,\ldots,I_{q-1}`$ of the $n$ positions with

~~~math
                 |I_j|=\lfloor n/q\rfloor,\qquad
                       \sum_{i\in I_j}x^i=b_j .                       \tag{1}
~~~

The subsets can depend on the whole tuple. In particular each sum in $B$ admits $q-1$ disjoint representations, together occupying all but $n/q+O(q)$ sites.

**Theorem.** The following are equivalent.

* There is $\epsilon>0$ with $`|A_n(x)|\ge e^{\epsilon n}`$ at every sufficiently large prime for every $x$ of order at least $n$.
* For **one** fixed integer $q\ge3$ the following lower limit is zero, with zero for an empty maximum.

~~~math
       \liminf_{n\to\infty}
       \mathop{\mathrm{Avg}}_{p\text{ of }n\text{ bits}}\,
       \max_{\sqrt p<\mathop{\mathrm{ord}}_p(x)\le(p-1)/2} R_q(p,x).
~~~

In the second condition one can instead take for $B$ all sums meeting just the repeated-target requirement. The estimate in the first condition implies exponential decay for all sufficiently large fixed $q$, since $\binom{n}{\lfloor n/q\rfloor}\le e^{nh(1/q)}$ for binary entropy $h$. If the first condition fails, for **each** fixed $q$ the maximum for the full tuple condition exceeds a positive constant on a positive fraction of primes at every sufficiently large width. Both constants can depend on $q$.

The [cyclic-shift matrix argument](../2026-12-09/how-many-disjoint-positive-representations-can-share-one-value.md#a-cyclic-shift-matrix-for-genuinely-disjoint-representations) gives disjoint representations of some endpoint under a small growth assumption. The [common interior for Salem power lanes](../2026-12-09/a-common-native-interior-for-disjoint-salem-power-lanes.md) uses the special real endpoints of Salem numbers. Here we treat arbitrarily many expanding and contracting conjugates, with or without conjugates on the unit circle. The argument uses a simplex of colors, with one color for unused sites.

## The simultaneous central box

Let $\alpha$ be a nontorsion algebraic unit, $H=\ln M(\alpha)$, $O=\mathbb Z[\alpha]$ and $b$ the number of conjugates on the unit circle. Put

~~~math
       h_{n,q}=\frac1q\sum_{i=0}^{n-1}\alpha^i,\qquad
       G_\alpha=\{(z,k)\in O\times\mathbb Z:z-k\in(\alpha-1)O\}.
~~~

**Central box theorem.** Suppose $q\ge2$ and $H\le 2^{-33}q^{-4}$. There is a $c>0$ depending on $\alpha,q$ such that for all sufficiently large $n$ any $q-1$ pairs $`(z_j,k_j)\in G_\alpha`$ satisfying

~~~math
 \begin{aligned}
        |k_j-n/q|&\le cn,
        \\ |\sigma(z_j-h_{n,q})|
            &\le c\begin{cases}
                1& |\sigma\alpha|<1,
                \\ n& |\sigma\alpha|=1,
                \\ |\sigma\alpha|^n& |\sigma\alpha|>1
                         \end{cases}
             \qquad\text{at every embedding}
 \end{aligned}                                                       \tag{2}
~~~

are simultaneously realized by pairwise disjoint subsets of the $n$ positions. Each sum is taken at $\alpha$, with precisely $`k_j`$ sites. The congruence in $`G_\alpha`$ is necessary by evaluation at one. We allow arbitrary repetitions of the pairs. No uniformity of the box radius in the degree is claimed.

We first prove a matrix theorem. The main step replaces a single binary choice by a Minkowski average over all edges of the color simplex.

## A scalar section with a long interval

We use the [energy facts and lift for binary rounding](../2026-12-19/a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#energy-matrices-on-convex-sets). In a Euclidean space a nonempty bounded open convex $K$ admits a positive definite matrix $P$ when some nonnegative unit $`f\in H^1_0(K)`$ has

~~~math
             D(f)=\int\nabla f\nabla f^{\mathsf T}\preceq P^{-1}.
~~~

Equivalently for all positive definite $Q$, the first Dirichlet energy $`\lambda_Q(K)`$ for the quadratic form $Q$ is at most $`\mathop{\mathrm{tr}}(QP^{-1})`$. This energy is convex under Minkowski averages of the domains. In particular if each $`K_j`$ admits $`P_j`$, their Minkowski average admits the inverse of the average of the $`P_j^{-1}`$.

Fix the constants

~~~math
 R=8q,\qquad \delta=1/8,\qquad w=\delta/8,\qquad
 \tau=\frac{\delta^2}{64R^4}=2^{-24}q^{-4},\qquad
 a=w(R-2w/3).
~~~

If $K$ admits $P$ and $v^{\mathsf T}P^{-1}v\le\tau$, let

~~~math
            J_y=\{s\in(-R,R): y+sv\in K\},\qquad
            K(v)=\{y:|J_y|>R-\delta\}.
~~~

Then $K(v)$ is nonempty bounded open convex and admits $P+avv^{\mathsf T}$. It inherits symmetry about zero from $K$.

Here are the details for the constants. Take the even function

~~~math
           g(s)=\frac{\min\{1,(R-|s|)_+/w\}}{\sqrt{2(R-2w/3)}} .
~~~

It has squared norm one, derivative energy $1/a$, first absolute moment under $g^2$ at least $(R-w)^2/(2R)\ge R/2-w$, and second moment at most $R^2$. In the [lift and rearrangement proof](../2026-12-19/a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#a-lift-and-the-energy-gained-by-translation) use $F(y,s)=f(y+sv)g(s)$ and rearrange in $s$ to $`F^*`$. The integrated horizontal energy in direction $u$ is at most

~~~math
       \inf_{t\in\mathbb R}
       \big((u+tv)^{\mathsf T}P^{-1}(u+tv)+t^2/a\big)
                         =u^{\mathsf T}(P+avv^{\mathsf T})^{-1}u .
~~~

The mean of $`|s|`$ under $`(F^*)^2`$ is at least $R/2-w-R^2\sqrt\tau=R/2-\delta/4$. Indeed it equals one fourth the integral over $(y,s,r)$ of $\min(F(y,s)^2,F(y,r)^2)$. After taking out the smaller $g^2$ factor the overlap of the translates of $f^2$ is at least $`1-|s-r|\sqrt\tau`$ by the directional derivative bound. Integration over centered interval level sets of $g^2$ gives the first moment minus $\sqrt\tau$ times the second moment. The [section selection argument](../2026-12-19/a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#selecting-the-section) now applies at height $(R-\delta)/2$, strictly below this mean. The normalized slices are Dirichlet tests on $`\{y:|J_y|>2|s|\}`$ and the first energies are increasing convex functions of the height by the interval Minkowski inclusion. Jensen and the energy criterion give the assertion.

## Rounding one color

Write $`V=\{u\in\mathbb R^q:\sum_j u_j=0\}`$ with its induced Euclidean structure, $`d_j=e_j-\mathbf1/q`$, and $m=\binom q2$. Let $U:V\to\mathcal H$ be an isometric inclusion into a Euclidean space. Suppose $K$ admits $P$ and every edge vector $`v_{ij}=U(e_i-e_j)`$ satisfies $`v_{ij}^{\mathsf T}P^{-1}v_{ij}\le\tau`$. Form the Minkowski average

~~~math
                    K'=\frac1m\sum_{i\lt j}K(v_{ij}).
~~~

Then $K'$ admits $P+\frac18 UU^{\mathsf T}$. Indeed the average of the inverse bounds is at most

~~~math
       P^{-1}-
           \frac{a}{1+a\tau}\frac qm
                   P^{-1}UU^{\mathsf T}P^{-1}
         \ \preceq\ (P+\tfrac18 UU^{\mathsf T})^{-1}.                 \tag{3}
~~~

The first step uses the rank-one inverse identity and $`\sum_{i\lt j}v_{ij}v_{ij}^{\mathsf T}=q UU^{\mathsf T}`$. For the second, $a=q/8-1/6144>(q-1)/8$ and $`a\tau<1`$, so the coefficient exceeds $1/8$. Also $(I+B)^{-1}\succeq I-B$ for $B\succeq0$, applied after conjugating by $P^{1/2}$.

The geometric conclusion we need is that for every $y\in K'$ and every $u\in V$ with $`\|u\|_\infty\le1/(4q)`$, some $j$ satisfies

~~~math
                         y+U(d_j-u)\in K .                           \tag{4}
~~~

Write $y$ as an average of $`y_{ij}\in K(v_{ij})`$. Each clipped interval of length $>R-\delta$ contains either $[\delta,R/2-\delta]$ or its negative. Indeed if its lower endpoint is at least $-\delta$, its upper endpoint is greater than $R-2\delta$ and its lower endpoint is less than $\delta$. The reflected statement holds if the upper endpoint is at most $\delta$. Otherwise the interval extends past both $\pm\delta$ and one end reaches beyond $(R-\delta)/2$. Orient the edge so the permitted direction is $`e_{\mathrm{head}}-e_{\mathrm{tail}}`$. By convexity, $y+Uz$ belongs to $K$ whenever $z$ is the vector of net inflows of this tournament with all edge flows between $\delta/m$ and $(R/2-\delta)/m$.

Take $j$ of maximum indegree. For any set of $l$ vertices avoiding $j$, at least $l/2$ edges leave the set. In fact if $E$ leave, the indegree of $j$ is at most $q-l-1+E$, while the sum of indegrees on the set is $l(q-l)+l(l-1)/2-E$. Comparing this sum with $l(q-l-1+E)$ proves the bound.

Put a baseline flow $\delta/m$ on every edge, with net inflow vector $`z_0`$. Every coordinate has modulus at most $(q-1)\delta/m=1/(4q)$. In $`d_j-u-z_0`$ every vertex except $j$ has supply between $1/(2q)$ and $3/(2q)$, and $j$ demands their total. The cut bound just proved and the max-flow min-cut theorem route these supplies to $j$ with capacities $4/q$ on every edge. Equivalently attach a new source sending each supply to its vertex. Each cut separating the source from $j$ has capacity at least the sum of all supplies. Since $\delta+4m/q\le R/2-\delta$, adding this routing to the baseline is permitted, proving (4).

## Matrix theorem

Let $A$ be a real lower triangular $N$ by $N$ matrix with diagonal one, and suppose

~~~math
              \sum_{j>i} A_{ji}^2\le \Lambda,\qquad
                       \Lambda=\tau/32=2^{-29}q^{-4}
                      \quad\text{in every column}.
~~~

For any $`u_i\in V`$ with $`\|u_i\|_\infty\le1/(4q)`$ there are colors $`s_i\in\{1,\ldots,q\}`$ and vectors $`t_i\in V`$ of norm bounded by a constant depending only on $q$ such that

~~~math
                  d_{s_i}-u_i=\sum_{j\le i}A_{ij}t_j
                       \qquad (1\le i\le N).                          \tag{5}
~~~

To prove this work in $V^N$, let $`U_i`$ insert a vector in slot $i$, and set $B=\Lambda^{-1/2}$. Start with the image of the open cube $(-B,B)^{N(q-1)}$ in orthonormal coordinates under $`A\otimes I_V`$. It admits $`\frac18 B^2 AA^{\mathsf T}\otimes I_V`$ by the transported product of normalized cosines on the cube, since $`\pi^2/4<8`$. Apply (3) backwards from slot $N$ to slot one. Just before slot $i$ the current set $`K_i`$ admits

~~~math
             P_i=\tfrac18\left(B^2 AA^{\mathsf T}
                            +\sum_{j>i} e_j e_j^{\mathsf T}\right)
                               \otimes I_V .
~~~

For $`v=U_i(e_k-e_l)`$ the inverse quadratic form is bounded by $16(B^{-2}+\Lambda)=\tau$. Indeed $`e_i=Ae_i-\sum_{j>i} A_{ji}e_j`$ represents $`e_i`$ in the columns of $BA$ and the later unit vectors with squared coefficient norm at most $B^{-2}+\Lambda$. The inverse Gram quadratic form is the minimum squared coefficient norm in these columns, and $`\|e_k-e_l\|^2=2`$. Thus the step is valid. Every set obtained is centrally symmetric, nonempty and convex. Start at zero in $`K_0`$ and apply (4) in forward order. The final vector belongs to the original image of the cube, proving (5) with $`\|t_i\|\le\sqrt{q-1}\,B`$.

One consequence will be useful. Suppose $T$ is an invertible real contraction in the sense of spectral radius, with cyclic vector $v$ and $`|\det T|^{-2}-1\le\Lambda`$. The simultaneous attractor of the $q-1$ sums

~~~math
             \left(\sum_{i\ge0}\mathbf1_{\{s_i=j\}}T^i v
                                     \right)_{1\le j\lt q}               \tag{6}
~~~

has interior around the tuple with all components $`\frac1q\sum_{i\ge0}T^i v`$. Indeed take the coefficients of

~~~math
                    A(z)=\prod_\lambda
                              \frac{1-z/\lambda}{1-\bar\lambda z}
~~~

over the eigenvalues with multiplicity. These are real with $`a_0=1`$ and squared tail $`|\det T|^{-2}-1`$ by Parseval. Use $`A_{ij}=a_{i-j}`$ below and on the diagonal of (5), and a diagonal subsequence to round an infinite sequence of inputs. Boundedness gives absolute convergence after weighting by $T^i v$, and $A(T)=0$ by Cayley–Hamilton, so the weighted errors vanish. The first $q-1$ components of the inputs can vary independently in a small neighborhood of zero, with the last component determined by their sum. Cyclicity gives interior by varying only the first $\dim T$ inputs.

## Bounded approximation in the embedding space

For a nontorsion algebraic unit $\gamma$ with $h=\ln M(\gamma)\le\Lambda/4$ put $`g_i=(\gamma^i,1)`$, allowing negative indices. We record the finite version of (6). On $[-L,R']$ with $L,R'\to\infty$ and $`|L-R'|\le3`$, color the positions with $q$ colors. Record for each $j\lt q$ the sum of $`g_i`$ at positions of that color. These tuples approximate to **bounded absolute error** every point of a product of $q-1$ boxes centered at $`\frac1q\sum_{i=-L}^{R'}g_i`$. The radii in each box for a conjugate $\beta$ of $\gamma$ or the count are

~~~math
 c_0|\beta|^{-L}\quad (|\beta|<1),\qquad
 c_0|\beta|^{R'}\quad (|\beta|>1),\qquad
 c_0(L+R'+1)\quad (|\beta|=1\text{ or count}).                       \tag{7}
~~~

The error and $`c_0>0`$ may depend on $\gamma,q$. The boxes are always taken in real embedding space with one plane per conjugate pair.

We give the changes to the [scalar approximation proof](../2026-12-19/every-compatible-order-point-and-ideal-class-at-a-fixed-binary-cardinality.md#a-bounded-approximation-at-all-embeddings). On the nonnegative half use the reciprocals $\lambda$ of expanding conjugates and the reciprocals $\mu$ of neutral conjugates together with $1$ for the count. Include both members of each pair. Use the coefficients of

~~~math
          A(z)=\prod_\lambda\frac{1-z/\lambda}{1-\bar\lambda z}
                   \prod_\mu\frac{1-z/\mu}{1-rz/\mu}
~~~

with $`r<1`$ sufficiently close to one. Its boundary modulus is at most $`e^h(2/(1+r))^{\#\{\mu\}}`$. Since $`e^{2h}-1\le e^{\Lambda/2}-1<\Lambda`$, Parseval permits (5). Reverse the order of the colors on $[0,R']$. For each $\xi$ in the two lists $A(z)/(1-z/\xi)$ has absolutely summable coefficients. The coefficient at $R'$ after multiplication by $`\sum_{i=0}^{R'}t_i z^i`$ gives

~~~math
            \left\|\sum_{i=0}^{R'}(d_{s_i}-u_i)\xi^{i-R'}\right\|
                                      =O_{\gamma,q}(1).
~~~

Prescribe the first $q-1$ components of the real input independently, each bounded by $1/(4q(q-1))$. In each component one can interpolate arbitrary sufficiently small values of $`\sum u_i z^i`$ at all $\lambda$ respecting conjugation, with half the budget, by a fixed Vandermonde system. To adjust its values at the $\mu$ by $`O(c_0 R'+1)`$, add a multiple of $`\prod_\lambda(z-\lambda)`$. The polynomial multiplier of degree at most $`R'-\#\{\lambda\}`$ has coefficients $`O_{\gamma}(c_0+1/R')`$ for targets of this size. Indeed the evaluation matrix $W$ at the distinct unit points satisfies $`WW^*/R'\to I`$ by geometric summation, so its right inverse $`W^*(WW^*)^{-1}`$ has entries $`O_\gamma(1/R')`$ and respects conjugation. This fits the other half of the budget for small enough $`c_0`$. The factors $\xi^{-R'}$ give the expanding radii. The negative half uses $\gamma^{-1}$ with a fixed shift to treat the contracting coordinates, taking zero deviations in the neutral coordinates and the count. The untargeted hyperbolic coordinates on each half have bounded errors by geometric summation. Shrinking $`c_0`$ yields (7).

## Exact correction on a fixed set of positions

Let $`D_\gamma`$ denote the tuples in $`G_\gamma^{q-1}`$ obtained from arbitrary finite disjoint subsets of $\mathbb Z$, using the pairs $`g_i`$. The empty color is $q$, meaning no recorded contribution. We claim that if $h\le\Lambda/8$, then $`D_\gamma`$ is **thick** in $`G_\gamma^{q-1}`$, meaning that it contains a translate of each finite subset. This is a tuple version of the [two-parity thickness proof](../2026-12-20/thickness-and-full-density-for-hyperbolic-units.md#thickness-by-separating-the-two-parities), also valid in the presence of neutral conjugates.

First we verify two facts at $h\le\Lambda/4$.

1. The set $`D_\gamma`$ has positive upper density along a Følner sequence in $`G_\gamma^{q-1}`$. Indeed its points on the centered intervals are contained in boxes about zero of radii comparable to (7), and (7) gives at least a constant times their volume in distinct tuples by covering with bounded neighborhoods. The lattice points of those larger boxes form a Følner sequence since every radius tends to infinity.
2. The set $`D_\gamma`$ is Bohr dense. That is, under any finite tuple of circle characters its image is dense in the closure of the image of the group.

For the second assertion let $Y$ be this compact image closure. Write $\psi$ for the map to $Y$. Consider independent uniform colors on $[-m',m']$ and any weak limit of their image laws as $m'\to\infty$. For a character $\chi$ of $Y$ the Fourier coefficient before taking the limit is a product of factors

~~~math
             \frac{1+\sum_{j\lt q}\chi(\psi(g_i^{(j)}))}{q},
~~~

where $`g_i^{(j)}`$ inserts $`g_i`$ in slot $j$ and zero elsewhere. The coefficient vanishes in the limit unless every $`\chi(\psi(g_i^{(j)}))`$ tends to one as $i\to\pm\infty$, since otherwise infinitely many factors have modulus bounded away from one. Denote the subgroup of characters satisfying these limits by $`H_0`$.

For any one slot, a character with these two limits has a real linear lift supported on the contracting space and another supported on the expanding space, both with zero count coordinate. Here are details of the [dual lattice argument](../2026-12-20/thickness-and-full-density-for-hyperbolic-units.md#bohr-density-from-the-torus). The $`g_i`$ generate $`G_\gamma`$ by adjacent differences and $`g_0`$. Thus iterating a lift by the dual of multiplication by $(\gamma,1)$ tends to zero modulo the dual lattice in both time directions. On either tail the nearest lattice points eventually evolve exactly by the dual action, by discreteness. Transporting one such lattice point back to time zero and subtracting it gives a lift tending to zero under actual iteration on that tail. This proves the support assertions, since unit moduli including the count cannot decay.

If there is a neutral conjugate, the difference of these lifts is an integral functional on $\mathbb Z[\gamma]$ with zero component at that embedding. Indeed $`G_\gamma`$ projects onto this order. Every such integral functional is the trace pairing with an element of $\mathbb Q(\gamma)$ by nondegeneracy of that pairing over $\mathbb Q$. A nonzero element has nonzero image at each embedding, so the functional vanishes. The two lifts have disjoint supports and hence are zero. Thus $`H_0`$ is trivial and the limit law is Haar on $Y$.

If there is no neutral conjugate write $`V_\gamma=V_-\oplus V_+`$ for the embedding space and $`\mathbb T=V_\gamma/\mathbb Z[\gamma]`$. The difference of lifts gives a character of $\mathbb T$ whose composition with

~~~math
             \phi(z,k)=(z_-,0)\bmod\mathbb Z[\gamma]
                        =(0,-z_+)\bmod\mathbb Z[\gamma]
~~~

is the original slot character. The uniform color laws under the product map $\Phi=\phi^{q-1}$ converge to a measure of full support on $\mathbb T^{q-1}$. To see this, the nonnegative sites use the first representative and the negative sites the second. Both tails converge uniformly, so the limiting law has support the full image of the two-sided color space. This image has interior by (6) applied separately to the contracting and reversed expanding directions. Their absolute determinants are $e^{-h}$ and the vectors of ones are cyclic by Vandermonde. The image is closed and invariant in both directions under simultaneous multiplication by $\gamma$. This torus action is ergodic since every nonzero dual vector has infinite orbit, as seen from the absence of root-of-unity eigenvalues. Hence the image is the full torus.

For clarity, the dual group of $Y$ is finitely generated since the ambient integer characters restrict to all its characters by Stone–Weierstrass and character orthogonality. Choose generators of $`H_0`$ and let $`N_0`$ be their common kernel. Their evaluations on $`G_\gamma^{q-1}`$ factor through $\Phi$ by the lift argument. The induced continuous map from $\mathbb T^{q-1}$ onto the image of $`Y/N_0`$ under these generators is surjective by density on both sides. Thus each limit law on $Y$ projects to full support on $`Y/N_0`$. Its Fourier coefficients outside $`H_0`$ vanish, giving invariance under $`N_0`$ and therefore full support on $Y$. This finishes the Bohr density proof.

Now take $h\le\Lambda/8$ and $\rho=\gamma^2$. If the fields agree, the even and odd sites generate finite-index subgroups of $`G_\gamma^{q-1}`$ with sum the whole group. They are the copies of $`G_\rho^{q-1}`$ under the identity and multiplication by $\gamma$ in the value entries, respectively. The two facts just proved apply separately since $\ln M(\rho)\le2h$. A Følner sequence in a subgroup of finite index can be extended by taking translates by coset representatives, losing only a constant factor in density.

Apply the [sum of two sets lemma](../2026-12-20/thickness-and-full-density-for-hyperbolic-units.md#a-sum-of-two-sets-of-finite-subset-sums) to the two families of tuples. The only subset-sum feature in that proof is its property (3). Given any finite set of sites and any realized tuple, remove its contributions on those sites and replace them by any legal choices on those same sites. Every result is still realized. This remains true with a choice of exactly one color at each site. The lemma thus gives the claimed thickness. If the degree drops, $\ln M(\rho)=h$ and one instead inducts on degree. The map from two copies of $`G_\rho^{q-1}`$ sending each pair of slots to $(z+\gamma z',k+k')$ is onto by the generators and sends the product of the two realizable sets onto $`D_\gamma`$. Products and surjective images preserve thickness, by projecting or lifting each finite test set. This proves the claim in all cases.

## Proof of the central box theorem

Write $\gamma=\alpha^2$ and first suppose the fields agree. Since $H\le\Lambda/16$, the approximation and thickness conclusions both hold at $\gamma$. Multiply each target value by $\alpha^{-L}$ with $L=\lfloor n/2\rfloor$ to center the exponent interval at $[-L,n-1-L]$. This leaves the congruences unchanged. In each parity the exponent interval in powers of $\gamma$ has ends of absolute sizes differing by at most two, and the odd sites have an additional factor $\alpha$. Thus the permitted deviations in (2) fit in half the approximation radii (7) of the even sites after choosing $c$ small enough. All these radii tend to infinity.

Write $`G=G_\alpha^{q-1}`$ and let $`L_1`$ be the finite-index subgroup generated by the odd sites over the two-sided list. A fixed finite set of even sites can realize every class in $`G/L_1`$. Indeed the even generators span this quotient. The two-step shift is an automorphism of the finite quotient and hence periodic, so every generator in every color has arbitrarily many disjoint copies. Let $`C_1`$ bound the cost of recoloring this fixed set in the maximum norm, including counts. Let $`C_0`$ be the absolute error bound for approximation on the even sites.

The set $`F=\{v\in L_1:\|v\|_\infty\le C_0+C_1\}`$ is finite. By thickness on the odd sites some translate $a+F$ is realized there. Fix a common finite set of odd sites for these realizations and the baseline choice for $a$ corresponding to zero in $F$. On the odd sites of the centered interval first approximate their own center tuple using (7) and replace the choices on the fixed set by this baseline. The deviation from the odd center is still bounded independently of $n$. After subtracting this contribution the remaining target lies in the even approximation box for all sufficiently large $n$. Approximate there within $`C_0`$ and recolor the designated even sites to leave an error in $`L_1`$. The error belongs to $F$. Switching the odd baseline to the corresponding realization now gives exact equality simultaneously in every color and count. The error set used to choose the baseline is independent of its cost.

If the degree drops, write $P(X)=Q(X^2)$ for the minimal polynomials of $\alpha$ and $\gamma$ respectively. Then $\ln M(\gamma)=H$, and induction on degree applies. The order splits as $\mathbb Z[\gamma]\oplus\alpha\mathbb Z[\gamma]$. For each target write $`z_j=z_{j,0}+\alpha z_{j,1}`$ accordingly. The center splits in the same way into centers at $\gamma$ of widths $`n_0,n_1`$, the counts of even and odd sites. Taking half the sum and half the difference divided by $\beta$ at each conjugate pair $\beta,-\beta$ gives the required deviations of the two components at $\beta^2$ after shrinking $c$, since $`|2n_i-n|\le1`$. Evaluation at one identifies the two order quotients by $\alpha-1$ and $\gamma-1$ with $\mathbb Z/Q(1)\mathbb Z$. For each $j$ choose $`k_{j,0}`$ in the class of $`z_{j,0}`$ within $`|Q(1)|`$ of $`n_0k_j/n`$ and put $`k_{j,1}=k_j-k_{j,0}`$. These meet both congruences and the two count bounds after decreasing $c$ and taking $n$ large. Apply the induction hypothesis to each parity and unite corresponding color classes. This proves (2).

## From the box to the prime test

At any fixed unit satisfying the central box theorem take $`k_j=k=\lfloor n/q\rfloor`$. Let $`B_n`$ be the set of points of $k+(\alpha-1)O$ satisfying the value inequalities in (2). There are

~~~math
                        |B_n|\asymp_{\alpha,q} e^{nH} n^b
~~~

such points. Indeed after shifting by $\alpha^{-\lfloor n/2\rfloor}$ all radii grow, their product in real dimensions is a constant times $e^{nH} n^b$, and a fixed bounded fundamental cell counts the lattice coset. The whole binary support has size $`O_\alpha(e^{nH}n^b)`$ by the same argument with the elementary bounds from geometric summation. Thus $`B_n`$ has positive relative size and every ordered $(q-1)$-tuple in it satisfies (1) at the unit by (2).

If the growth bound in the finite test fails, the [fixed-unit criterion](counting-zeros-of-a-polynomial-of-two-row-ratios.md#a-zero-count-with-an-integer-limit) supplies a nontorsion algebraic unit of log measure at most $2^{-33}q^{-4}$ for any prescribed $q$. Keep this unit fixed. At every sufficiently large $n$ the [dyadic prime estimate](../2026-12-21/recovering-the-collision-radius-at-the-full-prime-width.md#keeping-the-probability-after-reduction) gives a positive proportion of $n$-bit primes where it reduces to an $x$ in the required order range. The whole binary support reduces injectively since a nonzero difference has absolute norm at most $`n^{\deg\alpha}e^{nH}<p`$ eventually. The same disjoint subsets therefore give the tuple property in the prime cycle without any loss in the fraction of distinct sums. This proves the other direction of the test.

The [upper bound for disjoint tuples](a-finite-list-from-small-doubling-on-a-fraction-of-the-subset-sums.md#disjoint-tuples) gives rapid decay as $q$ grows. Proving decay to zero along a subsequence of widths at one fixed $q$ would settle the growth bound.
