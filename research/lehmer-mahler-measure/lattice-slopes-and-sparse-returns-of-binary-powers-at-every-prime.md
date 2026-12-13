# Lattice slopes and sparse returns of binary powers at every prime

Fix positive constants $`C,D,h`$ and an integer $`k\ge2`$. Write $`n=\lceil C\log p\rceil`$, and take independent fair bits $`b_j`$. Suppose $`x\in\mathbb F_p^\times`$ satisfies a nonzero signed relation $`R(x)=0`$ of width at most $`D\log p`$ with at most $`k`$ terms. A signed relation has coefficients in $`\{-1,0,1\}`$, and its width is the difference of its extreme exponents. For monic $`P`$, its Mahler measure $`M(P)`$ is the product of $`\max(1,|z|)`$ over its complex roots with multiplicities. Assume $`\varphi(\mathop{\mathrm{ord}}_p x)>\deg R`$ after trimming the initial power. There exists $`\epsilon=\epsilon(C,D,k,h)>0`$ such that, at every sufficiently large prime, one of the following holds.

- Each atom of $`\sum_{j=0}^{n-1}b_jx^j`$ has probability at most $`p^{-\epsilon}`$.
- An inclusion-minimal vanishing subsum of the given relation, trimmed and made monic, has a noncyclotomic irreducible factor $`P`$ with $`P(x)=0`$ in $`\mathbb F_p`$ and $`\log M(P)<h`$.

In fact one can start with **any** inclusion-minimal vanishing subsum. In particular for $`k\le5`$ the first conclusion always holds, with $`\epsilon`$ depending only on $`C,D`$. It gives at least $`p^\epsilon`$ distinct binary sums. The order hypothesis holds uniformly for $`\mathop{\mathrm{ord}}_p x\ge(\log_2p)^2`$ at large $`p`$, since $`\varphi(q)\gg q^{3/4}`$ by the Euler product (absorb the finitely many primes with $`l-1<l^{3/4}`$ into the constant). The proof first bounds how far a lattice automorphism can separate the ranks of its densest sublattices.

## Lattice slopes under an automorphism

For a full Euclidean lattice $`L`$ of rank $`d`$, take the lower convex envelope $`g`$ of the least log covolumes of its rank-$`j`$ sublattices for $`0\le j\le d`$. Include $`g(0)=0`$. Write $`\mu_j=g(j)-g(j-1)`$ in increasing order. A sublattice is primitive when it consists of all lattice points of its real span. Minima are attained by primitive sublattices, since their exterior vectors are discrete. For rational subspaces $`V,W`$ the log covolume function is submodular. Indeed project the two sublattices off their common intersection, use that the volume of their combined parallelepiped is at most the product of their volumes, then saturate their sum. Consequently for a level $`w`$ different from all slopes the minimum of
```math
 \log\det(L\cap V)-w\dim V
```
has a unique subspace. All minimizers have the same rank, and their sum and intersection are minimizers. These unique subspaces are nested as $`w`$ increases, by applying submodularity at the two levels. They give the flags at the strict vertices of $`g`$.

Let $`T`$ be a linear automorphism preserving $`L`$ in both directions. With $`s_i(T)`$ its singular values, put $`J(T)=\sum_i\log^+s_i(T)`$. If $`T`$ has irreducible characteristic polynomial over $`\mathbb Q`$ in lattice coordinates, then
```math
             \mu_d-\mu_1\le J(T).                                      \tag{1}
```
More generally there is a set of levels of total length at most $`J(T)`$ outside which every strict cutoff subspace is $`T`$-invariant.

To prove this, write the polar decomposition $`T=Ue^B`$ with $`U`$ orthogonal and $`B`$ symmetric. Follow the ordered slopes of $`e^{tB}L`$ for $`0\le t\le1`$. They end at their starting values since $`e^BL=U^{-1}L`$. Only finitely many primitive exterior vectors can minimize at a given rank anywhere on this compact interval, by uniform bounds on the singular values and their inverses. Their log volumes are real analytic on a neighborhood of the interval. The slopes are therefore continuous and piecewise analytic with a finite partition, allowing identically equal candidates. On each open piece the flags pull back to constant subspaces. The derivative of a log volume on a moving subspace is the trace of $`B`$ on that subspace, as follows by differentiating its Gram determinant. The derivative of each repeated slope is the average trace of $`B`$ on the corresponding orthogonal difference of successive flag spaces. Hence the sum of the positive parts of all slope derivatives, counting multiplicity, is at most $`\mathop{\mathrm{tr}} B_+=J(T)`$.

Each closed real trajectory has range length at most its positive variation. Remove all these ranges, at total cost at most $`J(T)`$, including the finitely many constant levels. At any remaining $`w`$ the unique minimizing subspace pulls back to a locally constant subspace throughout the interval and hence is the same at both ends. The endpoint identification by $`U`$ shows $`TV=V`$. In the irreducible case every level strictly between the extreme slopes has a nonzero proper cutoff, proving (1).

In particular, let $`\alpha`$ be an algebraic unit, let $`K=\mathbb Q(\alpha)`$, and let $`I`$ be a fractional ideal of an order in $`K`$ stable under $`\alpha`$ and $`\alpha^{-1}`$. In the archimedean embedding, independently dilate each real coordinate and each complex plane, with the same dilation on both real axes of a complex place. Multiplication by $`\alpha`$ has singular values $`|\sigma(\alpha)|`$, counting both complex embeddings. Thus for **every** such dilation of $`I`$ the slope spread is at most $`\log M(\alpha)`$, independently of the degree and the ideal norm.

## A bounded presentation at logarithmic width

Take a monic integral $`Q`$ of degree $`l\ge1`$ with constant coefficient $`\pm1`$, coefficient Euclidean norm at most $`L`$, and $`Q(x)=0`$ modulo $`p`$. A marked factor means a rational monic irreducible factor $`P`$ of $`Q`$ with $`P(x)=0`$ modulo $`p`$. For fixed $`C,D,L,\theta,h>0`$, suppose
```math
 l\le D\log p,\qquad \deg P\ge\theta l,\quad \log M(P)\ge h
                 \quad\text{for every marked factor }P.                \tag{2}
```
Then the largest atom at length $`n`$ is at most $`p^{-\epsilon}`$, with $`\epsilon>0`$ depending only on these constants. We prove this in two ranges separated by a small constant $`\eta>0`$ chosen below.

First suppose $`l\ge\eta\log p`$. Use the ordinary power basis of $`\mathbb Z[X]/Q`$ and its sublattice $`I`$ of vectors evaluating to zero at $`x`$. Its index is $`p`$. The companion $`T`$ is a lattice automorphism. Relative to an orthogonal cyclic signed permutation it changes just one column. Its squared singular values have at most one above one, by the variational principle on the unchanged hyperplane. Also $`\|T\|\le 1+L`$. Thus $`J(T)\le\log(1+L)`$. If $`d_0`$ is the minimum degree of a marked factor, then
```math
                 \mu_l(I)\le (\log p)/d_0+\log(1+L).                   \tag{3}
```
Indeed all slopes are nonnegative, since all integral sublattice determinants are at least one and $`g(0)=0`$. For a generic level $`w>(\log p)/d_0`$ below the top slope, the number $`j`$ of slopes above it is strictly less than $`d_0`$ since their sum is at most $`\log p`$. If the low subspace $`V`$ were invariant, its primitive integral lattice would have zero evaluation. Otherwise its intersection with $`I`$ has covolume at least $`p`$ while the positive complementary slopes imply covolume strictly below $`p`$. Evaluation would consequently descend to the integral rank-$`j`$ quotient by the primitive lattice in $`V`$. Its monic characteristic polynomial divides $`Q`$ and vanishes at $`x`$ by Cayley–Hamilton, since the quotient surjects onto the evaluation line. This contradicts $`j<d_0`$. All such levels are therefore covered by the slope ranges, proving (3).

Put $`\delta=(1+L)e^{1/(\eta\theta)}`$. Every sublattice of $`\delta I^*`$ has determinant at least one. Indeed, a primitive rank-$`r`$ sublattice of the dual has covolume $`\det(I\cap W^\perp)/\det I`$ for its span $`W`$, which is at least $`\exp(-r\mu_l(I))`$. By the lattice lifting theorem of Letwin, Reis and Rothvoss there is a symmetric random vector $`Z`$ uniform modulo $`I`$ with $`\mathbb E\|Z\|_1\le c_1 l\delta`$ for an absolute $`c_1`$. Apply their theorem to $`I/\delta`$ and rescale; the dimension-free bound on each first absolute coordinate moment follows from strong log-concavity. [Theorems 1.1–1.2 and their Gaussian comparison](https://arxiv.org/pdf/2610.29238#page=4).

For a fixed coset of $`I`$ the number of integral digit vectors in $`[0,q-1]^l`$ is at most
```math
 \frac{2q^l}{p}\sum_{i=0}^l {l\choose i}\frac{(2R/q)^i}{i!}
       \le \frac{2q^l}{p}\exp\!\left(2\sqrt{2lR/q}\right),
       \qquad R=2c_1l\delta .                                         \tag{4}
```
Each counted vector translated by $`Z`$ places probability at least $`1/2`$ in the cube enlarged by the $`\ell^1`$ ball of radius $`R`$. The sum of the translated densities over the entire coset is $`1/p`$ almost everywhere. The mixed-volume sum follows by choosing the coordinates outside a cube of side $`q`$ and integrating the simplex of their distances to its faces. For its upper bound use $`\binom li\le l^i/i!`$ and $`\sum z^i/(i!)^2\le e^{2\sqrt z}`$.

Take $`q`$ a sufficiently large fixed power of two depending on $`D,\delta`$. Since $`l\le D\log p`$, (4) bounds each atom of the uniform $`q`$-digit sum by $`p^{-1/2}`$ for large $`p`$. For a random variable $`Y`$ write $`H_\infty(Y)=-\log\max_y\Pr(Y=y)`$. For independent sums this quantity is subadditive, by adding individual most likely values. A $`q`$-digit word is the sum of $`\log_2q`$ independent scaled binary words, so the binary word of length $`l`$ has min-entropy at least $`(\log p)/(2\log_2q)`$. If $`l>n`$, splitting it into $`\lceil l/n\rceil`$ blocks bounds this min-entropy by $`\lceil l/n\rceil`$ times the length-$`n`$ min-entropy. A shorter block has no greater min-entropy, since adding independent bits cannot increase the largest atom. This proves the large-degree estimate.

## Short presentations and the surviving quotient

Now let $`t=\lfloor\kappa\log p\rfloor`$, choosing $`0<\kappa<C`$ so that $`\kappa\log L<1/2`$. Take $`l\le\eta\log p`$ with $`\eta`$ sufficiently small compared with $`\kappa`$, in particular $`l<t`$. Write $`v_j`$ for the power-basis column of $`X^j`$ modulo $`Q`$, and $`V=(v_0,\ldots,v_{t-1})`$. Set $`S=(VV^{\mathsf T})^{-1/2}`$ and $`\Omega=S\mathbb Z^l`$. The columns $`Sv_j`$ have frame operator the identity. Every singular value of $`S`$ is at most one since the first $`l`$ columns of $`V`$ are the identity. Also
```math
                  \det S\ge L^{-(t-l)}.
```
The integral kernel of $`V`$ has as basis the $`t-l`$ shifts of $`Q`$ by monic division. Its determinant equals $`\det(VV^{\mathsf T})^{1/2}`$: the row lattice of $`V`$ is primitive by the identity minor, and a primitive integral lattice and its orthogonal integer complement have equal determinant by exterior duality. Hadamard bounds the kernel covolume by $`L^{t-l}`$. In particular every sublattice of $`\Omega`$ has determinant at least $`L^{-t}`$, since the product of any number of the smallest singular values of $`S`$ is at least $`\det S`$.

The transformed companion $`T'=STS^{-1}`$ still has $`J(T')\le\log(1+L)`$. In fact
```math
 T'(T')^{\mathsf T}=1-(Sv_0)(Sv_0)^{\mathsf T}+(Sv_t)(Sv_t)^{\mathsf T}.
```
The last vector is a combination of the frame columns with coefficient norm at most $`L`$ by the recurrence, so its norm is at most $`L`$. At most one eigenvalue exceeds one. The evaluation lattice $`I'=SI`$ has determinant at least $`pL^{-t}`$. Choose a level $`1<w<2+\log(1+L)`$ outside all swept ranges for $`I'`$; their total length is at most $`\log(1+L)`$. The low subspace $`W`$ is invariant. Its primitive lattice in $`\Omega`$ has zero evaluation. Otherwise its intersection with $`I'`$ has covolume at least $`pL^{-t}`$, whereas its covolume, the product of its low slope factors, is at most $`e^{wl}`$. For all large $`p`$ these bounds conflict once $`\eta(2+\log(1+L))<1/2`$. This also excludes $`W`$ equal to the whole space.

Project orthogonally off $`W`$. The rational quotient of $`\mathbb Q[X]/Q`$ is cyclic, thus is $`\mathbb Q[X]/F`$ for a monic divisor $`F`$ of $`Q`$; the rational structure is carried by $`S`$. Evaluation descends to the projected lattice, so $`F(x)=0`$ and some marked $`P`$ divides $`F`$. In particular $`\log M(F)\ge h`$. The projected lattice $`\Gamma`$ of $`I'`$ is weakly stable: for any primitive rank-$`j`$ sublattice in the projection, take its full inverse image in $`I'`$. The resulting determinant ratio is at least $`\exp(g(i+j)-g(i))\ge e^{wj}`$ where $`i=\dim W`$ and $`g`$ is the polygon of $`I'`$. In each modular fiber the possible projected points lie in one coset of $`\Gamma`$.

The characteristic-zero binary atom bound for a monic unit polynomial of log measure at least $`h`$ gives an upper bound $`e^{-t I(h)}`$ per projected word value, with $`I(h)>0`$ independent of $`F`$. For instance $`I(h)=u\,\mathop{\mathrm{arctanh}}u-h`$ with $`u=\sqrt{1-e^{-2h}}`$. Orthogonal projection distinguishes exactly the residue classes modulo $`F`$ because it has the rational kernel just identified. [Binary word fiber estimate, including repeated factors](the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber).

The centered projected binary word lies in a Euclidean ball of radius $`A\sqrt t`$ except with probability $`e^{-t}`$ for an absolute constant $`A`$. Indeed each unit functional of the centered sum has a subgaussian tail $`2e^{-2u^2}`$ at magnitude $`u`$ by Hoeffding and the frame identity. A $`1/2`$-net of the projected unit sphere has size at most $`5^l`$, and $`l\le t`$. The number of points of a rank-$`r`$ coset of $`\Gamma`$ in this ball is at most
```math
               \exp(O_A(r))\,(t/r)^{r/2}.
```
To see this, weak stability gives $`\rho_1(\Gamma)\le C_0^r`$ for the Gaussian sum with exponent $`-\pi\|v\|^2`$. Poisson summation gives $`\rho_a(\Gamma+z)\le\rho_a(\Gamma)\le a^r\rho_1(\Gamma)`$ for $`a\ge1`$, the second inequality by monotonicity on the dual lattice after division by $`a^r`$. Take $`a=\sqrt{t/r}`$ and multiply by $`e^{\pi A^2r}`$ to bound the unweighted ball count. Here $`1\le r\le l`$. [Letwin–Reis–Rothvoss, Corollary 4.4](https://arxiv.org/pdf/2610.29238#page=19).

Choose $`\eta`$ even smaller so that $`O_A(r)+(r/2)\log(t/r)\le tI(h)/2`$ for every $`1\le r\le\eta\log p`$. This is possible since $`u\log(1/u)\to0`$. Each modular atom is now at most $`e^{-t}+e^{-t I(h)/2}`$. Extending the word from $`t`$ to $`n`$ preserves this upper bound. This proves (2) in the second range; the degree-fraction hypothesis was used only in the first range.

## Extracting a factor of a given sparse return

Choose an inclusion-minimal vanishing subsum, trim its initial power and multiply by a sign to make it monic. Call it $`Q`$ and write $`l=\deg Q`$. It has $`l\ge1`$, unit constant coefficient and coefficient norm at most $`\sqrt k`$. For every marked irreducible $`P\mid Q`$, each nonempty proper subsum is nonzero at a root $`\alpha`$ of $`P`$; division by monic $`P`$ would otherwise give a vanishing subsum at $`x`$. In a gap between consecutive exponents write $`Q=A+X^j B`$ with $`\deg A=j-g`$. At an expanding embedding $`\sigma`$, the equality at $`\sigma(\alpha)`$ gives $`|B(\sigma(\alpha))|\le k|\sigma(\alpha)|^{-g}`$. At all other embeddings it is at most $`k`$. The nonzero algebraic integer $`B(\alpha)`$ therefore gives
```math
             1\le |N(B(\alpha))|\le k^{\deg P}M(P)^{-g}.
```
The largest gap is at least $`l/(k-1)`$. If every marked factor has $`\log M(P)\ge h`$, then (2) holds with $`\theta=h/((k-1)\log k)`$. This proves the inverse assertion. A cyclotomic marked $`P=\Phi_a`$ would have $`\varphi(\mathop{\mathrm{ord}}_p x)\le\varphi(a)=\deg P`$ since $`\mathop{\mathrm{ord}}_p x\mid a`$. The given order hypothesis excludes it. For $`k\le5`$, every noncyclotomic irreducible factor of any such $`Q`$ has $`M(P)\ge1+31/840000`$; apply the theorem with the logarithm of this number. [Uniform gap for signed five-term factors](a-uniform-gap-for-factors-of-signed-five-term-polynomials.md).

There is also a first-bit consequence at a shorter logarithmic length. In any family satisfying the atom bound at $`N=\lceil\log p\rceil`$, the Shannon entropy $`H_N`$ is at least $`\epsilon\log p`$. The increments $`H_j-H_{j-1}`$ are the mutual informations between the first bit and the length-$`j`$ sum and decrease with $`j`$ by data processing. For $`j\le\epsilon\log p/(2\log2)`$, use $`H_j\le j\log2`$ and sum the remaining increments to get $`H_j-H_{j-1}\ge\epsilon/3`$ for large $`p`$. The two conditional distributions of the sum given its first bit consequently have total variation at least $`\epsilon/(3\log2)`$: their common part of mass $`1-\mathop{\mathrm{TV}}`$ reveals no information, and their residual part reveals at most one bit. In particular this applies at every eligible prime in the five-term family.
