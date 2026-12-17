# Concentration on affine subspaces of cyclotomic binary packets

Partition $`N=bt`$ selected sites of an ordinary binary word into $`b\ge1`$ packets of size $`t\ge2`$. Label each packet by all complex $`t`$th roots of unity in any order. For independent fair bits let $`Z`$ record their label sums separately in $`V=\mathbb Q(\zeta_t)^b`$ of dimension $`D=b\varphi(t)`$. For any rational subspace $`W`$ of codimension $`r\ge1`$ and any translate one has

~~~math
 \Pr(Z\in v+W)\le
 \min\!\left\{
   \exp\!\left(-\frac{3rN}{280D}\right),
   2^{-k}\binom{k}{k/2},
   \left(\int_0^1|\cos(\pi s)|^h\,ds\right)^r
 \right\},\qquad k=2^{\omega(t)},\quad h=\lceil k/r\rceil .
 \tag{1}
~~~

Here $`\omega(t)`$ counts the distinct primes dividing $`t`$. The middle bound is attained for a suitable affine hyperplane. In particular a single rational linear observation costs at least $`\tfrac12\omega(t)\ln2-O(1)`$ nats of min-entropy. The first bound has linear dependence on relative codimension, even when that fraction tends to zero. For comparison, taking $`W`$ to discard all but $`j`$ packet coordinates gives an atom at least $`2^{-jt}`$ and $`rN/D=jt`$, so this dependence cannot be improved uniformly in all packet parameters.

## A Gaussian bound proportional to codimension

Write $`\pi:\mathbb Z^N\to V`$ for the packet map. Take independent integer digits $`G_i`$ with probabilities $`q^{a^2}/T`$ at $`a\in\mathbb Z`$, where $`q=1/7`$ and $`T=\sum_{a\in\mathbb Z}q^{a^2}`$. Their real characteristic function majorizes that of a fair bit in absolute value. Indeed

~~~math
 \phi_G(s)=1-\frac4T\sum_{a\ge1}q^{a^2}\sin^2(\pi a s)
 \ \ge\ 1-\tfrac12\sin^2(\pi s)\ \ge\ |\cos(\pi s)|.
~~~

Use $`|\sin(a u)|\le a|\sin u|`$. For the constant one needs $`8\sum_{a\ge1}a^2 q^{a^2}\le T`$. The first term equals $`8/7`$, and the remaining sum before multiplication by eight is bounded by $`\sum_{a\ge2}a^2(1/49)^a<1/100`$. This follows from $`\sum_{a\ge1}a^2 z^a=z(1+z)/(1-z)^3`$. Now $`T\ge1+2/7`$. The last trigonometric comparison follows by squaring.

The projection of $`\pi(\mathbb Z^N)`$ modulo $`W`$ is a finitely generated free abelian group. Apply Fourier inversion on its compact character group. For each coordinate the binary characteristic function has modulus $`|\cos(\pi s)|`$ at a phase $`s`$ determined by the character. Taking absolute values under the integral and replacing each factor by $`\phi_G(s)`$ bounds every binary atom by $`\Pr(\pi G\in W)`$. An affine flat missing the image has mass zero.

For a rational subspace $`U\le V`$ set $`\Lambda_U=\{a\in\mathbb Z^N:\pi(a)\in U\}`$ and let $`m(U)=\ln\Pr(\pi G\in U)-\ln\Pr(\pi G=0)`$. For rational $`U,W`$ apply the positive correlation inequality of Regev and Stephens-Davidowitz to the ambient lattice $`\Lambda_{U+W}`$ and its two sublattices $`\Lambda_U,\Lambda_W`$. The discrete Gaussian on this ambient lattice is exactly the law of $`G`$ conditioned on $`\pi G\in U+W`$, with a common scalar rescaling for $`q`$. Since the sublattices intersect in $`\Lambda_{U\cap W}`$, the resulting inequality is

~~~math
 m(U)+m(W)\le m(U\cap W)+m(U+W).
~~~

The statement applies to sublattices of any rank. [Regev and Stephens-Davidowitz, Theorem 5.1](https://arxiv.org/pdf/1502.04796#page=8)

Rotating each packet independently by $`\zeta_t`$ and permuting packets preserves the Gaussian digit law by permuting coordinates. The induced group acts rationally irreducibly on $`V`$. From any vector with a nonzero entry in coordinate $`i`$, subtract its rotation in that coordinate to isolate a nonzero vector there. Its rotations span $`\mathbb Q(\zeta_t)`$ in coordinate $`i`$, and permutations give every coordinate.

The positive supremum of $`m(U)/\dim U`$ over nonzero rational subspaces is attained. Take a maximizing sequence of constant dimension $`d`$ and pass to a convergent subsequence in the compact real Grassmannian after scalar extension to $`\mathbb R`$. Let $`U_*`$ be the rational span of the rational vectors in the limiting real plane. Its dimension is at most $`d`$. The probability of the limit plane is at least the upper limit of the probabilities along the sequence, by the upper limit inequality for indicators of converging closed planes and bounded convergence in its reverse Fatou form. Since $`\pi G`$ takes only rational values, that probability equals $`\Pr(\pi G\in U_*)`$. Also $`m(0)=0`$ and the slope at $`V`$ is positive, so $`U_*`$ is nonzero. It realizes the supremum.

Write $`\lambda`$ for the maximal slope. Supermodularity and the dimension formula show that the sum of any two maximizers is also a maximizer, taking $`m(0)=0`$ at a zero intersection. Hence the maximizer of largest dimension contains all maximizers and is invariant under every symmetry. Irreducibility forces it to be $`V`$. Thus $`m(W)\le(\dim W/D)m(V)`$, or equivalently

~~~math
              \Pr(\pi G\in W)\le\Pr(\pi G=0)^{r/D}.
~~~

To bound the last atom, use the known binary support lower bound $`e^{N/5}`$ on all the packets; independent packets multiply their support sizes. Choose the lexicographically first word for each value. Every set shattered by these representatives is dissociated, meaning all its binary subset sums differ. Otherwise a representative attaining the later pattern of two equal patterns could be decreased without changing its value. The Sauer–Shelah bound therefore gives a dissociated set of at least $`N/20`$ sites, since binary entropy at $`1/20`$ is strictly less than $`1/5`$. For this comparison use $`\ln20<3`$ and $`\ln(20/19)<1/19`$. [Support and proportional dissociation of roots of unity](../2026-12-11/an-exponential-lower-bound-for-subset-sums-of-distinct-roots-of-unity.md)

Independently at each of these sites, the Gaussian digit is a mixture containing a fair $`\{0,1\}`$ digit with weight $`2q/T`$, and a fair $`\{-1,0\}`$ digit with the same weight. The unused mass at zero is nonnegative since $`1\ge2q`$. Conditional on the mixture labels, the residual digits and all outside digits, the fair digits have distinct sums on the selected sublist, including their fixed offsets. If $`j`$ fair digits are active, the conditional zero probability is at most $`2^{-j}`$. Averaging gives $`\Pr(\pi G=0)\le(1-2q/T)^{N/20}`$. Since $`T\le(1+q)/(1-q)=4/3`$, we have $`2q/T\ge3/14`$. This proves the first bound in (1).

## The sharp hyperplane bound and several independent equations

View a nonzero rational linear functional on the packet space as a list of its values on the $`N`$ label columns. At least $`k`$ of its values are nonzero. To see this first take a single packet of squarefree order $`m`$. Multiplication identifies $`\mu_m`$ with the product of the sets $`\mu_p`$ over $`p\mid m`$. In each prime direction every line sum of the resulting array of functional values is zero, by the vanishing sum of all $`p`$th roots. A nonzero such array has support at least $`2^{\omega(m)}`$. Slice along the last prime direction: at least two slices are nonzero, and each satisfies the zero line sums in all remaining directions. Induction proves the bound.

Conversely all rational arrays with those zero line sums are obtained from functionals. The entries omitting the last index in every direction determine the whole array by the line equations. Thus its dimension is at most $`\prod_{p\mid m}(p-1)=\varphi(m)`$. The functional map is injective since the roots span the field, giving equality. In particular the tensor product of vectors $`(1,-1,0,\ldots,0)`$ occurs. It has exactly $`k`$ nonzero entries, all equal to $`1`$ or $`-1`$.

For general $`t`$, put $`m=\mathop{\mathrm{rad}}(t)`$. The field degree over $`\mathbb Q(\zeta_m)`$ is $`t/m`$, so $`1,\zeta_t,\ldots,\zeta_t^{t/m-1}`$ form a basis over that field. The roots in the packet partition into the corresponding $`t/m`$ independent copies of $`\mu_m`$, since $`\zeta_t^{t/m}`$ has order $`m`$. At least one copy in one packet detects any nonzero functional. Conversely the extremal functional on one copy extends by zero elsewhere. For a fixed target, reverse the bits at sites with negative functional value so that all nonzero weights are positive, absorbing a constant shift. The subsets giving that target form an antichain. Sperner's bound on $`k`$ selected nonzero sites after conditioning on all others yields the middle bound in (1). For the extremal functional just constructed the reading is a shifted binomial on $`k`$ fair bits, proving attainment.

To prove the last bound, take the projected columns of rank $`r`$ modulo $`W`$. Every nonzero functional on their span has at least $`k`$ nonzero columns by the preceding argument. Deleting fewer than $`k`$ columns therefore leaves full rank. Greedy removal of whole bases gives $`h`$ disjoint bases of size $`r`$. In Fourier inversion bound all remaining bit factors by one and apply Hölder with exponent $`h`$ to the products from the $`h`$ bases. The map from the character torus to the phases of a basis is surjective and sends Haar measure to Haar measure, since the columns form a full-rank integral matrix in a basis of the image lattice. The integral of the $`h`$th power of each product is $`(\int_0^1|\cos(\pi s)|^h ds)^r`$, proving (1).

## Ordinary cyclic subset sums

Let $`X`$ be the full binary sum of $`1,x,\ldots,x^{n-1}`$ in a prime field and take a second independent word with sum $`X'`$ and readings $`Z'`$. Choose the packet labels on the same $`N`$ positions in the two words. Suppose that conditional on $`X=X'`$, with probability at least $`\eta>0`$ the difference $`Z-Z'`$ belongs to a union of at most $`L`$ affine flats of codimension at least $`r`$. The list of flats may depend on the entire second word. If $`Q_r`$ denotes the right-hand side of (1), then

~~~math
            |\mathop{\mathrm{supp}} X|\ge \frac{\eta}{LQ_r}
            \ge\frac{\eta}{L}\exp\!\left(\frac{3rN}{280D}\right).
~~~

Conditional on the second word, each translated flat has probability at most $`Q_r`$. Intersect with the collision event, use the union bound and then $`|\mathop{\mathrm{supp}} X|\Pr(X=X')\ge1`$. The argument applies at every prime and includes varying codimension fractions. It yields a uniform positive exponent whenever $`rN/D`$ is a positive fraction of $`n`$ and the logarithmic cost $`\ln(L/\eta)`$ lies below its displayed bound by a fixed positive fraction of $`n`$. Uniform capture of that strength for the unrestricted multipliers remains open. [Earlier Shannon rank bound and affine capture formulation](the-fraction-of-cyclotomic-directions-retained-by-ordinary-binary-sums.md)
