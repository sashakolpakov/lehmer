# How many ordinary endpoints can share a shifted product

Let $`A_j=S_j(x)`$ be the set of binary sums on $`1,x,\ldots,x^{j-1}`$ in $`\mathbb F_p`$. Write $`Y_j=|A_j|`$, $`n=\lfloor\log_2p\rfloor`$ and use the action of projective transformations on $`\mathbb P^1(\mathbb F_p)`$. There are two estimates on the intersection of $`A_j`$ with its nonaffine images.

## A bound at every small-source reduction

Fix a nontorsion algebraic unit $`\beta`$ with $`H=\log M(\beta)<(\log2)/4`$. For each sufficiently large prime $`p`$ admitting a degree-one reduction $`x`$ of $`\beta`$, uniformly over $`n/2\le j\le n`$ and all nonaffine $`g\in\mathop{\rm PGL}_2(\mathbb F_p)`$,
```math
     |A_j\cap gA_j|\le \exp(o_\beta(j))=Y_j^{o_\beta(1)} .
```
The second equality on the scale of exponents uses the fair binary largest-atom bound, which gives $`\log Y_j\ge j I(H)`$ after native transfer, with $`I(H)>0`$ for each fixed $`H>0`$. In particular for **every** pair of modular shifts $`a,b`$ and every $`s\ne0`$,
```math
 \#\{(u,v)\in A_j^2:(u-a)(v-b)=s\}\le Y_j^{o_\beta(1)}.
```
Consequently $`(A_j-a)(A_j-b)`$ contains at least $`Y_j^{2-o_\beta(1)}`$ distinct nonzero elements for every choice of the two shifts. The possible zero rows and columns remove at most $`2Y_j`$ pairs.

To prove the intersection estimate, take three matched pairs with distinct inputs $`u_i`$ and outputs $`v_i`$. If there are fewer than three the claim follows directly. Each endpoint has a unique native lift in $`K=\mathbb Q(\beta)`$, since every nonzero difference has norm at most $`j^{[K:\mathbb Q]}e^{(j-1)H}<p`$. Use the same notation for those lifts. The three rows $`(u_i,1,-u_iv_i,-v_i)`$ give a matrix of rank three both over the residue field and over $`K`$. Indeed each triple of distinct finite projective points can be matched to another by a unique projectivity, and the rows have rank three: the determinant of the columns $`1,u,v`$ is already nonzero unless the triples are affinely related, in which case $`v_i=A u_i+B`$ with $`A\ne0`$ and the columns $`1,u,uv`$ are independent. The signed three-by-three minors give integral entries $`(a_0,b_0,c_0,d_0)`$ of a native matrix reducing to a scalar multiple of $`g`$. Both its determinant and its lower-left entry are nonzero, including after reduction.

For any further modular match $`(u,v)`$, form the four-by-four determinant by appending the row $`(u,1,-uv,-v)`$. Every term is a product of four endpoint values counted with multiplicity. At a conjugate $`z`$ of $`\beta`$ each endpoint has absolute value at most $`j\max(1,|z|^{j-1})`$. Thus if the determinant were nonzero its absolute norm would be at most
```math
              (24j^4)^{[K:\mathbb Q]}e^{4(j-1)H}\lt p
```
eventually. The determinant already vanishes modulo the chosen prime, so it vanishes in $`K`$. Hence all the native pairs satisfy
```math
        (c_0u+d_0)(c_0v-a_0)=b_0c_0-a_0d_0\ne0 .
```
All entries and the nonzero right-hand side have archimedean sizes $`\exp(O_\beta(j))`$ by their minor formulas. The norm of the ideal on the right is at most $`\exp(O_\beta(j))`$. The number of ideal divisors is bounded by the rational divisor count of that norm raised to $`[K:\mathbb Q]`$, hence is $`\exp(o_\beta(j))`$ uniformly in the anchors. Each possible principal factor ideal has at most $`O_\beta(j^{[K:\mathbb Q]})`$ generators satisfying the displayed archimedean bounds: the positive integral norm supplies reciprocal lower bounds on all conjugate moduli, and the logarithms of the units form a fixed lattice, with finite torsion. Since $`c_0\ne0`$, its factor $`c_0u+d_0`$ determines $`u`$. This proves the simultaneous estimate without varying the number field. [Related lifting on the powers themselves](../../solved-conjectures/research/lehmer-mahler-measure/how-projective-images-separate-a-short-geometric-progression.md) · [Native binary atom bound](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

It follows that in the finite Lehmer criterion one may additionally demand the following: at every prefix $`n/2\le j\le n`$, all nonaffine image intersections have size at most $`Y_j^{F(\log Y_j/j)}`$, for any fixed continuous $`F:(0,\log2]\to(0,1)`$. Indeed at each fixed sufficiently small source the observed rate lies in $`[I(H),\log2]`$, on which $`F`$ has a positive minimum. Under failure of the gap one can select such fixed sources with arbitrarily small $`H`$, then take large high-order nonsquare reductions, at which this condition holds simultaneously with the Paley tests. The ordinary growth implication under Lehmer already holds for the unrestricted high-order marks. [Selection and finite criterion](the-paley-operator-on-differences-inside-an-ordinary-collision.md#an-unweighted-graph-on-the-ordinary-subset-sums)

For a concrete finite-width certificate, take either verified degree-ten reducing mark of Lehmer's Salem number at the RFC 3526 group 17 prime. Its measure is below $`1177/1000`$. At every $`j\le5900`$ the exact rational inequality $`(24j^4)^{10}(1177/1000)^{4(j-1)}<2^{6143}<p`$ holds. Thus at these widths every modular matched triple controls all remaining matches through one native factorization, uniformly over the chosen projective map. [Reducing marks](verify_rfc6144_lehmer_radical.py) · [Exact norm comparison and incidence checks](verify_ordinary_projective_incidence.py)


### Size of the divisor loss

In fact the bound on the number of matches $`r`$ is
```math
           \log\max(1,r)
                \le (6\log2+o_\beta(1))\,\frac{jH}{\log j}.
```
The four minors giving $`a_0,b_0,c_0,d_0`$ have total degrees $`3,4,2,3`$, respectively, in input and output endpoints. Thus the determinant has degree six and at most 72 terms before collection. The absolute norm of its principal ideal is at most $`N_*=(72j^6)^{[K:\mathbb Q]}e^{6(j-1)H}`$.

For every ideal $`J`$ of norm at most $`N_*`$ in a fixed number field, its divisor count obeys $`\log\tau_K(J)\le(\log2+o_K(1))\log N_*/\log\log N_*`$. Indeed set $`y=\log N_*/(\log\log N_*)^3`$. There are $`O_K(y)`$ prime ideals of norm at most $`y`$, since above each rational prime lie at most $`[K:\mathbb Q]`$ prime ideals. Each contributes $`O(\log\log N_*)`$ to the log divisor count. The prime ideals of norm above $`y`$ appear with total multiplicity at most $`\log N_*/\log y`$, and a multiplicity $`e`$ contributes $`\log(e+1)\le e\log2`$. Since $`H`$ is fixed and positive, $`\log N_*=6jH+O_\beta(\log j)`$ and $`\log\log N_*=\log j+O_\beta(1)`$. The unit count contributes only $`O_\beta(\log j)`$. This proves the bound with a leading constant independent of the field.

In particular an absolute $`c>0`$ in a lower bound $`\max_g|A_n\cap gA_n|\ge e^{cn/\log n}`$ over nonaffine maps at all sufficiently large candidate marks with arbitrarily small growth rate would exclude any fixed small source with $`6H\log2<c`$. It suffices to establish the dichotomy $`Y_n\ge e^{\kappa n}`$ or $`\max_g|A_n\cap gA_n|\ge e^{cn/\log n}`$ on the restricted high-order marks for some absolute $`\kappa,c>0`$.

### Exact spectra and nearly quadratic sumsets

Write $`F=g(A_j)\cap\mathbb F_p`$ for any nonaffine $`g`$. Nonzero translates of $`F`$ have intersections of size at most $`Y_j^{o_\beta(1)}`$. Indeed $`g^{-1}T_tg`$ for translation by $`t\ne0`$ has exactly one fixed point, namely the finite point $`g^{-1}(\infty)`$, so is nonaffine. The preceding overlap bound applies. For any nonempty $`B\subseteq\mathbb F_p`$, the additive energy counting equal sums from $`B\times F`$ therefore satisfies
```math
   E(B,F)\le |B|\,|F|+|B|^2Y_j^{o_\beta(1)} .
```
This follows by fixing the two elements of $`B`$ and counting the corresponding differences of $`F`$. In particular $`|A_j+F|\ge Y_j^{2-o_\beta(1)}`$, and $`|F+tF|\ge Y_j^{2-o_\beta(1)}`$ simultaneously for every $`t\ne0`$, by Cauchy–Schwarz and $`|F|\ge Y_j-1`$. This extends the analysis of ordinary affine second readings to all other projectivities. [Affine slope and height formula](../../solved-conjectures/research/lehmer-mahler-measure/the-exceptional-dilations-of-a-slow-binary-endpoint-law.md)

Apply this to Lehmer's degree-ten Salem number $`\lambda`$ and a sufficiently large degree-one reduction $`x`$ with $`p\equiv1\bmod4`$. Put $`m=\lfloor n/2\rfloor`$, $`A=S_m(x^2)`$ and $`K_0=|A|`$. The same norm proof applies at this width: $`\mathbb Q(\lambda^2)=\mathbb Q(\lambda)`$, so $`\log M(\lambda^2)=2\log\lambda`$ and $`4m\log M(\lambda^2)\le4n\log\lambda<\log p`$ with a fixed margin. The embedding box gives $`\log|A+xA|\le2m\log\lambda+O_\lambda(\log n)`$. The real sums on the base $`\lambda^2<2`$ have consecutive gaps at most one and span at least $`\lambda^{2m-2}`$. Norm transfer gives $`\log K_0=2m\log\lambda+O_\lambda(\log n)`$, so $`|A+xA|=K_0^{1+o(1)}`$. [Even-lane range and norm bounds](how-long-consecutive-multiples-stay-in-the-signed-even-lane.md#the-matching-lower-count)

Choose any $`\tau\notin A`$ and set $`g(z)=-1/(z-\tau)`$. Its determinant is one. The signed Paley matrix on $`gA`$ is obtained from the one on $`A`$ by a simultaneous relabeling and conjugation by the diagonal signs $`\chi_p(z-\tau)`$. The full signed spectra coincide exactly. Yet $`|gA+xgA|=K_0^{2-o(1)}`$ by the preceding energy bound. Select the larger sign class $`C\subset A`$, of size at least $`K_0/2`$. On $`C`$ even the edge signs agree under relabeling; the ordinary induced Paley graphs on $`C`$ and $`gC`$ are isomorphic. Their corresponding counts obey $`|C+xC|=K_0^{1+o(1)}`$ and $`|gC+xgC|=K_0^{2-o(1)}`$, because the same difference bounds pass to subsets. Such examples occur on a positive density of primes with $`x`$ a nonsquare of order above $`p^{1/3}`$. [High-order nonsquare primes for the fixed Salem number](how-long-consecutive-multiples-stay-in-the-signed-even-lane.md#quadratic-classes-at-primes-where-minus-one-is-a-square)


At the natural width ten for $`p=1061`$, the root $`x=554`$ has order 1060. The 32 even-lane endpoints have 500 ordinary values of $`a+xb`$. With $`\tau=23`$ their isospectral images have 684. The larger constant-sign class contains 22 points. Its two isomorphic graphs give 282 and 411 values respectively. [Exact incidence and switching certificate](verify_ordinary_projective_incidence.py)

## An absolute dichotomy from projective expansion

On a density-one set of primes there is also an absolute $`h>0`$ independent of the mark and width. For every $`x\ne0`$ and $`j`$ satisfying $`K=Y_j\le(p+1)/2`$, write $`\Delta=Y_{j+1}-Y_j`$. For **every** $`g`$ sending $`\infty`$ to a finite point, one has
```math
          4\Delta+4\bigl(K-|A_j\cap gA_j|\bigr)\ \ge\ hK .
```
Thus nearly all of a small ordinary prefix cannot simultaneously survive its next-bit translation and one nonaffine transformation.

For a projective permutation $`T`$ and a fixed subset $`B`$ put $`\partial(T)=|TB\setminus B|`$. This quantity is symmetric under inversion, and $`\partial(TS)\le\partial(T)+\partial(S)`$ by the symmetric-difference triangle inequality. Take $`B=xA_j`$ and let $`U`$ act by addition of one. The prefix recursion gives $`\partial(U)=\Delta`$. Conjugate the proposed $`g`$ by multiplication by $`x`$, obtaining $`G`$. Then $`\partial(G)=K-|A_j\cap gA_j|`$ and $`\partial(GUG^{-1})\le\Delta+2\partial(G)`$.

The transformations $`U`$ and $`GUG^{-1}`$ lift to determinant-one unipotents generating $`\mathop{\rm SL}_2(\mathbb F_p)`$. The second has a finite fixed point $`b`$. Conjugating the pair by translation by $`-b`$ leaves $`U`$ fixed and gives a nonidentity lower unipotent as the other generator. Since the field is prime, their powers supply all elementary upper and lower matrices and these generate the full group. On a density-one set of primes all generating pairs of this group have a common positive vertex expansion constant $`h`$. The same constant works in the transitive action on the projective line by taking the inverse image of a set under $`g\mapsto g\infty`$ and canceling the common fiber size. Consequently $`hK`$ is at most the sum of the four one-sided boundaries for the two generators and their inverses. The triangle inequality above gives the displayed bound. [Strong uniform expansion, Breuillard and Gamburd, Theorem 1.1](https://arxiv.org/abs/0911.3022)

There is a complementary spectral count for subsamples. At $`p\equiv1\bmod4`$ write $`d(P_A)`$ for the maximum eigenvalue count imbalance between the signed Paley matrix and its negative. Every $`g`$ with nonsquare determinant satisfies $`|A\cap gA|\le |A|-d(P_A)`$. For matched finite points, with matrix entries $`a,b,c,d`$, one has
```math
 \chi_p(g(u)-g(v))
   =\chi_p(ad-bc)\,\chi_p(cu+d)\chi_p(cv+d)\,\chi_p(u-v).
```
The signed matrices on the matched domain and image therefore differ by a global minus sign and by conjugation with a diagonal matrix of signs. Interlacing at each threshold gives the bound. [Interlacing and an attained ordinary fiber bound](how-long-both-affine-copies-can-overlap-inside-a-paley-graph.md#a-spectral-lower-bound-for-each-ordinary-growth-step)

The arithmetic estimate permits very large affine overlaps and bounds all nonaffine overlaps by a subpower. The outstanding exponential bound on the number of ordinary sums would need an absolute rate across the small sources. [Exact finite incidence checks](verify_ordinary_projective_incidence.py)
