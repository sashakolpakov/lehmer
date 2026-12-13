# Binary subset sums on arbitrary masks of geometric powers

Let $`x\ne0`$ generate $`\mathbb F_Q`$ over its prime field, $`n\le B\log Q`$, and $`A\subseteq[0,n)\cap\mathbb Z`$ have $`m\ge1`$ elements. Write $`S_A`$ for the set of binary subset sums of the powers at these positions, and $`r_A`$ for the largest number of these positions whose binary sums are pairwise distinct. Such a set of positions is called dissociated. For all $`x,n,A`$,

```math
  \frac{m}{2n-1}\log |S_{[0,n)}|\ \le\ \log|S_A|
     \ \le\ \log\sum_{j=0}^{r_A}\binom mj .                          \tag{1}
```

Consequently a single mask satisfying $`r_A\le c_Bm/\log n`$ forces **every binary word of length $`n`$ to have exactly the same equality relations at $`x`$ as at one algebraic unit $`\beta`$**, for all sufficiently large $`n`$. If $`u=r_A/m\le1/2`$, the lift has $`\log M(\beta)\ll u\log(e/u)`$. This follows by (1), the binomial entropy bound, and the every-prime inverse theorem since $`u\log(e/u)\ll c_B\log\log n/\log n`$ at the stated cutoff after adjusting the constant. If the order of $`x`$ is at least $`n`$, the stronger lower bound $`r_A\gg_B m(\log\log n/\log n)^3`$ follows by combining the full-interval dissociation bound with its translates. [Every-prime inverse theorem](lifting-small-geometric-binary-fibers-at-every-prime.md). [Dissociated powers and the spectral moments](gaussian-spectral-moments-of-short-geometric-progressions-in-every-prime-field.md). [Ordinary periodic dissociated-power theorem](periodic-dissociated-powers-and-the-mahler-gap.md).

## Support size and dissociation

For any ordered list of $`m`$ elements of an abelian group, choose the lexicographically first binary word for each of its distinct subset sums. The restriction of a chosen word to any coordinate set $`I`$ is itself the lexicographically first word for its partial sum. Replacing just those bits by an earlier word with the same partial sum would contradict the original choice. Thus the restrictions to $`I`$ take at most $`|S_I|`$ values. If the representative family shatters $`I`$, all $`2^{|I|}`$ restrictions occur and these partial sums are distinct. The Sauer–Shelah bound on family size gives the right side of (1). In particular a positive support exponent and a positive dissociated fraction are equivalent up to changing constants for arbitrary lists. The list of $`m`$ equal nontorsion entries has $`m+1`$ sums and $`r_A=1`$, attaining the upper bound. [Sauer, *On the density of families of sets*](https://doi.org/10.1016/0097-3165(72)90019-2).

In the powers problem fix any $`N\ge1`$. Each coordinate of $`[0,N)`$ belongs to exactly $`m`$ of the sets $`(s+A)\cap[0,N)`$ as $`s`$ runs through the $`N+n-1`$ integers from $`1-n`$ to $`N-1`$. Under the uniform law on the representatives of $`S_{[0,N)}`$, the entropy of each restriction is at most $`\log |S_A|`$: first use the restriction property, then translation of exponents and multiplication by $`x^s`$. Shearer's inequality gives
```math
       \log |S_A|\ge \frac{m}{N+n-1}\log|S_{[0,N)}| .               \tag{2}
```
Setting $`N=n`$ proves (1). The same argument applies at any nonzero algebraic number. Sending $`N`$ to infinity there bounds the support exponent per retained site below by the ordinary asymptotic support exponent, uniformly in the pattern of the retained sites. [Madiman, Marcus and Tetali, fractional covering inequalities for sumsets](https://doi.org/10.1002/rsa.20385).

## Heat return at every time after erasures

For an odd prime $`p`$, a list of residues $`g_j`$, and any set of labels $`I`$, define the normalized negative log return
```math
 K_t(I)=-\log\mathbb E_{\xi\in\mathbb F_p}
       \exp\left(-t\sum_{j\in I}(1-\cos(2\pi \xi g_j/p))\right),
       \qquad t\ge0 .
```
As a function of $`I`$ it is increasing and submodular. To verify this, write $`c_j(\xi)=\cos(2\pi\xi g_j/p)`$ and tilt the uniform measure by the weight $`\exp(\sum_j J_j c_j)`$, $`J_j\ge0`$. Every covariance of two of the $`c_j`$ under this law is nonnegative. In the two-copy formula for the covariance, put $`\xi=u+v`$, $`\xi'=u-v`$. Uniform $`u,v`$ give independent uniform $`\xi,\xi'`$. If $`s_i(u)=\sin(2\pi u g_i/p)`$, the difference for site $`i`$ is $`-2s_i(u)s_i(v)`$. The product of the two unnormalized weights is
```math
              \exp\left(2\sum_j J_j c_j(u)c_j(v)\right).
```
Expand this exponential. Each contribution to the two-copy covariance is a nonnegative coefficient times the square of $`\mathbb E_u[s_i(u)s_l(u)\prod_j c_j(u)^{a_j}]`$. The expansion is absolutely convergent. Covariances are the mixed derivatives of log partition, so their sign gives decreasing marginal increments of $`K_t`$ on integrating each coupling from zero to $`t`$. Monotonicity follows from $`1-c_j\ge0`$. [Ginibre, *General formulation of Griffiths' inequalities*](https://doi.org/10.1007/BF01646537).

For $`g_j=x^j`$, the translate cover used in (2) now gives, at every time,
```math
     K_t(A)\ge \frac{m}{N+n-1}K_t([0,N)).                            \tag{3}
```
Indeed, sum the successive marginal increments of $`K_t`$ on each member of the cover, in the common coordinate order. Each increment bounds below the corresponding increment on the full set, counted $`m`$ times. This argument allows arbitrary simultaneous choices of the mask.

For $`n=\lfloor\kappa\log p\rfloor`$, $`\mathrm{ord}(x)\ge n`$, the all-prime heat estimate gives $`K_1([0,n))\gg_\kappa n w_n`$, $`w_n=(\log\log n/\log n)^3`$. Therefore $`K_1(A)\gg_\kappa m w_n`$. Fourier inversion gives largest binary atom at most $`\exp(-K_{1/4}(A))`$, since $`|\cos(\pi z)|\le\exp(-(1-\cos(2\pi z))/4)`$. Concavity in time gives $`K_{1/4}(A)\ge K_1(A)/4`$. Every nonempty vertex set of size at most $`\exp(c_\kappa m w_n)`$ also has normalized conductance at least $`c'_\kappa w_n`$ in the graph on these $`m`$ retained generators, by the heat trace conductance inequality. [All-prime heat and conductance bounds, equations (6) and (8)](how-the-mahler-measure-governs-small-set-expansion-in-prime-fields.md#the-sizes-of-sets-with-small-edge-boundary).

For each fixed nontorsion algebraic unit $`\alpha`$, write $`H=\log M(\alpha)>0`$. At every reduction prime and root, choose $`N=\lfloor(\log p)/H\rfloor`$ and $`t=(\log\log p)^2`$. The fixed-polynomial heat asymptotic then gives
```math
             \frac{K_t(A)}m\ge \frac{H}{1+\kappa H}-o_{\alpha,\kappa}(1).
```
For each fixed $`\eta<H/(1+\kappa H)`$ the same lower bound with $`\eta`$ on the right holds at a sufficiently large **fixed** time by the fixed-polynomial estimate. Consequently every retained graph has conductance bounded below by a positive constant on vertex sets up to $`\exp(\eta' m)`$ whenever $`0<\eta'<\eta`$. This holds even for choices of masks depending on $`p`$. [Fixed-unit asymptotic and all-reduction-prime bound, equations (1) and (5)](how-the-mahler-measure-governs-small-set-expansion-in-prime-fields.md#every-reduction-prime).

## A limitation of approximate shift invariance

There exist $`n\asymp\log p`$ distinct elements of $`\mathbb F_p`$ for which the number of binary sums is $`\exp(o(n))`$, multiplication by a primitive root preserves all but $`o(n)`$ of the elements, and no fixed-rank progression of small parameter volume contains a fixed positive fraction of them. Here is a construction exhibiting all three properties simultaneously.

Take integers $`m,h\to\infty`$ with $`n=mh\asymp\log p`$, and choose $`x`$ in $`\mathbb F_p^\times`$. Put
```math
 W=\{t x^j:1\le t\le m,\ 0\le j\lt h\}.
```
Only the last layer can leave $`W`$ under multiplication by $`x`$. Every binary subset sum of $`W`$ is a sum of $`h`$ independent coefficient choices from $`[0,m(m+1)/2]`$ times the layer powers. Hence $`\log |S_W|\le h\log(1+m(m+1)/2)=o(n)`$.

Fix a rank $`R\ge1`$. If a translated rank-$`R`$ progression of parameter volume $`V\le p^{1/(2(R+2))}`$ meets $`R+2`$ distinct layers, express one point $`t_i x^{j_i}`$ from each as $`g_0+\sum_{l=1}^R v_{il}g_l`$, $`|v_{il}|\le N_l`$, $`V=\prod_l(2N_l+1)`$. The $`R+2`$ rows $`(1,v_{i1},\ldots,v_{iR})`$ have a nontrivial integral dependence with coefficients $`|b_i|\le (R+1)!\,V`$. Use a maximal independent collection of columns and take the minors of one more row than its rank. Each minor uses each side at most once. Thus $`x`$ annihilates a nonzero polynomial $`\sum_i b_i t_i X^{j_i}`$ modulo $`p`$. The $`j_i`$ are distinct and $`0<|b_i|t_i<p`$ for each nonzero term at large $`p`$. The number of such polynomials is $`O_R((hm V)^{R+2})`$ counting all choices, using the upper bound on $`V`$. Each has at most $`h`$ roots. The excluded set of multipliers therefore has size at most $`p^{1/2+o_R(1)}`$. Excluding coincidences within $`W`$ costs only $`O(h n^2)`$ further multipliers by the same root count for binomials.

There are $`\varphi(p-1)=p^{1-o(1)}`$ primitive roots. For each fixed $`R`$ the exclusions for ranks through $`R`$ leave a primitive root for all sufficiently large primes. A diagonal choice with $`R`$ tending to infinity arbitrarily slowly gives one sequence handling every fixed rank. Each admissible rank-$`R`$ progression then meets at most $`(R+1)m=o(n)`$ entries of $`W`$. Thus the near preservation of the list by a single high-order scalar, even together with the stated progression exclusion, allows subexponential binary support. For a consecutive geometric progression the uniform positive support exponent remains open.

## The affine generators on vectors concentrated on few residues

Write $`T`$ and $`U`$ for the permutations $`y\mapsto y+1`$ and $`y\mapsto xy`$ acting unitarily on functions on $`\mathbb F_p`$, with counting measure. Suppose $`n\asymp\log p`$ tends to infinity. Along any such family, $`\log|S_{[0,n)}|=o(n)`$ holds if and only if there are mean-zero unit vectors $`v`$ such that
```math
   \log\|v\|_1^2=o(n),\qquad
   \|Tv-v\|_2=o(1),\qquad n\|Uv-v\|_2=o(1).                          \tag{4}
```
The $`\ell^1`$ norm controls concentration in position space. The factor $`n`$ measures the distance in generator steps needed to write the translations by powers as conjugates of $`T`$.

For the forward implication put $`h=n^{-1}\log|S_{[0,n)}|`$, $`K=\lceil h^{-1/4}\rceil`$, and $`M=nK`$. On the exponents $`[-M,n)`$ use independent integer digits supported on $`0,\ldots,K-1`$, with probabilities proportional to $`\sin^2(\pi(i+1)/(K+1))`$. Let $`\nu`$ be the distribution of the resulting sum. Each integer digit decomposes into at most $`K-1`$ binary layers, so
```math
        |\mathrm{supp}\,\nu|\le |S_{[0,n)}|^{(K-1)(K+1)} .
```
Here the window splits into $`K+1`$ translated length-$`n`$ blocks. Put $`\mu=\sum_{s=0}^{M-1} w_s (U^s)_*\nu`$, with $`w_s`$ the same sine-squared law of length $`M`$. Each of the $`M`$ translated exponent windows contains $`[0,n)`$.

For a probability law let its square root denote the nonnegative vector of coordinate square roots. The distance between the square roots of two laws decreases under applying the same stochastic map: Cauchy–Schwarz increases their inner product. The square-root sine vector of length $`K`$, extended by zero, has distance $`2\sin(\pi/(2(K+1)))`$ from its unit shift, by the Dirichlet path eigenvector formula. Translating by any of the first $`n`$ powers shifts one digit in each component of the mixture, at square-root distance at most $`\pi/(K+1)`$. Mapping to the sum and forgetting the mixture index contracts the distance. Applying $`U`$ to $`\mu`$ shifts the mixture weights, giving distance at most $`\pi/(M+1)`$ by the same argument.

Since $`h\ge(\log2)/n`$, $`M=O(n^{5/4})`$. The support of $`\mu`$ has logarithm at most $`\log M+(K^2-1)nh=o(n)`$. The constant projection of $`\sqrt\mu`$ has squared norm at most $`|\mathrm{supp}\,\mu|/p=o(1)`$. Subtract this projection and normalize to obtain a mean-zero unit vector $`v`$. Its squared $`\ell^1`$ norm is at most $`(4+o(1))|\mathrm{supp}\,\mu|`$. Both displacements increase by at most a factor $`1+o(1)`$. This proves (4), even with $`T`$ replaced by the maximum over all first $`n`$ power translations.

Conversely set $`\delta=\|Tv-v\|_2+2n\|Uv-v\|_2`$. Every one of these translations moves $`v`$ by at most $`\delta`$, by the conjugation formula. For the normalized additive Laplacian $`L`$ on these translations this gives $`\langle Lv,v\rangle\le\delta^2/2`$. Jensen's inequality on the spectral measure of $`v`$ and the bound $`|(e^{-tnL})_{ij}|\le e^{-K_t([0,n))}`$ give
```math
               K_t([0,n))\le \log\|v\|_1^2+tn\delta^2/2 .             \tag{5}
```
Under (4) the right side is $`o(n)`$ for each fixed $`t`$. If $`\mathcal C`$ is the fair binary collision, the heat comparison gives $`-\log\mathcal C\le K_t([0,n))+n\log(1+e^{-2t})`$ for $`t\ge1/2`$. First pass to the limit in $`n`$ and then let $`t`$ increase, obtaining $`-\log\mathcal C=o(n)`$. The support–collision bound $`\log|S_{[0,n)}|\ll1+\sqrt{n\log(1/\mathcal C)}`$ finishes the converse. At $`t=1`$ the unconditional high-order heat lower bound also gives $`n^{-1}\log\|v\|_1^2+\delta^2/2\gg_\kappa w_n`$ for all unit vectors. [Heat comparison for every finite abelian group](how-the-mahler-measure-governs-small-set-expansion-in-prime-fields.md#two-sided-comparison-for-finite-abelian-groups). [Support–collision bound with its finite-group proof](which-prime-field-cayley-graphs-have-polynomially-small-gaps.md#from-a-spectral-estimate-to-the-number-of-distinct-subset-sums).
