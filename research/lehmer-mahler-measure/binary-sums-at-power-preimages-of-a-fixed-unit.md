# Binary sums at all short power preimages of a fixed unit

Let $`S_n(x)`$ be the support of the binary sums on $`1,x,\ldots,x^{n-1}`$, with $`S_0=\{0\}`$. Call a multiplier eligible if its order modulo $`p`$ is at least $`(\log_2 p)^2`$. The following is equivalent to Lehmer's conjecture.

**There exist $`\delta,L>0`$ such that, outside a set of primes of density zero, at most $`L\log p`$ eligible multipliers satisfy $`|S_{\lceil\log p\rceil}(x)|\le p^\delta`$.**

More precisely, if Lehmer fails, then for **every** fixed $`C,\delta,L>0`$, a set of primes of positive lower density has more than $`L\log p`$ eligible multipliers with binary support at most $`p^\delta`$ at $`n=\lceil C\log p\rceil`$. All the binary and pair-sum equalities at these multipliers lift simultaneously to characteristic zero, with a possibly different algebraic number for each multiplier. Each power occurs at most once in these binary sums. The positive lower density can depend on $`C,\delta,L`$. All logarithms without subscripts are natural.

For the forward implication of the equivalence, Breuillard and Varjú's Theorem 4(c) gives some positive support exponent for all eligible multipliers outside a density-zero set of primes. Their logarithms are to base two. To pass from their binary window to $`\lceil\log p\rceil`$ split the longer window into two consecutive blocks of length at most $`\lceil\log p\rceil`$. The support of the longer window has size at most the square of that of the shorter one, so decrease the exponent by a fixed factor. We prove the opposite implication below. [Breuillard and Varjú, *On the Lehmer conjecture and counting in finite fields*, Theorem 4](https://arxiv.org/pdf/1810.13363#page=3).

## The contributions of the residue classes of exponents

One may choose the source unit so that taking any root gives the full degree increase. Given a nontorsion algebraic unit $`\alpha`$, write $`\alpha=\zeta\eta^e`$ with $`e\ge1`$, $`\zeta`$ a root of unity in $`K=\mathbb Q(\alpha)`$, and the class of $`\eta`$ primitive in the free abelian group $`\mathcal O_K^\times/\mu(K)`$. Its absolute logarithmic height is $`h(\alpha)/e`$, and $`[\mathbb Q(\eta):\mathbb Q]\le[K:\mathbb Q]`$, so $`M(\eta)\le M(\alpha)`$. For a prime exponent $`\ell`$ one cannot have $`\eta=\gamma^\ell`$ with $`\gamma\in K`$, because $`\gamma`$ would be a unit. The possibility $`\eta=-4\gamma^4`$ is excluded as well, since $`2\gamma^2`$ would be a unit squaring to $`-\eta`$. By the binomial irreducibility criterion, $`T^b-\eta`$ is irreducible over $`\mathbb Q(\eta)`$ for every $`b\ge1`$. Thus if $`P`$ is the minimal polynomial of $`\eta`$, then $`P(T^b)`$ is irreducible over $`\mathbb Q`$. [Vahlen–Capelli criterion, Theorems 8.1 and 8.2](https://arxiv.org/pdf/0904.3057#page=27).

Let $`\beta^b=\eta`$, and put $`s_j=|S_j(\eta)|`$. For $`n=kb+r`$, $`0\le r<b`$, the following identity is exact in characteristic zero.

```math
                    |S_n(\beta)|=s_k^{\,b-r}s_{k+1}^{\,r}.                \qquad (1)
```

Indeed, grouping sites by their index modulo $`b`$ gives $`b`$ independent choices of sums in $`\mathbb Q(\eta)`$ on the basis $`1,\beta,\ldots,\beta^{b-1}`$. This also proves (1) for any fixed digit alphabet, using the corresponding block support sizes. For independent fair bits the collision probability (the probability two words agree) likewise equals $`c_k^{b-r}c_{k+1}^{r}`$, where $`c_j`$ is the collision probability at $`\eta`$. Reduction at a root $`y`$ of $`P(T^b)\bmod p`$ gives a surjection from the native support to the modular one.

Write $`H=\log M(\eta)`$. For the fixed five digits $`[-2,2]`$, the number $`V_{n,b}`$ of distinct native values satisfies, for a constant depending only on $`\eta`$,

```math
       \log V_{n,b}\le nH+O_\eta\bigl(b\log(2+n/b)\bigr).               \qquad (2)
```

For a single block of length $`j`$, the Minkowski embedding of $`\mathbb Z[\eta]`$ gives at most $`C_\eta(2+j)^d e^{jH}`$ values, $`d=\deg P`$. At each embedding all words have modulus bounded by $`2j\max(1,|\sigma\eta|^{j-1})`$. Partition the embedding box into cells of fixed small side, each containing at most one point of the fixed lattice. Now multiply the block bounds in (1). The division by $`b`$ inside the logarithm in (2) is what permits $`b`$ proportional to $`\log p`$.

## Exact equalities and support size after reduction

Work on one dyadic interval $`X\le p\le2X`$. Take any positive fixed $`C,B`$ and all integers $`n\le C\log(2X)+1`$, $`b\le B\log(2X)+1`$. At sufficiently large $`X`$, the polynomials $`P(T^b)`$ have squarefree reduction throughout this range, since $`p\nmid bP(0)\mathrm{disc}(P)`$. For any representative word $`F`$ with coefficient height at most two and nonzero native value, we have

```math
           \log|N_{\mathbb Q(\beta)/\mathbb Q}(F(\beta))|
                      \le bd\log(2n)+nH .                               \qquad (3)
```

This follows by multiplying the embedding bounds and using $`M(P(T^b))=M(P)`$. Each distinct pair $`(p,y)`$ with $`P(y^b)=F(y)=0\bmod p`$ costs at least $`\log X`$ in (3). For example, the pair determines a different maximal ideal of index $`p`$ in the power order. The Chinese remainder theorem shows that the product of these indices divides the index of the principal ideal generated by $`F(\beta)`$, which is the absolute norm. Thus a fixed nonzero native value can produce additional zeros at only $`O_{P,B,C}(\log\log X)`$ pairs.

If Lehmer fails, choose $`\eta`$ above with $`CH`$ smaller than $`\min(\delta,1)/4`$. By (2) one can choose $`c>0`$ and $`\theta<\min(\delta,1)`$ so that $`V_{n,b}\le X^\theta`$ for all these $`n`$ and $`b\le c\log X`$. Choose one five-digit representative per nonzero value and apply (3). Outside $`O_{P,C}(X^\theta(\log X)^2\log\log X)`$ primes in the dyad, **all** the five-digit returns vanish natively for every such $`b,n,y`$. Zero native values always reduce to zero. The exceptional primes have density zero. This proves equality of the binary partitions and all pair-sum equalities. On a power basis, lifting the residue functional to an integer functional also gives the marked integral lift. The binary support bound itself holds even at discarded primes by surjectivity.

There is a support estimate through saturation for every fixed $`\eta`$ with the primitivity above, with no smallness condition on $`H`$. For each fixed $`A>0`$, outside $`O_{P,B,C,A}(X/(\log X)^A)`$ primes in the dyad, simultaneously at all indicated roots and lengths,

```math
       \log|S_n(y)|=\min\{\log p,\ (b-r)\log s_k+r\log s_{k+1}\}
                                +O_{P,B,C,A}(\log\log X).               \qquad (4)
```

To prove (4), put the uniform law on the distinct native binary values, represented by one word each. Its collision probability is $`1/|S_n(\beta)|`$. For any distinct pair the signed difference has nonzero native value, so (3) bounds the number of primes and roots at which they coincide. Averaging over ordered pairs shows that the **sum** over $`(p,y)`$ of the additional collision probability is $`O(\log\log X)`$. For fixed $`n,b`$, Markov's inequality bounds the number of pairs with additional probability exceeding $`(\log X)^{A+4}/X`$. Sum over $`O((\log X)^2)`$ windows. Cauchy–Schwarz bounds the modular support below by the reciprocal of the total collision probability. Its upper bound is $`\min(p,|S_n(\beta)|)`$. These are (4). If the native size is at most $`X^{1-\epsilon}`$ for fixed $`\epsilon>0`$, the modular support is $`(1-o(1))|S_n(\beta)|`$ outside the same exceptions. Applying (3) with the native word law in place of the uniform law on distinct values gives the corresponding estimate for negative log collision probability, replacing $`\log s_j`$ by $`-\log c_j`$. The law in each window is fixed before averaging over its primes and roots.

For example, take $`P(T)=T^2-T-1`$, $`b=3`$, and $`n=11`$. The two block sizes are $`s_3=7`$ and $`s_4=12`$, giving exactly $`1008`$ binary sums in characteristic zero. At $`y=45`$ modulo $`101`$ these cover all $`101`$ residues. At $`y=12826`$ modulo $`16001`$ all $`1008`$ remain distinct. Both evaluations solve $`P(y^3)=0`$. The [exact verifier](verify_binary_power_preimage_links.py) replays the example and checks the product and distinct-triple kernels below. The finite counts follow by starting with $`\{0\}`$ and adjoining its translate by $`y^j`$ at each site.

## Which modes of the triangle link come from the blocks

At every prime and root with exact five-digit returns, the modular binary support has the same weighted triangle link as the Cartesian product of the native block supports in (1). Indeed, the map is a bijection on the point sets, and equality of two differences is a five-digit return. Thus the identification of difference directions, with all multiplicities, is the same. Write $`q_j`$ for the dimension of the native real Freiman homomorphisms on $`S_j(\eta)`$ modulo constants, including $`q_0=0`$. The multiplicity at the strict threshold of Żuk's criterion is exactly

```math
            \dim\ker(\Delta-I/2)=(b-r)q_k+r q_{k+1} .                   \qquad (5)
```

Indeed a five-digit word vanishes at $`\beta`$ if and only if each of its block words vanishes at $`\eta`$. The rational span of its coefficient rows is therefore the direct sum of the native row spaces, since a return supported in just one block is allowed. Take the orthogonal complements and use the [half-eigenspace formula](the-half-eigenspace-of-the-binary-subset-sum-link.md). Equivalently the real Freiman homomorphisms on a product are sums of Freiman homomorphisms on its factors, by the coordinate rectangles. Power-basis functionals give $`q_j\ge\min(j,d)`$. In particular the modular link has at least $`\min(n,bd)`$ independent exact half-modes, and one can choose an integral mode inducing evaluation modulo $`p`$.

There is a uniform estimate for the functions perpendicular to the sums of one-block functions. Let $`A=\prod_i A_i`$ for finite centrally symmetric sets in abelian groups and let $`m=|A|\ge3`$. Form the weighted link by sampling distinct triples as in the half-eigenspace formula. If a function on its nonzero directions is perpendicular, in stationary measure, to every function of a single block difference, its Laplacian Rayleigh quotient is at least

```math
                       \frac34+\frac1{2(m-2)} .                            \qquad (6)
```

First allow independently sampled endpoints and repetitions. For a direction function define $`Kf(a)=\mathbb E_v f(a-v)`$ and take its adjoint for the uniform point law and induced difference law. Given an ordered pair, the walk keeps one endpoint uniformly and resamples the other independently. Its compression to differences equals $`K^*K`$. The two choices have the same quadratic form because reflection of $`A`$ interchanges their conditional averages. Before compression the operator on centered pair functions is half the sum of the two orthogonal conditional expectations to a single endpoint. Thus every centered eigenvalue of $`K^*K`$ belongs to $`[0,1/2]`$. On a product, $`K`$ and $`K^*K`$ are tensor products of their one-block operators. In the orthogonal complement of sums of one-block functions, each tensor eigenfunction has at least two centered factors, giving adjacency Rayleigh quotient at most $`1/4`$.

Extend the original direction function by zero at the zero difference. Its stated orthogonality is exactly orthogonality to the one-block functions in the with-replacement measure, since conditioning on a nonzero difference gives the stationary measure of the link. From a pair of distinct endpoints, sampling a new endpoint either repeats the replaced endpoint, gives zero difference, or gives a legal distinct triple. Consequently on nonzero directions the true adjacency applied to this extension is $`(mK^*K f-f)/(m-2)`$. This proves (6). Thus even in a family with many exact half-modes, every function orthogonal to the separate block directions has a fixed margin above the threshold.

The bound in (6) is attained whenever two blocks admit nonconstant Freiman gradients. More generally, write $`q_i'`$ for the Freiman dimension modulo constants of block $`i`$. Multiply half-gradients from any $`j\ge1`$ distinct blocks and use the constant function in the other blocks. The product vanishes at the global zero direction and is a with-replacement eigenfunction of adjacency eigenvalue $`2^{-j}`$. It remains an eigenfunction on the true link. The corresponding Laplacian eigenvalue and a lower bound for its multiplicity are

```math
      1-\frac{m2^{-j}-1}{m-2},
      \qquad [z^j]\prod_i(1+q_i' z) .
```

Products of orthogonal choices remain orthogonal because all vanish at zero. In particular the mixed eigenvalue in (6) has multiplicity at least $`\sum_{i<j}q_i'q_j'`$. For the linearly many occupied exponent classes in the construction below this is at least a constant times $`(\log p)^2`$.

When the block lengths are bounded, there is also a uniform separation above the **entire** half-eigenspace. In the with-replacement model a centered direction function attains adjacency quotient $`1/2`$ exactly when $`f(a-b)=g(a)+h(b)`$ for centered endpoint functions. At $`a=b`$ this forces $`f(0)=0`$ and $`h=-g`$, so these are exactly Freiman gradients. Each of the finitely many native block types has a positive distance from $`1/2`$ to its remaining centered eigenvalues. Take $`\gamma>0`$ to be the minimum of these distances and $`1/4`$, omitting empty spectra. By the tensor calculation, all other centered eigenvalues of the full product adjacency are at most $`1/2-\gamma`$. The half-gradients extend by zero at the zero direction. Hence the zero extension of a centered function orthogonal to the true half-eigenspace is perpendicular to all these gradients. The change of sampling in (6) puts its true Laplacian quotient at least $`1/2+m\gamma/(m-2)`$. The constant $`\gamma`$ depends on the finite list of block types and is independent of the number of blocks. Equivalently, for every centered unit direction function $`f`$ and the exact half-eigenspace $`E`$,
```math
          \mathrm{dist}(f,E)^2\le
            \frac{\langle\Delta f,f\rangle-1/2}{\gamma}.
```
This follows by orthogonal projection onto $`E`$.

## Simultaneous binary collisions at different exponents

For distinct exponents $`b_1,\ldots,b_t`$ with selected roots satisfying the exact five-digit return condition, two binary words have the same tuple of modular evaluations if and only if their difference polynomial is divisible over $`\mathbb Z`$ by $`Q(T)=\prod_i P(T^{b_i})`$. The factors are distinct monic irreducibles. Its degree is $`d\sum_i b_i`$, so the joint map is injective once this reaches $`n`$. There is also a bound independent of the exponents. A nonzero word difference $`F`$ of Hamming weight $`w`$ satisfies

```math
              e^{tH}=M(Q)\le M(F)\le\|F\|_2=\sqrt w .                 \qquad (7)
```

The first inequality follows from multiplicativity and the integral quotient. The second is Jensen's inequality and Parseval's identity on the unit circle. Each fiber of the joint map is a binary code of minimum distance at least $`\lceil e^{2tH}\rceil`$. In particular $`2tH>\log n`$ already gives joint injectivity. A single bounded relation can explain only a limited number of the different multipliers. For five-digit relations replace $`\sqrt n`$ by $`2\sqrt n`$. Different modular roots at the same exponent impose the same native relation on such a window and count only once in (7).

For a fixed source there is even a **finite** set of exponents whose joint binary evaluation is injective at every native length. Suppose $`Q`$ divides a nonzero integer polynomial with coefficient absolute values at most $`D`$. Remove any initial zero coefficients. Let $`a`$ count the conjugates of $`\eta`$ inside the unit disk and put $`v_i=-\log|\eta_i|`$ there, so $`\sum_i v_i=H`$ since $`\eta`$ is a unit. At radius $`e^{-u}`$ Jensen's formula bounds the inward-root contribution of $`Q`$ by the root contribution of the whole polynomial. The absolute value of its constant term is at least one. Parseval and the geometric series then give

```math
       \sum_{j,i}(v_i-b_j u)_+
               \le \log D-\tfrac12\log(1-e^{-2u}) .
```

There are $`b_j`$ roots above each inward root at exponent $`b_j`$, accounting for the term on the left. Take $`u=1/(2a\sum_j b_j)\le1/2`$ and use $`1-e^{-2u}\ge u`$. A necessary condition for the multiple is

```math
                   2tH\le 1+\log\!\left(2D^2 a\sum_j b_j\right).       \qquad (8)
```

In particular choose $`b_j=j`$ with $`2tH>1+\log(D^2a t(t+1))`$. For $`D=1`$ the tuple separates all binary words of every fixed length, and for $`D=2`$ it preserves all formal pair-sum equalities without a nonzero return. On any window with exact modular returns for the chosen exponents, the same statements hold in the product of the finite fields. The number of exponents required by (8) depends on the source. For Salem numbers $`a=1`$ independently of the degree.

## Counting genuinely different high-order multipliers

Fix a primorial $`m`$ and take primes splitting completely in the splitting field of $`P(T^m)`$. These primes have positive density, satisfy $`m\mid p-1`$, and every reduced root $`x_0`$ of $`P`$ is an $`m`$th power. The small-order norm estimate allows us to require $`\mathrm{ord}(x_0)\ge\sqrt{p/\log_2p}`$ outside a density-zero set of primes. This exceeds $`c\log p`$ for large $`p`$. [Order estimate, Lemma 6](https://arxiv.org/pdf/1810.13363#page=4).

Put $`B_p=\lfloor c\log p/2\rfloor`$. For each $`t\mid m`$, use $`B_p/2<b=tv\le B_p`$ with $`\gcd(v,p-1)=1`$. There are exactly $`t`$ solutions of $`y^b=x_0`$. Different such $`b`$ cannot share a solution, since $`\mathrm{ord}(y)\ge\mathrm{ord}(x_0)>B_p`$. The fixed-primorial sieve gives a positive lower proportion of the splitting primes on which the total is at least $`c_1B_p\tau(m)/\log z`$, where $`z`$ is the largest prime in $`m`$ enlarged to include the fixed ramified primes of $`P`$, and $`c_1>0`$ is absolute. Briefly, after sieving primes up to $`z`$ by their fixed product, an interval of length $`U/2`$ inside $`[1,U]`$ retains $`(U/2)\prod_{q\le z}(1-1/q)+O_z(1)`$ candidates. The larger divisors remove at most $`U\sum_{q>z,\,q\mid p-1}1/q`$ even on this shorter interval. Conditional on splitting, each prime $`\ell>z`$ divides $`p-1`$ with limiting probability $`1/(\ell-1)`$ by cyclotomic disjointness. Brun–Titchmarsh controls the tail of their weighted sum $`\sum 1/\ell`$. On a positive lower proportion this sum is $`O(1/z)`$, leaving at least a constant times $`(B_p/t)/\log z`$ coprime choices for each fixed $`t`$. [Proof of the fixed-primorial sieve](how-many-small-ramified-fields-represent-residues-at-one-prime.md).

Since $`\tau(m)/\log z`$ is unbounded, the count exceeds $`L\log p`$ for any prescribed $`L`$. Removing the density-zero exceptions to the exact partition statement preserves positive lower density. Under failure of Lehmer, this proves the stated multiplicity and disproves the proposed bound for every $`\delta,L`$. The unconditional existence of one fixed positive support exponent with such an exceptional-multiplier bound remains open.

Here every chosen exponent is proportional to $`\log p`$, so the block lengths range over a fixed finite set. Formula (5) gives at least $`\rho\log p`$ independent half-modes at each counted multiplier, for some $`\rho>0`$. At the same multipliers every other nonconstant Laplacian eigenvalue is at least $`1/2+\gamma`$ for some $`\gamma>0`$ independent of $`p`$. Thus under failure of Lehmer the almost-to-exact spectral estimate already holds uniformly on this family of small binary supports. Its exact half-eigenspaces still carry the modular labels.

One can consequently restrict the counting problem to links with substantial, isolated half-eigenspaces. It would suffice to prove, for some fixed $`C,L>0`$ outside a density-zero set of primes, that at most $`L\log p`$ eligible multipliers at $`n=\lceil C\log p\rceil`$ have all three properties below.

- The residue label on the directions lifts to an integral Freiman gradient.
- The half-eigenspace has dimension at least $`\log p/\log\log p`$.
- Every other nonconstant eigenvalue is at least $`1/2+1/\log\log p`$.

The converse follows from the [marked-lift equivalence](the-half-eigenspace-of-the-binary-subset-sum-link.md), since Lehmer would exclude the mark at a sufficiently large fixed $`C`$. This logarithmic count for isolated, marked half-eigenspaces is open.
