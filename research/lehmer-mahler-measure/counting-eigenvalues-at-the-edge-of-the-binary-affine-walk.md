# Counting eigenvalues at the edge of the binary affine walk

Let $`A_n(x)`$ be the subset sums of $`1,x,\ldots,x^{n-1}`$ in the additive group of the prime field, and let $`C_n(x)`$ be the probability that two independent fair binary words give the same sum. The two possible next steps of a word define the transition operator

```math
 P_x f(u)=\tfrac12(f(xu)+f(xu+1)),\qquad S_x=\tfrac12(P_x+P_x^*).
```

The spectrum of $`P_x`$ depends only on the multiplicative order of $`x`$. At a positive density of primes there are two multipliers of the same high order with exponentially different binary counts. For the symmetric operator $`S_x`$, the **number** of eigenvalues near one recovers the Mahler measure at every fixed algebraic unit.

Precisely, write $`N_n(p,x)`$ for the number of eigenvalues of $`S_x`$ on mean-zero functions at least $`\cos(\pi/(n+1))`$, with multiplicity. Let $`\alpha`$ be a fixed nontorsion algebraic unit with minimal polynomial $`F`$ and $`H=\log M(F)`$. At every sufficiently large prime admitting a root $`x`$ of $`F`$, uniformly over those roots, take $`n=\lfloor C\log p\rfloor`$ for a fixed $`C>0`$. Then

```math
 \log(1+N_n(p,x))=\max(0,\log p-nH)+O_{F,C}(\log n).
```

If $`CH=1`$, the count stays bounded. If $`CH>1`$, it eventually vanishes. The formula measures the multiplicity up to the edge and applies also when the binary sums have already reached their maximum growth rate. The constants depend on the source polynomial. All logarithms below are natural unless a base is written.

## A pair that the directed spectrum cannot distinguish

In the character basis, $`P_x`$ sends the character of index $`t`$ to $`a(t)`$ times the character of index $`xt`$, where $`a(t)=(1+\exp(2\pi i t/p))/2`$. Write $`r`$ for the order of $`x`$. On a nonzero orbit $`O`$ the characteristic polynomial is $`Z^r-\prod_{t\in O}a(t)`$. The cosets $`O`$ and their products are identical for every generator of the same subgroup. Also $`P_x^*P_x`$ is diagonal with entries $`|a(t)|^2`$, independent of $`x`$. The powers retain the order of the factors through the exact identity

```math
 C_n(x)=p^{-1}\sum_{t\in\mathbb F_p}w_n(t)^2,\qquad
 w_n(t)=\prod_{0\le j\lt n}|a(tx^j)|.
```

This follows from character orthogonality applied to the difference of two words. It also gives $`pC_n(x)=\|P_x^n\|_{\mathrm{HS}}^2`$.

For a concrete pair take primes $`p\equiv11,19\bmod20`$. The two roots of $`X^2-X-1`$ exist modulo $`p`$ and multiply to the nonsquare $`-1`$. Choose the unique root $`x`$ of this polynomial that is a quadratic residue. Its order is odd, so $`y=x^2=x+1`$ has the same order. The primes in these progressions have density $`1/4`$. Outside a density-zero subset their order exceeds $`(\log_2 p)^2`$. Indeed, if the order is at most $`k`$ then $`p`$ divides the product of the nonzero norms of $`\phi^j-1`$ through $`j=k`$, where $`\phi=(1+\sqrt5)/2`$. The log of that product is $`O(k^2)`$. Taking $`k`$ on each dyadic interval gives the assertion.

Set $`n=\lfloor\log p\rfloor`$. A signed difference polynomial $`D`$ of degree less than $`n`$ satisfies $`|\mathrm{Norm}(D(\phi^k))|\ll\phi^{kn}`$ for $`k=1,2`$, by the geometric series in the two embeddings. Since $`2\log\phi<1`$, each nonzero norm has magnitude smaller than $`p`$ eventually. Thus reduction preserves every binary equality at both multipliers. At $`\phi^2>2`$ the highest differing position dominates the entire lower tail. At $`\phi`$ the exact count is Fibonacci. Write $`F_1=F_2=1`$. The powers $`\phi^i`$ and the integers $`F_{i+2}`$ obey the same carrying rule. Replace ones at positions $`i,i+1`$ by a one at $`i+2`$ whenever that position is empty. Carry at the highest adjacent pair. The procedure terminates because each carry reduces the number of ones. Among the resulting words with no adjacent ones, the highest differing power exceeds every competing lower tail, in both evaluations. For $`\phi`$ this follows from the geometric sum with ratio $`\phi^{-2}`$, and for $`F_{i+2}`$ the maximum admissible lower sum is $`F_{i+2}-1`$ by induction. Thus two words agree at $`\phi`$ exactly when their sums with Fibonacci weights agree. Ordinary subset sums of the first $`n`$ Fibonacci weights fill every integer from zero through $`F_{n+3}-2`$, since each new weight is at most one plus the sum of its predecessors. Consequently, for all sufficiently large primes in the two progressions,

```math
 |A_n(x)|=F_{n+3}-1,\qquad |A_n(y)|=2^n .
```

For example $`p=100019`$, $`x=3083`$, $`y=3084`$ give common order $`50009`$. The eleven-position counts are $`376`$ and $`2048`$. In the same prime families the symmetric spectral counts have different exponents. The formula above gives $`N_n(p,x)=p^{1-\log\phi+o(1)}`$ and $`N_n(p,y)=p^{1-2\log\phi+o(1)}`$.

There is also an elementary test for the distinction between a typical generator and the worst one. Among the $`\varphi(r)`$ generators of any fixed order $`r\mid p-1`$,

```math
 \frac1{\varphi(r)}\sum_{\mathrm{ord}(x)=r} C_n(x)
 \le 2^{-n}+\frac{n-1}{\varphi(r)} .
```

Identical words account for the first term. Each other pair gives a nonzero difference polynomial with at most $`n-1`$ roots. If $`n2^n=o(\varphi(r))`$, all but a vanishing fraction of the generators have $`(1-o(1))2^n`$ distinct sums, by Markov and Cauchy–Schwarz. This estimate permits rare multipliers in the very same spectral class.

## A comparison on the original positions

For $`r\ge n+4`$, $`n`$ sufficiently large and odd $`p`$, let $`m=\lceil n^4\log(2p)\rceil`$. Here $`mA`$ means the $`m`$-fold sumset. With an absolute constant in the exponent,

```math
 \frac{p/(2|mA_{n+2}(x)|)-1}{2n+5}
 \ \le\ N_n(p,x)\ \le\ p\exp(O(\sqrt n))\,C_n(x).
```

In the character basis $`S_x`$ acts on cycles. An edge from $`t`$ to $`xt`$ has modulus $`v/2`$ with $`v=|a(t)|`$. Its contribution to the form of $`I-S_x`$, on endpoint values $`b,c`$, is $`(|b|^2+|c|^2)/2-\Re(a(t)b\overline c)`$. This dominates $`(|b|-|c|)^2/2`$ and also $`(1-v)(|b|^2+|c|^2)/2`$.

Cut the edges with $`v\le1-\delta`$, taking $`\delta=n^{-1/2}`$. Lower-bound the form by its separate path forms, retaining the original internal edges and a penalty $`\delta/2`$ times the squared modulus at each cut endpoint. For a path of $`s`$ vertices extend its endpoint moduli linearly to zero over $`q=\lceil1/\delta\rceil`$ extra edges on either side. The endpoint penalties pay for this extension. The first Dirichlet eigenvalue of the extended path bounds the original path energy below by

```math
 \left(1-\cos\frac{\pi}{s-1+2q}\right)\sum_{j=1}^s|b_j|^2 .
```

For an isolated vertex both endpoint penalties are included. By the min–max principle, only paths with $`s\ge n+2-2q`$ can contribute. An uncut cycle is retained in full. Take $`\ell=n-2q-1`$. A contributing path has at least $`s-\ell`$ starting positions of $`\ell`$ consecutive strong edges and $`s\le(\ell+1)(s-\ell)`$. Every site in an uncut cycle is a start. Therefore $`N_n`$ is at most $`(\ell+1)`$ times the number of nonzero starts with $`w_\ell(t)\ge(1-\delta)^\ell`$. The Fourier identity bounds this number by $`p C_\ell(x)(1-\delta)^{-2\ell}`$. Independent agreement of the last $`n-\ell`$ bits gives $`C_n(x)\ge2^{-(n-\ell)}C_\ell(x)`$. These estimates give the upper bound.

For the lower bound, the sum of $`m`$ independent binary words of length $`n+2`$ has at most $`B=|mA_{n+2}(x)|`$ possible values. Its collision probability is at least $`1/B`$. By Fourier inversion this is the average of $`w_{n+2}(t)^{2m}`$. At least $`p/(2B)`$ frequencies have $`w_{n+2}(t)^{2m}\ge1/(2B)`$, since every term is at most one. On each corresponding arc every edge modulus $`v`$ is at least $`\exp(-\log(2p)/(2m))\ge1-1/(2n^4)`$. Omit the zero frequency. Greedily retain paths of $`n+2`$ vertices with at least one unused vertex between any two. A chosen start rules out at most $`2n+5`$ starts on its cycle. On each path gauge away the phases and test the first Dirichlet sine vector. Its Rayleigh quotient for $`S_x`$ is at least $`(1-1/(2n^4))\cos(\pi/(n+3))>\cos(\pi/(n+1))`$ for large $`n`$. The separated vectors have no cross terms, giving the dimension claimed.

The number of almost invariant modes at every high-order multiplier, including its typical exponent, follows from a finite Fourier path comparison. [Universal and typical bounds for the symmetric affine graph](the-slow-modes-present-at-every-high-order-affine-graph.md)

## Counting long arcs at a fixed algebraic multiplier

Choose a constant $`\delta_F>0`$ so small that $`v(t)>1-\delta_F`$ implies that the centered representative $`z`$ of $`t`$ satisfies $`|z|<\eta p`$ with $`\eta\sum_i|F_i|<1`$. Repeat the path comparison with this fixed cutoff. Every contributing path supplies consecutive strong edges of length $`L=n-O_F(1)`$. An entirely strong cycle is impossible. Extending its centered representatives periodically would give the rational recurrence $`F`$ at every position, while $`F`$ has no root of unity. Thus this reasoning also holds if the order is below $`n+4`$ (and the order tends to infinity at a fixed nontorsion source).

On such an arc let $`z_j`$ be the centered representative of $`tx^j`$. The integer $`\sum_i F_i z_{i+j}`$ is divisible by $`p`$ and has magnitude less than $`p`$, so it vanishes. Put $`d=\deg F`$, and let $`T`$ be the integral recurrence matrix that shifts a column of $`d`$ consecutive values forward once. Write $`V`$ for the matrix with columns $`(1,\alpha_i,\ldots,\alpha_i^{d-1})^{\mathrm{t}}`$ at all conjugates $`\alpha_i`$. These columns form an eigenbasis of $`T`$.

For a starting position take $`w=(z_0,\ldots,z_{d-1})^{\mathrm{t}}/p`$ and write $`w=V c`$. The bounds on the first and last $`d`$ coordinates of the arc give

```math
 |c_i|\le K_F\,\min(1,|\alpha_i|^{-L}).
```

The same bounds, with twice the constant, hold for differences of starts. For a nonzero difference $`w`$, or for a single nonzero start compared with zero, the integral columns $`pw,Tpw,\ldots,T^{d-1}pw`$ all reduce into one line modulo $`p`$. Their determinant is divisible by $`p^{d-1}`$, by subtracting a multiple of the first column from each of the others. It is nonzero because $`T`$ has irreducible characteristic polynomial and $`pw`$ is a nonzero rational vector. Diagonalizing gives

```math
 |\det V|^2\prod_i |c_i|=|\det(w,Tw,\ldots,T^{d-1}w)|\ge p^{-1}.
```

Scale the coordinates by the factors $`\min(1,|\alpha_i|^{-L})`$. Their product is $`e^{-LH}`$, counted over all embeddings. In the scaled box distinct points are separated in supremum norm by at least a constant times $`(e^{LH}/p)^{1/d}`$. The real dimension is $`d`$, since complex coordinates occur in conjugate pairs. Packing gives $`O_F(1+p e^{-LH})`$ starts. A nonzero start requires $`p e^{-LH}\gg_F1`$ by the same determinant. To count the eigenvalues without a factor of $`n`$, impose a zero on the vector at every start of $`L=n-2q-1`$ strong edges, where $`q=\lceil 1/\delta_F\rceil`$. The codimension is at most the number of such starts. Cut at the weak edges and at these prescribed zeros. Every remaining free interval has at most $`L`$ vertices, since $`L+1`$ consecutive free vertices joined by strong edges would have a prescribed zero at their first vertex. An edge to a prescribed zero supplies half the squared modulus of the adjacent free endpoint. Thus both endpoints of every free interval have the required penalty and the ramp estimate gives energy strictly above the cutoff. Min–max gives $`N_n\ll_F p e^{-nH}`$ with $`N_n=0`$ when $`p e^{-nH}`$ is sufficiently small.

For the lower bound, the native sums with digits from zero to $`m`$ satisfy $`|mA_{n+2}(\alpha)|\le \exp(nH+O_{F,C}(\log n))`$. Indeed the embedding coordinates occupy a box with radii $`O_F(m(n+2)\max(1,|\alpha_i|^{n+2}))`$. Counting points of the fixed order lattice in this box proves the bound, and reduction can only decrease the size. Also $`p\le|\mathrm{Norm}(\alpha^r-1)|\le2^d e^{rH}`$. Thus $`r\ge n+4`$ when $`CH<1`$ and $`p`$ is sufficiently large. Applying the finite lower bound gives the claimed logarithmic formula. When $`CH\ge1`$ the upper estimate suffices.

## The uniform question

For any fixed $`C>0`$, Lehmer's conjecture is equivalent to the existence of $`\epsilon>0`$ such that on a density-one set of primes every $`x`$ of order at least $`(\log_2p)^2`$ satisfies $`N_{\lfloor C\log p\rfloor}(p,x)\le p^{1-\epsilon}`$.

For the forward direction, the logarithmic-width finite-field subset bound under Lehmer gives $`|A_n(x)|\ge p^\gamma`$ for some fixed $`\gamma>0`$ at these orders. One may use the all-prime lifting bound here. Among the binary words choose the lexicographically first representative of each value. If their restrictions to a subset of positions realize every pattern, all sums on those positions are distinct. Indeed a collision would replace the lexicographically later pattern in its representative by the earlier one. The Sauer–Shelah lemma thus forces a subset of at least $`c_\gamma n`$ positions with completely distinct sums (with $`C`$ fixed). Conditioning on all other bits bounds the largest atom, hence also $`C_n(x)`$, by $`2^{-c_\gamma n}`$. The finite upper comparison proves the desired power saving. [Logarithmic-width subset bound and hypotheses](lifting-small-binary-supports-at-logarithmic-width-at-every-prime.md). [Binary masks and dissociation](binary-subset-sums-on-arbitrary-masks-of-geometric-powers.md). [Finite-field formulations](https://doi.org/10.19086/da.8306).

Conversely, if Lehmer fails, take a fixed nontorsion unit with $`CH<\epsilon`$. A positive density of primes split its minimal polynomial. Removing the primes of order at most $`(\log_2 p)^2`$ discards a density-zero set by the same norm-product argument as above. At the remaining primes the count is $`p^{1-CH+o(1)}`$, contradicting the proposed bound. The uniform power saving is open.

At each individual prime there is an unconditional count of exceptions. For fixed $`C>0`$ and small fixed $`u>0`$, let $`E_p(u)`$ count eligible multipliers with $`N_n(p,x)\ge p e^{-un}`$. The upper comparison implies a binary atom of mass at least $`\exp(-un-O(\sqrt n))`$, since the collision probability is at most the largest atom. The finite-width large-fiber count, applied at $`u+\eta`$ and then with $`\eta\downarrow0`$, gives

```math
 \limsup_{p\to\infty}\frac{\log(1+E_p(u))}{\log p}
 \le \frac{Cu^2}{4\log(1/u)}
   \left(1+O_C\!\left(\frac1{\log(1/u)}\right)\right).
```

The difference of one bit between floor and ceiling changes the largest atom by at most a factor of two. The exponent can be made small, but the estimate permits an exceptional multiplier at every prime. [Large individual binary fibers, equation (3)](the-largest-binary-fiber-at-one-multiplier-in-every-prime-field.md#counting-multipliers-with-a-large-individual-fiber).
