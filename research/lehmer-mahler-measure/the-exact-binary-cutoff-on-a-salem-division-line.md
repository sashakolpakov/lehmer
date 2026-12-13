# The exact binary cutoff on a Salem division line

Write $`S_n(z)=\{\sum_{j<n}\epsilon_jz^j:\epsilon_j\in\{0,1\}\}`$, with $`0\le j<n`$, and $`h(z)=\lim_{n\to\infty}n^{-1}\log|S_n(z)|`$. The limit exists by submultiplicativity. Let $`u>1`$ be the primitive Salem generator on a division line, and put $`H=\log u`$. The line consists of all algebraic numbers $`\beta`$ for which $`\beta^a=u^b`$ for some nonzero integers $`a,b`$. Thus arbitrary multiplication by a root of unity is allowed. Then

```math
             h(\beta)\ge\min\{H,(\log 2)/4\}.                           \tag{1}
```

In fact the infimum on the line is attained at $`u`$ and equals $`H`$ whenever $`H\le(\log 2)/2`$. At any threshold $`0<\tau<(\log 2)/4`$, a line admits a representative of growth rate below $`\tau`$ exactly when $`u<e^\tau`$. The analogous weak inequality holds for growth rates. For the finite test $`|S_m(\beta)|\le e^{m\tau}`$, even one successful width requires $`u<e^\tau`$, and that strict condition makes $`u`$ pass at every sufficiently large width.

## Removing radical powers and controlling the remaining modulus

Put $`K=\mathbb Q(u)\subset\mathbb R`$, using the expanding real embedding. Every positive power of $`u`$ generates $`K`$. Indeed no two conjugates have torsion ratio, as is seen by sending one of them to the unique expanding root. The positive units of $`K`$ on this division line form $`\langle u\rangle`$. To recall the primitivity convention, the relative norm-one units over $`\mathbb Q(u+u^{-1})`$ have rank one. Any positive $`K`$-unit on the line has relative norm torsion, and at a compact place the norm is positive, hence one. Choose the positive generator greater than one. [Primitive generator in a Salem field](linear-measure-from-quadratic-logarithms-and-the-salem-obstruction.md#the-salem-field-and-its-signed-permutations).

For $`\beta`$ on the line choose $`a>0`$ with $`\beta^a=u^b`$. In $`A=K(\mu_\infty)`$ all $`a`$th roots of unity are present. Thus $`A(\beta)/A`$ is Galois and its group acts on $`\beta`$ by a subgroup of $`\mu_a`$ of order $`\ell=[A(\beta):A]`$. Put $`z=\beta^\ell\in A`$. Over $`\mathbb Q(z)`$ the degree of $`\beta`$ is at most $`\ell`$ by its binomial and at least $`\ell`$ by extending scalars to $`A`$. Consequently the powers $`1,\ldots,\beta^{\ell-1}`$ are independent over $`\mathbb Q(z)`$. Splitting digit positions by residue class gives, for $`n=\ell q+r`$, $`0\le r<\ell`$,

```math
           |S_n(\beta)|=|S_{q+1}(z)|^r|S_q(z)|^{\ell-r},
           \qquad h(\beta)=h(z),\qquad S_0(z)=\{0\}.                    \tag{2}
```

The extension $`A/K`$ is abelian, since its automorphisms restrict injectively to the cyclotomic field. Complex conjugation $`c`$ fixes $`K`$. For every $`\sigma\in\mathrm{Gal}(A/K)`$ we have $`\sigma z=\xi z`$ for some root of unity $`\xi`$, because $`z^a=u^{b\ell}`$. Commuting $`\sigma`$ with $`c`$ yields $`\sigma(z\bar z)=\xi\bar\xi z\bar z=z\bar z`$. In particular $`|z|^2`$ is a positive $`K`$-unit on the line, so $`|z|^2=u^s`$ for an integer $`s\ne0`$. Inverting $`z`$, which preserves every binary cardinality by reversing the digit word, lets us take $`s>0`$.

## The binary rate in one or two real dimensions

For any complex $`z`$ with $`R=|z|>1`$ one has $`h(z)\ge\min(\log R,\log 2)`$. Here is a useful direct proof. The compact attractor $`E`$ of $`w\mapsto w/z`$ and $`w\mapsto 1+w/z`$ is the union of its two images. If they are disjoint, every two finite words distinguished at their first differing digit have disjoint cylinder sets, so $`|S_n(z)|=2^n`$. If the images meet, the attractor is connected. In fact, start with its convex hull and iterate the two maps simultaneously. The resulting compact sets are nested and connected, since the two images at each step contain the common point of the two images of $`E`$. Their intersection is $`E`$. A projection of $`E`$ onto the line through two points realizing its diameter is an interval of length $`\mathrm{diam}(E)>0`$. Covering it by the projections of the depth-$`n`$ cylinder sets gives $`|S_n(z)|\ge R^n`$, since each projected diameter is at most $`R^{-n}\mathrm{diam}(E)`$. Reversal and scaling identify the cylinder translations with the finite binary sums.

If $`z`$ is nonreal and $`R\le2^{1/4}`$, the stronger bound $`h(z)\ge2\log R`$ holds. Multiplication by $`1/z`$ on the real plane is a contraction with determinant $`R^{-2}\ge2^{-1/2}`$, and $`1`$ is cyclic since $`1/z`$ is nonreal. By Hare and Sidorov's interior theorem the attractor has positive area. Their digit choices $`-1,1`$ and the present $`0,1`$ are related by an invertible affine change. The $`|S_n(z)|`$ cylinder sets each have area $`R^{-2n}`$ times the area of the attractor. [Hare and Sidorov, Theorem 1.1](https://doi.org/10.4064/sm8359-1-2016).

Apply these bounds with $`R=u^{s/2}`$. If $`s\ge2`$, the first bound gives $`h(z)\ge\min(H,\log2)`$. For $`s=1`$ and real $`z`$ we have $`z^2=u`$ and $`[\mathbb Q(z):K]=2`$ by primitivity. Splitting the even and odd digits as in (2) gives $`h(z)=h(u)`$. For $`s=1`$ and nonreal $`z`$, the area bound gives $`h(z)\ge H`$ if $`H\le(\log2)/2`$. At larger $`H`$ the first bound gives $`h(z)\ge\min(H/2,\log 2)>(\log 2)/4`$. Finally $`h(u)=\min(H,\log2)`$ by the one-dimensional bound, the binary alphabet ceiling, and the fixed-unit support bound $`|S_n(u)|\le (1+2n)^{[K:\mathbb Q]}u^{n-1}`$. This proves (1) and the claimed infimum. The shared-position inequality $`|S_m(\beta)|\ge2\exp((m-1)h(\beta))`$ proves strictness at the finite threshold, since $`\tau<\log2`$. [Fixed-unit embedding bound](the-mahler-exponent-for-growing-digit-alphabets-at-every-prime.md#sharpness-on-a-positive-proportion-of-primes) · [Shared-position inequality](one-shared-digit-in-binary-subset-sums.md).

For example $`\mathbb Q(iu)=K(i)`$ because $`(iu)^2=-u^2`$ generates $`K`$. Even and odd digits split over $`K`$, so $`h(iu)=h(-u^2)=\min(2H,\log 2)`$. Changing the sign of the base only complements digits at odd positions, up to a fixed translation at each width. Thus the growth rate can vary among representatives of the same line.

The lower bound (1) works with $`H=\log u`$ for any primitive generator $`u>1`$ in a real stable power field, whether the other archimedean places expand or contract. The proof uses only that every positive power generates $`K`$ and that $`u`$ generates the positive units on its line in $`K`$. The infimum conclusion with this $`H`$ applies when $`\log M(u)=\log u`$.

## Exact contribution to the prime-field count

For the polynomial-time graph at $`b\ge16`$, write $`\tau=(\log2)/b`$, $`L=\lfloor\log_2p\rfloor+1`$ and $`m=\lfloor\log_2 L\rfloor`$. Its vertices are the $`x\in\mathbb F_p^\times`$ with $`\mathrm{ord}(x)\ge L^2`$ and $`|S_m(x)|\le e^{m\tau}`$. Edges identify equal signed powers with positive exponents at most $`m^2`$. At every sufficiently large prime the exact lifting theorem identifies each component with a single algebraic division line at one common reduction place. All binary equalities through width $`m`$ are preserved. Let $`R_b^{\mathrm{Sal}}(p)`$ count the components whose lines contain a conjugate of a Salem number. Let $`N_b^{\mathrm{Sal}}`$ count rational Galois orbits of primitive Salem lines with $`1<u<2^{1/b}`$, using the expanding real generator to test the inequality. Then, in the extended nonnegative reals,

```math
  \lim_{X\to\infty}\frac{1}{\pi(2X)-\pi(X)}
      \sum_{X\lt p\le 2X} R_b^{\mathrm{Sal}}(p)=\frac12 N_b^{\mathrm{Sal}}.       \tag{3}
```

[Lifting all vertices and identifying their lines](a-polynomial-time-count-of-slow-subset-sum-families-in-a-prime-cycle.md#why-the-shorter-test-suffices-at-every-prime).

A successful lift $`\beta`$ on a Salem line forces $`\log u<\tau`$ by (1) and the finite-width strictness, after conjugating that line to its expanding embedding. Conversely fix one qualifying orbit with primitive polynomial $`P`$ of degree $`d`$. Every prime-field root of $`P`$ passes the binary count for all sufficiently large $`p`$ by the native upper bound. Outside a density-zero set all these roots are eligible as well. Indeed the nonzero norms of $`u^j-1`$ through $`j\le(\log_2(2X)+1)^2`$ exclude only polynomially many dyadic primes in $`\log X`$.

There is also an upper bound when the representing $`\beta`$ varies with $`p`$. Its degree is less than $`m`$ and its logarithmic measure is at most $`\tfrac12\log m`$ since it divides a nonzero signed difference. Hence its polynomial discriminant has log absolute value $`O(m\log m)=o(\log p)`$ by the Vandermonde bound. At a place with $`\bar\beta=x\in\mathbb F_p`$, the residue field of $`\mathbb Q(\beta)`$ is therefore $`\mathbb F_p`$ by Dedekind's factorization theorem. The stable field of the line is contained in $`\mathbb Q(\beta)`$, since a power of $`\beta`$ is a nonzero power of the primitive generator. Thus that generator also reduces into $`\mathbb F_p`$ at the same place. This argument concerns visibility of the primitive root. Its multiplicative order is controlled by the preceding sieve for the fixed orbit.

For this fixed orbit, omitting the finitely many discriminant primes of $`P`$, the number of visible lines is half the number of its prime-field roots. Indeed the primitive generators above a line among these conjugates are exactly the inverse pair. Power stability excludes any second conjugate of either orientation differing by torsion. The fixed-orbit contribution thus equals this half-count outside the order sieve, and is always at most $`d/2`$. Chebotarev and the fixed-point formula for a transitive permutation group give mean one for the number of linear roots of $`P`$, hence mean $`1/2`$ for these components. If $`N_b^{\mathrm{Sal}}`$ is finite, sum over precisely those fixed orbits. If it is infinite, each finite subcollection supplies its own lower bound, giving divergence. The same conclusion holds after deleting any set of rational primes of density zero. [Frobenius counts on division lines](counting-multiplicatively-unrelated-exceptions-in-a-prime-cycle.md#roots-visible-at-a-prime).
