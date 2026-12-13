# A distance and two Laplacians on the prime cycle for the full Mahler gap

Fix an odd prime $`p`$, put $`n=\lceil\log_2p\rceil`$, and take $`x\in\mathbb F_p^\times`$. Form the undirected Cayley graph $`G`$ of the additive group on the labeled jumps $`\pm1,\pm x,\ldots,\pm x^{n-1}`$. Use ordinary unweighted graph distance. Retain the graph if zero has $`2n`$ distinct neighbors and the distance in $`G`$ from zero to $`1/2\bmod p`$ exceeds $`n^3`$. The two furthest vertices from zero in the ordinary jump-one cycle are $`\pm1/2`$. Negation interchanges them and preserves $`G`$, so either gives the same test.

Let $`L_1`$ be the unnormalized Laplacian of the jump-one cycle, and let $`L_{>0}`$ be the sum of its analogues on jumps $`x,\ldots,x^{n-1}`$. The smallest generalized eigenvalue on mean-zero functions is
```math
 R_p(x)=\min_{1\le h\lt p}
       \frac{\sum_{j=1}^{n-1}\sin^2(\pi h x^j/p)}{\sin^2(\pi h/p)}.
```
Write $`H_*=\inf_\alpha\ln M(\alpha)`$ over nontorsion algebraic units. Taking a maximum of zero for an empty retained set gives the exact identity
```math
       \limsup_{p\to\infty}\ \max_{x\ \text{retained}}R_p(x)
                   =\frac1{e^{2H_*}-1},                                   \tag{1}
```
where the right side is infinite when $`H_*=0`$. Thus Lehmer's conjecture is equivalent to an **absolute upper bound** on the least relative eigenvalue, on this intrinsic class of prime-cycle graphs. All quantities tested on the left are defined on the original prime cycle and use the original binary width. The upper bound holds at every sufficiently large prime. The only distinguished subgraph needed is the ordinary jump-one cycle.

## Why a bounded ratio gives binary growth

For any prime, any nonzero multiplier and any subset $`J`$ of the $`n`$ sites, the Shannon entropy of the fair binary sum and its number of values satisfy
```math
      \ln|\Sigma_J(x)|\ge H_{\mathrm{bin}}(J)
         \ge \frac{3(\ln2-h_2(1/4))\,|J|}{64(1+\pi^2R_p(x)/4)},           \tag{2}
```
where $`h_2`$ is binary entropy in nats. This implication needs no distance or order hypothesis.

Choose a minimizing frequency $`h`$ and let $`u_j`$ be the signed centered representative of $`hx^j/p`$. Put $`s=|u_0|>0`$ and $`B=\pi^2R_p(x)/4`$. The elementary bounds on sine give $`\sum_{j=1}^{n-1}u_j^2\le Bs^2`$. Independently retain each site of $`J`$ with probability $`q=1/[16(1+B)]`$, obtaining a mask $`I`$. Conditional on a site $`i`$ being retained, the expected sum of $`u_{j-i}^2`$ over retained sites $`j>i`$ is at most $`qBs^2`$. Thus with conditional probability at least $`3/4`$ this sum is at most $`s^2/4`$.

Fix the mask, put independent fair bits on it, and expose the bits in increasing index order. Given the bits before a site satisfying that bound and the endpoint, apply the character with frequency $`h x^{-i}`$ to the remaining sum. The two possible means on the circle for the bit at $`i`$ differ by distance $`s`$. The future-bit noise before reduction modulo one has variance at most $`s^2/16`$. Decoding by the nearer mean makes an error only when the centered real noise has magnitude at least $`s/2`$, an event of probability at most $`1/4`$. Its conditional mutual information is therefore at least $`\ln2-h_2(1/4)`$. The chain rule sums these contributions, and averaging over masks gives (2). Adding the omitted independent bits cannot decrease endpoint entropy.

## From the distance to an approximating character

The box with coefficients $`0,\ldots,n^2`$ in the $`n`$ generators is contained in the graph ball of radius $`n^3`$. Thus at any retained multiplier its sumset misses at least one residue. Apply the finite digit-box inverse with
```math
    Q=\ln p,\qquad w=\ln\!\left(n^2/(C\sqrt{\ln(2n)})\right),
```
where $`C`$ is the absolute covering constant. Its conditions $`w\ge4`$ and $`n\ge4\lfloor Q/w\rfloor+6`$ hold for large $`p`$. We obtain a primitive marked polynomial $`D`$ with nonzero endpoints and a number $`c`$ satisfying
```math
  1\le\deg D\le c\le Q/w,\qquad (n-2c-1)\ln M(D)+wc\le Q .
```
Since $`Q\le n\ln2`$ and $`wc>(2c+1)\ln2`$ eventually, $`M(D)<2`$. Both endpoints are units. Choose a monic irreducible factor $`P`$ vanishing at $`x`$. It is nontorsion: the distinct neighbors force $`\mathop{\mathrm{ord}}_p(x)\ge n`$, so any cyclotomic label of order $`q`$ would have $`q\ge n`$ and degree $`\varphi(q)\ge q/(1+\log_2 q)>Q/w`$ for large $`n`$. Let $`d=\deg P`$ and $`M=M(P)`$. The inverse gives the dimension-sensitive slack
```math
              (M^{n-1}/p)^{1/d}\le e^{-(w-2\ln2)c/d}\le4e^{-w}.          \tag{3}
```
[Finite digit-box inverse, equation (4)](../2026-12-09/the-digit-alphabet-needed-to-cover-every-multiplier-above-an-order-cutoff.md#a-cube-covering-bound-in-the-finite-inverse)

Let $`v_j`$ be the vectors of the powers of a root of $`P`$ in the integral power basis, $`G_n=\sum_{j<n}v_jv_j^\mathsf T`$, and $`I`$ the index-$`p`$ kernel lattice in these coordinates. It is an ideal in the power order. Any nonzero element $`a\in I`$ has norm divisible by $`p`$. Writing it as a real combination of the $`v_j`$ of least squared coefficient norm gives, by Cauchy–Schwarz in each embedding,
```math
  p\le(\sqrt n\,\|G_n^{-1/2}a\|_2)^d M^{n-1}.
```
Euclidean transference applied to the lattice $`G_n^{-1/2}I`$ therefore bounds the covering radius of its dual by
```math
      \frac{d\sqrt n}{2}(M^{n-1}/p)^{1/d}
        \le 2d\sqrt n\,e^{-w}\ll \frac{\sqrt{\ln(2n)}}{\sqrt n}.          \tag{4}
```
This uses only $`d\le n`$. Approximating any real functional in this metric approximates the full vector of its values on $`v_0,\ldots,v_{n-1}`$ with the same Euclidean error. A dual point in power coordinates reduces to a character of $`\mathbb F_p`$ modulo one. [Banaszczyk's Euclidean transference bound](https://doi.org/10.1007/BF01445125)

To prove the upper inequality in (1) it suffices to consider $`H_*>0`$, and write $`A=1/(e^{2H_*}-1)`$. The stable real functional for $`P`$ takes value one at the initial site and has squared sum over all later sites equal to $`1/(M^2-1)\le A`$. It is obtained by projecting the constant function onto the Hardy-space span of the kernels at the contracting conjugates. Scale the functional by $`\theta=n^{-1/8}`$ and approximate it by (4). Its initial phase is $`\theta+o(\theta)`$, giving a nontrivial finite character. The Euclidean norm of its sine values on positive sites is at most $`\pi(\theta\sqrt A+o(\theta))`$, by the Lipschitz bound and $`|\sin t|\le|t|`$. Its initial sine magnitude is $`\pi\theta(1+o(1))`$. This proves $`R_p(x)\le A+o(1)`$ uniformly in all retained marks. [Stable extremizer, equation (3)](the-mahler-measure-from-a-ratio-of-two-prime-cycle-laplacians.md#the-stable-sequences-and-the-two-constants)

## Reaching the limiting value

For the lower inequality fix a nontorsion unit $`\alpha`$ with $`M(\alpha)<\sqrt2`$ and degree $`d`$. It has roots modulo arbitrarily large primes: given any finite product of primes, evaluating its monic unit polynomial at large multiples of the product gives an integer coprime to it and unbounded in modulus. At any such root, the order $`q`$ satisfies $`p\le|N(\alpha^q-1)|\le2^d M(\alpha)^q`$. Thus $`q>2n`$ for all sufficiently large root primes, which gives $`2n`$ distinct neighbors.

A walk of at most $`n^3`$ steps to $`1/2`$ would give an integer polynomial $`W`$ of degree below $`n`$ with $`\|W\|_1\le n^3`$ and $`2W(x)=1\bmod p`$. The algebraic integer $`2W(\alpha)-1`$ is nonzero because $`1/2`$ is not an algebraic integer. Its norm is divisible by $`p`$, while its absolute norm is bounded by $`(2n^3+1)^d M(\alpha)^{n-1}<p`$ eventually. This proves retention at every sufficiently large root prime. The fixed-unit Laplacian limit gives $`R_p(x)\to1/(M(\alpha)^2-1)`$ there. Finally the infimum defining $`H_*`$ is unchanged on restricting to $`M<\sqrt2`$: the real root of $`T^3-T-1`$ already has measure strictly between one and $`\sqrt2`$. This proves (1), including the infinite case. [Fixed-unit Laplacian limit](the-mahler-measure-from-a-ratio-of-two-prime-cycle-laplacians.md)

The open graph inequality is uniform in $`p`$ and in the retained multiplier. The fixed-source limit and the distance-to-target inverse alone do not give a finite value for the supremum in (1).
