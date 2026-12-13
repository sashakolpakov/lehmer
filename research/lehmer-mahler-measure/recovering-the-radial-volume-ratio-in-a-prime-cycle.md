# Recovering the radial volume ratio in a prime cycle

For an algebraic unit $`\alpha`$ of degree $`d`$, write $`H=\log M(\alpha)`$ and $`\rho_i=|\alpha_i|`$ for its conjugate moduli, counting each embedding. At a positive width $`n`$ define

```math
 F_n(Y)=\prod_{i=1}^d(1+Y\rho_i^n).
```

A slow digit test in $`\mathbb F_p`$ supplies a root $`x`$ of the minimal polynomial of $`\alpha`$ and measures its degree $`d`$. The following finite minimum recovers $`F_n(1)`$ with exponentially small relative error, uniformly in the source. It applies at the prescribed width. The minimum ranges over finite lattice sets and uses only $`p,x,d,n`$ and two integer radii. [Degree and source from one digit list](the-mahler-infimum-from-one-binary-list-in-a-prime-field.md#a-finite-test-and-its-degree-correction) · [Comparison for consecutive power zonotopes](adaptive-doubling-of-power-zonotopes.md)

For $`1\le R<S`$, let $`K`$ range over centrally symmetric convex bodies about the origin in $`\mathbb R^d`$ containing $`[-R,R]^d`$ and contained in $`[-S,S]^d`$. Put

```math
 A_x(K)=\left\{\sum_{j=0}^{d-1}u_j x^j:
                  u\in K\cap\mathbb Z^d\right\},\qquad
 L_h=\min_K\frac{|A_x(K)+h x^n A_x(K)|}{|A_x(K)|}
                 \quad(0\le h\le d).
```

The minimum is finite: each integer hull in the outer box can be enumerated, and the inner integer box has integral corners. In the one-list test take $`n=t^2`$, $`p>2^{4t^3}`$, $`R=2^{4n}`$ and $`S=2^{5n}`$. Every passing mark has $`d<t/2`$ and $`H<\log2`$. Uniformly for all those marks and all $`0\le h\le d`$,

```math
 \left|\frac{L_h}{F_n(h)}-1\right|\le 2^{-3n+o(n)}.                    \tag{1}
```

In particular $`n^{-1}\log L_1`$ estimates $`H`$ with additive error at most $`d\log2/n+2^{-3n+o(n)}/n`$. The integer samples together estimate $`H`$ with an error exponentially small in $`n/d`$.

## Lattice rounding and the extremizing body

Use the integral power basis of $`\mathbb Z[\alpha]`$. Let $`B`$ represent multiplication by $`\alpha^n`$. Fix a bound $`U`$ such that for each $`v\in\mathbb R^d`$ there is an integer $`v_0`$ with

```math
             \max(\|v-v_0\|_\infty,\|B(v-v_0)\|_\infty)\le U.           \tag{2}
```

Put $`T=K+hBK`$ and $`W=(K\cap\mathbb Z^d)+hB(K\cap\mathbb Z^d)`$. If $`\epsilon=\max(1,h)U/R<1`$, every lattice point $`z`$ of $`(1-\epsilon)T`$ belongs to $`W`$. Write $`z=u+hBv`$ with $`u,v\in(1-\epsilon)K`$, choose $`v_0`$ by (2), and use $`v_0,z-hBv_0\in K\cap\mathbb Z^d`$. Since $`K,T`$ contain the inner cube, rounding to the nearest lattice point and comparing unit cells gives

```math
 (1-\epsilon-1/(2R))^d\mathrm{vol}(T)\le|W|
                    \le(1+1/(2R))^d\mathrm{vol}(T)
```

whenever the lower base is positive. For $`|K\cap\mathbb Z^d|`$ the same estimates hold with $`\epsilon=0`$ and $`T`$ replaced by $`K`$. Thus the discrete ratio is the volume ratio times $`1+O(d(1+\max(1,h)U)/R)`$ when this error parameter is small.

Let $`V`$ be the complex Vandermonde matrix taking a real power-basis vector to its values at all embeddings, with the maximum modulus norm in embedding coordinates. In these coordinates $`B`$ acts on real lines and complex planes by similarities of ratios $`\rho_i^n`$. The continuous sum-of-dilates inequality gives $`\mathrm{vol}(K+hBK)\ge F_n(h)\mathrm{vol}(K)`$ for every $`K`$. For equality take the inverse image under $`V`$ of the product of real intervals and complex disks of one common radius in the real embedding space. A scalar dilation puts it between the required boxes whenever $`S/R\ge\kappa=\|V\|_\infty\|V^{-1}\|_\infty`$. The same body works for every $`h`$. [Conlon–Lim, Theorem 3.1 and its equality case](https://arxiv.org/pdf/2508.18586#page=10)

For any fixed ceiling $`H\le B_0`$, one has $`\log\kappa=O_{B_0}(d\log(2d))`$. Indeed $`\|V\|_\infty\le d M(\alpha)^{d-1}`$, $`|\det V|=\sqrt{|\mathop{\mathrm{disc}}P|}\ge1`$, where $`P`$ is the minimal polynomial, and rowwise Hadamard bounds each cofactor by $`d^{(d-1)/2}M(\alpha)^{d-1}`$. Ordinary coordinate rounding satisfies (2) with $`U=\tfrac12\max(1,\|B\|_\infty)\le\tfrac12\kappa e^{nH}`$. In (1), $`\kappa=2^{o(n)}`$ and $`S/R=2^n`$. This proves the required lattice approximation uniformly.

It remains to check reduction for the entire family of bodies. A difference between two sums at $`h`$ has the form $`f(\alpha)+h\alpha^n g(\alpha)`$ with $`f,g`$ of degree less than $`d`$ and coefficient magnitudes at most $`2S`$. Every nonzero such value has absolute integer norm at most

```math
              (2(1+h)dS)^d M(\alpha)^{n+d-1}.                          \tag{3}
```

If (3) is strictly less than $`p`$, reduction at $`x`$ preserves all these sets and their cardinalities, even at ramified primes. In (1) its base-two logarithm is at most $`(5/2)t^3+t^2+O(t\log(2t))<4t^3`$ for all sufficiently large $`t`$. This completes (1).

## Interpolation at the integer dilates

Interpolate the samples $`L_0,\ldots,L_d`$ to a polynomial $`\widehat F`$ of degree at most $`d`$. Since $`F_n(h)\le(d+1)^d e^{nH}`$, (1) bounds the absolute error of every sample by $`2^{-2n+o(n)}`$. The coefficient $`\ell^1`$-norm of the Lagrange polynomial at node $`h`$ is at most $`(d+1)!/[h!(d-h)!]`$: bound the numerator by $`\prod_{j\ne h}(1+j)`$ and use the exact denominator. Summing over $`h`$ costs at most $`(d+1)2^d`$. Thus the coefficient errors are $`2^{-2n+o(n)}`$ in total. All the elementary symmetric sums of the $`\rho_i^n`$ are determined to this absolute accuracy.

Here is a stable way to extract $`H`$ without separating nearby roots. Define $`f(z)=\prod_i(z-\rho_i^n)`$ and form $`\widehat f`$ from the interpolated coefficients in the same alternating, reversed order. For $`|\theta|\le\pi`$ and $`r\ge0`$,

```math
 \max(1,r)|\sin(\theta/2)|\le|e^{i\theta}-r|\le2\max(1,r).
```

For $`r\le1`$ the lower bound follows by minimizing the distance to the segment $`[0,1]`$, and inversion gives it for $`r\ge1`$. Consequently $`|f(e^{i\theta})|\ge e^{nH}|\sin(\theta/2)|^d`$. On $`|\theta|\ge 2^{-n/d}`$ this dominates the uniform interpolation error by an exponential factor. The absolute integral of $`\log|f(e^{i\theta})|`$ on the omitted arc is $`O(n 2^{-n/d})`$, by integrating the logarithmic lower bound and using $`H<\log2`$. Jensen's formula now gives

```math
 \left|\frac{1}{2\pi n}\int_{2^{-n/d}\le|\theta|\le\pi}
                 \log|\widehat f(e^{i\theta})|\,d\theta-H\right|
                          \ll 2^{-c n/d}                               \tag{4}
```

for an absolute $`c>0`$ and all sufficiently large $`t`$.

## The sharp logarithmic-width budget

For general widths there is a smaller choice of $`U`$ in (2). The embedding lattice of $`\mathbb Z[\alpha]`$, using one complex coordinate per pair, has covolume $`2^{-r_2}\sqrt{|\mathop{\mathrm{disc}}P|}`$, where $`r_2`$ counts complex pairs. Stretch each embedding by $`\max(1,\rho_i^n)`$. The new covolume has gained the factor $`M(\alpha)^n`$. Minkowski's convex body theorem applied to a product of intervals and complex disks gives $`0\ne\gamma\in\mathbb Z[\alpha]`$ satisfying

```math
 \max_i |\sigma_i\gamma|\max(1,\rho_i^n)
             \le 2|\mathop{\mathrm{disc}}P|^{1/(2d)} M(\alpha)^{n/d}.
```

The vectors $`\gamma\alpha^j`$, $`0\le j<d`$, are independent over $`\mathbb R`$ in real embedding coordinates, since multiplication by $`\gamma`$ is invertible. Round the real coordinates in this basis. The result lies in $`\mathbb Z[\alpha]`$ even when the basis spans a proper sublattice there. Each column and its image under $`B`$ have power-basis maximum norm bounded by $`2\|V^{-1}\|_\infty M(\alpha)^{d-1}|\mathop{\mathrm{disc}}P|^{1/(2d)} M(\alpha)^{n/d}`$. Summing the $`d`$ half-column errors proves (2) with

```math
                  U\le e^{c_{B_0}d\log(2d)} e^{nH/d}
                         \qquad(H\le B_0).                             \tag{5}
```

Here rowwise Hadamard also gives $`|\mathop{\mathrm{disc}}P|^{1/(2d)}\le\sqrt d\,M(\alpha)`$.

For $`0<\eta\le1/2`$ and a specified ceiling $`H\le B_0`$, choose integer $`R`$ at least a sufficiently large constant times $`d^2 e^{c_{B_0}d\log(2d)}e^{nB_0/d}/\eta`$, and $`S`$ just large enough using the same uniform bound for $`\kappa`$. Taking both radii at the indicated scales, (3)–(5) give $`L_h/F_n(h)=1+O(\eta)`$ simultaneously for $`0\le h\le d`$ whenever

```math
 \log p > 2n B_0+C_{B_0}d^2\log(2d)+d\log(1/\eta).                   \tag{6}
```

The leading threshold is necessary even for $`h=1`$: every nonempty $`A\subset\mathbb F_p`$ has $`|A+x^n A|/|A|\le\min(|A|,p/|A|)\le\sqrt p`$, whereas $`F_n(1)\ge e^{nH}`$. For the pilot degrees $`d<t/2`$ and $`p>2^{4t^3}`$, one has $`d^2\log(2d)=o(\log p)`$. Thus a fixed relative margin in $`2n B_0<\log p`$ permits relative error $`\eta=p^{-c/d}`$ for some fixed $`c>0`$, even at widths proportional to $`\log p`$.
