# The two exceptional singular values of the next power phases

At a prime multiplier with a short binary collision, the Gaussian frequency law determines a quadratic form on future readings. Shifting every reading forward by one changes only two of its generalized eigenvalues. If the larger is $\sigma^2$, then $\ln\sigma$ bounds the logarithmic Mahler measure from above, with a uniform finite error. This gives an ordinary binary growth bound from observing a relative change of size bounded away from one.

For a large prime $p$, put $n=\lceil\log_2p\rceil$, $\ell=\lfloor\ln\ln n\rfloor$, $s=(\ln n)^2$ and $w=\ell^2+1$. Test $x\in\mathbb F_p^\times$ of order at least $n$ for which the subset sums of $1,x,\ldots,x^{\ell-1}$ include a collision between distinct words. Weight each frequency $\xi\in\mathbb F_p$ proportionally to

```math
 \prod_{j=0}^{w-1}w_s(\xi x^j/p),\qquad
 w_s(t)=\sum_{k\in\mathbb Z}\exp[-\pi s^2(t+k)^2].
```

Call the normalized expectation $\mathbb E_x$. Use the real characteristic values

```math
 c(h)=\mathbb E_x\exp(2\pi i\,\xi x^wh(x)/p)
```

for $h=T^j$ and $h=T^j+T^k$ with $0\le j<k\le\ell$, including the singleton at $j=\ell$. All the values are positive, as is also seen by Fourier expansion. No polynomial defining the multiplier is required for the following measurements.

* Recover $Q(h)$ as the closest rational of denominator at most $N=\lceil\exp(10\ell^2\ln(2\ell))\rceil$ to $-(s^2/\pi)\ln c(h)$.
* Form a symmetric matrix indexed by $0,\ldots,\ell$. Its diagonal entries are $Q(T^j)$ and its off-diagonal entries are $[Q(T^j+T^k)-Q(T^j)-Q(T^k)]/2$. Write $d$ for its rank.
* Compare the two principal blocks on $0,\ldots,d-1$ and $1,\ldots,d$ in that order. Call the square root of the largest generalized eigenvalue $\sigma$.

At every sufficiently large tested prime these steps give exact rational entries and positive definite blocks. The short collision has a unique marked irreducible factor $P$ of degree $d<\ell$ with nontorsion unit roots. Put $H=\ln M(P)$. The generalized eigenvalues, with multiplicity, are

```math
            \sigma^2,\quad \underbrace{1,\ldots,1}_{d-2},\quad
            \sigma^{-2}.
```

In particular for any two readings specified by the same real coefficients on these consecutive blocks, the squared length in the second block is between $\sigma^{-2}$ and $\sigma^2$ times its value in the first. Uniformly over the tested primes,

```math
      0\le \ln\sigma-H
         \le \frac{(d-1)H+(d/2)\ln(w+1)}{w+1-d}.                         \tag{1}
```

The right side is $O(\ln(2\ell)/\ell)$. The extraction of $P$ and the scalar Gaussian law are proved in the [next-phase theorem](the-gaussian-law-of-the-next-prime-field-phase-and-the-first-drop.md#identifying-the-relation-lattice).

## Recovering the quadratic form from the prime frequencies

For this proof take a root $\alpha$ of $P$, $A$ the matrix of multiplication by $\alpha$ on the power basis of $\mathbb Z[\alpha]$, and $e$ the coordinate vector of one. The matrix $A$ is integral and unimodular. Define the positive definite integer matrix

```math
      G_w=\sum_{i=1}^w A^{-i}ee^{\mathsf T}A^{-i\mathsf T}.
```

For a shift polynomial $h$ in the measurement, we claim

```math
           Q(h)=(h(A)e)^{\mathsf T}G_w^{-1}h(A)e.                         \tag{2}
```

Fourier expansion and character orthogonality make $c(h)$ the ratio of the Gaussian sums with weights $`\exp(-\pi\|v\|^2/s^2)`$ for $v\in\mathbb Z^w$ satisfying $V(x)+x^wh(x)=0$ and $V(x)=0$ respectively. Here $V=\sum_{j<w}v_jT^j$. On $`\|v\|\le sn`$ the numerator condition is equivalent to $P\mid V+T^wh$. Otherwise the nonzero norm at $\alpha$ would be divisible by $p$, yet have logarithm at most $`d\ln(\sqrt w\,sn+2)+(w+\ell)H=o(\ln p)`$. Indeed $M(P)\le\sqrt\ell$ by applying Jensen and Parseval to the signed collision. The analogous comparison holds in the denominator. Outside the ball the raw sums have mass $O(e^{-c n^2})$ for an absolute $c>0$ by the Gaussian tail in the scalar proof.

In native coordinates, the numerator is the integral solution set of $Uv=-h(A)e$, where the columns of $U$ are $A^{j-w}e$, $0\le j<w$. An integral solution exists by monic division as $w\ge d$. Its affine span has squared distance from zero exactly $(h(A)e)^{\mathsf T}(UU^{\mathsf T})^{-1}h(A)e$, by orthogonal projection. Here $UU^{\mathsf T}=G_w$. The integer kernel is the coefficient lattice of multiples of $P$ of length $w$. Its shifted-polynomial basis has convolution operator norm at most $`\|P\|_1\le2^\ell\sqrt\ell`$. In Poisson summation on the kernel span each dual term from translating the lattice is multiplied by a phase of modulus one. The nonzero terms together cost a relative $O(e^{-(\ln n)^2})$ compared to the dual zero term, uniformly in the translate, by the scalar dual bound. Thus the native ratio is $(1+O(e^{-(\ln n)^2}))\exp(-\pi Q(h)/s^2)$ with (2).

To pass to the finite ratio with relative error, one particular integral solution has size at most $\exp(O(\ell^3))$. Indeed one may take minus the coefficients of the remainder of $T^wh$ modulo $P$. The companion matrix has operator norm at most $`1+\|P\|_1`$, and the two exponents are at most $w+\ell$. Consequently $Q(h)\le\exp(O(\ell^3))=o(n)$ by minimality of the real displacement. Both native Gaussian sums are at least $\exp(-o(n))$ by the same integral solution bound (applied also to its squared length), so the discarded tails are negligible relatively.

For the denominator in (2), let $D_j$ denote the covolume of length-$`j`$ integer multiples of $P$. The first $d$ nonnegative power columns form the identity. Cauchy–Binet and the complementary minors of the remainder matrix and the shift basis therefore give

```math
     \det G_j=D_j^2\le j^d\exp(2(j-1)H),\qquad j\ge d .
```

Multiplication by $A^{-j}$ preserves the absolute values of all maximal minors and gives the columns for $G_j$. The upper bound follows by evaluating the remainders at the $d$ conjugates and applying Hadamard, using the nonzero integral discriminant. Hence in (2) the denominator divides $D_w^2\le N$. The absolute error of the proposed real approximation is $O(s^2e^{-(\ln n)^2})<1/(2N^2)$ eventually. Distinct rationals of denominators at most $N$ are at least $N^{-2}$ apart. This proves (2) for all the readings. Polarization gives the Gram matrix of $G_w^{-1/2}A^je$ for $0\le j\le\ell$. Its first $d$ columns as a system of vectors are a basis, proving the rank assertion and definiteness. [Covolume bound](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md#why-the-last-determinant-ratio-suffices) · [Translated Gaussian bound](the-gaussian-law-of-the-next-prime-field-phase-and-the-first-drop.md#an-interval-comparison-at-a-single-prime)

## The two exceptional directions

In the coordinates of (2) one shift is $B=G_w^{-1/2}AG_w^{1/2}$. The generalized eigenvalues are those of $B^{\mathsf T}B$ because the readings in the first block form a basis. The endpoint terms of the shifted sum for $G_w$ give

```math
      BB^{\mathsf T}=I+uu^{\mathsf T}-vv^{\mathsf T},\qquad
      u=G_w^{-1/2}e,\qquad v=G_w^{-1/2}A^{-w}e .
```

There is at most one eigenvalue above one and at most one below one, by restricting to the orthogonal complements of $u$ and $v$ in turn. Their product is one since $|\det B|=1$. The operator $B$ has the roots of $P$ as eigenvalues. Let $k$ be the number of roots of modulus greater than one. As $P$ is a nontorsion unit polynomial, $1\le k<d$. The spectral radius of $\bigwedge^k B$ equals $M(P)>1$. The operator norm on this exterior power is the product of the largest $k$ singular values of $B$, which equals $\sigma$. This proves $M(P)\le\sigma$ and shows there really are two exceptional directions.

Write $\delta_j=D_j/D_{j-1}$ for $j>d$. By the determinant lemma applied to adding the next sample and removing the oldest sample,

```math
  1+\|u\|^2=\delta_{w+1}^2,\qquad 1-\|v\|^2=\delta_w^{-2},\qquad
  (\sigma-\sigma^{-1})^2=\delta_{w+1}^2+\delta_w^{-2}-2 .                \tag{3}
```

Indeed $G_w+ee^{\mathsf T}=AG_{w+1}A^{\mathsf T}$ and $G_w-A^{-w}ee^{\mathsf T}A^{-w\mathsf T}=G_{w-1}$. The last identity in (3) follows by taking the trace of $BB^{\mathsf T}$. In particular $`\sigma^2\le1+\|u\|^2`$ by the rank-two formula. The scalar prediction bound on $\delta_{w+1}$ now proves (1). [Scalar finite-width estimate](the-gaussian-law-of-the-next-prime-field-phase-and-the-first-drop.md#finite-width-and-the-exact-benchmark-comparison)

## A lower bound on the original subset sums

Let $Y_n(x)$ count ordinary binary subset sums through width $n$. All the parameters of the next bound are measured in the prime field. Put

```math
 \begin{aligned}
   h&=\max\!\left(0,\frac{(w+1-d)\ln\sigma-(d/2)\ln(w+1)}{w}\right),
   \\ t&=\min\!\left(n,\,1+\left\lfloor
                \frac{\ln p-d\ln n-1}{\ln\sigma}\right\rfloor\right).
 \end{aligned}
```

For every sufficiently large tested prime, $\ln Y_n(x)\ge t I(h)$, where

```math
 I(h)=\tfrac12\big[(1+v)\ln(1+v)+(1-v)\ln(1-v)\big],
             \qquad v=\sqrt{1-e^{-2h}}.
```

Indeed (1) gives $h\le H\le\ln\sigma$. Any difference of binary words of width $t$ has integral norm at $\alpha$ of absolute value at most $n^d e^{(t-1)H}<p$. Thus at this width native equalities and prime-field equalities coincide. The native binary fiber bound gives at least $\exp(tI(H))$ outputs, $I$ is increasing, and all these outputs occur through width $n$. [Native binary fiber bound](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

In particular, for fixed $1<L<C<\infty$, all sufficiently large tested marks with $L\le\sigma\le C$ satisfy

```math
  \frac{\ln Y_n(x)}n\ \ge
   \ \left(\min\!\left\{1,\frac{\ln2}{\ln C}\right\}-o(1)\right)
                       \big(I(\ln L)-o(1)\big).
```

The upper cutoff can be dropped outside $X^{o(1)}$ primes per dyadic interval $(X,2X]$ if only a positive rate depending on $L$ is needed. Indeed whenever $g=(\ln Y_n(x))/n$ is sufficiently small, the all-prime inverse bound produces a marked nontorsion unit polynomial $P'$ of degree at most $n$ with $\ln M(P')\ll g$. All such polynomials of measure at most two and degree at most $\lceil\log_2(2X)\rceil$ occupy a list of size $X^{o(1)}$. The short signed relations $F$ through width $\ell$ also occupy a list of that size. For every pair $P',F$ with nonzero resultant, delete its prime divisors in the interval. The log absolute resultant is polynomial in $\ln X$ by the root bounds, so at most $X^{o(1)}$ primes are deleted in total. At a remaining tested prime $P'$ and the observed relation $F$ share the residue root $x$, forcing $P'\mid F$. The uniqueness of its marked factor gives $P'=P$. Thus $\ln\sigma\le O(g)+o(1)$ whenever $g$ is small. For fixed $L>1$ this gives $g\ge c_L>0$ uniformly for $\sigma\ge L$ on the remaining primes. [All-prime inverse height bound](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md) · [Small source list and prime sieve](../2026-12-17/a-same-multiplier-theta-coefficient-from-sparse-binary-sums.md#an-observable-condition-on-the-ordinary-word)

The sharp benchmark still reduces to the lower end of the spectrum test. Use $w=\ell$ instead of $\ell^2+1$, so the past is exactly the collision window. All the reconstruction and rank-two identities persist, with $D_d=1$ if needed. For each sufficiently large tested mark the number $\sigma$ satisfies a polynomial of degree at most four over $\mathbb Q$ by (3), while the Salem benchmark $\tau$ has degree ten. Therefore $\sigma\ne\tau$. If all nontorsion units have measure at least $\tau$ then every tested mark has $\sigma>\tau$ by the exterior-power lower bound. Conversely any fixed nontorsion unit of measure below $\tau$ supplies tested marks on a positive-density set of primes, and the upper error fraction in (1) tends to zero there since $d$ is fixed. Consequently excluding a drop is equivalent to proving $\sigma>\tau$ for every sufficiently large tested mark on a density-one set of primes. The rank-two formula holds in all degrees. A uniform positive separation of $\sigma$ from one over these marks remains open. [Binary collision and positive-density reductions of a fixed unit](the-gaussian-law-of-the-next-prime-field-phase-and-the-first-drop.md#an-interval-comparison-at-a-single-prime)
