# The gaps between almost maximal Fourier coefficients in a prime band

Fix a nontorsion algebraic unit $`\alpha`$ of degree $`d`$, put $`H=\ln M(\alpha)<\ln2`$, and let $`u`$ count its conjugates on the unit circle. For an odd prime $`p`$ put $`m=\lceil\log_2 p\rceil`$, $`B=2^m`$, $`X=B/2`$. For each root $`x`$ of the minimal polynomial modulo $`p`$, define

```math
 f_x(h)=\prod_{j=0}^{m-1}\cos^2(\pi h x^j/p),\qquad
 P_x=\{k\in\mathbb Z/p:f_x(Bk)\ge e^{-\varepsilon_m}\} .
```

Choose $`0<\varepsilon_m\to0`$ before the prime is known. Let $`v_j\in\mathbb Z^d`$ be the vector of $`\alpha^j`$ in the power basis of $`\mathbb Z[\alpha]`$ and set

```math
  G_m=\sum_{j=0}^{m-1}v_jv_j^{\mathsf T},\qquad
  M_m=\frac{\sqrt{\det G_m}}{\varepsilon_m^{d/2}},\qquad
  c_d=\frac{\mathop{\mathrm{vol}}(B_d)}{\pi^d},
```

where $`B_d`$ is the Euclidean unit ball. On a relative density-one set of reducing primes, **every** cyclic interval $`J`$ with $`N=|J|`$ in the range below satisfies, at every reducing root,

```math
            |P_x\cap J|=(c_d+o(1))\frac{N}{M_m},
            \qquad w_m m M_m\le N\le p .                                  \tag{1}
```

Here $`w_m\to\infty`$ is any fixed positive sequence chosen in advance. The error is uniform in the root, interval and width throughout this range. This gives (1) for any family of widths whose minimum expected count divided by $`\ln p`$ tends to infinity, by taking a sufficiently slowly growing $`w_m`$. A dyad with empty range requires no exceptional primes. The prime threshold and the density exception can depend on the algebraic source and the two chosen sequences.

In particular, when $`\varepsilon_m=e^{-\sqrt m}`$, **every gap** $`g`$ between consecutive peaks in the cyclically ordered $`P_x`$ satisfies on a relative density-one set

```math
         M_m m^{-d-o(1)}\le g\le M_m m^{1+o(1)},
         \qquad M_m\asymp_\alpha e^{mH+d\sqrt m/2}m^{u/2}.                 \tag{2}
```

The lower bound controls neighboring pairs, including the pair across the end of the period. For example (1) applies at $`N=\lfloor p^\sigma\rfloor`$ for every fixed $`H/\ln2<\sigma\le1`$ with this choice of $`\varepsilon_m`$. It also applies for exponentially smaller tolerances $`\varepsilon_m=e^{-cm}`$ whenever $`H+cd/2<\sigma\ln2`$.

## The native peak and its volume

Let $`a_x=(1,x,\ldots,x^{d-1})`$ with arbitrary integer representatives. The native torus $`\mathbb R^d/\mathbb Z^d`$ has phases $`v_j^{\mathsf T}\theta\pmod1`$; at $`\theta=Bka_x/p`$ these are the phases defining $`f_x(Bk)`$. If their product of squared cosines is at least $`e^{-\varepsilon_m}`$, let $`y_j\in[-1/2,1/2)`$ be the centered phases. The inequality $`-\ln\cos^2(\pi y)\ge\pi^2 y^2`$ follows by integration from $`\tan t\ge t`$ on $`[0,\pi/2)`$. Consequently $`\sum y_j^2\le\varepsilon_m/\pi^2`$. For the minimal polynomial $`P(T)=\sum_{i=0}^d b_iT^i`$ each $`\sum_i b_i y_{j+i}`$ is an integer, and its absolute value is at most $`\|P\|_1\sqrt{\varepsilon_m}/\pi<1`$ eventually. Each such integer is zero. Since the first $`d`$ power columns are the standard basis, the centered lift $`\theta'=(y_0,\ldots,y_{d-1})`$ is unique and all $`y_j=v_j^{\mathsf T}\theta'`$ hold as real equalities.

Conversely if $`\|G_m^{1/2}\theta'\|\le\sqrt{\varepsilon_m}/\pi`$, all its phases have absolute value at most $`\sqrt{\varepsilon_m}/\pi`$. On this ball Taylor's estimate for $`-\ln\cos^2(\pi y)`$ has total error $`O(\sum_j y_j^4)=O((\sum_j y_j^2)^2)`$. Thus in the coordinates $`s=\varepsilon_m^{-1/2}G_m^{1/2}\theta'`$ the peak contains the ball of radius $`(1-C\varepsilon_m)/\pi`$ and is contained in the ball of radius $`1/\pi`$ for an absolute $`C`$. Each such lift is unique since $`G_m\ge I`$ for $`m\ge d`$.

For the scale in (2), write $`A`$ for the fixed Vandermonde change from the power basis to all complex embeddings. The rows in $`A(v_0,\ldots,v_{m-1})`$ are $`(1,\gamma,\ldots,\gamma^{m-1})`$ over the distinct conjugates $`\gamma`$. Divide each expanding row by $`\gamma^{m-1}`$ and each unit-modulus row by $`\sqrt m`$. In the Gram matrix of the normalized rows the expanding block has a positive definite limit: reading positions in reverse gives the Gram of the infinite sequences of powers of the distinct $`\gamma^{-1}`$, whose first finitely many columns form an invertible Vandermonde matrix. The contracting block has the corresponding positive definite limit from the forward sequences. The circle block tends to the identity by geometric summation. Cross terms of a circle row with either of the other blocks are $`O_\alpha(m^{-1/2})`$; a contracting and a normalized expanding row have inner product tending to zero by splitting the sum in half. Taking determinants and undoing the fixed change of basis gives $`\sqrt{\det G_m}\asymp_\alpha e^{mH}m^{u/2}`$.

## The lattice recording the frequency and all its phases

For any real width $`n>0`$ use in $`D=d+1`$ dimensions the lattice

```math
 \Lambda_n=\left\{\left(\varepsilon_m^{-1/2}G_m^{1/2}
           (z+Bk a_x/p),\ k/n\right):z\in\mathbb Z^d,\ k\in\mathbb Z\right\} .
```

Its determinant is $`M_m/n`$. Its reciprocal lattice for the integral dot product consists precisely of

```math
 \left(\sqrt{\varepsilon_m}G_m^{-1/2}v,\ nj/p\right),\qquad
  v\in\mathbb Z^d,\ j\in\mathbb Z,\quad j+B\,v(x)\equiv0\pmod p,            \tag{3}
```

where $`v(T)=\sum_{i=0}^{d-1}v_i T^i`$. Testing all integer $`z`$ gives the first coordinates, and testing $`k=1`$ gives the displayed congruence. Its determinant is $`Q=n/M_m`$.

Take $`n`$ fixed in the dyad and let $`t>0`$. If (3) has length at most $`t`$, its integral data satisfy

```math
    \|G_m^{-1/2}v\|\le t/\sqrt{\varepsilon_m},
    \qquad |j|\le 2Xt/n.                                                    \tag{4}
```

Assume $`t/\sqrt{\varepsilon_m}\ge1`$, $`Xt/n\ge1/4`$ and $`2Xt/n<B`$. Enlarging the first ellipsoid by a unit cube increases its volume by at most a fixed dimension factor, since all semiaxes are at least one. Thus the total candidate count is

```math
            O_\alpha(t^d M_m\,Xt/n)=O_\alpha(Xt^D/Q).
```

For a nonzero candidate, $`Bv(\alpha)+j`$ is a nonzero algebraic integer. Otherwise $`j/B`$ is a rational algebraic integer and $`|j|<B`$ forces $`j=0`$, after which independence of the power basis forces $`v=0`$. If $`\ln(1/\varepsilon_m)+|\ln t|=O_\alpha(m)`$, its log absolute norm is $`O_\alpha(m)`$. Indeed $`\|v\|\le t\varepsilon_m^{-1/2}\|G_m^{1/2}\|`$, and the power recurrence gives $`\|G_m^{1/2}\|\le e^{O_\alpha(m)}`$. Consequently each candidate can satisfy (3) at any scalar root only at $`O_\alpha(1)`$ primes in this dyad. Removing the charged primes gives $`\lambda_1(\Lambda_n^*)>t`$ simultaneously at all roots, at total cost $`O_\alpha(Xt^D/Q)`$ primes.

For clarity, if $`L`$ is any full lattice in $`\mathbb R^D`$, then $`\lambda_i(L)\lambda_{D+1-i}(L^*)\ge1`$. Indeed among independent vectors attaining these two minima at least one integral dot product is nonzero by the dimensions. Minkowski's second theorem for the Euclidean ball bounds the product of all minima of $`L`$ by $`C_D\det L`$ and similarly for $`L^*`$. Multiplying the bounds shows that every one of the paired products is at most $`C_D^2`$. A parallelepiped of independent vectors of length at most $`\lambda_D(L)`$ gives covering radius at most $`D\lambda_D(L)`$. In particular $`\rho(L)\le D C_D^2/\lambda_1(L^*)`$.

## Counting the peaks in every interval

Take $`n=w_m m M_m`$ in a dyad with $`n\le2X`$. Then $`Q=w_m m`$ and $`\ln(1/\varepsilon_m)=O(m)`$ since $`M_m\le2X`$ and $`G_m\ge I`$. Choose $`t=\min(w_m^{1/(2D)},m)`$. It tends to infinity, $`t^D\le\sqrt{w_m}`$, and $`t<n`$ eventually. In particular $`t/\sqrt{\varepsilon_m}\ge1`$, $`Xt/n\ge t/2`$ and $`2Xt/n<B`$. The exceptional count is $`O_\alpha(X/(m\sqrt{w_m}))=o(X/\ln X)`$. For the retained primes all lattices $`\Lambda_N`$ with $`N\ge n`$ have dual first minimum greater than $`t`$ because increasing the width increases just the absolute value of the last coordinate in (3). Every such lattice therefore has covering radius $`O_d(1/t)`$.

A cyclic interval of $`N\le p`$ consecutive indices can be lifted to an ordinary half-open interval of $`N`$ consecutive integers. Its normalized last coordinate has length one, with arbitrary starting point. Sandwich the desired count by the lattice counts in products of this interval with the two balls from the peak bounds. Tiling by Voronoi cells and enlarging or eroding the two cylinders by the covering radius bounds each lattice count by the volume of the respective enlarged or eroded set divided by $`\det\Lambda_N=M_m/N`$. The unit-length interval and fixed-radius balls have relative volume error $`O_d(1/t+\varepsilon_m)`$, uniformly in translation. Uniqueness of the centered lift identifies each counted peak with one lattice point. This proves (1).

## Minimum and maximum gaps

Let $`\varepsilon_m=e^{-\sqrt m}`$ and take any slowly growing $`L_m\to\infty`$ with $`\ln L_m=o(\ln m)`$, for instance $`L_m=\ln(2m)`$. By the Gram determinant estimate $`M_m=e^{Hm+o(m)}`$ with $`0<H<\ln2`$. Apply (1) with $`w_m=L_m`$ and $`N=\lceil M_m m L_m\rceil<p`$ eventually. Every interval of this length contains a peak. Hence every gap is at most $`N`$.

For the minimum gap take

```math
       n=\frac{M_m}{m^d L_m^{d+1}},\qquad Q=\frac{1}{m^d L_m^{d+1}},
       \qquad t=(Q/(m L_m))^{1/D}.
```

Here $`n=e^{Hm+o(m)}`$ and $`t=m^{-1}L_m^{-(d+2)/(d+1)}`$. Therefore $`t/\sqrt{\varepsilon_m}\to\infty`$, $`Xt/n=e^{(\ln2-H)m+o(m)}\to\infty`$, and $`2Xt/n<B`$ since $`t<n`$. The sieve in (4) now costs $`O_\alpha(X/(m L_m))`$ primes, although its test radius tends to zero. At every retained prime Minkowski's second theorem for the dual and the lower bound on its first minimum give

```math
       \lambda_D(\Lambda_n^*)\ll_d Q/t^{D-1}=L_m^{-1/(d+1)}.
```

Consequently $`\lambda_1(\Lambda_n)\ge1/\lambda_D(\Lambda_n^*)\to\infty`$. Two distinct peaks at cyclic distance at most $`n`$ would have lifts with scaled first coordinates each of length at most $`1/\pi`$. Choose integer indices at distance at most $`n`$, translating a lift by a full period as needed. Their difference would be a nonzero point in $`\Lambda_n`$ of length at most $`\sqrt{1+4/\pi^2}`$, a contradiction. These estimates give (2). The discarded dyadic counts in both arguments are $`o(X/\ln X)`$, and primes splitting completely in the normal closure of the fixed field have positive density. This yields the asserted relative density among all reducing primes.

## A single empty interval and the uniform gap

With $`\varepsilon_m=e^{-\sqrt m}`$, Lehmer's conjecture is equivalent to the existence of a fixed $`\delta>0`$ such that on a density-one set of primes, **every** $`x`$ of order greater than $`2m^2`$ has an interval of $`\lfloor p^\delta\rfloor`$ consecutive $`k`$ containing no peak. The interval may depend on $`x`$.

Under a Mahler gap the full-cycle mean $`c_x=p^{-1}\sum_k f_x(Bk)`$ is at most $`p^{-\delta_0}`$ for an absolute $`\delta_0>0`$ and all such marks on density-one primes. Hence $`|P_x|\le p e^{\varepsilon_m}c_x\ll p^{1-\delta_0}`$ and a gap between consecutive peaks contains an empty interval of length $`\lfloor p^\delta\rfloor`$ for each fixed $`0<\delta<\delta_0`$ at sufficiently large primes. [Uniform mean bound under the gap](how-much-of-the-binary-fourier-mass-one-frequency-band-sees.md#from-the-incomplete-average-to-the-gap)

Conversely if a fixed nontorsion unit has $`H<\min(1,\delta)\ln2`$, (2) bounds its maximum gap by $`p^{H/\ln2+o(1)}`$ at all scalar reductions outside a set of density zero. Its reducing roots have order greater than $`2m^2`$ off another set of density zero: dyadic primes with a lower-order root must divide one of the nonzero norms of $`\alpha^j-1`$ through $`j\le2m^2`$, whose summed logarithms are $`O_\alpha(m^4)`$. The completely split primes have positive density, so some required marks violate the empty-interval condition. In particular the proposed condition would force $`M(\alpha)\ge2^{\min(1,\delta)}`$ for every nontorsion unit. Nonunit irreducible factors with nonzero roots have measure at least two. Establishing any fixed $`\delta>0`$ uniformly over the eligible marks remains open.
