# When the order of a trace forces square-root growth of the original binary sums

Let $`n=\lfloor\log_2p\rfloor`$, and let $`K_2(x)`$ be the reciprocal of the probability that two independent fair binary words of length $`n`$ agree when evaluated at $`x\in\mathbb F_p`$. Their number of distinct values is at least $`K_2(x)`$. Put

```math
   D(p)=\frac{\sqrt p}{\sqrt{\ln p}\,\ln\ln p},\qquad
   J(p)=\exp\!\left(\frac{\ln p}{\ln\ln p}\right),\qquad
   \mathcal R=\{T+T^{-1},\,1+T,\,1-T\}.
```

Fix a function $`\eta(p)\ge0`$ tending to zero. There is a set of primes of relative density one with the following two properties. Take any $`x`$ of order greater than $`n^2`$ at a sufficiently large prime in this set.

1. If for some $`1\le j\le J(p)`$ and $`R\in\mathcal R`$ the residue $`R(x^j)`$ is zero or has order at most $`p^{1/2+\eta(p)}`$, then $`K_2(x)>D(p)`$. The lower bound counts the original consecutive powers of $`x`$. For example, it covers $`x+x^{-1}`$ of order four. The equation $`x+x^{-1}=i`$ with $`i^2=-1`$ has the nontorsion algebraic solution $`i(1+\sqrt5)/2`$, and its reductions have order greater than $`n^2`$ at almost all completely split primes of $`\mathbb Q(i,\sqrt5)`$. Indeed for this fixed unit the product of its nonzero norms of $`\alpha^a-1`$ through $`a\le n^2`$ has logarithm $`O(n^4)`$.
2. There are absolute constants $`A>0`$ and an integer $`q\ge2`$ such that if $`K_2(x)\le D(p)`$, then for **each** $`1\le j\le J(p)`$ one of the two indices $`k=j,qj`$ satisfies, simultaneously for all three maps,

   ```math
       K_2(R(x^k))\ge p\exp\!\left(-A\frac{\ln p}{\ln\ln p}\right).
   ```

   For some absolute $`c>0`$, if $`K_2(x)\le p^c`$ then one can always take $`k=1`$ at $`j=1`$. More generally a single interval of bounded ratio of endpoints contains all possible exceptions to taking $`k=j`$, as described below.

## The algebraic source at the square-root threshold

Write $`L=\ln X`$ on a dyad $`X<p\le2X`$. For pairs with $`K_2(x)\le D(p)`$ the averaged resultant estimate gives a monic irreducible unit polynomial $`P`$ of degree $`d<n`$ with $`P(x)=0\bmod p`$ and native collision probability at least $`1/(2K_2(x))`$. There are at most two possible widths. The total number of exceptions, using the threshold $`1/D(2X)`$ and the inverse estimate at each width, is

```math
       O\!\left(D(2X)^2\, n\ln(2n)/L\right)
           =O\!\left(\frac{X}{L\ln L}\right)=o(X/L).
```

Discard their primes. Cyclotomic factors are impossible since $`\varphi(\mathop{\mathrm{ord}}_p x)\le d`$ at such a factor and $`\varphi(t)\gg t/\ln\ln(3t)`$. Let $`\alpha`$ be a root of $`P`$ and put $`H=\ln M(\alpha)`$, with $`M`$ the multiplicative Mahler measure. The finite binary atom bound gives $`n I(H)\le \ln(2K_2(x))`$, where

```math
       I(H)=\sum_{s\ge1}\frac{(1-e^{-2H})^s}{2s(2s-1)}.
```

In particular $`I(H)\le(\ln2)/2+o(1)`$. Put $`m_*=(3\sqrt3/2)^{1/2}`$. Then $`I(\ln m_*)>(\ln2)/2`$. Indeed $`1-m_*^{-2}>123/200`$ and at $`s=123/200`$ the sum $`s/2+s^2/12+s^3/30=27741789/80000000>(\ln2)/2`$. Thus every source here has $`M(\alpha)<m_*`$. The bounded-measure polynomial count supplies a list of at most $`\exp(BL/\ln L)`$ such polynomials of degree below the larger dyadic width, for some absolute $`B`$. [Averaged resultant, equations (1) and (2)](../../solved-conjectures/research/lehmer-mahler-measure/an-averaged-resultant-bound-for-full-length-prime-field-collisions.md) · [Finite binary atom bound](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber) · [Bounded-measure count](counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md)

## Why the three algebraic images have infinite order

Take $`z=\alpha^j`$ with $`j\ge1`$. None of $`z+z^{-1},1+z,1-z`$ can vanish since $`\alpha`$ is nontorsion. If $`z+z^{-1}=\pm1`$ then $`z`$ is torsion. If $`1\pm z=\pm1`$, then $`z`$ is zero or a rational integer of absolute value two, impossible for a unit.

Suppose now one of the images is a nonreal root of unity $`\zeta`$ and put $`E=\mathbb Q(\zeta)\subset K=\mathbb Q(\alpha)`$. Write $`P_E`$ for the relative monic minimal polynomial of $`\alpha`$ and $`c_E`$ for its constant term. The coefficient bounds (3) and (4) in the linked proof give $`M(\alpha)\ge m_*`$ unless $`c_E`$ is torsion and $`P_E(T)=c_ET^{\deg P_E}\overline{P_E}(1/T)`$. Here $`[E:\mathbb Q]\ge2`$ and $`((1+\sqrt{17})/4)^2>m_*`$. In this remaining case $`\alpha^{-1}`$ is a rational conjugate of $`\alpha`$, giving a rational involution $`\tau`$ of $`K`$ with $`\tau(z)=z^{-1}`$. For $`\zeta=1\pm z`$, the identity $`\tau(\zeta)=\pm z^{-1}\zeta`$ makes $`z`$ a root of unity. For $`\zeta=z+z^{-1}`$, the involution fixes $`E`$. Both $`P_E`$ and $`\overline{P_E}`$ vanish at $`\alpha^{-1}`$, by the involution and the displayed polynomial symmetry. They are therefore equal. This would give a degree-$`[K:E]`$ polynomial over $`E^+`$ for $`\alpha`$, whereas $`E^+(\alpha)=K`$ has degree $`2[K:E]`$ over $`E^+`$. These contradictions rule out torsion in all three images. [Relative coefficient bounds and the reciprocal case](the-plastic-lower-bound-at-every-signed-two-site-multiplicative-relation.md#a-coefficient-bound-over-a-cyclotomic-subfield)

For $`t=R(\alpha^j)`$ in any of the three cases, $`t`$ is an algebraic integer and the conjugates in $`K`$ satisfy

```math
       \sum_{\sigma:K\hookrightarrow\mathbb C}\ln^+|\sigma(t)|
                 \le d\ln 2+2jH .
```

Indeed each summand is at most $`\ln2+j|\ln|\sigma(\alpha)||`$, and the unit property makes the sum of these absolute log radii $`2H`$. The nonzero integer $`N_{K/\mathbb Q}(t^a-1)`$ has log absolute value at most $`d\ln2+a(d\ln2+2jH)`$. The log absolute norm of $`t`$ itself is at most $`d\ln2+2jH`$. A prime with a marked root at which the order divides $`a`$, or the image vanishes, divides the corresponding norm because evaluation at $`x`$ defines a homomorphism on $`\mathbb Z[\alpha,\alpha^{-1}]`$.

Take $`J_0=\lceil qJ(2X)\rceil`$, with $`q`$ any fixed integer, and $`Y=\sqrt X\exp(-L/\sqrt{\ln L})`$. Sum these logarithms over the three tests, all $`j\le J_0`$, all $`a\le Y`$ and all labels, then divide by $`L`$. The resulting bound is $`\exp(BL/\ln L)(1+L)^{O(1)}J_0^2(1+Y)^2=o(X/L)`$. This removes all zero images and all orders through $`Y`$. Put $`Z=(2X)^{1/2+\sup_{X<p\le2X}\eta(p)}`$. A larger order through $`Z`$ would give a divisor of $`p-1`$ in $`(Y,Z]`$. Here $`Y<\sqrt{2X}`$, $`2Y\le Z\le Y^2`$ eventually, and $`\ln(Z/Y)/\ln Y\to0`$. Ford's Theorems 1(v) and 6 for shifted primes show that these primes also number $`o(X/L)`$. This proves the first assertion. [Ford, *The distribution of integers with a divisor in a given interval*](https://annals.math.princeton.edu/2008/168-2/p01) · [Dyadic divisor estimate with these parameters](a-square-root-bound-for-ordinary-binary-subset-sums-below-square-root-order.md)

## Which indices give nearly full binary growth after transformation

There exists an absolute $`0<\kappa<\ln4`$ such that for each nontorsion algebraic unit $`z`$ of absolute logarithmic Weil height $`h(z)\le\kappa`$ and each $`R\in\mathcal R`$, some conjugate of $`R(z)`$ has modulus strictly between zero and $`1/2`$. For $`T+T^{-1},1+T,1-T`$ use small open neighborhoods of $`i,-1,1`$, respectively. On each neighborhood the corresponding modulus is less than $`1/2`$, and its zeros there are roots of unity. Failure at arbitrarily small heights for any of the three maps would contradict equidistribution of Galois orbits of nontorsion points tending to height zero. Each neighborhood has positive Haar measure on the unit circle. A signed polynomial with constant term one cannot vanish at $`0<|w|<1/2`$ since the sum of the absolute values of all its positive-degree terms is less than one. Hence all native binary words at $`R(z)`$ are distinct at every width. [Bilu, *Limit distribution of small points on algebraic tori*, Theorem 1.1](https://people.math.harvard.edu/~demarco/Math295/Bilu_equidistribution.pdf)

At the other end, if $`h(z)\ge\ln4`$, some conjugate has modulus at least four, since $`h(z)`$ is the mean of the positive log radii. All three images at that conjugate have modulus greater than two, which also separates binary words by their leading differing digit. Write $`h=H/d>0`$. Since $`h(\alpha^j)=jh`$, native collisions for any of the three images are possible only at indices in the single interval $`\kappa/h<j<(\ln4)/h`$. Take $`q=\lceil(\ln4)/\kappa\rceil`$. For each $`j`$, at least one of $`j,qj`$ is outside the interval, simultaneously for the three maps. Moreover $`I(H)\le c\ln2+o(1)`$ at $`K_2(x)\le p^c`$; choosing $`c>0`$ small makes $`H\le\kappa`$ and hence $`h\le\kappa`$. Thus $`j=1`$ already works there.

For each label and each $`k\le J_0`$ outside its interval, let $`t=R(\alpha^k)`$. Each difference $`W`$ of two distinct binary words at either dyadic width has nonzero value at $`t`$. Its log absolute norm is bounded by

```math
          d\ln n+(n-1)(d\ln2+2kH).
```

Each norm has at most this bound divided by $`L`$ dyadic prime divisors, each with at most $`d`$ marked roots. Average over the original fair word pairs, omitting identical words. Sum over the labels, all tested indices, maps and widths. This bounds the sum of the nonnegative excess collision probabilities $`K_2(R(x^k))^{-1}-2^{-n}`$ over the corresponding reductions by $`(1+L)^{O(1)}J_0^2\exp(BL/\ln L)`$. Discard primes where any one excess exceeds $`X^{-1}\exp(A_0L/\ln L)`$; for a sufficiently large absolute $`A_0`$ these primes number $`o(X/L)`$. Since $`2^{-n}\le2/p`$, the claimed lower bound follows after enlarging $`A`$. Summing the dyadic exceptional counts gives relative natural density one.

Powers of the trace involve binomial coefficients when expanded at $`x`$. The estimate for the transformed words therefore leaves open a uniform positive exponent for the binary words at $`x`$ when all of its tested images have large order.
