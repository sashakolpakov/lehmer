# The second-order width for covering a prime cycle at a fixed unit

Fix a nontorsion algebraic unit $`\alpha`$ of degree $`d`$ and put $`H=\log M(\alpha)>0`$. At a prime $`p`$ where its minimal polynomial has a root $`x`$, use the signed steps $`\pm x^j`$ for $`0\le j<n`$, allowing repetitions. Write $`N_K(p,x)`$ for the least width $`n`$ at which every residue is a sum of at most $`\lfloor Kn\rfloor`$ steps. Set

```math
 A=\frac{2\sqrt{\mathrm e}}{\pi},\qquad
 t_k=\frac{k}{[\mathbb Q(\alpha):\mathbb Q(\alpha^k)]},\qquad
 K_\alpha=A\inf_{k\ge1}\frac{\exp(t_kH)}{t_k}.
```

For every fixed $`K>K_\alpha`$ and every sufficiently large such prime,

```math
                 N_K(p,x)=\frac{\log p-d\log\log p}{H}+O_{\alpha,K}(1).       \tag{1}
```

The bound holds simultaneously for every root at the prime. The same formula holds for the least width needed to reach any fixed fraction $`0<\theta\le1`$ of the field, allowing the bounded error to depend on $`\theta`$. The proof uses the full embedding degree $`d`$ and requires no order cutoff at a root of the fixed polynomial.

## An integral representative with small embedding coordinates

Fix a stride $`k`$, write $`\beta=\alpha^k`$, $`E=\mathbb Q(\beta)`$, $`e=[E:\mathbb Q]`$, $`r=d/e`$ and $`t=k/r`$. The power-height identity gives $`\log M(\beta)=tH`$. Since $`\alpha`$ satisfies $`T^k-\beta=0`$ over $`E`$, one has $`r\le k`$. Use positions $`i+kj<n`$ with $`0\le i<r`$ and $`j\ge0`$. Each class has length $`l_i=n/k+O(1)`$. Once $`l_i\ge e`$ their integral image is the full-rank additive lattice

```math
                \Lambda=\bigoplus_{i=0}^{r-1}\alpha^i\mathbb Z[\beta]
                         \ \subseteq\ \mathbb Z[\alpha].
```

The kernel $`I`$ of reduction at $`x`$ on $`\Lambda`$ has index $`p`$ since $`1\in\Lambda`$. For nonzero $`a\in I`$ the absolute norm of $`a`$ is a positive multiple of $`p`$. Indeed multiplication by $`a`$ sends the whole power order $`\mathbb Z[\alpha]`$ into the kernel of its reduction at $`x`$, a subgroup of index $`p`$.

In the real embedding space, divide coordinate $`\sigma`$ by $`w_\sigma=\max(1,|\sigma\alpha|^n)`$, using the same scale on both real axes at a complex place. Write $`D=(p/M(\alpha)^n)^{1/d}`$. The scaled kernel has covolume $`\det(\Lambda)D^d`$ in the chosen embedding coordinates. Its first successive minimum for the product of real unit intervals and complex unit disks is at least $`D`$, by the norm divisibility. Minkowski's second theorem bounds the last minimum by $`O_{\alpha,k}(D)`$. Independent vectors at this bound span a sublattice whose centered parallelepiped has radius $`O_{\alpha,k}(D)`$. Hence every residue has a representative $`y\in\Lambda`$ with

```math
                         |\sigma y|\ \ll_{\alpha,k}\ D w_\sigma.             \tag{2}
```

## Real interpolation and integral rounding

Write $`y=\sum_{i<r}\alpha^iy_i`$ with $`y_i\in\mathbb Z[\beta]`$. Above each embedding $`\tau`$ of $`E`$, the $`r`$ extensions $`\sigma`$ take distinct values at $`\alpha`$, all of modulus $`|\tau\beta|^{1/k}`$. Inverting their fixed Vandermonde matrix in (2) gives

```math
                   |\tau y_i|\ \ll_{\alpha,k}\ D\max(1,|\tau\beta|^{l_i}).
```

There is a real polynomial $`f_i`$ of degree below $`l_i`$ with these embedding values and coefficient one-norm $`O_{\alpha,k}(D)`$. Split the target into the coordinates with $`|\tau\beta|\le1`$ and the remaining coordinates. Divide the latter by $`(\tau\beta)^{l_i-e}`$. Both vectors, extended by zeros, are conjugation-compatible and have size $`O_{\alpha,k}(D)`$. Interpolate each on $`1,\ldots,\beta^{e-1}`$ by fixed real-linear inversion to obtain $`u_i,v_i`$. Take $`f_i=u_i+T^{l_i-e}v_i`$.

Choose any integral word $`g_i`$ for $`y_i`$ of degree below $`e`$, and let $`P_\beta`$ be the minimal polynomial. Then $`g_i-f_i`$ lies in the real span of the relation lattice $`U=P_\beta\mathbb Z[T]_{<l_i-e}`$. The largest Euclidean lattice slope of $`U`$ tends to $`\log M(\beta)`$ for this fixed polynomial. In the coefficient one-norm its covering radius is at most $`(A M(\beta)+o_{\alpha,k}(1))l_i`$. Indeed, at largest slope $`v`$ the dual of $`e^{-v}U`$ is weakly stable. The covering theorem of Letwin, Reis and Rothvoss bounds its primal radius by $`\sqrt{2\mathrm e/\pi}`$ times the expected norm of a standard Gaussian in its span. Each coefficient has variance at most one, so the expected one-norm is at most $`l_i\sqrt{2/\pi}`$. Subtracting a nearby relation from $`g_i`$ gives an integral word for $`y_i`$ of one-norm at most this covering cost plus $`\|f_i\|_1`$. [Largest slope of a fixed shift lattice](the-largest-lattice-slope-of-consecutive-polynomial-shifts.md) · [Letwin, Reis and Rothvoss, Theorem 1.2](https://arxiv.org/pdf/2610.29238#page=4)

The $`r`$ disjoint classes together use $`n/t+O_{\alpha,k}(1)`$ positions. Thus the signed diameter at width $`n`$ is at most

```math
 \left(A\,\frac{\exp(tH)}{t}+o_{\alpha,k}(1)\right)n
       +O_{\alpha,k}\!\left(\left(\frac{p}{\exp(nH)}\right)^{1/d}\right).   \tag{3}
```

Choose a fixed stride for which the linear coefficient is strictly below $`K`$. At the width on the right of (1) plus a fixed $`B`$, rounded up, the last term in (3) divided by $`n`$ is $`O_{\alpha,k}(H e^{-BH/d})`$. A sufficiently large $`B`$ proves the upper bound.

## The counting lower bound and the cost threshold

After the same scaling, each cost-$`Kn`$ word lies in the maximum-norm ball of radius $`Kn`$. Distinct native values have scaled distance at least $`e^{-nH/d}`$ by their nonzero integral norm. Packing disjoint balls of half that radius bounds both the native count and the count after reduction by

```math
                         (1+2Kn e^{nH/d})^d.
```

At width $`\lfloor(\log p-d\log\log p)/H-B\rfloor`$ this is at most $`O_{\alpha,K}(p e^{-BH})`$. Choosing $`B`$ large in terms of $`\theta`$ and using monotonicity proves the lower bound in (1).

The count of all signed integer coefficient vectors of length $`n`$ and one-norm at most $`Kn`$ is at most $`\exp(nF(K))`$, where

```math
                   F(K)=\mathop{\mathrm{arsinh}}K+K\mathop{\mathrm{arsinh}}(1/K).
```

This follows by minimizing $`z^{-Kn}((1+z)/(1-z))^n`$ over $`0<z<1`$. To reach a fixed fraction at any width in (1), **one must have $`F(K)>H`$**. Even equality gives only $`O_{\alpha,K}(p/(\log p)^d)`$ possible words there. At first-order width $`(\log p)/H+o(\log p)`$ the corresponding necessary inequality is $`F(K)\ge H`$.

Stride one gives $`K_\alpha\le A e^H`$. Along any sequence of sources with $`H\to0`$, the available ratios $`t_k`$ approximate $`1/H`$ with relative error tending to zero, by doubling and tripling strides. Hence $`K_\alpha\le(A\mathrm e+o(1))H`$, while $`F^{-1}(H)`$ is asymptotic to $`H/\log(1/H)`$. Both compare cost thresholds for fixed sources. The starting prime and the additive error in (1) can depend on the unit. [Stride approximation](the-full-mahler-rate-at-small-total-digit-cost.md#sparse-positions-at-small-mahler-measure)
