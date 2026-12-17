# An upper bound for the low prime-cycle spectrum from distinct ordinary subset sums

Let $`p`$ be prime and let $`y_0,\ldots,y_{a-1}`$ be any list in $`\mathbb F_p`$, where $`a\ge2`$. Denote its number of distinct ordinary subset sums by $`Y`$ and its number of distinct sums of exactly $`k`$ entries by $`Y_k^{\rm slice}`$. Put

~~~math
 F=\frac1p\#\left\{\xi:\left|\sum_{j=0}^{a-1}e^{2\pi i\xi y_j/p}\right|\ge a-1\right\}.
~~~

**Theorem.** The actual proportion of low Laplacian eigenvalues satisfies

~~~math
 F Y_k^{\rm slice}\le\exp\!\left(\frac{\pi}{2}\sqrt{k(1-k/a)}\right),
 \qquad
 F Y\le(a+1)\exp\!\left(\frac\pi4\sqrt a\right).                         \tag{1}
~~~

In particular the bound uses every distinct endpoint, regardless of its multiplicity. For $`y_j=x^j`$, $`n=\lceil\log_2p\rceil`$, $`a=\lfloor\log_2 n\rfloor`$ and $`\mathop{\mathrm{ord}}_p(x)\ge n`$, write $`Y_j(x)`$ for the number of ordinary subset sums at width $`j`$, and $`g_n=(\ln Y_n(x))/n`$. Uniformly over these multipliers as $`p\to\infty`$,

~~~math
 -\ln F\ \ge\ (1-o(1))\ln Y_a(x)\ \ge\ (1-o(1))a g_n .                    \tag{2}
~~~

The leading coefficient one in the comparison with $`a g_n`$ is attained along prime reductions of the golden ratio. In particular a nonzero integral relation at $`x`$ of coefficient one-norm at most four and exponent span at most $`32n`$ gives $`F\le\exp[-(1/55-o(1))a]`$, at every eligible prime. This includes a nontrivial equality of two unordered pair sums from $`1,x,\ldots,x^{32n}`$. The existence of such a relation is a sufficient condition. A uniform positive exponent for all eligible multipliers is open. [The near-maximal count as a Laplacian threshold](the-prime-cycle-laplacian-from-two-theta-values-at-one-elliptic-point.md) · [All-prime support bound for the indicated relations](../2026-12-15/erasing-binary-positions-to-separate-the-two-halves-of-an-ordinary-sum.md#positive-ordinary-growth-from-a-relation-beyond-the-word)

## Gaussian mass on an equal-cardinality slice

The coordinate Gaussian comparison for absolute Fourier moments translates the cube around its center. Restricting to one weight slice also removes the unknown phase of the exponential sum, and keeps all the original positions. [Gaussian translation for binary Fourier moments](../../research/lehmer-mahler-measure/how-the-original-binary-support-bounds-low-loss-frequency-counts.md#translating-the-gaussian-zero-fiber)

Work in the Euclidean space $`U=\{v\in\mathbb R^a:\sum v_j=0\}`$ with lattice $`L=U\cap\mathbb Z^a`$. For $`s>0`$ give $`v\in L`$ probability proportional to $`\exp(-\pi\|v\|^2/s^2)`$. Let $`q_0`$ be the probability that $`\sum v_jy_j=0`$ modulo $`p`$.

At a frequency counted in $`F`$, choose a common rotation so the phase sum is positive real. Lift the rotated phases to turns $`t_j\in[-1/2,1/2]`$. Then $`\sum_j(1-\cos(2\pi t_j))\le1`$, so each $`|t_j|\le1/4`$. On this interval $`1-\cos(2\pi t)\ge16t^2`$ by concavity of sine on $`[0,\pi/4]`$. Hence $`\sum t_j^2\le1/16`$. The orthogonal projection $`t'`$ of this lift onto $`U`$ represents the original character on $`L`$, since $`\sum v_j=0`$ there.

By Poisson summation the Gaussian Fourier value on $`L`$ at any dual argument $`t'`$ is

~~~math
 \frac{\sum_{w\in L^*}e^{-\pi s^2\|w+t'\|^2}}
      {\sum_{w\in L^*}e^{-\pi s^2\|w\|^2}}
 \ \ge\ e^{-\pi s^2\|t'\|^2}.
~~~

For the inequality pair $`w,-w`$ and use $`\cosh z\ge1`$. Every Fourier value is positive. Character orthogonality and the contributions from the counted frequencies therefore give $`q_0\ge F e^{-\pi s^2/16}`$.

For each distinct endpoint on the weight-$`k`$ slice choose one binary representative $`v`$, and set $`c=(k/a,\ldots,k/a)`$. Its squared distance to $`c`$ is $`k(1-k/a)`$. Let $`K`$ be the kernel of the residue map on $`L`$, and let $`\rho_s(A)=\sum_{u\in A}\exp(-\pi\|u\|^2/s^2)`$. Pairing opposite vectors in $`K`$ gives

~~~math
 \rho_s(K+v-c)\ge e^{-\pi k(1-k/a)/s^2}\rho_s(K).
~~~

These translates are disjoint for different chosen endpoints and lie in one translate of $`L`$ inside $`U`$. Every translate of $`L`$ has Gaussian mass at most $`\rho_s(L)`$, by Poisson summation and the triangle inequality. Thus $`Y_k^{\rm slice}\,e^{-\pi k(1-k/a)/s^2}q_0\le1`$. Combine the bounds for $`q_0`$ and minimize $`\pi(s^2/16+k(1-k/a)/s^2)`$. This proves the slice inequality, including $`k=0,a`$ by a limit. Summing over slices gives the second inequality of (1).

## Uniform relative error on consecutive powers

We verify that $`\sqrt a+\ln(a+1)=o(\ln Y_a(x))`$ uniformly in the stated range. If there is no binary collision, then $`Y_a(x)=2^a`$. Otherwise trim monomials from a nonzero signed collision and adjust the leading sign to obtain a monic polynomial of degree below $`a`$ with constant coefficient a unit. Choose a monic irreducible factor $`P`$ marking $`x`$ modulo $`p`$. Its degree $`d`$ is below $`a`$ and $`H=\ln M(P)\le(\ln a)/2`$ by the coefficient Euclidean norm bound for Mahler measure. Every signed prefix collision $`G`$ also satisfies $`P\mid G`$. Otherwise its nonzero resultant with $`P`$ is divisible by $`p`$, while

~~~math
 \ln|\mathop{\mathrm{Res}}(P,G)|\le d\ln a+(a-1)H<\tfrac32a\ln a<\ln p
~~~

for all sufficiently large $`a`$. Therefore the prefix endpoint partition at $`x`$ equals that at a complex root $`\alpha`$ of $`P`$.

This root is nontorsion. If $`P=\Phi_h`$, then $`h\le2d^2\lt p`$ by $`\varphi(h)\ge\sqrt{h/2}`$. Its reduction has exact order $`h`$, which would give $`n\le h\le2a^2`$, impossible for large $`a`$. For the nontorsion unit, Voutier's height estimate and bounded-degree finiteness give $`H\gg(\ln\ln a/\ln a)^3`$. The native maximum-atom bound gives $`\ln Y_a(\alpha)\ge a I(H)`$ with $`I(H)=v\mathop{\mathrm{arctanh}}(v)-H`$, $`v=\sqrt{1-e^{-2H}}`$. This function is increasing and $`I(H)/H\to1`$ at zero. Hence the relative error in the first comparison in (2) is $`O(a^{-1/2}(\ln a/\ln\ln a)^3)`$. Finally $`Y_n(x)\le Y_a(x)^{\lceil n/a\rceil}`$ by splitting the longer word into consecutive blocks. This proves (2). [Voutier's height estimate](https://arxiv.org/abs/1211.3110) · [Native maximum-atom bound](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

For sharpness, let $`\beta=(1+\sqrt5)/2`$ and $`x`$ reduce either root of $`T^2-T-1`$. Such roots exist at infinitely many primes. At every sufficiently large one, a nonzero signed difference at $`\beta`$ of width at most $`n`$ has absolute norm at most $`n^2\beta^{n-1}\lt p`$, so every endpoint partition through width $`n`$ is exact. Likewise $`p\le4\beta^r`$ for $`r=\mathop{\mathrm{ord}}_p(x)`$ by taking the norm of $`\beta^r-1`$, giving $`r\ge n`$ eventually. The native width-$`n`$ count is $`F_{n+3}-1`$ with $`F_j`$ the Fibonacci numbers, so $`g_n\to\ln\beta`$. The recurrence-lattice lower bound for $`F`$ at this fixed quadratic gives $`F\gg a^{-1}\beta^{-a}`$. Together with (2) this proves $`(-\ln F)/(a g_n)\to1`$. [Native Fibonacci count](../2026-12-15/the-full-width-binary-count-at-radicals-of-the-golden-ratio.md) · [Ellipsoid lower bound at a marked polynomial](../2026-12-14/the-degree-and-measure-cost-of-a-near-maximal-frequency-count.md#a-lower-bound-from-any-marked-unit-polynomial)
