# Binary growth at every width for generators containing fixed integer bases

Fix $`C>0`$ and multiplicatively independent integers $`b_1=2,b_2,\ldots,b_k>1`$. Let $`p`$ be an odd prime avoiding their divisors, and $`G`$ any subgroup of $`\mathbb F_p^\times`$ containing their reductions. Put $`r=|G|`$ and $`L=\ln p`$. For a generator $`x`$ of $`G`$, let $`S_t(x)`$ be the set of subset sums of the first $`t`$ powers, starting at one. Let $`E_t(x)`$ be minus the logarithm of the largest atom when the $`t`$ bits are independent and fair.

**At every sufficiently large prime, simultaneously for every such group, every generator, and every integer $`1\le t\le CL`$,** put $`f=rt^k/L^{k+1}`$. Then

~~~math
 \frac{\ln |S_t(x)|}{t}\ge\frac{E_t(x)}{t}
 \gg_{C,b_1,\ldots,b_k}
 \min\left(1,\left[\frac{(\ln(2+f))^k}{f}\right]^{1/(k+1)}\right).      \tag{1}
~~~

For $`G=\langle2\rangle`$ alone this gives the square root of $`\ln(2+f)/f`$ capped at one, with $`f=rt/L^2`$. Every generator therefore has a positive exponent throughout $`t\le\min(CL,L^2/r)`$. At $`t\asymp L`$ and $`r/L\to\infty`$ the exponent is $`\gg_C\sqrt{\ln(2+r/L)/(r/L)}`$ when the width ratio is fixed. If $`3\in\langle2\rangle`$, taking $`b_2=3`$ gives a positive exponent throughout $`t\le\min(CL,\sqrt{L^3/r})`$. The result also applies when $`\langle2\rangle`$ lies properly inside $`G`$. For widths or orders at which $`f`$ tends to infinity the right side of (1) tends to zero. [Original doubling subgroup problem](the-worst-binary-growth-among-generators-of-the-doubling-orbit.md)

## Lifting a slow word at its actual width

Write $`E=E_t(x)`$ and $`z=E/t`$. We give the parameter check for the lattice lifting argument because $`t/L`$ can tend to zero. If $`z`$ is below a sufficiently small positive constant depending only on $`C`$, that argument produces a monic irreducible unit polynomial $`P`$ with $`P(x)=0\bmod p`$. For a complex root $`\alpha`$, write $`d=\deg P`$, $`H=\ln M(P)`$ for the logarithmic Mahler measure, and $`E_\alpha`$ for the largest-atom exponent of the native width-$`t`$ sum in $`\mathbb Z[\alpha]`$. The estimates needed here are

~~~math
        E_\alpha\le2E,\qquad H\ll z,\qquad
        d\ll \frac{tz}{\ln(2+1/z)} .                                    \tag{2}
~~~

Here and below $`E\ge\ln2`$ by conditioning on all but the first bit. Thus sufficiently small $`z`$ forces large $`t`$. Take $`w=L\ln2/(8E)`$ and $`B=\lfloor L/w\rfloor`$. Then $`B+1<t`$, $`w\ge\ln2/(8Cz)`$, and every auxiliary width $`v`$ from $`t`$ through $`t+B+1`$ satisfies $`v\le2t\le2CL`$. These inequalities suffice at each use of the width in the linked lattice proof. [Construction of the minimizing subspaces and their projected lattices](../../research/lehmer-mahler-measure/binary-growth-from-the-order-or-a-moving-rational-return.md#lifting-with-the-observed-atom)

In detail, the minimizing subspace of the width-$`v`$ evaluation kernel has nonincreasing codimension at most $`B`$ on this interval. If its codimension were zero, the covering estimate in that proof would bound the largest atom of a $`Q`$-digit word at width $`v`$ by $`p^{-1}\exp(2v\sqrt{2Ae^w/Q})`$ with $`A`$ absolute. Choose the least power $`Q=2^j\ge A_C e^w`$, taking $`A_C`$ large enough for this bound to be at most $`p^{-3/4}`$, using $`v\le2CL`$. Taking $`z`$ sufficiently small gives $`j\le2w/\ln2`$. Combining the maximizing atoms of the $`j`$ binary digit planes yields $`jE_v(x)\ge3L/4`$, hence $`E_v(x)\ge3E`$. Splitting the $`v\le2t`$ sites into two blocks gives $`E_v(x)\le2E`$. Thus the codimensions are positive, and two successive ones agree. The corresponding subspace consists of the multiples of one primitive integer polynomial $`D`$ through its degree cutoff, with $`D(x)=0\bmod p`$ and $`\deg D\le B`$.

Projecting the largest width-$`t`$ fiber off this subspace, the Gaussian bound of the linked proof gives at most $`\exp(tK(1+w)e^{-2w})`$ projected values for absolute $`K`$. This is at most $`e^E`$ since $`w\ge\ln2/(8Cz)`$ and $`K(1+w)e^{-2w}\le z`$ uniformly for small $`z`$. At least $`2^t e^{-2E}>1`$ words therefore have a common projection; every difference within that set is a multiple of $`D`$. One nonzero signed difference has unit leading and lowest nonzero coefficients. After removing powers of the variable its factors are monic unit polynomials up to sign. Since $`x\ne0`$ and $`D(x)=0\bmod p`$, some such irreducible factor $`P`$ of $`D`$ vanishes at $`x`$. This gives $`d\le B\le8E/\ln2`$ and $`E_\alpha\le2E`$.

The native atom inequality gives $`I(H)\le E_\alpha/t\le2z`$, where $`I`$ is increasing and $`I(h)/h\to1`$ at zero. Hence $`H\ll z`$. With $`s=\lfloor t/d\rfloor`$ disjoint consecutive power bases, Fourier inversion and Hölder give $`e^{-E_\alpha}\le(\int_0^1|\cos(\pi u)|^s\,du)^d\le(A'/\sqrt s)^d`$. Indeed a full power basis gives $`d`$ independent Haar coordinates in the dual torus. Since $`s\gg1/z`$, decreasing the fixed cutoff for $`z`$ proves the degree bound in (2). None of these estimates needs a lower bound on $`t/L`$. [Native largest-atom inequality](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

## The rational bases and the order

If $`\alpha`$ has finite order $`h`$, then $`r\mid h`$ since $`P`$ divides $`Z^h-1`$ and $`x`$ has order $`r`$. Also $`p\mid 2^r-1`$ implies $`r\ge\ln(p+1)/\ln2`$. The cyclotomic prefix estimate supplies absolute constants $`A_0,c>0`$ such that the first $`m`$ bits at a primitive $`h`$th root have largest-atom exponent at least $`cm`$ whenever $`h\ge A_0m`$ and $`m`$ is sufficiently large. Apply it with $`m=\lfloor\min(t,r)/A_0\rfloor`$ and condition on the remaining bits. Since $`t\le CL`$, this gives $`E_\alpha\gg_C t`$; bounded $`m`$ is covered by the first bit as $`\min(t,r)\gg_C t`$. With (2), this case already satisfies (1). [Finite cyclotomic prefix estimate](../../research/lehmer-mahler-measure/near-full-binary-entropy-for-prefixes-of-high-order-roots-of-unity.md)

Suppose now $`\alpha`$ is nontorsion, so $`H>0`$. The pairs of exponent lists $`(i,j_1,\ldots,j_k)\in\mathbb Z^{k+1}`$ satisfying $`x^i\prod_h b_h^{j_h}=1\bmod p`$ form a lattice of index $`r`$, because the generators of its image include $`x`$. For every nonzero relation vector the algebraic integer

~~~math
             \alpha^i\prod_{j_h>0}b_h^{j_h}-\prod_{j_h<0}b_h^{-j_h}
~~~

is nonzero. An equality would make $`\alpha^i`$ a positive rational unit, hence one, and then $`i=0`$ and independence gives all $`j_h=0`$. Negative powers of $`\alpha`$ are integral. Reduction at $`T=x`$ shows its nonzero norm is divisible by $`p`$. Bounding each archimedean factor by twice the larger term gives

~~~math
             L\le d\ln2+|i|H+d\sum_{h=1}^k |j_h|\ln b_h .
~~~

Since $`d\le8tz/\ln2`$ and $`t\le CL`$, the radius $`R=L-d\ln2`$ exceeds $`L/2`$ for sufficiently small $`z`$. The open weighted cross-polytope in this inequality, with radius $`R`$, contains no nonzero lattice point. Its volume is $`2^{k+1}R^{k+1}/((k+1)!H d^k\prod_h\ln b_h)`$. Minkowski's convex body theorem bounds the volume by $`2^{k+1}r`$. Consequently

~~~math
 H d^k\ge\frac{R^{k+1}}{(k+1)!\,r\prod_h\ln b_h},\qquad
 \frac{z^{k+1}}{(\ln(2+1/z))^k}\gg_{C,b_1,\ldots,b_k}\frac1f .
~~~

The last expression on the left is increasing in $`z`$. For $`f\to\infty`$, substituting $`z_0=((\ln(2+f))^k/f)^{1/(k+1)}`$ gives a value comparable to $`1/f`$ because $`\ln(2+1/z_0)\asymp_k\ln(2+f)`$. Inversion therefore gives $`z\gg_{C,b_1,\ldots,b_k}z_0`$ for large $`f`$. Bounded $`f`$ gives a positive lower bound for $`z`$ directly, as did the initial case of $`z`$ above its small fixed cutoff. This proves (1).
