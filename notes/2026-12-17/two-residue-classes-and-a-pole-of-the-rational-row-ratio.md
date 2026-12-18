# Two residue classes and a pole of the rational row ratio

For a prime $`p`$ let $`n=\lceil\log_2p\rceil`$ and $`\mathrm{ord}_p(x)\ge n`$. Write $`g=n^{-1}\ln Y_n(x)`$ for the normalized logarithm of the number of distinct ordinary subset sums of $`1,x,\ldots,x^{n-1}`$. Suppose two different binary words of length $`n`$ have the same endpoint. After cancelling their common positions, suppose the remaining exponents lie in at most two residue classes modulo a positive integer $`b`$. Let $`E`$ be their total span and put $`W=E/b`$.

If $`W`$ stays bounded there is a positive lower bound for $`g`$ depending only on that bound. Along every sequence of these collisions with $`W\to\infty`$,

~~~math
                \liminf g\sqrt{W\ln W}\ \ge\ \sqrt{I_0/10},
 \qquad I_0=\tfrac12\big((1+z)\ln(1+z)+(1-z)\ln(1-z)\big),
 \quad z=\sqrt{1-\theta_0^{-2}} .
~~~

Here $`\theta_0`$ is the real root greater than one of $`T^3-T-1`$. Both the stride and the gap between the first occupied sites on the two rows can vary. The bound concerns the full original word even when the colliding subsets only differ in a short interval. [Bounded-width case and the earlier triple-span estimate](three-nearby-powers-in-every-short-binary-collision.md#what-one-collision-proves-in-the-prime-field)

## From the collision to a rational function

It suffices to consider a subsequence where $`g\sqrt{W\ln W}`$ stays bounded. The number of differing sites is at most $`2(W+1)`$. For sufficiently small $`g`$ the moving lift gives a nontorsion algebraic unit $`\alpha`$ whose log measure $`H`$ satisfies $`H\le g+O(e^{-c/g})`$. Its minimal polynomial divides every signed collision at the original width having at most $`e^{c/g}`$ nonzero coefficients for an absolute $`c>0`$. In particular it divides this difference. Write $`d=[\mathbb Q(\alpha):\mathbb Q]`$, $`\beta=\alpha^b`$, $`K=\mathbb Q(\beta)`$, $`D=[K:\mathbb Q]`$ and $`a=d/D`$. [Moving lift](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md)

The relative norm $`\eta=N_{\mathbb Q(\alpha)/K}\alpha`$ is a nontorsion algebraic unit since $`\eta^b=\beta^a`$. Grouping conjugates shows $`\ln M(\eta)\le H`$, including when $`\eta`$ has degree smaller than $`D`$. By Voutier's bound $`H\gg(\ln(3D))^{-3}`$. Bounded degrees can be absorbed using finiteness at bounded measure. Consequently $`D`$ tends to infinity faster than every fixed power of $`W`$, and $`W^C\ln D/D\to0`$ for every fixed $`C`$. [Voutier, effective height lower bound](https://arxiv.org/abs/1211.3110)

Subtract the least exponent from all sites and group by residue modulo $`b`$. At $`\alpha`$ the difference has the form

~~~math
             A(\beta)+\alpha^j B(\beta)=0,\qquad 0\lt j\lt b,
             \qquad \deg A,\deg B\le t=\lfloor W\rfloor .
~~~

If there were only one residue class, this would give a nonzero polynomial of degree at most $`t`$ vanishing at $`\beta`$, impossible since $`D>t`$. With two classes both polynomials are nonzero. Allowing initial zero coefficients keeps the shift $`j`$ below $`b`$ even if the first occupied sites of the two rows are far apart. Both evaluations are nonzero. Reduce $`-A/B=U/V`$ in $`\mathbb Q(T)`$, with coprime primitive integer numerator and denominator up to sign, so $`\alpha^j=U(\beta)/V(\beta)\in K`$.

For all sufficiently large inputs $`\alpha`$ is reciprocal by Smyth's theorem since $`H\to0`$. The embedding taking $`\alpha`$ to $`\alpha^{-1}`$ gives $`A(\beta)A(\beta^{-1})=B(\beta)B(\beta^{-1})`$. Multiplying the corresponding Laurent polynomial by $`T^t`$ gives degree at most $`2t<D`$, hence an identity. The reduced rational function consequently satisfies $`U(T)U(T^{-1})=V(T)V(T^{-1})`$. It is not a signed monomial: specialization would give $`\alpha^{j-bk}=\pm1`$ for some integer $`k`$, impossible for $`0<j<b`$. A monomial ratio from signed polynomials would have scalar $`\pm1`$ by its lowest nonzero coefficients. It follows that $`V`$ has an irreducible factor other than $`T`$. Such a factor cannot be reciprocal since its reciprocal must divide $`U`$ by coprimality and the Laurent identity. Its outer coefficients are units since $`V`$ divides a signed denominator over the integers. Thus it has a nontorsion algebraic unit root $`\xi`$ with $`\ln M(\xi)\ge\ln\theta_0`$. [Smyth's bound and reciprocal row ratios](the-collision-probability-for-two-rows-at-a-rational-offset.md#the-sharper-collision-bound-from-reciprocity)

## Counting on a rectangle whose dimensions depend on the degree

Choose positive integers $`m,r`$ with $`m+(r-1)t\le D`$. At $`\xi`$ the native binary sums on $`m`$ consecutive positions have largest atom at most $`e^{-mI_0}`$ by the native Gram estimate. Choose a set of binary row polynomials $`F(T)`$ of degree below $`m`$, one for each distinct endpoint at $`\xi`$. There are at least $`e^{mI_0}`$ choices per row. [Native atom estimate](ordinary-subset-growth-from-the-rate-on-one-arithmetic-progression.md#one-algebraic-unit-for-every-mask)

Use these choices independently in the $`r`$ rows of $`\sum_{l=0}^{r-1}\alpha^{jl}F_l(\beta)`$. All values are distinct. Indeed, a collision with highest differing row $`l`$ gives, on clearing the denominator, a polynomial of degree at most $`m-1+lt<D`$ vanishing at $`\beta`$. Hence that polynomial vanishes identically. Evaluation at $`\xi`$ kills all lower rows because they contain a factor $`V`$, while the top term is the nonzero difference of two row values at $`\xi`$ times $`U(\xi)^l\ne0`$. This is a count in the number field. The rectangle is free to extend beyond the original modular word. [Rational-function row decoding at a degree-sized shift](../2026-12-14/decoding-rows-of-powers-through-a-short-rational-function.md#a-grid-of-genuinely-independent-binary-choices)

All the resulting endpoints belong to the integers of $`K`$. In an embedding $`\sigma`$ of $`K`$ their moduli are at most $`mr\max(1,|z_\sigma|)^{b(m-1)+j(r-1)}`$ for any conjugate $`z_\sigma`$ of $`\alpha`$ extending $`\sigma`$. The modulus is independent of the extension since $`z_\sigma^b=\sigma(\beta)`$. Partition the real coordinates and the two real coordinates of each complex place into intervals of length $`1/3`$. Distinct endpoints cannot lie in one cell, since their nonzero integral difference would have absolute norm below one. Each coordinate with modulus bound $`R\ge1`$ meets at most $`8R`$ intervals, so the lower and upper counts give

~~~math
 mr I_0\le D\ln(8mr)+(b(m-1)+j(r-1))H/a .                         \tag{1}
~~~

Here $`\sum_\sigma\ln^+|z_\sigma|=H/a`$, counting both embeddings of every complex pair. This use of the smaller field gives the full degree $`d`$ in the next bound.

Take $`m=\lfloor D/\sqrt t\rfloor`$ and $`r=1+\lfloor(D-m)/t\rfloor`$. Then $`r\sim D/t`$, $`r/m\to0`$ and $`D\ln(8mr)=o(mr)`$. Since $`j<b`$, (1) gives $`H\ge(I_0-o(1))a r/b=(I_0-o(1))d/E`$.

Every triple of occupied sites in the original relation spans at least $`b`$. The small-measure spacing theorem applied to this relation yields $`b\le(20+o(1))dH\ln(1/H)`$. Together the two estimates imply

~~~math
               WH^2\ln(1/H)\ge I_0/20-o(1).
~~~

Putting $`u=\ln(1/H)`$ first gives $`2u\le\ln W+\ln u+O(1)`$, hence $`u\le(1/2+o(1))\ln W`$. Using $`H\le g+O(e^{-c/g})`$ proves the claimed limit inferior. The theorem does not ensure such a collision for every high-order multiplier. [Smallest triple span at small measure](the-smallest-three-site-span-at-a-slow-multiplier.md)

## A bound in terms of the reduced numerator and denominator

Keep both occupied residue classes, write $`-A=GU`$, $`B=GV`$ in $`\mathbb Z[T]`$, and choose $`G`$ monic with $`U,V`$ coprime. Define

~~~math
 s=\max(\deg U,\deg V),\qquad
 h_V=\ln M(V),\qquad h_1=\max(h_V,\ln\theta_0).
~~~

Let $`v_0=x^b`$ in the prime field. Suppose $`G(v_0)\ne0`$, so that the two reduced rows still give the collision $`U(v_0)=x^jV(v_0)`$. The following estimates are independent of the degrees of $`A,B,G`$.

* For every fixed upper bound on $`s`$, there is a positive lower bound on $`g`$.
* On sequences with $`s\to\infty`$,
  ~~~math
                 \liminf g\sqrt{\frac{s\ln s}{h_1}}\ge\frac1{\sqrt{10}} .
  ~~~

There is also a bound without the cancellation hypothesis. For every two-row collision with $`W\to\infty`$, the same lower limit holds with $`W`$ in place of $`s`$, keeping $`h_1`$ from the reduced denominator. Even the minimum value $`\ln\theta_0`$ improves the constant in the first theorem. If $`k`$ irreducible nonreciprocal factors other than $`T`$ occur in $`V`$, counted with multiplicity, then $`h_1\ge k\ln\theta_0`$. The proof counts them all in one auxiliary integer alphabet. The subset sums at $`x`$ continue to use binary digits.

### Compressing two signed rows at once

A simultaneous signed presentation of any length gives a nonzero integer polynomial $`J`$ of degree less than $`m=(s+2)^3`$ for which the coefficient vectors of $`JU,JV`$ have joint Euclidean norm at most $`(s+2)^{C_0}`$, for an absolute $`C_0`$. We may require $`\deg J\le\deg G`$. The case $`\deg G<m`$ follows by taking $`J=G`$, since the signed rows then have at most $`2(m+s)`$ nonzero coefficients.

For the general construction let $`f(r)`$ be the circular mean of $`\ln(|U(z)|^2+|V(z)|^2)/2`$ on $`|z|=r`$. The composition $`u\mapsto f(e^u)`$ is convex because the function being averaged is subharmonic. Its slopes are at most $`s`$ since its growth at infinity is $`su+O(1)`$. The constant coefficient of $`G`$ is a unit because at least one of the signed rows has constant coefficient of modulus one. At $`r=\exp(-1/(s+1))`$, both signed rows have modulus at most $`1/(1-r)`$. Subtracting the nonnegative mean of $`\ln|G|`$ by Jensen gives

~~~math
          h_V\le f(1)\le f(r)-s\ln r\le \ln(C(s+2))
~~~

for an absolute $`C`$. The first inequality uses the unit leading coefficient of $`V`$.

All roots of $`U,V`$ have modulus at most two by the leading coefficient bound for a signed polynomial: above radius two its leading term dominates the remaining geometric series. Their one-norms are at most $`3^s`$. On the unit circle,

~~~math
    \ln\sqrt{|U|^2+|V|^2}\ge -C_1(s+1)^2 .
~~~

Indeed the determinant of the Sylvester matrix is a nonzero integer. Its adjugate produces a polynomial Bézout identity with this determinant on the right. Every column of the matrix has Euclidean norm at most $`3^s`$, so Hadamard bounds every entry of the adjugate by $`(3^s)^{2s}`$. Evaluating the identity on the circle gives the claim with an absolute constant. A constant numerator or denominator already has modulus one.

Put $`L=m+s`$. On $`\mathbb C^L`$ let the cyclic shift with a unit twist act as multiplication by $`T`$ modulo $`T^L-\omega`$, where $`|\omega|=1`$. Its orthonormal eigenbasis is indexed by $`\zeta^L=\omega`$. Simultaneous multiplication by $`U,V`$ into two output copies has singular values $`\sqrt{|U(\zeta)|^2+|V(\zeta)|^2}`$. Averaging over $`\omega`$ lets us choose a twist for which the log of their product is at most $`Lf(1)`$. By the lower bound on the smallest singular value, the log of the product of the largest $`m`$ is at most $`Lf(1)+C_1s(s+1)^2`$.

The restriction to the first $`m`$ input coordinates gives the ordinary integer coefficient matrix of the simultaneous shifts of $`U,V`$ because there is no wrap. Its column volume is at most the product of those largest $`m`$ singular values, by taking the $`m`$th exterior power. Thus the $`m`$th root of the column lattice covolume is $`O((s+2)^{C_2})`$ for an absolute constant. Minkowski's first theorem in its real span gives a nonzero vector of length at most $`\sqrt m`$ times this root, as claimed. [Minkowski's first theorem](https://www.csa.iisc.ac.in/~chandan/courses/CNT/notes/lec15.pdf#page=1)

### Lifting after cancellation

In the theorem using $`s`$, put $`u=\max(s,2)`$. In the theorem using $`W`$, put $`u=\max(W,2)`$. To prove the limit inferior, consider only a subsequence with bounded $`g\sqrt{u\ln u/h_1}`$. Since $`h_1=O(\ln(s+2))`$, this gives $`g=O(u^{-1/2})`$ as $`u\to\infty`$. In bounded $`s`$ for the first theorem take a putative subsequence $`g\to0`$. The moving lift gives $`H\le g+O(e^{-c/g})`$ and $`d/n=O(g/\ln(1/g))`$. The relative norm and degree estimate above show that $`D`$ grows faster than every fixed power of $`u`$ in the unbounded case, and $`D\to\infty`$ in the bounded case.

When cancellation is assumed, the compressed relation with rows $`JU,JV`$ vanishes at $`x`$ because the reduced relation does. Its span stays in the original word by $`\deg J\le\deg G`$. It has polynomial one-norm in $`s+2`$ by the Euclidean bound and its number of possible sites. When using $`W`$ without cancellation, use the original rows and set $`J=G`$ instead. Then the one-norm is at most $`2(W+1)`$ and $`\deg J\le W`$. In either version a nonzero resultant with the marked minimal polynomial would be divisible by $`p`$, yet its log modulus is at most $`O(d\ln(u+2))+nH=o(n)`$. This lifts the relation. Since $`\deg J<D`$, its value at $`\beta`$ is nonzero, and we have the reduced equality $`\alpha^j=U(\beta)/V(\beta)`$. In particular the **original signed relation** holds at $`\alpha`$, even if its weight exceeds the weight used in the lift.

Reciprocity now gives the exact Laurent identity for $`U,V`$ by degree $`2s<D`$. The rational function cannot be a signed monomial, as above. Consequently $`C=V/T^{\mathrm{ord}_0 V}`$ has positive degree $`v`$, both outer coefficients are units, and all its irreducible factors are nonreciprocal. In this regime $`h_V=h_1\ge\ln\theta_0`$. Multiplying $`C`$ by a sign makes it monic. [Moving degree estimate](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md#the-simultaneous-cost-of-the-degree-and-measure)

### Counting modulo the whole denominator

For $`m_1>v`$ let $`A_1`$ be the integer matrix of reduction of $`1,T,\ldots,T^{m_1-1}`$ in the power basis of $`\mathbb Z[T]/C`$. Its first $`v`$ columns are the identity. Its integer kernel has basis the $`m_1-v`$ shifts of $`C`$ by monic division. The column volume of this kernel basis equals $`\det(A_1 A_1^*)^{1/2}`$. Indeed if $`A_1=[I,B_1]`$, then the columns of $`[-B_1;I]`$ are another integer basis of the kernel, and $`\det(I+B_1^*B_1)=\det(I+B_1B_1^*)`$.

This volume is at least $`M(C)^{m_1-v}`$. In the Gram matrix of the shifts, replace each expanding root $`\xi`$ of $`C`$ by $`1/\overline\xi`$ and multiply the leading coefficient by $`|\xi|`$. The modulus on the circle and hence every Gram entry stay unchanged. The triangular minor of the new shifts at their leading sites has absolute determinant $`M(C)^{m_1-v}`$. [Shift determinant bound](../../research/lehmer-mahler-measure/the-mahler-threshold-for-logarithmic-diameter-in-a-prime-cycle.md#the-determinant-at-the-last-equal-pair)

Cauchy–Binet applied to $`A_1`$ now gives $`v`$ columns with determinant of absolute value at least

~~~math
                    M(C)^{m_1-v}\binom{m_1}{v}^{-1/2}.
~~~

Adjoin the corresponding $`v`$ coordinate vectors in $`\mathbb Z^{m_1}`$ to the shifts of $`C`$. The resulting lattice has index equal to that absolute determinant by first quotienting by the kernel. Its square basis matrix has maximum absolute row sum at most $`\|C\|_1+1`$. Every coset has a representative with maximum coordinate modulus at most $`K_1=\lceil(\|C\|_1+1)/2\rceil`$ by rounding in basis coordinates. Any representatives from distinct cosets represent distinct polynomials modulo $`C`$. Thus this coefficient cap provides at least the displayed number of row choices distinguished modulo the **entire** denominator, with multiplicities.

Choose $`m_1,r`$ with $`m_1+(r-1)s\le D`$. Independent choices of these rows in the rectangle $`\sum_{\ell<r}\alpha^{j\ell}F_\ell(\beta)`$ give distinct endpoints. Clearing the denominator in a collision with highest differing row $`\ell`$ gives a polynomial identity by the degree bound, just as for the binary rectangle above. Reduction modulo $`C`$ leaves $`U^\ell`$ times the difference of the top row polynomials, which cannot vanish because $`U`$ is invertible over $`\mathbb Q[T]/C`$. For integral polynomials, rational divisibility by the monic $`C`$ is integral divisibility. The field norm count used in (1) consequently gives

~~~math
 r\left((m_1-v)h_1-\tfrac12\ln\binom{m_1}{v}\right)
 \le D\ln(8K_1m_1r)+\big(b(m_1-1)+j(r-1)\big)H/a .             \tag{2}
~~~

For $`u\to\infty`$ take $`m_1=\lfloor D/\sqrt{u}\rfloor`$ and $`r=1+\lfloor(D-m_1)/\lceil u\rceil\rfloor`$. Here $`s,v\le u`$, $`\ln K_1=O(u+1)`$, and $`D`$ dominates all powers of $`u`$. The losses on the left of (2) are $`o(m_1r)`$ since $`h_1=O(\ln(u+2))`$. The field box term is also $`o(m_1r)`$, and $`r\sim D/u`$, $`r/m_1\to0`$. Hence $`H\ge (1-o(1))h_1 d/(bu)`$. The original signed relation at $`\alpha`$ has all its triples of span at least $`b`$, so the spacing bound gives

~~~math
                   u H^2\ln(1/H)\ge(1-o(1))h_1/20 .
~~~

Since $`h_1\ge\ln\theta_0`$, we have $`\ln(1/H)\le(1/2+o(1))\ln u`$. Using $`H\le g+O(e^{-c/g})`$ proves the stated limits. In bounded $`s`$ use $`m_1=\lfloor D/2\rfloor`$ and $`r=1+\lfloor(D-m_1)/u\rfloor`$ in (2). Its left side is $`\gg_u D^2`$, so $`bH/d\gg_u1`$. The same spacing bound gives $`bH/d=O(H^2\ln(1/H))\to0`$, a contradiction. [Spacing for the lifted signed relation](the-smallest-three-site-span-at-a-slow-multiplier.md#a-circle-estimate-uniform-in-the-number-of-sites)
