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
