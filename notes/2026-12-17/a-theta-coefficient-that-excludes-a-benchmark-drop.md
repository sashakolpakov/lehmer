# A theta coefficient that excludes a benchmark drop

Let $`\alpha`$ be a nontorsion algebraic unit of degree $`d\ge4`$, with minimal polynomial $`P`$ and Mahler measure $`M(\alpha)`$. Use the basis $`1,\alpha,\ldots,\alpha^{d-1}`$ of $`O=\mathbb Z[\alpha]`$. For an integer $`d\le h\le4d+1`$, let $`C`$ represent multiplication by $`\alpha^h`$. For independent uniform binary vectors $`U,V\in\{0,1\}^d`$ set $`Z=U+CV`$. For $`a\in(\mathbb Z/4)^d`$ write

~~~math
 K_a=\Pr(Z=a\bmod4\mid Z=a\bmod2),\qquad
 b_d=\min\{5/8,\;1/2+2^{-d/48}\}.
~~~

**Theorem.** If $`K_a>b_d`$ for some residue and displacement in this range, then

~~~math
                      M(\alpha)>18432^{1/60}>1.1763 .                    \tag{1}
~~~

This excludes that polynomial from having measure below the degree-ten benchmark. The coefficient tested is $`K_a=2^{-d}[q^{2d}]\Theta_a`$ for a holomorphic weight-$`d`$ theta series on $`\Gamma(256)`$. One normalized value $`D_a(y)>b_d`$ at any height $`y>0`$ also suffices. At every displacement the construction uses the two blocks $`[I\ C]`$, takes $`q=e^{2\pi i\tau}`$, and gives $`D_a(y)=\Theta_a(iy)/(2^d(u(iy)+v(iy))^{2d})`$, where $`u,v`$ are the unary theta series of the residue classes $`1,3\bmod8`$. Within each parity class this value is a convex average of the $`K_b`$. [Theta construction, coefficient and averaging identity](a-fixed-level-theta-series-for-the-first-two-binary-digits.md) · [Degree-ten benchmark bound](../2026-12-15/a-level-31-modular-unit-for-the-first-graeffe-drop.md#what-the-unrestricted-minimum-preserves)

## A large atom forces a signed basis column

The argument applies to any integral matrix $`C`$ with invertible reduction $`B=C\bmod2`$. Fix the parity $`r=a\bmod2`$. Then $`V`$ is uniform and $`U`$ is the binary representative of $`r+BV`$, so $`U`$ is also uniform. Write $`E`$ for the set of $`V`$ producing $`Z=a\bmod4`$ at that parity, and $`\eta=|E|/2^d`$. For each coordinate toggle $`V\mapsto V+e_j`$ in the binary cube, the fraction of inputs with both ends in $`E`$ is at least $`2\eta-1`$.

Suppose $`\eta>1/2`$ and fix a column $`j`$. In a row with $`B_{ij}=0`$ the toggle preserves $`U_i`$, so equal outputs force $`C_{ij}=0\bmod4`$. In a row with $`B_{ij}=1`$, the two bits change by $`1-2U_i`$ and $`1-2V_j`$. Equality forces $`1-2U_i=-C_{ij}(1-2V_j)\bmod4`$. If the column has $`t`$ binary ones, their corresponding $`U_i`$ therefore form one of at most two specified binary patterns. Uniformity of $`U`$ bounds the fraction of paired inputs by $`2^{1-t}`$.

If $`\eta>5/8`$, this fraction exceeds $`1/4`$ for every column, so each column has at most two ones. As $`B`$ is invertible, some column has odd weight, for otherwise the all-ones row annihilates $`B`$. That column has weight one. Since its other entries are zero modulo four, it is a signed standard basis vector modulo four.

For the bound closer to $`1/2`$, let $`t`$ be the largest number of common rows on which two disjoint $`t`$-element column sets give invertible minors of $`B`$. Two estimates valid for arbitrary invertible $`B`$ give

~~~math
  \eta\le (3/4)^{t/2},\qquad
  \min_{P_0\ {\rm permutation}}\mathrm{rank}_{\mathbb F_2}(B-P_0)\le6t.
~~~

The first follows by polarizing the Boolean second-digit functions on these minors. The second is the two-minor estimate over the binary field. [Conditional atom bound for an arbitrary matrix](the-second-binary-carry-in-every-parity-fiber-of-two-power-bases.md#the-quadratic-form-for-the-next-digit) · [Rank distance to a monomial matrix](../../research/lehmer-mahler-measure/why-two-adjacent-power-bases-exceed-three-to-the-degree.md)

If $`\eta>1/2`$ then $`t\le4`$, so $`B-P_0`$ has rank at most 24 for some permutation matrix. Suppose $`C`$ has no signed basis column modulo four. The toggle argument excludes entries equal to two modulo four, so $`B`$ has no singleton column. Every column of $`B-P_0`$ is then nonzero. At most 24 basis rows cover every column, so one of these rows has weight at least $`d/24`$. The corresponding row of $`B`$ has weight $`w\ge d/24-1`$. For the output in this row to hit the target, the sum of $`w`$ signed fair bits modulo four must belong to two specified adjacent residues, since $`U_i\in\{0,1\}`$. Its probability is at most $`1/2+2^{-(w+1)/2}`$. Indeed the indicator of this pair has zero Fourier coefficient at frequency two, and its unnormalized coefficients at frequencies one and three have magnitude $`\sqrt2`$. The characteristic function of the sum has magnitude $`2^{-w/2}`$ there. Hence $`\eta\le1/2+2^{-d/48}`$. Together the two arguments prove that $`\eta>b_d`$ forces a signed basis column.

For general matrices the limiting threshold $`1/2`$ cannot be lowered. Take $`C=I+2J`$, with $`J`$ the all-ones matrix and $`d\ge2`$. On the all-ones parity, $`U=\mathbf1-V`$ as ordinary binary vectors. The outputs $`\mathbf1`$ and $`3\mathbf1`$ modulo four each have conditional mass $`1/2`$, and every column contains an off-diagonal two. This example concerns the matrix assertion.

## An auxiliary polynomial for a short congruence

For the power matrix, a signed basis column at indices $`0\le i,l<d`$ gives $`\alpha^{h+i}\equiv\pm\alpha^l\bmod4O`$. Canceling the unit $`\alpha^l`$ gives $`\beta=\pm\alpha^k\equiv1\bmod4O`$ with $`k=h+i-l`$. In the stated range, $`1\le k\le5d`$. For any positive $`k`$ satisfying this congruence we claim

~~~math
                             M(\alpha)^{12k}>18432^d.                    \tag{2}
~~~

Use the integer polynomial

~~~math
                  A(T)=(T-1)^8(T+1)^2(5T^2+6T+5).
~~~

Here $`\beta-1\in4O`$, $`\beta+1\in2O`$, and $`5\beta^2+6\beta+5=5(\beta-1)^2+16\beta\in16O`$. Hence $`A(\beta)\in2^{22}O`$. This is nonzero since $`\beta`$ is nontorsion and the primitive irreducible quadratic $`5T^2+6T+5`$ has no algebraic-integer root. Its absolute norm from $`\mathbb Q(\alpha)`$ is at least $`2^{22d}`$. This is the auxiliary-polynomial norm method. Dubickas and Mossinghoff treat even moduli, including four, with sharper constants. [Dubickas and Mossinghoff, §2.3](https://www.impan.pl/shop/publication/transaction/download/product/83734#page=9)

On $`|z|=1`$ put $`t=(1-\Re z)/2`$. Directly,

~~~math
          |A(z)|/2^{22}=t^4(1-t)|4-5t|/1024\lt 1/18432.
~~~

To check strictness, the only interior maxima can occur at $`t=(45\pm\sqrt{105})/60`$, by differentiating off the zero at $`4/5`$. The smaller lies between $`23/40`$ and $`7/12`$, giving $`t^4(1-t)|4-5t|<(7/12)^4(17/40)(9/8)<1/18`$. The larger lies between $`11/12`$ and $`14/15`$, giving at most $`(14/15)^4(1/12)(2/3)<1/18`$. Both endpoints give zero. Apply the maximum principle to $`A`$ and to $`z^{12}A(1/z)`$ in the disk to obtain the same strict bound for $`|A(z)|/(2^{22}\max(1,|z|)^{12})`$ for every $`z`$. Multiplication over the $`d`$ embeddings at $`z=\sigma(\beta)`$ gives (2), since $`\prod_\sigma\max(1,|\sigma(\beta)|)=M(\alpha)^k`$. Now $`k\le5d`$ gives (1). The rational comparison follows from $`(11763/10000)^5<113/50`$ and $`(113/50)^{12}<18432`$.

A singleton column modulo two also suffices when $`h+i-l\le5d/2`$. In that case $`\alpha^k=1+2v`$ with $`v\in O`$. Squaring gives $`\alpha^{2k}\equiv1\bmod4O`$ and $`2k\le5d`$.

## The two Salem residue classes

In degree $`d=2m\ge4`$, both residue classes below occur for irreducible Salem polynomials. If $`P(T)\equiv T^{2m}+1\bmod4`$, then at $`h=d`$ the power matrix is $`-I\bmod4`$. On the zero parity class $`U=V`$ and the zero output has conditional mass one. In fact (2) gives $`M(\alpha)>18432^{1/12}`$.

For $`P(T)\equiv T^{2m}-3T^m+1\bmod4`$, the largest atom at $`h=d`$ is $`(3/4)^m`$. Grouping basis vectors by their exponent modulo $`m`$ makes the power matrix block diagonal modulo four, with blocks $`\left(\begin{smallmatrix}-1&-3\\3&8\end{smallmatrix}\right)`$. Each block has determinant one and trace seven, hence satisfies $`C^2+C+I=0\bmod4`$ and $`C^3=I\bmod4`$. At $`h=3d`$ the power matrix is therefore the identity modulo four. On the all-ones parity $`U=\mathbf1-V`$ and the output $`\mathbf1`$ has conditional mass one. With $`k=3d`$, (2) gives $`M(\alpha)>18432^{1/36}`$. Both residue classes therefore exclude a benchmark drop. A proof excluding every candidate of smaller measure remains open. [Block calculation and realization by Salem polynomials](a-fixed-level-theta-series-for-the-first-two-binary-digits.md#the-measure-implication-and-two-families)
