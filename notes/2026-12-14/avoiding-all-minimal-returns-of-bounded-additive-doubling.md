# Avoiding all minimal returns of bounded additive doubling

Fix $K\ge1$. There is a constant $c_K>0$ with the following property. Take any algebraic number $\alpha\ne0$ of infinite multiplicative order and any finite set $I$ of integer exponents. Call a nonempty set $S\subseteq I$ **signable** if $\sum_{i\in S}\epsilon_i\alpha^i=0$ for some signs $`\epsilon_i\in\{-1,1\}`$. One can retain at least $c_K|I|$ positions containing no inclusion-minimal signable set with

```math
                              |S+S|\le K|S|.
```

The sumset here is formed from the integer exponents. The same fraction of any prescribed nonnegative weight on $I$ can be kept. If every minimal signable set in $I$ has doubling at most $K$, all binary subset sums on the retained positions are distinct.

Let $D(I)$ be the maximum size of a subset of $I$ with distinct binary sums. Every maximal family of pairwise disjoint minimal signable sets with $|S+S|>K|S|$ covers all but at most $D(I)/c_K$ positions. Consequently, along any sequence with $D(I)/|I|\to0$, for every fixed $K$ there are disjoint minimal returns of doubling greater than $K$ covering a fraction tending to one. The constant depends on $K$. A uniform positive bound on $D(I)/|I|$ for all original prime lists is still open.

## Counting exponent sets from signed polynomials

For each $t\ge2$ suppose we are given at most $\exp(Ct)$ signed sets of $t$ distinct integer vectors, each in some $\mathbb Z^r$ with $1\le r\le R$. Assume all coordinates have absolute value at most $\exp(Ct)$, for fixed $C,R$. A placement chooses arbitrary integers $h_1,\ldots,h_r,b$ and uses the exponents $b+u\cdot h$ for the vectors $u$ in the set. Count only placements with distinct exponents. There is a constant $B=B(C,R)\ge1$ such that, at each $t$, at most $B^{t-1}$ different exponent sets **up to translation** give a signed return with no proper nonempty zero subsum under its assigned signs. This includes every inclusion-minimal signable set represented by such a signing.

For one signed set $A$ form the Laurent polynomial $F(Y)=\sum_{u\in A}\epsilon_uY^u$ in the $r$-dimensional torus. Its coefficients are nonzero and its exponent vectors are distinct. The stride parameters give a point

```math
   y=(\alpha^{h_1},\ldots,\alpha^{h_r})\in
              \Gamma=\langle\alpha\rangle^r,
   \qquad \mathop{\mathrm{rank}}\Gamma=r .
```

The translated signing returns precisely when $F(y)=0$. Let $X$ be the reduced zero locus in the torus. Rémond's Theorem 1.1, applied at zero thickening, covers $X\cap\Gamma$ by intersections with translates of subtori contained in $X$. In fixed ambient dimension and group rank the number of translates is at most $\max(2,\deg X)^{A_R}$ for a constant $A_R$ depending only on $R$. The theorem allows reducible $X$ and uses the closure in the Segre embedding of $(\mathbb P^1)^r$. [Rémond, *Sur les sous-variétés des tores*, Theorem 1.1, pp. 337–338](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/3E10E4C23733F2988DBA6EF6A6366091/S0010437X02000738a.pdf#page=2)

To bound this degree, shift each coordinate of the support by its minimum, or equivalently divide $F$ by a monomial. Put $L=\max_j(\max_{u\in A}u_j-\min_{u\in A}u_j)\ge1$. Homogenize to degree $L$ in each pair of projective coordinates. Every resulting monomial is a product of $L$ Segre coordinates, by arranging its $L$ factors from each coordinate pair in $L$ columns. This defines a degree-$`L`$ hypersurface in the Segre ambient projective space whose restriction to the torus is the required equation. Its restriction to the Segre variety is a nonzero polynomial section because its Laurent polynomial on the torus has distinct monomials. That variety has degree $r!$, the coefficient of $H_1\cdots H_r$ in $(H_1+\cdots+H_r)^r$ with $H_i^2=0$. Bézout gives $\deg X\le r!L$, including the possibility of extra components on the projective boundary. Thus the number of covering translates per signed set is at most exponential in $t$.

Consider one covering translate $zT$. On it the monomial $Y^u$ is $z^u$ times the character $s\mapsto s^u$ of $T$. Group the terms of $F$ by their restricted character. Distinct characters of a torus are linearly independent, and $F$ vanishes identically on $zT$. Each character class therefore gives a zero subsum at every point of $zT$. If a placement has no proper zero subsum, all the vectors lie in one class. For a fixed $u_0\in A$, every function $Y^{u-u_0}$ is then constant on $zT$. At a placement its value is $\alpha^{(u-u_0)\cdot h}$, which determines the integer $(u-u_0)\cdot h$ uniquely because $\alpha$ has infinite multiplicative order. The entire translated exponent pattern relative to $u_0$ is fixed. This proves that one covering translate accounts for at most one exponent set up to translation, including when $T$ has positive dimension. Multiplying by the number of supplied signed sets and increasing $B$ gives the claimed bound for all $t\ge2$.

## Generalized progressions and polynomial sequences

Suppose each $t$-site set under consideration fits in an integer generalized arithmetic progression of rank at most $R$ and box volume at most $Mt$, for fixed $M,R$. In dimension $r$ its coordinates lie in a box $\prod_{j=1}^r[0,L_j-1]$ with $\prod_jL_j\le Mt$. There are at most $\lceil Mt\rceil^r$ choices of side lengths and at most $3^{\lfloor Mt\rfloor}$ signed sets in each box, allowing zero at unoccupied sites. If a progression has repeated images, select one coordinate vector for each occupied exponent. This gives the required count with a constant $B(R,M)$ independent of every progression step.

Green and Ruzsa's Theorem 1.1 in $\mathbb Z$ puts each $S$ with $|S+S|\le K|S|$ in a proper progression of rank at most $R(K)$ and size at most $M(K)|S|$. The finite subgroup in their coset progression is trivial in $\mathbb Z$, and properness identifies the size with the box volume. The preceding count therefore applies. [Green and Ruzsa, *Freiman's theorem in an arbitrary abelian group*, Theorem 1.1](https://arxiv.org/pdf/math/0505198#page=1)

The same count also covers $t$ distinct values sampled from at most $\lceil Kt\rceil$ consecutive indices of an arbitrary integer-coefficient polynomial of degree at most $R$. Translate the index interval to start at zero. Use the vectors $(j,j^2,\ldots,j^R)$ for the candidate indices, the translated polynomial's nonconstant coefficients as the integer strides, and its constant term as $b$. There are at most $3^{\lceil Kt\rceil}$ signed samples, and the coordinate bound is polynomial in $t$. This example includes sets of doubling $(t+1)/2$. Indeed take $f(j)=m j+j^2$ for $0\le j<t$ and $m>2t^2$. Equality of two pair sums first forces the two sums of indices to agree and then the sums of their squares to agree. These determine the unordered pair, giving $t(t+1)/2$ pair sums. For fixed $K,R$, the bounded-doubling sets and these sampled sets can be counted together.

## Allowing a growing number of exceptional sites

Fix $0<\lambda<\sqrt{2/3}$ and put

```math
 E_\lambda(t)=\left\lfloor\lambda
            \sqrt{\frac{\ln(3+t)}{\ln\ln(3+t)}}\right\rfloor .
```

The same exponential bound on the number of translation classes holds for supports of size $t$ that reduce to a set of doubling at most $K$ upon deleting at most $E_\lambda(t)$ arbitrary positions. In particular the positive retained fraction and the packing conclusion below hold for this enlarged family, with a constant depending only on $K,\lambda$.

Use the box for the bounded-doubling portion with dimension at most $R(K)$ and volume at most $M(K)t$, padding its vectors by zeros. For $e$ exceptional sites append $e$ new coordinate axes. Represent those sites by the standard basis vectors of the new axes, with their strides equal to the differences of their exponents from the common offset $b$. Counting the possible $e$, the boxes, their signed subsets and the signs on the $e$ new sites still gives $\exp(O_{K,\lambda}(t))$ signed sets. The maximum coordinate span is $O_K(t)$. For all sufficiently large $t$ the bounded-doubling portion is nonempty. All bounded values of $t$ can instead use one axis per site.

Here the dimension $g\le R(K)+E_\lambda(t)$ varies. In Rémond's Theorem 1.1 the exponent of the Segre degree is $(r+1)g^2m^{3m^2}$, with $`r=\mathop{\mathrm{rank}}\Gamma`$ and $m=\dim X+1$. In this application $r=g$ and $m\le g$. The logarithm of the degree exponent is at most $3g^2\ln g+O(\ln(2g))\le(3\lambda^2/2+o(1))\ln t$. Also $`\deg X\le g!\,O_K(t)`$, so $\ln\max(2,\deg X)=O_K(\ln t+g\ln(2g))$. Since $3\lambda^2/2<1$, the product of this last logarithm and the degree exponent is $o(t)$. The cosets for each signed set thus contribute at most $\exp(o(t))$ possibilities. The argument using their restricted characters applies in every dimension. This proves the asserted exponential count.

The same estimate treats a whole support in a box of volume at most $Mt$ and rank at most $R_0+E_\lambda(t)$, for fixed $M,R_0$. There are at most $(1+\lceil Mt\rceil)^{R_0+E_\lambda(t)+1}=\exp(o(t))$ dimension and side-length choices, with at most $3^{\lfloor Mt\rfloor}$ signed sets per box. This gives a single positive fraction even though the number of independent progression parameters is allowed to grow with the support size.

## Selecting positions and packing the remaining returns

For each shape up to translation, at most $|I|$ translates lie in $I$, since the least exponent must belong to $I$. The sum of the minimum site weights of its fitting translates is at most the total weight $W$ of $I$, by charging each translate to its least exponent. Select sites independently with probability $u=1/(3B)$ and remove a minimum-weight site from each wholly selected minimal support in the counted family. The expected weight left is at least

```math
   uW-W\sum_{t\ge2} B^{t-1}u^t
     =uW\left(1-\frac{Bu}{1-Bu}\right)=\frac{W}{6B}.
```

Take $c_K=1/(6B)$ for the small-doubling family. The same argument supplies a constant for any of the other families just counted. It works on every subset of the input positions. To see the packing conclusion, remove the union of a maximal disjoint family of minimal supports outside the counted family. Every minimal support left belongs to the counted family. Applying the selection to the remaining positions therefore produces a dissociated subset of size at least $c_K$ times the number left. It has at most $D(I)$ positions. With nonnegative weights the identical argument bounds the uncovered weight by the maximum weight of a dissociated subset divided by $c_K$.

Equivalently, let $D_{>K}(I)$ be the largest number of sites containing no inclusion-minimal signable support with $|S+S|>K|S|$. Then

```math
                    c_K D_{>K}(I)\le D(I)\le D_{>K}(I).
```

For the first inequality apply the selection theorem on a set attaining $D_{>K}(I)$. All minimal supports there satisfy the fixed doubling bound, so what survives is dissociated. The second inequality follows by testing a largest dissociated set. Thus a uniform fraction for the unrestricted problem is equivalent to a uniform fraction for avoiding just the high-doubling minimal supports, for any one fixed $K$.

This gives two ways to combine finite lists of cases. If a list of hypotheses covers the **inputs** and each hypothesis guarantees a dissociated fraction $c_j>0$, the minimum of the finitely many $c_j$ works. If a list instead covers the **minimal supports** within each input, and every subset of positions admits a subcollection of relative size $c_j$ avoiding the supports of type $j$, apply these selections successively. Each earlier exclusion persists when sites are deleted, so the product of the finitely many $c_j$ works. The hereditary conclusion above gives precisely such a selection for bounded doubling.

For the prime input, let $N=\lceil\log_2p\rceil$, $a=\lfloor\log_2 N\rfloor\ge6$ and $`\mathop{\mathrm{ord}}_p(x)\ge N`$. If there is a collision on $1,x,\ldots,x^{a-1}$, the short-prefix transfer identifies all its signed returns with those at one nontorsion algebraic unit. Indeed, a marked irreducible factor has degree below $a$ and measure at most $\sqrt a$. Its resultant with any signed word has absolute value at most $a^{3a/2}<p$, since $(3a/2)\log_2 a<2^a-1$ for $a\ge6$. A resultant divisible by $p$ therefore vanishes. A cyclotomic factor of degree below $a$ would force the order of $x$ to be at most $2(a-1)^2<2^a$. This also identifies the inclusion-minimal supports on every subset of the positions. In the collision-free case take every position. This transfers the selection and packing estimates to the original list. Distinct binary sums satisfy the nonempty weighted cap at every residue, including zero. [Exact transfer at the double-logarithmic prefix](../2026-12-13/a-local-weighted-subset-test-on-arbitrarily-short-prime-power-prefixes.md#a-choice-of-prefix-that-works-at-every-prime) · [Elementary bound for a single short progression](how-many-progression-steps-can-support-dense-signed-collisions.md)
