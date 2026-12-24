# Middle coefficients at the short ratio test

## The bound in a prime cycle

Use the [ratio test at the square](from-a-ratio-of-differences-to-an-entire-digit-alphabet-at-the-square.md#a-finite-implication). Thus $p$ is an $n$-bit prime, $x$ has order at least $n$ and

~~~math
 \begin{gathered}
    A=\sum_{i=0}^{n-1}\{0,x^i\},\qquad
    \ln |A|\le 10^{-7}n,\qquad
    \sqrt n/2\le\log_2(|A+A|/|A|)\le 2\sqrt n ,
    \\ B_m=\sum_{i=0}^{m-1}\{0,x^{2i}\},\qquad D_m=B_m-B_m,\qquad
       U_m=\{u/v:u,v\in D_m,\ v\ne0\}.
 \end{gathered}
~~~

Use the algebraic unit $\theta$ reducing to $x$ in [equation (5)](from-a-ratio-of-differences-to-an-entire-digit-alphabet-at-the-square.md#what-the-first-ratio-detects). Write $\alpha=\theta^2$, let $P$ be its minimal polynomial, $r=\deg P$ and $H=\ln M(P)$. Then $r\le(2+o(1))\sqrt n$ and $`0<H\le 2\cdot10^{-7}`$, since taking the images of all conjugates under squaring can only repeat the conjugates of $\alpha$. Neither the field equality nor the hypothesis $`x\in U_n`$ is needed here.

For $m\ge r$ put

~~~math
  \delta_P=\max\left\{0,\ln r-\frac{\ln|\mathop{\mathrm{disc}} P|}{r}\right\},
  \qquad
  W_m=r\left(1+\ln(m/r)+\delta_P\right),\qquad
  t_i=\min(i+1,m-i)\quad(0\le i\lt m).
~~~

**Theorem.** There are absolute constants $`c,C>0`$. If $`m\ge C W_m`$, some $`y\in B_m`$ satisfies

~~~math
 \boxed{\displaystyle
       y+\sum_{i=0}^{m-1}a_i x^{2i}\in B_m
       \qquad\left(a_i\in\mathbb Z,\quad
                   \sum_{i=0}^{m-1}\frac{|a_i|}{t_i}\le \frac{c}{W_m}\right).}
                                                                         \tag{1}
~~~

There is an integer $`b\ll W_m`$ such that each target in (1) has a binary representation with arbitrary prescribed bits on any set meeting every interval of length $b$ in at most two sites. The center is independent of the sites and values.

In particular use the positions with $`t_i\ge m/4`$. Every integer pattern there of total absolute weight at most $`R=\lfloor cm/(4W_m)\rfloor`$ lies in $`B_m-y`$. On any one of those positions, the progression through $R$ uses the step $x^{2i}$ itself. Taking differences with the center gives

~~~math
      \boxed{\displaystyle
         \{a/b':a,b'\in\mathbb Z,\ |a|,|b'|\le R,\ b'\not\equiv0\pmod p\}
                     \subseteq U_m .}                                 \tag{2}
~~~

The two words giving a difference can be required to agree with the same prescriptions. In particular the signed reading for $a x^{2i}$ can avoid $i$ and any second specified position.

Take $`m=\lceil C_*\sqrt n\ln n\rceil`$ with a sufficiently large absolute $`C_*`$. Then $`m\ge C W_m`$ for every input at large $n$, since $`W_m\le r(1+\ln m)`$. Thus any fixed finite list of dyadic ratios is obtained uniformly on taking $`C_*`$ sufficiently large for that list. At fixed $`C_*`$ the range improves as follows.

* If $`\delta_P=o(\ln n)`$ then $R\to\infty$. If $`\delta_P=O(\ln\ln n)`$ then $R\gg\ln n/\ln\ln n$.
* If the longest initial interval of integer ratios in $`U_m`$ stays bounded by a fixed $J$ on a sequence of inputs, then for some $`\eta>0`$ depending only on $`C_*,J`$ one must have
  $`r\gg_{C_*,J}\sqrt n`$ and $`|\mathop{\mathrm{disc}}P|\le r^{(1-\eta)r}`$.

Indeed $r(1+\ln(m/r))\ll\sqrt n\ln\ln n$ by monotonicity in $r$ through $m$. In the second case (2) forces $`W_m\gg_{C_*,J}\sqrt n\ln n`$, so $`r\delta_P\gg_{C_*,J}\sqrt n\ln n`$. For $n=2^j$, (2) gives each $2^h$ with $0\le h\le j$ and $2^h\le R$. Proving that $2^j$ itself occurs uniformly at this width remains open.

## Small real coefficients for any one middle column

Let $Q$ be any monic real polynomial of degree $D$ with nonzero constant term, and let $V$ have columns $`v_0,\ldots,v_{m-1}`$ equal to the powers of $X$ modulo $Q$ in power coordinates. We claim

~~~math
            v_i\in V[-4D/t_i,4D/t_i]^m.                              \tag{3}
~~~

For a real vector $u$ in the row space of $V$ put $`M=\max_i t_i|u_i|`$. Suppose $`M>0`$ and choose an index $i$ of maximum. Put $`h=\lceil t_i/2\rceil`$. Every interval of length $h$ containing $i$ fits in the word. The restricted matrices all have the same row space in $\mathbb R^h$ since multiplication by $X$ is invertible modulo $Q$. The squared lengths obtained by projecting the coordinate of $i$ onto these row spaces sum to at most $D$. Indeed the $h$ possible placements of $i$ run once through the diagonal of a single orthogonal projection of rank at most $D$.

On one such interval $I$ the squared length is at most $D/h$. Since $`t_l\ge t_i/2`$ for $l\in I$, Cauchy–Schwarz gives

~~~math
       |u_i|^2\le\frac D h\sum_{l\in I}|u_l|^2
                    \le \frac{4DM}{t_i^2}\|u\|_1 .
~~~

It follows that $`M\le 4D\|u\|_1`$. Apply this with $u=V^{\mathsf T}z$ for each $z\in\mathbb R^D$. The resulting inequalities bound $`|\langle z,v_i\rangle|`$ by the support function of the right side of (3) for every $i$. Convex separation proves (3).

## Initializing the rounding lattice without a measure denominator

We prove (1) in $\mathbb Z[\alpha]$ before reduction. Write $`T_F(w)`$ for the lattice of integral multiples of a monic integral polynomial $F$ fitting in $w$ sites. Determinants are Euclidean covolumes in the respective spans. Set

~~~math
       E=\ln\det T_P(m)-(m-r)H,\qquad B=r+E .
~~~

In fact $B$ can replace $`W_m`$ everywhere in the hypotheses and conclusions of (1)–(2), with absolute changes of constants. The excess of the shifts is nonnegative and nondecreasing with width, by Jensen and Parseval on each orthogonalized monic shift. The [Vandermonde calculation](../2026-12-21/covering-the-whole-relation-lattice-at-every-fixed-algebraic-unit.md#when-all-fitting-shifts-belong-to-the-minimizer), retaining the determinant of the power basis at the embeddings, gives

~~~math
       \det T_P(m)\le
          \frac{m^{r/2} e^{mH}}{\sqrt{|\mathop{\mathrm{disc}}P|}},
       \qquad
       E\le rH+\tfrac r2(\ln(m/r)+\delta_P) .
~~~

Thus $`B\ll W_m`$. The use of a fixed price in the next step keeps the required width proportional to $B$ even if $H$ is arbitrarily small.

Put $\lambda=10^{-6}$ and $`M_0=\lceil 10(r+E/(\lambda-H))\rceil`$. Take $m/B$ larger than a sufficiently large absolute constant so $`2M_0+1\le m`$. For each width $w$ from $`M_0`$ through $`2M_0`$, among sublattices $`L\subseteq T_P(w)`$ minimize

~~~math
            \ln\det L+\lambda(w-\mathop{\mathrm{rank}}L)
~~~

with greatest rank in ties. If $k$ is the codimension in $\mathbb R^w$, then

~~~math
                 (\lambda-H)(k-r)\le E .
~~~

Indeed in an integral basis ordered by distinct leading positions the successive orthogonal lengths are at least $e^H$ by Jensen and Parseval, since each leading coefficient is a nonzero integer. Compare with the whole lattice and use the monotonicity of the excess. Hence $`k\le M_0/10`$. By [nesting and equal codimensions](../2026-12-21/the-full-fitting-lattice-at-twice-the-minimum.md#widths-with-equal-codimension), the codimensions decrease weakly, so at some $`M_0\le j\lt2M_0`$ the two successive minimizing lattices are $`T_Q(j)`$ and $`T_Q(j+1)`$ for a common primitive multiple $Q$ of $P$ of degree $D=k$ and with nonzero end coefficients. Comparison with the zero lattice gives $`\ln M(Q)\le\lambda<\ln 2`$ by the same orthogonalization bound. Both endpoints are units, and we take the monic sign.

We now have $D\ll B$, $j\ll B$ and

~~~math
 \begin{aligned}
       \det U&\ge e^{-\lambda s}
          &&(U\subseteq T_Q(j)^\vee,\ \mathop{\mathrm{rank}}U=s),
       \\ \ln(\det T_Q(i+1)/\det T_Q(i))&\le\lambda
          &&(i\ge j).
 \end{aligned}                                                        \tag{4}
~~~

For the first bound test the primitive kernel of a saturated dual sublattice in the minimization. Its covolume is the original covolume times the dual sublattice determinant. Saturation only decreases determinants. Testing the lower minimizer padded by a zero at the next width gives the second bound at $j$, and shifting the preceding approximation gives it at all later widths. The first bound also persists by [projection to the previous relation span](the-doubling-cost-at-all-later-widths-and-alphabets.md#the-same-multiple-works-at-all-later-lengths).

## Prescribing bits and reducing to the square

Use $V$ from (3) for this $Q$ and take $b=2j+1$. The [integer center estimate (7)](an-oblique-cube-on-the-rank-increases-of-a-relation-lattice.md#an-integer-center-and-the-passage-to-bits) and the [prescription argument](a-binary-grid-with-arbitrary-local-bit-prescriptions.md#deleting-the-prescribed-sites) give a center $`y_Q\in\mathbb Z^D`$ for which every integral point in

~~~math
                       y_Q+V[-0.01,0.01]^m                            \tag{5}
~~~

is attained by bits with the stated prescriptions. We detail the parameter check because the extra factors of $Q$ have no imposed measure bound relative to $H$.

From (4) onward the prescription argument only needs the two lattice estimates and a sufficiently small $b/m$. Its parameter in the leverage and deletion estimates can be taken as $\lambda/2=5\cdot10^{-7}$, so two sites per interval are allowed. On each block of length between $b$ and $2b-1$, deleting the at most four prescribed sites leaves at least $1-8\cdot10^{-6}$ times the Gram matrix in positive semidefinite order. On an interval of length $b$ the retained columns still generate $\mathbb Z^D$, and the dual determinant after $f\le2$ deletions is at least $e^{-\lambda(s+f)}$ in rank $s$ by [equation (5) there](a-binary-grid-with-arbitrary-local-bit-prescriptions.md#deleting-the-prescribed-sites). Thus the shortened lattice meets the [nested covering estimate](a-binary-grid-with-arbitrary-local-bit-prescriptions.md#the-covering-estimate-after-deletion) with parameter $10^{-5}$. Its ambient sup norm covering radius in its span is at most $1.47$. The center and box in (5) have real preimages within $0.025$ of the half vector. The [block correction](a-binary-grid-with-arbitrary-local-bit-prescriptions.md#keeping-one-center-for-every-prescription) keeps the output fixed and leaves the free sites within $0.026$ of the half vector. The covering bound then gives bits since $`1.47+0.026<1.5`$.

By (3) any integral pattern satisfying $`\sum_i |a_i|/t_i\le1/(400D)`$ has image in $V[-0.01,0.01]^m$. Thus (5) gives all the words simultaneously in the sense of one center for all patterns. Reducing their images first modulo $P$ and then by $\alpha\mapsto x^2$ proves (1), since $`D\ll B\ll W_m`$. The center itself occurs by taking the zero pattern. This also proves (2).

## The necessary size of a numerator at the short width

The same quantity $`W_m`$ gives a restriction in the other direction. Suppose $r\le m\le n$ and $1\le a\le n$. Write a nonzero ratio as

~~~math
             f(x^2)=a g(x^2)\ne0
~~~

with ternary polynomials of degree below $m$. If $f$ has $h$ nonzero coefficients, then for an absolute $C$,

~~~math
 \boxed{\displaystyle
              a\le C e^{(m-1)H/r}\,\frac{\sqrt{h m W_m}}{r}.}          \tag{6}
~~~

In particular along the [small-rate inputs with degree asymptotic to the square root](from-a-ratio-of-differences-to-an-entire-digit-alphabet-at-the-square.md#the-shorter-length-and-its-converse), let $d=\deg\theta\sim\sqrt n$ and $`H_0=\ln M(\theta)`$. If the ratio $a=n$ occurs at $`m=\lceil C_*\sqrt n\ln n\rceil`$ with $h\le n^{\gamma+o(1)}$, it forces

~~~math
            H_0\ge \frac{1-\gamma/2}{2 C_*}-o(1)
                   \qquad(0\le\gamma\le 1/2).                        \tag{7}
~~~

Indeed $r\in[d/2,d]$, $`H/r=2H_0/d`$ and $`\sqrt{m W_m}/r=O_{C_*}(\ln n)`$. Thus without any sparsity condition the necessary lower bound is $`3/(8C_*)-o(1)`$, improving the direct norm bound $`1/(4C_*)-o(1)`$. With a subpolynomial number of terms it becomes $`1/(2C_*)-o(1)`$. For inputs with one short collision at a stride, the [first ratio theorem](the-first-integer-ratio-after-one-collision-at-a-stride.md#the-leading-constant) gives this last coefficient even without sparsity.

### Proof using Poisson kernels

Let $`z_i`$ be the conjugates of $\alpha$, set $`R_i=\max(1,|z_i|)`$, $`u_i=z_i/R_i^2`$ and $\rho=e^{-1/m}$. Put $`p_j=\sum_i u_i^j`$. Then

~~~math
      \sum_{j\ge1}\frac{\rho^j|p_j|^2}{j}
          =-\sum_{i,l}\ln|1-\rho u_i\overline{u_l}|\ll W_m .          \tag{8}
~~~

Indeed each diagonal term is at most $\ln(2m)$. For $i\ne l$ we use

~~~math
    |1-\rho u_i\overline{u_l}|\ge
      \rho|1-u_i\overline{u_l}|
           \ge \rho\,\frac{|z_i-z_l|}{R_iR_l}.
~~~

The first inequality follows by squaring since $`|u_i\overline{u_l}|\le1`$. In the second there is equality at opposite sides of the unit circle. On the same side use $`|1-u_i\overline{u_l}|^2-|u_i-u_l|^2=(1-|u_i|^2)(1-|u_l|^2)\ge0`$. Summation bounds the left side of (8) by

~~~math
  r\ln(2m)-\ln|\mathop{\mathrm{disc}} P|+
                        2(r-1)H+r(r-1)/m\ll W_m .
~~~

Use normalized measure on the circle. The sum $K$ of the Poisson kernels centered at the points $`\rho u_i`$ has squared $L^2$ norm

~~~math
       \|K\|_2^2=r^2+2\sum_{j\ge1}\rho^{2j}|p_j|^2\ll m W_m
~~~

by (8) and $j\rho^j\le m$. Put $`f^*(X)=X^{m-1}f(1/X)`$. The two polynomials $f(X/\rho)$ and $`f^*(X/\rho)`$ have $L^2$ norms at most $\mathrm e\sqrt h$. For $`|z_i|\le1`$ apply Poisson averaging to the first polynomial at $`\rho u_i`$. For $`|z_i|>1`$ use the second one, since $`u_i=1/\bar z_i`$ and the coefficients are real. Taking absolute values and applying Cauchy–Schwarz gives

~~~math
             \sum_i \frac{|f(z_i)|}{R_i^{m-1}}
                         \le 2\mathrm e\sqrt h\,\|K\|_2.
~~~

The modular equality lifts because a nonzero difference would have log absolute norm at most $`(m-1)H+r\ln((1+n)m)<\ln p`$. Thus $`\prod_i |f(z_i)|\ge a^r`$ by integrality and nonvanishing of $g(\alpha)$. The arithmetic-geometric mean inequality proves (6).
