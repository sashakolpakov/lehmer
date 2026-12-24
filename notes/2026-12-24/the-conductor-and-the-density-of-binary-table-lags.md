# The conductor and the density of binary table lags

## Restrictions at every lag

Use the [binary table](one-binary-table-for-all-blocks-of-a-prime-cycle.md#a-question-about-integer-polynomials) with $q\ge2$, $k\ge1$, $t=4k+1$ and $m=qt$. Fix a nontorsion algebraic unit $\alpha$ of degree $d$, with log Mahler measure $H$. Set

~~~math
 \begin{gathered}
      \beta=\alpha^{2q},\qquad \theta=\alpha^{qk}(\beta^k-1),\qquad
      O=\mathbb Z[\alpha],\qquad O'=\mathbb Z[\beta],
      \\ A_j(z)=\sum_{i=0}^{j-1}\{0,z^i\}.
 \end{gathered}
~~~

Call $k$ admissible if for some $y$ we have

~~~math
                     y+\theta A_m(\alpha)\subseteq A_t(\beta).
~~~

Equivalently some table has common root $\alpha$. Choosing a representation for each input gives the table, and the output at zero gives the center $y$.

**Necessary conditions.** An admissible $k$ requires $d\le t$ and $\mathbb Q(\beta)=\mathbb Q(\alpha)$. In that case put

~~~math
 \begin{aligned}
      I&=[O:O'],\qquad \mathfrak f=\{w\in O:w O\subseteq O'\},
      \\ E&=\text{order of multiplication by }\beta
                                \text{ on the additive group }O/O'.
 \end{aligned}
~~~

Take order one on the trivial group. If $`d_0`$ is the number of conjugates of modulus one, then

~~~math
 \boxed{\begin{aligned}
       E&\mid k,\qquad I^2\mid |N_{\mathbb Q(\alpha)/\mathbb Q}(\theta)|,
       \qquad |z^{2qk}-1|\le1/q\quad(|z|=1),
       \\ mH&\ge d\ln q+2\ln I,
       \\ 2qkH&\ge d_0\ln q+2\ln I-(d-d_0)\ln 2.
 \end{aligned}}                                                       \tag{1}
~~~

Here $z$ ranges over conjugates of $\alpha$. We also have the period bounds

~~~math
            E\le I,\qquad E\le4\mathrm e\sqrt I
                     \quad\text{if }\alpha^{-1}\text{ is conjugate to }\alpha,
                                                                         \tag{2}
~~~

where $\mathrm e=\exp(1)$. The second bound exploits the inversion symmetry on the whole finite group.

## The conductor and the two norm bounds

Subtract the output at zero from each singleton output. Then $\theta\alpha^i$ for $`0\le i<m`$ lie in the integer span of $1,\ldots,\beta^{t-1}$. The first two give field equality by division. Dimension gives $`\min(d,m)\le t<m`$, so $d\le t$. Thus $\theta O\subseteq O'$. Since $\alpha$ is a unit of $O$, this last condition is equivalent to $\beta^k-1\in\mathfrak f$, or to $E\mid k$.

Write $`P_z`$ for the monic minimal polynomial of $z$. In the common field we have

~~~math
        \mathfrak f=\frac{P_\beta'(\beta)}{P_\alpha'(\alpha)}\,O,
                      \qquad [O:\mathfrak f]=I^2 .                   \tag{3}
~~~

Indeed the trace dual of a power order $\mathbb Z[z]$ is $`\mathbb Z[z]/P_z'(z)`$, meaning scalar division. Lagrange interpolation gives $`\mathop{\mathrm{Tr}}(g(z)/P_z'(z))`$ equal to the coefficient of degree $d-1$ in the remainder of $g$ modulo $`P_z`$. Pairing the powers by this coefficient gives a unimodular matrix with ones on the antidiagonal and zeros before it. For a field element $w$, the condition $wO\subseteq O'$ is equivalent by trace duality to $w(O')^\vee\subseteq O^\vee$. Since $O'\subseteq O$ contains one, this is precisely membership in the right side of (3). The absolute norm of the generator is the absolute discriminant ratio, equal to $I^2$ by change of basis. This proves (3) and the norm divisibility.

In the embedding sending $\alpha$ to $z$, take widths of the two sets in all real projection directions in the complex plane. Integrate over directions. Widths add under Minkowski addition and the integral for a single binary choice is proportional to its length. Writing $`u=|z|`$, we obtain

~~~math
       |z^{qk}(z^{2qk}-1)|\le
             \frac{\sum_{j\lt t}u^{2qj}}{\sum_{i\lt m}u^i}
             =\frac{1+u^m}{\sum_{i<2q}u^i}.
~~~

This gives the neutral bound. On multiplying over all conjugates, the numerators give at most $2^d e^{mH}$, while the denominators give at least $(2q)^d$ by the arithmetic-geometric mean inequality and the unit norm. This proves the first measure bound. Alternatively multiply the neutral bounds and use $`|z^{2qk}-1|\le 2\max(1,u)^{2qk}`$ elsewhere. Since $\alpha^{qk}$ has unit norm in absolute value, this proves the last inequality of (1).

## Automorphism orders with inversion symmetry

We prove (2) for an automorphism $\varphi$ of a finite abelian group of order $I$. The second bound assumes $\varphi$ is conjugate to $\varphi^{-1}$ by a group automorphism, as holds here via the field automorphism sending $\alpha$ to its inverse. Both orders $O,O'$ are preserved because their generators are units.

Work on a nontrivial $p$-primary part $G$. Let $e\ge f$ be the largest two exponents of its cyclic factors of orders $p^i$, taking $f=0$ for a cyclic group. Set $`a=\log_p|G|`$, $`r=\dim_{\mathbb F_p}(G/pG)`$ and $A=\varphi\bmod pG$. We use the fact that an automorphism acting trivially modulo $pG$ has order dividing $p^{e-1}$. Indeed if its difference from the identity maps into $p^jG$, $j\ge1$, the binomial expansion for the $`p`$th power improves this to $p^{j+1}G$.

Without symmetry the order of $A$ is at most $p^r$. For each irreducible power block of dimension $uv$ with irreducible degree $u$ and multiplicity $v$, the order divides $`(p^u-1)p^{\lceil\log_p v\rceil}\le p^{uv}`$ by the Jordan form. Multiply these bounds and lift. Since $a\ge r+e-1$, the product over all primes proves the first part of (2).

Now assume the inversion symmetry. The eigenvalues of $A$ occur with reciprocal partners of the same Jordan types. Group the distinct eigenvalues other than $1,-1$ into Frobenius orbits together with their inverses. Each group uses $2s$ distinct eigenvalues for some $s\ge1$. Their orders divide $p^s-1$ if there are two orbits of size $s$, or $p^s+1$ if inversion acts inside a single orbit. In the latter case inversion acts by the unique involution on the cyclic orbit, the $`s`$th Frobenius power.

Let $`b_p`$ be the sum of these $s$ and put $`R=r-2b_p`$. Take $M$ to be the least common multiple of $2$ and all these numbers $p^s\pm1$ at all primes. Then

~~~math
                       M\le 2\mathrm e\prod_p p^{b_p}.               \tag{4}
~~~

Indeed at odd $p$ each factor is even and increases the current multiple by at most $(p^s+1)/2\le p^s$. At $2$ each plus factor is needed at most once per $s$, so the extra ratio is at most $`\prod_{s\ge1}(1+2^{-s})\le\mathrm e`$.

Write $D=\varphi^M-\mathrm{Id}$ on $G$ and $l$ for the largest Jordan block size of $A$. We have $D^lG\subseteq pG$. A block at $1$ or $-1$ uses its full length in $R$, and any other block of length $l$ uses at least $2(l-1)$ dimensions in $R$ in addition to the distinct eigenvalues. We claim that $\varphi^M$ on $G$ has order dividing $`p^{\lfloor a/2\rfloor-b_p+\epsilon_p}`$, where $`\epsilon_p=1`$ at $p=2$ and zero otherwise.

If $e=f$, we have $a\ge 2(e-1)+r$. The order divides $`p^{e-1+\lceil\log_p l\rceil}`$ by lifting. Here $l\le\max(1,R)$ by the block count, and $`\lceil\log_p l\rceil\le\lfloor R/2\rfloor+\epsilon_p`$, since $3^{\lfloor R/2\rfloor}\ge R$ and $2^{1+\lfloor R/2\rfloor}\ge R$. This proves the claim in this case.

If $e>f$, the characteristic subgroup $p^fG$ is cyclic of positive order. On it $\varphi$ equals its inverse since automorphisms of a cyclic group commute. Thus $D$ kills $p^fG$, and $DG$ is annihilated by $p^f$. There is a special eigenvalue $1$ or $-1$ on $G/pG$, since it maps equivariantly onto $p^fG/p^{f+1}G$. Hence $R\ge1$ and $l\le R$. For every $j\ge1$,

~~~math
               D^jG\subseteq p^{\lfloor(j-1)/R\rfloor}DG .
~~~

Expand $(\mathrm{Id}+D)^{p^v}$ with $`v=f+\lfloor(R-1)/2\rfloor+\epsilon_p`$. Each nonconstant term vanishes since
$`\mathop{\mathrm{ord}}_p\binom{p^v}{j}\ge v-\mathop{\mathrm{ord}}_p j`$ for $1\le j\le p^v$ and

~~~math
       \mathop{\mathrm{ord}}_p j\le
                  \lfloor(j-1)/R\rfloor+\lfloor(R-1)/2\rfloor+\epsilon_p.
~~~

For the last inequality put $`u=\mathop{\mathrm{ord}}_p j`$. When $p$ is odd and $u\ge1$, use $j-1\ge3^u-1\ge2u^2\ge R(u-\lfloor(R-1)/2\rfloor)$, the last bound following from $\lfloor(R-1)/2\rfloor\ge R/2-1$. At $2$ use $j-1\ge2^u-1\ge u^2/2\ge R(u-\lfloor(R-1)/2\rfloor-1)$. The case $u=0$ is immediate. Since $a\ge 2f+r-1$, this proves the claim.

Multiplying (4) by the bounds for the orders after raising to $M$ proves $E\le4\mathrm e\sqrt I$.

## Which lags suffice at a fixed source

Assume now field equality and $h=2qH$ sufficiently small. If there are no neutral conjugates, **all sufficiently large multiples of $E$ are admissible**. Otherwise choose one neutral conjugate $`z_i`$ from each pair, $`1\le i\le s=d_0/2`$, and set

~~~math
       \zeta=(z_1,\ldots,z_s),\qquad
       U=\overline{\{\zeta^j:j\in\mathbb Z\}},\qquad
       U'=\overline{\{\zeta^{2qj}:j\in\mathbb Z\}} .
~~~

These are subgroups of the product of unit circles. Take $k$ a sufficiently large multiple of $E$ and put $`a_k=\max_i|z_i^{2qk}-1|`$. For absolute $c,C>0$, each of the following suffices for admissibility under its indicated hypothesis,

~~~math
 \begin{aligned}
      a_k &\le c/q &&(U'=U),
      \\ a_k &\le (1-Ch^{1/3})/q &&(U\text{ is the full torus}).
 \end{aligned} \tag{5}
~~~

The first hypothesis holds in particular for connected $U$ by surjectivity of the power map on a torus. Starting lengths in this section may depend on the unit and $q$.

Use real embedding coordinates, with one complex plane per complex pair. Let $`T_t`$ scale each contracting coordinate by one, each expanding coordinate by $(z^{2q})^{1-t}$, and each neutral coordinate by $1/t$. Write

~~~math
  Z_t=\sum_{0\le j\lt t}[-\beta^j/2,\beta^j/2],\qquad
  X_k=\theta\sum_{0\le i\lt m}[-\alpha^i/2,\alpha^i/2]
~~~

for the centered convex hulls, interpreted in these coordinates. Before scaling, the [one-color rounding argument (9)–(10)](the-sharp-cost-of-partitioning-the-powers-of-a-unit.md#rounding-and-counting) at $\beta$ gives

~~~math
      O'\cap(\mu_t+\rho Z_t^*)\subseteq A_t(\beta),\qquad
      \mu_t=\tfrac12\sum_{0\le j\lt t}\beta^j,\qquad
      \rho=1-4.5(3h)^{1/3},
~~~

where $`Z_t^*`$ omits a fixed-length block in the middle half of $`Z_t`$. Indeed take one copy and omit the small central summand of the included body there.

The scaled bodies $`T_t Z_t^*`$ converge in support functions uniformly on unit vectors to a product $`K_-\times K_+\times W`$. The first two bodies use the infinite sums of centered segments at the contracting powers and inverse expanding powers of $\beta$ respectively, starting at exponent zero. They contain balls around zero in their respective spaces by Vandermonde independence. The neutral body has support function

~~~math
    h_W(v)=\tfrac12\int_{U'}|F_v(w)|\,dw,\qquad
              F_v(w)=\sum_{i=1}^s\Re(v_iw_i)
~~~

with Haar probability. It contains a ball as well, since the coordinate characters and their inverses on $U'$ are distinct by field equality, so $`\int F_v^2=\sum_i|v_i|^2/2`$. These assertions follow by first taking finitely many columns at each end, with the remaining contributions in the two nonneutral blocks uniformly small by geometric summation. Removing finitely many columns changes the neutral support by $o(1)$. For the neutral average use equidistribution of the powers on their closed group, obtained by summing characters and approximating continuous functions by trigonometric polynomials. Convergence is uniform on bounded coefficient sets by a finite net and uniform Lipschitz bounds. Empty blocks are omitted.

The nonneutral components of $`T_t X_k`$ shrink to zero, since the powers contributing are between $qk$ and $3qk+m-1$, at distance tending to infinity from both zero and $2q(t-1)$. Its support in a neutral direction $v$ is

~~~math
       \frac q2\int_U
             \left|\sum_i\Re\big(v_i z_i^{qk}(z_i^{2qk}-1)w_i\big)\right|
                         \,dw+o(1),                                  \tag{6}
~~~

uniformly for bounded $v$ by the same argument. When $U$ is the full torus, (6) is at most $`q a_k h_W(v)+o(1)`$. Indeed the integral is invariant under independent rotations and nondecreasing in each coefficient modulus by convexity and evenness. This proves the required strict margin in the second line of (5) for $C$ sufficiently large.

For the first line we give a dimension-independent bound on (6). Assume $U'=U$ and write $`a=a_k<1/4`$. Translation by $\zeta^{qk}$ preserves Haar measure. On $`F_v`$ the operator of translation by $\zeta^{2qk}$ minus the identity has $L^1$ norm at most $`C_1 a`$ times the $L^1$ norm of $`F_v`$. To see this take a fixed smooth cutoff $\psi$ equal to one on $[-2,2]$ and supported in $[-3,3]$. On $-\pi\le u\le\pi$ form

~~~math
       (e^{\mathrm i u}-1)\psi(u/a)
                  =\sum_{j\in\mathbb Z} c_j e^{\mathrm i j u}.
~~~

Here $`|c_j|\ll a^2`$ and $`|c_j|\ll 1/j^2`$ for $j\ne0$ by two integrations by parts, since the second derivative has bounded integral in absolute value. Hence $`\sum |c_j|\ll a`$. On the characters occurring in $`F_v`$ the translation eigenvalues have arguments of absolute value at most $2a$. Thus on this function the difference operator equals the sum of the $`j`$th translation powers with coefficients $`c_j`$. This proves the norm estimate by the triangle inequality. It gives the strict margin in (5) when $c$ is small.

In all cases $`T_t X_k`$ therefore fits inside $`\rho T_t Z_t^*`$ with a fixed positive margin in every unit direction for all sufficiently large admissibility candidates in (5), also unconditionally on angles when there is no neutral part. This uses the ball in the limiting product and uniform convergence. The lattice $`T_tO'`$ has a cell of diameter $o(1)$ using the basis $\beta^{\lfloor t/2\rfloor+i}$ for $`0\le i<d`$. Choose $y\in O'$ so that after scaling, $`y+\frac12\theta\sum_{i<m}\alpha^i`$ differs from $`\mu_t`$ by $o(1)$. Since $E\mid k$ gives $\theta O\subseteq O'$, the entire translated input now consists of integral points of the included body. This proves sufficiency.

## The density for a Salem number

Suppose $\alpha$ is a Salem number. Its conjugates off the unit circle are $\alpha,\alpha^{-1}$ alone. No two distinct conjugates have torsion quotient, since an automorphism sending the first to $\alpha$ would give another conjugate of that modulus. Thus all positive powers preserve degree. Moreover the representatives $`z_1,\ldots,z_s`$ are multiplicatively independent even modulo roots of unity. In any proposed relation send a factor with nonzero exponent to $\alpha$ by a Galois automorphism. None of the other representatives can go to $\alpha^{-1}$, since its preimage is the omitted inverse. Absolute values give a contradiction. Thus $U$ is the full torus and the powers of $\zeta^{2qE}$ are equidistributed there.

Write $\underline D,\overline D$ for the lower and upper natural densities of admissible positive $k$, and put $w(v)=2\arcsin(v/2)/\pi$. For $h=2qH$ sufficiently small, (1) and (5) give

~~~math
 \boxed{\displaystyle
    \frac{w(1/q)^s}{E}\,\exp(-O(dh^{1/3}))
       \le\frac{w((1-Ch^{1/3})/q)^s}{E}
       \le\underline D\le\overline D\le\frac{w(1/q)^s}{E}.}          \tag{7}
~~~

Indeed the arc $`|z-1|\le v`$ has normalized length $w(v)$, and the logarithmic derivative $vw'(v)/w(v)$ is bounded for $`0<v\le1/2`$. This is an estimate of both densities on the logarithmic scale. It does not require the existence of their common limit. Even for a fixed stride, long gaps between admissible tables can therefore be consistent with the necessary conditions. Neither the period bound nor (7) excludes all noncyclotomic factors at a fixed stride.
