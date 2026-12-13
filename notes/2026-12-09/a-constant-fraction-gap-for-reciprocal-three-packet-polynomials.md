# A constant-fraction gap for reciprocal three-packet polynomials

Let $D,W\ge1$ be integers. Let $U\in\mathbb Z[T]$ have degree $a\le W$, constant coefficient one, unit leading coefficient, and all its roots on the unit circle. Include $U=1$. Write $U^*(T)=T^aU(1/T)=\eta U(T)$ with $\eta=\pm1$. Let $B\in\mathbb Z[T^{\pm1}]$ have support in $[-W,a+W]$ and satisfy $T^aB(1/T)=\xi B(T)$, $\xi=\pm1$. Put

$$F(T)=U(T)+T^D B(T)+\xi T^{2D}U^*(T).$$

If $U$ has at most $l$ terms, there exists $c_l>0$ such that for $W\le c_lD$ and sufficiently large $D$ depending only on $l$,

$$m(F)>0\quad\Longrightarrow\quad m(F)\ge c_*. \tag{1}$$

Here $m$ is logarithmic Mahler measure and $c_*>0$ is absolute. In particular this covers $1+T^D B(T)+T^{2D}$ with any symmetric integral middle packet. The zero-measure alternative is necessary, for instance when $B=T^j+T^{-j}$. All middle coefficients, the factorization of $F$, and the number of expanding pairs may vary.

## Fiber average and two blocks of power sums

Set $R=B/U$ and $\delta=\xi\eta$. On the circle $\overline R=\delta R$, away from the poles. Thus $R$ is real if $\delta=1$ and purely imaginary if $\delta=-1$. The quadratic $1+YR+\delta Y^2$ has reciprocal root moduli, and its larger root has log modulus $g=\operatorname{arcosh}(\max(1,|R|/2))$, using $Y=iZ$ if $\delta=-1$. Jensen in $Y$ and $m(U)=0$ show that $m(U+YB+\xi Y^2U^*)=\int g$. All integrals on a circle use Haar probability. Each factor of zero $Y$-width divides $U$ up to a Laurent unit. Each extended cyclotomic factor of positive $Y$-width specializes to a monomial times a polynomial of measure one when $3W<D$, since distinct exponents in its support remain distinct under $(i,j)\mapsto i+Dj$. Indeed widths add under Laurent multiplication and the total $T$-width is at most $3W$. Thus $m(F)>0$ forces a positive-measure irreducible factor of $Y$-degree at most two. The earlier Frobenius resultant at prime 11 gives

$$\int g\ge b_0=\ln(11/4)/12,\qquad \int\ln^+(|R|/2)=\int\ln\cosh g\ge\gamma=\ln\cosh(b_0)>0. \tag{2}$$

The last inequality uses convexity. The fiber integrals are finite even at zeros of $U$. [Partial-degree Frobenius gap and cyclotomic exception](../../solved-conjectures/research/lehmer-mahler-measure/a-mahler-gap-for-growing-blocks-in-arbitrary-reciprocal-signatures.md#a-frobenius-resultant-in-the-variable-of-bounded-degree)

Let $s_j,u_j$ be the power sums of the roots of $F,U$ respectively, counted with multiplicity. The root multisets are invariant under inversion and conjugation, making both sums even in $j$ and real. Their difference at zero is $2D$. For $0<j<2(D-W)$, the formal logarithm at the origin gives

$$s_j-u_j=-j[T^{j-D}]R(T). \tag{3}$$

In fact $-j[T^j]\log(F/U)$ is the difference of the inverse power sums. In $F/U=1+T^DR+\delta T^{2D}$ the perturbation starts at degree $D-W$, so its square does not enter the stated range. In particular $s_j-u_j=0$ for $0<j<D-W$.

Set $n=D-2W$ and $J=[0,n)\cup(D+[0,n))$. Let $C=(R+TR'/D)/2$ and $A=([T^{i-j}]C)_{0\le i,j<n}$, taking the Laurent expansion at zero. By (3) the matrix $M=((s_{i-j}-u_{i-j})/(2D))_{i,j\in J}$ has diagonal blocks $I_n$ and off-diagonal blocks $-A,-A^*$. Hence $\ln\det(I+(-M)_+)=\sum_i\ln^+\sigma_i(A)$. Almost everywhere on the circle $TR'=\partial_\theta R(e^{i\theta})/i$ is perpendicular to $R$, because $R$ takes values on a fixed real or imaginary line. Therefore $|C|\ge|R|/2$.

A unit-circle root of $F$ contributes a positive rank-one matrix to the unnormalized power-sum form. An expanding root $e^{h+i\theta}$ and its reciprocal conjugate contribute $2vv^*-2ww^*$, where $v_j=e^{ij\theta}\cosh((j-D)h)$ and $w_j=e^{ij\theta}\sinh((j-D)h)$. This is the hyperbolic cosine difference identity. Each subtracted root of $U$ supplies a negative rank-one matrix whose generating vector has squared norm $2n$. Consequently $-M$ is bounded above by the sum of the indicated negative-direction costs with positive signs and normalization $1/(2D)$. Eigenvalue monotonicity bounds $\det(I+(-M)_+)$ by the determinant after adding that positive sum to the identity. Each rank-one addition multiplies the determinant by at most one plus its trace. Since $|j-D|\le D$ and $n\le D$, each expanding pair costs at most $\ln(1+2\sinh^2(Dh))\le2Dh$, and each root of $U$ costs at most $\ln2$. This proves

$$\sum_i\ln^+\sigma_i(A)\le 2D\,m(F)+a\ln2. \tag{4}$$

## Passing the middle packet through the finite matrix

Fix $r\ge1$, put $H=U^{2r}$, and assume $m_0=n-6rW>0$. Form the $n$-by-$m_0$ matrix $X$ of coefficient columns of $T^jH$ for $3rW\le j<3rW+m_0$. For $0\le v\le r$, the Laurent polynomial $HC^v$ has support in $[-rW,3rW]$: the quotient rule expresses $2C$ with denominator $U^2$ and numerator supported in $[-W,W+2a]$. Thus all intermediate $T^jHC^v$ stay on the $n$ positions. Applying $A^r$ to $X$ gives exactly the coefficient columns of $T^j HC^r$, without edge truncation.

Write $G_m(H)$ for the ordinary Gram matrix of $m$ consecutive full translates of $H$. The squared volume of $X$ is $\det G_{m_0}(H)$. After appending $A^rX$ below $X$, the squared volume is at least $\exp[m_0\int\ln(1+|C|^{2r})]$. Indeed each orthogonal residual of the paired columns has a monic multiplier in the shift variable. Parseval and Jensen give a squared norm at least the geometric mean of $|H|^2(1+|C|^{2r})$, using the multiplier's nonnegative logarithmic measure and $m(H)=0$. The volume ratio squared is at most $\det(I+(A^r)^*A^r)$, since all eigenvalues of the latter positive matrix are at least one. Exterior-power submultiplicativity gives $\prod_i\max(1,\sigma_i(A^r))\le[\prod_i\max(1,\sigma_i(A))]^r$. By (2), (4) and $\ln(1+x^{2r})\ge2r\ln^+x$,

$$2D\,m(F)+a\ln2\ge m_0\gamma-\frac{n\ln2+\ln\det G_{m_0}(U^{2r})}{2r}. \tag{5}$$

For $U=1$ this Gram determinant is one.

## Cyclotomic end packets

First suppose $U=\prod_{h=1}^b(1-T^{a_h})$ with $a_h\ge1$ and $b\ge1$. Heine's integral formula and Hölder give

$$\ln\det G_m(U^{2r})\le b^{-1}\sum_h\ln\det G_m((1-T^{a_h})^{2rb}).$$

Indeed the left determinant is the expectation of $\prod_{i=1}^m|U(z_i)|^{4r}$ with probability density $\prod_{i<j}|z_i-z_j|^2/m!$ on $m$ circle points with Haar measure. The formula follows by expanding and integrating the two Vandermonde determinants. Hölder uses that same measure for all factors.

For a single stride $a_h$, the matrix splits by residues modulo $a_h$ with at most $1+m/a_h$ translates per class after decimation. For fixed integer $v\ge1$, $\ln\det G_t((1-T)^v)\le C_v\ln(2+t)$. Indeed pad its full convolution matrix to the $(t+v)$-square truncated unit lower triangular convolution by $(1-T)^v$. The original matrix consists of its first $t$ columns. Complementary minors express each maximal minor as a $v$-minor of the inverse, whose entries have absolute value at most $\binom{t+2v}{v}$ by the series for $(1-T)^{-v}$. Cauchy–Binet sums squares over $\binom{t+v}{v}$ choices. Hence

$$\ln\det G_m(U^{2r})\le C_{b,r}W\ln(2+m/W) \tag{6}$$

since each $a_h\le a\le W$ and $u\ln(2+m/u)$ is increasing.

For general $U$ all its roots are roots of unity by Kronecker. If it has $l\ge2$ terms with support indices $e_1,\ldots,e_l$, put $M_l=\prod_{p\le l}p$ over primes. At any root a minimal vanishing subsum has two different terms, so $T^{M_l(e_i-e_j)}=1$ there for some pair by Mann's theorem. No nonzero root can have multiplicity $l$ or larger, by the invertible Vandermonde on the $e_i$ furnished by the first $l$ Euler derivatives. Consequently $U$ divides the product $V$ of all binomials $1-T^{M_l|e_i-e_j|}$, $i<j$, each repeated $l-1$ times. Division is integral, the number of factors is bounded in terms of $l$, and $\deg V\le C_la$. [Mann's theorem on rational relations between roots of unity](https://doi.org/10.1112/S0025579300005210)

Put $K=V/U$, so $K(0)=1$, $m(K)=0$, and $K^*=\pm K$. Multiplying $F$ by $K$ gives the same three-packet form with outer polynomial $V$, middle polynomial $KB$, and $\xi$ multiplied by the reciprocal sign of $K$. Its measure is unchanged. The new middle polynomial has support in $[-W,\deg V+W]$. Work with $W'=\max(W,\deg V)\le C'_lW$ so that the outer degree also obeys the width restriction. If $U=1$, take $W'=W$ directly. Apply (5)–(6) with these new parameters. Choose fixed $r$ with $\ln2/(2r)\le\gamma/8$. Then $m_0/D\ge1-(2+6r)W'/D$ tends uniformly to one as $W'/D$ tends to zero, and $W'\ln(2+D/W')/D$ tends uniformly to zero. Formula (5) gives $m(F)\ge\gamma/8$ once $W/D$ is bounded by a sufficiently small constant depending only on $l$. This proves (1).

## The prescribed Newton sums

Let $P$ be monic reciprocal of degree $2D$ with power sums $s_j=1-(-1)^j$ for $1\le j<D-k$. The archived Newton identity is $(T+1)P=(T-1)(T^{2D}-1)+T^D B(T)$, where $B(T)=(T+1)T^{-k}A_0(T)$ with $\deg A_0\le2k$. This is the case $U=1-T$, $a=1$, $\xi=1$, $W=\max(1,k)$. For all sufficiently large $D$, an absolute $c>0$ therefore gives

$$k\le cD,\quad m(P)>0\quad\Longrightarrow\quad m(P)\ge\tfrac18\ln\cosh\big(\ln(11/4)/12\big).$$

The earlier $D/\ln D$ range retains a larger explicit measure constant at that smaller width. [Newton identity](../../solved-conjectures/research/lehmer-mahler-measure/a-mahler-gap-for-growing-blocks-in-arbitrary-reciprocal-signatures.md#applying-the-transfer-to-the-prescribed-newton-sums) · [Earlier packet-width bound](how-wide-the-packets-of-a-small-mahler-irreducible-can-be.md)
