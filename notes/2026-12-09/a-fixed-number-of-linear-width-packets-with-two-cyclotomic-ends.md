# A fixed number of linear-width packets with two cyclotomic ends

Let $q,\ell\ge1$ be fixed and write $m$ for logarithmic Mahler measure. Let
\[
 L(T,Y)=\sum_{j=0}^q B_j(T)Y^j,\qquad F(T)=L(T,T^D),
 \qquad B_j\in\mathbb Z[T^{\pm1}],\quad {\rm supp}\,B_j\subset[-W,W].
\]
Both nonzero end rows are, up to a signed Laurent monomial, products of cyclotomic polynomials, each with at most $\ell$ nonzero coefficients **in its expanded row**. There is no coefficient or term bound on the middle rows. There are $\eta_{q,\ell}>0$ and $c_q>0$ such that
\[
 W\le\eta_{q,\ell}D\quad\Longrightarrow\quad m(F)\ge c_q m(L).
 \tag{1}
\]
In particular $m(F)>0$ gives $m(F)\ge c'_q>0$ in this range. The conclusion concerns the measure of the entire specialization. A noncyclotomic irreducible specialization times cyclotomic cofactors inherits the same gap. For $W=0$ the equality $m(F)=m(L)$ follows from dilation on the circle.

## Bringing different ends to a common denominator

Write the two rows as $\pm T^{b_0}U_0$ and $\pm T^{b_q}U_q$, with $U_i(0)=1$, $a_i=\deg U_i$. Thus $U_i^*=\pm U_i$. Set $t=b_q+a_q-b_0$ and replace $L$ by
\[
 \pm T^tY^q L(T,Y)L(T^{-1},Y^{-1}).
\]
Choose the sign so that its bottom row is $U=U_0U_q$ with constant term one. Its top row is $\pm T^\nu U$, where $\nu=2(b_q-b_0)+a_q-a_0$. Its specialization is reciprocal up to sign, has unit constant and leading coefficients, and its two measures (before and after specialization) are twice the original ones. Indeed for $D>2W$ the outermost exponents really come from the two end rows. The new $Y$-degree is $Q=2q$, its rows lie in $[-4W,4W]$, and $U$ has at most $\ell^2$ terms.

We may further arrange that $U$ is a product of a bounded number of binomials $1-T^h$ of total degree $O_\ell(W)$. Here is the padding argument. If a unit-circle polynomial $U$ has $s\ge2$ terms at exponents $e_1,\ldots,e_s$, a minimal subsum vanishing at a root of unity gives, by Mann's theorem, a pair $i\ne j$ with order dividing $|e_i-e_j|\prod_{p\le s}p$. The first $s$ Euler derivatives and the Vandermonde on the distinct exponents show that multiplicity is at most $s-1$. Thus $U$ divides the product $V$ of all such binomials, each repeated $s-1$ times. Multiply every row by $V/U$, an integral reciprocal-up-to-sign polynomial of measure zero. The new bottom row is $V$, the top is $\pm T^\nu V$, and the specialization remains reciprocal up to sign. Take $V=1$ if $U=1$. Retain the letters $L,F$ for the padded symmetrization, write $w=O_\ell(W)$ for an integer with every row supported in $[-w,w]$ and $|\nu|\le w$, and set $a=\deg V$. [Mann's theorem](https://doi.org/10.1112/S0025579300005210)

## The positive component of the torus measure

A factor of the original $L$ depending only on $T$ divides its end rows in the Laurent ring, hence has measure zero. The Amoroso–Zannier partial-degree gap gives $\delta_q>0$ for each positive-measure mixed irreducible factor, since its $Y$-width is at most $q$. A positive-measure factor only in $Y$ has the bounded-degree gap. All integral Laurent factors have nonnegative measure. Thus for the original $L$ either $m(L)=0$ or $m(L)\ge\delta_q$. In the first alternative multivariate Kronecker factors are monomials and cyclotomics of Laurent monomials. None of the latter can specialize to a nonunit integer or zero: a nonconstant Laurent monomial direction $(b,c)$ appearing in such a factor has $|b|\le2W$ by additivity of $T$-widths, and $b+Dc\ne0$ for $D>2W$. Therefore $m(F)>0$ requires the positive component. If $m(L)=0$, (1) already holds. Below work on the positive component, so after symmetrization $m(L)\ge2\delta_q$. [Amoroso–Zannier, Corollary 1.2 bis](https://www.numdam.org/item/ASNSP_2000_4_29_3_711_0.pdf#page=17)

## A large weighted fiber trace with poles on the circle

Write $L/V=\prod_{i=1}^u(1-\lambda_iY)^{e_i}$ generically, with distinct inverse roots. Their product with multiplicities equals a signed monomial in $T$. Put $s(T)=\sum e_i\ln^+|\lambda_i|$ and $p_b=\sum e_i\lambda_i^b$. Then $\int s=m(L)$ by Jensen and $m(V)=0$. With circle Haar probability, for $D\ge8w$ and any integer $l\ge1$, some $l\le k<l+Q$ satisfies
\[
 r_b=p_b+\frac{Tp_b'}{bD},\qquad
 \int\ln^+\left|\frac{r_k}{Q}\right|\ge
 \frac{l}{Q^2}m(L)-C_Q(1+m(L)).
 \tag{2}
\]
We give the denominator details that extend the [unit-end weighted power-sum proof](fixed-numbers-of-separated-coefficient-blocks-at-linear-width.md#weighted-power-sums-of-the-fibers). Take the distinct irreducible factors of $Z^Q L(T,1/Z)$ of positive $Z$-degree, once each, over the integral Laurent ring, to form $S_0$. A Laurent shift makes its coefficients ordinary polynomials of degree at most $2w$ by additivity of $T$-width. Both its leading and constant $Z$-coefficients divide signed Laurent monomials times $V$ and have measure zero. Divide by the leading coefficient to form the monic squarefree $S$. Each coefficient is a ratio of two polynomials of degree at most $2w$. For each nonzero coefficient $b(T)$,
$\int\ln^+|Tb'/(Db)|=O(1)$ by applying the unit-end note's circle logarithmic derivative estimate to numerator and denominator separately. Also $\ln^+|b|\le Q\ln2+s(T)$ by the elementary symmetric formulas.

The discriminant $\Delta=\prod_{i<j}(\lambda_i-\lambda_j)^2$ has an integral numerator and a denominator of measure zero with no zeros off $\{0\}\cup\{|T|=1\}$, by the polynomial discriminant formula. Thus $m(\Delta)\ge0$, while $\int\ln^+|\Delta|\le C_Q(1+m(L))$ by the root product. These inequalities also bound $\int\sum_{i<j}\ln^-|\lambda_i-\lambda_j|$ by the same quantity. Since the full root product has modulus one, $\sum_i\ln^-|\lambda_i|\le s(T)$. The implicit formula $w_i=1+T\lambda_i'/(D\lambda_i)=1-TS_T/(D\lambda_i S_Z)$ now gives $\int\sum_i\ln^+|w_i|\le C_Q(1+m(L))$: bound differentiated coefficients by the two coefficient estimates above and use $S_Z(T,\lambda_i)=\prod_{j\ne i}(\lambda_i-\lambda_j)$.

The symmetric product $R=\prod_i w_i$ is rational. At $0<|T|<1$ all coefficients of $S$ are holomorphic and its constant term is nonvanishing. The product of the implicit-formula numerators is holomorphic there (it is symmetric in the roots), so the pole divisor of $R$ there is bounded by the zero divisor of $\Delta$. Its total Jensen pole cost is at most $m(\Delta)$: the numerator of $\Delta$ after removal of its $T$-power has a nonzero integer constant term and the denominator has measure zero. At $T=0$ the Puiseux orders $\nu_i$ have $|\nu_i|\le2w$, by comparing two least-order terms of $S_0(T,\lambda_i)=0$. Therefore $R(0)=\prod(1+\nu_i/D)\ge2^{-Q}$. Jensen gives $\int\ln|R|\ge-Q\ln2-m(\Delta)$; poles on the circle have zero Jensen weight. This controls $\int\sum_i\ln^-|w_i|$ by $C_Q(1+m(L))$. Finally the Lagrange polynomial for a maximal-modulus $\lambda_i$ has coefficient sum norm at most $\prod_{j\ne i}(1+|\lambda_j|)/|\lambda_i-\lambda_j|$. Its coefficients extract $e_i w_i\lambda_i^l$ from $r_l,\ldots,r_{l+u-1}$. The positive log of its norm has the same uniform mean bound, and $Q\ln|\lambda_i|\ge s(T)$. Summing the $Q$ positive logs and integrating proves (2), including repeated roots of the original fiber.

## A finite trace filter that removes every earlier tail

Fix a sufficiently large integer $l=l(q)$, specified below, and use $k$ from (2). Write $n=\lfloor D/4\rfloor$ and $N_0=\deg F-a=QD+\nu$. Thus $\widetilde Q=N_0/D=Q+\nu/D$. For $j\in\mathbb Z$ let $t_j$ be the root power sum of $F$ minus that of $V$. Reciprocity gives $t_{-j}=t_j$; $t_0=N_0$. Formally at the origin,
\[
 t_j=D[T^j]\sum_{b\ge1}T^{bD}r_b(T)\quad(j>0)
\]
by differentiation of $-\log (F/V)=\sum_{b\ge1}p_b T^{bD}/b$. Write $p_b=P_b/V^b$ using the formal logarithm of $L/V$ in $Y$. Then $P_b$ has support in $[-bw,bw]$: each product of at most $b$ rows, with extra copies of $V$ to clear denominators, has this support. The quotient rule gives $r_b$ denominator $V^{b+1}$ with numerator in $[-(b+1)w,(b+1)w]$. Also $\operatorname{ord}_0r_b\ge-bw$ because $V(0)=1$ and the Euler derivative preserves a lower support bound.

Require $(k+1)w\le D/32$. Then $t_j=0$ for $0<j<n$, and $(k+1)(D-w)>kD+n$. On $[0,n)\cup(kD+[0,n))$, the normalized matrix $(t_{i-j}/N_0)$ has identity diagonal blocks and off-diagonal blocks $A,A^*$ with $A$ the Toeplitz truncation at the origin of
\[
 C(T)=\widetilde Q^{-1}\sum_{b=1}^k T^{(b-k)D}r_b(T).
 \tag{3}
\]
Terms $b>k$ cannot enter these frequencies. Terms $b<k$ may have infinite Taylor tails when $V\ne1$. Put $H=V^{k+1}$ and $h=(k+1)w$. Every $Hr_b$ for $b\le k$ is a Laurent polynomial supported on $[-h,h]$. For $h\le j<n-h$ the coefficient vector of $T^jH$ is fully supported in the $n$ sites. The vector $A(T^jH)$ is the exact restriction of the formal product $C T^jH$ to those sites. All its $b<k$ contributions are zero there: each lies in $[0,n)-D$ or farther to the left. Its $b=k$ contribution is the full coefficient vector of $T^jH r_k/\widetilde Q$. This clears the lower-frequency tails before truncating the output.

Let $m_0=n-2h$ and $G_{m_0}(H)$ be the ordinary Gram matrix of $m_0$ full successive translates of $H$. The paired columns $(T^jH,A(T^jH))$ have squared volume at least $\exp[m_0\int\ln(1+|r_k/\widetilde Q|^2)]$, by Parseval and the monic successive orthogonalization argument, since $m(H)=0$. Dividing this squared volume by $\det G_{m_0}(H)$ costs at most the squared expansion $\det(I+A^*A)$ of the whole graph map (all graph singular values are at least one). Consequently
\[
 2m_0\int\ln^+|r_k/\widetilde Q|\le
 n\ln2+\ln\det G_{m_0}(H)+2\sum_i\ln^+\sigma_i(A).
 \tag{4}
\]
The same normalized trace matrix gives $\sum_i\ln^+\sigma_i(A)\le2(kD+n)m(F)+Ca$. Indeed positive unit-circle terms of $F$ and the positive directions from reciprocal off-circle pairs may be discarded for the negative-eigenvalue bound. A pair of log radius $\tau>0$ has normalized negative rank-one trace at most $(4n/N_0)\sinh^2((kD+n)\tau)$ by the hyperbolic cosine difference identity. Here $4n/N_0\le1$. Each subtracted root of $V$ costs $\ln(1+2n/N_0)\le C$, with multiplicity. Eigenvalue monotonicity and rank-one determinant updates give the bound, as in the [two-window trace argument](a-constant-fraction-gap-for-reciprocal-three-packet-polynomials.md#fiber-average-and-two-blocks-of-power-sums).

Finally the padding made $V$ a product of $O_\ell(1)$ binomials of total degree at most $w$. Hence $\ln\det G_{m_0}(V^{k+1})\le C_{\ell,k} w\ln(2+D/w)$. For clarity, the Heine integral for the Gram determinant and Hölder reduce this to single binomials raised to a bounded power $v$. Their residue classes modulo the stride $b$ split into at most $b$ copies of the unit-stride Gram on at most $1+D/b$ translates. At unit stride each maximal minor is a complementary $v$-minor of truncated convolution by $(1-T)^{-v}$, whose entries are polynomially bounded in $D/b$ for fixed $v$. Cauchy–Binet bounds each class's log determinant by $C_v\ln(2+D/b)$. Monotonicity of $b\ln(2+D/b)$ proves the estimate. [Complete Gram calculation](a-constant-fraction-gap-for-reciprocal-three-packet-polynomials.md#cyclotomic-end-packets)

Since $|\nu|\le w$, replacing $Q$ in (2) by $\widetilde Q$ costs at most $\ln2$. Choose $l$ so large in terms of $Q$ and the fixed gap $\delta_q$ that (2) gives $\int\ln^+|r_k/\widetilde Q|\ge l m(L)/(2Q^2)\ge16$ throughout the positive component. Now $l\le k<l+Q$ is bounded independently of the rows. Choose $W/D$ small enough in terms of $q,\ell$ that $m_0\ge D/8$, the preceding finite-window conditions hold, and $\ln\det G_{m_0}(H)+2Ca\le D$. This is possible because $(w/D)\ln(2+D/w)\to0$. Equations (3)–(4) then yield $m(F)\ge c_Q m(L)$, since $k=O_Q(l)$. For integer $W\ge1$, decreasing the width constant also enforces any lower bound needed on $D$. Undoing the padding and symmetrization proves (1).

