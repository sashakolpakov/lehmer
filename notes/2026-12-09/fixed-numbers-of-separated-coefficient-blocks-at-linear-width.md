# A fixed number of coefficient blocks at linear width

Write m for logarithmic Mahler measure with normalized circle averages. Fix q≥1 and consider

    L(T,Y)=1+Σ_{1≤j<q} B_j(T)Y^j+Y^q,
    F(T)=L(T,T^D),     B_j∈ℤ[T,T⁻¹],     supp B_j⊂[−W,W].

There are positive constants c_q,C_q such that for 1≤W≤c_q D,

    m(F) ≥ c_q m(L) − C_q W/D.                                         (1)

By reducing the width constant, every noncyclotomic F in this range has a uniform positive gap depending only on q. Inner coefficients are arbitrary and multiplicities are allowed. For W=0 the two measures are equal. The proof uses the [two-window trace matrix for quadratic sections](a-constant-fraction-gap-for-reciprocal-three-packet-polynomials.md).

## A derivative estimate on the circle

For a nonzero Laurent polynomial b supported on [−W,W] and D≥2W, the circle average of ln⁺|Tb′/(Db)| is bounded by an absolute constant. A power of T contributes at most W to the absolute logarithmic derivative. The remaining terms are T/(T−a) for at most 2W roots. For inside roots these are boundary values of 1/(1−a conjugate(T)); for outside roots write them as 1−1/(1−T/a). Each sum of reciprocal kernels is, up to conjugating the angular parameter, analytic with positive real part and value at zero equal to its number of terms. For such a sum H, Re √H≥|H|^{1/2}/√2. Its circle mean of |H|^{1/2} is at most √(2H(0)), first on smaller circles and then by Fatou. Unit-circle roots are included by radial limits. Subadditivity of the square root and ln⁺t≤2√t give the assertion.

## Weighted power sums of the fibers

Temporarily let L be any monic polynomial in Y of degree Q with constant coefficient one, integral Laurent coefficients and T-support in [−W,W]. On generic fibers write L(T,Y)=∏_i(1−λ_i(T)Y)^{e_i}, with distinct inverse roots and their multiplicities. Let S(T,Z) be the monic squarefree part in Z of Z^Q L(T,1/Z), of degree r≤Q. S and its monic cofactor belong to ℤ[T,T⁻¹][Z] by Gauss's lemma. Their T-supports contain zero. Partial degrees and valuations add, so both are supported in [−W,W]. The constant term of S in Z is a Laurent unit. Define

    p_k=Σ_i e_i λ_i^k,     w_i=1+T λ_i′/(D λ_i),
    r_k=p_k+T p_k′/(kD)=Σ_i e_i w_i λ_i^k.

Both p_k and r_k are Laurent polynomials supported in [−kW,kW], by the formal expansion of −log L in Y. Write s(T)=Σ_i e_i ln⁺|λ_i(T)|, whose mean is m(L) by Jensen. For D≥4W and each integer l≥1, some k∈[l,l+Q−1] satisfies

    ∫ ln⁺(|r_k|/Q) ≥ l m(L)/Q² − C_Q[1+m(L)].                         (2)

The discriminant Δ of S in Z is a nonzero integer Laurent polynomial, so 0≤m(Δ)≤C_Q[1+m(L)]. The upper bound follows from its product over root differences and ln⁺|λ_i−λ_j|≤ln 2+ln⁺|λ_i|+ln⁺|λ_j|. The same product and m(Δ)≥0 give ∫Σ_{i<j} ln⁻|λ_i−λ_j|≤C_Q[1+m(L)], where ln⁻v=max(0,−ln v).

At a generic point w_i=1−T S_T(T,λ_i)/(D λ_i S_Z(T,λ_i)). For each nonzero coefficient b of S, ln⁺|b(T)|≤Q ln 2+s(T) by the elementary symmetric formulas. The preceding derivative estimate gives ∫ln⁺|Tb′/D|≤C_Q+m(L). In the numerator evaluate the at most Q+1 differentiated coefficients at λ_i, bounding each root power by exp[Q s(T)]. In the denominator the inverse differences in S_Z are controlled by Δ as above, and Σ_i ln⁻|λ_i|≤s(T) because the product of all the full inverse roots has modulus one. Thus ∫Σ_i ln⁺|w_i|≤C_Q[1+m(L)].

To bound the negative logs let R=∏_i w_i. It is rational in T, with denominator, apart from constants and Laurent units, dividing Δ. Indeed the product of the numerators Dλ_i S_Z(T,λ_i)−T S_T(T,λ_i) is a resultant in the Laurent ring, and ∏λ_i S_Z(T,λ_i) is ±Δ times a Laurent unit. At zero each nonzero algebraic branch has a Puiseux expansion λ_i=c_i T^{ν_i}(1+o(1)), and T λ_i′/λ_i→ν_i. The lowest order in S(T,λ_i)=0 is attained at two different Z-degrees; their coefficient valuations lie in [−W,W]. Hence |ν_i|≤2W, and R(0)=∏(1+ν_i/D)≥2^{−Q}. Jensen's formula for R now yields ∫ln|R|≥−Q ln 2−m(Δ). Indeed, after removal of its T-power, Δ has a nonzero integer constant term, so its interior pole budget ∑_{0<|a|<1, Δ(a)=0} ln(1/|a|), counted with multiplicities, is at most m(Δ). It follows that ∫Σ_i ln⁻|w_i|≤C_Q[1+m(L)].

At each generic circle point choose i with maximal |λ_i|. The coefficient sum norm of the Lagrange polynomial ∏_{j≠i}(Z−λ_j)/(λ_i−λ_j) is at most ∏_{j≠i}(1+|λ_j|)/|λ_i−λ_j|. Applying its coefficients to r_l,…,r_{l+r−1} extracts e_i w_i λ_i^l. The positive log of its norm, uniformly over i, has mean at most C_Q[1+m(L)] by the discriminant calculation. Since Q ln|λ_i|≥s(T), summing the nonnegative logs ln⁺(|r_{l+j}|/Q), j=0,…,Q−1, and integrating proves (2).

## Reading one weighted power sum at a distant frequency

First suppose F is reciprocal. Its degree is QD and its constant term is one. Let t_j be the sum of the j-th powers of its roots, with multiplicities. Then t_{−j}=t_j, and −log F(T)=Σ_{j≥1}t_j T^j/j. Its first D−W−1 power sums vanish. Put n=⌊D/4⌋, and choose k≥1 with (k+1)W≤D/32. On every |u|<n,

    t_{kD+u}/(QD)=[T^u] r_k(T)/Q.                                      (3)

Indeed −log F(T)=Σ_{b≥1}p_b(T)T^{bD}/b. Its b-th interval lies in [b(D−W),b(D+W)], and only b=k contributes on this window. Multiplication by (kD+u)/(QD) gives the derivative in r_k. This formal expansion is valid since D>W.

Use the exponents in [0,n) and kD+[0,n). For this list (e_i) take the normalized matrix M_{ij}=t_{e_i−e_j}/(QD). Its diagonal blocks are I. Its off-diagonal blocks are A,A*, where A is the n-by-n Toeplitz truncation of convolution by r_k/Q, possibly transposed depending on block order. The negative eigenvalues of M have magnitudes σ_j(A)−1 on singular values σ_j(A)>1.

Every unit-circle root contributes a positive rank-one term. Pair each exterior root exp(h+iθ) with its interior partner exp(−h+iθ), h>0. Their unnormalized contribution is 2vv*−2zz*, where v_j=exp(i e_jθ)cosh(e_j h) and z_j=exp(i e_jθ)sinh(e_j h). Include multiplicities. Then 2‖z‖²/(QD)≤[4n/(QD)]sinh²((kD+n)h)≤sinh²((kD+n)h). By min-max the positive eigenvalues of −M are bounded in order by those of the sum of these normalized negative rank-one terms. The determinant of identity plus that sum is at most the product of 1+2‖z‖²/(QD), by rank-one determinant updates. Thus

    Σ_j ln⁺ σ_j(A) ≤ 2(kD+n)m(F),                                      (4)

using ln(1+sinh²t)≤2t.

Put b=kW. On the n−2b interior coefficient positions, convolution by r_k/Q is untruncated. The Gram matrix of those columns of the stacked matrix (I,A) has Toeplitz symbol f=1+|r_k/Q|². Its log determinant is at least (n−2b)∫ln f. The squared norm of each orthogonalized translated column is ∫f|V|² for a monic polynomial V up to a unit monomial, so Jensen gives this bound. Order the other columns last. Their Gram pivots are at least one because the identity part has an untouched unit entry. Thus

    n ln 2 + 2 Σ_j ln⁺ σ_j(A) ≥ ln det(I+A*A)
            ≥ 2(n−2kW)∫ln⁺(|r_k|/Q).                                 (5)

## The one-sided comparison and the gap

For W≥1 take l=⌊D/(128W)⌋, and require W/D small enough in terms of Q that l≥2Q and (l+Q)W≤D/32. This also gives n−2kW≥D/8. Use (2) to select k between l and l+Q−1. Equations (4) and (5), with k comparable to l, give

    m(F) ≥ c_Q m(L) − (C_Q/l)[1+m(L)].

Decrease the width constant and absorb the last contribution proportional to m(L). This proves (1) for reciprocal F.

For general L use L(T,Y)·Y^q L(T⁻¹,Y⁻¹) instead. It has degree 2q in Y, T-support in [−2W,2W], and both end coefficients one. Its specialization is F(T) T^{qD}F(1/T), which is reciprocal. The two log measures have doubled, giving (1) with constants depending only on q.

A positive-degree factor depending only on T is impossible because the end coefficients are units. Every irreducible mixed factor of positive log measure has m≥δ_q>0 by the partial-degree theorem of Amoroso and Zannier. Its smaller partial degree is at most q after a Laurent shift. A factor only in Y satisfies the bounded-degree gap. All integral Laurent factors have nonnegative log measure. If m(L)=0, the multivariate Kronecker theorem expresses its factors up to monomials as cyclotomics in Laurent monomials. For 2W<D the factors stay nonzero on the section and all their specialized nonzero roots are roots of unity. The monic F with unit constant term must then be a product of cyclotomics. Thus m(F)>0 implies m(L)≥δ_q. Equation (1) gives the gap by choosing W/D small enough depending only on q. It also gives m(F)≥c′_q m(L) throughout that range. [Amoroso–Zannier, pp. 712–713 and Corollary 1.2 bis](https://www.numdam.org/item/ASNSP_2000_4_29_3_711_0.pdf#page=17)

In particular there is a positive gap whenever all exponents except the extreme two lie in the fixed q−1 inner bands jD+[−c_qD,c_qD] and the extreme terms are 1 and T^{qD}. The bound applies to the whole specialization and to an irreducible polynomial times a cyclotomic cofactor. How two different noncyclotomic factors share that measure is a separate question.

## An explicit dependence on the number of blocks

For absolute c,C>0 the same proof gives, for q≥1 and 1≤W≤cD/q,

    m(F) ≥ (c/q²)m(L) − C(q+m(L)) W/D.                                (6)

Indeed the unaveraged separation cost in (2) is at most CQ²+CQm(L). One has Σ_{i<j} ln⁺|λ_i−λ_j|≤binom(Q,2)ln 2+(Q−1)s(T). Use m(Δ)≥0 for the negative logs and m(Δ)≤CQ²+CQm(L) for the pole cost. The integral of the maximum over nonzero coefficients b of ln⁺|Tb′/(Db)| is at most C(Q+1), by summing the scalar derivative bounds. At each circle point the maximum ln⁺|b| is at most Q ln 2+s(T). Thus the sum over i of the numerator costs ln⁺|T S_T(T,λ_i)/D| has integral at most C[Q²+Qm(L)]: allow ln(Q+1) for summing coefficients, use their common maximum bound together with that of the derivative ratios, and charge the root powers at cost QΣ_i ln⁺|λ_i|. The inverse denominators add at most s(T) and twice the negative pair-separation cost. Jensen for R adds m(Δ)+Q ln 2. The Lagrange coefficient cost, maximized over i, is bounded by Q ln 2+s(T) plus the same negative separation sum. Therefore the sum of the Q nonnegative integrals used in (2) is at least l m(L)/Q−C[Q²+Qm(L)]. Dividing by Q gives l m(L)/Q²−C[Q+m(L)]. Equations (3)–(5) have absolute constants, and l comparable to D/W with l≥2Q suffices. This proves (6), also after symmetrization.

For B(q)=[ln ln(5q)/ln(2q)]³ there are consequently absolute c₁,c₂>0 such that

    W/D ≤ c₁ B(q)/q³,   m(F)>0     imply     m(F) ≥ c₂ B(q)/q².        (7)

The positive component of m(L) is at least c B(q) by the partial-degree bound above, including a factor in Y alone; B(q) is absolutely bounded above.
