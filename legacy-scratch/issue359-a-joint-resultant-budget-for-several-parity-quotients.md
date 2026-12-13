# A joint resultant budget for several parity quotients

Let α be an algebraic unit with minimal polynomial P, d=deg P, and let E be its fair collision entropy at M original sites, h=E/M. Use the dyadic splitting widths and fields from the common-factor parity theorem. At a degree-preserving split j set β_j=α^{2^j}, e_j=[Q(α):Q(β_j)], r_j=2^j/e_j, w_j=M/2^{j+1}, and P_j=minpol(β_j). Write Q_j for the finite parity ring. For r_jh sufficiently small, the common-factor theorem produces a monic integral unit multiple C_j of P_j and U_j=gcd((C_j)_even,(C_j)_odd), where the even and odd components are in the variable T². Its proof gives E_t(C_j)≤C E_{2w_j}(P_j) at some t≥2w_j with E_{2w_j}(P_j)≤E/e_j, deg C_j≪(E/e_j)/ln(2+1/(r_jh)), and H(C_j)≪r_jh. Here H denotes logarithmic Mahler measure. In this range that proof also gives a nonzero signed C_j-return by width t. Both C_j and U_j can have repeated factors, and U_j(T²) divides C_j.

Fix s≥1 and retain any set J of degree-preserving levels with r_j≤s and P_j^− not dividing C_j, where P_j^−(T) is the monic associate of P_j(−T). Assume sh is sufficiently small. Define

    W(T)=∏_{j∈J} U_j(T^{2^{j+1}}),       K_j=Q_j/U_j(ȳ_j)Q_j.

For empty J or W=1 the bounds hold with zero root sums. Otherwise the following single nonzero resultant bounds the entire collection:

    2 Σ_{j∈J} e_j ln|K_j| ≤ ln|Res(P,W)|.                              (1)

Indeed at each selected split the quotient-size square divides the nonzero integer |N_{Q(β_j)/Q} U_j(β_j²)|, by the common-factor theorem. The norm in Q(α) raises this to e_j. Taking the product gives (1) and proves coprimality. This uses the norm of the lifted polynomial, without requiring embeddings of different finite parity rings.

Writing u=deg W gives

    u ≪_s E/ln(2+1/h),    H(W) ≪_s h,    m₂(W) ≪_s E ln(2+E),           (2)

where m₂(B)=Σ_z mult_B(z)² over distinct complex roots. At the retained levels the effective strides r_j are distinct powers of two, although 2^j itself can be large. In the degree bound for each composed factor, 2^{j+1}=2r_je_j cancels e_j in deg C_j. Measure is unchanged by composition with a monomial and cannot increase on passing to a monic integral divisor. This proves the first two bounds. The last needs the following signed-polynomial estimate.

## A multiplicity bound for the entire signed host

Let S be a nonconstant integer polynomial of width l=1+deg S, with coefficients of modulus at most one and both endpoint coefficients of modulus one. Then

    m₂(S) ≤ 32π l [ln l−H(S)]/ln4 +64 l H(S) ≪ l ln(2l).              (3)

Normalize the leading sign. For a distinct root z_i of multiplicity m_i write ξ_i=arg z_i−i ln|z_i| modulo 2π, where the i multiplying the logarithm is the imaginary unit. Call a root near when |ln|z_i||≤m_i/(32l). At real angle t take every near root with circular distance from t to arg z_i at most m_i/(32l) and lift its ξ_i to the copy closest in real part to t. Let k be the sum of their multiplicities. Each distance bound is <π and the lifted points are distinct apart from intentional repetitions. The entire function f(v)=S(exp(iv)) vanishes to the indicated orders there. If k>0, the divided difference at the k zeros (counted with multiplicity) and at t bounds |f(t)| by the product of their distances to t times sup |f^{(k)}|/k! on their convex hull with t. This follows by integrating f^{(k)} over the barycentric simplex; when t is itself a zero the inequality is immediate. [Genocchi–Hermite's formula, de Boor, Divided differences](https://pages.cs.wisc.edu/~deboor/sat/papers/2/2.pdf#page=19).

Each distance is at most 2k/(32l). On the convex hull |Im v|≤k/(32l), hence |f^{(k)}(v)|≤l^{k+1} exp(k/32). Since k!≥(k/e)^k, |f(t)|≤l[2 exp(1+1/32)/32]^k≤l 4^{−k}, including k=0 by the triangle inequality. Averaging k over t gives Σ_near m_i²/(32π l); Jensen's formula bounds this average by (ln l−H(S))/ln4. For a far root, m_i²<32l m_i |ln|z_i||. Since the endpoint coefficients have modulus one, Σ_i m_i |ln|z_i||=2H(S). This proves (3).

At each j there is a signed host for C_j with width l_j≪E/e_j. In fact if L=⌊E_t(C_j)/ln2⌋+1≤t, then E_L(C_j)≤E_t(C_j)<L ln2. Thus two distinct L-site binary words have the same output, and their difference after trimming initial zeros is the host. The assured signed return at t gives E_t(C_j)<t ln2, so L≤t. Also E/e_j≥E_{2w_j}(P_j)≥ln2. Removing factors cannot increase m₂; substituting T^b multiplies m₂ by b for a unit polynomial, since each nonzero root has b distinct lifts. Hence m₂(U_j(T^{2^{j+1}}))≪_s E ln(2+E) by (3). The multiplicity vectors add under products. Cauchy–Schwarz over the bounded number of retained levels proves (2).

## Folded angular energy of both factors

For |z|≤1 put b(z)=z and otherwise put b(z)=1/conj(z). For 0<ρ<1 let

    A_ρ(B)=Σ_{k≥1} ρ^k |Σ_{z:B(z)=0} b(z)^k|²/k,

counting roots with multiplicity. For any coprime monic integer unit polynomials P,W one has

    ln|Res(P,W)| ≤ uH(P)+dH(W)+(du/2)ln(1/ρ)+√[A_ρ(P) A_ρ(W)].        (4)

For every pair of roots z,v one has |z−v|≤max(1,|z|)max(1,|v|)|1−b(z)conj(b(v))|. This follows by reflection in the circle and |z−v|≤|1−z conj(v)| for two points of the closed disk. For |a|≤1 one also has |1−ρa|≥√ρ |1−a|. Multiply these bounds across the two sets of roots, expand ln|1−ρa| in its convergent power series, and apply Cauchy–Schwarz. The result is (4).

For a monic B of degree b with distinct roots z_i of multiplicity m_i put

    Δ_w(B)=∏_{i≠j}|z_i−z_j|^{m_i m_j}.

For B integral this is at least one. Indeed after factoring B over Z, each irreducible's discriminant appears in absolute value to the square of its multiplicity, and each distinct pair's resultant to twice the product of their multiplicities. For monic integral unit B the preceding pair inequality over distinct roots gives

    A_ρ(B) ≤ m₂(B) ln[1/(1−ρ)] − ln Δ_w(B)
              +2bH(B) + [b²−m₂(B)]ln(1/ρ)/2.                         (5)

The left side is the full ordered sum of −ln|1−ρb(z)conj(b(v))|. The same-root terms are at most m₂(B) ln[1/(1−ρ)]; radial contributions are at most 2bH(B). For squarefree B one has m₂=b, Δ_w=|disc B| and the radial term improves to 2(b−1)H(B). Taking ρ=exp[−1/max(2,d,u)] in (4)–(5) gives a finite common budget retaining the actual root discriminants. The inequalities allow many quotients to use the same resultant primes. Even with (2), the resulting budget need not be o(M); it provides an upper bound on the coprime contribution.
