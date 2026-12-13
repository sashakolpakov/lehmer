# Multiplicity accounting in the common resultant

Use the hypotheses and notation of the bounded-effective-stride common resultant. For a monic integer unit polynomial C and native t-site collision entropy A, the all-multiplicity predictor bound gives A≥cK ln(1+t/K) with K=m₂(C). Thus if A/t is sufficiently small then

    m₂(C) ≪ A/ln(2+t/A).                                               (1)

Indeed K↦K ln(1+t/K) is increasing, so sufficiently small A/t forces K<t. Then K≤A/(c ln2), and ln(1+t/K)≥c′ln(2+t/A). The same argument using the cyclotomic proof alone gives (1) with the sum restricted to torsion roots.

At each selected degree-preserving j with r_j≤s, e_j E_{2w_j}(P_j)≤E=hM, the native width t_j≥2w_j=M/(r_j e_j) and E_{t_j}(C_j)≤C E/e_j by the common-factor construction. For fixed s and h sufficiently small in terms of s, (1) therefore gives

    m₂(C_j) ≪ E/[e_j ln(2+1/(r_jh))],      m₂(W) ≪_s E/ln(2+1/h).     (2)

For the second assertion take U_j(T²)|C_j, then m₂(U_j(T^{2^{j+1}}))=2^{j+1}m₂(U_j)≤2^j m₂(C_j). The factor 2^j=e_j r_j cancels e_j. Cauchy–Schwarz on the sum of multiplicity vectors costs at most the number of retained dyadic r_j≤s. The same computations apply separately to the torsion part because preimages under a monomial map are torsion exactly when its value is torsion.

Let d=deg P, u=deg W, L=max(2,d,u), g=ln(d/|disc(P)|^{1/d}), and h_P=ln M(P). The squarefree P is nonconstant. If W≠1, the folded cross-energy estimate gives

    2 Σ e_j ln|Q_j/U_j(ȳ_j)Q_j| ≤ u h_P+d H(W)+du/(2L)
       + O( sqrt{ d[2+ln(L/d)+g+2h_P] ·
                   [m₂(W) ln(2L)+2u H(W)+u²/(2L)] } ).               (3)

In the first bracket use ln(1/(1−exp(−1/L)))≤ln L+1/L, and the squarefree form of the discriminant estimate. All implied constants in (3) are absolute. With d,u,m₂(W)≪_s E/ln(2+1/h), H(W)≪_s h, h_P≪h on the native slow family, dropping the discriminants gives the simpler scale O_s(E ln(2L)/ln(2+1/h)). Hence this mechanism excludes an extensive coprime quotient whenever h ln(2L)=o(ln(2+1/h)). The decay of h ln L/ln(1/h) does not follow in general from the estimates proved here.
