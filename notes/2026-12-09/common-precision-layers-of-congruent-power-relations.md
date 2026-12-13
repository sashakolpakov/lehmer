# Common precision layers of congruent power relations

For any nontorsion algebraic unit α of degree d, put L=ln(n/d) and let E_n be the negative log collision probability of the fair binary sum on its first n powers. Uniformly as L→∞,

    E_n/d ≥ (L/2)[ln L − ln ln L − O(1)].                              (1)

The result allows every power-field drop. The leading constant is 1/(4 ln2) in the previously archived “Merging congruent power relations on one original binary word”.

## Common variables of all subsets

Fix k≥2 monic integer polynomials F_i of degree d, pairwise coprime over Q, all congruent to the first one F_0 modulo q≥2. Let W have finite support on integer coefficient polynomials of degree below w=kd. Put Y_i=W mod F_i and J_j=W mod (q,F_0)^j for 1≤j≤k, with J_0 constant. These are nested variables. Any j exact remainders determine J_j: if two inputs agree at these remainders their difference is integrally divisible by the corresponding product, which lies in (q,F_0)^j. Also J_j determines the entire list of residues Y_i mod q^j, since evaluation at any F_i takes (q,F_0) into q(Z[T]/F_i).

Monic division uniquely gives W=Σ_{l<k} A_l F_0^l with deg A_l<d. Exactly A_l mod q^{j−l} for l<j are visible in J_j. Indeed expanding multiples of each ideal generator q^{j−a}F_0^a in the monic basis gives the required coefficient divisibilities, and conversely the expansion with those divisibilities belongs to the ideal. Hence this quotient has q^{d j(j+1)/2} elements. Suppose the coefficients of W are independent, have common Shannon entropy b, and are supported on {0,…,r} with r<q. Then

    H(J_j) ≥ jd b,                     H(J_k)=kd b.                      (2)

Condition on all sites at indices ≥jd. Agreement for two remaining words implies their difference lies in (q,F_0^j). Reduction modulo q makes it a multiple of a monic degree-jd polynomial. The degree bound and the coefficient alphabet force exact equality.

For a variable U let h_j(U) be the average of H((Y_i)_{i∈S}|U)/j over j-subsets S. Conditional Shearer's inequality gives h_j(U)≥h_{j+1}(U), by deleting in turn each coordinate of any (j+1)-subset and applying the entropy chain rule. Recovery by any j-subset gives h_j(J_{j−1})=H(J_j|J_{j−1})/j+h_j(J_j). Telescoping and then summation by parts yield

    (1/k)Σ_i H(Y_i) ≥ Σ_{j=1}^k H(J_j|J_{j−1})/j
         = H(J_k)/k + Σ_{j<k} H(J_j)/[j(j+1)]
         ≥ d b Σ_{j=1}^k 1/j.                                          (3)

This is the symmetric multilevel diversity coding converse for these explicit integral residues. Any surplus above jd b in the entropy of a proper layer has exactly the weight 1/[j(j+1)] in (3).

## From Shannon entropy to collision on the same stack

Take W with independent Bin(r,1/2) coefficients. For any integral linear image Y=AW into a free abelian group let U be its collision probability. Then

    H(Y) ≤ −ln U + Cw                                                   (4)

with absolute C. Write σ²=(r+1/2)/2, m=(round(r/2),…,round(r/2)), L_A=ker A on integer coefficient vectors, D=Σ_{a∈Z}exp(−a²/(2σ²)), Θ=Σ_{v∈L_A}exp(−||v||²/(2σ²)). Let ν be the pushforward by A of the product of centered discrete Gaussians at σ. Pairing ±v gives ν(Az)≥D^{−w}Θ exp(−||z||²/(2σ²)). Applying the cross-entropy bound at A(W−m) gives H(Y)≤w ln D−ln Θ+w(r+1)/(8σ²). For the one-coordinate difference p_r(a)=4^{−r}binom(2r,r+a), summing consecutive log ratios and using atanh(s)≥s gives p_r(a)≤p_r(0)exp(−a²/(2σ²)). Thus U≤p_r(0)^w Θ. The product D p_r(0) is bounded absolutely by comparison of D with a Gaussian integral and the central binomial estimate. This proves (4). The maximum atom also gives b=H(Bin(r,1/2))≥(ln r)/2−C.

## Returning to the original sites

For dyadic r≥2 take effective strides t_i=2^i r, 0≤i<k. Put β_a=α^{2^a}, e_a=[Q(α):Q(β_a)], and G_a(T)=P_{β_a}(T^{e_a}). At a field drop G_a stays unchanged. At a degree-preserving step G_a≡G_{a+1} mod 2(2^a/e_a) by the characteristic-polynomial Frobenius congruence with degree drops in the archived merger. The effective stride 2^a/e_a attains every dyadic value, so choose F_i=G_a at the last occurrence of t_i. All are congruent modulo q=2r. Their roots have absolute Weil heights t_i h_Weil(α), distinct across i, and their degrees are d.

When n≥kd·2^{k−1}r the same archived independent-lane Hölder calculation gives E_n≥−ln U_{t_i,w}(F_i)≥−ln U_{r,w}(F_i). Here U_{r,w} is the collision probability of the r-stack Y_i above and the second inequality uses monotonicity of the positive Fourier integrals. Each e_a divides d, so all lane lengths remain integral for arbitrary integer k. Combining with (3)–(4) gives

    E_n/d ≥ [(ln r)/2−C] Σ_{j=1}^k 1/j − Ck.                           (5)

Choose k=floor(L/ln L) and the largest dyadic r≤exp(L)/(k 2^{k−1}). Then ln r=L−O(k+ln k), k ln k=O(L), and ln k=ln L−ln ln L+o(1), proving (1). At an original slow high-order prime with N=ceil(log₂p) and h=E/N→0, the full-plateau comparison at the end of the archived merger consequently gives

    d ≤ (2+o(1)) E / [ln(1/h) ln ln(1/h)]

for every nontorsion irreducible factor of the selected full polynomial, using the existing rank-sensitive transfer error. The unconditional order and the remaining uniform-rate problem have not changed.
