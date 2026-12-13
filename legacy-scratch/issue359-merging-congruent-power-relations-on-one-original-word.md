# Merging congruent power relations on one original binary word

Let α be any nontorsion algebraic unit of degree d, E_n the negative log collision probability of its fair binary word on the first n powers, and L=ln(n/d). Uniformly over all units as L→∞,

    E_n/d ≥ [L/(4 ln 2)] (ln L − ln ln L − O(1)).                        (1)

In particular the scale d ln(n/d) understates the necessary fair collision entropy by an unbounded factor. The proof uses finite-width native word probabilities, and then the previously proved full-plateau comparison at the original prime.

## A merger with a nonzero common kernel

For a monic unit polynomial A of degree a and width w≥a, write L_A for its integral coefficient multiples below degree w and Θ_A(σ)=Σ_{v∈L_A}exp(−||v||²/(2σ²)). Put D_A(σ)=w ln σ−ln Θ_A(σ), using the same w throughout. If A,B are coprime monic unit polynomials of degree a with A≡B mod q (integer q≥2), then at every σ>0,

    Θ_A(σ)Θ_B(σ) ≤ [C(1+σ)]^{w−a} [Σ_{z∈Z}e^{−q²z²/(4σ²)}]^a Θ_{AB}(σ/√2).
    D_A(σ)+D_B(σ) ≥ D_{AB}(σ/√2) + a ln σ − Cw       (1≤σ≤q).          (2)

Here L_{AB} is the same w-coordinate kernel and may be zero. To prove (2), draw independent normalized Gaussians v∈L_A, v'∈L_B at σ. The probability that their first w−a coordinates agree exactly is ≥[c/(1+σ)]^{w−a}. Indeed the characteristic function for L with span V is positive and at least exp(−2π²σ²||t||²) at every ambient t: Poisson summation on V gives the ratio of the dual Gaussian sums translated by proj_V t and by zero, and pairing opposite dual vectors gives this bound by cosh≥1. Character orthogonality on the w−a tested coordinates gives an integral of the product of two such functions. Restrict to |t_j|≤1/[4π(1+σ)] to obtain the stated lower probability.

On the equality event, v−v'∈{0}^{w−a}×qZ^a. Indeed for v=Af and v'=Bg both cofactors have degree below w−a, and A,B give the same unit in (Z/q)[T]/T^{w−a}. Thus f≡g coefficientwise modulo q. For each fixed difference u, all possible v' form either an empty set or a translate of L_A∩L_B=L_{AB} by coprimality and monicity. Completing squares gives exp(−||u||²/(4σ²)) times a Gaussian sum on a translate of that intersection at σ/√2. Orthogonal projection and Poisson summation bound the translated mass by Θ_{AB}(σ/√2), also for the zero lattice. Summing over u proves the first line of (2). For 1≤σ≤q the one-dimensional sum is bounded absolutely and 1+σ≤2σ, yielding the second line.

## Products at all levels refer to the same original word

Fix dyadic k=2^m≥2 and dyadic r≥2k. Construct k pairwise coprime monic unit polynomials F_0,…,F_{k−1} of degree d, all congruent modulo q=2r. Write β_j=α^{2^j}, e_j=[Q(α):Q(β_j)], P_j its minimal polynomial and s_j=2^j/e_j. Set G_j(T)=P_j(T^{e_j}). At a field-degree drop P_j(T)=P_{j+1}(T²) and G_j=G_{j+1} exactly. At a same-degree step P_j≡P_{j+1} modulo 2s_j. Indeed their e_j-th powers are full characteristic polynomials congruent modulo 2^{j+1}, since every coefficient is up to sign the trace of a matrix power on an integral exterior power and cyclic words grouped by primitive period give the congruence. For an integral weight u use u^{2^b}≡u^{2^{b−1}} mod 2^b, the longest words having orbit size 2^{j+1}. Modulo two, injectivity of Frobenius implies P_j≡P_{j+1}; each sum P_j^{2^b}+P_{j+1}^{2^b} in the e_j-th-power difference has even coefficients and leading coefficient two. Minimum coefficient valuations add under multiplication. Removing the common e_j leaves the stated modulus, retained under substitution T↦T^{e_j}.

The s_j attain every dyadic integer; take F_i=G_j at the last occurrence of s_j=t_i=2^i r. All F_i are congruent mod 2r. Every root of F_i has absolute logarithmic Weil height h_W(β_j)/e_j=t_i h_W(α), strictly increasing with i since α is nontorsion. Hence these F_i have disjoint root sets even if reducible.

Set w=kd. Let U_{t,w}(F) be the probability that F divides a polynomial of w independent signed binomial digits of law p_t(z)=4^{−t}binom(2t,t+z). For n≥w t_{k−1}, the lane estimate gives E_n≥−ln U_{t_i,w}(F_i) for each i. Indeed for e=e_j and t=t_i, index the physical prefix wt by le+c+bte with 0≤l<t, 0≤c<e, 0≤b<w/e. Hölder across l in the fair squared-cosine Fourier integral raises each group's factors to exponent t. The e lattices α^{le+c}Z[β_j] as c varies are in direct sum, since 1,α,…,α^{e−1} are independent over Q(β_j); restriction of Haar characters gives independent Haar characters on these lattices. Each powered integral is U_{t,w/e}(P_j)^e=U_{t,w}(F_i), the last equality by splitting coefficients into residue classes modulo e. Extending the prefix only increases E_n. Also U_{t_i,w}(F_i)≤U_{r,w}(F_i) since its Fourier integrand raises factors in [0,1] to the larger exponent.

Take σ²=(r+1/2)/2. The binomial ratios give p_r(z)≤p_r(0) exp(−z²/(r+1/2)) by summing 2 atanh((a−1/2)/(r+1/2)) over 1≤a≤|z|, and −ln p_r(0)≥ln σ−C by the central binomial estimate. It follows for every i that E_n≥D_{F_i}(σ)−Cw. The same E_n dominates their average.

At level l=0,…,m, group consecutive blocks of 2^l leaves and take their polynomial products. Each product has degree 2^l d and is congruent to F_0^{2^l} modulo q. Products on disjoint blocks are coprime. Set σ_l=σ/2^{l/2}; then 1≤σ_m≤σ_l≤q by r≥2k. Apply (2) to every sibling pair at each level. The root of the tree is a polynomial of degree exactly kd=w, so its only return vector below w is zero. Its D value is w ln σ_m. There are k/2^{l+1} pairs at level l, each adding 2^l d ln σ_l up to Cw. Summing yields

    E_n/d ≥ ln σ_m + (1/2) Σ_{l=0}^{m−1} ln σ_l − Ck
           ≥ (1/2+m/4) ln r − C(k+m²).                                 (3)

The term Ck includes the leaf error Cw per test and the k−1 merger errors before division by kd. In particular all mergers act within the same fixed coefficient width rather than reusing physical binary outputs as independent samples.

For large L take k the largest dyadic ≤L/ln L and r the largest dyadic ≤exp(L)/(k 2^{k−1}). Then r≥2k, ln r≥L−O(k+ln k), m=(ln L−ln ln L)/ln 2+O(1), and mk=O(L). Substitution in (3) proves (1).

Finally, at a sufficiently large prime p with ord_p(x)>√p, put N=ceil(log₂p), E=E_N(x) and h=E/N sufficiently small. The full plateau D supplies E*=E+C deg(D)ε(h)≥E_N(α) for every nontorsion irreducible factor with root α, where ε(h)=exp(−c exp(c′/h)) and deg(D)≪E/ln(2+1/h). In particular L=ln(N/d)≥ln(1/h)+ln ln(1/h)−O(1), and E*/E=1+O(ε(h)/ln(2+1/h)). The right-hand side of (1), with an absolute negative constant inside parentheses, is eventually increasing in L. Consequently, uniformly as h→0,

    d ≤ (4 ln 2+o(1)) E / [ln(1/h) ln ln(1/h)].                        (4)

The result applies separately to every nontorsion irreducible factor, not automatically to the full plateau polynomial D. The lower bound in (1) is sublinear in the physical width as n/d→∞.

Archive inputs: “Which power relations can approach the degree ceiling at a slow prime?” for the de-powered Frobenius congruence and original independent lanes, and “How much an added block reduces collision at a slow prime multiplier” for the full plateau transfer.
