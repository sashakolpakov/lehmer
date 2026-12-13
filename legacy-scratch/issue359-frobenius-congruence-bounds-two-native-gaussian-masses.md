# A Frobenius congruence bounds two return lattices at the scale of the original digits

Let α be any nontorsion algebraic unit of degree d. Let E_n(α) be minus the log collision probability of the fair binary word on powers 0 through n−1. Uniformly for n≥4d, with an absolute C,

    E_n(α)/d ≥ (3/4) ln(n/d) − C.                                      (1)

No upper bound on the degree or coefficients of its powers enters. The proof compares two tests of one physical binary word, including when powers lower the field degree.

## Matching two coefficient blocks

Let P and Q be coprime monic integer polynomials of degree δ≥1 and constant coefficients ±1. Suppose P≡Q modulo an integer q≥2. Let L_P be the lattice of 2δ coefficient vectors of polynomials of degree below 2δ divisible by P in Z[T], including leading zeroes. Define L_Q likewise, and Θ(L,σ)=Σ_{v∈L} exp(−||v||²/(2σ²)). Then for σ>0,

    Θ(L_P,σ)Θ(L_Q,σ) ≤ [C(1+σ) Σ_{k∈Z} exp(−q²k²/(4σ²))]^δ.          (2)

The map (v,w)↦v−w on L_P × L_Q is injective since a polynomial of degree below 2δ divisible by both P and Q must vanish. Write v=Pf, w=Qg with deg f,deg g<δ. If their first δ coefficients agree exactly, the common reduction of P and Q is a unit in (Z/q)[T]/T^δ. Thus f≡g modulo q coefficientwise, and v−w∈{0}^δ × qZ^δ. The total Gaussian weight of such matched pairs is at most Σ_{z∈qZ^δ} exp(−||z||²/(4σ²)), since ||v||²+||w||²≥||v−w||²/2 and at most one pair occurs for each difference.

Independently draw from the two normalized lattice Gaussians at σ. For a lattice L in its real span V, Poisson summation gives its Fourier characteristic function at any ambient t as

    φ_L(t) = [Σ_{z∈L*} exp(−2π²σ²||z−proj_V t||²)] /
             [Σ_{z∈L*} exp(−2π²σ²||z||²)] ≥ exp(−2π²σ²||t||²).

Indeed pair z with −z to use cosh≥1, and ||proj_V t||≤||t||. Both factors in character orthogonality are positive. The probability of EXACT equality on the first δ integer coordinates is the integral of φ_{L_P}(t,0)φ_{L_Q}(−t,0) over [−1/2,1/2]^δ. This is at least [∫_{−1/2}^{1/2} exp(−4π²σ²u²)du]^δ ≥[c/(1+σ)]^δ, by restricting to |u|≤1/[4π(1+σ)]. Multiply by the two theta masses and use the upper matched weight to obtain (2). In particular for integer r≥1, q=2r and σ²=(2r+1/2)/2, the one-dimensional sum in (2) is ≤1+C exp(−c r), so

    ln Θ(L_P,σ)+ln Θ(L_Q,σ) ≤ (δ/2) ln r + Cδ.                        (3)

## Two tests of the same physical word

For dyadic r, take the last j with 2^j/e_j=r, where e_j=[Q(α):Q(α^{2^j})]. The effective stride 2^j/e_j ranges over all dyadic integers, increasing by factors one or two. Put e=e_j=e_{j+1}, δ=d/e, β=α^{re}, and take P,Q the minimal polynomials of β,β². Their log Mahler measures are rH and 2rH with H=ln M(α)>0, hence they are distinct irreducibles. The integral matrix-power congruence gives P^e≡Q^e mod 2^{j+1} from traces of powers of integer exterior-power matrices: decompose cyclic index words by least period 2^a and use u^{2^b}≡u^{2^{b−1}} mod 2^b on each primitive weight, the longest orbits already having size 2^{j+1}. Frobenius injectivity gives P≡Q mod 2. In factoring P^e−Q^e, every intermediate sum P^{2^i}+Q^{2^i} has even coefficients and leading coefficient two. Minimum coefficient valuations at two add under products. Thus P≡Q mod 2^{j+1}/e=2r.

Let U_{t,w}(γ) be the zero probability on w consecutive γ powers with signed digit law p_t(k)=4^{−t} binom(2t,t+k); put b(t)=−ln p_t(0). For γ=α^{te} of degree δ and e=[Q(α):Q(γ)], the independent-lane Hölder bound is

    E_{2dt}(α) ≥ −e ln U_{t,2δ}(γ).                                   (4)

Index the actual sites by mte+ae+b with 0≤m<2δ, 0≤a<t, 0≤b<e. Fourier inversion expresses fair collision as the integral of a product of squared cosines over the native character torus. Hölder across the t groups indexed by a bounds it by the geometric mean of the integrals with that group's squared cosines raised to power t. For fixed a the subgroups α^{ae+b}Z[γ] are in direct sum over b, since 1,α,…,α^{e−1} are independent over Q(γ). Restriction of Haar characters to their direct sum gives product Haar characters, so each powered integral equals U_{t,2δ}(γ)^e. This proves (4) both for t=r,γ=β and t=2r,γ=β², with the same e.

The successive binomial ratios give p_t(k)/p_t(0)≤exp(−k²/(t+1/2)); sum 2 atanh((i−1/2)/(t+1/2)) for 1≤i≤|k|≤t. Use the common larger σ²=(2r+1/2)/2 for both stacks to get

    U_{r,2δ}(β) ≤ exp(−2δ b(r)) Θ(L_P,σ),
    U_{2r,2δ}(β²) ≤ exp(−2δ b(2r)) Θ(L_Q,σ).

Extending a prefix cannot increase its fair collision probability by convolution or the Fourier product. Thus E_{4dr}(α)/e dominates each negative logarithm and hence their half-sum. By (3),

    E_{4dr}(α)/d ≥ b(r)+b(2r)−(1/4)ln r−C ≥ (3/4)ln r−C.

Here b(t)=(1/2)ln t+O(1) by the central binomial estimate. Taking the largest dyadic r≤n/(4d) proves (1).

At a sufficiently large prime p let ord_p(x)>√p, N=ceil(log₂p), E=E_N(x), and h=E/N sufficiently small. The full plateau D gives E*=E+C deg(D) ε(h)≥E_N(α) for every nontorsion irreducible factor of D with root α, where ε(h)=exp(−c exp(c′/h)) and deg(D)≪E/ln(2+1/h). Hence N/d≫ln(2+1/h)/h and E*/E=1+O(ε(h)/ln(2+1/h)). Applying (1) yields, uniformly as h→0,

    d ≤ (4/3+o(1)) E / ln(1/h).                                        (5)

The bound improves the former leading coefficient two without a coefficient-norm assumption. It concerns each nontorsion irreducible factor. A positive lower bound on h remains open.

Archive inputs: “Which power relations can approach the degree ceiling at a slow prime?”, sections “A dyadic stride retaining the determinant after degree loss” and “Independent lanes inside the original word”; “How much an added block reduces collision at a slow prime multiplier”, section “Paying for the degree of the selected polynomial”. Estimate (2) tests the actual lattice theta mass before any Gram–Schmidt bound.
