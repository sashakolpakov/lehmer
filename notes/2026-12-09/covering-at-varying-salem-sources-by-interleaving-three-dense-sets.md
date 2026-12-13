# Covering at varying Salem sources by interleaving three dense sets

Let α be a Salem number with log measure H=ln α, degree d and u=d−2 neutral conjugates. Suppose γᵇ=α and [ℚ(γ):ℚ(α)]=b. Take a prime-field reduction x of γ and put q=ln p, D=db. Write S_n(x) for the binary sums on the first n powers and τ for the least n with S_n(x)=𝔽_p. Define T≥0 as the unique real solution of

    HT + ub ln(1+T/b) = q.

If H≤(ln 2)/9, then with absolute constants at every such prime and every b,

    −C D ln(2d) ≤ H(τ−T) ≤ (2D)^(C D).                                   (1)

In particular the error divided by q tends to zero whenever D ln(2D)=o(ln q), even for moving sources with H→0. The argument uses a degree-uniform support theorem at every width and does not require an onset of exact native interior for the chosen α. The sharper [fixed-source covering estimate](when-binary-sums-at-growing-radicals-cover-every-residue.md) remains useful when the radical degree grows faster.

## The support of a sparse word before taking three copies

For κ=1 or 3 suppose κH≤(ln 2)/3. In ℤ[γ] take the sparse binary endpoint set

    A = {Σ_{r=0}^{b−1} γʳ a_r : a_r∈S_l(α^κ)},      l≥1.

Put V=κblH+ub ln(1+l). Then in any quotient of ℤ[γ] by an ideal of index P,

    ln|A mod I| ≥ min(ln P,V) − C D ln(2d) − (D/2) ln b.                  (2)

The native upper bound is V+C D ln(2d). Moreover at κ=1 arbitrary widths n≥1 have the same lower and upper bounds, with V replaced by Hn+ub ln(1+n/b), the lower still capped at ln P.

All powers of a Salem number preserve its degree. A colliding pair of powered conjugates would have a root-of-unity ratio. Moving one to the unique expanding conjugate gives another expanding conjugate of the same modulus, which is impossible. Thus α^κ is Salem of degree d, with log measure κH. The [all-width Salem support bound, (1)](../../solved-conjectures/research/lehmer-mahler-measure/a-degree-uniform-count-for-binary-sums-at-every-width-of-a-small-salem-number.md) gives ln|S_l(α^κ)|=κlH+u ln(1+l)+O(d ln(2d)), with absolute error constant, also at l=0 by inspection. The powers 1,…,γ^(b−1) form a basis over ℚ(α); hence the native log cardinality is V+O(D ln(2d)).

At the expanding embedding each a_r and its differences have modulus at most C exp(κlH)/H; at the contracting embedding the bound is C/H, and at each complex embedding it is 1+l. Use these three radii for the real and imaginary lane coordinates and denote by s the resulting scaled sup norm of a difference, or of any element of ℤ[γ] written in these lanes. At an embedding σ of ℚ(α) choose λ such that λᵇ=σα. The b possible values of Σγʳa_r are the discrete Fourier transform of (λʳσa_r) at the b-th roots of unity. Parseval and the arithmetic-geometric mean bound their absolute product by (Σ_r |λʳσa_r|²)^(b/2). As |λʳ|≤max(1,α)≤2, multiplying over all σ gives

    |Norm(v)| ≤ exp[V+O(b ln(2/H))] (C√b s)^D.                            (3)

For nonzero v∈I the norm is a multiple of P by containment of its principal ideal, even in this nonmaximal order. Each fiber inside A is in a scaled cube of bounded radius, and its distinct points are separated in sup norm by at least (C√b)⁻¹ exp[(ln P−V−C b ln(2/H))/D]. Packing disjoint cubes of half this distance bounds the fiber size by [1+C√b exp((V−ln P+C b ln(2/H))/D)]^D. Use ln(2/H)≪ln(2d) by Dobrowolski, as in the all-width theorem. Dividing the native count by this bound proves (2). For arbitrary width n at κ=1 the lane lengths are ⌊n/b⌋ or ⌈n/b⌉, summing to n. Replacing either length by n/b in ln(1+l) costs ≤ln 2, and using the ceiling for the expanding bound adds at most bH in the exponent of (3). These errors fit in C D ln(2d).

## Turning density into every residue at the same physical scale

Put z=xᵇ, y=z³ and let K=(2D)^(C₁D) with a sufficiently large absolute C₁. Choose the least l≥1 with 3blH+ub ln(1+l)≥q. By (2) at κ=3 the reduction of A has size at least max(2,p/K). The choice of l gives

    3blH ≤ HT + ub ln 3 + 3bH,       3blH ≤ q+3bH.                       (4)

For the first inequality one may test l=⌈T/(3b)+u ln 3/(3H)⌉, using ln(1+T/(3b))≥ln(1+T/b)−ln 3. The second follows by testing l=⌈q/(3bH)⌉.

Let R=⌈2K³⌉. Suppose first ord_p(y)≥R. For the uniform probability μ on the reduced A, write μ̂(a)=Σ_v μ(v)exp(2πiav/p). Parseval gives Σ_a |μ̂(a)|²=p/|A|≤K. For each nonzero a the R arguments zyʲa, 0≤j<R, are distinct. Consequently some j satisfies

    Σ_{a≠0}|μ̂(a)|² |μ̂(zyʲa)|² ≤ K²/R ≤ 1/(2K).

The probability that two independent sums with law μ*(zyʲ)_*μ agree is at most (1+1/(2K))/p. By Cauchy–Schwarz their support B=A+zyʲA misses fewer than p/(2K) elements. Since |z²A|≥p/K, every translate of −z²A meets B. Thus B+z²A=𝔽_p.

Each A occupies blocks of b consecutive bits. Number the blocks starting at zero. The three copies use block indices 3i, 1+3j+3i and 2+3i for 0≤i<l. They are disjoint and all lie in a word of width 3b(l+R). This avoids any coprimality condition between b and three. Equation (4) gives the desired upper estimate.

If ord_p(y)=r<R, the nonzero norm of α^(3r)−1 is divisible by p. Hence q≤3rH+d ln 2. Cauchy–Davenport applied to ⌈2K⌉ copies of A on consecutive disjoint windows of width 3bl gives the whole field, since |A|−1≥p/(2K). Each copy is multiplied by a nonzero power of x. By (4), Hτ≤⌈2K⌉(q+3bH)≤(2D)^(CD). This gives the same upper bound on H(τ−T). For the lower bound apply the native upper estimate at τ. If τ<T, the difference between the defining function at T and at τ is at least H(T−τ). This proves (1).

## Removing the restriction on the residue group

In fact let G=ℤ[γ]/I be any finite quotient of size P≥2, set q=ln P and define T with this q. With absolute constants in the same range of H and b,

    −C D ln(2d) ≤ H(τ−T) ≤ C D + H (2D)^(C D).                             (5)

Keep the same A, μ and l. On the additive character group of G, multiplying a character by a unit denotes precomposition by multiplication with that unit. Set R=⌈8K³⌉. For every character with orbit length at least R under y=x^(3b), the characters zyʲχ with 0≤j<R are distinct. Averaging exactly as above supplies one j for which the long-orbit part of the nontrivial squared Fourier sum of μ*(zyʲ)_*μ is at most K²/R≤1/(8K).

Write F=P_α(Tᵇ)=Σ_i f_i T^i and A₀=Σ_i|f_i|. The polynomial F is coprime to every T^s−1 over ℚ, and A₀≤2^d exp(H) by the product formula for its coefficients. For a nontrivial character χ of y-orbit length r<R, write χ(x^i)=exp(2πiθ_i) with centered real representatives. They are periodic with period 3br. If all their absolute values in a period were less than 1/A₀, each sum Σ_i f_i θ_(j+i) would have absolute value strictly less than one. It is an integer because F(x)=0 in G, hence it would vanish. The resulting real periodic vector is annihilated by both F and T^(3br)−1 acting by the shift. Bézout would force it to be zero. The powers of x span G additively, so this would make χ trivial. Thus on every 3bR successive positions each such character has a centered value of magnitude at least 1/A₀.

Use a fresh fair binary reserve after the first 3b(l+R) positions. Its law ν has squared Fourier coefficient ∏_i cos²(πθ_i) over its sites. As cos²(πt)≤exp(−4t²) for |t|≤1/2, a reserve of 3bR⌈A₀² ln(8K²)⌉ sites makes this coefficient at most 1/(8K²) at every nontrivial short orbit. The short-orbit contribution to the nontrivial squared Fourier sum of ν*μ*(zyʲ)_*μ is at most (1/(8K²))Σ_χ|μ̂(χ)|²≤1/(8K), while the long-orbit bound can only decrease. Parseval now gives a support missing fewer than P/(4K) residues. Adding z²A covers G since |A|≥P/K. The three copies and the fair reserve are supported on disjoint physical sites. Equations (2) and (4) prove (5), absorbing the reserve into (2D)^(CD). This also accommodates fixed additive characters of y and noncyclic residue groups.
