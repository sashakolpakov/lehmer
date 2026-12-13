# A linear relative Mahler-measure error for reciprocal packets

Let A be monic and integral of positive degree a, with A(0)≠0, let A*(T)=T^a A(1/T), and let D>a. In this note m(P)=ln M(P) and both signs are allowed. We use the folded-root notation, disk factorization and the proved angular energy inequality (3) of the [moving reciprocal packet estimate](following-the-exterior-roots-of-a-moving-reciprocal-packet.md#a-bound-for-the-folded-roots). Its proof is elementary and applies to all multiplicities. The estimates below continue that numbering.

## A linear relative rate from logarithmic coordinates

In fact there is an absolute C with

    |ln M(T^D A±A*)−ln M(A)| ≤ C (a/D) ln M(A).                         (9)

Use the coprime notation E,s,K of (3), and put h=ln M(F). Work on the cover w=t+iθ, t>0, with z=exp(−w). Each nonzero disk root b has log lifts with first coordinate τ_b=−ln|b| and second coordinate in a coset of 2πZ. For a finite disk multiset Z₀ not containing zero, write n₀(w,ρ) for the number of its lifts in the Euclidean disk |v−w|<ρt. Take ρ uniform on [1/32,1/16] and ρ₂=1/16.

For each such ρ one has the exact identity

    ∫₀^∞ ∫₀^{2π} n₀(t+iθ,ρ) dθ dt/t
        = c_ρ Σ_{b∈Z₀} τ_b,       c_ρ=∫_{|v−1|<ρ Re v} dArea(v)/Re v.  (10)

Unfold the θ-period for each root. Translate by its lifted imaginary part and scale both coordinates by τ_b. This gives the right side. The constants c_ρ are bounded above and below by positive absolute constants over the interval. Multiple log lifts in a single disk, including those around a strongly contracting root, are counted.

Call a radius bad at w if strict domination |exp(−Dv) B_in(exp(−v))|<|B_out(exp(−v))| fails somewhere on the circle |v−w|=ρt. Otherwise Rouché gives n_F(w,ρ)=n_E(w,ρ), where n_F counts interior target zeros. Indeed the exponential map is analytic and locally nonsingular. Consequently

    E_ρ n_F(w,ρ) ≥ E_ρ n_E(w,ρ)−Pr_ρ(bad at w)n_E(w,ρ₂).              (11)

With absolute constants we claim

    Pr_ρ(bad at w) ≤ C K(exp(−w))/D   for t≤1,
    Pr_ρ(bad at w) ≤ C a/D           for t≥1.                          (12)

For t≤1 put z₀=exp(−w), t₀=1−|z₀|. Then (1−1/e)t≤t₀≤t and every circle point v satisfies |exp(−v)−z₀|≤e^(t/16)t/16<t₀/8. For seed poles b with |b−z₀|>t₀/2, the far-pole estimate in (5) costs at most C t times their contribution to K(z₀). There are at most C t K(z₀) near poles. For these |b|≥1/e−(1−1/e)/2>0. Choose their lift v_b with Im v_b nearest Im w. On the circle |exp(−v)−b|≥c|v−v_b|, since both real parts are bounded and the imaginary difference has modulus ≤π+1/16: on this region |1−exp(−z)|/|z| stays bounded below. Also |1−conj(b)exp(−v)|≤Ct. Thus each near pole's contribution to the supremum of −ln|B_out| averages to O(1), by averaging ln⁺[Ct/|ρt−|v_b−w||] in ρ. The total expected supremum is at most CtK(z₀). Because Re v≥(1−ρ₂)t and |B_in|≤1, Markov's inequality gives the first line of (12). We also have n_E(w,ρ₂)≤CtK(z₀), since at t≤1 there is at most one lift per near pole in the indicated disk.

For t≥1 each individual pole costs O(t) in expected supremum. Write v_m for its lifts. For every circle point v,

    |exp(−v)−b| ≥ c exp[−(1+ρ₂)t] min(1,inf_m |v−v_m|).

If the real coordinates differ by at least one, use the difference of moduli. Otherwise choose the lift with imaginary distance ≤π, and use |1−exp(−z)|≥c min(1,|z|) on |Re z|≤1, |Im z|≤π. Since |1−conj(b)exp(−v)|≤2, the circle supremum of the logarithmic inverse Blaschke factor is at most Ct plus the sum of ln⁺(1/|ρt−|v_m−w||) over all lifts within distance ρ₂t+1 of w. There are O(1+t) such lifts, and each term has ρ-average O(1/t) by integrability of ln⁺(1/|y|) on the line. Sum over the poles and apply Markov to get the second line of (12).

Integrate the rejected term in (11). On deep centers or on shallow centers with K(z₀)≤2a, (12) and (10) at ρ₂ bound its contribution by C(a/D)s. On the remaining centers K(z₀)>2a and t≤1. By (12) and n_E(w,ρ₂)≤CtK(z₀), the error density in dθ dt is at most C K(z₀)²/D≤4C(K(z₀)−a)²/D. Its integral is at most C as/D by (3), since r=e^(−t) gives dt=−dr/r. Each main term of (11) carries exactly the same positive factor E_ρ c_ρ by (10). It follows that h≥s−C as/D.

For the upper side take |y|=1 and G_y(T)=y A(T)±A*(T). At the grid T^D=y, each root z of G_y contributes ln|z^D−y|≤ln2+D ln⁺|z| to the logarithm of the product of the grid values. Hence the grid mean of ln|G_y| is at most ln M(G_y)+(a/D)ln2, also on degree-dropped nonzero fibers. Identically zero fibers may be discarded when integrating in y. Averaging sends the grid mean to ln M(F), while the mean of ln M(G_y) equals s by circle integration using |A|=|A*|. Absolute log integrability on this torus follows from factoring out |A| and a rotated |1−exp(iφ)| on each fiber. Thus h≤s+(a/D)ln2. For nonconstant coprime integral seeds Smyth bounds ln2 by an absolute multiple of s; a common reciprocal factor cancels as in (8), with residual degree and measure no larger than the originals. This proves (9), with exact equality for constant residual seeds.
