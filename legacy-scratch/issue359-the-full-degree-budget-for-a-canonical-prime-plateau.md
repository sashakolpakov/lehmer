# When the canonical prime plateau is the marked minimal polynomial

Let x be a high-order mark at an odd prime p, N=ceil(log₂p), and h=E_N(x)/N sufficiently small in the full plateau theorem. At its t-site plateau the rational minimizing span is
    V=T^a D·Q[T]_{<b},     b=t−c_t,      N≤b≤t≤N+CE_N(x),
where D is the trimmed monic unit relation, c_t is the codimension and a+deg D≤c_t. Let Π be orthogonal projection off its real span. Every nonzero vector of the projected lattice of integral modular returns has norm strictly greater than e^v, where v=(ln 2)(ln p)/(8E_N(x)) is the actual cutoff. In particular 1/v=(8/(ln 2)²+o(1))h as p→∞. The search starts at N+ceil(C₀E_N(x)), so b≥N on this choice. The saturated generator gives D(x)=0. Also at every mask J of the first N positions,
    E_J(x)≤E_J(P)≤E_J(D)≤E_J(x)+C min(|J|,deg D)ε(h)               (1)
for every monic irreducible marked factor P of D. The middle inequality is divisibility, and the first follows by reduction since P(x)=0. More generally, the first inequality always holds for any monic native unit P with P(x)=0, even before knowing that P divides D. [Original plateau and mask comparison](../research/lehmer-mahler-measure/how-much-an-added-block-reduces-collision-at-a-slow-prime-multiplier.md#paying-for-the-degree-of-the-selected-polynomial)

Take any monic irreducible unit P of degree d and logarithmic Mahler measure H with P(x)=0. Put D₀=|disc P|^{1/d}, g=ln(d/D₀), and d_D=deg D. If H is bounded above by a sufficiently small fixed absolute constant, then
    d_D ≤ C d(1+g⁺),   g⁺=max(g,0).                                 (2)
Indeed d_D≤N, and the initial d_D sites are independent in Z[T]/D. Hence d_D[ln2−Cε(h)]≤E_{d_D}(x)≤E_{d_D}(P). If d_D<d the estimate is immediate. Otherwise use the finite native upper E_m(P)≤mH+(d/2)ln(m/D₀)+Cd for m≥d. Absorbing the height term gives d_D/d≤C[1+g⁺+ln(d_D/d)], hence (2). This uses only the initial observed mask. [Finite discriminant entropy upper](../research/lehmer-mahler-measure/how-soon-even-and-odd-binary-powers-have-a-crossing-collision.md)

## All shifts inside the actual principal span

Work on the B=b+d_D consecutive sites starting at a. All of V is supported there and, after undoing the shift, it is exactly the space of real D-multiples of degree below B. Let W be a nonzero integer polynomial of degree u<B with W(x)=0. Set k=min(B−u,d_D−deg gcd(W,D)), using the monic rational gcd. Then either D|W over Q, or
    (B−u) e^{2v} < k ||W||_{∞,circle}².                                (3)
The coefficients of all B−u shifts W,TW,… are integral modular returns when padded to the actual span. If D does not divide W, none belongs to V because D has unit constant term. Their projected norms therefore all exceed e^v. On the other hand the matrix M of these projected columns has rank k: its kernel consists of the polynomials A of degree below B−u with (D/gcd(W,D))|A. The convolution matrix of W before projection has operator norm ≤||W||_{∞,circle} by Parseval on the unit circle. Consequently its projected Hilbert–Schmidt norm squared is ≤k||W||_{∞,circle}². Summing the strict column lower bounds proves (3). In contrast to the single sparse-vector test, this charges every allowable translate of one W in the original plateau.

There is also a volume constraint, exact on the marked divisor. For monic integral W let L_G(B) be the lattice of all integral coefficient multiples of a monic G below degree B, with the zero lattice of determinant one. Put G=lcm(W,D), monic. On these B sites, ker(Π|L_W(B))=L_G(B). Since V is rational, its projected image is a discrete rank-k lattice. The lattice volume bound for this projection gives
    det L_W(B) / det L_G(B) ≥ det(ΠL_W(B)) > exp(vk)                  (4)
when k>0. First project orthogonally off span L_G(B) within span L_W(B). A basis of the primitive kernel extends to a basis of L_W(B), so volume divides exactly by det L_G(B) at this first projection. The remaining projection off V can only contract the resulting k-dimensional volume. The strict inequality is the full quotient-slope condition. In particular for a marked factor W=P of D, when d_D>d one has G=D, k=d_D−d and the first inequality in (4) is equality because V is contained in span L_P(B). Thus the projected determinant is a ratio of the two native coefficient-kernel determinants at precisely the same physical width.

## Stabilization

In particular D=P whenever B>d and (B−d)e^{2v}≥d_D||P||_{∞,circle}². This follows by (3), since the alternative is D|P and D is monic nonconstant. In the marked-factor case d_D−d can replace d_D. For every fixed nontorsion unit P of sufficiently small H, consider any reductions at increasingly large primes of order >sqrt p in the slow regime. By (2) the degree d_D is bounded at this fixed P. The width B≥N tends to infinity, while ||P||_{∞,circle} and d are fixed. Thus at every sufficiently large such prime the complete plateau equals P. If desired, the slow-regime size itself follows for fixed sufficiently small H by E_N(x)≤E_N(P)≤NH+O_P(ln(2N)); the order and prime hypotheses are still required. The criterion is uniform as written but the implied onset at a fixed source can be large. For example ||P||_{∞,circle}≤2^d exp(H) gives an explicit sufficient threshold, not a degree-free discriminant bound.

In particular a proposed discriminant-deficit upper for all canonical plateaus at arbitrarily large high-order reductions would also be an upper bound for the underlying fixed near-one units whenever such reductions are available. This argument does not use a degree-independent sparse multiple or bound g⁺ from above. At a moving source the exact alternatives (3) and (4) remain: at least one of a long width, a small convolution norm or a sufficiently small determinant ratio forces the extra polynomial to disappear.

## The full degree and height budget at a moving source

From now on take a marked irreducible P|D and put F=D/P, r=d_D−d, L₀=ln(1/h), E=Nh. For r>0 the same minimizing span gives both finite inequalities
    (v−H−1/2)r < (d/2)g+(d−1)H ,
    (v−H)r+(B−d_D)ln M(F) < (d/2)[ln(B/d)+g]+(d−1)H .              (5)
The first inequality controls the degree of the entire remaining factor, including all torsion and repeated factors. The second charges both its height and degree at once. For r=0 the bounds hold nonstrictly.

For every integer q≥d let A_q be the matrix of the first q remainders in the integral power basis of P. The first d columns are the identity. Thus the integral kernel is primitive, and its covolume det L_P(q) is sqrt(det(A_q A_qᵀ)): this follows by writing the kernel as the graph of the negative remaining columns over the last q−d coordinates, then using det(I+CCᵀ)=det(I+CᵀC). In all d complex embeddings the Vandermonde change of basis has squared absolute determinant |disc P|, and the squared row norm at z is at most q max(1,|z|)^{2(q−1)}. Hadamard gives
    ln det L_P(q) ≤ (q−1)H+(d/2)[ln(q/d)+g].
For every monic integral G of degree ≤q, Gauss division shows that its successive shifts give a lattice basis for L_G(q). Each Gram–Schmidt length is the minimum of ||GQ||₂ over monic real cofactors Q of the corresponding degree. Here ||·||₂ of power coefficients is the circle L² norm and dominates the Mahler measure by Jensen. Since M(Q)≥1, it follows that ln det L_G(q)≥(q−deg G)ln M(G), with no condition on root multiplicities.

Use the exact case W=P of (4) with q=B and G=D in these estimates. Since ln M(D)=H+ln M(F), subtraction leaves the second line of (5). For the first line place only the q=d_D consecutive sites at the beginning of the inner B-block. The integral P-multiples there form L_P(d_D) of rank r; after padding by T^a all are original modular returns, and none of their rational span except zero belongs to V because their degrees before padding are <d_D. Therefore exp(vr)<det(ΠL_P(d_D))≤det L_P(d_D) if r>0. Insert q=d_D=d+r in the native upper and use ln(1+r/d)≤r/d. If r=0 the nonstrict statements follow from the same native estimates and det L_P(d)=1.

In particular, along h→0 define g_* = g+2(1−1/d)H≥0 (the upper at q=d). Uniformly for each marked P the complete surplus satisfies
    d_D−d ≤ [4/(ln 2)²+o(1)] h d g_* .                               (6)
Here v=(ln 2)ln p/(8E)=(1+o(1))(ln 2)²/(8h), and H≤ln M(D)=O(h). A marked P is nontorsion at these large primes: a marked cyclotomic order is a multiple of ord_p(x)>sqrt p, forcing its degree ≥sqrt(ord_p(x)/2)>d_D. On putting L=ln(N/d), the merged-power estimate on one nontorsion irreducible gives
    E_N(P)/d ≥ L[ln L−ln ln L−O(1)]/(4 ln 2).
The original full mask gives E_N(P)≤E+C d_D ε(h); the archived d_D≪E/L₀ implies that the error is o(E) and that L≥L₀+ln L₀−O(1). Combining with (6) gives the full-degree bound
    d_D ≤ [4 ln 2+o(1)] E/(L₀ ln L₀) + [4/(ln 2)²+o(1)] h d g_* .     (7)
The o(1) terms are uniform over the marks and their marked factors as h→0. In particular the whole plateau, irrespective of other factors, inherits the leading upper in (7) if h d g_*=o(E/(L₀ ln L₀)). If d_D≥c E/L₀ for some fixed c>0, (6) and d=O(E/(L₀ ln L₀)) force g_*≳_c (ln L₀)/h for every marked factor. Even a fixed-factor violation d_D≥(4 ln 2+c)E/(L₀ ln L₀) requires g_*≳_c 1/h for each marked P. The estimates give necessary arithmetic conditions; an upper bound excluding these discriminant deficits at all moving sources remains open.

[Original minimum and its strict positive-rank output slopes](../research/lehmer-mahler-measure/what-many-simultaneous-power-relations-cost-in-one-binary-word.md#bounding-codimension-from-the-word-itself). The merged-power estimate used in (7) is (4) of “Merging congruent power relations on one original word.”
