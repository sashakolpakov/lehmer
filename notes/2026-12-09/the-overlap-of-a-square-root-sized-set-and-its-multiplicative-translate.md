# The overlap of a square-root-sized set and its multiplicative translate

Let p be prime, q=ln p, m=⌊√q⌋ and t=⌈q/8⌉. Retain x∈𝔽_p of order above √p if the first m powers of x give at most exp(m/2) distinct binary subset sums. Define

    B_j(r) = {h∈𝔽_p : ‖hx^i/p‖≤r for 0≤i<j}.

Use the least r such that |B_t(r)|≥√p and put B=B_t(r). The choice of B uses only the finite field. For every sufficiently large prime and every retained x the signed prefix has a marked monic irreducible unit factor P of degree d≤m and H=ln M(P)<ln 2. For every such factor and every integer 0≤u≤t,

    ln(|B| / |B ∩ x^(−u)B|) = u H + O(d ln(2d)).                        (1)

In particular, H is determined up to O(ln ln p/√ln p) by the overlap at u=t. Also |B+B|≤|B| exp(O(d ln(2d))). An earlier count at one width and prescribed radius recovers the recurrence from a nonzero start. Taking a ratio of counts at the radius defined here cancels the degree term. [Fixed radius and width](../../solved-conjectures/research/lehmer-mahler-measure/recovering-a-common-integer-recurrence-from-one-narrow-orbit.md) · [Existence of the prefix factor and the bound on H](../../solved-conjectures/research/lehmer-mahler-measure/when-a-fixed-algebraic-unit-forces-logarithmically-many-punctured-eigenvalues.md#one-common-prime-set-for-growing-prefixes)

## A uniform count at varying lengths and radii

Let P be monic irreducible of degree d with unit constant term and P(x)=0 modulo p. If j≥2d and 0<r<1/2 with r‖P‖₁<1, then

    max(1, p[r/(4d)]^d exp(−jH)) ≤ |B_j(r)|
       ≤ max(1, p[4(d+1)r]^d exp(−(j−2d+1)H)).                          (2)

Each successful start gives an exact integer recurrence on its centered representatives z_i=[h x^i]_p. Every recurrence sum is divisible by p and has absolute value at most rp‖P‖₁<p. Let A be the integral shift of the vector of d consecutive observations defined by P. If a nonzero start exists, its initial vector v is nonzero. The d vectors v,Av,…,A^(d−1)v are rationally independent, since a nonzero polynomial of degree below d is coprime to P and invertible at A.

For J=j−d+1 let K be the symmetric convex body of real initial d-vectors whose first J observations under this recurrence have absolute value at most rp. The lattice Λ of integer vectors reducing to the line through (1,x,…,x^(d−1)) has determinant p^(d−1). The d shifted vectors lie in Λ∩K. Their fundamental parallelepiped lies in dK. Counting points in each coset of the lattice they generate gives |B_j(r)|≤(d+1)^d vol(K)/p^(d−1). [Coset volume estimate](common-dilations-of-logarithmic-power-segments-into-shrinking-intervals.md#a-rank-bound-at-every-prime-and-its-consequence-for-the-cayley-graph)

The first and last d observations bound the coordinates of v and A^(J−d)v by rp. Stack I and A^(J−d). The sum of the squares of their d-row minors equals det(I+(A^(J−d))ᵀ A^(J−d)). Its square root is at least exp((J−d)H), since the product of the top k singular values bounds the spectral radius on the kth exterior power, with k the number of expanding conjugates. Of the at most 4^d minors one has absolute value at least 2^(−d) exp((J−d)H). Hence vol(K)≤(4rp)^d exp(−(J−d)H). This proves the upper bound when a nonzero start exists. Otherwise |B_j(r)|=1.

For the lower bound, take the character torus of ℤ[α], P(α)=0, in real and complex trace coordinates modulo the trace-dual lattice. Use the box with |σy|≤r/(4d) min(1,|σα|^(−(j−1))) per embedding. Differences change the first j trace observations by at most r/2. A difference in the trace dual has integral traces of magnitude below one on the power basis, so all vanish and the difference is zero. Hence the box embeds. The trace dual has covolume 2^(−r₂)/√|disc P|≤1, with r₂ complex places. The normalized volume is therefore at least (r/(4d))^d exp(−jH). The p characters obtained by reducing α to x form a subgroup. Some translate of the box contains at least p times its volume in subgroup points, by Haar averaging. Subtract one of those points to place that many distinct characters in B_j(r). Zero always belongs to B_j(r).

## Choosing the radius by counting

Write E_j(r)=q+d ln r−jH. Equation (2) gives

    ln|B_j(r)| = max(0,E_j(r)) + O(d ln(2d)+dH).                         (3)

For retained x take a factor P of one trimmed signed return at the prefix. Every other signed return G at x must vanish at the root of P, since otherwise its resultant would be nonzero, divisible by p, and at most m^d M(P)^m≤m^(3m/2)<p. Thus all prefix coincidences lift. The bound H<ln 2 then follows from the native collision estimate in the linked prefix theorem. This part of that theorem requires no exceptional-prime deletion.

Compare r₋=exp(−3q/(4d)) and r₊=exp(−q/(4d)). Throughout this interval and at 2r₊ the inequality r‖P‖₁<1 holds for large p. Indeed ln‖P‖₁=O(√d ln(2d)+1)=o(√q) uniformly for d≤m and H≤ln 2, by the discriminant bound on the unit-circle maximum followed by Parseval. [Coefficient estimate (5)](the-least-torus-measure-of-a-second-section-through-a-marked-power.md#a-lower-bound-independent-of-the-second-degree)

Since tH≤(ln 2/8+o(1))q, (3) gives fewer than √p points at r₋ and more than √p at r₊. At a jump at most 2t frequencies enter, since at any one site each signed integer value determines exactly one h. Thus √p≤|B|<√p+2t and

    q + d ln r − t H = q/2 + O(d ln(2d)).

Also B∩x^(−u)B=B_(t+u)(r) for 0≤u≤t. The exponent E_(t+u)(r)=q/2−uH+O(d ln(2d)) stays positive uniformly. Comparing (3) at t and t+u proves (1). Finally B+B⊂B_t(2r), and (3) gives the doubling bound.

## The same measurement from two graph spectra

On the additive group use the undirected Cayley multigraph with steps ±x^i for 0≤i<j. Write N_j(v) for the number of normalized Laplacian eigenvalues at most v, including the trivial zero. Define v to be the smallest threshold where N_t(v)≥√p. For this one threshold, held fixed as the graph changes,

    ln(N_t(v) / N_(t+u)(v)) = u H + O(d ln(2q))             (0≤u≤t).      (4)

Indeed the eigenvalue at h is the average of 1−cos(2πhx^i/p). Since 8‖y‖²≤1−cos(2πy)≤2π²‖y‖², its sublevel set at v′ contains B_j(√(v′/(2π²))) and lies in B_j(√(jv′/8)). At all v′ between r₋² and r₊² these radii obey the hypothesis of (2), including the factor √j. Consequently ln N_j(v′) differs from max(0,q+(d/2)ln v′−jH) by O(d ln(2q)) on this range. At j=t the endpoint counts bracket √p.

For clarity the nonzero eigenvalues at width t have multiplicity exactly two for large p here. If h,h′≠0 give the same eigenvalue, the sums of pth roots of unity over the two scaled symmetric step lists agree. The only rational relation in degrees 0 through p−1 is a multiple of 1+X+…+X^(p−1). Both lists omit zero, so their multiplicities agree at every residue. In 𝔽_p^× modulo sign, the ratio h′/h therefore preserves the first t powers of x. These are a proper interval in a cyclic subgroup of order at least ord_p(x)/2>2t. A translation preserving that interval fixes its unique first point whose predecessor is outside, so the ratio is trivial modulo sign. Conversely h and −h always give the same eigenvalue, and only h=0 gives zero. Hence √p≤N_t(v)<√p+2. At that threshold the exponent at j=t is q/2+O(d ln(2q)), so it stays positive up to j=2t. Subtracting the two counts proves (4). A uniform inequality N_(2t)(v)≤p^(1/2−δ) gives the same criterion below using only the spectra of two finite graphs. [Earlier fixed-exponent criterion for the first Laplacian eigenvalue](../../solved-conjectures/research/lehmer-mahler-measure/which-prime-field-cayley-graphs-have-polynomially-small-gaps.md)

## The remaining finite-group problem

Lehmer is equivalent to the existence of a constant δ>0 and a density-one set of primes such that for all sufficiently large p in that set and all retained x,

    |B ∩ x^(−t)B| ≤ p^(1/2−δ).                                            (5)

A positive Mahler gap implies (5) by (1). Conversely, if Lehmer fails, for every arbitrarily small fixed H_* there is a finite list of units with H<H_* supplying high-order reductions on a positive lower dyadic proportion of primes. They pass the prefix test for all sufficiently large primes by the archimedean support bound for each fixed source, which also supplies a fixed signed return vanishing at that source. Equation (1) then violates (5) when H_*<4δ. [High-order reductions on a positive proportion of primes](testing-lehmer-only-at-orders-above-any-fixed-power-of-the-prime.md#a-direct-proof-with-a-finite-list-also-at-completely-split-primes)

The sets in (5) have size near √p and small additive doubling. A power saving on their intersection with this particular multiplicative translate remains open. An ordinary interval around zero of length √p overlaps its double in order √p points. Thus an estimate using only size and additive doubling would lose the information supplied by consecutive powers of x.

## How many dilations can have a large overlap?

Put n=|B| and D=|B+B|/n. For 1≤K≤p^(1/10), let R consist of all y≠0 with |B∩yB|≥n/K. For the B above, at every sufficiently large prime,

    |R| ≪ D^6 K³.                                                         (6)

Indeed, summing |B∩yB|−1 over y≠0 counts the (n−1)² ordered pairs of nonzero points of B, so |R|≤2Kn. For y∈R put S=B∩yB. The Ruzsa triangle inequality gives |B−yB|≤|B−S| |S−yB|/|S|≤D²Kn, using B=−B. On the grid B×B take all lines with slope in R that meet the grid. Each slope contributes exactly n² incidences and at most D²Kn lines. The total line count L is at least n if R is nonempty, and at most 2D²K²n². In particular nL≪p² because n≈√p and D=exp(O(d ln(2d)))=p^o(1). The Cartesian product incidence theorem gives n²|R|≪n^(5/4)L^(3/4)+L. Since L≤D²Kn|R| and D²K=o(n), the final term is absorbed. Substituting this upper bound for L in the first term proves (6). [Stevens and de Zeeuw, Theorem 4](https://arxiv.org/pdf/1609.06284#page=3)

For fixed 0<δ≤1/10, this gives at most p^(3δ+o(1)) exceptional dilations at overlap threshold n p^(−δ). It holds for the actual set at every retained x. For the particular shift x^(−t), (1) and Dobrowolski's bound already give an upper bound of the form n p^(−c(ln ln(3m)/ln(3m))³) for an absolute c>0. The error d ln(2d) is negligible compared with t(ln ln(3m)/ln(3m))³. A fixed positive exponent for this prescribed shift is the outstanding improvement. [Dobrowolski, *On a question of Lehmer*](https://www.impan.pl/en/publishing-house/journals-and-series/acta-arithmetica/all/34/4/102213/on-a-question-of-lehmer-and-the-number-of-irreducible-factors-of-a-polynomial)
