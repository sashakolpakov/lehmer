# The cost of a cyclotomic period in an original fair word

Let ζ_q be a primitive qth root, E_n(q) minus the logarithm of the collision probability of its n-site fair binary word, and u(q)=exp(−E_q(q)). There are absolute c,C>0 such that for all q,n≥1 one has
    E_n(q) ≥ c min(n,q).                                               (1)
If all prime divisors of q exceed y≥2, then E_n(q)/n≥ln2−C/√y whenever n≤q. Consequently every cyclotomic factor Φ_q of the full polynomial D at an original slow prime mark of width N and fair collision entropy E must have q≤C E when E/N is sufficiently small. There is no assumption on q/φ(q).

## The equal-lane event

For a squarefree t let ν_t be the distribution of the signed difference at all t sites. Adjoin a new prime p. The pt sites are all products of the two roots' powers, after reordering via CRT. The p resulting independent signed t-site endpoints are the coefficients of a polynomial of degree <p in ζ_p over Q(ζ_t). Since its minimal polynomial there is 1+T+…+T^{p−1}, their sum with these powers vanishes exactly when all p coefficients coincide. Hence u(pt)=Σ_a ν_t(a)^p, where ν_t(0)=u(t).

Use the real Euclidean structure on the tuple of all complex embeddings, with squared norm Σ_σ|σa|² (conjugate pairs are counted twice). The t evaluation columns form a tight frame of bound t by orthogonality of the distinct primitive Fourier rows. Thus the normalized evaluation map (all embeddings divided by √t) is a coisometry onto its real image. Its adjoint identifies it with an orthogonal projection of Z^t. The projected signed-atom estimate gives
    ν_t(a)/u(t) ≤ exp[−Σ_σ |σa|²/(2t)].
For completeness, at any real tilt s_j=⟨v,a_j⟩ along the normalized columns, the modulus of the tilted fair-bit difference factor is cos²(θ_j/2)+sinh²(s_j/2). Expand the product of these sums in the tilted Fourier inversion bound. For a subset of correction constants, the integral of the remaining cos² factors is the remaining-word zero probability; it is ≤2^{number omitted}u(t) because each omitted signed digit vanishes with probability 1/2 independently. Summing the expansion bounds the ratio at normalized b by exp(−⟨v,b⟩)∏[1+2sinh²(s_j/2)]=exp(−⟨v,b⟩)∏cosh(s_j). Apply cosh x≤exp(x²/2), tightness and v=b. [Projected atom estimate](../research/lehmer-mahler-measure/when-a-modular-binary-collision-is-already-an-algebraic-collision.md#bounding-each-projected-atom-relative-to-the-zero-atom)

In particular u(pt)/u(t)^p ≤ Σ_{v∈Λ_t} exp(−p||v||²/2), where Λ_t is the normalized lattice of all integers in Z[ζ_t]; this also holds at t=1 using Z. We next bound this theta sum.

## Summing all prime steps

Let d_t=φ(t), R_t=t/d_t. For a prime l|t take the first l−1 powers at ζ_l, with all embeddings scaled by 1/√l. Their Gram matrix is I−11ᵀ/l; the determinant of its j×j leading block is 1−j/l. Thus the Gram–Schmidt lengths (in reverse listing) are sqrt(a/(a+1)), a=1,…,l−1. The products of the power bases over distinct l|t form an integral basis of Z[ζ_t]: they span all products since each prime factor has its monic relation, contain every power of ζ_t by CRT, and number exactly φ(t). The embedding Gram matrix is the tensor product of the prime Gram matrices, since embeddings are independently indexed. In lexicographic order the triangular tensor product of their QR factors shows that the lengths h_i for the product basis are all corresponding products of prime lengths, counted independently.

Summing lattice coefficients in reverse triangular order (first sum the coordinate whose associated column has only its own uneliminated row) and bounding each possibly shifted one-dimensional Gaussian sum by its value at zero gives
    ln Σ_{v∈Λ_t}exp(−p||v||²/2) ≤ Σ_{i≤d_t} ln(1+C/(√p h_i)).
Indeed the centered one-dimensional sum is ≤1+sqrt(2π)/(√p h_i) by integration. Since sqrt(1+1/a)≤1+1/(2a), the average of 1/h_i is at most
    exp[ (1/2) Σ_{l|t} (ln l+1)/(l−1) ].
If all l|t lie in (y,p), Mertens' first theorem bounds Σ_{l|t} ln l/(l−1)≤ln(p/y)+C: the analogous full prime sum with denominator l is ln x+O(1) through x, and Σ ln l/[l(l−1)] converges. Also Σ_{l|t}1/(l−1)≤ln R_t+C by summable O(1/l²) errors. We obtain
    ln [u(pt)/u(t)^p] ≤ C d_t sqrt(R_t/y).
Here and below the C are absolute. [Mertens' prime logarithm estimate](https://www.ams.org/bookstore/pspdf/gsm-160-prev.pdf#page=10)

Adjoin the prime factors of a rough squarefree q in increasing order, starting at t=1 with u(1)=1/2. In E_t(t)/t, the loss at each step is at most C/(p√(y R_t)). Since R_{pt}=R_t/(1−1/p), one has
    1/(p√R_t) ≤ 2(R_t^{-1/2}−R_{pt}^{-1/2}).
All losses together are ≤2C/√y. For non-squarefree q, write v=rad(q), h=q/v. The substitution identity Φ_q(T)=Φ_v(T^h) gives h independent v-site words in the full period, hence E_q(q)/q=E_v(v)/v. For n≤q tile the q sites into floor(q/n) blocks of n and one remainder. Entropy subadditivity and the trivial remainder bound show floor(q/n)(n ln2−E_n(q))≤q ln2−E_q(q). Since n floor(q/n)≥q/2, this proves the rough-order assertion.

## All orders and the original prime

Choose once and for all Y so large that the rough-order rate at a full period exceeds (ln 2)/2. Write q=q₀q₁ with every prime divisor of q₀ at most Y, and every prime divisor of q₁ larger than Y. At the full period the CRT grid again gives q₀ independent q₁-site words weighted by powers of ζ_{q₀}. Keep just φ(q₀) consecutive powers of ζ_{q₀}. They are linearly independent over Q(ζ_{q₁}) since the field degree is φ(q₀q₁)/φ(q₁)=φ(q₀). The collision probabilities of these retained words therefore multiply, and adding the other independent sites cannot decrease collision entropy. This proves
    E_q(q)/q ≥ (φ(q₀)/q₀) E_{q₁}(q₁)/q₁ ≥ (ln2/2)∏_{p≤Y}(1−1/p)>0.
It includes either component equal to one. For n≤q, subadditivity and monotonicity give E_q(q)≤ceil(q/n)E_n(q), hence (1). For n≥q monotonicity suffices.

At a high-order original slow prime mark, the all-mask comparison gives E_N(D)≤E+C deg(D)ε(E/N)=(1+o(1))E as E/N→0. A factor Φ_q gives E_N(q)≤E_N(D). Applying (1) proves the claimed order ceiling, also for repeated factors. This bounds each torsion order separately, not the sum of their degrees. In particular, taking rough squarefree q with q/φ(q)→∞ yields actual fair E_q(q)/q→ln2 if the least prime divisor tends to infinity. Universal finite upper bounds nH+C d ln(2+n/d) therefore fail for the individual cyclotomic inputs H=0. The result neither constructs a nontorsion counterexample nor yields a uniform Lehmer gap.
