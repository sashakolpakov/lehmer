# A second parity lift inside the original return bridge

Let W be the signed difference of two independent fair binary words on n=2m consecutive sites. Write W(T)=U(T²)+TV(T²). For a monic integral polynomial D with D(0)=±1, let E_n(D)=−ln Pr(D divides W). Write D(T)=D₀(T²)+TD₁(T²). Suppose the two half-word evaluation maps land in an additive group with a common integer kernel Λ⊂Z^m, and every native return modulo D has U,V∈Λ. For instance take any quotient of Z[Y]/(D₀,D₁), and use powers of Y for both maps: the two components of a D-multiple vanish there. For the original field at y=x² this hypothesis requires both D₀(y) and D₁(y) to vanish; D(x)=0 alone does not suffice.

Let Π be the orthogonal projection off a rational low subspace of the target relation lattice, and Γ=ΠΛ. Assume every positive-rank-i sublattice of Γ has determinant at least exp(iw′). Its rank is b′. The projected zero event on either half is here assumed to imply divisibility by a fixed monic integral unit polynomial F(Y). A target plateau can be larger than m: embed the m coefficients by a common shift and zero padding J: R^m→R^t, and require ΠJΛ⊂Γ and the same implication for ΠJ. The case t=m uses J=I. Put

    ψ(w′)=−ln(1−exp[−exp(2w′)/(4πe)]),     C=lcm(D(T),F(T²)).

At every threshold w′, irrespective of the threshold that selected D,

    Pr(ΠJU=ΠJV=0 | D divides W) ≥ exp[−2b′ψ(w′)],
    E_n(C) ≤ E_n(D)+2b′ψ(w′).                                              (1)

In particular the cost to force the additional paired divisor is measured relative to the native return itself. It does not involve exp(E_n(D)) or an upper bound on the norm of an individual signed word.

## Proof using one joint atom

Consider the real linear map on the original coefficient vector with three components: the coefficient remainder modulo D, ΠJU and ΠJV. Let P be orthogonal projection on its row span. A joint atom is precisely an atom of PW, since the maps have the same kernel. For any coefficient vector t in the fibre (0,γ₁,γ₂), one has

    ||Pt||² ≥ ||γ₁||²+||γ₂||².

Indeed the two parity blocks of Pt give the same projected outputs as t, their input positions are disjoint, and each ΠJ is a contraction. The tilted atom inequality for independent fair differences states Pr(PW=Pt) ≤ exp(−||Pt||²/2) Pr(PW=0). It applies to this entire joint event, including the specified original return. This is (4) of “When a modular binary collision is already an algebraic collision.” Divide the sum of these bounds over γ₁,γ₂∈Γ by the all-zero atom. Even when the two labels are correlated or some pairs never occur, the result is at most (Σ_{γ∈Γ}exp(−||γ||²/2))². Apply the stable lattice Gaussian bound to exp(−w′)Γ, whose subdeterminants are ≥1, to bound the ratio by exp(2b′ψ(w′)). See “How high lattice slopes force erasures at one prime,” in the proof of (2) with parameter 1/2. Both parity polynomials at projected zero are divisible by F, hence the original polynomial is divisible by F(T²); this proves (1). The same proof applies if any original sites are frozen to zero.

## The independent degree test at this width

Put B=E_n(D)+2b′ψ(w′), b(k)=−ln[4^(−k)binom(2k,k)]. If B<n ln 2, let K be the largest integer l<n, l≥1, with l b(floor(n/l))≤B, including zero as an available choice. Then

    2 deg F − deg gcd(D,F(T²)) ≤ K−deg D.                                  (2)

Indeed a monic degree-l polynomial with unit constant term has a lattice power basis at each block of l consecutive powers. For l≤n, discard the incomplete block in the character integral for the fair return and apply Hölder over floor(n/l) complete bases. Each basis contributes independent uniform character coordinates, yielding the entropy lower bound l b(floor(n/l)). If l≥n the entropy is n ln2 by linear independence. Apply these tests to C in (1). If F is irreducible and K−deg D<deg F, then F(T²) divides D in full: every irreducible factor of F(T²) has degree at least deg F, since the square of any root has that degree, and F(T²) is squarefree. Distinct paired factors of D can account for this divisibility without a degree drop in either individual number field.

At an original slow mark with fair collision E at width N, the full comparison for an n-site mask replaces E_n(D) by at most E+C₀ min(n,deg D)ε(E/N). If n is comparable to N, h=E/N→0, E_n(D)+2b′ψ(w′)≤(1+o(1))E and deg D∼2E/ln(1/h), then K−deg D=o(deg D). Indeed l b(floor(n/l))≤B first gives l≤B/ln2 and then l≤(2+o(1))E/ln(1/h). Thus an independently supplied irreducible target factor with degree a fixed positive fraction of deg D must lift completely at that same physical window. Its existence, its degree and the size of the finite parity target are additional hypotheses. A parity ring of size one provides no nontrivial target. The conditional comparison does not supply a universal original-word growth rate.

## Counting only the new directions

Let K_D be the real kernel of the width-n remainder map for D, and let T be the map on coefficient vectors taking both projected parity outputs (ΠJU,ΠJV). Define

    s=rank(T restricted to K_D),       Γ₀=Γ²∩T(K_D).

Then (1) holds with min(s,2b′) in place of 2b′. Every possible pair of projected outputs under the original return belongs to the subgroup Γ₀, whose rank is at most min(s,2b′). The lattice Γ² has the same lower bound on all normalized subdeterminants as Γ. Indeed for a subgroup of Γ² projecting onto its first component gives a discrete subgroup of Γ. The orthogonal quotient off its kernel projects contractively to that first image; its determinant is at least the image determinant. The kernel lies in the second copy of Γ, and the product of its determinant with the orthogonal quotient determinant is the full subgroup determinant. Thus each rank-i sublattice of Γ², including any in Γ₀, has determinant at least exp(iw′). Summing the joint tilted atom estimate only over Γ₀ proves the refinement with s or the actual rank of Γ₀. It requires only the integral output labels of the true returning words, even if there are fewer labels than the subgroup.

For the fixed-point consequence require that the projected target kernel on the padded physical half-window *equals* the F-multiples as a rational space, rather than merely implying divisibility by F. This is what an accurately padded principal target plateau provides for its full trimmed generator. Since ΠJ is a rational kernel map in this assertion, the equality extends to real polynomial multiples. The joint kernel inside K_D now consists of all real C-multiples with degree below n: C=lcm(D,F(T²)), since divisibility by F in each parity lane is equivalent to divisibility by F(T²). Put d₀=min(deg D,n), k=min(deg C,n). The two remainder ranks are exactly d₀ and k by monic division, so s=k−d₀. We obtain the finite inequality

    k b(floor(n/k)) ≤ E_n(C) ≤ E_n(D)+(k−d₀)ψ(w′),        1≤k≤n.       (3)

The left inequality is the same complete-basis test as above, including k=n. No independent bound on the target rank b′ is needed. For an explicit finite ceiling, take the largest k_test in [max(1,d₀),n] satisfying the outside inequalities in (3); it bounds k even where the integer block length jumps.

Suppose ψ(w′)≤ln2−η with some fixed η>0, n comparable to N, and E_n(D)≤(1+o(1))E for h=E/N→0. From (3) first kη≤E_n(D), using b(l)≥ln2 for all l≥1. For large N this gives k<n, so k=deg C, d₀=deg D, and n/k≳1/h. Since b(l)=(1/2)ln l+O(1), rearranging (3) now gives k≤(2+o(1))E/ln(1/h). If deg D∼2E/ln(1/h), the entire new-degree budget deg C−deg D is o(deg D). Consequently for every irreducible target factor f of F with deg f>deg C−deg D, one has f(T²)|D, using the factor-degree argument after (2). This conclusion permits a change to a smaller target cutoff; for example all w′≥2 satisfy the displayed margin condition with an absolute η. The near-ceiling conclusion still requires an actual target with the stated principal kernel, measured at the specified half-width. It does not bound the size of a coprime resultant or force such a target factor to exist.
