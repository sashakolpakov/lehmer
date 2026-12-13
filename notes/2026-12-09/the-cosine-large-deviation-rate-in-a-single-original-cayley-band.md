# The cosine large-deviation rate in a single original Cayley band

At a prime p let n=⌈log₂p⌉, x∈𝔽ₚ^×, S(l)=n⁻¹Σ_{j<n} cos(2πl x^j/p), and λ(l)=1−S(l). Fix 0<v<1. Define

    K(t)=ln ∫₀¹ exp(t cos(2πu)) du,       K′(t_v)=v,
    I(v)=t_v v−K(t_v),                   A(v)=I(v)+v t_v ln(1/v).

When A(v)<ln 2, at every sufficiently large prime all but at most p^{A(v)/ln 2+o(1)} multipliers satisfy

    n⁻¹ ln Pr{1−v ≤ λ(l) ≤ 1−v+2/n} = −I(v)+o(1)                       (1)

for l uniform in the full additive frequency group. The error is uniform outside the stated exceptional set. For fixed 0<κ<1/2, write γ for any exponent for which every interval of at least p^κ consecutive powers (of length at most the multiplicative order) has nonconstant additive Fourier bias ≤p^(−γ). If A(v)<γ ln 2 and γ≤1, then (1) also holds simultaneously for l=a x^s, every a≠0, and all consecutive exponent intervals of length between 2p^κ and the order of x. Bourgain supplies such a γ>0 depending only on κ. In particular A(v)=O(v² ln(2/v)) near zero by K(t)=t²/4+O(t⁴). [Bourgain, Theorem 3.2](https://www.numdam.org/item/10.1016/j.crma.2004.06.013.pdf#page=5)

At the fixed cutoff v=1/2 one has I(v)=0.26828… and A(v)=0.67007…<ln 2. Thus at each prime the full-frequency band fraction is p^{−0.387047…+o(1)} outside p^{0.966708…+o(1)} multipliers. These exponents mean I(1/2)/ln 2 and A(1/2)/ln 2, respectively. For a simple rigorous check of the strict inequality, use exp K(t)=Σ_{m≥0}(t²/4)^m/(m!)². Its first six terms and their derivatives bracket K′(1.15)<1/2<K′(1.16), with K(1.15)>0.30. The remaining positive terms and their first derivatives have sum below 10^(−7) on this interval, by their ratios. Hence A(1/2)<(1+ln 2)1.16/2−0.30<ln 2.

The result concerns the fraction for each retained multiplier separately. Earlier fixed-order moment estimates give a central limit law at every high-order multiplier and an upper tail controlled by its dissociated rank. Here the numerical rate is that for independent uniform circle phases, at a fixed deviation in a band only 2/n wide. The exceptional set may contain the small-rank marks relevant to Lehmer's conjecture. [All-multiplier moment estimates and spectral tail](../../solved-conjectures/research/lehmer-mahler-measure/gaussian-spectral-moments-of-short-geometric-progressions-in-every-prime-field.md) · [First crossings for individual spectral bands](counting-power-cayley-eigenvalues-at-a-fixed-cutoff.md#counts-in-individual-bands-of-width-2n)

## What averaging over multipliers controls

Take a fixed 0≤a<1 and put m=⌊an⌋. In this proof a denotes the overlap parameter; the multiplicative coset can be arbitrary. Consider the weighted real statistic U=(S(l)+S(l x^m))/2. Its original weights are 1/n on the n−m interior exponents and 1/(2n) on the 2m ends. Their sum is one. Let U_ind denote the same weighted sum with independent uniform circle phases at the n+m sites. For every positive integer q<p,

    0 ≤ E_full U^q − E U_ind^q,        Σ_{x≠0}(E_full U^q−E U_ind^q) ≤2n.    (2)

To see this expand into signed monomials. All coefficient weights are nonnegative and sum to one. A choice of sites and signs gives an integral signed polynomial of degree <n+m with all coefficients of absolute value ≤q. The identically zero polynomials contribute the independent mean, by coordinatewise orthogonality. Every other polynomial stays nonzero modulo p and vanishes at fewer than 2n field elements. This proves (2), including odd q. At a fixed x the Fourier coefficient one-norm of U^q as a function of l is exactly one. Thus replacing the full mean by an admissible interval mean costs at most p^(−γ), uniformly over its position and coset. The full proof uses zero error on the full group.

## Positive moments on a retained input

The independent normalized log moment generating function of n U_ind tends for fixed t to

    K_a(t)=(1−a)K(t)+2a K(t/2).

It and its first two derivatives converge locally uniformly by the explicit product formula. Write I_a(z)=sup_t(tz−K_a(t)) for 0<z<1. The function K_a is even and strictly convex, with derivative ranging from −1 to 1. For fixed ρ>0 and even q=ρn+O(1),

    lim n⁻¹ ln E |U_ind|^q = G_a(ρ)=max_{0<z<1} [ρ ln z−I_a(z)].          (3)

For completeness, the probability of a fixed small neighborhood of z has logarithmic rate tending to −I_a(z) as its radius decreases. The upper bound is the exponential Markov inequality. For the lower, tilt the independent coordinates by exp(t n U_ind), with K_a′(t)=z; their tilted mean tends to z and variance is O(1/n). Symmetry treats −z. Bounding a moment on each of finitely many small subintervals and shrinking the mesh gives (3): the integrand on |U_ind|≤δ is at most δ^q, and the end neighborhood |U_ind|≥1−δ has rate at most −I_a(1−δ), tending to −∞. The latter limit follows since every tilted variable has continuum support and K_a(t)−t→−∞. The maximizer z is unique and satisfies ρ=z I_a′(z), and G_a′(ρ)=ln z. These quantities depend continuously on a,ρ in the indicated ranges.

Write ξ=1 for the full group and ξ=γ for the orbit assertion. Fix any finite list of pairs (a,ρ) for which −G_a(ρ)<ξ ln 2, and choose B strictly between their maximum −G_a(ρ) and ξ ln 2. Except for O(n exp(Bn)) multipliers, (2) bounds the full-minus-independent error by exp(−Bn) at the neighboring even and odd integer orders ρn+O(1) required below. This follows by a union bound over the fixed finite list. Interval errors are o(exp(−Bn)), also on all admissible subintervals of length at least p^κ. On any retained input, for odd q=ρn+O(1),

    n⁻¹ ln E U_+^q = G_a(ρ)+o(1),       U_+=max(U,0).                    (4)

Indeed E U^(q−1)=exp(nG_a(ρ)+o(n)) and E U^q≥−p^(−γ) on intervals by positivity of the full odd mean; the full-group lower bound is zero. Thus 2 E U_+^q=E |U|^q+E U^q≥(E U^(q−1))^{q/(q−1)}+E U^q gives the lower rate. The upper bound is E |U|^q≤E |U|^(q−1). All errors are uniform on the retained inputs. The argument of (3) is deterministic and uses only the two weights.

For ρ=z I_a′(z), (4) and Markov give Pr(U≥z−o(1))≤exp(n[−I_a(z)+o(1)]). The corresponding local lower bound at fixed positive neighborhood radius η also follows using two additional nearby values of ρ. Give the original probability measure the density U_+^q/E U_+^q. Under this tilt the probability of |ln U_+−ln z|>η tends to zero exponentially. For the upper tail compare the moments at ρ and ρ+h: its logarithmic rate is at most G_a(ρ+h)−G_a(ρ)−h(ln z+η)<0 for small fixed h>0. For the lower tail compare ρ−h and ρ. The tilted law gives zero mass at U_+=0, so these comparisons use only positive values. Undoing the tilt bounds the original mass in the indicated neighborhood below by exp(n[−I_a(z)−ρη+o(1)]). In particular, for any prescribed small tolerance around z and its exponent, finitely many moment tests suffice. All their independent rates can be taken as close as desired to G_a(ρ).

## Crossing a single band with only polynomial multiplicity

Take v with A(v)<ξ ln 2. At a=0 and ρ₀=v I′(v) we have −G_0(ρ₀)=A(v). For every a>0 we have K_a(t)<K(t) when t>0 by strict convexity of K and K(0)=0. Hence I_a(v)>I(v), by testing t_v. As a↓0, both I_a(v) and −G_a(v I_a′(v)) converge to I(v) and A(v), respectively.

Fix any arbitrarily small tolerance δ>0 with A(v)+δ<ξ ln 2. Take a>0 so small that the latter overlap moment test has −G_a<A(v)+δ/3. Choose z>v sufficiently close to v that I(z)<I_a(v) and I(z)<I(v)+δ/3. Its local lower bound above gives, by choosing a narrow neighborhood lying wholly above v and a small enough entropy error, a lower bound exp(−n[I(z)+e]) for Pr(S>v), with I(z)+e<min(I_a(v),I(v)+δ). The contributing finitely many moment tests at a=0 also have −G_0<A(v)+δ/2, by choosing z and the tilt increments close enough. Include the upper test at a=0,z=v. We may therefore use a common exception parameter B=A(v)+δ in (2)–(4).

For an interval I omit its last m indices to form I′; at large p this retains at least half the original starts and length ≥p^κ. For the full additive law start with any l, followed by l x^s at step s, without omitting any starts. If S(l)>v and the statistic still exceeds v at step m, then U=(S(l)+S(l x^m))/2≥v. The latter event has probability at most exp(−n[I_a(v)+o(1)]) on these starts, strictly smaller in exponential scale than the preceding lower bound. Consequently at least exp(−n[I(v)+δ+o(1)]) of the starts have S(l)>v and reach S≤v within m steps. Each single step changes S by at most 2/n. The first downward crossing therefore produces a point with S∈[v−2/n,v]. Each such point can be reached from at most m starts since each of the past m displacements identifies its unique possible start. This also holds in the full additive field, where multiplication by x is bijective. The interval truncation and the multiplicity m=O(n) cost o(n) in the logarithm. Conversely the upper test at a=0,z=v bounds the band probability above by exp(−n[I(v)+o(1)]).

At this tolerance the exceptional count is O_δ(n exp(n[A(v)+δ])). Taking a sequence of tolerances decreasing sufficiently slowly with p gives the exceptional exponent and uniform o(1) in (1). All interval and coset quantifiers use the same full-frequency exceptional set. At primitive x this also describes the full multiplicative orbit, since it omits only the trivial frequency l=0, which lies outside this band for all sufficiently large p. No assertion about the existence or nonexistence of a bad multiplier at a given prime follows from the upper bound on their number.
