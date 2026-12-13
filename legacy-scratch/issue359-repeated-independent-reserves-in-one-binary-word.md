# Two independent alphabets on a reserved part of one binary word

Use the notation of [the biased packet estimate](issue359-biased-packets-of-one-original-binary-word.md). Thus p is prime, m=ceil(log₂ p), ord(x)>√p, E=−ln u is the fair modular collision entropy, and h=E/m is sufficiently small. Let V be the whitened d-row remainder matrix of the full double-width plateau, so VVᵀ=I. Write v_i for its columns (indexed from zero), T for the sum of the absolute d-minors, and S(K) for the binary sums on a mask K.

For all sufficiently large p there is a partition into J and its complement K, and sets B⊂S(J), A⊂S(K) such that addition is injective on A×B and, with absolute constants,

    |J| ≤ 16d/h,    ln|A| ≥ E−Cd,    ln|B| ≥ ln T−d ln(E/d)−Cd.       (1)

One may keep a singleton B if its bound is negative. The same A is available with every reserve letter. The packet estimate gives ln T≥(d/2)ln(1/h)−O(d), so the last bound in (1) is at least (d/2)ln[d²/(hE²)]−O(d). Counting the whole support by biased packets pays only half as much in d ln(E/d).

## Choosing the reserve

Take θ=d/E≤1/8, by the plateau degree bound. Start by including each site in J independently with probability θ. The reserve volume T_J, the sum of the absolute d-minors on J, has mean θᵈT. Weight each mask by T_J/(θᵈT). Equivalently, plant a basis I with probability |det V_I|/T, reserve every site in I, and include each other site independently with probability θ. This follows by expanding T_J and conditioning the ordinary Bernoulli mask on containing I.

The weighted probability of T_J<θᵈT/8 is at most 1/8, and the expected |J| is at most d+θm. Let u(K) be the fair collision at sites K. Deleting any one site can at most double u(K), since the two bits at that site match with probability 1/2 independently of the other sites. Given I, take an ordinary Bernoulli-θ mask J₀ and reserve J=I∪J₀. Then u(Jᶜ)≤2ᵈu(J₀ᶜ). The unplanted average of u(J₀ᶜ) is exactly the probability that two fair words of Boolean noise correlation θ have equal endpoints. Indeed, keep the first word's bit on every deleted site and resample it elsewhere. Apply Bonami–Beckner to each fiber and interpolate the first and second probability moments. This gives

    E_mask u(Jᶜ) ≤ 2ᵈ u^((1−θ)/(1+θ)) ≤ 2ᵈ exp(−E+2d).              (2)

Markov with factor eight, separately for |J| and u(Jᶜ), leaves a common mask satisfying all three bounds. In particular |J|≤8(d+θm)≤16d/h and −ln u(K)≥E−O(d).

## Packing and independent addition

Center each restricted word by subtracting half of the columns on its own mask. A fair word on K has expected squared centered norm at most d/4, so at least 3/4 of its mass lies in the radius-√d ball. Take the modular endpoints of words in this ball as A and fix one such representative for each. Cauchy–Schwarz gives |A|≥(9/16)/u(K).

Let Z_J=Σ_{i∈J}[−v_i/2,v_i/2], of volume T_J. Each z∈Z_J is the centered mean of independent reserve digits of suitable biases. Their expected squared deviation is at most d/4, so one binary reserve word lies within √d of z. All z have norm ≤√|J|/2 by contraction of V.

Let Γ=V{a∈ℤᵐ: Σ_i a_i x^i=0 mod p}. Take a maximal family of centers from Z_J separated by more than 4√d in the quotient metric modulo Γ. The balls of radius 4√d around the centers and their Γ-translates cover Z_J. Only translates of norm ≤√|J|+4√d≤8√(d/h) can intersect Z_J. Every rank-j sublattice of Γ has determinant ≥exp(wj), w≥a₀/h, by padded plateau stability. The weakly stable Gaussian estimate in the packet proof, here with Gaussian parameter squared 64π/h, bounds the number of such translates by exp(d)[1−exp(−e^(2w)h/(128πe))]^(−d) ≤(2e)ᵈ for sufficiently small h. Each covering ball has volume at most (4√(2πe))ᵈ. Hence the number of centers is at least T_J exp(−Cd).

Round each center to one reserve word as above and use its modular endpoint as a B letter. A field collision between different centers would make the two combined centered word vectors differ by an element of Γ. Each combined word lies within 2√d of its center, contradicting their quotient separation. Thus all B letters are distinct and the translates of A are disjoint. Within any translate, the A endpoints themselves were distinct. The lower bound for T_J proves (1).

Under independent uniform choices of the two letters the collision entropy is exactly ln|A|+ln|B|. The fair law on all original bits can assign different masses to those endpoints. The argument leaves open an improvement of the fair collision entropy at this same width.

## Repeating the reserve choices on disjoint sets of sites

Keep a single mask J, the free mask K, and the same alphabet A from (1). Give J any ordered partition into sets J₁,…,J_t. Define C₀ to be the closed Euclidean radius-√d ball and C_i=C_{i−1}+Z_{J_i}. Let π be the quotient map from ℝᵈ to ℝᵈ/Γ and v_i the Haar volume of π(C_i). Use the Haar measure whose mass on a lattice fundamental domain is its Euclidean volume. The lattice Γ has full rank: the first d remainder columns form an integral basis, and the modular relation lattice contains pℤᵐ. Each C_i and its image are compact, so the volumes exist; also v₀>0.

There are alphabets B_i⊂S(J_i) for which addition on A×B₁×⋯×B_t is injective and

    |B_i| ≥ v_i/(5ᵈ v_{i−1}),     Σ_i ln|B_i| ≥ ln(v_t/v₀)−td ln 5.    (3)

At stage i put C=C_{i−1}. From π(Z_{J_i}) choose centers pairwise separated in the sense that no difference of distinct centers belongs to π(4C). A maximal such finite collection exists: translates of π(C₀) about separated centers are disjoint and all have positive Haar volume in a compact torus. Thus the greedy procedure must terminate. By maximality π(Z_{J_i}) is covered by the translates of π(4C) about the centers. Adding π(C) shows that translates of π(5C) cover π(C_i). For every Borel subset D of this torus the multiplication-by-five map can increase its volume by at most 5ᵈ: use Haar preservation under its inverse image and take the union of the 5ᵈ translates of D by its finite kernel. Apply this to D=π(C), using the usual scalar dilation of the convex body C. The number of centers is therefore at least v_i/(5ᵈv_{i−1}).

Round each center to an original binary word on J_i at Euclidean distance ≤√d as in (1). Every earlier *actual* combined centered word lies in C, since the free representative is in C₀ and all earlier reserve words, however chosen, belong to their respective zonotopes. A collision involving different centers would put their difference in π(2C+2C₀)⊂π(4C). If the centers agree, injectivity reduces to the preceding stage. This proves (3) for every group simultaneously. All centers can be rounded independently at every stage; the earlier alphabets never change.

The total geometric budget satisfies

    ln(v_t/v₀) ≥ ln T−d ln(E/d)−Cd.                                    (4)

Indeed C_t=C₀+Z_J has Euclidean volume at least T_J. Any two of its points identified by π differ by a vector of Γ of length at most 2√d+√|J|≤8√(d/h). The lattice bound in the proof of (1) gives at most (2e)ᵈ such vectors, including zero. Integration of the multiplicity over a fundamental domain therefore gives v_t≥T_J/(2e)ᵈ. Since v₀≤vol(C₀)≤(√(2πe))ᵈ, the chosen lower bound T_J≥θᵈT/8 proves (4).

For a chronological choice, read the sites of J in their original increasing order. Stop the next group when its cumulative quotient volume first reaches 10ᵈ times its value at the preceding stop. Adding a single column segment multiplies the volume by at most 2ᵈ because that segment lies in C₀, the old body contains C₀, and multiplication by two has kernel of size 2ᵈ. Each completed ratio is consequently less than 20ᵈ, and the uncompleted last group has ratio less than 10ᵈ unless no sites remain. If there are t₀ completed groups, then

    t₀ ≥ max{0, [ln(v_t/v₀)−d ln 10]/(d ln 20)}.                       (5)

Here v_t refers to the volume after all reserve sites. Every completed group supplies at least 2ᵈ letters by (3), and unfinished sites may be fixed. The groups use J intersected with successive chronological intervals, while the free sites in those intervals still belong to A. Equations (3)–(5) count all Cartesian choices inside one original word. The guaranteed cumulative gain comes from the total quotient-volume ratio.
