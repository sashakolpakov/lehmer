# Actual coefficient-return masks and the December p-adic FUP

This is an application audit, not a Mahler-gap proof. The primary theorem checked is Badalucco–Franchi, arXiv:2607.11534v3 (4 December 2026), Theorem 1.4 and Proposition 3.7: for a fixed prime ell and a fixed block length L, two L-porous subsets of Z/ell^m have restricted Fourier norm at most C ell^(-beta m), with C,beta depending on ell,L. Here every residue class modulo ell^j must have a missing descendant modulo ell^(j+L). The proof uses digit submultiplicativity and a strict contraction at one finite block, proved with universal Fourier sampling sets. It does not assert uniformity in a varying coefficient-space dimension. Source: https://arxiv.org/html/2607.11534v3 .

Let F be monic integral of degree d, w>=d, and R=Z/2^m. Write A_F:R^w -> R[T]/F for the coefficient evaluation map, K_F=ker A_F, and G=R^w. The first d columns of A_F are the identity in the power basis, so A_F is onto and |K_F|=2^(m(w-d)). With unitary Fourier transform on G, the orthogonal projection

    P_F = Fourier^(-1) 1_(K_F^perp) Fourier

is averaging on the K_F-cosets. For the actual binary input X={0,1}^w, let u_F be the collision probability of its output under A_F, and f_X=1_X/sqrt(|X|). Direct summation gives

    <f_X,P_F f_X> = |X| u_F / |K_F|,
    ||1_X P_F||^2 = max_c |X intersect (c+K_F)| / |K_F|.

Indeed, the normalized indicators of distinct K_F-cosets form an orthonormal basis for the image of P_F. In this basis P_F 1_X P_F is diagonal with precisely the displayed coset densities. The Rayleigh identity follows by summing their squared binary fiber sizes. Thus the ambient-alphabet normalization must be restored before an operator-norm estimate becomes a binary collision estimate; a small norm alone can reflect |K_F| growing with m.

For a second monic polynomial Q, compress P_F 1_X P_Q between the normalized bases of K_Q- and K_F-cosets. Its entry at a,b is exactly

    |X intersect (a+K_F) intersect (b+K_Q)| / sqrt(|K_F||K_Q|).

If F,Q have the same degree and F=Q modulo 2^a, their remainder maps, return subgroups, and all these binary partitions coincide for every m<=a. At those precisions the compressed matrix is diagonal after identifying cosets. The powered polynomials used in the merged-power theorem satisfy F=Q modulo 2r; as dyadic r grows, this yields an arbitrarily long run of equal low-digit return masks, despite their being coprime over Q.

Consequently the Frobenius congruence does not itself establish transverse disagreement at every fixed-length block of 2-adic coefficient digits. For w>1, R^w is not cyclic: encoding its elements in Z/2^(mw) is not a Fourier-compatible group identification. This is a specific missing hypothesis in an attempted direct use of the one-dimensional theorem. It does not exclude a weighted or selected-scale FUP: such an application would have to prove an appropriate estimate for the actual binary incidence matrix above the shared low-digit precision, with its normalization and dimension dependence retained.

The related higher-dimensional primary result checked is Li–Zhang, arXiv:2612.01951v1 (1 December 2026), Theorem 1.1. For fixed diagonal expanding integer matrix and fixed digit alphabets, it characterizes an exponential Fourier bound by the absence of complementary orthogonal affine subtori in the limiting Cantor sets. The coefficient-return subgroup and its annihilator supply exactly such complementary linear Fourier supports before the binary restriction. The theorem therefore cannot be invoked solely from ordinary ambient porosity or coprimality of characteristic-zero polynomials. Source: https://arxiv.org/html/2612.01951v1 .

There is a separate exact support issue on the original odd prime field. For the ordinary binary endpoint measure mu on the first N powers of x, its character transform is

    mu_hat(xi)=2^(-N) product_(0<=j<N) [1+exp(2 pi i xi x^j/p)].

None of these factors vanishes when p is odd, so its Fourier support is the whole prime field, at every word length. A hard Fourier-support hypothesis cannot be obtained merely by calling the small coefficients absent. A weighted or approximate-support application must retain and estimate the discarded Fourier mass. This fact does not rule out the use of a large-spectrum set with a proved tail bound.
