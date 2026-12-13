# Subgaussian entropy loss under lattice reduction

Let Z be a finitely supported random vector in R^d, let Gamma be a full lattice, and write pi(Z)=Z+Gamma. Suppose for a fixed center c and sigma>0 that

    E exp(<t,Z-c>) <= exp(sigma^2 ||t||^2/2)  for every t in R^d.

Then, with natural logarithms,

    H(Z | pi(Z)) <= log sum_{gamma in Gamma} exp(-||gamma||^2/(8 sigma^2)).       (1)

This applies to any subgaussian law, including a mixture of binary menus; its bits need not be independent. It does not assert that the right side is independent of d.

For each coset use the probability on its whole lattice fiber proportional to exp(-||z-c||^2/(4 sigma^2)). Nonnegativity of relative entropy bounds the conditional Shannon entropy by the expected negative logarithm of this comparison probability, evaluated at Z. Therefore

    H(Z | pi(Z))
    <= E log sum_gamma exp(-||gamma||^2/(4 sigma^2)-<Z-c,gamma>/(2 sigma^2))
    <= log sum_gamma exp(-||gamma||^2/(8 sigma^2)).

The second line is Jensen followed by the stated moment-generating-function bound. The Gaussian sums converge. Nonnegative summands justify interchange with expectation. Comparison probabilities are normalized on the whole coset, so it is harmless if some of its points lie outside the support of Z.

If every rank-j sublattice of Gamma has determinant at least exp(wj), the weakly stable Gaussian estimate used in the existing packet proof gives

    H(Z | pi(Z)) <= -d log(1-exp(-exp(2w)/(16 pi e sigma^2))).                    (2)

Indeed the Gaussian scale in that estimate is s^2=8 pi sigma^2, and exp(-w)Gamma is weakly stable. The original fair whitened binary word has sigma^2=1/4, which recovers the already available fair-word entropy transfer (by another proof).

More generally let X be the centered fair word on a subset of the columns of a matrix V with VV^T=I. Let Y be any independent menu supported on binary words on q other columns, centered at its mean. Each directional range of Y has length at most sqrt(q)||t|| by Cauchy-Schwarz and the contraction property of V. Hoeffding's lemma gives sigma_Y^2 <= q/4, while sigma_X^2 <= 1/4. Thus (1)-(2) apply to X+Y with sigma^2=(q+1)/4. This yields an all-dimensional quantitative transfer for such menus, but it keeps the factor d in (2); it does not prove a dimension-independent bound on the information loss specifically about the menu index.
