# An exact bounded-variation extension of a finite hyperbolic moment list

Internal continuation of the reviewed interlacing-prefix proof. Let normalized Haar measure on the circle be understood, and let P_r be the Poisson probability density, whose j-th Fourier coefficient is r^{|j|}. For h>0 and integer m>=0 define the real signed measure

    d lambda_{m,h}(theta) = exp(m h) cos(m theta) P_{exp(-h)}(theta) d theta.

For every integer |j|<=m,

    lambda_hat(j) = (exp(mh)/2)
        [exp(-h |j-m|) + exp(-h |j+m|)] = cosh(jh).

Its total variation is at most exp(mh). The same formula applies at m=0. This constructs the exact extension on the entire interval, without a smoothing region or a logarithmic norm loss.

In the integral interlacing problem the even second differences satisfy

    r_j = 2a cosh(jh) + nu_hat(j),  |j|<=m,
    nu >= 0,  nu(T)=2(k-a),  0<a<=k.

Thus the complete integer list has a Fourier--Stieltjes extension of norm at most

    2(k-a) + 2a exp(mh).

The reviewed finite chirp bound, valid for h<=t_k/2, is

    mh < log(1/a) + C_k.

It therefore gives the uniform extension norm bound 2k+2 exp(C_k), depending only on k. If the proposed finite-interval coset theorem is confirmed, it applies directly to the entire second-difference list. Its proposed statement is that an integer list on [-m,m] with Fourier--Stieltjes extension norm at most M is the restriction of an integer signed sum of at most F(M) cosets of subgroups of Z, including singletons. No validity or numerical estimate for F is asserted by this extension lemma.

The positive measure assumption is used only in the separate chirp estimate and in bounding nu. The extension lambda itself is signed. This observation proves no uniform Mahler-measure gap.
