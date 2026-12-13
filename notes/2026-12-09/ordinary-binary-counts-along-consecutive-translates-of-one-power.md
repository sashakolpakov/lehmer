# Ordinary binary counts along consecutive translates of one power

Let \(S_n(x)=\{\sum_{j<n}b_jx^j:b_j\in\{0,1\}\}\subset\mathbb F_p\), \(x\ne0\), and let \(Y\) be the endpoint of an ordinary fair word. Put \(b=\ln|S_n(x)|/n\). For every odd prime, every width, every site \(0\le i<n\), and every integer \(r\ge1\),
\[
 \Pr\{Y+jx^i\notin S_n(x)\text{ for some }|j|\le r\}
                  \le 4r(r+1)b.                                           \tag{1}
\]
This is a finite obstruction to a slow multiplier. If an occupied endpoint sampled by word count has a missing neighbor within \(r\) steps in one power direction with probability at least \(\delta\), then the original support grows at rate at least \(\delta/[4r(r+1)]\). The same conclusion holds if the probability is averaged over a site chosen independently of the word.

In fact, on a finite cycle let \(f=\sqrt{\Pr(Y=\cdot)}\). Inside each occupied run in direction \(u\ne0\), sum inwards from the closest vacant site at each end. At distance \(j\) the squared amplitude is at most \(j\) times the sum of squared successive differences on the intervening edges. Use half of each run from each end, assigning a midpoint tie arbitrarily. The edges are disjoint between halves, and hence
\[
 \Pr\{\text{a vacancy within }r\text{ steps in direction }u\}
 \le \tfrac12 r(r+1)\sum_y|f(y+u)-f(y)|^2 .
\]
A completely occupied cycle has zero vacancy probability. Take a consecutive subword of length \(l\ge n/2\) with \(i\) as an endpoint. Removing site \(i\) gives a law \(\mu\). The two one-bit conditional laws are its translates separated by \(x^i\). Write \(A\) for their affinity. The mean affinity for two independent proposed bits is \((1+A)/2\). The finite entropy bound gives \((1+A)/2\ge |S_l(x)|^{-1/l}\ge e^{-nb/l}\). At the right endpoint the same entropy argument applies since the entropy difference is again \(F_l-F_{l-1}\). Convolving with the omitted bit and the outside subword can only increase affinity by Cauchy–Schwarz. Thus the displayed energy for \(Y\) is at most \(2(1-A)\le 4nb/l\le8b\), proving (1). [Finite support inequality for the binary prefix](what-two-random-prefixes-reveal-in-the-ordinary-subset-counts.md)

## The conditional law of the actual counts on integer lines

Let \(a\) be an algebraic unit of degree \(d\) and positive log Mahler measure \(H\). On its power lattice take the ordinary binary suffix endpoint \(V=\sum_{j=1}^{n-1} B_j a^j\), with law \(\nu\), mean \(m\), and real covariance matrix \(\Sigma=\tfrac14\sum_{j=1}^{n-1}v_jv_j^{\mathsf T}\) in the integral power basis. Set \(v=v_0=1\). As \(H\downarrow0\), assume \(\varepsilon=d\ln(2n)/n=o(H)\), or take \(n\to\infty\) for each source first. Put
\[
 \sigma^2=v^{\mathsf T}\Sigma^{-1}v=8H+O(H^2+\varepsilon),\quad
 u(y)=v^{\mathsf T}\Sigma^{-1}(y-m)/\sigma,\quad
 \rho=H+\sqrt{\varepsilon/H}.
\]
The coordinate \(u\) increases by \(\sigma\) in each step \(v\), with mean zero and variance one. Write \(w_C=\Pr(V\in C)\) for each coset \(C\) of \(\mathbb Z v\) in the native lattice, and let \(\phi\) and \(\Phi\) be the standard normal density and distribution function. On lines sampled with their probabilities \(w_C\), the conditional masses satisfy
\[
 \sup_{y\in C}\left|\sqrt{\frac{\nu(y)}{\sigma w_C}}-\sqrt{\phi(u(y))}\right|
                       \longrightarrow0\quad\text{in mean square}.         \tag{2}
\]
In particular, there are no vacant sites in any fixed central \(u\)-interval on a typical line. The same approximation gives the shift profile and the conditional Shannon entropy.
\[
 \begin{split}
 \sup_{k\in\mathbb Z}
  \left|\sum_y\sqrt{\nu(y)\nu(y+kv)}-e^{-H k^2}\right|&\longrightarrow0,\\
 \sup_{k\in\mathbb Z}
  \left|\|\nu-\tau_{kv}\nu\|_{\rm TV}
    -\{2\Phi(|k|\sigma/2)-1\}\right|&\longrightarrow0,\\
 H_{\rm Sh}(V\mid V\bmod\mathbb Z v)
                   &=\tfrac12\ln\!\frac{\pi e}{4H}+o(1).
 \end{split}                                                              \tag{3}
\]
The entropy is for the native quotient. The overlap and variation in (3) are directly observable on \(C_p\) at any reducing root and at the natural width \(n=\lceil\log_2p\rceil\), simultaneously for all \(|k|\le K\) with \((n+K)^d e^{nH}<p\). Indeed a nonzero native difference of two suffixes minus \(k\) then has absolute norm below \(p\), so cannot map to zero. Each occupied endpoint and every overlap at these shifts have their exact native multiplicities. Convolution with the first bit leaves the two shift limits unchanged, since the whole law is within \(o(1)\) in variation of the suffix law. No reduction or field choice enters the native calculation.

## Discrete differences and the harmonic oscillator

Let \(E=\sum_y|\sqrt{\nu(y+v)}-\sqrt{\nu(y)}|^2\). Write \(\lambda=\sigma^2/4\). The one-bit finite determinant computation gives \(\lambda=e^{2H+O(\varepsilon)}-1\), with lower bound \(e^{2H}-1\). The one-bit score theorem gives \(E/\sigma^2\to1/4\). For the quantitative version we use
\[
               E=\lambda+O(H^2+\sqrt{H\varepsilon}+\varepsilon).           \tag{4}
\]
In signed coordinates let \(Y_s=\sum_{j<n}\xi_jv_j\), \(C_1=4\Sigma\), and \(J=v^{\mathsf T}C_1^{-1}Y_s\). The normalized surplus of the two counts is \(M=\mathbb E(\xi_0\mid Y_s)\). The one-bit logistic predictor gives \(\mathbb E|M-\tanh J|^2\ll H^3+\varepsilon\) by conditional Pinsker. The linear statistic is sub-Gaussian with variance \(\lambda+\lambda^2\), so \(\mathbb E J^4=O(H^2)\), \(\mathbb E J^6=O(H^3)\). Since \(|J-\tanh J|\ll |J|^3\), it follows that \(\mathbb E M^2=\lambda+O(H^2+\sqrt{H\varepsilon}+\varepsilon)\). Boundedness of both \(M,\tanh J\) also gives \(\mathbb E M^4\ll H^2+\varepsilon\). Finally \(E=2\mathbb E(1-\sqrt{1-M^2})\), proving (4). [Actual one-bit score](the-squared-affinity-and-the-one-bit-score-of-ordinary-subset-counts.md) · [Finite cubic prediction error](the-sharp-cubic-cost-of-predicting-ordinary-prefix-bits.md)

The next argument uses only a lattice law, a direction, and an affine coordinate \(u\) of variance one increasing by \(\sigma\) along that direction. On each line \(C\), form the continuous piecewise-linear function \(F_C\) interpolating the nodal values \(\sqrt{\nu(y)/\sigma}\). Write \(g=\sqrt\phi\). Direct integration gives
\[
 \sum_C\|F_C\|_2^2=1-E/6,\qquad
 \sum_C\|F_C'\|_2^2=E/\sigma^2,\qquad
 \sum_C\|uF_C\|_2^2\le1+\sigma^2/6 .
\]
For the last inequality use convexity of the square on every segment. The triangular hat centered at \(u(y)\), divided by its area, has second moment \(u(y)^2+\sigma^2/6\). Consequently
\[
 \sum_C\|F_C'+uF_C/2\|_2^2
   =\sum_C\left(\|F_C'\|_2^2+\|uF_C\|_2^2/4-\|F_C\|_2^2/2\right)
   \ll \rho .
\]
The operator \(-\partial_u^2+u^2/4\) has ground state \(g\), ground energy \(1/2\), and spectral gap one. It follows that for \(c_C=\langle F_C,g\rangle\ge0\), the sum of \(\|F_C-c_Cg\|_{H^1}^2\) is \(O(\rho)\). Indeed the gap controls the squared norm orthogonal to \(g\), and its derivative energy is bounded by the shifted oscillator energy plus half that squared norm. Also \(w_C-c_C^2=E_C/6+\|F_C-c_Cg\|_2^2\ge0\), where \(E_C\) is the contribution of the line. Replacing \(c_C\) by \(\sqrt{w_C}\) therefore costs \(O(\rho)\) in the summed squared norm. The one-dimensional bound \(\|f\|_\infty^2\le2\|f\|_2\|f'\|_2\) proves (2), with mean squared error \(O(\rho)\).

Let \(P_C\) be the step function with the same nodal values on the centered cells of length \(\sigma\). Then \(\sum_C\|P_C-F_C\|_2^2\ll E\), by integration on the two halves of each segment. The shift inner products of \(P_C\), summed over lines, are exactly the affinities of \(\nu\) at integer shifts. Translation is an isometry in \(L^2\), so the error in replacing the amplitudes by \(\sqrt{w_C}g\) is \(o(1)\) uniformly over all shifts. Squaring the amplitudes gives the analogous uniform variation estimate in \(L^1\). Completing the square gives the affinity \(e^{-\sigma^2 k^2/8}\), uniformly within \(o(1)\) of \(e^{-Hk^2}\). The two normal densities meet halfway between their centers, yielding (3).

For the entropy, independent uniform dithering on a centered cell of length \(\sigma\) gives the conditional density \(f_C=P_C^2/w_C\). Its average differential entropy is the native conditional Shannon entropy plus \(\ln\sigma\). Its unconditional second moment is \(1+\sigma^2/12\), which gives the Gaussian upper bound \(\tfrac12\ln(2\pi e)+o(1)\) for the mean differential entropy. Conversely (2) and continuity of \(g\) imply uniform convergence of \(f_C\) to \(\phi\) in line-probability. Also \(\sum_C w_C\sup f_C=\sum_C\|F_C\|_\infty^2\ll1\) by the norm and derivative estimates. Thus \(\ln^+\sup f_C\) is uniformly integrable in line-probability. On lines where \(\sup f_C<1\), the entropy integrand is nonnegative and its integral over any fixed compact interval converges in probability to that for \(\phi\), where the integrand is bounded. Such lines have probability tending to one. The remaining lines have average entropy bounded below by minus their contribution to \(\mathbb E\ln^+\sup f_C\), tending to zero. Increasing the compact interval gives the reverse Gaussian bound.

## Long completely occupied progressions

For every fixed \(0<c<1/2\), along the stated small-height limits,
\[
 \max_{0\le i<n}
 \Pr\!\left\{Y+jx^i\notin S_n(x)
   \text{ for some } |j|\le c\sqrt{\ln(1/\rho)/H}\right\}\longrightarrow0. \tag{5}
\]
This lower bound for occupation transfers to every reduction of the native word, since every native completion is still a completion in the quotient. It suffices first to take direction \(v=1\) in the suffix. Fix \(8c^2<\alpha<2\). For \(|u|\le\sqrt{\alpha\ln(1/\rho)}\), one has \(g(u)^2\gg\rho^{\alpha/2}\). The supremum error estimate (2) and Markov show that the probability of a line with even one vacant node in this interval is \(O(\rho^{1-\alpha/2})\). At a sampled point \(|u|=O_{\Pr}(1)\) by variance one. The whole progression in (5) fits in the interval with probability tending to one, since its rescaled radius is \((c\sqrt8+o(1))\sqrt{\ln(1/\rho)}\). Restoring the sampled first bit just translates the entire progression. For any site \(i\), use a subword of width at least \(n/2\) with that site as an endpoint. Apply the same argument to \(a\) or \(a^{-1}\) and restore the other bits. All estimates are uniform when the width is between \(n/2\) and \(n\). Replacing \(\rho\) by a fixed constant times \(\rho\) affects the radius by a factor tending to one. Thus at a typical fair endpoint the fraction of directions having the full indicated progression tends to one in probability. In the iterated prime-first limit one uses \(\rho=H\). The existence of units with \(H\downarrow0\) remains the unproved premise of this asymptotic conclusion.
