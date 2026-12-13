# What all sublinear Fourier moments of one small algebraic unit can detect

Fix a nontorsion algebraic unit \(\alpha\), of degree \(d\) and logarithmic Mahler measure \(H=\ln M(\alpha)>0\). In characteristic zero let \(z_i=\chi(\alpha^i)\) for one uniform character of the additive torus dual to \(\mathbb Z[\alpha]\). Alternatively take a degree-one reduction \(x\) of \(\alpha\) and let \(z_i=\exp(2\pi i h x^i/p)\) for one uniform \(h\in\mathbb F_p\). In the finite case require

    d ln(2n) + (n−1)H < ln p.                                                (1)

When \(H<\ln2\) this holds throughout the original width \(n=\lceil\log_2p\rceil\) at every sufficiently large reducing prime. The signature is arbitrary. All assertions refer to the original indices \(0\le i<n\).

For arbitrary complex numbers \(v_i\), put \(t=\max_i|v_i|\) and \(V=\sum_i|v_i|^2\). In either model, uniformly in the weights, widths and allowed reductions, the pressure has the two-sided estimate

    ln E exp(Re Σ_i v_i z_i) = V/4 + o_α(V)       as t→0.                    (2)

The zero array gives zero on both sides. In particular, normalize arbitrary complex weights by \(\sum|a_i|^2=1\), put \(M=1/\max|a_i|^2\) and \(Y=|\sum_i a_i z_i|^2\). Throughout the whole range \(k\to\infty,\ k=o(M)\),

    ln Pr(Y≥k) = −(1+o_α(1))k,
    ln [E Y^k / k!] = o_α(k)               for integer k.                    (3)

These statements also hold for every varying array under the displayed limit conditions, with \(\alpha\) fixed.

## Bounded harmonics on separated intervals

Let \(c\) be the number of conjugates of \(\alpha\) on the unit circle, counted with multiplicities, and let \(L\ge2\). Choose \(G=G_\alpha(L)=O_\alpha(1+\ln L)\) so that

    exp(−HG) (2L)^c
      ∏_{|β|>1} max(1,2/(|β|−1)) · ∏_{|β|<1} max(1,2/(1−|β|)) < 1,           (4)

where β runs over all conjugates. Consider intervals of at most \(L\) consecutive sites with gaps of at least \(G\) missing sites. Every native relation using integer coefficients in \([-2,2]\) on these intervals is a sum of returns on the individual intervals.

Indeed take the last interval whose local polynomial \(B\), indexed from its own first site, has \(B(\alpha)\ne0\). At each expanding embedding \(\beta\), the earlier sites can contribute at most \(2|\beta|^{-G}/(|\beta|-1)\) after dividing by the power at that first site. Later intervals vanish at every conjugate. At a contracting embedding bound \(B\) itself by \(2/(1-|\beta|)\), and at a unit-circle embedding by \(2L\). Thus the nonzero integer norm of \(B(\alpha)\) is strictly below one by (4), a contradiction. This estimate uses the length of the one interval being peeled and is independent of the total number of intervals.

Under (1) every such modular relation and every one-interval return is native: any nonzero evaluation of a polynomial of degree \(<n\) and coefficient modulus at most two has absolute norm at most \((2n)^d e^{(n-1)H}<p\). It follows by expanding products and using character orthogonality that the expectation of any product of one-site trigonometric polynomials of Fourier degree at most two on these intervals factors over the intervals. The one-site polynomials may differ at every site. Also, the \(z_i\) are nontrivial characters with distinct frequencies up to sign, natively by nontorsion and at the prime by (1). Consequently, with \(X_i=\Re(v_i z_i)\), each block sum \(S_B\) is centered and \(\mathbb E S_B^2=V_B/2\), where \(V_B=\sum_{i\in B}|v_i|^2\).

## The upper and lower blocks

For any real \(x\) of magnitude at most \(1/2\), \(P(x)=1+x+x^2/2\) is positive and \(|\ln P(x)-x|\le C|x|^3\). Thus \(P(X_i)\) has Fourier degree at most two at site \(i\), and replacing \(\exp(\sum X_i)\) by \(\prod P(X_i)\) on any subset costs at most \(Ct\) times its squared-weight sum in logarithm. On one block of length at most \(L\) with \(Lt\le1/4\), Taylor expansion gives

    ln E exp(S_B) = V_B/4 + O(Lt V_B).

Indeed \(|S_B|\le Lt\) and \(\mathbb E|S_B|^3\le Lt\,V_B/2\). The quadratic error from taking the logarithm is absorbed since \(V_B\le Lt^2\). The bounded-harmonic factorization therefore proves, on any union \(A\) of these separated blocks,

    ln E exp(Σ_{i∈A} X_i) = V_A/4 + O(Lt V_A).                              (5)

Make \(L+G\) periodic masks, using every translate of \(L\) successive sites per period and restricting to the finite input interval. Write \(g=G/(L+G)\). Every position occurs in exactly \(L\) masks. Hölder with all exponents \(L+G\), applied to the corresponding mask sums rescaled by \(1/(1-g)\), gives for \(Lt/(1-g)\le1/4\)

    ln E exp(Σ_i X_i) ≤ V/[4(1−g)] + O(Lt V/(1−g)^2).                       (6)

With \(L=\max(2,\lfloor t^{-1/2}\rfloor)\), \(Lt\to0\) and \(g\to0\) for each fixed \(\alpha\). This proves the uniform upper half of (2), also for a subset supported on the omitted sites and after any rotation of its weights.

For the lower half, some translate \(A\) omits square mass at most \(gV\). Put \(S=\sum_iX_i,\ R=\sum_{i\notin A}X_i\) and choose \(\epsilon=\sqrt{g+t}\). Hölder gives

    ln E exp(S) ≥ (1+ε) ln E exp((S−R)/(1+ε)) − ε ln E exp(−R/ε).

The first term on the right is estimated from (5), and for the last expectation (6) already established the upper half of (2), uniformly since \(t/\epsilon\to0\). The resulting lower bound is
\(V_A/[4(1+\epsilon)]-O(LtV)-O(gV/\epsilon)=(1-o_\alpha(1))V/4\).
This proves (2).

## Tail probabilities and increasing moments

Put \(Z=\sum_i a_i z_i\) and \(X_\theta=\Re(e^{-i\theta}Z)\). For any fixed \(c>0\) and real \(\lambda=c\sqrt{k}\), (2) gives \(\ln\mathbb E e^{\lambda X_\theta}=(1+o_\alpha(1))\lambda^2/4\) uniformly in \(\theta\), because \(|\lambda|\max |a_i|=o(1)\). The same holds at negative \(\lambda\). Chernoff at \(\lambda=2\sqrt{k}\) bounds the upper tail for each projection. A fixed angular net guarantees \(\max_\theta X_\theta\ge(1-\delta)|Z|\) on that net for an arbitrarily small fixed \(\delta>0\); optimizing the corresponding tilt and then sending \(\delta\) to zero gives the upper bound in (3).

For the lower bound fix one direction, tilt its measure by \(e^{\lambda X_\theta}/\mathbb E e^{\lambda X_\theta}\), and put \(\lambda=2(1+2\delta)\sqrt{k}\). Under this law,
\(\Pr(|X_\theta-\lambda/2|>\delta\sqrt{k})=o(1)\). Indeed the log moment generating function of \(X_\theta-\lambda/2\) at \(u\) under the tilt is \(u^2/4+o_\alpha(k)\) when \(u=\pm c_\delta\sqrt k\), by (2) at \(\lambda,\lambda+u\); take \(c_\delta\) sufficiently small and use Markov. Undoing the tilt on this concentrating interval gives \(\ln\Pr(X_\theta\ge\sqrt{k})\ge-(1+O(\delta)+o_\alpha(1))k\). Let \(\delta\downarrow0\).

For integer \(k\), positivity of the even Taylor series bounds \(\mathbb E X_\theta^{2k}\) by \((2k)!(2\sqrt{k})^{-2k}\mathbb E\cosh(2\sqrt{k}X_\theta)\). Integrating over \(\theta\) multiplies the projection moment by \(4^k/\binom{2k}k\) to recover \(\mathbb E|Z|^{2k}\). Stirling and (2) give the upper logarithmic equivalent in (3). The lower follows from \(\mathbb E|Z|^{2k}\ge k^k\Pr(|Z|^2\ge k)\).

## What a sublinear moment test can exclude

For each fixed \(\alpha\) with \(H<\ln2\), all its sufficiently large degree-one reductions therefore have the independent-circle logarithmic tail and moment constants at every sublinear scale just specified. If Lehmer fails, for every \(\delta>0\) choose one such unit with \(H<\delta\ln2\). Its original binary support is at most \(p^\delta\) for large reducing primes, by the fixed-source native box bound \(\ln|S_n(\alpha)|\le nH+O_\alpha(\ln(2n))\). Completely split primes have positive density, and outside a density-zero set the reductions have order greater than \(\sqrt p\). Thus the constants in (3) are compatible with arbitrarily small fixed binary rates at high-order marks. For any prescribed upper envelope \(s(n)=o(n)\), slow marks with binary rates tending to zero can also be selected along a diagonal sequence of primes while retaining (3) uniformly for equal weights through \(1\ll k\le s(n)\). For example impose successively the fixed-source estimates with error \(1/j\), at \(j\le k\le s(n)\), allowing the lower cutoff to increase if needed for Stirling and the fixed-tolerance tail bound. Fixed \(k\) and every intermediate sequence \(k\to\infty\) can be included in the diagonal by using the fixed-order Gaussian moment theorem and the bounded-interval distributional convergence at each successive cutoff. None of these selections requires a uniform density for the diagonal family. Source-dependent errors at linear \(k/M\), or finer-than-logarithmic corrections at sublinear \(k\), are not determined by (3). [Fixed-source order estimates](which-primes-can-detect-powers-and-radicals-of-one-small-unit.md#orders-at-all-residue-degrees)

For comparison, Aistleitner, Frühwirth, Hauke and Manskova established whole-range moderate deviations for lacunary integer frequencies on the circle. Their main theorem treats unweighted increasing integers with a fixed Hadamard ratio gap. The estimate here uses an algebraic-unit norm, includes neutral conjugates, and holds at the reducing prime for arbitrary complex site weights. [Primary lacunary-sum result](https://arxiv.org/abs/2502.20930) · [Quantitative moments at arbitrary multipliers and fixed Salem sources](how-far-gaussian-prime-orbit-fluctuations-can-agree-at-different-binary-entropy-rates.md)


## A uniform bound when the source varies

Let \(A=\max(1,d/H)\) and \(u=tA\ln(2A/t)\) for \(0<t\le1/4\). The proof above has the absolute error bound

    |ln E exp(Re Σ_i v_i z_i) − V/4| ≤ C u^(1/3) V                           (7)

when \(u\) is smaller than an absolute constant. This avoids any assumption on the distance of individual conjugates from the unit circle. To check (4)'s replacement, use the earlier sites only at conjugates with \(b_\sigma=\ln|\sigma\alpha|\ge\gamma H/d\), \(0<\gamma<1/2\). Their positive logarithms sum to at least \((1-\gamma)H\); their denominators in the geometric bound satisfy \((|\sigma\alpha|-1)^{-1}\le A/\gamma\). At every other conjugate simply bound the last nonzero block by \(2L\exp(L\max(0,b_\sigma))\). The norm of that block in a putative return is at most

    exp{d ln[2L(1+A/γ)] + γ H L − (1−γ)HG}.

An absolute large multiple of \(\gamma L+A\ln[2L(1+A/\gamma)]+1\) for \(G\) makes this strictly less than one. Take \(\gamma=u^{2/3}\) and \(L=\lceil u^{1/3}/t\rceil\). Then \(Lt=O(u^{1/3})\), and \(G/L=O(u^{2/3})\) since \(\ln[2L(1+A/\gamma)]\ll\ln(2A/t)\) and \(A t\ln(2A/t)=u\). The upper argument (6) now has error \(O(u^{1/3}V)\). In the lower argument choose \(\epsilon=u^{1/3}\). For the rescaled omitted sites the corresponding parameter is at most \(u/\epsilon\); hence the established upper bound applies with an absolute constant. The three costs \(Lt,\epsilon,g/\epsilon\) are all \(O(u^{1/3})\), proving (7).

For \(t\to0\) and \(A\ge1\), the condition \(u\to0\) is equivalent to \(tA\ln(2A)\to0\). Indeed \(u=tA[\,\ln(2A^2)+\ln(1/(tA))\,]\) and \(z\ln(1/z)\to0\) as \(z\downarrow0\). Consequently (3) extends to moving algebraic units whenever \(k\to\infty,\ k=o(M/[A^2\ln^2(2A)])\), with (1) at the prime. This calculation uses the last-block truncation at the larger expanding conjugates suggested in the independent review.
