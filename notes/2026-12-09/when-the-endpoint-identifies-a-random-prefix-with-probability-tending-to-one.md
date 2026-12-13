# When the endpoint identifies a random prefix with probability tending to one

Two candidate prefixes of length \(b\) are sampled independently and fairly. Append an independent ordinary fair suffix to one candidate, chosen by a fair coin. For a word of total length \(N\), let \(t_{N,b}\) be the mean total variation distance of the two candidate endpoint laws. The optimal error probability is \((1-t_{N,b})/2\). All logarithms are natural.

## A uniform estimate in every integral unit quotient

Let \(Q\) be any monic integer polynomial of degree \(d\ge1\) and constant coefficient \(\pm1\). Observe the full endpoint in \(\mathbb Q[T]/(Q)\). For all \(N\ge b\ge1\), with an absolute constant,
\[
       1-t_{N,b}(Q)\le {C\over\sqrt{bR}},\qquad
       R=\min\{1,\ln M(Q)+d/N\}.                                    \tag{1}
\]
This includes repeated factors, neutral conjugates and moving degrees. At a fixed algebraic unit the pairwise overlap may decay faster. The uniform estimate has no constants from the unit. It transfers unchanged at every reduction preserving the complete binary endpoint partition at width \(N\).

Here is a small-ball proof. When \(d>N\) the whole word is injective and the mean overlap equals \(2^{-b}\). Otherwise append \(d\) fresh suffix sites, which can only increase overlap. Write \(N'=N+d\le2N\). Take either the full real companion space or its stable invariant summand, projecting along the other generalized eigenspaces. Write \(v_i=A^iv\) for the coordinates of \(T^i\), and \(D\) for the Gram matrix of the suffix from \(b\) through \(N'-1\) in the full space. In the stable space extend this suffix Gram matrix to infinity. It is positive definite in each nonempty space by cyclicity. Conditional on the prefixes, their standardized displacement is
\[
      X=D^{-1/2}\sum_{i<b}(B_i-B'_i)v_i .
\]
The suffix in these coordinates is sub-Gaussian in each unit direction with variance proxy \(1/4\). A hyperplane perpendicular to \(X\) halfway between the two means tests the candidates with sum of error probabilities at most \(2\exp(-\|X\|^2/2)\), by Hoeffding. The two conditional laws therefore have overlap at most this quantity.

For a subblock \([a,a+\ell)\subset[0,b)\), denote its contribution to \(X\) by \(X_a\). In the full space its mean square norm is at least \(\ell d\ln2/(2N')\). Indeed enlarging the suffix to start at \(a+\ell\) only decreases the inverse Gram matrix. The trace of the resulting block Gram matrix is at least the logarithm of one plus that matrix in determinant, which is \(\ln(\det C_{N'-a}/\det C_{N'-a-\ell})\), for \(C_j=\sum_{i<j}v_iv_i^T\). Each successive log ratio is at least \(d\ln2/(N'-a)\). To see this, the ratios decrease by the determinant lemma and monotonicity of \(v^TC_j^{-1}v\), and \(\det C_{2j}\ge2^d\det C_j\) since the two summands have the same determinant. The mean square has the extra factor \(1/2\) from the binary differences. In the stable space the same enlarged-suffix determinant ratio is \(2\ell\ln M(Q)\), since \(|\det A|=M(Q)^{-1}\) there. Use whichever space gives the larger bound. With this choice, every subblock satisfies \(\mathbb E\|X_a\|^2\ge c\ell R\). The independent symmetric differences have variance and fourth moment both \(1/2\), so \(\mathbb E\|X_a\|^4\le3(\mathbb E\|X_a\|^2)^2\). [Stable and finite Gram matrices](how-long-a-prefix-the-affine-endpoint-can-distinguish.md)

Fix a radius \(r\ge1\) and choose \(\ell=\lceil C_0r^2/R\rceil\), with sufficiently large absolute \(C_0\). Each complete disjoint block independently has \(\|X_a\|>2r\) with probability at least \(1/12\), by Paley–Zygmund. Excluding an event of probability \(\exp(-c\lfloor b/\ell\rfloor)\), at least \(c\lfloor b/\ell\rfloor\) blocks are large. Condition on their values up to independent fair signs and on all other blocks. A ball of radius \(r\) contains at most a central binomial coefficient of the possible sign choices by Kleitman's Hilbert-space theorem. For sign choices the corresponding subset-sum vectors are twice the conditioned vectors, so the strict diameter condition holds also for closed balls. With the trivial bound for short lists this gives
\[
          \sup_z\Pr(\|X-z\|\le r)\le C\min\{1,r/\sqrt{bR}\}.
\]
Integrate this bound against \(r e^{-r^2/2}\,dr\), using radius one below one. The resulting estimate for the expected hyperplane error proves (1). [Kleitman, Theorem I, *Advances in Mathematics* 5 (1970), 155–157](https://doi.org/10.1016/0001-8708(70)90038-1)

## At every eligible prime

Write \(h_j=H(Y_j)\) and \(g=h_n-h_{n-1}\) for the ordinary fair endpoint entropy and its last increment. At any nonzero prime multiplier, let \(I=h_n-h_{n-b}\). The two-candidate error obeys
\[
                       1-t_{n,b}\le C\exp(-cI^2/h_n).                   \tag{2}
\]
In fact the information density of the actual candidate and endpoint is \(-\ln\mu_n(Y_n)+\ln\mu_{n-b}(Y_{n-b}^{\rm suffix})\), with mean \(I\). Each self-information differs from its entropy by more than \(I/4\) with probability at most \(2\exp(-cI^2/h_n)\). This follows from the information-content inequality for sums of fair bits since \(h_{n-b},I\le h_n\). For an independent false candidate, the exponential of its information density is the likelihood ratio of the joint law to the product law and has expectation one under the product law. At threshold \(I/2\) its false-alarm probability is at most \(e^{-I/2}\). A correct candidate above this threshold beats any incorrect one below it. The same union bound allows \(L\) independent candidates with false-alarm cost \((L-1)e^{-I/2}\). [Binary information-content concentration, (1)](concentration-and-decoding-for-two-geometrically-shifted-binary-words.md) · [The finite prefix experiment](how-long-a-prefix-the-affine-endpoint-can-distinguish.md)

Now fix \(a,A,\epsilon,\kappa>0\) and assume \(a\ln p\le n\le A\ln p\), \(h_n\le(1-\epsilon)\ln p\), and \(\varphi(\operatorname{ord}_p x)\ge\kappa\ln p\). Write \(F_n=(\ln n/\ln\ln n)^3\) for large \(n\). On every sequence of such marks,
\[
 \begin{split}
  &g\longrightarrow0,\quad b/F_n\longrightarrow\infty
                          \quad\Longrightarrow\quad t_{n,b}\longrightarrow1,\\
  &b/\sqrt n\longrightarrow\infty
                          \quad\Longrightarrow\quad t_{n,b}\longrightarrow1 .
 \end{split}                                                            \tag{3}
\]
The second assertion is uniform over all eligible marks, including those with no given algebraic label. For \(B=b/\sqrt n\ge1\) the following absolute scales hold with constants depending only on the four fixed parameters:
\[
       1-t_{n,b}\le C\sqrt{F_n/b}+
                 C\exp\!\left[-c B^2/\ln^2(2+B)\right].                \tag{4}
\]

For the proof, if \(g\) is sufficiently small, use the positive evaluation-kernel plateau at slope \(w=\gamma/g\), where \(\gamma\) is a sufficiently small fixed constant. The covering contradiction at this slope follows from the radix-plane entropy upper \(h_s(m)\le h_n+O(mg(1+\ln s))\) at \(2n\le m\le3n\) and the covering lower for \(s\asymp e^w\). At its plateau use the entire integral unit polynomial \(Q\), whose degree \(d\) equals the plateau codimension. Its quotient endpoint \(Z\) at width \(2n\) satisfies \(H(Z\mid Y_{2n})\le d\delta\), where \(\delta=-\ln(1-\exp[-e^{2w}/(4\pi\mathrm e)])\). Also \(d<n\), and \(Q\) has a marked nontorsion factor by the totient hypothesis. These are precisely the whole-quotient plateau argument and the adaptive-slope entropy bound. [Whole quotient and block information transfer, (3)–(5)](how-long-a-prefix-the-affine-endpoint-can-distinguish.md) · [Adaptive slope and radix planes, (3), (9)–(10)](../../solved-conjectures/research/lehmer-mahler-measure/how-much-information-the-next-binary-power-adds.md)

Set \(R_0=\min(1,\ln M(Q)+d/(2n))\). For every \(j\le b\), among \(\lfloor n/j\rfloor\) disjoint initial blocks there is one whose conditional information cost is at most \(2jd\delta/n\). Comparing its pairwise test by Pinsker costs at most \(2\sqrt{jd\delta/n}\). Subtracting the preceding bits leaves \(N\le2n\) with at least \(n\) suffix sites. Applying (1), and monotonicity when shrinking a prefix or adding suffix sites in the prime model, gives
\[
          1-t_{n,b}\le C(jR_0)^{-1/2}+2\sqrt{jd\delta/n}.
\]
Since \(d/n\le2R_0\), take \(j=\min(b,\lceil\delta^{-1/2}/R_0\rceil)\). The bound is \(C(bR_0)^{-1/2}+C\delta^{1/4}\). Dobrowolski at the marked nontorsion factor gives \(R_0\gg F_n^{-1}\) uniformly also in bounded degrees. Thus for sufficiently small \(g\),
\[
              1-t_{n,b}\le C\sqrt{F_n/b}+C\exp[-c\exp(c'/g)] .         \tag{5}
\]
On the other hand decreasing entropy increments give \(I\ge bg\), so (2) and \(h_n\le n\ln2\) give \(1-t_{n,b}\le C\exp(-cB^2g^2)\). Splitting at \(g=c_0/\ln(2+B)\) with a sufficiently small fixed \(c_0\) proves (4). These arguments give (3). One may additionally insert the bound \(h_n\ll ng\ln(2n)\) when it improves the observed-entropy denominator in (2). [Entropy bounds for the prefix test](how-long-a-prefix-the-affine-endpoint-can-distinguish.md) · [Dobrowolski's theorem](https://doi.org/10.4064/aa-34-4-391-401)

## Exponential decay from successive one-site Gaussian bounds

A single Gaussian envelope at consecutive covariance scales improves (1) to
\[
                1-t_{N,b}(Q)\le 2\exp(-c bR).                          \tag{6}
\]
This bound applies to the ordinary fair test and includes all the quotient and width cases of (1). In particular a list of \(L\) independent fair candidate prefixes can be decoded by maximum likelihood with error at most \(2(L-1)e^{-cbR}\). To see the last assertion, in the planted experiment the probability that a specified second candidate has likelihood at least that of the true one is at most the mean pairwise overlap, by summing over the observations where that inequality holds.

Use the same full or stable observation space as in the proof of (1). Let \(C_i\) be the Gram matrix for all sites starting at \(i\), ending at \(N'-1\) in the full space or continuing to infinity in the stable space. Thus \(C_b=D\) and \(C_{i+1}=C_i-v_iv_i^T\). Define
\[
    K_i(z)=\exp(-a z^TC_i^{-1}z),\qquad
    s_i^2=v_i^TC_i^{-1}v_i,qquad a=1/8.
\]
For \(i<b\) both matrices are positive definite, and \(s_i^2<1\). Write \(\omega=B-B'\) for one independent fair difference. The following inequality holds at every point of the space:
\[
           \mathbb E K_{i+1}(z-\omega v_i)
                  \le {1+e^{-a s_i^2}\over2}\,K_i(z).                  \tag{7}
\]
Normalize \(C_i\) to the identity. In the direction of the whitened \(v_i\) the next covariance has eigenvalue \(1-s_i^2\), while perpendicular directions cancel in the ratio. Write \(s=s_i\), let \(x\) be the scalar coordinate, and set \(h=a/\max(1-s^2,1/2)\). Replacing \(a/(1-s^2)\) by the smaller \(h\) in the Gaussian numerator gives the ratio bound
\[
    e^{-(h-a)x^2}\frac{1+e^{-hs^2}\cosh(2hsx)}2 .
\]
After factoring out \((1+e^{-hs^2})/2\), the ratio of the hyperbolic-cosine terms is the moment generating function of a centered random variable in \([-1,1]\) at \(2hsx\). Hoeffding bounds this by \(\exp(2h^2s^2x^2)\). Since \(h-a=h\min(s^2,1/2)\ge hs^2/2\) and \(h\le1/4\), the net exponent in \(x\) is nonpositive. Finally \(h\ge a\), proving (7).

Iterating from \(i=b-1\) to zero gives
\[
   \mathbb E K_b\!\left(\sum_{i<b}\omega_i v_i\right)
       \le\prod_{i<b}\frac{1+e^{-a s_i^2}}2
       \le \exp\!\left(-c\sum_{i<b}s_i^2\right).
\]
This bounds half the mean overlap by the midpoint test, since \(a\le1/2\). In the stable space \(s_i^2=1-e^{-2\ln M(Q)}\) by the one-site determinant formula. In the full space \(s_i^2\ge1-2^{-d/(N'-i)}\) by the finite determinant ratio. Either lower bound holds for all sites simultaneously in its own space. The larger gives (6), with the injective case again immediate.

In the prime comparison use (6) in the block transfer preceding (5). Taking \(j=\min(b,\lceil\ln(1/\delta)/R_0\rceil)\) gives, for sufficiently small \(g\),
\[
      1-t_{n,b}\le C e^{-c b/F_n}+C\exp[-c\exp(c'/g)] .
\]
The two projection and cutoff costs are bounded by \(C\sqrt{\delta\ln(1/\delta)}+C\delta^c\), and both have the stated double exponential scale. Splitting with the information-density bound as in (4) gives at every eligible mark for \(B=b/\sqrt n\ge1\)
\[
       1-t_{n,b}\le C e^{-c b/F_n}
                +C\exp[-c B^2/\ln^2(2+B)].                               \tag{8}
\]
Multiplying this by \(L-1\) bounds the probability of a wrong or tied maximum for \(L\) uniform independent candidates. In particular growing lists with \(\ln L=o(\min\{b/F_n,B^2/\ln^2(2+B)\})\) have vanishing error whenever \(B\to\infty\). Both the field reduction and the unrestricted choice of fair suffix are at the observed multiplier.
