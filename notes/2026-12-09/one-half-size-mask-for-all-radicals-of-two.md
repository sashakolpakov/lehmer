# One half-size mask for all radicals of two

Write \(S_J(z)=\{\sum_{i\in J} b_i z^i:b_i=0,1\}\) and \(a_J(z)=\ln(|2S_J(z)|/|S_J(z)|)\). At width \(n\), a mask has sites in \([0,n)\). For each \(m\ge1\) and either sign let \(\gamma^m=\pm2\) in characteristic zero. Write \(F_m(J)=a_J(\gamma)\). All logarithms are natural.

## An explicit mask and its simultaneous finite-prime estimate

Let \(q\) be the least prime greater than \(n\). Mark \(i\) when \(i+1\) is a quadratic residue modulo \(q\), then add or remove the lowest available sites to obtain exactly \(\lfloor n/2\rfloor\) marks. Call this mask \(J_n\). Put \(f(0)=0,\ f(j)=\ln(2-2^{-j})\) for \(j\ge1\), and \(c_l=2f(l-1)-f(l-2)-f(l)>0\) for \(l\ge2\). Uniformly for every \(m\ge1\),
\[
 F_m(J_n)=\tfrac12 n f(1)-
      \sum_{l\ge2}c_l\,2^{-l}\big(n-(l-1)m\big)_+
      +O(\sqrt n\ln(2n)).                                      \tag{1}
\]
In particular \(\inf_{m\ge1} F_m(J_n)=g n+O(\sqrt n\ln(2n))\), where
\[
                g=\tfrac14\sum_{l\ge1}2^{-l}\ln(2-2^{-l})
                   =0.1263040608\ldots .
\]
At the natural width \(n=\lceil\log_2p\rceil\), every prime and every \(x\in\mathbb F_p^\times\) satisfying \(x^m=\pm2\) with \(m\le n\) satisfy
\[
                a_{J_n}(x)=gn+O(m+\sqrt n\ln(2n)).              \tag{2}
\]
There is no order restriction. The same mask consequently gives a fixed positive exponential gain at every such mark with \(m\le c_0 n\) for a sufficiently small absolute \(c_0>0\).

To prove (1), use the \(m\) independent native lanes and decompose each lane into maximal strings of consecutive ones. A length-\(j\) run contributes \(f(j)\) to the logarithmic gain. Digit intervals on powers of \(-2\) are translates of the corresponding positive-base intervals. If \(N_{l,m}\) counts all \(l\)-site progressions of stride \(m\) in \(J\), summing the second differences of \(f\) on each run gives
\[
                    F_m(J)=f(1)|J|-\sum_{l\ge2}c_l N_{l,m}.
\]
The \(c_l\) are \(O(2^{-l})\). One changed bit splits or joins at most three run terms and costs at most \(3\ln2\). [Exact run formula](which-erased-power-intervals-amplify-doubling-at-radicals-of-two.md)

For each nonempty progression range in the initial mask, expand the product of its \(l\) indicators \((1+\chi(i+jm+1))/2\). All shifts are distinct modulo \(q\) when \(l\ge2\), and all arguments on the summation interval are in \([1,n]\). An incomplete correlation of \(k\ge1\) distinct Legendre shifts on this interval costs \(O(k\sqrt q\ln q)\). Thus \(N_{l,m}=2^{-l}(n-(l-1)m)_++O(l\sqrt n\ln(2n))\) before correction, and the one-point estimate bounds the number of corrections. The main expression in (1) is nondecreasing in \(m\). At \(m=1\) its coefficient of \(n\) is \(g\), by summing the second differences against \(2^{-l}\), and at any \(m\) it changes by \(O(m)\) from that value. [Mauduit and Sárközy, Theorem 1](https://doi.org/10.4064/aa-82-4-365-377)

For (2) write the ternary endpoint in its \(m\) lane integer coordinates and scale coordinate \(j\) by \(2^{j/m}\). All endpoints have Euclidean norm at most \(C2^{n/m}\sqrt m\) for \(m\le n\), including with arbitrary erasures. The modular kernel in these coordinates, scaled by \(p^{-1/m}\), is weakly stable. Every translate of a ball of radius \(C'\sqrt m\) in a weakly stable lattice contains at most \(C''{}^m\) points by the unit-scale Gaussian bound. Since \(2^n\le2p\), each fiber of the binary or ternary native endpoints loses at most \(O(m)\) in log cardinality. In fact \(|a_J(x)-F_m(J)|\le C m\) simultaneously for **every** \(J\). [Kernel stability and the Gaussian count, (2)](../../solved-conjectures/research/lehmer-mahler-measure/binary-growth-at-moving-roots-of-two-in-a-prime-cycle.md) · [Letwin, Reis and Rothvoss, Corollary 4.4](https://arxiv.org/html/2610.29238v2)

## Larger powers at almost all primes

Fix \(0\le\delta<1/4\) and \(0<c\le g\) with \(c<(1/2-2\delta)\ln2\). Outside at most
\[
                 X^{1/2+c/\ln2+2\delta+o(1)}
\]
primes in \([X,2X]\), every root of either sign with \(1\le m\le p^\delta\) satisfies
\[
                        a_{J_n}(x)\ge cn-O(\sqrt n\ln(2n)).       \tag{3}
\]
This includes \(m>n\).

For a fixed width, \(m\), and sign, choose one ternary polynomial for each of the \(N\) native endpoints on \(J_n\). Native binary endpoints are distinct by the lane expansion, so (1) gives \(N\ge \exp(|J_n|\ln2+gn-O(\sqrt n\ln(2n)))\). Two different representatives have a nonzero difference \(W\) modulo \(T^m\mp2\), which is irreducible by Eisenstein. Their nonzero integer resultant has log absolute value at most \(m\ln(2n)+n\ln2\), by evaluation on the root circle. If this pair collides at *any* root at a prime \(p\), then \(p\) divides this integer. For two uniform independent representatives, the probabilities of such off-diagonal incidences, summed over all \(p\in[X,2X]\), \(m\le M=(2X)^\delta\), the two signs and the at most two relevant widths, total \(O(M+M^2\ln(2n)/n)\). Outside the stated exceptional set, each summand at that prime is at most \(\exp(-|J_n|\ln2-cn+C\sqrt n\ln(2n))\) by Markov's inequality. The full collision probability at any one root is at most this plus \(1/N\). The support is at least the reciprocal of that probability, and the binary denominator is at most \(2^{|J_n|}\). This proves (3).

## The sharp common rate for a growing interval of strides

Fix \(0<\theta<1\). If \(M_n\to\infty\) and \(M_n\ln(2n)=o(n)\), the following rate exists and is independent of that sequence:
\[
 \lim_{n\to\infty}\ \max_{|J|=\lfloor\theta n\rfloor}
       \ \min_{1\le m\le M_n}\frac{F_m(J)}n
   =\kappa_\theta
   =\max_{\mu}\inf_{m\ge1}
     \left[\theta f(1)-\sum_{l\ge2}c_l
                      \mathbb E_\mu\prod_{j=0}^{l-1}X_{jm}\right]. \tag{4}
\]
Here \(\mu\) runs through stationary binary processes on \(\mathbb Z\) of mean \(\theta\). At every prime of natural width \(n\), the optimizing masks on the left attain at least \((\kappa_\theta-o(1))n\) at all actual roots for \(m\le M_n\), by the all-mask estimate in (2).

For the upper bound in (4) extend each optimizing word periodically and take a subsequential weak limit after uniformly randomizing the origin. At each fixed stride the finite-word observable divided by \(n\) converges to its stationary functional. The boundary discrepancy is \(O(m/n)\) since \(\sum l c_l<\infty\). The mean-\(\theta\) stationary laws form a compact set, and the infimum of these continuous functionals is upper semicontinuous. For the lower bound, sample independent consecutive blocks of length \(B\) from an optimizing stationary law, using a shorter last block, with \(M_n\ll B\ll n/\ln(2n)\) and both ratios diverging. Cutting or rejoining a block boundary costs \(O(m)\), by summing \(l m c_l\) over the progressions crossing it. Thus the mean finite gain at stride \(m\) differs from \(n\) times its stationary functional by \(O(m(n/B+1))\). Changing a block costs \(O(B)\). Bounded differences and a union bound over \(m\le M_n\) show that all gains and the mask size simultaneously differ from their means by \(o(n)\) on some realization. Correcting the size changes each gain by \(o(n)\).

The Bernoulli process gives \(g_\theta=(1-\theta)^2\sum_{l\ge1}\theta^l f(l)\) in (4). In fact \(\kappa_\theta>g_\theta\) for **each** \(0<\theta<1\). Take independent uniform \(A,B\) on the circle and, conditionally, independent bits with probabilities \(\theta+\varepsilon h(A+iB)\), where \(h(t)=\cos(2\pi t)-\cos(4\pi t)\) and \(\varepsilon>0\) is sufficiently small. This is stationary; every nonzero stride has the same law since \(mB\) is uniform. The centered first and distinct-site second correlations vanish. For three distinct sites the product of their \(h\)'s integrates to \(-1/4\) if they form an arithmetic progression and to zero otherwise. Indeed the three Fourier frequencies must sum to zero and have zero index-weighted sum, forcing \(1,1,-2\) or the negative, with the frequency of magnitude two in the middle. If \(t_l\) counts the three-term progressions in \([0,l)\), the resulting gain exceeds \(g_\theta\) by
\[
          \frac{\varepsilon^3}{4}
                \sum_{l\ge3} c_l t_l\theta^{l-3}+O(\varepsilon^4).
\]
The error is uniform because fourth derivatives of a product of \(l\) allowed probabilities are bounded by \(16l^4\) and \(\sum l^4c_l<\infty\). The \(l=3\) coefficient is positive.

For comparison \(\kappa_{1/2}\le\tfrac14\ln(7/4)\). For every stationary process some strides have pair correlation at least \(\theta^2-o(1)\), by the mean ergodic theorem. At such a stride the density \(s\) of starts of one-runs is at most \(\theta(1-\theta)+o(1)\). The stationary gain is the expected \(f(\text{length})\) charged at run starts; all-ones components give zero. Starting runs contain at most \(\theta\) sites per unit length in expectation. Concavity of the linearly interpolated \(f\) bounds the gain by \(s f(\theta/s)\), increasing with \(s\), with limiting value zero at \(s=0\). This gives the displayed bound at \(\theta=1/2\). The exact closed form of (4) and its extension to unrestricted growing ranges remain open.

Finally, literal repetition of any fixed short mask of period \(b\), including any fixed guard inside the period, has \(F_b(J)\le b\ln2\) at every width: the \(b\) lanes are constant. Thus even full native binary injectivity does not make this particular tensorization preserve a positive doubling rate. The mixed laws in (4) allow different short pieces to be chosen. [General field-drop sufficient conditions and the repeated radical game](which-power-field-drops-amplify-a-common-cyclic-doubling-test.md)

The native conclusion of (1) extends to **all nonzero algebraic numbers that are not algebraic units**. For every individual mask, the exact minimum over these numbers equals \(\min_{1\le m\le n}F_m(J)\). Thus \(gn+O(\sqrt n\ln(2n))\) is the worst log gain of this particular explicit mask over the whole class. At the single split test prime for width \(n\) this is also the minimum over the marks realizing those native partitions. The general identity uses valuations at a finite place and includes nonintegral algebraic numbers. [Exact worst nonunit on every mask, (4)](which-power-field-drops-amplify-a-common-cyclic-doubling-test.md#the-exact-worst-nonunit-on-every-mask)
