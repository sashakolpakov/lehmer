# A monotone resolvent test for the last power in the prime cycle

Let \(p\) be an odd prime and \(x\in\mathbb F_p^\times\). For the ordinary fair binary sum on \(1,x,\ldots,x^{n-1}\) let \(q_n\) denote its collision probability. Define
\[
 f(t)=\frac1{1+2\sin^2(\pi t)},\qquad
 Z_n=\frac1p\sum_{h\bmod p}\prod_{i<n}f(hx^i/p),\qquad
 u_n=-\ln(Z_n/Z_{n-1}),\quad Z_0=1.
\]
Each factor is the Fourier multiplier of the normalized resolvent \(2(4I-T_a-T_{-a})^{-1}\), where \(T_a\) is translation by \(a=x^i\). The following estimates apply simultaneously at every length and multiplier:
\[
 q_n^2\le Z_n\le q_n^{1/2},\qquad
 0\le u_{n+1}\le u_n,\qquad
 q_n\le\left(\frac{Z_n}{Z_{n-b}}\right)^{n/(2b)}\quad(1\le b\le n).       \tag{1}
\]
In particular \(|S_n|\ge \exp(nu_n/2)\). The last factor alone certifies an exponential lower bound for the number of ordinary binary subset sums if \(u_n\) stays positive uniformly.

Take the natural width \(n=\lceil\log_2p\rceil\), and suppose \(\varphi(\operatorname{ord}_p x)\ge\kappa\ln p\) for fixed \(\kappa>0\). At every sufficiently large prime with \(u=u_n\) sufficiently small, there is a monic polynomial \(Q\) with unit constant coefficient, a noncyclotomic factor vanishing at \(x\bmod p\), and
\[
                \ln M(Q)+\deg(Q)/n\ \le\ C_\kappa u .                  \tag{2}
\]
This controls all the factors of the recovered polynomial, counted with their multiplicities. In particular \(u_n\gg_\kappa(\ln\ln n/\ln n)^3\). At order \(>p^{1/3}\), replacing this by an absolute positive constant at all sufficiently large primes is equivalent to Lehmer's conjecture.

The height term has the sharper upper bound \(\ln M(Q)\le u+O(u^3)\). Conversely, a fixed source of sufficiently small positive log measure \(H\) gives a limiting last-step loss in \([H-CH^3,H]\) at all its reducing primes. Both statements use the same resolvent parameter.

## Counting one coefficient of an integer relation

Put \(\alpha=2-\sqrt3\) and \(c=(1-\alpha)/(1+\alpha)=1/\sqrt3\). The bilateral geometric law \(c\alpha^{|j|}\) on \(\mathbb Z\) has characteristic function \(f\). Thus
\[
 Z_n=c^n\sum_{\substack{m\in\mathbb Z^n\\\sum_i m_i x^i=0\bmod p}}
                            \alpha^{\sum_i|m_i|}.
\]
For these independent geometric coefficients conditioned on the displayed relation, let \(\pi_n\) be the probability that the last coefficient is zero. Then \(\pi_n=c Z_{n-1}/Z_n\) and \(u_n=\ln(\pi_n/c)\) exactly. A uniform gap asks that imposing this one cyclic-group relation increase the probability of a zero in the last coefficient by a fixed amount. All sums also have finite versions obtained by summing the geometric progressions in each residue class modulo \(p\).

In fact **two integer counts on the same finite graph at the same width** suffice. Write \(p=2m+1\), set \(a_m=1,\ a_{m-1}=3\), and recursively set \(a_{j-1}=4a_j-a_{j+1}\) down to index zero. Give residue \(v\) multiplicity \(a_{|v|}\), where \(|v|\le m\) is its distance from zero. Define
\[
 C_n(z)=\sum_{\substack{v_0,\ldots,v_{n-1}\in C_p\\
                           \sum_{i<n}v_i x^i=z}}
                         \prod_{i<n}a_{|v_i|}.
\]
With \(D=\sum_{v\in C_p}a_{|v|}=2a_0-a_1\), the normalized weights are exactly the wrapped geometric law. Indeed their recurrence gives \((2I-(T_1+T_{-1})/2)(a/D)=\mathbf1_0\), including at the two sites of maximum distance. Applying this inverse resolvent at the first power to \(C_n/D^n\) and evaluating at zero leaves the return probability of the remaining \(n-1\) powers, equal to \(Z_{n-1}\) by dilation. The count is symmetric under \(z\mapsto-z\), so
\[
            e^{u_n}=2-\frac{C_n(1)}{C_n(0)}
                    =2-\frac{C_n(x^{n-1})}{C_n(0)}.                    \tag{3}
\]
The second identity uses the last power instead. Thus a single fixed \(\delta>0\) with \(C_n(1)\le(1-\delta)C_n(0)\) throughout the high-order marks would prove exponential growth of the original ordinary subset sums. For instance (1) would give \(|S_n|\ge(1+\delta)^{n/2}\).

The opposite end of the range can be quantified without any order cutoff. Set \(r_n(x)=C_n(1)/C_n(0)\). At the natural width, for every large prime,
\[
  r_n(x)\ge 2-\sqrt3,\qquad
  \frac{1}{p-1}\sum_{x\ne0}\bigl(r_n(x)-(2-\sqrt3)\bigr)
       \ \ll\ n p^{-(1-\log_2\sqrt3)}.                                \tag{4}
\]
Indeed the difference is \(\sqrt3(1-\pi_n)\le\sqrt3(1-c^n/Z_n)\), because the all-zero integer tape is one way to return with last coefficient zero. For a bilateral geometric tape, the probability all coefficients vanish modulo \(p\) is \(b_p^n\), where \(b_p=c(1+\alpha^p)/(1-\alpha^p)\). Every other difference polynomial has at most \(n-1\) roots in the prime field. Hence the mark average of \(Z_n-c^n\) is at most \(b_p^n-c^n+(n-1)/(p-1)\). Divide by \(c^n\), using \(Z_n\ge c^n\), to get (4). For any fixed tolerance \(\eta>0\), the fraction of multipliers at which \(r_n\) differs from \(2-\sqrt3\) by more than \(\eta\) is bounded by (4) divided by \(\eta\). Uniform control concerns the other end of the range, near one.

At a fixed multiplicative order \(t\), the actual ratio is \(1-\varphi(t)/(2n)+o_t(1/n)\) along the reducing primes. In that case the corresponding torus integral localizes at its common maximum, with polynomial rather than exponential decay. [Cyclotomic calculation and quotient monotonicity](the-last-resolvent-increment-at-a-cyclotomic-factor.md)

For the first two bounds on \(Z_n\), write \(s=\sin^2(\pi t)\). One has \((1-s)^2\le1/(1+2s)\le1-2s/3\). The mean of the squared ordinary collision multiplier is at least \(q_n^2\) by Jensen. The upper kernel computes the probability that two fair words have the same endpoint when each bit of the second word is independently resampled with probability \(2/3\). For each endpoint fiber of mass \(a_y\), hypercontractivity on the binary cube bounds its simultaneous probability by \(a_y^{3/2}\). In detail, apply the noise operator of correlation \(1/\sqrt3\) to the fiber indicator and square its \(L^2\) norm. Its \(L^{4/3}\) norm squared is \(a_y^{3/2}\). Now \(\sum_y a_y^{3/2}\le(\sum_y a_y^2)^{1/2}\), proving the comparison. These arguments also hold for the character torus of a free abelian group. [Binary noise stability calculation](../../solved-conjectures/research/lehmer-mahler-measure/how-much-fair-binary-collision-mass-stays-away-from-the-fourier-zeros.md) · [Cube hypercontractivity](https://www.cs.cmu.edu/~odonnell/boolean-analysis/lecture16.pdf)

For monotonicity, the nonconstant Fourier coefficients of \(\ln f\) are positive:
\[
 \ln f(t)=2\sum_{l\ge1}\frac{\alpha^l}{l}\big(\cos(2\pi l t)-1\big).
\]
Under a Haar law tilted by any nonnegative combination of cosine characters in its log density, any two cosine characters have nonnegative covariance. Indeed take two independent Haar arguments in the form \(v+w,v-w\), where \(v,w\) are independent Haar. This change gives the correct joint law both on the odd prime cycle and on a torus. The product of the two tilting densities expands as a nonnegative sum of terms \(F(v)F(w)\), using \(\cos(a+b)+\cos(a-b)=2\cos a\cos b\) inside the exponential. The differences of the two tested cosines are products of two sines at \(v,w\). The two-copy covariance thus integrates to a sum of squares. Finite truncation and absolute convergence justify the infinite Fourier series. Consequently \(-\ln Z\) has decreasing marginal increments as more labelled sites are included, by integrating the mixed log-partition derivatives. On consecutive powers the two end deletions both give the preceding width by dilation. This proves the monotonicity and the block bound in (1). For the original collision probabilities the successive ratios can decrease. For instance at \(p=31,x=12\), the successive values \(q_2,q_3,q_4\) are \(1/4,5/32,3/32\). [Ginibre's correlation inequality](https://doi.org/10.1007/BF01646537) · [The analogous heat-product calculation](../../solved-conjectures/research/lehmer-mahler-measure/binary-subset-sums-on-arbitrary-masks-of-geometric-powers.md)

## Recovering the full algebraic quotient

Write \(L=\ln p\), \(w=\tfrac14\ln(1/u)\), and use the minimizing evaluation-kernel filtration at slope \(w\), beginning at width \(2n\). The number \(u\) is positive since the finite-frequency weights are positive and a nonzero power has a nonconstant factor. The selected lattice span at width \(m\) has codimension at most \(b_0=\lfloor L/w\rfloor\). We show it has positive codimension throughout \(2n\le m\le2n+b_0+1\le3n\), decreasing the allowed \(u\) if necessary. [Evaluation-kernel filtration](../../solved-conjectures/research/lehmer-mahler-measure/binary-growth-from-the-order-or-a-moving-rational-return.md)

Tilt uniform frequency by the product of the first \(n+m\) factors \(f_i=f(hx^i/p)\). For \(i<m\), the smaller tilt with just the sites \(i+1,\ldots,i+n-1\) has \(\mathbb E(1-f_i)=1-e^{-u}\). Since \(1-\cos(2\pi hx^i/p)\le4(1-f_i)\), its mean there is at most \(4u\). Under the larger tilt this mean can only decrease, by cosine covariance positivity and the expansion of \(\ln f\). Dropping the factors \(f_i\le1\) from the integrand of a lower bound and using Jensen yields
\[
 \frac1p\sum_h \exp\!\left[-\lambda\sum_{i<m}(1-\cos(2\pi hx^i/p))\right]
       \ge Z_{n+m}e^{-4\lambda m u}
       \ge c^n \exp[-mu-4\lambda mu].
\]
If codimension were zero, every rank-\(j\) sublattice of the dual evaluation lattice would have covolume at least \(e^{-wj}\). Each centered frequency vector \((hx^i/p\bmod1)_{i<m}\) is a distinct point of that lattice in \([-1/2,1/2]^m\). The stable-lattice Gaussian mass bound and \(1-\cos(2\pi t)\ge8t^2\) on this interval bound the left side above by \(p^{-1}(1-\exp[-c_0\lambda e^{-2w}])^{-m}\), with \(c_0>0\) absolute. Take \(\lambda=K e^{2w}\), where \(K\) is a sufficiently large fixed constant. The upper bound is at most \(p^{-9/10}\); the lower bound exceeds \(p^{-17/20}\) for \(u\) small and \(p\) large, since \(c^n=\exp[-(\ln3/(2\ln2))L+O(1)]\) and \(\lambda u=K\sqrt u\). This excludes zero codimension. [Stable Gaussian mass bound, Corollary 4.4](https://arxiv.org/abs/2610.29238)

Two consecutive widths in this interval therefore have equal positive codimension \(k\). At the first such width the lattice span consists exactly of the rational multiples of a primitive \(Q\), \(\deg Q=k\le L/w\), \(Q(0)\ne0\), \(Q(x)=0\bmod p\). Projection off this span distinguishes precisely the remainders modulo \(Q\). Write \(q_N^Q\) for the binary collision probability of those remainders. Relative collision transfer at width \(2n\) gives \(q_{2n}^Q\ge q_{2n}\exp[-o(n)]\), with the loss \(o(n)/n\to0\) as \(u\to0\). By (1), \(q_{2n}\ge Z_{2n}^2\ge 3^{-n}e^{-2nu}\), so \(q_{2n}^Q>2^{-2n}\) for small \(u\). There is a nonzero signed binary difference divisible by \(Q\). Trim the zero coefficients at the low end and apply Gauss's lemma. Both extreme coefficients of \(Q\) are units, and we choose the monic sign. Since \(k<\kappa L\), a factor marked at \(x\) must be noncyclotomic. [Full plateau degree and boundary coefficients](how-long-a-prefix-the-affine-endpoint-can-distinguish.md) · [Relative collision transfer](../../solved-conjectures/research/lehmer-mahler-measure/when-a-modular-binary-collision-is-already-an-algebraic-collision.md)

## Transferring the resolvent increment

The factor \(f\) is also the characteristic function of the difference of two independent nonnegative geometric digits, each with probabilities \((1-\alpha)\alpha^j\). Truncate either digit by taking its residue modulo \(M=2^a\), the least power of two above \(C_0\ln^2(2/u)\) for a sufficiently large absolute \(C_0\). The omitted quotient is independent, with geometric parameter \(\alpha^M\). Its squared characteristic modulus lies between \(((1-\alpha^M)/(1+\alpha^M))^2\) and one. Thus omitting these high digits changes the log of the collision probability by \(O(N\alpha^M)\) in either model.

The bits of the residue modulo \(M\) are independent biased Bernoulli digits with odds \(\alpha^{2^j}\) at its position \(j\). The coefficient map for these digit planes, in the original Euclidean site coordinates, has squared operator norm \(\sum_{j<a}4^j < M^2\). The same relative collision bound for projected independent Bernoulli planes applies to the full quotient \(Q\). For \(K_N=-\ln Z_N\) in the field and \(K_N^Q\) in the quotient it gives, for \(N=n,2n\),
\[
 0\le K_N^Q-K_N
 \le C N\alpha^M-k\ln\!\left(1-\exp[-c_1 e^{2w}/M^2]\right)
 =o(nu^j)\quad\text{for every fixed }j>0.
\]
The estimate follows from \(k\le n\), \(e^{2w}=u^{-1/2}\), and the choice of \(M\). Reduction gives the lower bound directly. The upper bound applies before choosing any irreducible factor. [Collision comparison for an arbitrary coefficient matrix](../../solved-conjectures/research/lehmer-mahler-measure/when-a-modular-binary-collision-is-already-an-algebraic-collision.md#changing-the-digit-alphabet)

In particular \((K_{2n}^Q-K_n^Q)/n\le u+o(u)\). On the native character torus the increments are decreasing by the same positivity proof, since multiplication by \(T\bmod Q\) is unimodular. The displayed dyadic increment divided by \(n\) is therefore at least the infinite-volume rate \(\lim_N K_N^Q/N\). Write \(H=\ln M(Q)\). The full-quotient binary maximum-atom bound, combined with \(Z_N^Q\le(q_N^Q)^{1/2}\), first gives an infinite rate \(\gg\min(1,H)\). In particular \(H=O(u)\). For the sharper estimate use the upper chord \(f(t)\le1-(2/3)\sin^2(\pi t)\) directly. Its right side is the Fourier multiplier of a difference of two Bernoulli digits of bias \((1-1/\sqrt3)/2\). The corresponding native zero atom is at most \(\exp[-N(H-C H^3)]\) for small \(H\), with absolute \(C\) and with multiplicities allowed. Using the transfer error above with \(j=3\) gives
\[
                      \ln M(Q)\le u+O(u^3).
\]
This is the height bound in (2), with leading coefficient one. [Native maximum-atom estimate](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber) · [Fixed biased-digit estimate (1)](../../solved-conjectures/research/lehmer-mahler-measure/biased-binary-differences-and-the-largest-polynomial-residue-class.md)

## Why the same increment pays for every dimension

Let \(A\) be multiplication by \(T\) on the integral power basis of the quotient and \(v_i=A^i1\). On the \(k\)-torus write \(\chi(h)=\prod_{i<n}f(\langle v_i,h\rangle)\). Haar invariance under \(A^T\) and Cauchy–Schwarz give \(Z_{2n}^Q\le\int\chi^2\). On this torus,
\[
    \int\chi^4\le \left(\frac{1+3/16}{2}\right)^k\int\chi.
\]
Indeed \(f(t)^4\le f(2t)\) since \(\sin^2(2\pi t)\le4\sin^2(\pi t)\). If \(\sin^2(\pi t)\ge1/2\), the ratio is at most \(3(1/2)^4=3/16\). Among the \(2^k\) preimages of each point under doubling, the first \(k\) power-basis coordinates make independent choices of half-angle. At each such site at least one choice has the smaller bound. At all other sites use the bound one. Averaging these ratios proves the integral estimate. Interpolating the first and fourth powers now gives
\[
 \frac{Z_{2n}^Q}{Z_n^Q}\le
 \left(\frac{1+3/16}{2}\right)^{k/3}.
\]
This proves \(k/n\ll u\), completing (2). Dobrowolski's theorem on the marked irreducible factor gives the stated unconditional lower bound, with bounded degrees covered by finiteness. [Dobrowolski's theorem](https://doi.org/10.4064/aa-34-4-391-401)

There are at most \(\exp[O_\kappa(1+n\eta^2)]\) eligible multipliers at any one sufficiently large prime with \(C_n(1)\ge(1-\eta)C_n(0)\), for all sufficiently small \(\eta>0\). In fact (3) gives \(u\le\ln(1+\eta)\). The marked irreducible factors in (2) therefore have degree \(d\le Cn\eta\) and log measure at most \(C\eta\). Dubickas and Konyagin bound the number in each degree by \(\exp[O(d\eta+\sqrt d)]\). At every contributing degree, Dobrowolski gives \(\sqrt d\ll d\eta\), including the bounded degrees by adjusting the constant. Summing over degrees and counting at most \(d\) field roots of each factor gives the result. It bounds the number of possible exceptions at a prime; a single exceptional sequence could still have a ratio tending to one. [Polynomial-count bound](https://doi.org/10.4064/aa-86-4-325-342) · [Degree summation for small marked factors](../../solved-conjectures/research/lehmer-mahler-measure/how-much-information-the-next-binary-power-adds.md)

## The last coefficient at a fixed algebraic source

Fix a nontorsion unit with log measure \(0<H<\ln2\), and let \(P\) be its minimal polynomial. At every sufficiently large prime reducing \(P\) to a linear factor, the field value of \(u_n\) differs from the native \(u_n^P\) by \(o(1)\) at \(n=\lceil\log_2p\rceil\). Indeed truncate the geometric digits at a power of two \(M\asymp\ln^2 n\). A nonzero difference of width at most \(n\) has nonzero norm bounded by \((nM)^{\deg P}e^{nH}<p\), so all truncated collisions agree. The total log truncation error at each of the two widths \(n-1,n\) is \(O(n\alpha^M)=o(1)\). The native increments decrease, so the last coefficient test converges to the infinite native rate \(g(P)=\lim_N K_N^P/N\).

One has \(g(P)\le H\). With probability tending to one all \(N\) independent nonnegative geometric digits are at most \(C\ln N\) for a sufficiently large constant. Their sums then occupy at most \((C'N\ln N)^{\deg P}e^{NH}\) values by packing the embeddings in small coordinate boxes. Cauchy–Schwarz bounds the collision probability below by the square of this event's probability divided by that support bound. The biased-digit lower estimate above now gives
\[
          H-C H^3\le g(P)\le H\qquad(H\text{ sufficiently small}).
\]
Thus the one conditional probability in the actual cyclic group tends to \(e^{g(P)}/\sqrt3\). The fixed-source prime limit is taken first, and the constant in the small-height comparison is degree independent.

For example, if \(P\) is Lehmer's degree-ten polynomial with Salem number \(\beta=1.1762808\ldots\), then \(g(P)\le\ln\beta\) gives \(\liminf C_n(1)/C_n(0)\ge2-\beta=0.8237191\ldots\) at its reducing primes. This includes high-order reductions on a positive proportion of primes as below. On those same primes the mean over multipliers tends to \(2-\sqrt3=0.2679491\ldots\) by (4). [Degree-ten polynomial and its reducing primes](how-randomly-deleted-vertices-recover-binary-growth-from-an-affine-spectrum.md)

If Lehmer fails, take fixed noncyclotomic units with \(H\downarrow0\). A positive dyadic proportion of completely split primes have a reduction of order \(>p^{1/3}\), by excluding divisors of the norms of \(\alpha_0^j-1\) through \(j\le(2X)^{1/3}\) for the fixed nontorsion unit \(\alpha_0\). The previous limit gives marks with \(u_n\to0\) by a diagonal choice. Conversely (2) turns any sequence of high-order marks with \(u_n\to0\) into noncyclotomic algebraic units with measure tending to one. The remaining conjectural inequality is \(\pi_n\ge1/\sqrt3+\delta\) with fixed \(\delta>0\) at all sufficiently large primes and these high orders. [Prime and order transfer](how-long-a-prefix-the-affine-endpoint-can-distinguish.md#a-positive-operator-on-the-original-cycle)
