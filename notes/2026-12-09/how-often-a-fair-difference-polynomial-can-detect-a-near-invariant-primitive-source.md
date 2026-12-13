# How often a fair difference polynomial can detect a near-invariant primitive source

At a monic irreducible polynomial \(P\) of a nontorsion algebraic unit, write \(c_n(P)\) for the collision probability of two fair binary words on the first \(n\) consecutive powers of a root, and \(r_n(P)=c_{n+1}(P)/c_n(P)\). A rotation-primitive polynomial has gcd one among its positive occupied exponents. Fix \(0.85\le\tau<1\). Sample one monic polynomial
\[
                  W_n(T)=T^n+\sum_{i<n}(B_i-B_i')T^i,
\]
with independent fair bits. This is the fair difference conditioned on terminal disagreement and normalized to leading coefficient one. Let \(A_n\) be the number of rotation-primitive \(P\) with \(r_n(P)>\tau\), and \(Z_n\) the number among them dividing \(W_n\).

There are absolute \(c,C>0\) such that, for all sufficiently large \(n\),
\[
       \Pr(Z_n>0)\ \le\ \mathbb E Z_n
       \ \le\ C\exp\!\left[-cn\left(\frac{\ln\ln n}{\ln n}\right)^3\right].
                                                                         \tag{1}
\]
The same upper bound applies to the expected **total degree** detected, including rotation-imprimitive sources. Under a Lehmer gap the right side improves to \(C e^{-c'n}\) with \(c'\) depending on the gap. Under failure of Lehmer, \(A_n\) tends to infinity in density among the widths, while
\[
       \lim_{N\to\infty}-\frac1N\ln\!\left(
         \frac1N\sum_{n=N}^{2N-1}\Pr(Z_n>0)\right)=0 .                  \tag{2}
\]
Thus individual and polynomially many ordinary samples can miss all sources even when their unweighted number tends to infinity in density. The average in (2) concerns the probability of at least one actual irreducible factor.

Breuillard and Varjú's Proposition 38 bounds the probability of a small-measure noncyclotomic factor by \(2\exp(-c\kappa n^{4/5})\) for independent integer coefficients with squared probability mass at most \(1-\kappa\) at the interior sites and their stated coefficient-size bound. For the fair difference law one may take \(\kappa=5/8\), giving their cutoff \(H<1/16\). They also note that an exponential error in their random irreducibility theorem would imply Lehmer. Here the fair binary collision estimate gives (1) throughout the near-invariant range, and (2) concerns sources passing the ratio at the sampled width. [Breuillard and Varjú, introduction and Proposition 38](https://arxiv.org/pdf/1810.13360#page=38)

## Counting all detected factors in one sample

Put \(H(P)=\ln M(P)\). The one-step Gram determinant gives \(H(P)\le\frac12\ln(1-2\ln(2r_n(P)-1))\). For \(\tau\ge0.85\) the bound is below \(\ln\theta\), where \(\theta=1.32471\ldots\) is the plastic number. Smyth's theorem therefore makes every candidate reciprocal. Its degree \(d\) is at most \(n\) because a terminal disagreement can return. For each individual candidate there is an exact identity
\[
          \Pr(P\mid W_n)=(2r_n(P)-1)c_n(P)\le c_n(P).
\]
Indeed the origin collision after adding the last signed digit is the mean of one half of the prefix collision and the two translated prefix probabilities with weights one quarter each. The two translated probabilities coincide by symmetry. [Native one-step bound](what-near-invariance-of-one-binary-collision-forces-on-the-native-discriminant.md#exponential-tilts-at-both-ends) · [Smyth’s nonreciprocal measure bound](https://doi.org/10.1112/blms/3.2.169)

For high degrees the parity polynomial gives an aggregate estimate. Modulo two, \(W_n\) is uniformly distributed among all monic polynomials of degree \(n\). The product of all distinct reciprocal rational factors detected is again monic reciprocal modulo two, of the same total degree even if individual reductions coincide. At degree \(j\), at most \(2^{\lfloor j/2\rfloor}\) monic reciprocal unit polynomials occur and each divides the parity polynomial with probability \(2^{-j}\). The probability that the total reciprocal degree is at least \(D\) is consequently at most \(C2^{-D/2}\). In particular the expected contribution from factors with \(d\ge D\) is at most \(Cn2^{-D/2}\). [Reciprocal divisors of the parity polynomial](which-reciprocal-factors-can-be-read-from-the-parity-of-a-prime-collision.md#a-list-from-the-observed-parity-polynomials)

For the smaller degrees use the native largest-atom bound \(c_n(P)\le\exp[-n I(H(P))]\), where \(I(H)\) is increasing and \(I(H)\sim H\) at zero. In particular \(I(H)\ge c_1H\) throughout the range \(0\le H\le\ln\theta\). Dobrowolski's bound gives \(H(P)\ge h_n=c_2(\ln\ln n/\ln n)^3\) at all \(d\le n\), reducing \(c_2\) to cover the bounded degrees. At degree \(d\) the number of polynomials with \(H\le2h\) is at most \(\exp[C_1dh+C_1\sqrt d]\) by Dubickas–Konyagin’s uniform bound. Partition \(h_n\le H\le\ln\theta\) into dyadic bins \(h\le H\le2h\). For \(d\le\alpha n\), take the fixed \(\alpha>0\) small enough that \(C_1dh\le c_1nh/4\); the square-root term is \(o(nh_n)\). The expected degree caught in a bin, summed over these \(d\), is at most \(n^2\exp[-c_1nh/2]\) for all large \(n\). Summing the bins and applying the reciprocal tail to \(d>\alpha n\) proves (1). Under a gap one can start the bins at a fixed positive \(h\). [Native fair atom estimate](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber) · [Dobrowolski’s degree bound](https://doi.org/10.4064/aa-34-4-391-401) · [Dubickas–Konyagin, equation (5)](https://matwbn.icm.edu.pl/ksiazki/aa/aa86/aa8643.pdf#page=4)

## Widths at which many sources are present

For a fixed \(P\) put \(e(P)=\lim_n -n^{-1}\ln c_n(P)\). This limit equals the infimum by splitting the signed word into two independently returning blocks. It is at most \(H(P)\) by the fixed-source embedding bound on the support. For fixed \(\lambda>0\), telescoping \(-\ln r_j\) gives
\[
 \frac{\#\{N\le j<(1+\lambda)N:r_j(P)\le\tau\}}{\lambda N}
          \le \frac{e(P)}{-\ln\tau}+o_{P,\lambda}(1).                 \tag{3}
\]
The same bound holds on the initial interval \(0\le j<N\). Under failure of Lehmer, for every \(K\) and every \(\epsilon>0\) one can choose \(K\) distinct rotation-primitive nontorsion units with \(H(P)<\epsilon(-\ln\tau)/(2K)\), by descent to the power-stable primitive unit on each small-measure multiplicative line. Northcott yields infinitely many choices at arbitrarily small positive measure. On the complement of their bad widths all \(K\) qualify. Thus the upper natural density of \(A_n<K\) is at most \(\epsilon\), hence zero. [Power-stable primitive representatives](counting-slow-multipliers-after-removing-their-rotational-multiplicity.md#why-an-unbounded-coefficient-would-be-forced)

Choose just one such fixed source of arbitrarily small measure, with \(e(P)<-\ln\tau\). By (3) it qualifies at a positive fraction of each interval \([N,(1+\lambda)N)\), \(0<\lambda<1\) fixed. At these widths \(\Pr(P\mid W_n)\ge(2\tau-1)c_n(P)\ge \exp[-(1+\lambda)N e(P)-o_P(N)]\). First take \(N\to\infty\), then let \(e(P)\) tend to zero. This proves (2).

Inequality (1) also measures the change in sampling law required to obtain a witness. Under any reference experiment that uses at most \(M\) fair terminal samples with prescribed widths in \([N,2N]\), the probability \(p_0\) of detecting any qualifying factor is at most \(CM e^{-cNh_N}\), up to the absolute choice of \(c\). Dependence between samples is allowed. If another joint law has success probability \(a\), data processing for relative entropy gives
\[
          D_{\rm KL}(\mathrm{new}\Vert\mathrm{reference})
                    \ge a\ln(1/p_0)-\ln2 .
\]
For \(\ln M=o(Nh_N)\), success bounded away from zero therefore costs \(\gg Nh_N\) in relative entropy. This concerns an unconditioned reference experiment. The fair bridge conditional on a return at a known source uses a different reference law.

## A quantitative comparison with the least collision rate in a prescribed family

Fix \(0<h_0<\ln\theta\) and any nonempty family \(\mathcal P\) of nontorsion irreducible unit polynomials with \(H(P)\le h_0\). It may contain only rotation-primitive sources. Write \(e_*=\inf_{P\in\mathcal P}e(P)\), and let \(Z_n(\mathcal P)\) count the factors in this family that divide \(W_n\) and satisfy \(r_n(P)>\tau\). Suppose \(e_*>0\). Define
\[
 a_0=\ln2-h_0/2,\qquad b=\left\lfloor a_0/e_*\right\rfloor,\qquad
 g_b=-\ln\!\left(4^{-b}\binom{2b}{b}\right).
\]
Since \(e_*\le h_0<\ln\theta\), \(b\ge1\). For the mean probability in (2) formed with \(Z_n(\mathcal P)\), put \(L_N=-N^{-1}\ln\big(N^{-1}\sum_{N\le n<2N}\Pr(Z_n(\mathcal P)>0)\big)\), taking \(+\infty\) if the probability is zero. Then
\[
  \liminf_N L_N\ \ge\ e_*\!\left(1-\frac{h_0}{2g_b}\right).
  \qquad
  e_*<-\ln\tau\quad\Longrightarrow\quad
                      \limsup_N L_N\le e_* .                           \tag{4}
\]
For a fixed \(h_0\) the relative loss in the lower bound is \(O(h_0/\ln(1/e_*))\) as \(e_*\downarrow0\). The same lower bound on the exponential rate applies to the expected total degree captured, even with the terminal ratio test omitted.

Indeed at degree \(d\) the fixed-\(T\) Dubickas–Konyagin theorem bounds the number of candidates by \(\exp[(h_0/2)d+o(n)]\), uniformly for \(d\le n\). Each prefix collision probability is at most \(e^{-ne_*}\). When \(bd\le n\), the first \(bd\) sites give another bound \(c_n(P)\le e^{-dg_b}\). To see this integrate the squared Fourier product on the dual of the power order. Each consecutive \(d\)-site block is a lattice basis since \(P\) is a unit polynomial. Hölder over the \(b\) blocks reduces the integral to the \(b\)-th moments of one block's product, whose \(d\) independent uniform circle coordinates give \(\big[4^{-b}\binom{2b}{b}\big]^d\). Dropping later squared factors only increases the integral. Hence the degree-\(d\) summand, apart from \(e^{o(n)}\), is at most \(\exp[(h_0/2)d-\max(ne_*,dg_b)]\). Maximizing at the crossing of the two linear bounds gives the exponent in (4). When \(d>n/b\), one basis gives \(c_n(P)\le2^{-d}\), so the degree-\(d\) summand is at most \(\exp[-a_0n/b+o(n)]\le\exp[-ne_*+o(n)]\). Multiplying by \(d\), summing \(d\le n\) and then averaging the widths preserves the lower bound on \(L_N\). For its upper bound, apply (3) to a single member with \(e(P)\) arbitrarily close to \(e_*\), use its exact terminal hit probability as above, and let \(\lambda\downarrow0\). [Dubickas–Konyagin, Theorem (ii)](https://matwbn.icm.edu.pl/ksiazki/aa/aa86/aa8643.pdf#page=3)

## What a single fair sample detects at the original prime width

Take \(X=2^{n-1}<p<2X\), a fixed \(0<\delta<1/2\) and \(0.85\le\tau<1\). Let \(\mathcal Y_p\) consist of the \(y\in\mathbb F_p^\times\) such that \(\varphi(\operatorname{ord}_p y)>n\), \(c_n(y)\ge p^{-\delta}\) and \(r_n(y)>\tau\). Outside a set of at most
\[
             O(X^{2\delta}n\ln(2n))+
                    \exp[(\tfrac12\ln\theta+o(1))n]
\]
dyadic primes, the actual group satisfies
\[
   \Pr\big(\exists\,y\in\mathcal Y_p:\ W_n(y)=0\bmod p\big)
       \le C\exp\!\left[-cn\left(\frac{\ln\ln n}{\ln n}\right)^3\right]. \tag{5}
\]
In particular the probability covers the union of the qualifying marks even when the tested mark may be chosen after the tape is drawn.

The two-word recovery argument applies with the first exceptional term displayed above. Indeed the opposite-terminal collision has probability \((r_n(y)-1/2)c_n(y)\ge0.35c_n(y)\); a width-\(n+1\) signed word at a mark with \(\varphi(\operatorname{ord}_p y)>n\) has no marked cyclotomic factor. Thus each \(y\in\mathcal Y_p\) is a root of a nontorsion monic unit factor \(P\) of degree at most \(n\) with \(r_n(P)>\tau-1/n\). Its log measure is below \(\ln\theta\) for all large \(n\), uniformly at the endpoint \(\tau=0.85\). The proof of (1) bounds detection of **any** nontorsion reciprocal factor of log measure at most \(\ln\theta\) before applying the ratio or primitivity tests. For the catalogue size take a fixed \(T<\theta\) greater than the limiting native measure cutoff at \(\tau=0.85\). The fixed-\(T\) counting theorem summed through degree \(n\) gives at most \(\exp[(\tfrac12\ln\theta+o(1))n]\) distinct labels.

For a catalogue label with root \(\beta\), on \(P\nmid W_n\) we have \(0\le\ln|N(W_n(\beta))|\le d\ln(n+1)+nH(P)\). Every additional root of \(W_n\) among the reductions of \(P\) costs \(\ln p\) in this norm, since the distinct evaluation ideals in the power order are comaximal. Summing and averaging shows that the contribution of each \(P\) over all prime-root pairs is \(O(\ln(2n))\). Markov at the right side of (5) costs \(\exp(o(n))\), included in the second exceptional term. Adding the native hit bound proves (5). [Two-word recovery and the all-roots norm charge](counting-the-native-factors-of-a-large-terminal-collision-ratio.md)

Under failure of Lehmer the following contrast holds at actual primes. Given \(K\) and \(\epsilon>0\), choose the fixed \(K\) distinct rotation-primitive sources in (3) with \(H(P)<\delta\ln2\) as well. At a set of widths of lower natural density at least \(1-\epsilon\) all their native ratios exceed \(\tau\). In each sufficiently large such width, a positive fraction of dyadic primes, with the constant depending on the fixed sources, splits their joint normal closure. At those primes the entire binary partitions through width \(n+1\) transfer, since \(d\ln(n+1)+nH(P)<\ln X\) for each fixed source. Their native \(c_n(P)\ge\exp[-nH(P)-O_P(\ln n)]\) passes the prefix cutoff. Different fixed labels stay disjoint after reduction, and their reductions of order at most \(\sqrt p\) occur at a vanishing relative frequency by the fixed-source order estimate. Thus a positive fraction of that dyad has at least \(K\) different rotation-primitive labels represented among the high-order marks in (5). [Fixed-source high-order estimate](the-prime-mean-at-one-prescribed-binary-splitting-stride.md#recovering-all-the-field-points-from-the-shorter-word)
