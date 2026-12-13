# Covering a prime cycle near the lower bound from the number of inputs

Let \(C\subseteq\mathbb F_p\) have size \(b\ge2\) and let \(T=\ln p/\ln b\). Let \(G\subseteq\mathbb F_p^\times\) be a set of available directions. Suppose \(|G|\ge p^\eta\) and the uniform law on \(G\) has every nonconstant additive Fourier coefficient of magnitude at most \(p^{-\eta}\), for a fixed \(\eta>0\). Write \(S(C,G)\) for the least number of **distinct** \(z_i\in G\) such that \(\sum_i z_i C=\mathbb F_p\). Uniformly in \(C\), at every sufficiently large prime,
\[
       \lceil T\rceil\ \le\ S(C,G)\
                 \le\ \lceil T\rceil+\lceil\log_2 T\rceil+O_\eta(1).     \tag{1}
\]
In particular \(S(C,G)=(1+o(1))\ln p/\ln b\) for any \(2\le b=p^{o(1)}\), including fixed \(b\). No regularity of \(C\) or assumption on its difference set is required.

In the application to Lehmer, \(C=S_{5m}(y)\) is the binary list at the given base, with \(m=\lfloor(\log_2p)/5\rfloor\); all generators of the exact order \(N=\operatorname{ord}_p(y)>p^{1/3}\) are available. Their set meets the assumptions with an absolute \(\eta>0\). Thus if this high-order binary list has subpolynomial size, the number of directions required for full coverage is determined to relative error \(o(1)\) by its cardinality alone. Formula (1) improves on taking two blocks, each long enough to cover over half of the field. It concerns attainable endpoints; the endpoint distribution can be nonuniform. [Exact-order criterion and character sum bound](a-logarithmic-family-of-generators-at-one-order-would-witness-failure-of-lehmer.md#the-uniform-covering-question-on-one-cyclic-subgroup)

## Reaching small complement at the counting scale

Deleting at most \(4\log_2p+O_\eta(1)\) previously used elements changes the Fourier coefficients of the uniform law on \(G\) by \(O_\eta((\ln p)/|G|)\). In all subsequent averages over fresh directions the bias is therefore at most \(p^{-\eta/2}\) for large \(p\). Put \(\beta=\min(\eta/8,1/8)\), \(b_0=\min(b,\lfloor p^\beta\rfloor)\) and \(T_0=\ln p/\ln b_0\). Retain any \(b_0\) points of \(C\), and let \(\mu\) be uniform on them. Use unnormalized characters \(e_p(v)=e^{2\pi i v/p}\) and \(\widehat\mu(\xi)=\sum_v\mu(v)e_p(v\xi)\). For every nonzero \(\xi\), expansion of the Fourier square gives
\[
        \mathbb E_z|\widehat\mu(z\xi)|^2
                 \le b_0^{-1}+p^{-\eta/2}
\]
conditionally on any previously used directions. The equal-endpoint terms contribute \(1/b_0\). Take \(t=\lceil T_0\rceil+4\) choices without replacement, let \(\nu\) be the convolution of their scaled measures, and iterate the conditional bound. If \(\rho\) is the fraction of residues outside the sumset of the retained points, Parseval gives
\[
 \mathbb E\rho\le\mathbb E\sum_{\xi\ne0}|\widehat\nu(\xi)|^2
 \le p(b_0^{-1}+p^{-\eta/2})^t\le (1+o(1))b_0^{-4}.                    \tag{2}
\]
Indeed the defect \(p\nu(v)-1\) equals \(-1\) at every missing residue and \(t b_0 p^{-\eta/2}=o(1)\) uniformly. Some choice has \(\rho\le2b_0^{-4}\). In general, replacing 4 by any integer \(j\ge1\) with \(t\le 3\log_2p\) bounds the expected uncovered fraction by \((1+o(1))b_0^{-j}\). Markov's inequality then gives the corresponding failure probability for random choices.

## Clearing the last residues

Write \(B\) for the missing residues after any stage. Take distinct \(c_0,c_1\) in \(C\). After allowing another direction \(z\), the new missing residues lie in \((B+zc_0)\cap(B+zc_1)\). If \(\rho=|B|/p\), the average size of this intersection divided by \(p\) is at most
\[
                       \rho^2+p^{-\eta/2}\rho(1-\rho).                  \tag{3}
\]
In fact its nonconstant Fourier terms are the squared coefficients of \(1_B\) in uniform measure multiplied by the bias at \((c_1-c_0)\xi\). The sum of these weights is \(\rho-\rho^2\). Hence one unused direction gives at most this fraction of holes.

Until \(\rho<p^{-\eta/2}\), (3) permits \(2\rho_{\rm new}\le(2\rho)^2\). The choice in (2) starts with \(2\rho\le4b_0^{-4}\le b_0^{-2}\), so no more than \(\lceil\log_2T_0\rceil+1\) iterations can occur before crossing the threshold or filling the field. Below the threshold each step multiplies the fraction by at most \(2p^{-\eta/2}\le p^{-\eta/3}\) for large \(p\). After \(O_\eta(1)\) further steps it is strictly less than \(1/p\), hence zero. The total number of steps is below the deletion allowance. If \(b\le p^\beta\), we have \(b_0=b\), while for larger \(b\), \(T_0\) is bounded solely in terms of \(\eta\). This proves (1); its lower bound counts at most \(b^s\) outputs after \(s\) directions.

## Restricting the directions to a prescribed interval of powers

For any fixed \(\lambda>0\), the same conclusion holds with an \(O_\lambda(1)\) error when \(G\) consists only of exact-order generators \(y^j\) in any interval of \(L\) exponents with \(p^\lambda\le L\le N\). Kurlberg's theorem on incomplete geometric progression sums gives a fixed power saving for every nonconstant character averaged over an exponent interval of length at least \(p^{\lambda/3}\), up to the order of the base. Its starting index merely multiplies the character argument by a nonzero scalar. To restrict to \((j,N)=1\), apply Möbius inversion over \(d\mid N\). For \(d\le p^{\lambda/2}\), consecutive multiples of \(d\) in the interval give a progression in base \(y^d\) of length at least \(L/d-1\ge p^{\lambda/3}\). This length is at most \(N/d\) as \(d\mid N\) and \(L\le N\). For \(d>p^{\lambda/2}\), use \(L/d+1\). The number of divisors of \(N\) is \(p^{o(1)}\), and the number of eligible exponents is \(L\varphi(N)/N+O(\tau(N))=L p^{-o(1)}\). Division yields the required bias \(p^{-\eta(\lambda)}\), uniformly in the interval and in \(N\ge L\). [Kurlberg, Theorem 5.1](https://arxiv.org/pdf/0705.4573#page=13)

One may also require the chosen exponents to have mutual spacing at least \(n=O(\ln p)\), so that the \(n\)-site binary words selected by the shifts occupy disjoint positions. At every stage at most \(O((\ln p)^2)\) candidates are then unavailable, with the same weakened bias as in (2)–(3). For \(C=S_n(y)\) this realizes full coverage on the union of the indicated translated binary lists. The interval length required in this assertion is polynomial in \(p\). Replacing it by \(O(\ln p)\) while keeping a uniform number of translates would force the Lehmer gap.

## Pointwise mixing at the largest-atom threshold

For a probability law \(\mu\) on \(\mathbb F_p\), put \(h=-\ln\max_x\mu(x)\), and suppose \(\ln2\le h=o(\ln p)\) as \(p\) varies. Let \(V_i\) be independent with law \(\mu\). Choose independent directions \(z_i\) uniformly in \(G\). Conditional on those fixed directions let \(\nu_s\) be the law of \(\sum_{i=1}^s z_i V_i\). For any fixed \(0<\varepsilon<1\) and
\[
          s=\left\lceil(1+\varepsilon)\frac{\ln p}{h}\right\rceil,
          \qquad \delta=\varepsilon^2/2048 ,
\]
with probability \(1-o(1)\) over the directions,
\[
               \max_{x\in\mathbb F_p}|p\nu_s(x)-1|\le p^{-\delta}.       \tag{4}
\]
The directions are also distinct with probability \(1-o(1)\). With at most \((1-\varepsilon)(\ln p)/h\) directions, the most probable input tuple alone gives \(p\max_x\nu_s(x)\ge p^\varepsilon\) for every choice of directions. This identifies the pointwise threshold when \(\ln p/h\) tends to infinity. For uniform endpoints \(h=\ln b\). For a fair binary power list one uses the entropy of its **most probable endpoint with the original bit multiplicities**. The near-capacity assertion concerns unrestricted choices in the allowed direction pool, which can consist of the exact-order powers in the prescribed polynomial window above.

Here and below a matrix with \(q\) rows is called admissible at distance \(D\) if every nonzero linear combination of its rows has at least \(D\) nonzero coordinates. For a fixed such \(q\)-by-\(n\) matrix \(M\), each nonconstant Fourier coefficient of \(M(z_1,\ldots,z_n)^\mathsf{T}\) has modulus at most \(p^{-\eta D}\) by independence of the directions. If \(D>(q+1)/\eta\), Fourier inversion bounds its probability at any point by \(2p^{-q}\) for all large \(p\).

**The first directions control the mean-square deviation and truncate the largest atom.** Set \(t=\lceil(1+\varepsilon/2)(\ln p)/h\rceil\), and \(f=p\nu_t\). The diagonal contribution to the directional Fourier-square average is \(\sum_v\mu(v)^2\le e^{-h}\). With \(U\) uniform measure on the field, we obtain
\[
    \mathbb E_z\|f-1\|_{L^2(U)}^2
                  \le p(e^{-h}+p^{-\eta})^t\le(1+o(1))p^{-\varepsilon/2},
\]
since \(t=O(\ln p)\) and \(e^h=p^{o(1)}\). Thus \(\|f-1\|_{L^2(U)}^2\le p^{-\varepsilon/3}\) with probability \(1-o(1)\). We also need \(\max f\le p^\delta\).

To prove this second estimate take \(q_0=\lceil3/\delta\rceil\), \(D_0=\lceil(q_0+2)/\eta\rceil\). Draw \(q_0+1\) independent rows \(v_0,\ldots,v_{q_0}\) from the original product law on input words of length \(t\). Consider the matrix of the \(q_0\) differences \(v_i-v_0\). The expected total word probability of the tuples with an admissible difference matrix at distance \(D_0\) whose images are all equal is at most \(2p^{-q_0}\), by the fixed-matrix bound.

If the largest fiber of a given choice of directions has word probability \(w\ge p^{-1+\delta}\), draw the rows conditional on lying in this fiber. Given the earlier rows with admissible differences, a new row can spoil admissibility only if, after deleting fewer than \(D_0\) coordinates, it belongs to the affine span of the earlier projected rows. The span has dimension at most \(q_0\). In any affine subspace of dimension at most \(q_0\), the choice of at most \(q_0\) pivot coordinates determines all the other coordinates. Hence under the original product law the probability that a row lies in any such deleted-coordinate condition is bounded in total by
\[
          O_{D_0}((1+t)^{D_0})e^{-(t-D_0-q_0)h}
                     \le p^{-1-\varepsilon/2+o(1)}.
\]
Dividing by \(w\) shows that the conditional probability of spoiling admissibility at any of the finitely many stages is \(o(1)\). The word probability of admissible coincident tuples for those directions is at least \(w^{q_0+1}/2\). Comparing with the expectation gives probability at most \(4p^{1-\delta(q_0+1)}=o(1)\) of a fiber that large. Hence we can condition on \(\|f-1\|_{L^2(U)}^2\le p^{-\varepsilon/3}\) and \(\max f\le p^\delta\) for the rest of the proof.

**The last directions average the deviations simultaneously at all targets.** Write \(n=s-t\), \(q=\lceil16/\varepsilon\rceil\), \(D=\lceil(q+2)/\eta\rceil\). Draw \(q\) independent rows of length \(n\) from \(\mu^{\otimes n}\) to form a matrix \(M\). Its probability of failing admissibility at distance \(D\) is at most
\[
        O_{q,D}((1+n)^{q+D})e^{-(n-D-q)h}=p^{-\varepsilon/2+o(1)} .      \tag{5}
\]
Indeed, after deleting fewer than \(D\) exceptional columns the remaining columns in a failing matrix span a proper linear subspace. Choose at most \(q-1\) of the remaining columns as its basis. Condition on the chosen columns and on which positions were deleted. Every other column then has probability at most \(e^{-h}\) of satisfying the nonzero linear constraint defining a hyperplane containing that span, by fixing all but one entry. A union bound over the positions gives (5).

Put \(g=|f-1|\), so \(\|g\|_\infty\le p^\delta\) and \(\mathbb E_U g\le p^{-\varepsilon/6}\). For fixed remaining directions \(z=(z_{t+1},\ldots,z_s)\) and fixed target \(x\), set \(u=\mathbb E_v g(x-v\cdot z)\) over one remaining input row \(v\). If \(u>p^{-\delta}\), then
\[
 \mathbb E_M\!\left[1_{\{M\ {\rm admissible}\}}
              \prod_{i=1}^q g(x-(Mz)_i)\right]
 \ge u^q-p^{q\delta}\Pr(M\ {\rm fails})
 \ge \tfrac12p^{-q\delta}
\]
for large \(p\), since \(2q\delta<\varepsilon/2\). On the other hand, averaging this same nonnegative expression over \(z\) gives at most \(2(\mathbb E_U g)^q\le2p^{-q\varepsilon/6}\) for every \(x\), using the fixed admissible matrix bound in dimension \(q\). Markov's inequality and a union bound over the \(p\) targets show that the probability that any \(u>p^{-\delta}\) is at most \(4p^{1+q\delta-q\varepsilon/6}=o(1)\). Since \(|p\nu_s(x)-1|\le u\), this proves (4).

The same proof works with a different pool at each position provided all have the same size and Fourier-bias lower and upper bounds, respectively. For a single prescribed exponent interval, with probability \(1-o(1)\) no two random directions are within \(O(\ln p)\) in exponent, by a union bound. Thus the fair binary words in (4) can be realized on disjoint translated positions without altering their laws.

Taking successively smaller fixed exponent-window parameters and smaller fixed excesses \(\varepsilon\) gives a further conclusion along every sequence with \(T=\ln p/h\to\infty\). There is a window length \(L=p^{o(1)}\), uniform over the starting exponent, on which \((1+o(1))T\) independent exact-order directions give relative pointwise error \(o(1)\) with probability \(1-o(1)\). For the \(j\)-th step first take \(\lambda=\varepsilon=1/j\) fixed; wait until the proved bounds on bias, spacing, failure and \(p^{-\varepsilon^2/2048}\) hold with errors at most \(1/j\). Then increase \(j\) along the sequence. This diagonalization supplies no logarithmic bound on \(L\).

For independent uniform directions from the whole additive group and a binary input, Erdős and Rényi gave the covering upper bound with a logarithmic correction. Erdős and Hall established relative pointwise uniformity above the first-order threshold in arbitrary finite abelian groups. The arguments above address restricted exact-order direction pools in a prime field and allow the entire input law to vary with the prime. [Erdős and Rényi, Theorem 2](https://renyi.hu/~p_erdos/1965-15.pdf) · [Erdős and Hall, *Probabilistic methods in group theory II*](https://users.renyi.hu/~p_erdos/1976-34.pdf#page=2)

## One list of shifts for every slow base at the prime

At width \(n=5\lfloor(\log_2p)/5\rfloor\), let \(\mu_y\) be the law of a fair binary sum on the \(n\) powers of \(y\), with largest-atom entropy \(h_y\). Fix \(a(p)=o(\ln p)\), \(0<\lambda<1/3\) and \(0<\varepsilon<1\). In any interval of \(\lceil p^\lambda\rceil\) exponents, one can choose a single ordered list of \(O(\ln p)\) shifts, all coprime to \(p-1\) and mutually spaced by at least \(n\), with the following property. At **every** \(y\) of order \(>p^{1/3}\) with \(h_y\le a(p)\), use the first \(\lceil(1+\varepsilon)\ln p/h_y\rceil\) shifts. The fair binary sum on the resulting disjoint union of \(n\)-site lists has relative pointwise error at most \(p^{-\varepsilon^2/2048}\). This list works across different exact orders at the same prime. Each base uses shifts that preserve its own order.

Indeed, summing collision probabilities of the fair binary law over all \(y\) gives at most \(p2^{-n}+n\). Identical input words contribute \(p2^{-n}\) and otherwise their nonzero difference polynomial has degree below \(n\), with at most \(n\) roots in \(\mathbb F_p\). Since \(\sum_x\mu_y(x)^2\ge e^{-2h_y}\), there are only \(O((\ln p)e^{2a(p)})=p^{o(1)}\) bases to consider. Sample exponents independently from the indicated interval restricted to \((j,p-1)=1\). For each eligible \(y\), the proof of the interval bias applies with Möbius inversion over divisors \(d\mid p-1\); the order of \(y^d\) is at least \(N/d\), so the same estimates hold. Every admissible exponent gives a distinct residue in this interval, since its length is below \(N\). The failure probability proved in (4) is \(O(p^{-\varepsilon/6+o(1)})\), uniformly for all the above \(h_y\). Also \(h_y\ge\ln2\) for nonzero \(y\) since the first fair bit already has that maximal atom. A stream of \(\lceil(1+\varepsilon)(\ln p)/\ln2\rceil\) independent choices therefore handles all those bases with probability \(1-o(1)\) by a union bound; the spacing condition fails with probability \(o(1)\) as well. Taking \(\lambda,\varepsilon\downarrow0\) sufficiently slowly yields a common \(p^{o(1)}\)-length window and \((1+o(1))(\ln p)/h_y\) directions simultaneously for all \(h_y\le a(p)\).

For a fixed excess \(\varepsilon\) and fixed window parameter \(\lambda\), one may take \(a(p)=c_{\varepsilon,\lambda}\ln p\) with a sufficiently small fixed positive \(c_{\varepsilon,\lambda}\). To see this, take the resulting fixed pool exponent \(\eta=\eta(\lambda)\) and distances \(D_0,D\) from (4). Choose \(c\le\min(\eta/3,\varepsilon/[100(1+q_0+D_0+q+D)])\). The factors \(e^{(D_0+q_0)h}\) and \(e^{(1+D+q)h}\), including the last-block rounding loss, now cost at most \(p^{\varepsilon/100}\). The counts of deleted positions remain \(p^{o(1)}\) for fixed distances. These losses fit the margins in both matrix bounds. The initial Fourier estimate still has \(te^h p^{-\eta}=o(1)\). Thus the failure bound at each base remains \(O(p^{-\varepsilon/6+o(1)})\) and dominates the \(O((\ln p)p^{2c})\) candidate bases.

## The amount of character cancellation needed in the direction pool

For (4) one can replace the power saving \(p^{-\eta}\) by the weaker hypothesis
\[
       \max_{\xi\ne0}\left|\mathbb E_{z\in G}e_p(\xi z)\right|
                           \le \exp(-C_\varepsilon h)                     \tag{6}
\]
for a constant \(C_\varepsilon\), still assuming \(\ln2\le h=o(\ln p)\). With independent sampling no size assumption on \(G\) is needed for mixing. If \(|G|/T^2\to\infty\), the chosen directions are distinct with probability \(1-o(1)\).

To verify the replacement put \(T=\ln p/h\), \(D_0=\lceil(q_0+2)T/C_\varepsilon\rceil\), \(D=\lceil(q+2)T/C_\varepsilon\rceil\). The joint Fourier bounds for admissible matrices remain \(2p^{-q_0}\) and \(2p^{-q}\), respectively. The number of coordinates allowed to be deleted may now grow. Write \(H_{\rm bin}(u)=-u\ln u-(1-u)\ln(1-u)\). Choose \(0<a<1/2\) so small that \(a+H_{\rm bin}(a)/\ln2\le\varepsilon/100\). Take \(C_\varepsilon\) sufficiently large that \(D_0/t,D/n\le a\) for all large \(T\) and \(\ln(1+2^{-(C_\varepsilon-1)})/\ln2\le\varepsilon/100\). For \(l\) equal to \(t\) or \(n\), summing over up to \(al\) deleted positions and allowing arbitrary values there costs, relative to \(e^{-l h}\), at most
\[
             e^{al h}\sum_{i\le al}\binom li
                 \le \exp\{l h[a+H_{\rm bin}(a)/\ln2]\}
                 \le p^{\varepsilon/40}
\]
for all large \(p\), using \(l\le 2T\). The costs of \(q_0\) pivot entries or choosing up to \(q-1\) basis columns are still \(p^{o(1)}\). Hence the deleted-coordinate estimate in the first stage is at most \(p^{-1-\varepsilon/2+\varepsilon/40+o(1)}\), and the last-stage bad-matrix probability is at most \(p^{-\varepsilon/2+\varepsilon/40+o(1)}\). For the initial Fourier square we use \((1+e^{-(C_\varepsilon-1)h})^t\le p^{\varepsilon/40}\) in place of \(1+o(1)\). All three estimates have enough slack for the two Markov bounds and \(2q\delta<\varepsilon/2-\varepsilon/40\), proving (4).

Condition (6) indicates the limitation of uniform Fourier cancellation as a way of shortening the power window. Parseval gives \(\sum_{\xi\ne0}|\widehat{\mathrm{unif}}_G(\xi)|^2=p/|G|-1\). Thus (6) itself requires \(|G|\ge p/[1+(p-1)e^{-2C_\varepsilon h}]\), of order at least \(e^{2C_\varepsilon h}\) when \(h=o(\ln p)\). Pools appreciably smaller than this would require estimates that use the distribution of the endpoint coefficients in the matrices instead of a uniform bound on every individual additive character.
