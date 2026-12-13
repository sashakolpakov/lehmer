# A single terminal collision ratio at each prime

Let \(p\) be an odd prime and \(n=\lceil\log_2p\rceil\). Prescribe the same width for every multiplier in the field,
\[
                    m=\left\lfloor\frac{n\ln2}{2\ln(n+1)}\right\rfloor.
\]
Write \(N_j(y)\) for the number of ordered pairs of binary words on \(1,y,\ldots,y^{j-1}\) whose sums agree modulo \(p\). Use one ratio
\[
                  r(p,y)=\frac{N_{m+1}(y)}{4N_m(y)}.
\]
For the fair endpoint law \(\mu_m\), let \(f=\mu_m/\|\mu_m\|_2\), and let \(T\) translate by \(y^m\) on the additive group. The last bit gives the exact identity
\[
                    1-r(p,y)=\tfrac14\|Tf-f\|_2^2.                     \tag{1}
\]

Consider all multipliers of order greater than \(\sqrt p\). For any fixed \(K\ge0\), discard up to \(\lfloor Km\rfloor\) of them at each prime, by any rule, and let \(R_K(p)\) be the maximum surviving ratio. Let \(H_*\) denote the infimum of positive logarithmic Mahler measures of algebraic units. For every density-one set \(\mathcal P\) of primes,
\[
\begin{split}
 \limsup_{\substack{p\to\infty\\p\in\mathcal P}}R_K(p)
   &= R_*:=\sup_{\beta,\ u\ge0}\frac{c_{u+1}(\beta)}{c_u(\beta)},\\
 e^{-H_*}&\le R_*\le (1+e^{-H_*})/2 .                                 \tag{2}
\end{split}
\]
Here \(\beta\) ranges over the nontorsion algebraic units and \(c_u(\beta)\) is the probability that two fair \(u\)-bit sums agree at \(\beta\) in characteristic zero. The maximum exists for sufficiently large primes since it includes the generators of the multiplicative group before deletion and \(\varphi(p-1)\ge\sqrt{(p-1)/2}\).

In particular Lehmer is equivalent to the existence of \(\eta>0\) and \(K<\infty\) such that, on a density-one set of primes, at most \(Km\) eligible multipliers have \(r(p,y)>1-\eta\). The count uses ordinary binary words at two consecutive lengths. This also specifies a concrete almost-invariance question via (1). All noncyclotomic integral polynomials of Mahler measure strictly between one and two have a nontorsion unit factor after removing powers of the variable.

## Every measured ratio lifts

If all \(m+1\)-bit endpoints are distinct then \(r=1/2=c_1(\beta)/c_0(\beta)\). Otherwise take a nonzero signed difference vanishing at \(y\), strip its initial monomial, normalize signs and factor over the integers. Some irreducible monic unit factor \(P\) vanishes at \(y\) modulo \(p\). Its degree \(d\) is at most \(m\), and its Mahler measure is at most the coefficient two-norm \(\sqrt{m+1}\) of the host. A cyclotomic factor of degree at most \(m\) has index at most \(2m^2\), since \(\varphi(t)\ge\sqrt{t/2}\). An eligible root therefore excludes such factors for large \(p\).

At a root \(\beta\) of \(P\), every signed word \(W\) through site \(m\) with \(W(\beta)\ne0\) has
\[
        1\le |N(W(\beta))|\le(m+1)^d M(P)^m\le(m+1)^{3m/2}<p.
\]
The final inequality follows from the prescribed width. A modular zero at the marked root would make this norm divisible by \(p\). Therefore the entire partition into equal binary sums, at both lengths, agrees with its partition at \(\beta\). This proves the upper bound by \(R_*\).

The expanding conjugates give \(c_{u+1}(\beta)/c_u(\beta)\le(1+e^{-H})/2\) for \(H=\ln M(\beta)\), using the expanding Gram determinant and the variance at the common endpoint of two colliding words. In the other direction the embedded power-order lattice bounds the number of \(j\)-bit sums by \(C_\beta(j+1)^d e^{jH}\). Cauchy–Schwarz gives the reciprocal as a lower bound on \(c_j(\beta)\). Multiplying the first \(j\) consecutive ratios shows that their supremum is at least \(e^{-H}\). These arguments give the second line of (2). [Native one-step inequality](reading-all-short-fair-collision-profiles-from-two-punctured-eigenvalues.md#a-one-step-estimate-from-all-expanding-conjugates)

## One native ratio appears at more than any fixed multiple of the width

Fix a native value \(r=c_{u+1}(\beta)/c_u(\beta)>1/2\). In particular \(u\ge1\) and \(d=[\mathbb Q(\beta):\mathbb Q]\le u\), since overlap of the two translates produces a signed return of degree \(u\). Take integers \(k\) in
\[
                    \frac m{u+1}<k\le\frac m u .
\]
There is a fixed finite set of primes \(S\), including 2, such that \(\gcd(k,\prod_{q\in S}q)=1\) makes \(T^k-\beta\) irreducible over \(\mathbb Q(\beta)\). Indeed the class of \(\beta\) in the free abelian group of units modulo torsion is nonzero and is divisible by only finitely many primes. Apply the binomial irreducibility criterion with odd \(k\). For \(\gamma^k=\beta\), the classes \(1,\gamma,\ldots,\gamma^{k-1}\) are then linearly independent over \(\mathbb Q(\beta)\). Binary collisions split into independent collisions on the \(k\) residue classes of the exponent modulo \(k\). Writing \(m=ku+s\), \(0\le s<k\), gives
\[
        c_m(\gamma)=c_{u+1}(\beta)^s c_u(\beta)^{k-s},
        \qquad c_{m+1}(\gamma)/c_m(\gamma)=r .
\]
This includes \(s=k-1\). Each field root \(y\) of \(y^k=z\), for a reduction \(z\) of \(\beta\), is a reduction of this irreducible radical polynomial. The nonzero norms of signed differences at \(\gamma\) through \(m\) are at most \((m+1)^{kd}e^{mH}<p\) for sufficiently large \(p\), since \(kd\le m\), \(H\) is fixed, and \(\ln M(\gamma)=H\). Thus every such \(y\) has exactly \(r(p,y)=r\). [Binomial and composition criteria](https://arxiv.org/pdf/0904.3057#page=27)

Choose a fixed squarefree \(D\) supported on primes outside \(S\). Among the primes \(X<p\le2X\), with \(X=2^{n-1}\), a lower proportion \(1/L_D\), \(L_D=dD\varphi(D)\), admits a reduction \(z\) of \(\beta\) whose index in \(\mathbb F_p^\times\) is divisible by \(D\). This follows from degree-one prime ideals splitting in \(\mathbb Q(\beta,\zeta_D,\beta^{1/D})/\mathbb Q(\beta)\). We may also require \(\operatorname{ord}_p z>\sqrt p\) at a cost of \(o(1)\) in the prime proportion. The fixed-unit order estimate uses a norm count below \(\sqrt X/\ln X\) and Ford's bound on primes whose \(p-1\) has a divisor between there and \(\sqrt{2X}\). [Splitting proportion](how-one-low-rank-source-forces-arbitrarily-large-logarithmic-packets.md#supplying-the-required-primes-and-the-binary-bound) · [Order estimate and divisor theorem](which-primes-can-detect-powers-and-radicals-of-one-small-unit.md#orders-at-all-residue-degrees)

For every \(e\mid D\), take \(k=ev\) in the displayed interval with \(\gcd(v,p-1)=1\) and \(v\) avoiding \(S\). Then \(\gcd(k,p-1)=e\), so \(y^k=z\) has exactly \(e\) solutions. The same \(k\) cannot be counted at two divisors \(e\). Roots belonging to different \(k\)'s are disjoint, since the order of each \(y\) is at least \(\operatorname{ord}_p z>m\).

Here are the density details for the short interval of \(v\)'s. Take \(V=C_{\beta,u}(2L_D)^3\) above the primes of \(S\) and \(a_V=\prod_{q\le V}(1-1/q)\gg1/\ln(2V)\), over primes. The interval \((m/(e(u+1)),m/(eu)]\) has length \(M=m/(e u(u+1))\). By periodicity \(a_V M+O_V(1)\) integers there avoid all primes through \(V\). For primes \(q\mid p-1\) with \(V<q\le m\), the number of multiples of \(q\) in the interval is at most \(m/(euq)=(u+1)M/q\). Brun–Titchmarsh bounds the dyadic mean over \(p\) of the sum of \(1/q\) for these divisors by \(O(1/V)\), uniformly since \(m=O(\ln X)\). After increasing \(C_{\beta,u}\), Markov's inequality shows that at a cost of less than \(1/(3L_D)\) in prime proportion these losses are at most \(a_VM/2\) for every \(e\mid D\) at once. On a lower proportion at least \(1/(2L_D)\), all the splitting, order and sieve conditions therefore hold. Each \(e\) supplies at least \(e\,a_V M/3\) distinct roots for large \(m\). The total is
\[
           \gg_{\beta,u} \frac{m\,\tau(D)}{\ln(2D)} .
\]
Taking \(D\) to be the product of the first \(j\) primes outside \(S\) makes \(\tau(D)/\ln(2D)\) arbitrarily large. For any fixed \(K\), a positive fraction of the primes in **every** sufficiently large dyadic shell thus have more than \(Km\) distinct eligible multipliers with exactly the prescribed native ratio \(r\). The fraction may depend on \(\beta,u,K\). Intersecting with any density-one set preserves its positivity. Native ratios above \(1/2\) exist, for example at the first overlap for the golden ratio. Taking their supremum gives the lower half of the first line of (2).

There is an unconditional upper count \((m+1)3^{m+1}\) for eligible \(y\) having \(r(p,y)>1/2\), since overlap forces a nonzero signed polynomial of degree \(m\) vanishing at \(y\). Also Dobrowolski gives \(1-r(p,y)\gg(\ln\ln m/\ln m)^3\) for large \(m\). A bound of \(O(m)\) on the number with \(r(p,y)>1-\eta\), for even one absolute \(\eta>0\) on density-one primes, remains open. [Dobrowolski's theorem](https://doi.org/10.4064/aa-34-4-391-401)

## A two-word estimate moves the test to half the binary width

Write \(X=2^{n-1}\) and now use any prescribed \(1\le j=O(n)\) throughout the dyad \(X<p<2X\). Let \(r_j(y)=c_{j+1}(y)/c_j(y)\) and keep the order screen \(>\sqrt p\). For every fixed \(\eta>0\),
\[
  \sum_{X<p<2X}\ \sum_{\substack{y\ {\rm eligible}\\r_j(y)>R_*+\eta}}
                        c_j(y)^2 \ \ll_\eta\ \frac{j\ln(2j)}{\ln X}.
                                                                         \tag{3}
\]
The sum is unnormalized. Choose \(W\) by subtracting two independent fair \((j+1)\)-bit words. At a fixed mark the probability that \(W(y)=0\) with nonzero coefficient at degree \(j\) is \(c_{j+1}(y)-c_j(y)/2=(r_j(y)-1/2)c_j(y)\). On this event select any marked irreducible factor \(P\) of the word after removing its initial monomial. The order condition excludes cyclotomic factors. The native collision probability \(c_j(P)\) is at most the modular one. For a mark in (3),
\[
             c_{j+1}(y)-c_{j+1}(P)\ge\eta c_j(y).
\]
This difference is exactly the probability that a second independent difference word \(V\) vanishes at \(y\) and is nonzero at a root of \(P\).

Freeze the two words. For each distinct factor \(P\) of \(W\) with \(P\nmid V\), the product of \(p\) over the **pairs** \((p,y)\) hit by this event divides the nonzero norm of \(V\bmod P\). Indeed the distinct evaluation ideals at those pairs are pairwise comaximal in \(\mathbb Z[T]/P\), and multiplication by \(V\) has cokernel of cardinality the absolute norm. Summing the log bounds over these factors gives at most \(j\ln(j+1)+j\ln\sqrt{j+1}\) since their degrees sum to at most \(j\) and their log Mahler measures sum to at most \(\ln\sqrt{j+1}\). Each hit contributes at least \(\ln X\). When the leading difference coefficient is zero take no hits. Averaging over the words and using \(r_j(y)-1/2\ge\eta\) on (3) proves the estimate.

In particular **both lines of (2) still hold** if the prescribed width there is
\[
                   m=\left\lfloor\frac{n-2\log_2 n}{2}\right\rfloor
\]
and the left hand side of its first line is read as the **essential** upper limit over primes, namely the infimum of the limsups over density-one prime sets. Indeed \(c_m\ge2^{-m}\). For each \(\eta>0\), (3) excludes at most \(O_\eta(X\ln n/n^2)\) primes with even one ratio above \(R_*+\eta\). This is a vanishing fraction of each dyad; a diagonal choice gives one density-one set with limsup at most \(R_*\). For the lower bound and arbitrary \(Km\) deletions use the same fixed \(\beta,u,D\) and the same interval of \(k\)'s as before. Sum over at most \(m\) radical polynomials and \(3^{m+1}\) signed words to exclude primes dividing a nonzero norm through this width. Their number is at most \(3^{m+1} n^{O_{\beta,u}(1)}=o(X/\ln X)\), since \(\ln 3/(2\ln 2)<1\). Thus exact replication at more than \(Km\) eligible marks still holds on a fixed positive fraction of every large dyad. In particular the lower bound by \(R_*\) holds along every density-one set. The upper bound at this longer width allows the indicated exceptional primes.

## A test at the original binary width

At \(j=n\), call a multiplier eligible for the following count when \(\operatorname{ord}_p(y)>\sqrt p\) and \(c_n(y)\ge p^{-1/3}\). Then Lehmer is equivalent to the existence of constants \(\eta>0\) and \(K<\infty\) such that on a density-one set of primes
\[
                \#\{y\ {\rm eligible}:r_n(y)>1-\eta\}\le Kn .          \tag{4}
\]
If \(H_*>0\), choose \(1-\eta>R_*\); (3) leaves no counted marks outside \(O_\eta(X^{2/3}\ln n)\) primes in the dyad. The choice of \(1/3\) can be replaced by any fixed exponent strictly between zero and one half.

Conversely suppose \(H_*=0\) and fix the proposed \(\eta,K\), taking \(0<\eta<1\). Choose a nontorsion unit \(\beta\) with \(H<(\ln 2)/6\) and \(e^{-2H}>1-\eta\). For all sufficiently large \(u\) both native probabilities \(c_i(\beta)\), \(i=u,u+1\), exceed \(2^{-i/4}\), by the embedding box estimate. At arbitrarily large such \(u\), \(r_u(\beta)\ge e^{-2H}\), by telescoping. Choose one such \(u\) with \(r_u>1/2\). Then at every full radical used in the preceding construction, \(c_n(\gamma)\ge2^{-n/4}\) and \(r_n(\gamma)=r_u(\beta)>1-\eta\). The modular collision probability can only increase at a reduction.

To control the ratio from below we only need the excess at width \(n\). For each of the \(O(n)\) polynomials \(P_\beta(T^k)\) used here, average the norm count for one fair difference word. Summed over all prime and marked-root pairs in the dyad, the excess \(c_n(y)-c_n(\gamma)\) is \(O_{\beta,u}(\ln n)\) per polynomial, since \(kd\le n\), \(\ln M(\gamma)=H\), and the count divides the log norm by \(\ln X\). Outside \(O_{\beta,u}(n\ln n\,2^{n/3})\) primes this excess is at most \(2^{-n/3}\) at every one of these roots. It is then \(o(c_n(\gamma))\), while \(c_{n+1}(y)\ge c_{n+1}(\gamma)\). Hence all the constructed marks have \(r_n(y)>1-\eta\) and \(c_n(y)\ge p^{-1/3}\) eventually. The splitting and sieve argument above supplies more than \(Kn\) such marks on a fixed positive fraction of every large dyad. This contradicts (4) on any density-one set.

At every prime the elementary mean \(\sum_{y\ne0}c_n(y)\le n\) gives at most \(np^{1/3}\) multipliers passing the prefix cutoff, before testing the last increment. The required bound is \(O(n)\) after the increment test. [Prime-by-prime collision mean](from-one-fair-collision-bound-to-logarithmic-pointwise-mixing.md#most-multipliers-at-each-individual-prime)

The prefix collision condition in (4) matters. For \(y=2\) the binary sums before reduction are consecutive integers. If \(2^n=p+a\) with \(0<a<p/2\), direct counting gives \(r_n(2)=(4p+10a)/(4p+12a)\), arbitrarily close to one when \(a/p\) is small, while \(c_n(2)=(p+3a)/(p+a)^2=O(1/p)\). Uniform endpoint probabilities can themselves change very little when one more bit is added. The fixed positive displacement needed for (4), or the corresponding upper count, is still unproved.

For the count in (4) one can lower the prefix cutoff almost to \(p^{-1/2}\). Fix any \(\omega(n)\to\infty\) with \(\ln\omega(n)=o(n)\), for instance \(\ln\ln(n+3)\). Use
\[
                c_n(y)\ \ge\ \sqrt{\omega(n)\ln(2n)/p}.
\]
Under a gap, any prime with more than \(n\) counted marks contributes at least \(n\omega(n)\ln(2n)/(2X)\) to (3), so their relative dyadic prime frequency is \(O(1/\omega(n))\). Under failure of the gap the same replicated examples have \(c_n\ge2^{-n/4}\) and pass this cutoff. Hence the simple budget of \(n\) exceptional multipliers per field, with this weaker prefix requirement, also gives an equivalence.

There is a spectral version with no prefix requirement. Use \(m=\lfloor n^{1/3}\rfloor\) in (1) and (2). The lifting and replication proofs apply at this shorter width unchanged. At a density-one set of primes there is a prime stride \(\ell\) coprime to \(p-1\) such that two Perron eigenvalue readings recover \(c_m(y)\) and \(c_{m+1}(y)\) exactly for every \(y\). They come from the fair difference walk \(v\mapsto yv+B-B'\) with state zero deleted, first at \(y\) and, when required, at the unique \(\ell\)-th root of \(y\) in the field. The width \(m+1\) lies inside the deterministic decoding range (10) for large \(p\). Thus one may count the measured ratios exceeding \(1-\eta\) from these two readings alone, allowing the same \(Km\) deletions in each field. The spectral reconstruction gives the ratio; the uniform upper bound on the number near one remains the conjectural step. [Precision and the simultaneous decoder](reading-all-short-fair-collision-profiles-from-two-punctured-eigenvalues.md#a-one-step-estimate-from-all-expanding-conjugates)

## Identifying the algebraic factor from one observed collision

Fix \(\kappa>0\), \(0<\delta<1/2\) and \(0<b<1-2\delta\). Outside \(O_\kappa(X^{2\delta+b}\ln n)\) primes in \(X<p<2X\), the following holds **simultaneously** at every \(y\) of order \(>\sqrt p\) with \(c_n(y)\ge p^{-\delta}\) and \(r_n(y)\ge1/2+\kappa\). There is a nontorsion monic irreducible unit polynomial \(P_y\) of degree at most \(n\), vanishing at \(y\) modulo \(p\), such that:

- Sample a pair of fair \((n+1)\)-bit words, conditioned on equal field endpoints and different terminal bits. With conditional probability \(1-O_\kappa(p^{-b})\), \(P_y\) is the unique distinct irreducible factor of their trimmed signed difference vanishing at \(y\) modulo \(p\).
- At any root of \(P_y\), the two native collision probabilities at widths \(n,n+1\) agree with the measured ones up to relative error \(O(p^{-b})\). In particular
\[
              \ln M(P_y)\le-\ln\!\big(2r_n(y)-1-O(p^{-b})\big).
\]

To see this, put \(q_y=(r_n(y)-1/2)c_n(y)\), the probability of the sampling event before conditioning. For a possible marked factor \(P\), write \(E_i(P)=c_i(y)-c_i(P)\ge0\). The norm count in (3), before thresholding, gives
\[
   \sum_{p,y}\mathbb E_W\!\left[
    {\bf1}_{W\ {\rm hits}\ y}\,
    \max_{\substack{P\mid W\\P(y)=0\bmod p}}E_{n+1}(P)\right]\ll\ln n .
\]
Here hitting includes the terminal disagreement. Indeed each term is at most the sum over the factors in the same two-word norm calculation. If every possible marked factor at a given \(y\) had \(E_{n+1}(P)>p^{-b}c_n(y)\), that mark would contribute at least \(\kappa p^{-b-2\delta}\). Remove the stated number of primes to rule this out. Choose one remaining factor with \(E_{n+1}(P)\le p^{-b}c_n(y)\).

The native terminal-hit event for this \(P\) is contained in the field event. Their probability difference is \(E_{n+1}(P)-E_n(P)/2\), a nonnegative quantity bounded by \(E_{n+1}(P)\). Hence the chosen \(P\) divides a fraction \(1-O_\kappa(p^{-b})\) of all observed terminal collisions. Also \(0\le E_n(P)\le2E_{n+1}(P)\), proving the relative errors and the log Mahler bound by the native one-step inequality.

For uniqueness, freeze a nonzero sampled difference \(W\). Let \(G\) be the squarefree part after trimming initial powers of \(T\) and normalizing the leading sign. For distinct irreducible factors \(P,Q\) of \(G\), every common field root gives a factor \(p\) in their nonzero resultant, counting roots separately by the evaluation-ideal argument. The sum of the log absolute resultants over factor pairs is at most \(\frac12\ln|\operatorname{disc}G|\) by the discriminant product formula. Hadamard applied to the rows of the Vandermonde matrix gives \(|\operatorname{disc}G|\le d^d M(G)^{2d-2}\) for \(d=\deg G\ge1\), and \(M(G)\le\sqrt{n+1}\). Degrees zero and one contribute no pairs. Thus over the dyad the total number of ambiguous marks for this \(W\) is \(O(\ln n)\). Average over \(W\). Removing \(O_\kappa(X^{\delta+b}\ln n)\) primes ensures that at every selected mark the conditional ambiguity probability is at most \(p^{-b}\), since \(q_y\ge\kappa p^{-\delta}\). This proves the recovery claim. It applies, for example, with the full-width cutoff \(p^{-1/3}\), relative error \(O(p^{-1/6})\), and at most \(O_\kappa(X^{5/6}\ln n)\) exceptional primes.

There is a second constraint on the recovered factor. At any nontorsion native unit of degree \(d\) and any \(j\ge d\),
\[
             d\le 8j\,r_j(\beta)(1-r_j(\beta)).                         \tag{5}
\]
In all realified conjugate coordinates write \(a_i\) for the column of \(\beta^i\) and \(G=\sum_{i<2j}a_i a_i^{\mathsf T}\). The sum of \(a_i^{\mathsf T}G^{-1}a_i\) over these positions is \(d\), by the trace identity and Vandermonde independence. Let \(\lambda_+\) be the end leverage of \(a_j\) against the preceding \(j\) columns, namely its quadratic form for their inverse Gram matrix. Define \(\lambda_-\) for \(a_0\) against the next \(j\) columns. The native common-endpoint variance argument giving the one-step bound applies to these full real coordinates as well. For each of the two directions it gives \(2r_j-1\le(1+\lambda_\pm)^{-1/2}\), since reversing the tape and dilating preserves its collision probability. For \(i\ge j\), use the \(j\) preceding sites and \(i\) itself as a subwindow of \(G\). Congruence under multiplication by powers of \(\beta\) and the rank-one inverse formula bound \(a_i^{\mathsf T}G^{-1}a_i\le\lambda_+/(1+\lambda_+)\). For \(i<j\) use the next \(j\) sites and the analogous bound with \(\lambda_-\). Each of the \(2j\) terms is thus at most \(1-(2r_j-1)^2\), which proves (5). At the recovered factor this gives \(\deg P_y\le 8n[r_n(y)(1-r_n(y))+O(p^{-b})]\). A ratio approaching one forces both its native log Mahler measure and its degree divided by the observed length to approach zero.

The identification extends to other observations on the same bits. For a deterministic set of sites \(J\subseteq\{0,\ldots,n\}\), let \(c_J\) be the fair collision probability on that set. A fresh independent difference word supported on \(J\) in the two-word norm count gives the same total \(O(\ln n)\) for the expected excess \(c_J(y)-c_J(P(W))\) over terminal hits \(W\). The chosen \(P_y\) accounts for at least half the hitting tapes with a unique factor for large \(p\). Moreover \(c_J(y)\ge c_{n+1}(y)\ge c_n(y)/2\), by contraction of the squared norm under convolution. Removing \(O_\kappa(X^{2\delta+b}\ln n)\) further primes per prescribed mask therefore makes this excess at most \(p^{-b}c_J(y)\) at all eligible \(y\). In particular one recovered factor works simultaneously at all earlier widths at a cost of \(O_\kappa(nX^{2\delta+b}\ln n)\) primes. The conditional distributions of the entire pair of words given a collision converge in total variation with the same error, since the native event is contained in the modular one and their probability difference is precisely the excess.

The rank argument has an unconditional version in the finite cyclic group itself. On \(2j\) sites form the abelian group \(\Gamma=\mathbb Z^{2j}/L\), where \(L\) is generated by all actual signed relations \(\sum w_i y^i=0\bmod p\), \(w_i\in\{-1,0,1\}\). Binary equality in \(\Gamma\) agrees exactly with equality at the prime, since every binary difference is signed and the field evaluation factors through \(\Gamma\). Put \(D=\dim(\Gamma\otimes\mathbb R)\). At **every** prime and nonzero multiplier,
\[
                      D\le8j\,r_j(y)(1-r_j(y)).                         \tag{6}
\]
Indeed choose Euclidean coordinates on this real space, take \(a_i\) to be the projected sites and \(G=\sum a_i a_i^{\mathsf T}\). The case \(D=0\) is immediate. Otherwise the sites span, so \(G\) is invertible. For \(a_i\ne0\) put \(\lambda_i=a_i^{\mathsf T}G^{-1}a_i>0\) and normalize \(X(v)=a_i^{\mathsf T}G^{-1}v/\lambda_i\). Then \(X(a_i)=1\) and \(\sum_{k\ne i}X(a_k)^2=1/\lambda_i-1\). Use the \(j\) preceding sites when \(i\ge j\) and the \(j\) succeeding sites otherwise. Their common-endpoint law is taken in \(\Gamma\), where the field partition is exact, and the real functional factors through \(\Gamma\). Its variance is at most \((1/\lambda_i-1)/4\). Adding site \(i\) to its neighbors has ratio exactly \(r_j(y)\), by dilation of each of the two full consecutive intervals. The commutator estimate gives \((2r_j(y)-1)^2\le1-\lambda_i\). This also holds for zero projected columns, whose leverage is zero. Summing and using \(\sum_i\lambda_i=D\) gives (6). Thus the rank restriction can be checked directly on the measured word relations even at exceptional primes.

The sampling step can be carried out exactly without waiting for a random pair to collide. Store the integer counts \(A_i(v)\) of \(i\)-bit pairs with difference \(v\in\mathbb F_p\), starting with \(A_0(0)=1\) and zero elsewhere. The recurrence is
\[
         A_{i+1}(v)=2A_i(v)+A_i(v-y^i)+A_i(v+y^i).
\]
Choose the terminal sign \(s=\pm1\) fairly and start the backward sampling at \(v=-s y^n\) in row \(n\); the two signs have the same count by symmetry. In row \(i+1\) choose the preceding difference and ordered bit pair with weights \(A_i(v)\) for each of the two equal-bit possibilities, \(A_i(v-y^i)\) for difference \(+1\), and \(A_i(v+y^i)\) for difference \(-1\). The probabilities telescope to the uniform law on the conditioned ordered pairs. This uses \(O(np)\) integer operations to fill the table, followed by \(n\) sampling steps and the factorization of one signed integral polynomial. It finds the factor at the supplied multiplier. The number of multipliers that yield a near-invariant vector is the separate quantity in (4).

There is a numerical restriction on the possible gap in (4). Take Lehmer's degree-ten unit \(\tau=1.176280818\ldots\), of Mahler measure \(\tau\). Here \(\ln\tau<(\ln2)/4\). At arbitrarily large native widths \(u\), the ratio exceeds any fixed number below \(1/\tau=0.8501371309\ldots\), by telescoping and the embedding box. Both adjacent native collision probabilities exceed \(2^{-i/4}\) at these widths for large \(u\). The full-width replication proof therefore applies with this single explicit unit. In particular for every fixed \(K\), a positive proportion in every sufficiently large dyadic shell have more than \(Kn\) high-order multipliers satisfying \(c_n\ge p^{-1/3}\) and \(r_n>0.85\). Any \(\eta>1-1/\tau=0.1498628690\ldots\) is ruled out in (4). [Lehmer's polynomial and its measure](https://www.math.fsu.edu/~hironaka/papers/salem.pdf#page=3)
