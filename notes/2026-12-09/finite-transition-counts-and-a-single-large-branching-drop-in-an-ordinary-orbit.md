# Consecutive transition counts and a large drop in branching on an ordinary orbit

Fix \(n=\lfloor\log_2p\rfloor\), \(y\in\mathbb F_p^\times\) of order \(q>p^{1/3}\), and partition the circle into \(L\ge3\) equal half-open arcs, with the same partition at every time. At frequency \(u\) let \(Z_i\) be the symbol of \(uy^i/p\bmod1\). Give \(u\) the uniform law on a single coset of \(\langle y\rangle\), or on the whole field. Both are stationary for the time shift. All counts below are then finite counts of consecutive words in the actual orbit or field; no independence between observations is assumed.

## How much dependence first appears at each lag?

For a word \(w\), let \(N(w)\) count its starting frequencies and normalize by the total number \(T\) of starting frequencies, counting cyclically. Write \(H_j=H(Z_0,\ldots,Z_{j-1})\), \(H_0=0\), and \(h_j=H_{j+1}-H_j\). For \(\ell\ge1\) form the nonnegative quantity
\[
 B_\ell=\frac1T\sum_{\substack{|w|=\ell-1\\a,b}}
          N(awb)\ln\frac{N(awb)N(w)}{N(aw)N(wb)}
        =I(Z_0;Z_\ell\mid Z_1,\ldots,Z_{\ell-1}).                     \tag{1}
\]
Terms with \(N(awb)=0\) are zero, and the empty word has count \(T\). This compares the two extensions of each individual intervening word to their own conditional marginals. Stationarity and the chain rule give
\[
 B_\ell=h_{\ell-1}-h_\ell,\qquad
 \sum_{\ell=1}^q B_\ell=H_1,\qquad
 H_n=\sum_{\ell=1}^q \min(\ell,n) B_\ell.                              \tag{2}
\]
In particular \(h_q=0\) because the next symbol repeats the first one after a full period; this includes the constant zero orbit in the full-field law. The finite weights \(B_\ell/H_1\) are a probability distribution for large \(p\), since each bin has mass \(1/L+o(1)\). The latter holds on the specified high-order cosets by their additive Fourier bias.

Let \(E=-\ln c_n(y)\) be the ordinary binary collision entropy. By the binned entropy bound, subexponential ordinary support is equivalent to \(H_n=o(n)\). By (2) it is equivalent also to
\[
             \sum_{\ell\ge\eta n}B_\ell\longrightarrow0
                      \quad\text{for each fixed }\eta>0.              \tag{3}
\]
For the forward implication use \(\min(\ell,n)\ge\min(\eta,1)n\) in the indicated sum. In the converse direction the shorter lags contribute at most \(\eta n H_1\) and we may send \(\eta\) to zero. At the same slow marks all fixed-width symbol blocks converge to independent uniform bins, so the mass below each fixed lag tends to zero too. The phase bins in (1) remove the need to identify an algebraic source in the test. [Binned entropy, (6)](occupation-of-an-additive-arc-on-one-stride-inside-the-original-powers.md#information-shared-by-the-classes-at-typical-frequencies) · [Fixed consecutive windows at slow marks](../../solved-conjectures/research/lehmer-mahler-measure/how-much-history-a-predictor-of-prime-cycle-signs-needs.md#a-short-block-has-no-bounded-fourier-relation)

There is a second test involving only extensions of a common context. Let \(m=\lceil\sqrt{nE}\rceil<n\), \(t=n/E\to\infty\), and choose \(j=\lfloor t^{1/4}\rfloor\). Draw a context word \(w\) of length \(m\) according to its actual frequency and two independent starts conditionally uniform among its occurrences. The probability that their next \(j\)-symbol words agree equals
\[
       A_{m,j}=\frac1T\sum_{\substack{|w|=m\\N(w)>0}}
                        \frac{\sum_{|v|=j}N(wv)^2}{N(w)}=1-o(1).       \tag{4}
\]
Indeed the maximum next-symbol predictor from \(m\) true past symbols has error \(e_m\ll_L (\ln(2t))/\sqrt t+o(n^{-1})\). Starting from \(w\), iterate that same predictor \(j\) steps. With unconditioned probability at least \(1-j e_m\) its entire proposed word is correct, by a union bound up to the first incorrect step and stationarity. Both starts have this same unconditional guarantee and the proposal is identical, proving (4). Equivalently, contexts accounting for \(1-o(1)\) of the starting positions each have one \(j\)-symbol future with conditional probability \(1-o(1)\), allowing the tolerances to tend to zero sufficiently slowly. They can simultaneously be required to have \(T^{1-o(1)}\) starting positions: \(H_m\le H_n=o(\ln T)\) bounds the probability of surprisal beyond \(o(\ln T)\) by Markov with a slowly vanishing threshold. Thus the agreements occur among many distinct starts. [Recent suffix estimate (1a)](distant-past-symbols-and-the-first-repeated-word-on-one-ordinary-orbit.md#how-much-distant-history-remains-useless)

Conversely at any admissible sequence, if \(m=o(n)\) and \(A_{m,j}\to1\) for some \(j\ge1\), then the maximal one-symbol extension probability averaged over contexts tends to one. Fano's elementary bound \(h_m\le h_2(e_m)+e_m\ln(L-1)\) implies \(H_n\le m\ln L+n h_m=o(n)\). This proves the converse without a threshold on the growth of \(j\).

## An ordinary mark with a sharp drop and almost maximal binary growth

Here is an explicit obstruction to inferring slow growth from a single large \(B_\ell\). Fix \(a\ge2\) and use \(L=2^a\) equal bins starting at zero. At each width \(n\) choose a prime \(D\sim n/\ln^2(2n)\), possible by the prime number theorem. On a density-one set of primes \(p\), one has \(D\nmid p-1\), and there is a unique root \(y^D=2\bmod p\). Its order equals that of 2 and exceeds \(p^\kappa\) for every fixed \(\kappa<1/2\), outside a further density-zero prime set for the chosen \(\kappa\). For the first exclusion Brun–Titchmarsh with the at most two values of \(n\) per dyad costs \(O(X/(D\ln X))\) primes there. For the second, primes in \([X,2X]\) with \(\operatorname{ord}_p(2)\le(2X)^\kappa\) divide \(\prod_{r\le(2X)^\kappa}(2^r-1)\), whose log size is \(O(X^{2\kappa})\). In particular these marks meet the ordinary order \(>p^{1/3}\) cutoff. [Brun–Titchmarsh, Theorem 3.9](https://personal.science.psu.edu/rcv4/personal/Publications/MNTI/07.0_pp_76_107_Principles_and_first_examples_of_sieve_methods.pdf#page=15)

Let \(S_i\) be the semicircle bit \(\lfloor2\{uy^i/p\}\rfloor\). Each whole \(a\)-bit symbol satisfies the exact identity
\[
                          Z_i=(S_i,S_{i+D},\ldots,S_{i+(a-1)D}).       \tag{5}
\]
It just reads the binary digits of one phase, since multiplication by \(y^D\) doubles it on the circle. Thus for every context of length at least \(D\), the next \(a\)-bit symbol has at most **two** possible continuations. All its bits except the last already occur in the symbol \(D\) steps earlier.

For uniform starts on the field the one-step conditional entropies in nats satisfy
\[
 h_{D-1}=a\ln2+o(1),\qquad h_D=\ln2+o(1),\qquad
 h_j=\ln2+o_\eta(1)\quad(D\le j\le (1-\eta)n)                        \tag{6}
\]
for every fixed \(\eta>0\). The first two statements also hold on each multiplicative sampling window of length \(>p^\kappa\), with \(h_j\) there interpreted as entropy of the next symbol given its \(j\) predecessors. Hence \(B_D=(a-1)\ln2+o(1)\) for stationary starts. This drop can account for a fraction \(1-1/a\) of the total mass of (1).

To verify the small-block assertion, any nonzero \(G\) of degree below \(D\) and integer coefficient magnitudes at most \(K\) satisfies
\[
       0<|\operatorname{Res}(T^D-2,G)|\le(2D K)^D .
\]
Indeed \(T^D-2\) is Eisenstein at 2 and every conjugate of its root has modulus \(2^{1/D}\). This excludes all modular zero harmonics of this type when \((2DK)^D<p\), including \(K=n^6\). For the \(D\) coordinates \(uy^i/p\), \(0\le i<D\), every box with prescribed arcs of lengths at least \(2^{-a-1}\) has probability \((1+O_a(D/n^2)+O_\kappa(p^{-c_\kappa}))\) times its circle volume. Use degree-\(K\) Fejér majorants/minorants as in the rectangle proof, and orbit bias \(p^{-\gamma}\) against coefficient one-norm \((C K)^D=p^{o(1)}\). For uniform field starts the orbit error is zero. Thus each of the \(a\)-bit bins contributes independent uniform digits through the first \(D\) coordinates in relative error. The extra symbol at time \(D\) refines the first coordinate by precisely one more binary digit, so its two compatible extensions each have one-half the context's probability up to relative \(1+o(1)\). These statements give the first two claims of (6), including with the indicators on individual contexts. [Rectangle majorants and multiplicative sampling](occupation-of-an-additive-arc-on-one-stride-inside-the-original-powers.md#testing-every-position-in-a-class)

For the entire original word, (5) shows that for \(n\ge D\) the realized symbols prescribe the first \(m_i\) binary digits in coordinate \(0\le i<D\), where \(m_i=\#\{j<n:j\equiv i\bmod D\}+a-1\). This specifies one dyadic arc in each coordinate, of length at most \(2^{-\lfloor n/D\rfloor}\). Set \(K'=\lfloor p^{1/D}/(5D)\rfloor\); it tends to infinity and \((2D K')^D<p\). The arcs have lengths at most \(1/K'\). The translate to their midpoint of \(\pi^2H_{K'}/(4K')\) majorizes the indicator of any such arc, where \(H_K=(\sin(\pi K x)/\sin(\pi x))^2/K\) is the integral-one Fejér kernel. On \(|x|\le1/(2K)\) this follows from \(|\sin(\pi K x)|\ge2K|x|\). The majorant's integral is \(\pi^2/(4K')\). Multiply the \(D\) majorants. The preceding resultant bound leaves only their constant Fourier tuple in the uniform-field mean. Hence each entire observed word has at most
\[
                      p\bigl(\pi^2/(4K')\bigr)^D=\exp(O(D\ln(2D)))
\]
starting frequencies. In particular its full-word entropy on any uniform set of \(T\) distinct starts lies between \(\ln T-O(D\ln(2D))\) and \(\ln T\); this includes every long multiplicative orbit window. For uniform field starts \(H_n\ge n\ln2-o(n)\). Since \(h_j\le\ln2\) for \(j\ge D\) by (5), \(H_D\le aD\ln2=o(n)\), and \(h_j\) decreases under stationarity, a deficit bounded below at any \(j\le(1-\eta)n\) would contradict this lower bound. This proves the full plateau in (6).

In fact **every** compatible extension has its expected relative frequency on the field through \((1-\eta)n\) sites. If \(D\le m\), \(m+j\le(1-\eta)n\), then each of the \(2^j\) formally compatible futures of any length-\(m\) context has conditional probability \((1+o_\eta(1))2^{-j}\), uniformly. The exact overlap rule (5) specifies one new binary digit at each step. The relevant \(D\)-boxes at widths \(m\) and \(m+j\) have side lengths \(\ell_i\ge c_a2^{-(1-\eta)n/D}\) and volume \(2^{-m-(a-1)D}\) or \(2^{-m-j-(a-1)D}\) respectively.

Here is an elementary relative-volume estimate at those scales. Use Fourier degree \(K'\) as above. For a fixed integer \(r\ge2\), normalize \(H_{\lfloor K'/r\rfloor}^r\) to integral one. Its degree is at most \(K'\); its mass outside centered radius \(\tau\) is \(O_r((K'\tau)^{-(2r-1)})\) when \(K'\tau\ge1\). Indeed the normalization integral is bounded below by a constant times \((K')^{r-1}\) on the central interval of length \(\asymp1/K'\), and \(H_{\lfloor K'/r\rfloor}(x)\ll_r 1/(K'\|x\|^2)\) elsewhere. Use \(\tau_i=\ell_i/n^2\) at each coordinate. Since \(n/D\asymp\ln^2 n\),
\[
 K'\tau_i\ \ge\ \exp\big((\eta\ln 2-o(1))n/D\big).
\]
Taking \((2r-1)\eta>1-\eta\) makes the tail \(O(\ell_i/n^2)\). The enlarged-arc and contracted-arc convolutions with a tail correction thus give polynomial majorants and minorants with integral \(\ell_i(1+O_a(n^{-2}))\). The product telescope in the rectangle proof gives uniform relative error \(O_a(D/n^2)\), since every nonconstant harmonic tuple is excluded by the resultant. Dividing the two box probabilities proves the claim. In particular \(A_{m,j}=(1+o_\eta(1))2^{-j}\) throughout this range. On an orbit window each arc convolution has coefficient one-norm \(O(\ln(2K'))\) from the Fourier coefficients of a circle interval, and each tail correction is constant. Thus the telescoping law there incurs an additional absolute \(O_\kappa(Dp^{-\gamma}(C\ln(2K'))^D)=p^{-\gamma+o(1)}\). The same relative conditional statement holds through \(c_\kappa n\) sites on these windows, with fixed \(0<c_\kappa<\min(1,\gamma)\).

The ordinary binary sums themselves meet \(|S_n(y)|\ge p^{1-o(1)}\). For a prefix of length \(m\), group a nonzero signed return polynomial into classes modulo \(D\) and replace \(T^D\) by 2. The resulting polynomial of degree below \(D\) is nonzero by leading-term dominance for a signed binary word at 2 in any active class. Its coefficients have magnitude below \(2^{\lceil m/D\rceil}\). The resultant is therefore at most \((4D)^D2^m\), so it cannot vanish modulo \(p\) at \(m=\lfloor n-D\log_2(4D)-1\rfloor\). Every binary word in this prefix has a different endpoint. A steep loss of branching at a diverging lag, even followed by two allowed symbols at every subsequent position, is consequently compatible with almost maximal growth. The matched-context test (4) instead requires near-certainty for one continuation on a set of contexts carrying almost all of the mass.
