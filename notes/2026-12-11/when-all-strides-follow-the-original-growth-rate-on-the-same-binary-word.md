# The first fast stride when all shared power readings expand

Fix \(C\ge1\), let \(n=\lfloor\log_2p\rfloor\), and give all logarithms of counts in nats. For sites \(A\subset[0,n)\cap\mathbb Z\) and a nonempty set \(J\subset[1,n^C]\cap\mathbb Z\) of strides put
$$
 N(A,J;y)=\#\left\{\left(\sum_{i\in A}\epsilon_i y^{ij}\right)_{j\in J}:
                       \epsilon_i\in\{0,1\}\right\},\qquad
 T_J=\sum_{j\in J}j .
$$
The same bits occur in every coordinate. Write \(h=n^{-1}\ln N([0,n),\{1\};y)\) and \(h_-=\max(0,h-\omega(n)\ln(2n)/n)\), where \(\omega(n)\to\infty\) is prescribed with \(\omega(n)\ln(2n)=o(n)\). One may take \(\omega(n)=\ln\ln(n+3)\).

There is a nondecreasing absolute function \(R(s)\), for \(s\ge0\), satisfying
$$
\begin{split}
 R(s)&\le\min(s,\ln2),\\
 R(s)&\ge s-B_c e^{-c/s}\qquad(s\ \text{sufficiently small},\ 0\lt c\lt\pi/2),\\
 R(s)&\ge I(s)=\ln2-\mathcal H\big((1-\sqrt{1-e^{-2s}})/2\big).
\end{split}                                                        \tag{1}
$$
Here \(\mathcal H(u)=-u\ln u-(1-u)\ln(1-u)\) is binary entropy, with the usual endpoint limits. The proof gives an elementary formula for this function. In particular \(R(s)\to\ln2\) as \(s\to\infty\).

**Lehmer's conjecture is equivalent to its ordinary prime-field lower bound even after imposing all of the following restrictions.** Fix any \(\kappa<\ln2\) with \(\kappa>0\). For the tested marks require, simultaneously for every \(J\) and every \(A\), with \(s=h_-T_J\) and \(D_C\) an absolute constant depending only on \(C\),
$$
\begin{split}
 \ln N(A,J;y)
   &\ge |A|\ln2-n\big(\ln2-R(s)\big)-D_C\ln(2n),                 \tag{2}\\
 \ln N(A,J;y)
   &\ge |A|R(s)\qquad\text{if }h\max J\le\kappa.                \tag{3}
\end{split}
$$
The ordinary lower bound means that some \(a>0\) gives \(N([0,n),\{1\};y)\ge p^a\) at every such \(y\) of order greater than \(p^{1/3}\) on a density-one set of primes. The constants in the restrictions are fixed before \(a\) or the mark is chosen. For the converse, if Lehmer fails, every positive \(a\) admits a set of primes of positive lower relative density with a high-order \(y\) satisfying (2) and (3) but \(N([0,n),\{1\};y)<p^a\). In fact the same construction satisfies
$$
       \ln N([0,m),J;y)\ge m R(s)
             -\ln\big(1+n^{D_C}2^{m-n}\big),\qquad 1\le m\le n. \tag{4}
$$

For \(J=\{1,\ldots,t\}\), \(s=h_-t(t+1)/2\). At small total \(s\), (3) gives the triangular exponent to within \(B_c|A|e^{-c/s}\), on **every** common mask of sites including the full word. For any mark, the full-word count has the elementary upper bound
$$
       \ln N([0,n),J;y)\le n\min(\ln2,hT_J).                     \tag{5}
$$
Indeed the stride-\(j\) word fits among \(nj\) original sites, which split into \(j\) consecutive blocks of width \(n\). Multiply the individual support upper bounds. For instance, the estimate with all the first \(t\) strides permits a small value of \(h\) even when the individual rates add almost exactly for the same word. [Earlier triangular estimate for real radices](../2026-12-09/when-the-first-power-readings-attain-the-triangular-growth-rate.md)

## The native rate on an arbitrary set of sites

For a monic integral unit polynomial \(F\), write \(b(F)=\lim_{m\to\infty}m^{-1}\ln|S_m(F)|\), the binary support rate modulo \(F\). The limit exists by submultiplicativity. For absolute constants \(B>0\) sufficiently large and \(s_0>0\) sufficiently small one can use the elementary function
$$
 R(s)=\max\big\{I(s),u-Bu^{-1/2}e^{-\pi/(2u)}\big\},\qquad
                          u=\min(s,s_0),\quad R(0)=0.                 \tag{6a}
$$
In particular no arithmetic optimization enters the tests. If \(H=\ln M(F)\), the Gaussian bound gives \(b(F)\ge I(H)\). The stronger support bound at small \(H\) follows by retaining the prefactor in Gaussian routing. In that proof the mesh parameter is \(v=\sqrt{\pi H}\). The full-lattice error is at most \((2/v)\sum_{k\ge1}\exp[-(\pi e^{-2H}/(2H))k^2]\), and the two tail errors are \(O((1+1/v)\exp[-2\pi H/(e^{2H}-1)^2])\). The first exponential rate in \(k^2\) and the second tail exponent both equal \(\pi/(2H)+O(1)\). The remaining division is by a one-dimensional standard normal density at \(3v\), bounded below. Thus iteration gives \(b(F)\ge H-BH^{-1/2}e^{-\pi/(2H)}\), uniformly in the polynomial for sufficiently small \(H\). This expression increases near zero. Choose \(s_0\) so the estimate and monotonicity hold through \(2s_0\) and \(I(2s_0)>s_0\), using \(I(s)/s\to1\) at zero. It follows that \(b(F)\ge R(H)\) even for larger \(H\), and (1) follows from (6a). [Finite Gaussian estimate](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber) · [Gaussian routing, including both tail bounds](../../solved-conjectures/research/lehmer-mahler-measure/feedback-signs-and-exponential-recovery-of-prescribed-factors.md#routing-a-compressed-gaussian-into-two-translates)

For a nonempty finite mask \(A\) anywhere in the nonnegative integers,
$$
                        |S_A(F)|\ge e^{|A|b(F)}.                  \tag{6}
$$
At width \(B\) keep one word per distinct residue, the lexicographically least one in site order, and take the uniform distribution on these representatives. On any subset of positions, the restriction is the lexicographically least word for its restricted residue. Otherwise its replacement gives an earlier representative. Thus the entropy of the restricted bits is at most the logarithm of that mask's support size. Translate \(A\) to have minimum zero, write \(M=\max A\), and consider all intersections of \([0,B)\) with \(A+k\), \( -M\le k<B\). Each site occurs exactly \(|A|\) times. Each of these restricted supports has size at most \(|S_A(F)|\) by adjoining zeros and multiplying by a power of \(X\), which is a unit modulo \(F\). Shearer's inequality now gives \(|A|\ln|S_B(F)|\le(B+M)\ln|S_A(F)|\). Divide by \(B\) and let \(B\) tend to infinity. Empty masks satisfy (6) directly.

Let \(\beta\) be a nontorsion unit such that every positive power generates \(\mathbb Q(\beta)\). Set \(H=\ln M(\beta)\), \(d=[\mathbb Q(\beta):\mathbb Q]\), and let \(P_j\) denote the minimal polynomial of \(\beta^j\). Their log measures are \(jH\); they are pairwise distinct by absolute logarithmic height. Tuple equality for integer words is equality modulo \(F_J=\prod_{j\in J}P_j\). Thus \(\ln M(F_J)=H T_J\), and in characteristic zero (6) gives \(N(A,J;\beta)\ge\exp(|A|R(HT_J))\).

## The same marks and all the tests modulo primes

Fix this one \(\beta\) and take primes splitting in its normal closure. At a reduction \(y\in\mathbb F_p\), the ordinary bound is \(h\le H+O_\beta(\ln(2n)/n)\): enclose the binary readings in the embedding box of radii \(n\max(1,|\sigma\beta|)^n\) and use integral-norm separation. In particular \(h_-\le H\) eventually. For sufficiently small \(H\) the entire ordinary modular binary partition agrees with the native one. In fact every signed word \(G\) of degree below \(n\) with \(G(\beta)\ne0\) has absolute norm at most \(n^d e^{(n-1)H}<p\) eventually. Hence \(h\ge b(P_1)\ge H-O_c(e^{-c/H})\). After taking \(H\) small depending on \(\kappa\), whenever \(h\max J\le\kappa\), every \(j\in J\) has \(jH\le\kappa'<\ln2\) for a constant \(\kappa'\) fixed between \(\kappa\) and \(\ln2\). The same norm estimate \(n^d e^{(n-1)jH}<p\) excludes every nonnative scalar equality. This covers all masks and tuples, proving (3) even at every sufficiently large reducing prime.

For (4) a density-one set suffices. Choose a conjugate of modulus \(r>1\) and the integer \(q_0=\lceil\ln2/\ln r\rceil\). At \(j\ge q_0\) all native words have distinct values, since the largest active term strictly dominates the lower signed terms. Use these singleton tests and all subsets of the fixed list \(1,\ldots,q_0-1\). For a test \(J\) and width \(m\) choose one binary representative per native tuple and take the difference \(G\) of a uniform pair of independent representatives. Its probability of native equality is \(1/N([0,m),J;\beta)\). If it is nonzero at the tuple, take the first nonzero coordinate \(G(\beta^j)\). Charge all dyadic primes dividing this nonzero integral norm. A modular tuple collision that fails natively must charge the prime. The norm's logarithm is at most \(d\ln(2n)+njH\). Dividing by \(\ln(2^n)\), a single sample at one test has \(O_\beta(1+j+\ln(2n))\) dyadic prime divisors. Sum the expected charges over widths \(m\le n\), the at most \(n^C\) singleton tests and the fixed finite subset menu. This is \(O_{\beta,C}(n^{2C+3})\) in the whole prime dyad. Markov leaves at most \(O_{\beta,C}(2^n/n^3)\) primes with sum of charges above \(n^{2C+6}/2^n\). These exceptions have relative density zero.

For every other reducing prime, Cauchy–Schwarz bounds the reciprocal modular tuple count by the native reciprocal plus \(n^{2C+6}/2^n\) for every tested width and tuple. Tuples containing any \(j\ge q_0\) inherit this bound using just that coordinate with native count \(2^m\). Since all native counts are at most \(2^m\), (4) follows, for instance with \(D_C=2C+8\). Omitting \(n-|A|\) bits from a full word reduces its support by at most a factor \(2^{n-|A|}\). Applying this to (4) at \(m=n\) gives (2), enlarging the displayed constant within \(D_C=2C+8\).

If Lehmer fails one can choose the above \(\beta\) with arbitrarily small positive \(H\). To see this, start with a small unit \(u\), raise it to a power killing all torsion quotients among conjugates, and take the field generated by that power. Every subsequent power generates the same field. In the units of that field modulo torsion take the primitive generator on the resulting rational line. The relative norm from \(\mathbb Q(u)\) proves that \(\ln M(u)\) is a positive integer multiple of the generator's log measure. Each power of this generator still generates the field. [Stable generator and norm proof](../../solved-conjectures/research/lehmer-mahler-measure/real-signs-and-mahler-measures-in-a-division-hull.md#a-generator-and-a-norm-certificate)

For any such fixed \(\beta\), split primes have positive density, and after a density-zero removal every reduction has order greater than \(p^{1/3}\). Indeed a smaller order forces divisibility of the nonzero norm of \(\beta^j-1\) for a positive \(j\le 2^{(n+1)/3}\), and the sum of their log norms is \(O_\beta(2^{2n/3})\) in the dyad. Taking \(H<a\ln2\) sufficiently small proves the counterfactual assertion. The forward implication uses the ordinary finite-field criterion. [Finite-field theorem, Theorem 4](https://arxiv.org/pdf/1810.13363#page=3)

## Passage across a fixed growth rate

Fix \(0<\tau<\ln2\) and let \(Q_\tau\) be the first positive stride with \(\ln N([0,n),\{q\};y)\ge n\tau\). For any such stride (5) gives \(Q_\tau\ge\tau/h\). Along the constructed marks, (4) and \(I(s)\to\ln2\) yield, for each \(z>I^{-1}(\tau)\),
$$
                   \tau/h\le Q_\tau\le\lceil z/h_-\rceil
$$
at sufficiently large primes for each fixed small source. For any \(0<c<\pi/2\), when \(\tau\) is sufficiently small one can take \(z=\tau+B'_c e^{-c/\tau}\). Indeed use a slightly larger exponent \(c'\) in (1); then \(R(z)>\tau\). In the iterated limit of increasing primes and then sources with \(H\downarrow0\), the rounding error from the ceiling disappears on multiplying by \(h\), and \(h/h_-\to1\).

Replacing the singleton by \(J=\{1,\ldots,t\}\) gives the same passage bounds with \(Q_\tau\) replaced by the first triangular cost \(t(t+1)/2\), rounded up to the next triangular number. Its rounding loss after multiplication by \(h\) is \(O(\sqrt{\tau h}+h)\) for fixed \(\tau\). The ordinary growth rate required by Lehmer at stride one remains unproved.

## A Cartesian product inside the shared-word readings

At the slow reductions constructed above, many power readings can be varied independently in the literal sense of containing a Cartesian product. Let the primes first tend to infinity for each fixed small stable source, and write \(h_\beta=b(P_1)=\lim h\). Along sources with \(H\downarrow0\) one has \(h_\beta/H\to1\). Fix \(a<\sqrt\pi\), \(a>0\), and take
$$
       t=\left\lfloor\frac{a}{\sqrt{h_\beta\ln(1/h_\beta)}}\right\rfloor,
       \qquad L_t=\sum_{j=1}^t1/j .
$$
The same words on the original sites give a joint image containing \(V_1\times\cdots\times V_t\), where, for every coordinate at once,
$$
                   \ln |V_j|\ge(1-o(1))\,n h_\beta/L_t.           \tag{7}
$$
Here and in the following bounds \(o(1)\) is in the indicated iterated limit. Thus every choice in every coordinate can be made simultaneously. Allowing fractions \(\theta_j>0\) summing to one that depend on the fixed source gives the more general lower rate \((1-o(1))\theta_j jh_\beta\) per axis. For instance a fraction tending to one can be reserved for the ordinary reading, while every other coordinate has exponentially many independent choices as the prime grows at each fixed source.

For the proof, put \(s=Ht(t+1)/2\) and choose \(a^2/2<c<\pi/2\). Then \(s=(a^2+o(1))/(2\ln(1/H))\), so \(\epsilon=B_c e^{-c/s}=o(H)\). On a consecutive block of length \(m\), the native joint tuple has at least \(\exp(m(s-\epsilon))\) entries. Its projection onto all but coordinate \(j\) has at most \(\exp(m(s-jH)+O_{\beta,t}(\ln(2m)))\) entries by the embedding box for each coordinate. A largest fiber of this projection therefore contains at least
$$
             \exp\!\big(m(jH-\epsilon)-O_{\beta,t}(\ln(2m))\big)
$$
different \(j\)th values. For these strides \(tH\to0\); all equality partitions for blocks of length at most \(n\) coincide with their modular partitions at each sufficiently large reducing prime, by the signed norm bound above.

Partition the \(n\) sites into \(t\) consecutive blocks of lengths \(m_j=\theta_j n+O_t(1)\). In block \(j\) pick a largest fiber after fixing all coordinates other than \(j\). Multiplying a block by its shift dilates each coordinate by a fixed nonzero scalar. On concatenating an independently chosen word from each of the fibers, each final coordinate is a fixed translate of its own block's variable reading. This proves the Cartesian product assertion. Take \(\theta_j=(jL_t)^{-1}\) to obtain (7). At \(j=1\) the ratio \(\epsilon/(jH)\) is already \(o(1)\), which makes the lower bounds uniform over the growing list in the iterated limit.

One can attain the leading constant \(\sqrt\pi\) with a specified lower-order adjustment. Put \(L=\ln(1/h_\beta)\) and use
$$
                    t=\left\lfloor\sqrt{\frac{\pi}{h_\beta(L+\ln L)}}\right\rfloor .
$$
Indeed (6a) gives \(h_\beta=H+O(H^{-1/2}e^{-\pi/(2H)})\). Thus \(\pi/(2s)=L+\ln L+o(1)\): rounding the displayed \(t\) costs \(O(L/t)=o(1)\) in that exponent. The stronger error in (6a) is \(O(H/\sqrt L)=o(H)\), so the same construction proves (7).

## Starting from an individual slow prime

The construction can also start with a particular ordinary support. On the density-one prime set of the canonical representative transfer, let \(y\) have order greater than \(p^{1/3}\) and a sufficiently small measured rate \(h\). The transfer at exponent one gives a marked nontorsion unit polynomial \(P\) with \(|S_n(P)|\le2e^{nh}\). Write \(v=h+(\ln2)/n\); then \(b(P)\le v\). For every \(c<\pi/2\) the bound \(b(P)\ge R(\ln M(P))\) gives
$$
              \ln M(P)\le v+O_c(e^{-c/v}).                         \tag{8}
$$
Indeed the Gaussian lower bound first forces \(\ln M(P)\to0\) with \(v\), and the routing bound gives \(\ln M(P)\le(1+o(1))v\). Use a slightly larger exponent than \(c\) in the small-measure error to obtain (8). The preceding norm descent and split-prime construction now produce a positive-density family of new primes with high-order marks satisfying (2)–(4), whose limiting ordinary exponent in nats is at most the right side of (8). The density may depend on the original witness. [Simultaneous canonical transfer, specialized to exponent one](a-product-bound-for-ordinary-binary-sums-at-two-strides.md#transferring-actual-support-sizes-through-a-common-marked-factor)
