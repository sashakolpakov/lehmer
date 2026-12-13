# How many correlated holes can detect a slow binary multiplier?

Fix a prime \(p\), a multiplier \(x\) of order \(t\) in \(\mathbb F_p^\times\), and \(1\le n<t\). A fair binary word of length \(n\) has a unique closed starting vertex for the walk \(h\mapsto xh+B\), since \(1-x^n\ne0\). Let \(I\) be the set of vertices it visits at times \(0,\ldots,n-1\), and \(J\) the set for an independent word. Put \(K=|I\cap J|\), let \(\mu_j\) denote the ordinary endpoint law from zero, and put \(u_n=\sum_h\mu_n(h)^2\). The closed start has the law of the ordinary endpoint divided by \(1-x^n\), so two independent words have the same closed start with probability \(u_n\).

Delete vertices independently with probability \(\theta=1/(n+1)\). Write \(Z=\operatorname{Tr}P_H^n\) for the trace of the surviving principal submatrix and \(V_j\) for its variance at degree \(j\), the sum of squares of its coefficients of degree \(j\) in the orthonormal basis of products of centered, standardized deletion indicators. These are observable through a second deletion set. At each vertex independently copy its first indicator with probability \(s\), and otherwise sample afresh. If the two traces are \(Z,Z'\), orthogonality gives \(\operatorname{Cov}(Z,Z')=\sum_{j=1}^n s^j V_j\). In particular \(\operatorname{Var}Z=\sum_{j=1}^n V_j\). We use the single-opening trace formula and its variance bound \(\operatorname{Var}Z\ge c u_n/n\). [Randomly deleted vertices, (1) and (3)](how-randomly-deleted-vertices-recover-binary-growth-from-an-affine-spectrum.md)

## Counting words through prescribed physical states

For \(k=0\) put \(A_{n,0}=1\). For \(1\le k<n\), put \(l=n-k\) and
\[
 A_{n,k}=\sum_{q=1}^{\min(k,l)}
                \binom lq^2\binom{k-1}{q-1}2^{k+q}.
\]
For every set \(T\) of \(l\) field elements, the number of rooted binary words whose closed path visits every state of \(T\) is at most \(n A_{n,k}\). Consequently
\[
 \Pr(K\ge n-k\mid I)\le 2^{-n}n\binom nk A_{n,k}.
 \tag{1}
\]

In the bipartite graph of possible arrows, relabel the tail \(v\) by \(xv\). The edges join \(a\) on the left to \(a\) and \(a+1\) on the right. This graph is one cycle of length \(2p\). A proper induced subgraph is a forest, with at most one perfect matching because two distinct matchings would produce an alternating cycle. For \(k=0\), a word visiting all \(n\) specified states gives a perfect matching between their two copies, and has at most \(n\) possible rotations.

For \(k>0\) mark one occurrence of each state in \(T\) on the cyclic tape. The other \(k\) positions form \(q\) nonempty runs. Choose the \(q\) marked exits immediately before them and the \(q\) marked entries immediately after them. The direct arrows between consecutive marked positions form a perfect matching between the remaining tails and heads, hence are fixed. In field-label order of the exits, prescribe a composition of \(k\) into \(q\) lengths and the \(k+q\) bits of the excursions. Starting at each known exit, its bits determine every step and its last vertex, including which entry it reaches. Reconstruct the marked successors and their intervening paths. Valid records describe one cyclic word through the marked states, with at most \(n\) choices of root. The unmarked positions can revisit any field state, including a marked one. Formula (1) follows by summing over at most \(\binom nk\) subsets of the first visit set. For \(1\le k\le n/2\), the logarithm of the factor \(n\binom nk A_{n,k}\) is \(O(k\ln(en/k)+\ln(2n))\), using \(\binom lq\le(en/q)^q\) and monotonicity of \(q\ln(en/q)\).

If \(u_n\ge e^{-\gamma n}\) with \(\gamma<\ln2\), there is \(\delta_\gamma>0\) such that, conditional on the two ordinary endpoints coinciding, the chance of sharing even \((1-\delta_\gamma)n\) distinct closed-path states is \(e^{-\Omega_\gamma(n)}\). Indeed divide (1), averaged over the first word, by \(u_n\). This is a restriction on the paths of the actual colliding words.

## The top degrees and the first degree

Let \(v=\theta/(1-\theta)=1/n\), \(D=(1-\theta)^{|I|+|J|}\), and \(b_n=\Pr(|I|=n)\). Expanding the avoidance indicator on its visited vertices gives
\[
 V_j=\mathbb E D\binom Kj v^j,\qquad
 \operatorname{Var}Z=\mathbb E D\big((1+v)^K-1\big).
 \tag{2}
\]
For \(j=n-k\ge1\), the top degrees satisfy
\[
 n2^{-n}b_n\ \le \frac{V_j}{\binom nj v^j(1-\theta)^{2n}}
 \ \le\ (1-\theta)^{-2k} n2^{-n} A_{n,k}.
 \tag{3}
\]
For the upper bound write \(\pi_T=\Pr(T\subset I)\). Then \(\mathbb E\binom Kj=\sum_{|T|=j}\pi_T^2\le n2^{-n}A_{n,k}\binom nj\). On the contributing event both visit sets have size at least \(n-k\). For the lower bound, a path with \(n\) distinct vertices has \(n\) different rooted-word rotations: equal rotated words would have equal closed starts. If the second word is any rotation then \(K=n\). When \(k=0\) the lower bound is an equality by uniqueness of the matching.

Write \(\pi_j=\max_h\mu_j(h)\). One has \(1-b_n\le n^2\pi_{\lfloor n/2\rfloor}\) for \(n\ge2\). A repeated vertex divides the cyclic word into two independent pieces, each of which must close at that same vertex. Both pieces have a unique closed start since their lengths are positive and less than \(t\). The probability that these starts coincide is bounded by the largest atom of the longer piece, and peaks decrease with length. At \(n\asymp\ln p\) the marked-atom inverse and Dobrowolski give \(\pi_{\lfloor n/2\rfloor}\le\exp(-c n/F(n))\), where \(F(z)=(\ln z/\ln\ln z)^3\) for large \(z\). In the nontorsion branch the marked degree is at most \(n\) and the native atom exponent is at least \(I(\ln M)\), with \(I(h)\sim h\) at zero. In the cyclotomic branch the native order is a multiple of \(t>n\) and the prefix bound is exponential. Thus the normalized mass in (3) equals \(2^{-n+o(n)}\) simultaneously across \(k=o(n)\), including at the slow marks. [Marked-atom inverse and the cyclotomic prefix](../../solved-conjectures/research/lehmer-mahler-measure/binary-growth-from-the-order-or-a-moving-rational-return.md)

In contrast the first degree detects the collision size. At every \(n<t\),
\[
 \frac{V_1}{\operatorname{Var}Z}\ge\frac1{(1+1/n)^n-1}>\frac1{e-1}.
 \tag{4}
\]
Indeed the ratio on the left is the mean, with weights \(D((1+v)^K-1)\), of \(Kv/((1+v)^K-1)\) for \(K\ge1\). This function decreases in \(K\). More quantitatively, for all sufficiently small \(\varepsilon>0\),
\[
 \frac{V_1}{\operatorname{Var}Z}\le\frac1{e-1}+\varepsilon
 \quad\Longrightarrow\quad
 -\ln u_n\ge n\ln2-O\big(\varepsilon n\ln(e/\varepsilon)+\ln(2n)\big).
 \tag{5}
\]
To see this put \(f(y)=y/(e^y-1)\), with \(f(0)=1\). The integrand in (4) is at least \(f(K/n)\), and \(f(1-\delta)-f(1)\ge c\delta\) for \(0\le\delta\le1/4\). Take \(\delta=C\varepsilon\) so that at most half the normalized variance weight lies at \(K\le(1-\delta)n\). The unnormalized weights are bounded by \(e-1\), so (1) with \(k=\lfloor\delta n\rfloor\) bounds the entire variance. Use \(u_n\le Cn\operatorname{Var}Z\) to obtain (5). In particular any fixed positive saving from \(n\ln2\) in the collision exponent forces an improvement by a fixed positive amount in (4).

## A short-block bound at the slowest marks

Suppose \(n\asymp\ln p\) and \(t>n\), and take \(L=\lceil(\ln n)^2\rceil\). For each fixed \(0<\alpha<1\), uniformly in every deterministic \(T\) of size at most \(n\),
\[
 \Pr\big(\#\{0\le i<n:h_i\in T\}\ge\alpha n\big)
       \le \exp\big(-c\alpha n/F(L)\big)
 \quad(n\ge n_0(\alpha)).
 \tag{6}
\]
Thus along any such sequence for which \(-\ln u_n=o(n/F(L))\), one has \(V_1/\operatorname{Var}Z\to1\).

Here \(\pi_L\le e^{-c L/F(L)}\) has an elementary reduction to the native estimate. If the \(L\)-bit partition has any nonzero signed relation, remove its initial zeros and normalize the leading sign. Take an irreducible factor \(P\) vanishing at the mark. It is a monic unit polynomial of degree at most \(L\) and measure at most \(\sqrt L\), by the coefficient square norm of the relation. A signed difference \(V\) of width \(L\) with \(V(x)=0\) either has \(P\mid V\) or its nonzero resultant with \(P\) is divisible by \(p\) and bounded by \(L^{3L/2}<p\). Hence the partition is exactly native. A cyclotomic factor of degree \(d\) has order at most \(2d^2\), by \(\varphi(s)^2\ge s/2\), incompatible with \(t>n>2L^2\) for large \(n\). The asserted peak bound follows from the native maximum-atom inequality and Dobrowolski, or directly from injectivity when no nonzero relation exists. [Native maximum-atom inequality](../../solved-conjectures/research/lehmer-mahler-measure/binary-growth-from-the-order-or-a-moving-rational-return.md#lifting-with-the-observed-atom)

If the event in (6) occurs, some time class modulo \(L\) contains at least \(\alpha n/L\) hits. Drop its last hit if necessary to leave all consecutive cyclic gaps at least \(L\). For any \(s\ge \alpha n/L-1\) surviving positions, the probability of hitting \(T\) at all of them is at most \((n\pi_L)^s\). For fixed visited labels the cyclic path sum is the product of the \(s\) transition kernels for the intervening segments, each bounded by \(\pi_L\). The normalization is exact because every rooted word has one closed start. There are at most \(L2^{\lceil n/L\rceil}\) choices of positions on these classes. Since \(L/F(L)\gg\ln n\), (6) follows. Apply (6) conditionally on the first word, with \(T=I\), to the event \(K\ge\alpha n\). Its variance weight divided by \(\operatorname{Var}Z\ge c u_n/n\) tends to zero. The rest has first-degree proportion at least \(f(\alpha)\) by (4); now take \(\alpha\downarrow0\).

## Sharpness at a high-order prime multiplier

There are primes with \(N=2^n\), \(p<N\), \(p/N\to1\) and \(\operatorname{ord}_p(2)>\sqrt p\). For each fixed \(\epsilon>0\) the prime number theorem gives a positive relative proportion in \(((1-\epsilon)N,N)\), and the Erdős–Murty order bound excludes only \(o(N/\ln N)\) primes up to \(N\). Take a diagonal sequence as \(\epsilon\downarrow0\). [Erdős and Murty, *On the order of a (mod p)*](https://www.researchgate.net/publication/285910177_On_the_order_of_a_mod_p)

At these primes and \(x=2\), the probability measure assigning mass \(V_j/\operatorname{Var}Z\) to positive integer \(j\) converges in total variation to Poisson\((1)\) conditioned to be positive. In particular the exact limiting first-degree share is \(1/(e-1)\). The ordinary integer endpoint runs over \(0,\ldots,N-1\) once. Thus exactly \(N-p\) closed starts have two words and every other start has one. If two cyclic words that are not rotations meet, the shared state must have two words after rotating both words to start there. The probability of any specified visit is at most \(2n/N\) by rotation. For each pair its covariance weight in (2) is at most \(\theta K\), by the avoidance formula. Hence all pairs that are not rotations contribute in total at most \(4\theta(N-p)n^2/N^2=o(n/N)\). The rotational pairs whose first word has a repeated vertex contribute \(o(n/N)\), because each word has at most \(n\) rotations and \(\pi_{\lfloor n/2\rfloor}=2^{-\lfloor n/2\rfloor}\). Rotations of a simple word contribute \((1-o(1))n/N\) times the constant weight \((1-\theta)^{2n}((1+1/n)^n-1)\). All degree masses in (2) are nonnegative. The relative weights on these pairs are exactly the binomial law with parameters \(n,1/(n+1)\) conditioned to be positive. This gives the total variation limit.
