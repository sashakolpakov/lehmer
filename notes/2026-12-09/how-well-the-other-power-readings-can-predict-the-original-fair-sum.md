# How well the other power readings can predict the original fair sum

Take one word of independent fair bits, $W(T)=\sum_{i=0}^{n-1}B_iT^i$. All readings $W(x^j)$ below use these same bits. For a finite set $J$ of positive integers, split its coordinates into the target tuple $U$ and the observed tuple $V$. Write $K_V$ for the number of possible observed tuples, and $c_J$ for the probability that two independent words agree on the entire tuple. For every assignment of at most $L$ guesses for $U$ to each value of $V$,

$$
 \Pr(U\text{ is on the list for }V)\ \le\sqrt{L K_V c_J}.                 \tag{1}
$$

In particular a predictor may use different candidates for every observed value and may choose them with complete knowledge of the mark. For every $s>0$, except for observed values of total probability at most $e^{-s}$ under the original fair word,

$$
 H_2(U\mid V=v)\ \ge\ -\ln c_J-\ln K_V-2s .                            \tag{2}
$$

Here $H_2$ is the negative logarithm of the collision probability of two independent draws from the indicated conditional distribution. Both estimates hold directly in $\mathbb F_p$ and, more generally, for any two random variables on finite sets. To prove (1), sum the joint probabilities $q(u,v)$ over the at most $LK_V$ permitted cells and apply Cauchy–Schwarz. For (2), write $q_v=\Pr(V=v)$ and $c_v=\sum_u(q(u,v)/q_v)^2$ on the support. Then

$$
 \sum_v q_v\sqrt{c_v}=\sum_v\sqrt{\sum_u q(u,v)^2}
       \le\sqrt{K_V\sum_{u,v}q(u,v)^2}=\sqrt{K_Vc_J}.
$$

Markov's inequality proves (2). With $s$ increased by $\ln m$, it covers $m$ prescribed ways of splitting the tuple simultaneously. The exceptional probability is measured by sampling a fair word, so frequently occurring observed values carry their full multiplicity.

## Powers of a nontorsion algebraic unit

Let $\alpha$ be such a unit and write $H_j=\ln M(\alpha^j)$, $d_j=[\mathbb Q(\alpha^j):\mathbb Q]$, and $A=\sum_{j\in J}H_j$. Let $B\subset J$ index the observed tuple. The minimal polynomials of the powers at these distinct positive indices are pairwise distinct because their roots have distinct absolute logarithmic heights $j h(\alpha)$. Equality at all coordinates is therefore equality modulo the product of their minimal polynomials. This monic unit polynomial has log Mahler measure $A$. As $A\to0$ the seven-site collision estimate at every width gives

$$
 -\ln c_J\ge n[A-(113/2940)A^3-CA^4]                                     \tag{3}
$$

for absolute $C$ and all sufficiently small $A$. [Fair binary difference comparison](../../solved-conjectures/research/lehmer-mahler-measure/biased-binary-differences-and-the-largest-polynomial-residue-class.md)

A degree-explicit bound for the observation cost is

$$
 \ln K_V\le n\sum_{j\in B}H_j+\ln(5n)\sum_{j\in B}d_j.                  \tag{4}
$$

Indeed every conjugate coordinate of an endpoint at $\alpha^j$ has modulus at most $n\max(1,|\sigma(\alpha^j)|)^{n-1}$. Split the corresponding real interval, or both the real and imaginary intervals of one representative of a complex pair, into bins of length $1/2$. There are at most $5n\max(1,|\sigma(\alpha^j)|)^{n-1}$ bins per real coordinate. If two points occupy the same boxes their difference has modulus less than one at every embedding. A nonzero algebraic integer has nonzero integral norm, so the two points coincide. Multiplying the box bounds gives (4); the same bound applies at every reducing prime because native equality implies modular equality.

Consequently (2) gives the following lower bound on the conditional collision entropy in a set of observed values of fair mass at least $1-e^{-s}$:

$$
 n\sum_{j\in J\setminus B}H_j
 -n[(113/2940)A^3+CA^4]-\ln(5n)\sum_{j\in B}d_j-2s.                     \tag{5}
$$

For the original coordinate alone, the loss is smaller than its full rate $H_1$ already for a growing number of observations. For a Salem number $\alpha$ put $H=\ln\alpha$. Its positive powers have log Mahler measure $H_j=jH$: the only expanding conjugate is $\alpha$ and remains unique when raised to each positive power. With $J=\{1,\ldots,t\}$ and $B=\{2,\ldots,t\}$, and first letting $n$ grow at each fixed source and $t$, (5) gives the lower rate

$$
 H-\frac{113}{2940}\left(\frac{Ht(t+1)}2\right)^3
       -O\!\left((Ht^2)^4\right).                                         \tag{6}
$$

Thus if $H\to0$ and $t=o(H^{-1/3})$, the conditional collision rate at a fair observed value is at least $(1-o(1))H$. The matching upper rate follows from the support of the original reading at (4). More quantitatively at $t\sim a H^{-1/3}$ the lower rate is $[1-(113/23520)a^6-o(1)]H$. This remains positive for $0<a<(23520/113)^{1/6}$. At the smaller scale $t=o(H^{-1/3})$, (1) shows that any decoder using $\exp[(1-\eta)nH]$ guesses from the other $t-1$ readings succeeds with probability at most $\exp[-(\eta-o(1))nH/2]$ for fixed $\eta>0$. In these assertions one can take $s=\sqrt{nH}$ in (5) and $n$ large enough for the degree term to be $o(nH)$. Nothing requires the observed tuple to be uniform on its support.

For each fixed unit and each fixed finite $J$, these fair laws transfer exactly to every sufficiently large prime with a chosen root $y$ of its minimal polynomial, at $n=\lfloor\log_2p\rfloor$, provided $\max_{j\in J}H_j<\ln2$. Indeed if a signed difference $F$ of two words is nonzero at $\alpha^j$, its nonzero absolute norm in $\mathbb Q(\alpha^j)$ is at most $n^{d_j}e^{(n-1)H_j}<p$ for all sufficiently large $p$. Its reduction at $y^j$ cannot vanish. This argument transfers all cells and their probabilities. For varying units the explicit sufficient condition is $d_j\ln n+(n-1)H_j<\ln p$ for each $j$. Alternatively, for labels marked by factors of signed words of width $w$ on the density-one prime set of the weighted resultant estimate, one may add $O(n^6 3^w\sum_{j\in J}j^2/p)$ to the native upper bound for $c_J$ in (1) and (2), since an extra joint collision must be an extra collision at some coordinate. [Weighted resultant estimate (3)](what-several-deficient-prime-strides-force-at-the-original-binary-endpoint.md)

## A finite signed return certifies a positive prediction exponent

There is a qualitative result on the full triangular scale. Fix a nontorsion algebraic unit $\alpha$, let $U_m=W(\alpha)$ for $m$ bits, and observe $V_m=(W(\alpha^j))_{j\in B}$ for any fixed finite set $B$. Define the best single-guess success probability

$$
 g_m=\sum_v\max_u\Pr(U_m=u,V_m=v).
$$

There is an explicit integer $k(m)=m+O_\alpha(\ln(2m))$ for which the exponent exists and satisfies

$$
 r=\lim_{n\to\infty}\frac{-\ln g_n}{n}
    =\sup_{m\ge1}\frac{-\ln g_m}{k(m)}.                                  \tag{7}
$$

In particular $r>0$ if and only if a single signed polynomial $F$ with coefficients in $\{-1,0,1\}$ vanishes on every observed power and $F(\alpha)\ne0$. Existence of that one polynomial forces exponentially small correct-guess probability on the fair word at every sufficiently large width. It also forces positive conditional **min-entropy** on exponentially typical observed values: if $0<a<r$ then $\Pr_v(\max_u\Pr(U_n=u\mid V_n=v)>e^{-an})\le\exp[-(r-a-o(1))n]$ by Markov's inequality.

To prove (7), the guard between consecutive blocks uses only the original base. Write $H=\ln M(\alpha)>0$ and let $u_0$ count the unit-modulus conjugates with multiplicity. In the following product each embedding occurs separately and $R$ denotes its modulus. Put

$$
 C_\alpha=\max\!\left(1,\prod_{R>1}\frac{1}{(R-1)(1-R^{-1})}
                           \prod_{R<1}\frac{1}{1-R}\right),\qquad
 k(m)=m+\left\lceil\frac{1+\ln C_\alpha+u_0\ln m}{H}\right\rceil.
$$

On blocks occupying the positions from $ik(m)$ through $ik(m)+m-1$, the sum of the weighted ordinary block endpoints determines every ordinary block endpoint. Indeed suppose two lists of endpoints produce the same sum and let $D\in\mathbb Z[\alpha]$ be the last nonzero block difference. At an expanding conjugate the preceding block differences have moduli at most $R^m/(R-1)$. Dividing by the weight of the last block and summing the backwards geometric progression gives $|\sigma D|\le R^{m-k(m)}/[(R-1)(1-R^{-1})]$. At contracting and neutral conjugates the polynomial for this one block gives bounds $1/(1-R)$ and $m$, respectively. Hence $|N(D)|\le C_\alpha m^{u_0}e^{-(k(m)-m)H}<1$. This contradicts the nonzero integer norm of $D$.

Now reveal the bits outside the $M=\lfloor n/k(m)\rfloor$ chosen blocks and reveal each block's own observed tuple. This information determines $V_n$, so an optimal predictor can only improve when given it. Conditional on this information the blocks are independent, and the injectivity just proved identifies the distribution of $U_n$, up to relabelling, with the product of their conditional ordinary distributions. Its largest atom is the product of the largest block atoms. Averaging gives $g_n\le g_m^M$. Thus $\liminf_n(-\ln g_n)/n\ge\sup_m(-\ln g_m)/k(m)$. Since $k(m)/m\to1$ and $0\le-\ln g_m\le m\ln2$, the supremum also bounds $\limsup_m(-\ln g_m)/m$ from above. This proves (7). Finally $g_m<1$ exactly when two $m$-bit words agree on all observations and differ at the original endpoint. Subtracting them gives precisely the required polynomial, and every such signed polynomial is a difference of binary words.

For every fixed Salem $\alpha$ and $t$ satisfying $t^2(1-\alpha^{-1})<1/4$, take $B=\{2,\ldots,t\}$. Put $A=Ht(t+1)/2$ and $D_B=\sum_{j\in B}d_j$. The joint support is at least $e^{mA}$ while the observed support has at most $(5m)^{D_B}e^{m(A-H)}$ elements. Thus a signed separator exists, giving $r>0$ throughout this entire aperture. More explicitly choose any $m$ with $(5m)^{D_B}e^{-mH}\le1/2$. In every observed fiber all occupied ordinary cells except its most frequent cell each contribute at least one failed word. Summing over fibers yields $1-g_m\ge(e^{mA}-(5m)^{D_B}e^{m(A-H)})/2^m$. Consequently

$$
                r\ge \frac{e^{-m(\ln2-A)}}{2k(m)}.                        \tag{8}
$$

The fixed-source prime transfer above applies throughout this aperture, since $tH<\ln2$ there (for $t=1$, $H<\ln(4/3)$, and $-\ln(1-1/(4t^2))\le1/(4t^2-1)$ in general). The rate in (8) can decrease with the degree and with $H$; it proves exponential fair nonprediction at each fixed source even at the $H^{-1/2}$ scale. The cubic estimate (6) gives the stronger near-$H$ conditional collision rate at the $o(H^{-1/3})$ scale. Neither supplies a uniform positive stride-one exponent as $H\to0$. [Simultaneous support counts](when-the-first-power-readings-attain-the-triangular-growth-rate.md)

For arbitrary signatures a slightly shorter observation window still forces $r>0$. The binary support growth rate modulo a monic unit polynomial of log measure $A\downarrow0$ is at least $A-O(A^{-1/2}\exp[-\pi/(2(e^A-1))])$ by the bounded-digit Gaussian routing estimate with $L=1$. Here its step parameter satisfies $h\asymp\sqrt A$. Apply it to the joint product polynomial. If the error is strictly smaller than $H_1$, the joint support rate exceeds the observed support rate in (4), so the separator and (7) follow. In particular $H_j\le jH_1$ for all powers by the conjugate product. For any fixed $c<\sqrt\pi$, the window $t\le c/\sqrt{H_1\ln(1/H_1)}$ guarantees this criterion when $H_1$ is sufficiently small: the exponential error there is $H_1^{\pi/c^2+o(1)}=o(H_1)$, also allowing the polynomial prefactor, and the error decreases for all sufficiently small $A$ as $A$ decreases. This extension is uniform over signatures in its window and qualitative in the prediction rate. [Near-full support rate for binary digits](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#several-consecutive-digits)

A direct large-atom bound gives a separate near-sharp estimate on the *single-guess* exponent. Every joint cell has probability at most $\exp[-n I(A)]$ where $I(A)=A-2A^2/3+O(A^3)$. Therefore $g_n\le K_V\exp[-n I(A)]$ and $r\ge H_1-2A^2/3-O(A^3)$. In particular $r=(1-o(1))H_1$ whenever $H_1\to0$ and $t=o(H_1^{-1/4})$, by $g_n\ge1/|\operatorname{supp}U_n|$ and (4). On this smaller window the optimal predictor's exponent itself approaches the full single-coordinate rate. [Bound on the largest binary residue](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)
