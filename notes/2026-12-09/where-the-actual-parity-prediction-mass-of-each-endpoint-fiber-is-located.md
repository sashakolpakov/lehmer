# Where the actual parity-prediction mass of each endpoint fiber is located

Let $y$ have order $>2n$ modulo a prime $p$ and $n\le C\ln p$. For a fair $n$-bit word $W$ write $Y=\sum_{i<n}W_i y^i$. For any nonempty fiber $F$ and any nonzero complex function $f$ on the input cube supported on $F$, draw a parity mask $A\subseteq[0,n)$ with probabilities $|\widehat f(A)|^2/\|f\|_2^2$. Here Walsh coefficients and norms use uniform input measure. For real weights $c_i$ with $\sum_i c_i^2=1$ and $\epsilon=\max_i |c_i|$, put $X=\sum_i c_i(-1)^{1_{i\in A}}$. Uniformly in all fibers, functions and weights, for $\epsilon\to0$,
$$
 \sup_z |\Pr(X\le z)-\Phi(z)|
 \ \ll_C\left(\frac{\ln\ln(3/\epsilon)}{\ln(2/\epsilon)}\right)^{1/10},     \tag{1}
$$
where $\Phi$ is the standard normal distribution function. The same bound with an absolute implied constant holds natively at every nontorsion nonzero complex number, with every width. The weights may use only an arbitrary moving subset of sites, and arbitrary changes of signs are allowed.

This locates the information for the original parities. Define the predictive mass
$$
 m(A)=\mathbb E\big|\mathbb E[(-1)^{A\cdot W}\mid Y]\big|^2.
$$
Orthogonal expansion of each fiber indicator gives $\sum_A m(A)=|S_n(y)|$ exactly. More precisely, $m(A)/|S_n(y)|$ is the equal-weight mixture over the distinct fibers of the above mask distributions with $f=1_F$. Hence for any fixed central mask $A_0$ and $a<b$,
$$
 \sum_{a<(2|A\triangle A_0|-n)/\sqrt n\,\le b} m(A)
 =\big[\Phi(b)-\Phi(a)+O_C((\ln\ln(3n)/\ln(2n))^{1/10})\big]\,|S_n(y)|.    \tag{2}
$$
Indeed the signed weights $\pm1/\sqrt n$ implement distance from $A_0$. Formula (2) even permits $a,b$ varying with $n$. Around any fixed normalized radius, a window whose normalized width tends to zero more slowly than the displayed error contains asymptotically its Gaussian share of the full predictive mass. One weight level within any fixed positive-Gaussian-mass interval consequently contributes $\gg_{a,b}|S_n|/\sqrt n$ in aggregate. For a fixed individual fiber, the same Gaussian fraction of its squared Walsh mass lies there. The comparison is multiplicative in the total support, so it leaves its uniform exponential lower bound open.

## The correlations and their weighted moments

For any site subset $J$ the Walsh correlation under the mask distribution is the normalized autocorrelation
$$
 \mathbb E(-1)^{|A\cap J|}=\frac{\mathbb E_w f(w)\overline{f(w\oplus 1_J)}}{\|f\|_2^2}.
$$
Its modulus is at most one, and for $J\ne\varnothing$ it vanishes unless $J$ supports a signed zero sum of the power sites. Every such zero sum decomposes into disjoint nonempty subsums with no proper nonempty vanishing subsum, by successive removal. Each piece uses at least three distinct sites: the order hypothesis rules out coincidences and antipodes. The same holds at the stated nontorsion complex marks.

For every $s\ge3$, the number of primitive signed $s$-site pieces containing a specified anchor is at most $U_s=\exp(A_C s^5\ln(2s))$. This is the prescribed-target bound for the remaining $s-1$ powers; its characteristic-zero constant is absolute and its finite-field lift is uniform in the chosen prime and all the sites. Signs and permutations may be absorbed in $A_C$. [Prescribed-sum theorem, (1) and its proof](../../solved-conjectures/research/lehmer-mahler-measure/how-much-two-minimal-signed-relations-can-overlap.md#a-prescribed-sum-of-powers)

Consequently the sum of $\prod_{i\in P}|c_i|$ over all such pieces of size $s$ is at most $U_s\sum_i |c_i|^s\le U_s\epsilon^{s-2}$. Apply the arithmetic–geometric mean inequality within each piece and count its possible occurrences through each anchor. For a union of $h$ disjoint pieces filling $q$ prescribed odd-multiplicity slots, the sum of the corresponding absolute weights is therefore at most $\exp(O_C(q^5\ln(2q)))\epsilon^{q-2h}$. One can drop disjointness for this upper bound and sum over all partitions and orders; their number is at most $\exp(O(q\ln(2q)))$.

Expand the $r$th moment of $X$ and compare with independent uniform signs. Tuples with all even multiplicities give the identical contribution. In every other tuple mark one occurrence at each odd-multiplicity site; the remaining slots can be paired into equal indices. Each such pair costs at most $\sum_i c_i^2=1$ after dropping further restrictions. There are at most $(2r)^{O(r)}$ choices of the odd slots and pairings. Their site support must admit the preceding decomposition, for which $q\ge3h$ gives $q-2h\ge1$, and $q-2h\ge2$ if $r$ is even. Thus the $r$th moment error against independent signs is at most $\exp(O_C(r^5\ln(2r)))\epsilon$, or the same bound with $\epsilon^2$ for even $r$. The independent-sign moments differ from Gaussian moments by at most $(2r)^{O(r)}\epsilon^2$: for the Gaussian comparison replace the signs by independent standard normals. All odd multiplicities still vanish and all tuples consisting solely of pairs at distinct sites still agree. A repeated site of multiplicity at least four costs at most $\sum_i c_i^4\le\epsilon^2$. In particular the mean is exactly zero and the variance exactly one.

## Uniform passage to bands

Take $r$ even, of order $(\ln(2/\epsilon)/\ln\ln(3/\epsilon))^{1/5}$ with sufficiently small $C$-dependent multiplier, so all moment errors through $r$ are at most $\epsilon^{1/2}$. The $r$th absolute moment is at most $(C_0\sqrt r)^r$ by comparison with a standard normal. Taylor-expand both characteristic functions through order $r-1$. For $|t|\le c_0\sqrt r$ the difference is at most
$$
 \epsilon^{1/2}(e^{|t|}-1)+2(C_1|t|/\sqrt r)^r.
$$
The factorial in the remainder was bounded below by $(r/e)^r$. Integrating this bound divided by $|t|$ up to $T=c_0\sqrt r$ gives $O(\epsilon^{1/3}+2^{-r})$ at small $c_0$. The standard normal density is bounded; the remaining smoothing term is $O(1/T)$, proving (1). [Esseen smoothing inequality, (6.12)](https://homepages.uc.edu/~brycwz/probab/charakt/charakt2023.pdf#page=85)

One can also read several disjoint parity windows jointly. For any fixed collection of disjoint site sets with their sizes tending to infinity, the standardized numbers of masked sites in those sets converge jointly to independent standard normals. Apply (1) to each fixed linear combination of the standardized signed counts and use the Cramér–Wold criterion. The conclusion holds in every individual nonempty endpoint fiber with uniform error for each fixed projection. This concerns the distribution of aggregate actual predictive mass across masks and is independent of any single-character decoder for a deep input bit. [Single-character obstruction at Salem marks](how-many-binary-parities-remain-predictable-after-the-first-collision.md#which-units-admit-a-single-fourier-character-detecting-a-deep-digit)

Exact integer Walsh transforms checked the fiber-by-fiber normalization, mean, variance and third-moment correlation identity on 4,526 individual fibers in 276 small-prime settings. The settings used $p=7,11,13,17,19,23,29$ and all widths from three through seven and multipliers satisfying the order hypothesis. These finite identities do not require normal approximations.

## Removing every mask visible to one additive character

Fix a Salem number $\beta$ with minimal polynomial $P$ of degree $d$. For every mask $A$, let
$$
 B(A)=\sup_\chi\left|\mathbb E_W (-1)^{A\cdot W}\chi\!\left(\sum_i W_i\beta^i\right)\right|
$$
where $\chi$ runs over all additive characters of $\mathbb Z[\beta]$. In particular this supremum dominates the corresponding one for every prime reduction. There are constants $C_P,c_P>0$ such that, putting $M=\lceil\ln(2n)\rceil$ and $\delta_n=C_P\exp[-c_P\log^*(2+n)]$, at most $2^{2M+d}$ masks have $B(A)>\delta_n$. The count places no restriction on mask weight.

To see this, write $a_i=1_{i\in A}$ and $e^{2\pi i\theta_i}=\chi(\beta^i)$. Choose $x_i\in[-1,1]$ congruent to $2\theta_i-a_i$ modulo $2$. A character with correlation at least $0<\delta\le1$ has
$$
 \prod_i|\cos(\pi x_i/2)|\ge\delta,\qquad
 \sum_i x_i^2\ll\ln(1/\delta),\qquad
 1-|x_i|\ge 2\delta/\pi .
$$
These follow by factoring over bits, bounding the cosine by a Gaussian, and using $\sin t\le t$. The sequence has integral carries $P(S)x$, congruent to $P(S)a$ modulo two because $P(S)\theta$ is integral; here $S$ shifts the site index forward. Suppose $P(S)a$ is odd at some index $i$. Some $j\in[i,i+d]$ has $|x_j|\ge 1/\|P\|_1$. Thus
$$
 \operatorname{dist}(2\theta_j,\mathbb Z)
 =\min(|x_j|,1-|x_j|)\ge c_P\delta .
$$
The centered representatives of the doubled phases $2\theta$ satisfy the same integral-carry recurrence. Their squared energy is bounded by $\sum_i x_i^2$. In a symmetric window about $j$ with radius $D=\min(i,n-1-i-d)$, these are exactly the squared-energy and central-distance hypotheses of the finite-window estimate. Concretely, take its parameter to be $\min(1/2,\pi c_P\delta)$ and increase its energy budget to $C_P(1+\ln(1/\delta))$. Its carry-gap argument gives $\log^*(2+D)\ll_P 1+\ln(1/\delta)$. This use of the doubled phase absorbs every sine factor independently of how many sites were selected. [Finite-window estimate and proof](how-many-binary-parities-remain-predictable-after-the-first-collision.md#an-effective-bound-on-finite-phase-sequences)

Every mask with $B(A)>\delta_n$ therefore satisfies the binary recurrence at all positions whose entire check block lies in $[M,n-M)$. Indeed $\log^*(2+M)\ge\log^*(2+n)-O(1)$. The $d$ initial bits of this interval determine all its remaining bits by monicity, and both boundary strips contribute at most $2M$ more free bits. Small widths satisfy the count trivially.

Let $s=\max(1,\lceil\ln 2/\ln\beta\rceil)$ and let the endpoint be native or a prime reduction faithful for this binary support. The stride sites $0,s,2s,\ldots<n$ are dissociated since $\beta^s\ge2$. Conditioning on their complement makes every endpoint have probability at most $2^{-\lceil n/s\rceil}$. For any function $f$ supported on a single fiber $F$, Cauchy–Schwarz gives $|\widehat f(A)|^2/\|f\|_2^2\le\Pr(W\in F)$ at every mask. Consequently, in every such fiber and for every such $f$, the fraction of its squared Walsh mass on masks with $B(A)>\delta_n$ is at most
$$
 2^{2M+d-\lceil n/s\rceil}.                                               \tag{3}
$$
In particular (2) holds with the same asymptotic error after restricting its sum to masks with $B(A)\le\delta_n$. The error from (3) is exponentially small at the fixed source. Both its exponent and the one-character threshold depend on $P$.

## Exponentially small individual characters on almost all predictive mass

Counting all recurrence violations strengthens the preceding threshold to exponential decay in the width. This estimate applies to any real algebraic integer $\beta>1$, with its monic minimal polynomial $P$, at every width $n\ge d$. Write $L=\|P\|_1$, $K=8L^2/\pi^2$, and $b(A)=P(S)a\pmod 2$ on its $n-d$ valid positions. For each mask, uniformly over all additive characters,
$$
 B(A)\le\exp[-\operatorname{wt}(b(A))/K].                                 \tag{4}
$$
Indeed Young's inequality for finite convolution, with zero extension of $x$, and $-\ln\cos t\ge t^2/2$ for $|t|<\pi/2$ give
$$
 \operatorname{wt}(b(A))\le\sum_{i=0}^{n-d-1}(P(S)x_i)^2
 \le L^2\sum_{i<n}x_i^2\le K\ln(1/\delta).
$$
At each syndrome entry equal to one the corresponding integer carry is odd and contributes at least one. The inequality holds for every positive attainable bias $\delta$, proving (4).

Monicity shows that each syndrome of length $n-d$ has exactly $2^d$ preimages. For a fixed $0<t<1/2$, the number of masks with $B(A)>\exp[-t(n-d)/K]$ is thus at most $2^d\exp[(n-d)h(t)]$, where $h(t)=-t\ln t-(1-t)\ln(1-t)$. If $s=\max(1,\lceil\ln2/\ln\beta\rceil)$, the fraction of squared Walsh mass on these masks in every nonempty native or faithful fiber and every nonzero function supported on it is at most
$$
 2^{d-\lceil n/s\rceil}\exp[(n-d)h(t)].                                   \tag{5}
$$
Choose any $t$ with $h(t)<\ln2/s$. At this fixed source (5) is exponentially small, while on every remaining mask every additive output character has correlation at most $\exp[-t(n-d)/K]$. Therefore each fixed Gaussian-width annulus retains the Gaussian share from (2) even when only masks with this exponential character bound are counted. The same statement holds in every separate fiber for its normalized Walsh mass. For a match with a decoder comprising several output characters on a prime field, the same masks have correlation at most $\exp[-t(n-d)/K]$ times the sum of the absolute normalized Fourier coefficients of that decoder. The constants do not give a uniform Lehmer gap as $P$ varies.

## Exponentially small nonlinear predictions whose sum gives ordinary support

A signed relation also controls the individual summands $m(A)$ themselves, allowing the full optimal decoder. The following estimate is finite. Let $Q(X)=\sum_{j\in J}\sigma_j X^j$, with $\sigma_j\in\{-1,1\}$, $0,q\in J\subset[0,q]$, $w=|J|$, and $Q(y)=0$ at the given mark. Assume $n\ge q$. For a parity mask $a$, let $b_i=\sum_{j\in J}a_{i+j}\bmod 2$ for $0\le i<n-q$, and write $D=|J-J|\le1+w(w-1)$. Then
$$
 m(A)\le (1-2^{1-w})^{\operatorname{wt}(b)/D}.                            \tag{6}
$$
For each $i$ with $b_i=1$, the two binary patterns on $i+J$ prescribed by the positive and negative coefficients have identical block endpoint and opposite parity. Revealing their unordered pair whenever either occurs, and revealing the exact block word otherwise, determines the block endpoint. Under this extra information, squared parity bias averages to $1-2^{1-w}$. Knowing only the block endpoint can only decrease the mean squared bias. One can greedily select at least $\operatorname{wt}(b)/D$ disjoint blocks, since selecting a start removes at most $D$ starts including itself. Reveal separately the endpoints from these blocks and the exact word outside them. This determines the complete endpoint. Given the revealed data the block parities are independent and their means multiply, so the more informative observation has squared bias bounded by the product of the block bounds. This proves (6). In particular every unit-modulus output character has correlation at most $\sqrt{m(A)}$ by conditional Cauchy–Schwarz.

At every fixed Salem $1<\beta<2$ a signed relation $Q$ exists. Indeed every binary endpoint is an algebraic integer. In the Minkowski embedding of $\mathbb Z[\beta]$, its $\beta$-coordinate is $O_\beta(\beta^n)$, its $\beta^{-1}$-coordinate is bounded, and the other $d-2$ real coordinates are $O(n)$. Disjoint fixed-radius balls around the lattice points in this box bound the count by $O_\beta(\beta^n(n+1)^{d-2})<2^n$ at sufficiently large $n$. Subtract two equal words, remove any initial power of $X$, and change the overall sign if needed. The resulting relation has the asserted form, and it persists under every reduction of the source.

As before, $b$ has exactly $2^q$ preimages for every possible syndrome, since its final coefficient is one. For every $0<t<1/2$, uniformly above width $q$, put
$$
 u_n=(1-2^{1-w})^{t(n-q)/D}.
$$
Only masks with $\operatorname{wt}(b)<t(n-q)$ can have $m(A)>u_n$. Their total normalized predictive mass is at most
$$
 \frac1{|S_n|}\sum_{m(A)>u_n}m(A)
 \le\frac{2^q\exp[(n-q)h(t)]}{|S_n|}.                                    \tag{7}
$$
This criterion applies to any reduction for which the right-hand side is small. At a native or faithful fixed Salem source choose $h(t)<\ln2/s$. Then $u_n$ and the bound in (7) both decay exponentially. The same exceptional masks carry at most $2^{q-\lceil n/s\rceil}\exp[(n-q)h(t)]$ of each individual fiber's normalized squared Walsh mass, by the pointwise Cauchy–Schwarz bound used in (3).

In consequence, for fixed $a<b$ and any sequence of central masks $A_0$, at every fixed Salem $1<\beta<2$ and its faithful reductions,
$$
 \sum_{\substack{a<(2|A\triangle A_0|-n)/\sqrt n\,\le b\\m(A)\le u_n}}
 m(A)
 =[\Phi(b)-\Phi(a)+o(1)]|S_n|.                                           \tag{8}
$$
Each summand tends to zero exponentially, including the largest one allowed in (8). Their sum grows at least as fast as a positive constant times $2^{\lceil n/s\rceil}$. The number of contributing masks with nonzero terms in the annulus is at least $[\Phi(b)-\Phi(a)+o(1)]|S_n|/u_n$. Thus ordinary occupied support is counted by many genuinely small nonlinear parity predictions. The resulting exponential rates depend on the fixed algebraic source; uniform positivity over varying sources remains open.

Exact integer Walsh transforms also verified the stronger disjoint-block product in the proof of (6) for 443,424 mask-and-relation choices across 300 finite-field lists, of which 414,284 had a selected odd block. The lists used primes from five through nineteen, widths from five through nine, and all signed relations with degree at most four and both end coefficients nonzero, normalized to final coefficient one.
