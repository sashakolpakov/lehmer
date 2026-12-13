# How the size of a period histogram controls its largest endpoint fiber

Let $n=2r_0+1+w$ with $1\le w<r_0$. Prescribe the integer counts $f$ of selected sites of an $n$-bit word in every class modulo $r_0$ and $r_0+1$. Give the $N_f$ words with those counts equal probabilities. Evaluate them at a nontorsion algebraic unit $\alpha$, of degree $d$ and logarithmic Mahler measure $H>0$. Let $M_f$ be the maximum probability of any one endpoint on this histogram.

Write $\phi=(1+\sqrt5)/2$, $s=w^{-1}\ln N_f$, and set
$$
 G(s)=\max\left\{0,\frac{s}{\ln 2},
               \frac{s-\ln(2/\phi)}{\ln(\phi^2/2)}\right\}.
$$
Suppose $H\to0$ and $V=\min(w/d,1/H)\to\infty$. Uniformly over all the histograms, including ones chosen after $\alpha$ is known,
$$
 -\ln M_f\ \ge\ [G(s)-o(1)]
                \left(wH+\tfrac12d\ln V\right).                   \tag{1}
$$
The error in the square brackets tends to zero independently of the signature and the histogram. In particular, if the histogram count is $\phi^{w-o(w)}$, its largest endpoint atom has negative logarithm at least $(1-o(1))(wH+\tfrac12d\ln V)$. At smaller counts the change of slope of $G$ occurs at $s=(\ln2)/2$.

At the original width $n=\lfloor\log_2 p\rfloor$, take $r_0=\lceil n/3\rceil$. There is one density-one set of primes on which (1) applies to **every** sequence with $\mathop{\rm ord}_p(y)>p^{1/3}$ and $\ln |S_n(y)|=o(n)$. Here $S_n(y)$ consists of the unrestricted binary sums, and $H,d$ refer to the algebraic lift. In fact all equalities between full-width words lift to one nontorsion unit. One may take $d=O(1+\ln |S_n(y)|)=o(n)$ by using a shortest colliding prefix: it has width at most $1+\lfloor\log_2 |S_n(y)|\rfloor$ and its trimmed difference is divisible by the minimal polynomial of the faithful lift. Also $H\to0$, since at a faithful lift $\ln |S_n(y)|\ge nI(H)$ for the increasing, positive finite binary atom exponent $I$. Thus $V\to\infty$ and (1) applies simultaneously to every conditional law. [Full-width equality transfer](independent-positions-and-the-boundary-integral-for-binary-subset-sums.md#transferring-the-equalities-at-a-slow-base) · [Finite binary atom bound](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

There is also a direct bound in the prime field that needs no algebraic lift or prime exclusion. Write $h_n(y)$ for the Shannon entropy in nats of the unrestricted fair $n$-bit endpoint. For every fixed $\eta>0$, at every sufficiently large prime, if $n=3w+O(1)$ and $(y^{r_0}-1)(y^{r_0+1}-1)\ne0$, then simultaneously on all histograms with $N_f\ge e^{\eta w}$,
$$
                 -\ln M_f(y)\ge c_\eta h_n(y)-O(1).                 \tag{6}
$$
Thus the entropy at the individual multiplier already bounds how concentrated any exponentially populated histogram can be. The proof follows the proof of (1) below.

## Counting sites where one digit can be changed locally

Put $P(T)=(T^{r_0}-1)(T^{r_0+1}-1)$ and $L_0=P/(T-1)$. Each word polynomial with counts $f$ has the form
$$
 B=v_f+eL_0+P\sum_{j<w} c_jT^j,\quad e=b_{2r_0}\in\{0,1\},\quad c_j\in\{0,1\}.
$$
In a fixed phase $e$, the restrictions on $c$ are individual pins and nearest-neighbor edges, each forbidding one of $11$ and $00$. Extreme constraints on a pair merely pin both digits. Complementing every odd $c_j$ turns the edges into implications along an oriented path. Propagate the pins and discard the resulting fixed vertices. Feasible assignments are the ideals of the partial order on the remaining optional vertices. Two optional vertices cannot be connected by a directed path passing through a fixed vertex: fixing that vertex would force one of the two ends. Hence the optional components are intervals with directed path edges. Complementing digits changes only signs and offsets in the endpoint. Multiplication by $P(\alpha)\ne0$ is injective. [Derivation of the histogram formula and order constraints](which-multipliers-decode-every-pair-of-period-histograms.md#what-fixing-the-two-histograms-does-to-each-digit)

Fix an integer $L\ge2$. On each optional interval remove the vertices of every maximal consecutively directed run with more than $L$ edges, including its ends. Let $J$ be the optional vertices left and put $a=|J|/w$. If this phase contains $N_e$ words, then
$$
 \frac{\ln N_e}{w}\le
  \min\{a\ln2,\ a\ln\phi+(1-a)\ln(2/\phi)\}
       +O\!\left(\frac{\ln(2L)}{L}+\frac1w\right).                 \tag{2}
$$
Indeed a deleted directed run of $l$ edges has at most $l+2$ legal fillings. Their total log cost is $O(w\ln(2L)/L)$ because these runs have disjoint edges. On a component of $m$ consecutive retained vertices there are at most $F_{m+2}$ strings, with $F_1=F_2=1$. To see this in the original bits, an edge that forbids one pair updates the two counts of words ending in each bit to their sum and one of the old counts. Sorting the two counts proves the Fibonacci upper bound by induction. Also $F_{m+2}\le (2/\phi)\phi^m$ for $m\ge1$ by its recurrence. There are at most $w-|J|+1$ retained components. Alternatively there are at most $2^{|J|}$ fillings altogether on $J$. These two bounds prove (2), including all shared endpoints of deleted runs.

Every optional vertex comparable to a retained vertex $j$ is within $L$ sites of it. Fix a legal exterior assignment off the interval $[j-L,j+L]$, truncated at the two ends. There exist two legal completions differing just at $j$. In the ideal coordinates take the downward closure of exterior ones together with all strict predecessors of $j$. No prescribed exterior zero enters it, and $j$ does not enter since it is incomparable with exterior optional vertices. Adding $j$ also gives an ideal. Originally fixed sites may be left at their prescribed values throughout.

Color the centers $j\in J$ by their residues modulo $2L+2$. Within a single color the intervals are disjoint, with at least one site between neighbors. Conditional on all exterior bits, the allowed fillings of these intervals are independent and uniform by the nearest-neighbor constraints. In any interval two completions differ only by the bit at its center and there are at most $2^{2L+1}$ completions. For a character taking the value $e^{2\pi i\theta_j}$ on $\alpha^j$, the triangle inequality, grouping these two choices first, bounds its conditional characteristic modulus on the interval by
$$
 1-2^{-(2L+1)}\sin^2(\pi\theta_j).
$$
The estimate is independent of the exterior. Apply it for each color to the characteristic function of the entire phase, with the harmless common scale removed from the endpoint. Taking the geometric mean of these bounds gives the pointwise estimate
$$
 |\widehat\mu_e|\le
 \exp\left[-t\sum_{j\in J}(1-\cos(2\pi\theta_j))\right],
 \qquad t=\frac{2^{-(2L+2)}}{2L+2}.                                \tag{3}
$$

## How the dimension enters the Fourier integral

Integrate (3) on the character torus of the additive group $\mathbb Z[\alpha]$ with Haar probability. Fourier inversion bounds each endpoint probability by this integral. For a nonempty $J\subset [0,w)$ and integer $r\ge1$ choose $k=re$ with $e=[\mathbb Q(\alpha):\mathbb Q(\alpha^k)]$. Such a $k$ exists by iterating $k_0=r$, $k_{i+1}=r[\mathbb Q(\alpha):\mathbb Q(\alpha^{k_i})]$. Each term divides the next and the sequence is bounded by $rd$. Put $\beta=\alpha^k$, so $\ln M(\beta)=rH$. For $b=0,\ldots,k-1$, write $s_b$ for the rational rank of the powers $\beta^i$ with $b+ki\in J$. Define $R(J)=r^{-1}\sum_b s_b$ and $D_u=\sum_{j\in\mathbb Z}\exp(-j^2/(2u^2))$. With $\sigma^2=4rt/\pi^2$, minus the logarithm of the integral on the right of (3) is at least
$$
 \frac{|J|}{r}\ln\frac{D_\sigma}{D_{\sigma e^{-rH}}}
           +R(J)\ln D_{\sigma e^{-rH}} .                            \tag{4}
$$
For clarity, group consecutive lists of $e$ residue classes together and apply Hölder across the $r$ groups. Within each group the lanes have independent Haar characters, because $1,\ldots,\alpha^{e-1}$ are linearly independent over $\mathbb Q(\beta)$ and restriction of Haar measure to the dual of the direct sum is Haar. At each retained power the integrand in the Hölder group is at most $\exp(-8rt\|\theta\|^2)$, with $\|\theta\|$ its distance to an integer. The characteristic function of the centered integer Gaussian of scale $\sigma$ majorizes this function by pairing terms in the Poisson sum. On a lane with $m$ sites the resulting zero-sum probability is at most $D_{\sigma e^{-rH}}^{m-s_b}/D_\sigma^m$. This is the sparse Gaussian relation-lattice bound: each relation polynomial is the minimal polynomial of $\beta$ times an integral cofactor. Reflect its inside roots to preserve the modulus on the unit circle and give constant coefficient of modulus $M(\beta)$. In an echelon basis of the cofactor lattice the successive pivot spacings in the reflected product are at least $M(\beta)$. Parseval and successive summation over these $m-s_b$ pivots give the bound. Multiplying the lane bounds with Hölder exponent $1/r$ proves (4). [Sparse relation-lattice proof, equation (3)](../../solved-conjectures/research/lehmer-mahler-measure/what-one-slow-binary-endpoint-costs-on-every-subset-of-its-sites.md#a-finite-bound-retaining-the-rank-in-each-arithmetic-progression)

For an arbitrary mask the rank $R$ is translation invariant, increasing, and submodular. These facts follow from linear rank on each residue class and permutation and rescaling of the lanes under a shift. On an interval of length $rd$, every lane contains $d/e$ consecutive powers of $\beta$, so $R=d$. Intersect the $rd+w-1$ possibly relevant translates of $J$ with that interval. They cover each site $|J|$ times. The fractional cover inequality for submodular rank (sum marginal gains over sites in order) gives
$$
                  R(J)\ge\frac{|J|d}{rd+w-1}.                       \tag{5}
$$

Take $L=\lfloor\sqrt{\ln V}\rfloor$ and $r=\lfloor V/\ln V\rfloor$ for sufficiently large $V$. Then $rd/w=o(1)$, $rH=o(1)$, $\sigma e^{-rH}\to\infty$ and $\ln(\sigma e^{-rH})=(\tfrac12+o(1))\ln V$. Poisson summation gives $d\ln D_u/d\ln u=1+o(1)$ uniformly as $u\to\infty$. Integrating the derivative between $\sigma e^{-rH}$ and $\sigma$ yields $\ln(D_\sigma/D_{\sigma e^{-rH}})=(1+o(1))rH$, even when $rH$ tends to zero very quickly. Thus (3)–(5) give a negative log peak at least $a(1-o(1))Q$ for $Q=wH+\tfrac12 d\ln V$. The bound is also valid with $a=0$.

The inverse of the piecewise linear envelope in (2) is $G$, of Lipschitz constant $K=1/\ln(\phi^2/2)$. Therefore $a\ge G(\ln N_e/w)-o(1)$ uniformly. To combine the nonempty phases write $b_e=N_e/N_f$. By Lipschitz continuity $G(\ln N_e/w)\ge G(s)+(K/w)\ln b_e$. Since $Q/w\to0$ the weighted sum of phase peaks is at most $\exp[-(G(s)-o(1))Q]\sum_e b_e^{1-KQ/w}$. The sum is at most $2^{KQ/w}$, which is absorbed in the error. This proves (1).

## Direct comparison with the unrestricted prime-field law

For any mask $A\subset[0,w)$ of size $b$ write $h(A)$ for the Shannon entropy of the sum of its independent fair bits and $c(A)$ for the collision probability. Then
$$
 -\ln\max_x\Pr(X_A=x)\ \ge\ -\tfrac12\ln c(A)\ \ge\
  \tfrac14 h(A)\ \ge\ \frac{b\,h_n(y)}{4(n+w-1)}.                 \tag{7}
$$
The first step uses the contribution of the largest atom squared. The fair-bit information-content inequality at parameter $-1$ gives $h(A)\le-2\ln c(A)$. For the last step, Shannon entropy of an independent partial sum is increasing and submodular in its sites: the entropy gain on adding one more independent site is its mutual information with the new sum, and further independent convolution decreases that information. Intersect the translates of $A$ with $[0,n)$ and use their uniform cover of multiplicity $b$. All the translates have the same entropy. [Information-content inequality, equation (1)](concentration-and-decoding-for-two-geometrically-shifted-binary-words.md) · [Translate cover for fair sums](fair-collision-growth-on-every-mask-in-the-multiplicative-order-band.md)

In each phase of a histogram at most $T_l=\sum_{j<l}\binom{w}{j}$ ideals have fewer than $l$ maximal optional elements. In every remaining word at least $l/2$ maximal optional elements have a common parity. After fixing the other parity, the free sites of this parity are independent fair bits and the event that at least $l/2$ sites are free depends only on the revealed bits. Apply (7) there, allowing both choices of parity. Average the phases with their sizes as weights to get
$$
 M_f(y)\le \frac{2T_l}{N_f}
          +2\exp\left[-\frac{l h_n(y)}{8(n+w-1)}\right].
$$
The affine factor $P(y)$ is nonzero. Choose $l$ proportional to $w$ sufficiently small in terms of $\eta$ to have $T_l\le e^{\eta w/2}$. Since $h_n(y)\le n\ln2$, this gives (6). [Parity conditioning proof on the path](which-multipliers-decode-every-pair-of-period-histograms.md#conditional-concentration-at-every-multiplier)

## Sharpness of the coefficient at the original prime width

If nontorsion units of arbitrarily small positive log measure exist, the factor $G(s)$ in front of $wH$ cannot be increased uniformly at any fixed interior value of $s$. Every $0<s\le\ln\phi$ is attained in the limit on examples where $d\ln n=o(wH)$, with each example occurring on a high-order prime reduction. This statement about sharpness is conditional on failure of Lehmer. It also identifies which part of the histogram count would have to be supplemented by arithmetic information for a uniform bound.

Starting with a small-measure unit, repeatedly take its square root in its own field whenever possible. The field stays the same, since it is generated by the old unit. The process terminates by finite generation of the unit group modulo torsion. The resulting $\beta$ is a nonsquare in $\mathbb Q(\beta)$, has positive log measure no greater than the starting one, and $\alpha=\sqrt\beta$ has degree twice that of $\beta$. Counting conjugates gives $H=\ln M(\alpha)=\ln M(\beta)$.

Prescribe the phase $e=0$, and prescribe any chosen set of pins $c_j=0$, leaving all other adjacent pairs subject to the single constraint forbidding $11$. These are actual histograms. Use a reference word with all high bits zero, low bits one precisely at the chosen pins, a zero at site $r_0-1$, and ones at sites $r_0,\ldots,r_0+w$. All other sites are zero. The normal form forces $e=0$ at $r_0-1$, forbids $11$ on each edge, and imposes exactly these free-site pins. For $a\le1/2$ keep $aw+O(1)$ consecutive even positions as the only free sites. They are isolated, so $s\to a\ln2$. For $a\ge1/2$, make $x=(1-a)w+O(1)$ isolated free even positions at the beginning, separated by pinned zeros, followed by a consecutive free interval of length $m=(2a-1)w+O(1)$. Choose the separator and the end rounding so the total length is $w$. There are $2^xF_{m+2}$ words. Thus $s\to (1-a)\ln(2/\phi)+a\ln\phi$. In both constructions $G(s)\to a$.

At the even sites the endpoints are an ordinary word at $\beta$, and the dense portion has at most as many endpoints as an ordinary word at $\alpha$. At a degree-$d'$ unit of log measure $H$ an ordinary $l$-word has at most $\exp(lH)(C(l+1))^{d'}$ endpoints: the embedding bounds are $l\max(1,|z|)^{l-1}$ and a nonzero integral difference has absolute norm at least one. Multiplying these two bounds, the number of endpoints in the prescribed histogram is at most $\exp(awH+O(d\ln(2w)+H))$. This gives the reverse bound on its negative log peak.

For each fixed source one can take arbitrarily large completely split primes with a reducing root of order $>p^{1/3}$, even inside any specified density-one set of primes. Indeed in $[X,2X)$ the norms of $\alpha^j-1$ for $j\le(2X)^{1/3}$ exclude only $O_\alpha(X^{2/3})$ primes, while completely split primes have positive density by Chebotarev. Take successively larger such primes so $d\ln n=o(wH)$ and $n^d e^{nH}<p$; for small fixed $H<\ln2$ the latter holds eventually. The norm bound then preserves every ordinary width-$n$ equality. Along this diagonal, $-\ln M_f=(a+o(1))wH$. This establishes sharpness of the leading coefficient in the stated regime. The uniform positive exponential rate for all high-order prime-field subset sums remains open.

Independent finite tests checked the local reset and counting estimates over all 4,095 distinct nonempty pinned ideal languages, counted per length and orientation through six sites. They included 16,380 envelope and 42,906 conditional center-reset cases. At widths through fourteen, 119 explicit pinned examples had the predicted Fibonacci counts. These checks concern the path combinatorics used in the proof.
