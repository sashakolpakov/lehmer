# The prime-power collisions of two-site ordinary subset sums

Let $\alpha$ be a reciprocal nontorsion algebraic unit of degree $d$, $K=\mathbb Q(\alpha)$, $H=\log M(\alpha)$ and $\iota(\alpha)=\alpha^{-1}$. For $m\ge3$ take all $J=\binom m2$ two-element subsets $A$ of the positions from $0$ through $m-1$ and their ordinary sums $s_A=\sum_{i\in A}\alpha^i$. Choose a uniformly random unordered pair of different subsets $A,B$. At each nonzero prime ideal $v$ of the maximal order and each $a\ge1$, let $c(v,a)$ be the probability that $s_A=s_B\bmod v^a$. Define
```math
 \mathcal E_m=\frac1d\sum_v \log Nv\sum_{a\ge1} c(v,a).
```
These probabilities can be computed from the occupancies $b_u$ of the two-site sums in a finite quotient as $\sum_u b_u(b_u-1)/(J(J-1))$.

* At every width, put $V=2(m-2)/(m-1)$, $t=(J-1)/(2V)$, $D=(9m-7)/15$. Then
```math
 \mathcal E_m \le \frac{D H}{d}
  +\frac12-\frac12\log t
  +\frac{\sum_{h=0}^{J-1}\log h!}{J(J-1)}
 =\frac{D H}{d}+\tfrac12\log(2V)-\tfrac14+O(\log J/J).       \tag{1}
```
In particular, occupancies at any finite selection of prime-power quotients give a lower bound on $H$ by subtracting the full factorial expression at $H=0$ from their weighted sum and multiplying by $d/D$. For a fixed $m/d$, a fixed excess gives a degree-independent bound.

* Along any sequence with $d,m\to\infty$ and $mH/d\to0$,
```math
 \limsup \mathcal E_m\le c_4,\qquad
 c_4=\int_{\mathbb T^3}\log|1+x+y+z|\,d\mu
     =\frac{7\zeta(3)}{2\pi^2}=0.4262783988\ldots,                     \tag{2}
```
where $\mu$ is Haar probability. The normalized contribution from levels at which the equality holds both modulo $v^a$ **and** modulo $(\iota v)^a$ tends to zero. This includes every level at every prime inert or ramified over the fixed field of $\iota$.

* For Salem numbers under the same hypotheses, with $mH\to\infty$, the limit in (2) exists and equals $c_4$. Thus the full mass $c_4+o(1)$ comes from split prime ideals at levels where the ordinary equality holds on just one side of the reciprocal pair. The conclusion applies to every hypothetical sequence of Salem numbers tending to one at widths $m\asymp d$, since $dH\to\infty$ by Dobrowolski's bound. It also applies unconditionally at $m=\lfloor\sqrt d\rfloor$ to known Salem sequences of increasing degree whose $H$ stays between two positive constants. [Smyth's integral in the short-walk literature](https://academic.oup.com/qjmath/article/76/4/1315/8328885) · [Dobrowolski's bound](https://doi.org/10.4064/aa-34-4-391-401) · [An explicit bounded Salem sequence above two](../../solved-conjectures/research/lehmer-mahler-measure/all-prime-common-factor-bounds-for-sparse-tests-on-bounded-salem-polynomials.md)

For reciprocal units in **every** signature the full limit and the split-prime conclusions hold when $m\ge c d$, $mH/d\to0$ and $d,m\to\infty$. In this regime the principal ideals of the ordinary four-term differences have multiplicative rank at least $(1-o(1))m$. Those of their norm-one ratios have rank at least $(1/2-o(1))m$. The individual norms concentrate at $\exp((c_4+o(1))d)$ in the precise sense of (6).

## An integer Vandermonde product

All $s_A$ are distinct in $K$. A collision sharing one site would give equal powers. In a disjoint collision, give the four powers the signs of the difference, obtaining $u_1,\ldots,u_4$. If their sum vanishes, its image under $\iota$ shows $\sum_i u_i^{-1}=0$ as well. The first and third elementary symmetric functions vanish, so $\prod_i(T-u_i)$ is even. Opposite pairs of signed powers at distinct exponents would force torsion.

For each $A,B$ strip the initial monomial from their polynomial difference and take the product of these normalized differences over the $N=\binom J2$ pairs. Call this integer polynomial $G$. Stripping a power of the unit leaves every finite valuation unchanged. The product formula gives the exact identity $\mathcal E_m=\log|N_{K/\mathbb Q}G(\alpha)|/(dN)$. Its degree divided by $N$ is $D$. Indeed the probability of a shared site is $4/(m+1)$. Given this event the two remaining exponents are a uniform pair with mean range $(m+1)/3$. Otherwise the four exponents are a uniform four-subset with mean range $3(m+1)/5$. The formula for the expected range follows by symmetry of the gaps before, between and after a uniform subset.

For $|z|=1$, put $w_A=\sum_{i\in A}z^i$ and let $\bar w$ denote their average. Sampling two terms without replacement shows that the average of $|w_A-\bar w|^2$ is at most $V$, because the variance of an individual unit complex number is at most one. The absolute value $|G(z)|$ equals the Vandermonde on the $w_A$. In its matrix replace each entry of degree $h$ by $(w_A-\bar w)^h t^{h/2}/\sqrt{h!}$. The squared norm of each new row is at most $\exp(t|w_A-\bar w|^2)$. After Hadamard's inequality, undo the column scalings and divide the log bound by $N$. This gives the three constant terms in (1). The final estimate follows by summing Stirling's formula. The maximum modulus principle for $G$ and its reversal bounds $|G(z)|$ by the circle maximum times $\max(1,|z|)^{ND}$. Multiplication over embeddings proves (1). At $m=3$ all pairs share a site and the same formulas hold directly.

## The upper limit and the split primes

Consider a random conjugate $z$ of $\alpha$. Its argument becomes uniformly distributed on the circle by Bilu's theorem, since the absolute height $H/d$ tends to zero and the conjugate sets have unbounded degree. For every fixed nonzero integer $k$, the geometric sum $m^{-1}\sum_{i<m}(z/|z|)^{ki}$ tends to zero in probability. Outside a fixed neighborhood of the $`|k|`$th roots it is $O_k(1/m)$ with a neighborhood-dependent constant. The limiting probability of that neighborhood can be taken arbitrarily small. Consequently four distinct uniform exponents give asymptotically four independent uniform phases, in distribution over conjugates and exponents. One can first sample with replacement, use the geometric sums to test each nonconstant Fourier character, and then discard the $O(1/m)$ repeated indices. The argument also applies to any fixed number of sites. [Bilu's equidistribution theorem](https://people.math.harvard.edu/~demarco/Math295/Bilu_equidistribution.pdf)

The expected value of $m|\log|z||$ is $2mH/d=o(1)$. On the complement of an event of probability $o(1)$, the normalized values $z^i/\max(1,|z|)^{m-1}$ for $i<m$ differ from their phases by $o(1)$, uniformly in $i$. For a difference $F$ of two disjoint two-site words, apply the preceding convergence with the continuous truncated logarithm $\max(\log|F|,-L)$ to these normalized values. It is bounded above by $\log4$. Restoring the factor costs at most $mH/d$ on average. A shared site contributes at most $\log 2 +mH/d$ averaged over all conjugates conditionally on that event, and its probability tends to zero. Letting $L\to\infty$ gives (2).

The same argument with two uniform distinct sites gives
```math
 \mathbb E_{i\ne j}\ d^{-1}\log |N_{K/\mathbb Q}(1\pm\alpha^{i-j})|=o(1).       \tag{3}
```
The means are nonnegative because the norms are nonzero integers, and both Haar logarithmic integrals are zero by Jensen's formula. Multiplication by an integral unit removes a negative exponent without changing its norm. The marginals of site pairs chosen among four distinct sites are uniform.

On four disjoint sites let $F(\alpha)=\sum_i u_i$ be the signed difference as above. The exact identity
```math
 (u_1+u_2)(u_1+u_3)(u_1+u_4)
    =u_1^2 F(\alpha)+(u_1u_2u_3u_4)\,\iota F(\alpha)                  \tag{4}
```
shows that the minimum of the two corresponding valuations is bounded by the valuation of the product on the left. Each factor is a binomial as in (3) times a unit. Averaging proves that the simultaneous contribution from $v$ and $\iota v$ tends to zero over **all** primes and precisions. A shared-site difference is itself a binomial and obeys (3). There is also negligible mass on levels where the reduced unit has order at most any fixed integer $R$. Indeed the sum of $\log Nv$ over these levels is at most $\sum_{j\le R}\log|N(1-\alpha^j)|=o_R(d)$ by the same argument with a fixed exponent $j$, using angular equidistribution.

## How many prime ideals must carry the mass?

The counts satisfy $c(v,a)=c(\iota v,a)$ exactly. Reversing the $m$ sites sends $F(\alpha)$ to $\alpha^{m-1}\iota F(\alpha)$ and preserves the sampling law. Thus the two directions at any split pair are equally frequent over all inputs, even when their simultaneous contribution for the same inputs tends to zero.

Let $r_{v,a}$ be the multiplicative order of $\alpha\bmod v^a$. The total normalized contribution on levels with $r_{v,a}\le m$ is $o(1)$. Indeed on a disjoint four-site input, reveal three of the four ordered exponents. The fourth is uniform among the remaining $m-3$ sites. At a given level the congruence either has no solution or prescribes a single residue class modulo $r_{v,a}$. When $r_{v,a}\le m$ its conditional probability is at most $C/r_{v,a}$ for large $m$. Two distinct uniform positions on $4m$ sites have a difference divisible by $r_{v,a}$ with probability at least $c/r_{v,a}$: each position has at least $\lfloor4m/r_{v,a}\rfloor-1$ other members of its class. The weighted sum of these latter probabilities is the normalized mean log norm of a binomial over the wider window and tends to zero by (3). The entire shared-site contribution is already $o(1)$.

At levels with $r_{v,a}>m$ at most one choice of the fourth exponent works. No positive contribution is possible when $a\log Nv > d\log4+mH$, by the elementary bound on the nonzero norm. Therefore every chosen list of $L$ prime ideals, even one depending on the source, captures at most
```math
               o(1)+\frac{L}{m-3}\left(\log4+\frac{mH}{d}\right).        \tag{5}
```
Whenever the matching lower limit holds, at least $(c_4/\log4-o(1))m=(0.3074948\ldots-o(1))m$ distinct prime ideals carry some high-order one-sided collision. This counts the two distinct ideals at a split trace prime separately.

At $m\asymp d$ and $H\to0$ one may first remove all split ideals of norm at most $C\sqrt{d\log d}$ for any fixed $C$. Their number is $o(d)$ by the pooled small trace-prime criterion (each split ideal has the norm of its prime below). The mass also escapes **all** rational primes up to any $B=o(\log d)$, including the higher levels at their large residue-degree ideals. Indeed each remaining place above $p\le B$ has residue degree at least $(\log d)/(2\log p)$ for large $d$, upon removing the preceding small norm range with $C=1$. The number of such places is at most $2d\sum_{p\le B}\log p/\log d=O(dB/\log d)=o(d)$. Apply (5) and the previous bound on the simultaneous levels. [Small trace-prime criterion, (1)](../../solved-conjectures/research/lehmer-mahler-measure/a-mahler-lower-bound-from-pooled-signed-residue-orders.md)

## The matching lower limit for Salem numbers

First take a uniform conjugate on the unit circle. On these $d-2$ embeddings and a uniform pair of distinct sites, each $B=\log|1\pm z^{i-j}|$ has uniformly integrable negative part along the sequence. To prove it, the sum of the two real-embedding logs for one binomial is at most $2\log2 +mH$ after using the positive difference of exponents. Its full log norm is nonnegative. The lower limit of the compact-coordinate mean of $B$ is therefore at least zero. For fixed $L$, the mean of $\max(B,-L)$ converges to the corresponding Haar integral by the geometric-sum argument. These truncated Haar means decrease to zero. Subtraction bounds the expected tail $(-L-B)_+$ by a quantity tending to zero as $L\to\infty$, which gives uniform integrability.

For four disjoint sites on the circle $|\iota F(z)|=|F(z)|$. Identity (4) gives $\log|F(z)|\ge-\log2+\sum_{j=2}^4\log|u_1+u_j|$. The negative parts of the three binomial logs are uniformly integrable by the preceding paragraph; so is their finite sum. The upper bound is $\log4$. Removing the logarithm cutoff now shows that the compact-coordinate mean of the four-term log converges to $c_4$.

Write $\lambda>1$ and $\lambda^{-1}$ for the real pair and order the four distinct site indices. With probability $1-O((1+H^{-1})/m)=1-o(1)$ both extreme indices are separated from their nearest neighbor by more than $(\log6)/H$. At $\lambda$ the other terms then have combined modulus at most half the largest, and the corresponding assertion holds at $\lambda^{-1}$ with the smallest index dominant. Thus the sum of the two logarithms at these embeddings is at least $-2\log2$ on that event: the dominant terms have product $\lambda^{\max i-\min i}\ge1$. On every remaining pair the same sum is at least $-(d-2)\log4$ because the full norm has absolute value at least one and every compact value has modulus at most four. Its upper bound is $mH+2\log4$ for every pair. After division by $d$, the real contribution tends to zero. Shared-site pairs have probability $O(1/m)$ and conditional normalized log norm $o(1)$ by (3). This finishes the matching lower bound.

These estimates also describe individual random differences. Take two uniform compact embeddings independently. Their angles tend jointly to Haar probability on $\mathbb T^2$ by product equidistribution. For each fixed nonzero character $(k,l)$ the probability that the product of their phases raised to $k,l$ lies within a fixed arc of one tends to the Haar measure of that arc. The geometric sums outside the arc decay as $m\to\infty$. Therefore, under uniform common site choices, the four phases at one embedding and the four at the other converge jointly to independent Haar phases, by the Fourier test and removal of repeated sites. For the bounded truncated log of a random four-site difference, its mean over compact embeddings then has variance tending to zero: the second moment is exactly the expectation of the product at those two sampled embeddings. Uniform integrability restores the untruncated mean in $L^1$ by the preceding bounds, and the real pair has vanishing $L^1$ contribution after division by $d$. It follows that
```math
             d^{-1}\log |N_{K/\mathbb Q}(s_A-s_B)|
                    \longrightarrow c_4\quad\hbox{in }L^1.              \tag{6}
```
Markov's inequality applies to each discarded nonnegative component. Hence for a proportion tending to one of the sampled differences the normalized log norm from high-order levels at split prime ideals, counted only when the inverse-side equality fails and omitting any source-dependent list of $o(m)$ prime ideals fixed before choosing the sites, lies within any prescribed positive tolerance of $c_4$.

## Every signature at widths comparable to the degree

The same limiting arithmetic law holds for every reciprocal signature when $m\ge c d$ for any fixed $c>0$. More generally, let $\alpha$ be any nontorsion algebraic unit, choose $s\ge2$ fixed signs $\varepsilon_j$, and draw $s$ distinct indices uniformly in $[0,m)$. Set $F(\alpha)=\sum_{j=1}^s\varepsilon_j\alpha^{i_j}$. Along any sequence with $d,m\to\infty$, $mH/d\to0$ and $m\ge c d$ for fixed $c>0$,
```math
  \frac1d\log |N_{K/\mathbb Q} F(\alpha)|
  \ \longrightarrow\ c_s=\int_{\mathbb T^{s-1}}
        \log\left|1+\sum_{j=1}^{s-1}x_j\right|\,d\mu
  \qquad\text{in }L^1.                                                  \tag{7}
```
Set the left side to zero when $F(\alpha)=0$. This convention affects probability at most $1/(m-s+1)$ since the last site is determined if it exists. The limit covers every hypothetical sequence $H\to0$ at, for example, $m=\lfloor d/\sqrt H\rfloor$. For $s=4$ with two signs of either kind the split-prime and spread conclusions (3)–(6) hold at those widths for every reciprocal unit.

Here is a bound on the singular logarithms which does not require an embedding to lie exactly on the unit circle. For a conjugate $z$ let $b_z=z$ if $|z|\le1$ and $b_z=z^{-1}$ otherwise. For $r$ uniform on $1,\ldots,m$, the variables $\log^-|1-b_z^r|$ are uniformly integrable in the joint law of $r$ and $z$ along the given sequence, also without $d=o(m)$. Indeed,
```math
 \frac1d\sum_z\log|1-b_z^r|
     =\frac1d\log|N(1-\alpha^r)|-\frac{rH}{d}\ge-\frac{mH}{d}.
```
The phase geometric-sum test and $m|\log|z||\to0$ in mean show convergence of each fixed truncated logarithm to its Haar mean (reflection preserves the modulus on the circle). The positive parts are bounded by $\log2$. The truncated Haar means decrease to zero. Subtraction gives the required tail estimate, as for the binomials above.

Reveal the first $s-1$ sites, and at each $z$ choose an allowed last exponent $j_0(z)$ whose power minimizes the distance to the target $-\varepsilon_s\sum_{h<s}\varepsilon_h z^{i_h}$. Break ties by the least index. All but at most $d$ of the allowed choices of the last exponent avoid every one of these nearest powers. For an allowed $j\ne j_0(z)$ the triangle inequality gives
```math
 \frac{|F(z)|}{\max(1,|z|)^m}
     \ge \frac12\, e^{-m|\log|z||}\,
                |1-b_z^{|j-j_0(z)|}|.
```
Conditional on the first sites and $z$, the positive integer $|j-j_0(z)|$ takes each value at most twice among the $m-s+1$ options. Thus the reflected-binomial tail bound applies with a bounded density factor even though the nearest index depends on the embedding. The mean of the radial loss is $2mH/d=o(1)$. These two bounds control the total negative tail from every embedding at which the last index is not the selected nearest exponent. When $d=o(m)$, avoiding the nearest choices everywhere costs only $o(1)$ of inputs.

At $m\ge c d$ only a vanishing fraction of embeddings can make a nearest choice dangerous. Fix $s\ge3$ and small $\eta>0$. For the revealed sites put $S_z=\sum_{h<s}\varepsilon_h(z/|z|)^{i_h}$. Call an embedding dangerous if $m|\log|z||>\eta$ or if $\big||S_z|-1\big|\le 4s\eta$. At every other embedding the normalized last power has modulus within $2\eta$ of one and the normalized prefix sum is within $2(s-1)\eta$ of $S_z$. Hence the modulus of the normalized full sum exceeds $\eta$ at all choices of the last site there. The expected proportion of dangerous embeddings has upper limit at most the probability that a sum of $s-1$ independent unit Haar phases has modulus within $4s\eta$ of one (one may enlarge the closed interval slightly). This probability tends to zero as $\eta\downarrow0$. Indeed a sum of at least two independent Haar phases has no atom of its modulus at one: condition on all but the final phase, noting that the fixed partial sum is nonzero almost surely.

Averaging over the prefix, the probability of choosing a nearest exponent at any dangerous embedding is therefore bounded in the upper limit by $c^{-1}o_{\eta\downarrow0}(1)$. This event can be set aside without a logarithmic loss. For every word the normalized full log norm lies between zero and $\log s+mH/d$ with the convention stated above. On the complementary inputs choose a truncation $L>\log(1/\eta)$. The non-dangerous embeddings have no tail. At the dangerous embeddings the uniformly controlled non-nearest binomial tails bound the mean truncation error on these inputs, without conditioning the original binomial tail estimate on success. More explicitly, the bound for $(-L-\log(|F(z)|/\max(1,|z|)^m))_+$ follows by splitting $L$ between the radial loss and the reflected-binomial loss; the radial part costs $o(1)$ and the other tail is bounded by a constant multiple of the uniform-binomial tail.

For fixed $L$ the average over embeddings of the truncated normalized logs converges in $L^1$ to the Haar truncated integral, by the same two-embedding variance argument as above. On the event retained this compares the full log norm to that integral, with the tail error just proved and a normalization cost $mH/d$. On the discarded event compare the bounded full log norm directly to the fixed target $c_s$. First take the sequence limit at fixed $\eta,L$, then $L\to\infty$, and then $\eta\downarrow0$. This proves (7) at every stated width. The limiting negative tail is integrable by integration on the final circle variable or Jensen's formula. For $s=2$ the normalized binomial log norm is nonnegative with mean tending to $c_2=0$ by (3), which proves the same conclusion directly.

## Multiplicatively independent ordinary differences

For each fixed $s\ge3$ under the hypotheses of (7), the principal ideals generated by the nonzero signed $s$-site values contain a multiplicatively independent family of size at least $(1-o(1))m$. Thus their multiplicative independence already holds modulo every unit of $K$. For $s=4$ with signs $+,+,-,-$ on a reciprocal unit, the norm-one ratios $F(\alpha)/F(\alpha^{-1})$ generate rank at least $(1/2-o(1))m$ even after taking principal ideals. Here $F$ is always the difference of two **ordinary** two-site sums. These bounds provide exclusions in terms of the actual multiplicative relations among those sums. For the reciprocal four-site experiment these conclusions also hold at smaller widths if the number of off-circle embeddings is $o(m)$ and $mH/d\to0$. Indeed the uniformly integrable reflected-binomial tails just proved control every compact embedding directly by (4), with its weight $1/d$ in the whole conjugate set. Only the off-circle embeddings require nearest choices, whose total exclusion probability is $o(1)$. Thus the Salem version for arbitrary $m\to\infty$ also dispenses with the auxiliary condition $mH\to\infty$.

To see this, form the nonnegative vectors $`X(F)_v=d^{-1}\log(Nv)\,v(F(\alpha))`$ on the finite union of primes dividing the nonzero sampled elements; set $X=0$ at an exact zero. Their $\ell^1$ norms converge to $c_s$ in $L^1$. Moreover $c_s>0$ for $s\ge3$: Jensen's formula in the last variable gives the expectation of $\log^+|\sum_{i<s} Z_i|$ for independent unit phases $Z_i$, which is positive where those phases approximately align. The total expected contribution from levels of order at most $m$ is $o(1)$ as before, conditioning on all but one site and comparing with binomials on $4m$ sites. This remains true with $m$ replaced by any fixed multiple of $m$, on using a correspondingly larger comparison window. At higher levels a given coordinate contributes on at most $1/(m-s+1)$ of inputs, since the first level of order exceeding $m$ specifies at most one last exponent. An exact zero was assigned the zero vector and can only reduce this probability.

Normalize each nonzero vector to unit $\ell^1$ norm and keep zero vectors zero. Since the unnormalized norm tends to $c_s>0$ and the low-order mass tends to zero in probability, the expected fraction of normalized mass on high-order levels tends to one. If the span of the original vectors has dimension $r$, set $`b_v=\sup_{0\ne x\in\mathop{\mathrm{span}} X}|x_v|/\|x\|_1`$. Then $\sum_v b_v\le r$. Indeed choose $r$ vectors from the unit ball maximizing the absolute determinant in any fixed linear coordinates on the span. Every unit-ball vector has each coefficient in this basis bounded by one by column replacement. Thus $b_v$ is bounded by the sum of the absolute values of the basis entries at $v$; summing costs at most $r$. Each normalized high-order coordinate is bounded by $b_v$ on its event of probability at most $1/(m-s+1)$. Hence $1-o(1)\le r/(m-s+1)$. The real rank of the weighted vectors agrees with the rational rank of their integer valuation vectors, since all coordinate weights are fixed and nonzero. This proves the first assertion.

For the ratio take one coordinate per split pair $v,\iota v$, with signed entry $X_v-X_{\iota v}$. Fixed primes give zero. The new $\ell^1$ norm equals the old norm minus the contribution at fixed places and twice the smaller entry at every split pair. The expected loss tends to zero by (4), so the norm again converges in $L^1$ to $c_4$. Orders at corresponding levels of $v,\iota v$ agree because $\iota(\alpha)=\alpha^{-1}$. The low-order part of the absolute difference is bounded by the two original low-order masses. For there to be any high-order part, at least one of the two ideals must pass its first level of order exceeding $m$. This costs at most $2/(m-3)$ per split pair. The same sensitivity estimate gives rank at least $(1/2-o(1))m$. The represented element $F(\alpha)/F(\alpha^{-1})$ has relative norm one by construction.

A torsion comparison realizes the same local law at linear widths. Let $q$ run over primorials, let $\alpha$ be a primitive $`q`$th root of unity, $d=\varphi(q)$ and $m\asymp d$. Here $q/d\to\infty$, and eventually $q>8m$. None of the binomials used in the $4m$-site comparison vanish. No disjoint four-site difference vanishes either: the even-polynomial argument would give a pair of equal or opposite powers at differences less than $q/2$. The compact-coordinate equidistribution and nonzero integer binomial norm arguments, now with $H=0$, apply directly to every embedding. They give (6), negligible simultaneous reciprocal mass, and the same lower bound of $(c_4/\log4-o(1))m$ split ideals with high-order collisions. The proof of negligible mass at small trace primes used a nontorsion height theorem and is not asserted for this comparison.

For an exact finite example let $\alpha^2-3\alpha+1=0$ and take $m=5$. The two sums on $`\{0,4\}`$ and $`\{2,3\}`$ differ by $10\alpha-3$, of norm $19$. The two reductions modulo $19$ are $6$ and $16$. Their differences are $0$ and $5$ respectively, so this pair contributes at exactly one prime ideal and only at its first power.

A uniform lower bound for $H$ would follow by forcing a positive excess over (2) at $m\asymp d$. The limit for Salem numbers identifies the required amount and the splitting type of the prime-power collisions. These estimates alone leave their frequency compatible with $H\to0$.
