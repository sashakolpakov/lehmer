# When two consecutive periods recover an ordinary binary sum

Let $\alpha$ be a nontorsion algebraic unit, $R=\mathbb Z[\alpha]$, $d=[\mathbb Q(\alpha):\mathbb Q]$, $H=\ln M(\alpha)>0$ and $S_n=\{\sum_{i<n}e_i\alpha^i:e_i\in\{0,1\}\}$, with indices starting at zero. For $r\ge1$ observe each distinct endpoint in the two quotient rings modulo $\alpha^r-1$ and $\alpha^{r+1}-1$. Write $\pi_r$ for this joint observation and $w_r$ for the first word width where two distinct endpoints have the same joint observation.

For every fixed unit, $w_r/(2r)\to1$. For a fixed Salem number $1<\beta<\sqrt2$ of degree $d$ this has a logarithmic correction. On a set of periods of natural density one,

$$
 \lim_{r\to\infty}\frac{2r-w_r}{\ln r}=\frac{d-2}{\ln\beta}.
$$

A single period behaves quite differently. At width $n$, for each such Salem number and each fixed $K$, the fraction of distinct endpoints lying in classes of size at most $K$ modulo $\beta^n-1$ tends to zero.

## The exact index and a binary collision

Put $D_j=|N(\alpha^j-1)|$ and $Q_r=|\pi_r(R)|$. The two period ideals sum to $(\alpha-1)R$, since both generators are multiples of $\alpha-1$ and their combination $(\alpha^{r+1}-1)-\alpha(\alpha^r-1)$ equals $\alpha-1$. The index formula for the intersection of two finite-index subgroups gives

$$
 Q_r=D_rD_{r+1}/D_1.
$$

The kernel of $\pi_r$ is that intersection. The principal ideal of each nonzero element in the kernel has index divisible by $Q_r$. If $x,x'$ belong to the $k$-fold sumset $kS_n$ for $k\ge1$, their difference has coefficients of absolute value at most $k$ at the original $n$ sites. Multiplying its bounds over the $d$ embeddings gives the finite reconstruction test

$$
 Q_r>(kn)^d e^{(n-1)H}\quad\Longrightarrow\quad
 \pi_r\text{ is injective on }kS_n .
$$

In the opposite direction, the specific nonzero value at $\alpha$ of

$$
 (T^r-1)(1+T+\cdots+T^r)
   =\sum_{j=r+1}^{2r}T^j-\sum_{j=0}^{r-1}T^j
$$

lies in both ideals. It is a difference of binary words of width $2r+1$. Hence $w_r\le2r+1$ for every source and every $r$. At a prime-field multiplier $y$ of order greater than $r+1$, these two ordinary endpoints are also distinct, although the counts of their selected sites in every index class modulo $r$ and modulo $r+1$ agree. Either family of congruences on the index is an observation made before evaluating the word at $y$.

For fixed $\alpha$, $\ln D_j=jH+o_\alpha(j)$. This follows by factoring over the embeddings and applying Gel'fond's bound to the conjugates on the unit circle. The finite reconstruction test applies at $k=1$ for $n\le (2-\epsilon)r$ for every fixed $\epsilon>0$ and all large $r$. The displayed collision proves the matching limiting ratio. [Gel'fond's estimate in Silverman's account, Theorem 18](https://www.impan.pl/shop/en/publication/transaction/download/product/92070#page=18)

## What the two histograms lose in the prime field

This statement uses the ordinary multiplier $y\in\mathbb F_p^\times$ directly. For a binary word $b$ of width $n$ let $F(b)$ record its two lists of counts of selected sites in the index classes modulo $r$ and $r+1$. If $n\le2r$, the lists determine the entire word. Equal lists mean that the difference of the word polynomials is divisible in $\mathbb Q[T]$ by both $T^r-1$ and $T^{r+1}-1$. Their least common multiple has degree $2r$.

Suppose $\operatorname{ord}_p(y)>r+1$, and choose $k\ge1$ so that $2k-2<r$ and $2r+2k\le n$. Some single value of $F$ is then compatible with at least

$$
 |S_k(y^2)|\ \ge\ |S_n(y)|^{1/(2\lceil n/(2k)\rceil)}
$$

distinct ordinary prime-field endpoints. For $j=0,2,\ldots,2k-2$, use the disjoint sets of four sites $j+\{0,r,r+1,2r+1\}$. Choosing the outside pair or the inside pair gives exactly the same two histograms. Switching choices changes the endpoint by $y^j(y^r-1)(y^{r+1}-1)$. The common factor is nonzero, giving an affine copy of $S_k(y^2)$ in one observed class. To obtain the stated power of the original support, split the width into blocks of at most $2k$ sites and split each block at even and odd sites.

There is also a bound for a uniformly random binary word, expressed with Shannon entropy $\mathcal H$. Write $W_n(y)$ for its endpoint. Then

$$
 \mathcal H(W_n(y)\mid F)\ \ge\ \tfrac18\mathcal H(W_k(y^2))
 \ \ge\ \frac{\mathcal H(W_n(y))}{16\lceil n/(2k)\rceil}.
$$

Reveal all bits outside the four-site sets. On each set reveal the pattern, treating the outside-pair and inside-pair patterns as a single outcome. This information determines $F$. Independently on each set, with probability $1/8$ its orientation remains a fair bit. Conditional on everything revealed, the endpoint is a translate of a nonzero scalar times a sum of these surviving independent bits with weights $1,y^2,\ldots,y^{2(k-1)}$ on their selected indices. For any list of independent bits with fixed weights, the entropy gain from adding one bit to a partial sum is the mutual information of that bit with the new sum. Adding independent noise to the partial sum can only decrease this gain. Telescoping in index order, keeping each index independently with probability $1/8$ therefore retains at least $1/8$ of the full entropy in expectation. Conditioning only on $F$ retains at least this much. Splitting the width into blocks and parities as above gives the last inequality by subadditivity and by monotonicity under independent addition.

Under the same order hypothesis, whenever $r/n\to\theta\in(0,1/2)$, $k$ can be taken proportional to $n$. The two exact lists then leave a positive fraction, depending only on $\theta$, of the actual prime-field endpoint entropy undetermined. This is relative to the entropy present in the original word at $y$.

## The first collision for a fixed small Salem number

Let $\alpha=\beta$ with $1<\beta<\sqrt2$, set $u=d-2$, $H=\ln\beta$, and let $z_1,\ldots,z_{u/2}$ represent the neutral conjugate pairs. Write $V_n=\beta^n n^u$. The [fixed-source binary count](../../solved-conjectures/research/lehmer-mahler-measure/many-distinct-binary-sums-at-every-prime-reduction-of-a-salem-number-below-the-square-root-of-two.md) gives $|S_n|\asymp_\beta V_n$. A difference of two binary endpoints has absolute value $O_\beta(\beta^n)$ at the expanding embedding, $O_\beta(1)$ at the contracting one, and at most $n$ at each neutral embedding. Thus its absolute norm is at most $C_\beta V_n$.

For every ideal of index $Q$, reduction is therefore injective when $Q>C_\beta V_n$. There must be a collision when $Q<c_\beta V_n$, since there are then more than $Q$ distinct endpoints. In between, the two thresholds differ by a bounded number of sites since $V_{n+1}/V_n\ge\beta$. Applied to the joint ideal, this gives for large $r$

$$
 w_r=\frac{\ln Q_r-u\ln\ln Q_r}{H}+O_\beta(1).
$$

Indeed taking $n=(\ln Q_r-u\ln\ln Q_r)/H$ makes $\ln V_n=\ln Q_r+O_\beta(1)$, with integer rounding absorbed. Factoring the two norms then gives

$$
 w_r=2r-\frac{u}{H}\ln r
 +\frac1H\sum_{j=1}^{u/2}\ln\!\big(|1-z_j^r|^2|1-z_j^{r+1}|^2\big)
 +O_\beta(1).
$$

Here $\ln\ln Q_r=\ln r+O_\beta(1)$ by the fixed-source estimate. The phase sum is bounded above, so the logarithmic advance in collision time holds at every sufficiently large period. For each $\epsilon>0$ the periods with $|1-z_j^r|<r^{-\epsilon}$ have density zero by equidistribution of a single irrational rotation. The same holds for $r+1$. Taking all finitely many roots shows that the phase sum divided by $\ln r$ tends to zero in density. A countable diagonal choice gives the asserted density-one limit. No joint independence of the angles is needed.

For the single ideal of index $D_n\le 2^u\beta^n$, the endpoint fraction in classes of size at most $K$ is at most $KD_n/|S_n|=O_\beta(Kn^{-u})$. A separate published proof of qualitative decay follows from Feng's Theorem 1.4. The gaps between consecutive global binary sums tend to zero because $\beta^2$ has a conjugate on the unit circle and is not Pisot. All nonnegative binary sums below $\beta^n$ use only the first $n$ sites, so $|S_n|/\beta^n\to\infty$. [Feng, Theorem 1.4](https://doi.org/10.4171/JEMS/587)

For a $k$-fold sumset the same argument gives a finite threshold in the alphabet size. Uniformly in integers $k\ge1$ and $n\ge 2d$, there are constants depending only on $\beta$ such that

$$
 Q_r>C_\beta k^d V_n\ \Longrightarrow\ \pi_r\text{ is injective on } kS_n,
 \qquad
 \frac{\#\{x\in kS_n:x\text{ is alone in its joint residue}\}}{|kS_n|}
 \le \min\!\left(1,\frac{Q_r}{c_\beta k^d V_n}\right).
$$

The norm bound scales by $k^d$. For the size bound take coefficients $0,\ldots,k-1$ on the first $d$ powers and $0,k$ at all subsequent sites. Reduction modulo $kR$ recovers the first $d$ digits in the power basis, so these choices give $k^d|S_{n-d}|$ distinct endpoints. The fixed-source count and $n\ge2d$ give the lower bound.

## Varying the source at prime-field width

For bounded $H$ and $d\ln(2n)=o(nH)$ the joint test has a degree-uniform consequence. Fix $0<\epsilon<1/2$. For all but $o(n)$ integers $(1/2+\epsilon)n\le r\le n$, joint reduction is injective simultaneously on every $kS_n$ satisfying $d\ln k\le\epsilon nH$. To see this, let $L_j=jH+d\ln2-\ln D_j\ge0$. The [dyadic mean estimate (DA1)](../../solved-conjectures/research/lehmer-mahler-measure/degree-uniform-average-of-cyclic-resultants.md) gives $\sum_{n/2\le j\le n+1}L_j=O(nd(1+H))$ by covering with a bounded number of dyadic intervals. Thus outside $o(n)$ exceptions $L_r+L_{r+1}\le\epsilon nH/2$. Since $\ln D_1\le H+d\ln2$, the exact index exceeds the norm bound, including the $d\ln n$ cost.

If $y$ is a prime reduction of the specified unit and $(kn)^d e^{(n-1)H}<p$, two elements of $kS_n$ have equal values at $y$ precisely when they agree natively. In that case the same joint observation labels the actual finite-field endpoints via their unique native lifts. For fixed $k=1$, $H\to0$, and $n=\lfloor\log_2 p\rfloor$ in the displayed degree range this last norm condition holds. The joint quotient distinguishes endpoints whose number can still grow at a source-dependent exponential rate. A uniform positive rate for the original $S_n(y)$ remains open.

Direct enumeration checked the histogram support and Shannon inequalities in 3,400 admissible prime, multiplier, width, period and block-length combinations with odd primes through 31 and widths through 12. Exact enumeration in four algebraic orders also checked the displayed native collision at all periods 1 through 8 and the joint index upper bound in 224 width and period combinations.
