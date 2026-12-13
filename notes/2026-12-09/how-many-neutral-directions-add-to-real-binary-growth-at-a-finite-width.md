# How many neutral directions add to real binary growth at a finite width

Let $S_n(x)$ consist of the values of all polynomials of degree less than $n$ with coefficients zero or one at $x$. Suppose the real algebraic number $1<\beta\le\sqrt 2$ has $r\ge1$ distinct nonreal conjugate pairs on the unit circle. Select one angle $\theta_l$ in radians from each of these pairs. More pairs can be present. Set $H=\ln\beta$, $k=\lfloor\ln(2)/H\rfloor$, and choose any residue class $A$ modulo $k$ among the sites $0,\ldots,n-1$. Put $m=|A|$, $B=\{0,\ldots,n-1\}\setminus A$ and
$$
 v_j=(\cos(j\theta_l),\sin(j\theta_l))_{l=1}^r,\qquad
 G_B=\sum_{j\in B}v_jv_j^{\mathsf T}.
$$

For every $1\le s\le 2r$, let $\lambda_s$ be the $s$th largest eigenvalue of $G_B$. With absolute constants $c_0,c_1>0$,
$$
 |S_n(\beta)|\ \ge\ c_0\beta^n
 \max\left\{1,\left(\frac{c_1\lambda_s\sqrt{s}}{r(\sqrt m+\sqrt s)}\right)^s\right\}.                 \tag{1}
$$
The constants are independent of the degree and the angles. The estimate applies even when other conjugates are arbitrarily close together. It uses the original zero-one digits at the original width.

## Accounting for the expanding real coordinate

Write $\gamma=\beta^k$, so $\sqrt2\le\gamma\le2$ and $\gamma^m\ge\beta^n/2$. There is a set of at least $c\gamma^m$ words on $A$ with distinct real sums whose vectors $\sum_{j\in A}b_jv_j$ lie in one Euclidean ball of radius $C\sqrt{mr}$. The center can depend on the angles and on $A$.

To prove this claim, use greedy digits for $T_\gamma x=\gamma x-\lfloor\gamma x\rfloor$ on $[0,1)$. Each word of length $m$ occupies an interval of length at most $\gamma^{-m}$. Its left endpoint is $\sum_{i=1}^m b_i\gamma^{-i}$, since replacing the final remainder by zero and applying the same inverse branches preserves every earlier digit. Positive-length greedy cylinders therefore have distinct left endpoints. Reading the digits in reverse order on $A$ multiplies these left endpoints by the same nonzero real scalar. For $m=0$ take the empty word. [Parry, On the β-expansions of real numbers](https://doi.org/10.1007/BF02020954)

Here are uniform probability estimates for these digits. For $\gamma<2$, start at $s_0=1$ and put $d_i=\lfloor\gamma s_{i-1}\rfloor$, $s_i=\gamma s_{i-1}-d_i$. If the remainder is zero use trailing zeros. A fresh uniform $x$ first departs from the digits of one on a block $d_1\ldots d_{j-1}0$ with $d_j=1$. Its probability is $p_j=d_j\gamma^{-j}$. Each such interval maps linearly onto $[0,1)$, so successive blocks are independent. These probabilities sum to one by the expansion of one. At $\gamma=2$ use all $d_i=1$, $s_i=1$, or use the independent fair digits directly.

Write $J$ for the block length and $\mu=\mathbb EJ$. In the stationary renewal process the probability of being $a$ places past the start of the current block is $\Pr(J>a)/\mu=\gamma^{-a}s_a/\mu$. Given this age, the current real coordinate is uniform on $[0,s_a)$ by applying the $a$ affine branches to the surviving part of the initial interval. Zero-mass ages can be omitted. Consequently its stationary density is at most $\mu^{-1}\sum_{a\ge0}\gamma^{-a}\le(1-1/\sqrt2)^{-1}$. Every $m$-digit word thus has stationary probability at most $C\gamma^{-m}$.

The stationary digit covariances satisfy $|\operatorname{Cov}(b_i,b_{i+h})|\le C e^{-c h}$ uniformly. For details let $P(z)=\sum_{j\ge1}p_j z^j$. The class of probability laws with $p_1\ge1/2$ and $p_j\le2^{-j/2}$ is compact in the topology of uniform convergence on any fixed disk of radius less than $\sqrt2$. The analytic function $F(z)=(1-P(z))/(1-z)$ is nonzero everywhere on the closed unit disk. Inside use $|P(z)|<1$, on the circle equality $P(z)=1$ forces $z=1$ by $p_1>0$, and $F(1)=\mu\ge1$. Compactness and the geometric tails bound $|F|$ away from zero on $|z|\le1+\epsilon$ for some absolute $\epsilon>0$. Subtracting $1/(\mu(1-z))$ from $1/(1-P(z))$ and applying Cauchy's bound shows that the probability $u_t$ of a renewal at time $t$ from a fresh start satisfies $u_t=\mu^{-1}+O(e^{-ct})$.

Let $g_a$ be the expected digit at offset $a$ in the first block, counted as zero unless $J>a$. Its absolute value has a uniform geometric bound. The mean digit at time $t$ from a fresh start is $\sum_{a=0}^t u_{t-a}g_a$, hence it approaches the stationary mean $\mu^{-1}\sum_a g_a$ exponentially. In the stationary process the wait to the next strictly later renewal has a uniform exponential tail by size biasing the block containing time zero. Conditional on that block and the age, the process regenerates at its end. Splitting according to whether that end is later than $h/2$ gives the asserted covariance estimate. It follows that the expected squared distance of the vector sum from its mean is at most $Cmr$, since $|v_i\cdot v_j|\le r$. A ball of radius $C'\sqrt{mr}$ captures at least half the mass. The cylinder probability bound gives the claimed number of distinct real sums.

## Packing the remaining binary choices

Project the vectors for $B$ onto the top $s$ eigendirections of $G_B$, obtaining columns $w_j$ of norm at most $\sqrt r$. If $\lambda_s=0$, the real coordinate alone proves (1). Otherwise the zonotope $Z=\sum_{j\in B}[0,w_j]$ has $s$-volume $\sum_{|I|=s}|\det w_I|$. This formula follows by adding one segment at a time, increasing volume by its length times the perpendicular projected volume. By Hadamard each determinant has modulus at most $r^{s/2}$, while Cauchy–Binet gives
$$
 \sum_{|I|=s}(\det w_I)^2
 =\det\!\left(\sum_{j\in B}w_jw_j^{\mathsf T}\right)
 \ge\lambda_s^s .
$$
Every point of $Z$ has a representation with at most $s$ fractional coefficients, by taking an extreme point of its fiber in the cube. Independently rounding those coefficients with their original expectations gives expected squared error at most $sr/4$. Hence each point is within $\sqrt{sr}/2$ of an ordinary binary sum on $B$.

Choose a maximal set of these projected sums mutually more than $2R$ apart, where $R=C'\sqrt{mr}$ is the radius above. Balls about this set of radius $2R+\sqrt{sr}/2$ cover $Z$. Since the volume of the unit $s$-ball is at most $(C/\sqrt{s})^s$, the number chosen is at least the powered factor in (1), and at least one. For each projected sum fix one representing word on $B$. Distinct chosen sums have disjoint translates of the projected $A$-ball. Within one translate, the real sums distinguish the chosen words on $A$. Equality at $\beta$ would imply equality at every one of its selected conjugates, proving (1). The same determinant calculation permits replacing $\lambda_s$ in (1) by the geometric mean of the top $s$ eigenvalues.

## How many angular directions survive at the observed resolution

Let $u=2r$. Suppose the $u$ frequencies $\pm\theta_l/(2\pi)$ have pairwise circular distance at least $\Delta$, with $n\Delta\ge C$. Then one may choose $A$ so that $G_B$ has at least $s=u-\lfloor2u/k\rfloor$ eigenvalues at least $cn$. In particular, $s\ge u/3$ for $k\ge3$. When $k=2$ one can also retain at least $u/3$ directions by adjusting the absolute eigenvalue threshold.

Indeed the Gram matrix $G$ on all sites satisfies $G\succeq cn I$. To see this take $L=\lfloor(n+1)/2\rfloor$ and triangular weights $1-|j-(L-1)|/L$ for $0\le j\le2L-2$. Their Fourier transform has diagonal $L$ and modulus at most $1/(4L\|x\|^2)$ at frequency difference $x$. By circular separation the off-diagonal absolute row sum is at most $C/(L\Delta^2)$. Choose the absolute threshold large enough that this is at most $L/2$. Passing from the paired exponentials to cosines and sines divides the squared coefficient norm by two. The unweighted Gram dominates the weighted one. Among the $k$ residue classes choose one with $\operatorname{tr}(G^{-1/2}G_A G^{-1/2})\le u/k$. Since $0\preceq G^{-1/2}G_A G^{-1/2}\preceq I$, at most $\lfloor2u/k\rfloor$ eigenvalues exceed $1/2$. Congruence and the min-max principle give the claim for $G_B$. At $k=2$ discard the eigenvalues above $3/4$ instead, leaving at least $u-\lfloor 2u/3\rfloor$ directions with whitened eigenvalue at least $1/4$ in the complement. If the step-$k$ frequencies themselves are $C/\lfloor n/k\rfloor$ separated, the same triangular estimate on each unselected class gives $G_B\succeq cn I$ in all $u$ directions when $k\ge2$.

## An angular count using only degree and Mahler measure

Assume also that $\beta$ is an algebraic integer of degree $d$ and denote by $M$ the Mahler measure of its minimal polynomial. Among $r$ conjugates with angles in $(0,\pi)$, at least
$$
 c\frac{r^2}{r+[(d/2)\ln d+(d-1)\ln M]/\ln(n/(C_1d))}-C_2            \tag{2}
$$
pairs can be retained with their signed frequencies mutually separated by $C/n$ in turns, provided $n>C_1d$. Here $C$ is the fixed absolute threshold for the triangular estimate above and $C_1,C_2$ are absolute. In particular at $n\ge d^{1+\epsilon}$, a Salem polynomial with $1<\beta\le\sqrt 2$ supplies at least $c_\epsilon d$ such pairs for sufficiently large $d$.

Partition the positive semicircle, in turns, into bins of width $C/n$, shortening only the last bin. Let $K$ be the sum of $\binom{b}{2}$ over the bin occupancies $b$. In the full Vandermonde matrix of the conjugates replace the $b$ columns in each occupied bin by the successive Newton divided-difference columns of orders zero through $b-1$. Do the same for the disjoint reflected bins of conjugate roots. Their change of basis extracts from the original determinant the product of all within-bin differences from both semicircles. If the order is $j$, a row corresponding to the monomial $X^l$ is a complete homogeneous polynomial in $j+1$ unit nodes, of modulus at most $\binom{l}{j}\le d^j$. Its column norm is at most $\sqrt d\,d^j$. Each other column at root $z$ has norm at most $\sqrt d\max(1,|z|)^{d-1}$. The original determinant has modulus at least one because its square up to sign is the nonzero integer discriminant. Hadamard thus gives
$$
 1\le d^{d/2} M^{d-1}(2\pi C d/n)^{2K} .
$$
Cauchy–Schwarz gives at least $r^2/(r+2K)$ occupied bins. Drop a bounded number of end bins, and retain an index class modulo three containing at least a third of the remainder. The chosen frequencies and their negatives have the required separation. This proves (2). Apply (1) only to the retained pairs, so the dimension of the discarded coordinates does not enter its denominator.

There is also a bound at widths comparable to or smaller than the degree, where the denominator in (2) becomes ineffective. Suppose $r\ge c_3d$ and $\ln M$ is bounded. Then the number of selectable conjugate pairs at resolution $C/n$ is at least
$$
 c_4\,\frac{d}{1+d/n+\ln(2d)/\ln(2+n\ln(2d)/d)}-C_2 .              \tag{3}
$$
In particular for $n\asymp d$ there are $\gg d\ln\ln(3d)/\ln(2d)$ resolvable pairs. For $n\le d/\ln(2d)$ there are $\gg n$ once $n$ exceeds an absolute threshold depending on the stated constants. After discarding a suitable residue class of sites as above, a fixed fraction of the corresponding Gram eigenvalues are still $\gg n$.

Indeed the order-$j$ divided difference contributes at most $d^j/j!$. Thus the left side of $2K\ln(n/(2\pi Cd))\le (d/2)\ln d+(d-1)\ln M$ can be increased by $2\sum_b L(b)$, where $L(b)=\sum_{j<b}\ln(j!)$. Write $K_b=\binom b2$. Since $L(b)=\sum_{i=1}^{b-1}(b-i)\ln i$, the loss from replacing $\ln i$ by $\ln b$ is at most $b\ln(b^{b-1}/(b-1)!)\le b^2$. Hence $L(b)\ge K_b(\ln b-4)$ for $b\ge2$. Let $B_0$ be the number of occupied bins. When $K>0$, Jensen for $-\ln$ gives $\sum_b K_b\ln b\ge K\ln(2K/(r-B_0))$, since $\sum_b K_b/b=(r-B_0)/2$. Put $x=K/r$. For $x\ge1$ the determinant bound now implies $x\ln^+(nx/(C_5d))\ll\ln(2d)$. It follows that
$$
 x\ll 1+d/n+\ln(2d)/\ln(2+n\ln(2d)/d).
$$
For example, on writing $t=n\ln(2d)/d$ and $z=nx/(C_5d)$, the inequality $z\ln^+z\ll t$ gives $z\ll1+t/\ln(2+t)$ by substitution. Cauchy–Schwarz gives $B_0\ge r/(1+2x)$, and the same choice of separated bins proves (3). The estimate concerns angular information even at widths where degree alone already distinguishes all binary words.

## Transfer to a prime and the size of the remaining gap

Suppose there is a reduction homomorphism $\mathbb Z[\beta]\to\mathbb F_p$ taking $\beta$ to $y\ne0$. Call width $w$ faithful if reduction is injective on $S_w(\beta)$. For every $n=w+h$,
$$
 |S_n(y)|\ \ge\ |S_n(\beta)|/|S_h(\beta)|.                    \tag{4}
$$
Fix the algebraic endpoint of the last $h$ sites after removing their common power $\beta^w$. In each fiber of reduction this fixes the reduction of the first $w$ sites, hence their algebraic value by faithfulness. There are at most $|S_h(\beta)|$ choices, proving (4). At a faithful width (1) transfers intact. At the first failure at most a factor of two is lost. For the structure of that first fiber, see the [first extra equality](what-the-first-extra-prime-equality-costs-in-the-native-directions.md).

If the retained $s$ is comparable to $r$ and $\lambda_s\ge cn$, the term added to $nH$ in the logarithm is at least $s\ln^+(n/(C(\sqrt{r m}+r)))-O(1)$. Here $\ln^+(t)=\max(0,\ln t)$. This finite-width calculation can use any resolved subset of neutral angles of an algebraic source with one expanding positive real conjugate. The earlier [degree-uniform Salem count](../../solved-conjectures/research/lehmer-mahler-measure/a-degree-uniform-count-for-binary-sums-at-every-width-of-a-small-salem-number.md) gives a stronger large-width estimate using all the angles under its Salem hypotheses. When $H\to0$ and $r=o(n)$, even the natural scale $r\ln(en/r)$ is $o(n)$. The argument leaves the uniform positive exponent at logarithmic prime width open.

## A finite calculation at Lehmer's polynomial

For $P=X^{10}+X^9-X^7-X^6-X^5-X^4-X^3+X+1$, its real root $\beta>1$ has $k=4$ and four neutral pairs. At $p=5503$ the reduction $y=2741$ has order $5502$. Exact enumeration in the integral power basis gives 512 native and 512 prime endpoints at width nine. At width ten there are 1024 native endpoints and 974 prime endpoints. At the original width $\lfloor\log_2(5503)\rfloor=12$ these counts are 4018 and 3019. For reproducibility, begin both sets at zero and unite each set with its translate by the next power. At the real root perform the calculation in $\mathbb Z[X]/(P)$ using the monic relation to replace $X^{10}$. At width 12 both gcds of $|F(2)|$ and $|F(-2)|$ over the signed prime collisions equal one. This illustrates why the single [integer reading tests](how-fair-bits-fill-several-integer-folds-of-the-same-subset-sum.md) need to be supplemented. Compute each gcd by grouping the 4096 words by prime endpoint and subtracting a fixed reading in each group. For the order check the powers $y^{5502/q}$ for the prime divisors $q=2,3,7,131$.

Separately, using the four computed neutral angles and $A$ the multiples of four, the least eigenvalues of the eight-dimensional $G_B$ were approximately $17.425$, $89.181$ and $379.068$ at widths 64, 256 and 1024 respectively. These last values illustrate the angular input numerically. The counts and the argument for (1) use exact algebra.
