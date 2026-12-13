# The eigenvalue distribution for one choice from each random pair

Take an even width $n$, a prime $p$, and the list $a_j=x^j$ for $0\le j<n$. Draw a uniform perfect matching of the positions. Independently choose one endpoint of each edge with probabilities $q,1-q$, using increasing index to order each pair. Subtract two independent sums from the **same** matching, then average the resulting convolution operator over matchings. At the additive character $\xi$, denote its eigenvalue by $A_t(\xi)$, with $t=2q(1-q)$. The return probability of this operator satisfies $K_n(x)^{-1}\le p^{-1}\sum_\xi A_t(\xi)$, by Cauchy-Schwarz at each matching. Here $K_n$ counts the ordinary unrestricted binary sums.

For every sequence with $n\to\infty$, $n=O(\ln p)$ and $\mathrm{ord}_p(x)>2n$, the fair case $t=1/2$ has the following limiting eigenvalue counts. For every fixed $y\ge 2/3$,
```math
  \frac1p\#\{\xi:2^{n/2}A_{1/2}(\xi)>y\}
                       \longrightarrow \left(\frac{2}{3y}\right)^3.       \tag{1}
```
In particular all these multipliers have the same limiting proportion in each fixed rescaled annulus. Nevertheless the normalized first moment is exactly one for the base $2$ at the natural even width, and grows exponentially at large reductions of Lehmer's Salem number at that width. The difference comes from eigenvalues leaving every fixed annulus. Below we give a finite bound on their number in terms of a single exponential sum. The required uniform control of the exceptional characters remains open.

## An integral in three real dimensions

Write $z_j=e^{2\pi i\xi a_j/p}$, $m=n^{-1}\sum z_j$, and $`v_j=(\sqrt{1-t},\sqrt t\,\Re z_j,\sqrt t\,\Im z_j)`$. The matching contributes the product of $v_i\cdot v_j=1-t+t\Re(z_i\bar z_j)$ over its edges. For uniform probability measure $\sigma$ on the unit sphere in $\mathbb R^3$ the Gaussian product-moment formula gives, exactly,
```math
                A_t=(n+1)\int_{S^2}\prod_j (v_j\cdot y)\,d\sigma(y).
                                                                         \tag{2}
```
Indeed the Gaussian integral of the product sums the edge products over all $(n-1)!!$ matchings. The $`n`$th radial moment in three dimensions is $(n+1)!!$, and radial and angular variables are independent. [Isserlis's product-moment formula](https://doi.org/10.1093/biomet/12.1-2.134)

All pairwise scalar products are nonnegative, including at $t=1/2$. Consequently $`\|\sum \epsilon_jv_j\|\le\|\sum v_j\|`$ for any choices of signs. By arithmetic-geometric mean, $`\prod|v_j\cdot y|^{1/n}\le n^{-1}\sum |v_j\cdot y|\le\|n^{-1}\sum v_j\|`$. Here the product on the left means the geometric mean of the $n$ absolute factors. In particular the following upper bound also holds for every other list of sites and every frequency:
```math
             A_t\le(n+1)[1-t(1-|m|^2)]^{n/2}.                         \tag{3}
```
For $0<t<1/2$ there is a lower bound $A_t\ge (1-2t)^{n^2(1-|m|^2)/(4(n-1))}$. Apply Jensen to the matching average of the log product. The chord of $\ln(1-tu)$ on $0\le u\le 2$ lies below it, and each possible edge occurs with probability $1/(n-1)$.

## Resolving an individual eigenvalue

For fixed $0<t<1/2$, maximize $P(u)=\prod_j(v_j\cdot u)$ over the unit vectors with all factors positive. There is a unique maximizer. One can first optimize on the closed unit ball with nonnegative scalar products. Its positive maximum is on the sphere by homogeneity, and strict convexity of the ball and concavity of the log objective rule out two distinct maximizers. Set $b_j=v_j/(v_j\cdot u)$, let $P_\perp$ be orthogonal projection onto $u^\perp$, and put
```math
             S=\frac1n\sum_j (P_\perp b_j)(P_\perp b_j)^{\mathsf T}.
```
Then uniformly over all phase configurations
```math
              A_t=\frac{P(u)}{\sqrt{\det_{u^\perp}(I+S)}}
                         \bigl(1+O_t(n^{-1/2})\bigr).                 \tag{4}
```
In particular (3) holds with a constant depending only on $t$ in place of $n+1$ for this range. This follows from (4) and $`P(u)\le\|n^{-1}\sum v_j\|^n`$.

The stationary equation is $n^{-1}\sum b_j=u$. It places $u$ in the cone of the $v_j$, whose angular radius around the first axis is $\arcsin\sqrt t$. Thus $v_j\cdot u\ge g=1-2t$, $`\|b_j\|\le1/g`$, and $b_i\cdot b_j\ge g$. For a direction $y$ let $f\le1/2$ be the minority fraction among the signs of $b_j\cdot y$. Flipping that minority reduces the squared norm of the mean of the $b_j$ by at least $4gf(1-f)$. Hence $n^{-1}\sum |b_j\cdot y|\le1-gf$. Comparing with the original mean also gives $n^{-1}\sum |b_j\cdot y|\le |u\cdot y|+2f/g$. Together these bound the mean by $1-c_g(1-|u\cdot y|)$ for $c_g=g^2/(2+g^2)$. This localizes (2), after division by $P(u)$, to the two poles $\pm u$.

Near $u$ use coordinates $`y=u\sqrt{1-\|w\|^2}+w`$, $w\in u^\perp$. The log of the product of $b_j\cdot y$ is $`-nw^{\mathsf T}(I+S)w/2+O_t(n\|w\|^3)`$, since the linear terms sum to zero. On $`\|w\|\le n^{-2/5}`$ the cubic remainder tends uniformly to zero, with integrated relative error $O_t(n^{-1/2})$ by its Gaussian third absolute moment. Outside the two such disks the preceding localization gives exponentially small error in $n^{1/5}$. The sphere Jacobian is $`1+O(\|w\|^2)`$, divided by $4\pi$ for probability measure, and even $n$ makes the poles contribute equally. The Gaussian integral on the tangent plane gives (4).

The upper exponential base in (3) is sharp at **each** fixed $|m|=r$. Use equal numbers of the phases $r\pm i\sqrt{1-r^2}$. Their projections onto the direction of the mean vector are equal, attaining the arithmetic-geometric bound there. Equation (4) gives the matching lower bound up to a fixed factor for each biased law. These sharpness examples concern phase lists in general.

## The limiting annuli at the ordinary powers

Sample $\xi$ uniformly in $\mathbb F_p$. The signed-relation moment count for geometric powers gives $\sqrt n(\Re m,\Im m)\Rightarrow N(0,I_2/2)$ at the indicated widths and orders. To see the complex extension explicitly, expand any real linear projection into characters with signs $\pm1$. A cancelling pair uses the same position and opposite signs since $\mathrm{ord}_p(x)>2n$. These pairings give the real Gaussian moments with variance half the squared length of the projection direction. Every minimal block of a fixed size at least three has only $O_r(n)$ choices at logarithmic width, so partitions containing such a block contribute $o(1)$ after normalization. The moment method and Cramér-Wold give the stated limit. Also $s=n^{-1}\sum_j z_j^2$ tends to zero in probability by character orthogonality, since $\mathbb E|s|^2=1/n$. [Signed-block counts and Gaussian spectral moments](../../solved-conjectures/research/lehmer-mahler-measure/gaussian-spectral-moments-of-short-geometric-progressions-in-every-prime-field.md#lifting-short-cells-with-arbitrary-relative-phases)

Put $k=\sqrt{t/(1-t)}$ and identify $m$ with its two real coordinates. With $C=n^{-1}\sum_j (\Re z_j,\Im z_j)(\Re z_j,\Im z_j)^{\mathsf T}$ one has $C=I_2/2+o_{\Pr}(1)$ by the estimate for $s$. For all $0<t\le1/2$, positive-cone maximizers are close to the first axis on these typical configurations. In fact their geometric mean is at least $\sqrt{1-t}$, the value at that axis. The arithmetic mean then forces the transverse component to have norm $O(|m|)$. Taylor expansion on this disk and maximization of the resulting quadratic give
```math
 \ln P(u)=\tfrac n2\ln(1-t)+
          \tfrac n2 k^2 m^{\mathsf T}(I_2+k^2C)^{-1}m+o_{\Pr}(1).
```
Here the uniform cubic error on the disk is $O(n|m|^3)=o_{\Pr}(1)$, and the unconstrained quadratic maximizer has norm at most $k|m|$. On the same configurations $S$ in (4), in tangent coordinates aligned with the two transverse axes, tends in probability to $k^2 I_2/2$.

For the fair endpoint $t=1/2$ the localization needed for (4) still holds with probability tending to one. In this case $v_j\cdot u$ are uniformly bounded below on the typical disk. The normalized second-moment matrix of $b_j$ has the block form $1\oplus S$ by stationarity and $b_j\cdot u=1$. With probability tending to one, $`\|S\|\le3/4`$. The geometric mean of $|b_j\cdot y|$ is bounded by its root-mean-square, which is at most $[(u\cdot y)^2+(3/4)(1-(u\cdot y)^2)]^{1/2}$. This gives the required two-pole bound, and the same Taylor argument applies.

Combining these facts gives a limit in distribution for $0<t\le1/2$,
```math
        (1-t)^{-n/2}A_t(\xi)\ \Rightarrow\ (1-c)\exp(cZ),
        \qquad c=\frac{t}{2-t},\quad Z\sim\mathrm{Exp}(1).
```
The parameter of this exponential law is one. Its transform on the right has expectation one and a continuous distribution. Taking $t=1/2$ gives (1).

## Where the missing mass can occur

For $x=2$ at $n=2\lfloor (\log_2p)/2\rfloor$ every binary word has a different endpoint. With any matching the biased collision probability is exactly $(1-t)^{n/2}$. Its normalized frequency mean is one. The same limiting distribution applies on sequences of primes with $\mathrm{ord}_p(2)>2n$, including density-one primes by excluding the prime divisors of $2^j-1$ through $2n$ on dyads. The normalized eigenvalues on such sequences are uniformly integrable, since they are nonnegative and their means equal the mean of their weak limit.

For contrast let $x$ be a reduction of Lehmer's Salem unit $\lambda=1.1762808\ldots$. The native embedding count or the binary growth upper bound gives $K_n(x)\le \exp(n\ln\lambda+o(n))$. A positive density of reducing primes meet the order requirement by the fixed-field splitting theorem and the same short-order norm sieve. Thus at the fair law the mean of $2^{n/2}A_{1/2}$ is at least $\exp(n((\ln2)/2-\ln\lambda-o(1)))$. The exponent is approximately $0.1842$. Removing all rescaled eigenvalues below any fixed bound changes this mean by at most that bound. This exhibits exponential escape of the first moment at the original logarithmic width. [The degree-ten witness and its reductions](one-ordinary-multiplier-per-width-with-half-the-bits-in-each-block.md) · [Published binary growth bound](https://arxiv.org/pdf/1810.13363#page=1)

Writing $D(\xi)=1-|m(\xi)|^2$, (3) gives an explicit necessary condition for a slow ordinary input. If $K_n(x)\le e^{hn}$, then for any $0<t\le1/2$ and $0<\delta<1$,
```math
       \frac{\#\{\xi:D(\xi)\le\delta\}}p
                   \ge e^{-hn}-(n+1)(1-t\delta)^{n/2}.                \tag{5}
```
In particular a uniform exponential upper bound on that count at one fixed positive $\delta$ gives a uniform positive growth exponent for the ordinary word. For geometric powers, the reverse qualitative implication also holds. Put $C(\xi)=n^{-1}\sum z_j$ and multiply the frequency by $x-1$. The path inequality $\sum_{j<n-1}|z_{j+1}-z_j|^2\le4\sum_{j<n}|z_j-C(\xi)|^2$ gives $\sum_{j<n-1}(1-\Re e_p((x-1)\xi x^j))\le2nD(\xi)$. A positive exponent in $K_n$ ensures a positive linear number of dissociated sites by the binomial bound for the lexicographically first representatives. Dropping the last position loses at most one such site. At a fixed bias $0<t<1/2$ the binary collision probability on these $n-1$ sites is therefore at most $(1-t)^{b-1}$ if $b$ is the original dissociated rank. On $D(\xi)\le\delta$, the chord bound for the log of each Fourier factor gives a product at least $(1-2t)^{n\delta}$ at the frequency $(x-1)\xi$. Multiplication by $x-1$ permutes frequencies for $x\ne1$. It follows that the fraction in (5) is at most $(1-t)^{b-1}(1-2t)^{-n\delta}$, exponentially small for a sufficiently small fixed $\delta$ when $b/n$ is bounded below. [Dissociation and the subset-sum count](../../solved-conjectures/research/lehmer-mahler-measure/which-graph-measures-growth-of-binary-sums-in-a-prime-cycle.md#one-return-probability-at-exactly-the-word-length)

For the single-multiplier test one may fix an even width and use its selected prime and multiplier from the prefix construction. Its ordinary growth exponent tends to $`h_*`$ along these widths. Thus the annular upper bound just described, on even an infinite subsequence of these selected widths with fixed positive constants, suffices for Lehmer. The fixed-annulus limit (1) leaves the exponential tail in (5) undetermined.

## Growing annuli and their total first moment

Put $Y=(1-t)^{-n/2}A_t$ for fixed $0<t\le1/2$ and $c=t/(2-t)$. The following ranges have the stronger conclusion
```math
       \ln\Pr(Y>e^s)=-s/c+o(s),\qquad
       \mathbb E[Y\,1_{Y\le e^s}]=1+o(1).                            \tag{6}
```
Here probability is uniform over characters. In every range $s\to\infty$.

* At **every** multiplier with $\mathrm{ord}_p(x)>2n$ and even $n\le\kappa\ln p$, one may take $s\le a_{t,\kappa}(\ln n/\ln\ln n)^{1/4}$ for a sufficiently small positive constant.
* At the **prescribed multipliers** of the short-prefix minimum construction, one may take $s=o(n/(\ln n)^2)$. More precisely $s=o(n/w^2)$ works, where $w\to\infty$ is the actual selected prefix width. In fact $s\le a_t n/w^2$ is allowed for a sufficiently small constant $a_t>0$.
* At **every sufficiently large reduction of a fixed nontorsion unit** with $M<2$, take the natural even width above. Then (6) holds for every $s=o(n)$ with $s\to\infty$. The order condition in this last assertion is unnecessary.

In the second assertion the choice of the prefix cap can also be made at the outset as a function of any prescribed $f(n)\to\infty$. For instance adding the cap $w\le f(n)^{1/8}$, with $L(n)=n$ in the prefix construction, keeps $w\to\infty$ and the limit $`n^{-1}\ln K_n(x_n)=h_*`$. It gives (6) through $s=n/f(n)$ whenever this tends to infinity. This choice can change the multiplier. A fixed positive multiple of $n$ uniform in the sources would require another estimate.

### Growing moments on all prime cycles

Set $W=n|m|^2$. For $k\le a_\kappa(\ln n/\ln\ln n)^{1/4}$ with small enough constant,
```math
                         \mathbb E W^k=k!+O_\kappa(n^{-1/2}).          \tag{7}
```
In the signed-block argument cited above, one primitive block of $b\ge3$ labeled terms with prescribed signs has at most $n\exp(C_\kappa b^5\ln(2b))$ realizations. Indeed take the cell width $\min(n,\lfloor(\ln p)/(4b\ln(b!b^b))\rfloor)$, so the determinant bound in that argument holds uniformly even at the current $b$. The number of cell choices, including an anchor, is at most $b[O_\kappa(b^2\ln(2b))]^b$. For each choice the lifted unit equation has at most $b-1$ variables and subgroup rank at most $b-1$ in their product. The quantitative unit equation bound is at most $\exp(C b^5\ln(2b))$. At a torsion lift the order of the specialized root is no greater than the native order, so distinct offsets in a cell remain distinguishable. [Amoroso and Viada, Theorem 6.2](https://doi.org/10.1215/00127094-2009-056) · [Cell construction and rank lifting](../../solved-conjectures/research/lehmer-mahler-measure/gaussian-spectral-moments-of-short-geometric-progressions-in-every-prime-field.md#lifting-short-cells-with-arbitrary-relative-phases)

Expand the moment into $k$ positive and $k$ negative labeled positions. A tuple decomposable entirely into pairs uses the same multiset on both sides. Its contribution to the unnormalized count is between $k!(n)_k$ and $k!n^k$, where $(n)_k=n(n-1)\cdots(n-k+1)$. For a partition containing larger primitive blocks, let $D=\sum_{b\ge3}(b-2)/2$, summed over those blocks. This integer is at least one. After division by $n^k$, the product of the block estimates is at most $n^{-D}\exp(C_\kappa\sum_{b\ge3}b^5\ln(2b))$. At the stated cutoff the exponential is at most $n^{D/4}$ since $b\le2k$. There are at most $(2k)^{2k}=n^{o(1)}$ partitions. Finally $k!(1-(n)_k/n^k)\le k!k^2/n=n^{-1+o(1)}$. This proves (7).

### Almost linear moment orders at the prescribed inputs

At the selected dyadic prime there is a native nontorsion unit $\alpha$ of degree $d\le w\le\ln n$ with $\ln M(\alpha)\le(25/44)\ln2$ that reduces to $x$. For any relation of total coefficient cost at most $2n$ and width at most $n$ the nonzero native norm is at most $(2n)^d M(\alpha)^{n-1}<p$. Thus all the signed relations in every $W$-moment through order $n$ lift, including configurations with repeated sites. For a fixed unit with $M<2$ the same bound holds eventually at its reducing primes. Short multiplicative orders cannot give extra pairs in these lifted moments, since the native unit is nontorsion. [Faithfulness of the short minimizer](one-ordinary-multiplier-per-width-with-half-the-bits-in-each-block.md#what-a-short-minimizer-guarantees-at-full-width)

For a native primitive block of $b$ labeled terms with specified signs, the number of choices, allowing repetitions, is at most $n b! C^b D^{b-2}$. Here $D=1+1/\ln R$, where $R$ is the largest conjugate modulus. In particular $D=O(d)$ by $R\ge 2^{1/(4d)}$. Among nonzero complex numbers summing to zero some pair has moduli within a factor of two, by ordering the moduli and comparing their geometric tail. Merge this pair and continue. Primitivity keeps every proper merged value nonzero. Recording the plane binary tree, the leaf order and signs, and the relative shifts at its merges reconstructs all signed exponents up to a common shift. At a conjugate of modulus $R$, each merge admits at most $1+2\ln2/\ln R$ integer shifts after its two children are fixed. At the **last** merge their values must cancel exactly, so the ratio of their moduli fixes at most one shift. Only $b-2$ merges cost a factor $O(D)$. This encoding uses labeled leaves even at repeated exponents. Translating the least leaf costs at most $n$. [Comparable-pair tree encoding](../2026-12-11/counting-primitive-signed-power-relations-by-arity-at-an-expanding-conjugate.md) · [Dimitrov's house bound](https://annals.math.princeton.edu/articles/22975)

Use two species of labels for positive and negative terms. An allowed block with $a$ positive and $b-a$ negative labels enters the labeled partition generating function divided by $a!(b-a)!$. Exponentiating counts sets of such blocks. This overcounts returning tuples because a tuple may decompose in more than one way, so the coefficients give upper bounds. The degree-two term is precisely $nuv$ in the two variables because only opposite signs at the same index can cancel in a pair. For degree $b\ge3$, set the two variables equal to $\rho$. The tree bound gives a total at most $n(2C)^b D^{b-2}\rho^b$. Extracting the coefficient of $u^kv^k$ by positivity and choosing $\rho=\sqrt{k/n}$ bounds $\mathbb E W^k$ by
```math
       (k!)^2 k^{-k}\exp\!\left(k+O\!\left(k
                \sum_{b=3}^{2k}(C'D\sqrt{k/n})^{b-2}\right)\right).   \tag{8}
```
For $k\to\infty$, $k=o(n/D^2)$ the error in the exponent is $o(k)$. The bound also holds with $w$ replacing $D$ up to absolute constants in the selected family. Stirling's formula and the distinct-pair lower bound give
```math
                       \ln\mathbb E W^k=\ln k!+o(k).                   \tag{9}
```
For a fixed $\alpha$ the whole range $k=o(n)$ is allowed. For the selected sequence $w\to\infty$ one can also take $k\le a n/w^2$ for a sufficiently small fixed $a$. In fact $C'D\rho\le1/2$ then. The normalized tail of the error in (8) from block sizes $b>B$ is $O(2^{-B})$. For each fixed $3\le b\le B$ the unit equation bound for a native primitive block is $nC_b$ independent of $d$, by fixing a translated anchor and applying the same rank bound as in (7). Its normalized contribution is therefore $O_b(\rho^{b-2})\to0$. Sending $B$ to infinity proves (9) throughout this range, with a constant factor of slack reserved when using neighboring tilted moments.

### From moments to counts and truncated means

Equations (7) and (9) imply $\ln\Pr(W>v)=-v+o(v)$ when $v\to\infty$ in their respective ranges, leaving a fixed factor of slack at the endpoint of (7). The upper bound uses Markov at $k=\lfloor v\rfloor$. For the lower bound weight the probability measure by $W^k/\mathbb E W^k$. For any fixed $0<\epsilon<1/4$, the tilted measure gives $W/k\in(1-\epsilon,1+\epsilon)$ with probability tending to one. For instance, applying Markov there to $W^{\lfloor\epsilon k/2\rfloor}$ and $W^{-\lfloor\epsilon k/2\rfloor}$ uses ratios of neighboring moments; Stirling's formula gives $e^{-c_\epsilon k+o(k)}$ on each complement. The negative power is evaluated on $W>0$, which has full tilted measure. Take $k=\lceil(1+2\epsilon)v\rceil$. Reversing the tilt on this interval gives a lower bound $\exp(-v(1+O(\epsilon))+o_\epsilon(v))$. Then send $\epsilon$ to zero.

For ordinary phases $n|s_2|^2$, with $s_2=n^{-1}\sum z_j^2$, has the same law as $W$ by the frequency permutation $\xi\mapsto2\xi$. Excluding $W$ or $n|s_2|^2$ above a large constant multiple of the desired log threshold therefore costs $\exp(-C s+o(s))$, with $C>1/c$. On the retained set the Taylor argument for (4) gives, uniformly,
```math
               \ln Y=\ln(1-c)+cW+O_t\!\left(\frac{(1+s)^{3/2}}{\sqrt n}
                                      +\sqrt{(1+s)/n}\right).
```
Indeed $C=I_2/2+O(|s_2|)$ in the quadratic term (here $C$ denotes the two-dimensional moment matrix), all cubic errors are $O_t(n|m|^3)$, and the determinant factor differs from its limiting value by $O_t(|m|+|s_2|+n^{-1/2})$. In the fair case the tangent second moment is uniformly below $3/4$ on this expanding typical set for large $n$. The remainder is $o(s)$. Applying the tail estimate for $W$ at levels $(1\pm\epsilon)s/c$ and then shrinking $\epsilon$ proves the first assertion of (6). Reduce $a_{t,\kappa}$ as necessary to cover all the constant multiples used in the all-prime argument.

Finally $1/c\ge3$. The tail estimate, uniform in the sequential sense just proved, bounds $\Pr(Y>y)$ by $y^{-2}$ above a sufficiently large fixed $y$ up to $e^s$ along the given sequence. Integrate this bound and use the fixed-annulus limit on bounded intervals. The truncated first moment tends to the mean one of the limit law. In particular at the degree-ten Salem source **every** prescribed growing subexponential cutoff still accounts for just $1+o(1)$ of the normalized trace, while the full normalized trace is exponentially large.


There is also a positive constant $b_t$, independent of the native unit, such that the truncated-mean conclusion holds all the way to $s=b_t n/D^2$ in both native cases, with $D=1+1/\ln R$ as in (8). To verify this endpoint it suffices to obtain an integrable tail bound there. Fix $A>10/c$. At moment orders $k\le 2A b_t n/D^2$ choose $b_t$ so small that (8) gives $\ln\mathbb E W^k\le\ln k!+k/100+O(\ln(2k))$. At any growing $v\le A b_t n/D^2$, Markov with $k=\lfloor v\rfloor$ now gives $\Pr(W>v)\le e^{-0.98v}$ eventually. The same holds for $n|s_2|^2$. With $W,n|s_2|^2\le A s$ the quadratic expansion for $\ln Y$ has error bounded by $O_t(1)+C_{t,A}s\sqrt{s/n}$; it holds uniformly also on a sufficiently small fixed disk where the tangent second moment remains below $3/4$ in the fair case. Decrease $b_t$ so that this last term is at most $s/20$. Then $Y>e^s$ forces $W>0.9s/c$ for all sufficiently large $s$ on that set. The complement has probability at most $2e^{-0.98 A s}$. These bounds imply $\Pr(Y>e^s)\le e^{-2s}$ eventually for every growing $s\le b_t n/D^2$. Integration as above proves the claim. At each fixed Salem source with $1<\lambda<\sqrt2$, this leaves the exponentially growing part of the mean beyond a positive linear scale in $\ln Y$; its coefficient here depends on $\lambda$.

The finite verifier compares a recursion over matchings with the independent spherical monomial integral and checks (3) exactly in rational arithmetic on 588 configurations, including antipodal sites in the fair case. [Finite verification](verify_matching_sphere_integral.py)
