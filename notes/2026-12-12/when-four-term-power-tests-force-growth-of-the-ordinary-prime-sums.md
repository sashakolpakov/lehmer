# When four-term power tests force growth of the ordinary prime sums

Fix $1<\lambda\le2$ and $0<a<1$. Let $X$ tend to infinity through positive reals. For $X<p\le2X$ write $n=\lfloor\log_2 p\rfloor$, and let $`S_b(x)=\{\sum_{i<b}e_i x^i:e_i\in\{0,1\}\}`$ in the prime field. Define $j=\lfloor\sqrt{\log\log X}/2\rfloor$, $M=\lfloor e^{j^2}\rfloor$, and $k_h=\lceil\lambda^{hj}\rceil$ for $1\le h\le25$. For a single choice $2\le m\le M$ test
```math
 [(1+x^{hj})(1+x^{mhj})]^{k_h}\in S_{N_h}(x),
 \qquad N_h=2hj(m+1)k_h .                                              \tag{1}
```
Outside at most $X^{a+o(1)}$ primes in this dyad the following holds simultaneously for every $x$ of order $>\sqrt p/\log n$. If all 25 tests pass at the same $m$, then
```math
 \liminf \frac{-\log\Pr(U(x)=0)}{\log p}
    \ \ge\ \min\{a,I(\log\lambda)/\log2\}.                              \tag{2}
```
Here $U$ is the difference of two independent fair length-$`n`$ words, $`I(t)=v\mathop{\mathrm{arctanh}}(v)-t`$ for $v=\sqrt{1-e^{-2t}}$, and the lower limit is over such accepting inputs. Cauchy–Schwarz gives the same lower bound on $\log|S_n(x)|/\log p$. At $m=2$ the first seven tests suffice. This is a sufficient condition for growth independent of any algebraic marking supplied with $x$. The common choice of $m$ is part of the criterion.

A single acceptance in (1) already has a quantitative consequence. Writing $v=mhj$, the prime outside the same exceptional set satisfies
```math
 \log |S_n(x)|\ \ge\ c a\log p\,
     \min\!\left(1,
      \left[\frac{\log\log(3+v)}{\log(3+v)}\right]^3\right)             \tag{3}
```
for sufficiently large $X$ and an absolute $c>0$. The dependence in (3) involves the sites of the input, independent of its much larger exponent $k_h$. Neither result implies that the tests pass at a least-growth multiplier.

For the original test that gives every index its own choice of four terms, an observed pass fraction bigger than $2/3$ already gives a fixed exponent. Fix $w=\lfloor\tfrac12\log_2\log p\rfloor$. At each $1\le b<w$ allow any $m=16^e$, $1\le e\le\lfloor\log_{16} w\rfloor$. Use the power $k=\lceil\lambda^b\rceil$ and output width $N=2w(m+1)k$. For every fixed $\delta>0$, if more than $(2/3+\delta)w$ indices pass, then $\log |S_n(x)|\ge c_{\lambda,a,\delta}\log p$ on all sufficiently large inputs outside $X^{a+o(1)}$ exceptional primes. At the deterministic minimizing marks of the original conjecture, such a pass fraction at infinitely many widths implies Lehmer's conjecture. The positive proportion required is open. [Original four-term statistic](which-ordinary-salem-sums-have-ordinary-binary-powers.md#four-terms-recover-the-full-limiting-fraction) · [Deterministic minimizing marks](one-ordinary-multiplier-per-width-with-half-the-bits-in-each-block.md)

## Transferring the certificates and the full-word collision probability

Every passing test supplies an integral polynomial $G=[(1+T^{hj})(1+T^{mhj})]^{k_h}-B(T)$ with $B$ an ordinary binary word of width $N_h$. Its coefficient at $T^{hj}$ is $k_h$ or $k_h-1$, so $G$ is nonzero. The maximum $D$ of all the $N_h$ is $(\log X)^{1/4+o(1)}$. There are $X^{o(1)}$ possible $G$, including all choices of $m,h$ and witnesses, and their log coefficient norms are bounded by a power of $\log X$. List the primitive irreducible integral factors $P$ of all $G$. They are also $X^{o(1)}$ in number, with polylogarithmic log coefficient norms: $`M(P)\le M(G)\le\|G\|_1`$ and the coefficients are at most $2^D M(P)$. Leading coefficients and contents are smaller than $X$ in absolute value here, since $`\log\|G\|_1=O(k_{25}+\log D)=o(\log X)`$.

Discard the prime divisors of the nonzero resultants $`\mathop{\mathrm{Res}}(P,G')`$ for every other candidate $G'$. There are $X^{o(1)}$ such integers, each with logarithm of its absolute value polynomial in $\log X$ by the Sylvester determinant. This costs $X^{o(1)}$ primes. Choose an irreducible factor $P$ of a first passing witness vanishing at $x$. It divides every other witness vanishing there. In fact for this particular menu every such nonzero resultant is smaller than $X$ in absolute value for large $X$: $`\log\|P\|_1=O(D+\log\|G\|_1)`$, giving the bound $`O(D^2+D\log\|G\|_1)=o(\log X)`$. A cyclotomic $P=\Phi_t$ is impossible since $\varphi(t)\le D$ gives $t\le2D^2$, whereas $x^t=1$. The monomial $P=T$ is excluded by $x\ne0$.

For every listed factor $P$, choose a complex root $\alpha$. Let $U$ be the difference of two independent fair binary words of length $n$; only two lengths arise in one dyad. For each tape pair with $U(\alpha)\ne0$, the nonzero integer $`\mathop{\mathrm{Res}}(P,U)`$ has only $(\log X)^{O(1)}$ prime divisors in the dyad, by the same determinant bound. A modular collision at any root of $P$ requires that the corresponding prime divide this integer. Every native collision reduces at every such root by integral divisibility of primitive polynomials. Averaging the tape pair and summing the factors yields
```math
 \sum_{X\lt p\le2X}\sum_P\max_{x:\,P(x)=0}
  [\Pr(U(x)=0)-\Pr(U(\alpha)=0)]\le X^{o(1)},
```
where the empty maximum is zero. Thus outside the stated $X^{a+o(1)}$ primes the modular collision probability is at most its native counterpart plus $X^{-a}$, simultaneously for every factor and every compatible multiplier. This estimate retains the entire original word.

If $P$ is not a unit polynomial up to sign, it cannot divide a nonzero binary difference after removing a monomial, since that difference has both end coefficients equal to signs; its native collision probability is $2^{-n}$. For a unit factor the native collision probability is bounded by the largest single atom, which is at most $\exp[-n I(H)]$ with $H=\log M(\alpha)$. The function $I$ is increasing since $`I'(t)=e^{-2t}\mathop{\mathrm{arctanh}}(v)/v>0`$ and $I(t)\sim t$ at zero. [Maximum binary-word fiber at every width](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

## A bounded list of dilations

For a nontorsion algebraic unit take a contracting conjugate $z=R^{-1}e^{2\pi i\theta}$, with $R$ the largest conjugate modulus of the inverse unit. Among $b(j\theta,mj\theta)\bmod1$ for $0\le b\le25$, two points are in the same box of the $5\times5$ partition of the unit square. For their positive difference $h$ both cosines are at least $c_0=\cos(2\pi/5)>0$. Consequently
```math
 |(1+z^{hj})(1+z^{mhj})|\ge1+c_0 R^{-hj}.
```
The matching equality in (1) implies that its $`k_h`$th power has modulus at most $(1-1/R)^{-1}$ by geometric summation of the output. Thus
```math
 c_1 (\lambda/R)^{hj}\le \log(1/(1-1/R)).
```
The house theorem applied to that inverse unit gives $\log R\ge(\log2)/(4d)$ for $d=\deg P\le D$. The right side is $O(\log(2d))$. Since $\log\log(3+D)=o(j)$, we get $H\ge\log R\ge\log\lambda-o(1)$ uniformly. At $m=2$, among $0,j\theta,\ldots,7j\theta$ modulo one some two have circular distance at most $1/8$. Their difference has first cosine at least $1/\sqrt2$ and second cosine nonnegative, giving the same result. The measure of a unit equals the measure of its inverse, so the collision estimate gives (2). [Dimitrov's house theorem](https://arxiv.org/abs/1912.12545)

## What one accepted power implies

There is an absolute $b>0$ such that any nontorsion algebraic unit $w$ of absolute logarithmic height below $b$ has more than $0.55$ of its conjugates in
```math
 E=\{z:\min(|1+z|,|1+1/z|)>1.05\}.
```
Indeed $E$ is open and its intersection with the unit circle has normalized length $2\arccos(1.05/2)/\pi>0.6$. A sequence contradicting the assertion with heights tending to zero has degrees tending to infinity by Northcott, and its Galois orbits equidistribute on the circle by Bilu. [Bilu's equidistribution theorem](https://people.math.harvard.edu/~demarco/Math295/Bilu_equidistribution.pdf)

Apply this to $\alpha^{hj}$ and $\alpha^{mhj}$ for any unit factor $P$. If $vH/d<a_0$ for a sufficiently small absolute $a_0$ (also below the preceding height cutoff), both good sets have proportion greater than $0.55$ among embeddings of $\mathbb Q(\alpha)$, since all restrictions to each power field have equal multiplicity. Their intersection contains more than $0.1d$ embeddings. At some one of them, $z=\sigma\alpha$ has $\log^+|z|\le10H/d$, since the sum over all embeddings equals $H$. Equation (1) there requires
```math
 2k_h\log(1.05)\le\log N_h+10N_h H/d
             \le \log N_h+30 k_h vH/d .
```
This is impossible when $a_0$ is small since $k_h/\log N_h\to\infty$ uniformly. Thus $d\le vH/a_0$. When $H\le1$, this gives $d\le v/a_0$, and Dobrowolski's measure inequality yields the height lower bound in (3), after an absolute adjustment for bounded $v,d$. For $H\ge1$ use monotonicity of $I$; near zero $I(H)\sim H$. The nonunit case follows from the fair collision bound above. [Dobrowolski's lower bound](https://doi.org/10.4064/aa-34-4-391-401)

## Restricting the angles at successful indices

First take the 25-test menu (1) but allow independent choices $m_h$. Only $h=1,2,3,4$ are needed to infer an absolute positive bound $H\ge\min(h_0,\log\lambda-o(1))$. Indeed suppose $H\le h_0$ for an absolute $h_0>0$ small enough below. Apply the one-hit dimension estimate separately to each passed test. For the minimum-modulus conjugate $z=r e^{2\pi i\theta}$ the house theorem for $\alpha^{-1}$ gives $-\log r\ge c/d$, hence
```math
 r^{(m_h-1)hj}\le\exp(-c'/H).
```
One of $1\le h\le4$ has $\cos(2\pi hj\theta)\ge\cos(2\pi/5)$ by the five-point circle pigeonhole. For that $h$ the first factor has modulus at least $1+\cos(2\pi/5)r^{hj}$ and the second at least $1-e^{-c'/H}r^{hj}$. Their product is at least $1+c''r^{hj}$ by the choice of $h_0$. The geometric output bound gives $\log(1/r)\ge\log\lambda-o(1)$ as before. For common $m$ the earlier 25-test conclusion gives the full $\log\lambda-o(1)$ lower bound without the cap $h_0$. It cannot accept a factor with a unit-circle conjugate, since the same simultaneous phase argument there would give $(1+c_0)^{k_h}\le N_h$. The independent-menu version can accept every fixed Salem reduction when $\lambda\le\beta$, as each of its four choices can use the fixed-source approximation to the neutral torus separately.

For the original fraction statistic the output width is $N=2w(m+1)k$. Every successful index $b\ge C_\lambda\log(2w)$ satisfies $d\le C m w H$ with absolute $C$. In fact if $d>CmwH$ the same two Galois populations overlap, since $mbH/d\le mwH/d$ is small. At the good embedding with $\log^+|z|\le10H/d$, the output is bounded by $\log N+30k mwH/d$ in logarithmic modulus, contradicting $2k\log(1.05)$ for sufficiently large absolute $C$. Here $C_\lambda$ can be chosen to ensure $\log N=o(k)$ uniformly over $m\le w$.

By the house bound and $m\ge16$ this gives $r^{(m-2)b}\le\exp[-c b/(wH)]$. If $b\ge C' wH$, this quantity is below a sufficiently small absolute constant. For $\cos(2\pi b\theta)\ge0$, the first factor has modulus at least $\sqrt{1+r^{2b}}$ and the second at least $1-r^{2b}\exp[-cb/(wH)]$. Their product is at least $1+c' r^{2b}$. The binary equality then gives $c''(\lambda r^2)^b\le\log(1/(1-r))\ll\log(2d)$. When $H\le(\log\lambda)/4$, its left side is at least $c''\lambda^{b/2}$ since $-\log r\le H$. The degree obeys $d\le\max N\ll w^2 2^w$, so these inequalities are incompatible at $b\ge C_\lambda\log(2w)$ upon increasing the constant. Hence every successful $b\ge\max(C'wH,C_\lambda\log(2w))$ has strictly negative cosine at this one fixed conjugate.

For arbitrary real $\theta_w$ the fraction of $1\le b<w$ with $\cos(2\pi b\theta_w)<0$ has upper limit at most $2/3$. To see this take a subsequence with $\theta_w\bmod1\to\theta$. If $\theta$ is irrational, geometric sums of each fixed nonzero frequency give circle equidistribution. For rational $\theta=a'/q$ in lowest terms and a real lift of the small difference, take a further subsequence with $w(\theta_w-\theta)\to t$ in the extended real line. If $|t|=\infty$, geometric sums again give uniform measure, including at multiples of $q$. For finite nonzero $t$ split by residue modulo $q$: the limit is the uniform grid of $q$ points translated by a uniform point on the segment from 0 to $t$. For even $q$ exactly half the grid is in the negative semicircle for almost every translation. For odd $q\ge3$ at most $(q+1)/2$ grid points are in it, giving the fraction at most $2/3$. For $q=1$ the negative proportion on a segment from zero is at most $2/3$, by completing unit periods and checking the first period, on which its maximum occurs at $|t|=3/4$. If $t=0$ and $q$ is not divisible by four, the unshifted grid has no boundary points and gives the same bound (zero for $q=1$). If $4\mid q$, for small nonzero signed $\theta_w-\theta$ one of the two boundary residues moves into the negative semicircle and the other moves out, for every $1\le b<w$. When the difference is zero both boundary residues are excluded. The upper limit for this case is at most $1/2$. At $\theta=1/3$ the uniform $2/3$ bound is attained.

Consequently the passing fraction at a common unit factor with $H\le(\log\lambda)/4$ is at most $2/3+C'H+o(1)$, uniformly. A fraction above $2/3+\delta$ forces $H\ge\min((\log\lambda)/4,c\delta)-o(1)$. For the new menus $D\ll w^2 2^w=o(\log X)$ and their total dictionary still has $X^{o(1)}$ words, including the bounded variation in $w$. The first counting argument discards any nonzero separating resultants for common factor recovery, while the averaged collision transfer gives the original-word conclusion. Its constant can depend on $\delta$ in addition to $\lambda,a$.

Finally, at the selected minimizing marks a unit $\alpha$ with $d\le\log n$ and $H\le(25/44)\log2$ lifts the entire ordinary length-$`n`$ partition. Each additional modular four-term equality lifts to this same unit without any exceptional primes: the logarithm of the norm of a nonzero evaluated witness is at most $DH+d\log(4^k+N)=o(\log p)$. In particular if $H\to0$ the pass-fraction upper limit is at most $2/3$, by the angle bound. If the fraction exceeds $2/3+\delta$ along infinitely many selected widths, their normalized native and modular log support is bounded below there; its limit at these marks is the infimum of all nontorsion binary growth rates. This gives the asserted sufficient condition for the full conjecture.

## Sampling the indices lowers the threshold to one half plus any fixed margin

For every $0<\delta<1/2$ there is a finite set of positive integers $D$, independent of the prime and the multiplier, with the following property. Write $M=\max D$ and $s=\lfloor(w-1)/M\rfloor$. Run the original four-term test at the distinct indices $b=sq$ for $q\in D$, allowing a separate choice of $m$ at every index. If a fraction greater than $1/2+\delta$ passes, then $\log |S_n(x)|\ge c_{\lambda,a,\delta}\log p$ under the same order and prime-exception hypotheses as above, for all sufficiently large widths. At the deterministic minimizing marks, passage above this threshold along infinitely many widths implies Lehmer's conjecture. Proving passage there remains open. Sampling changes only the set of input indices. The output width remains $2w(m+1)\lceil\lambda^b\rceil$.

Here is the circle estimate behind the choice of $D$. For $J\ge2$ use the set
```math
 D_J=\left\{\prod_{\ell\le J\ {\rm prime}}\ell^{e_\ell}:0\le e_\ell\lt J\right\}.
```
Then
```math
 \lim_{J\to\infty}\sup_{\theta\in\mathbb R/\mathbb Z}
 \frac{\#\{q\in D_J:\cos(2\pi q\theta)\le0\}}{|D_J|}=\frac12 .
```
Indeed put equal mass on the points $q\theta$ and $-q\theta$, with multiplicities. For every fixed positive integer $k$, multiplying this distribution by $k$ changes it by a quantity tending to zero in total variation, uniformly in $\theta$. In the prime-exponent box, the fraction lost to translation by the exponent vector of $k$ is at most $\sum_{\ell\mid k}v_\ell(k)/J$ once $J\ge k$. Every weak limit along any sequence of angles is consequently symmetric and invariant under every such multiplication. Its Fourier coefficients at all nonzero integers equal one real number $c$, by invariance and symmetry. Uniqueness of Fourier coefficients identifies it as $`c\delta_0+(1-c)\,dt`$, where $dt$ is normalized Haar measure. Positivity on the origin and its complement gives $0\le c\le1$. The closed negative semicircle excludes the origin, so its limiting upper mass is at most $(1-c)/2\le1/2$. This applies to a maximizing sequence of angles. Conversely the average fraction over $\theta$ is exactly $1/2$ for each $J$. For any one finite menu its supremum is strictly greater than $1/2$, even with the open semicircle, since its fraction vanishes in an interval about zero.

Choose $J$ so the supremum is at most $1/2+\delta/2$, and keep $M=\max D_J$ fixed as $w$ increases. Every sampled $b$ is at least $w/(2M)$ when $w\ge2(M+1)$. Suppose the common unit factor has $H\le\min((\log\lambda)/4,1/(2C'M))$, with $C'$ from the preceding angular estimate. For large $w$ every sampled index then satisfies both $b\ge C'wH$ and $b\ge C_\lambda\log(2w)$. At one fixed contracting conjugate of angle $\theta$, each passing index must have $\cos(2\pi qs\theta)<0$. Apply the circle estimate at $s\theta$. This contradicts the observed fraction and gives the positive height floor needed for the ordinary-word bound. Nonunit factors already have collision probability $2^{-n}$, and the same witness dictionary handles all these indices simultaneously.

One can also maximize the passing fraction over all integer scales $(w-1)/(2M)\le s\le(w-1)/M$. The same proof holds with $1/(3C'M)$ in the height floor, since every tested index is at least $w/(3M)$ for large $w$. This choice preserves the full detection result for each fixed Salem number $1<\beta<\sqrt2$. For $1<\lambda\le\beta$, only $o_\beta(w)$ indices of the original test fail, at fixed $\lambda$. For each fixed $q\in D$, at most this many scales can have $sq$ among those failed indices, by injectivity. The interval has length asymptotic to $w/(2M)$, so a proportion tending to one of its scales pass the entire sampled menu. For $\lambda>\beta$ the contracting conjugate rules out all sufficiently large indices. Thus at every sufficiently large reducing prime the maximum score is exactly one or exactly zero according to these two cases. This conclusion takes the width limit at a fixed field. [Full fraction for a fixed Salem number](which-ordinary-salem-sums-have-ordinary-binary-powers.md#four-terms-recover-the-full-limiting-fraction)

The menu can be bounded effectively. For the symmetric empirical measure write $c=\widehat\mu(1)$. At $1\le k\le J$ the exponent-box translation gives $|\widehat\mu(k)-c|\le2\log_2(J)/J$. Integrating the nonnegative Fejér kernel of order $J$ gives $c\ge-1/(J-1)-2\log_2(J)/J$, because the nonconstant Fourier weights sum to $J-1$. Enlarge the closed semicircle by $\epsilon=J^{-1/2}$ on either side and convolve its indicator with this kernel, normalized to integral one. Divide the result by one minus the kernel mass outside $[-\epsilon,\epsilon]$. The resulting polynomial $T$ majorizes the semicircle indicator for all sufficiently large $J$. The kernel bound $`F_J(u)\ll1/(J\|u\|^2)`$ gives an omitted mass $O(J^{-1/2})$. Consequently $\widehat T(0)=1/2+O(J^{-1/2})$ and $T(0)=O(1/J)$ since the enlarged semicircle stays a fixed distance from zero. Its nonconstant Fourier coefficients have magnitudes $O(1/k)$ by the interval integral. It follows that
```math
 \int T\,d\mu=(1-c)\widehat T(0)+cT(0)+O(\log^2(2J)/J)
                \le \tfrac12+O(J^{-1/2}).
```
In particular $J=O(\delta^{-2})$ suffices. The elementary bound $\sum_{p\le J}\log p=O(J)$ follows by bounding the product of primes in $(m,2m]$ by $\binom{2m}{m}$ and summing dyadically. Thus $M\le\exp(C\delta^{-4})$, and the height floor is at least $\min((\log\lambda)/4,\exp(-C'\delta^{-4}))$ after increasing the absolute constant.

Only $O(\delta^{-6})$ distinct dilations are needed if the menu is chosen by a finite search. First make the box error at most $\delta/4$. Draw $K=\lceil C\delta^{-2}\log(2M)\rceil$ independent uniform dilations from the box. For a fixed angle, a deviation by $\delta/4$ above the box fraction has probability at most $\exp(-K\delta^2/8)$ by the Bernoulli concentration bound. The whole vector of tests changes only at the odd multiples of $1/(4q)$ for the participating integers $1\le q\le M$. There are $O(M^2)$ possible intervals and endpoints in the unit circle, including the separate endpoint values. A union bound gives probability less than $1/4$ of excessive deviation at any angle if $C$ is large enough. Repetitions have probability at most $K(K-1)/(2|D_J|)$. Take $J$ of order $\delta^{-2}$ with a sufficiently large absolute constant; then $K=O(J^3)$ and $|D_J|\ge J^8$ for $J\ge19$, so the repetition probability is also below $1/4$. A valid distinct sublist therefore exists. The lexicographically first passing sublist is determined by finitely many rational interval and endpoint checks. Its size bound concerns the tests at each scale. Its largest allowable index still depends on $M$.

For a small explicit menu take $`D=\{1,\ldots,7\}`$ with integer weights $(3,4,4,2,2,3,1)$. A passing weight of at least $13$ out of $19$ suffices, because the maximum weight in the open negative semicircle is $12$. This last integer can be checked by reflection on $[0,1/2]$. Cut at every odd multiple of $1/(4q)$ for $1\le q\le7$. On the successive open intervals the negative weights are
```math
 0,1,4,6,8,12,11,12,10,11,9,12,12,9,11,12,10,9,8,12,10,12,9,10 .
```
At an endpoint the strict inequality discards its boundary contributions. The maximum weighted passing fraction allowed by this single-angle obstruction is therefore $12/19$.

## A larger signed alphabet for the output at the original widths

Fix $1<\mu<\lambda\le2$. Keep the ordinary four-term input and ask only whether its power can be written at the same output width using arbitrary integer coefficients of magnitude at most $B_b=\lfloor\exp(\mu^b)\rfloor$ at index $b$. Equivalently use the sum of $B_b$ copies of the ordinary difference set $S_N(x)-S_N(x)$. All input and output operations are defined in the prime field. The fraction bound remains sufficient, with the height floor
```math
                  H\ge \min\{\tfrac14\log(\lambda/\mu),c\delta\}-o(1)
```
whenever the observed fraction is above $2/3+\delta$.

The total logarithm of the witness count is now $O(w^2(\lambda\mu)^w+w^3)=o(\log p)$, since $\lambda\mu<4$ and $w=\lfloor\tfrac12\log_2\log p\rfloor$. Discard indices $b<C_\lambda\log(2w)$ at a cost $o(w)$, increasing this fixed constant as needed. The nonnegative target polynomial has coefficient sum $4^k$ and degree below $N$, so at least one coefficient exceeds $B_b$ since $\mu^b+\log N=o(k)$. Its difference from an output polynomial is consequently nonzero. At the selected marks the norm test still lifts each membership because $d\log(4^k+(2B_b+1)N)+HN=o(\log p)$. The individual dimension estimate for a passing witness remains $d\le C m w H$; the bound in its proof picks up only the extra term $\log B_b=o(k)$. At the contracting embedding the upper bound for the logarithmic modulus of an output is $\log B_b+\log(1/(1-r))$. If $H\le\tfrac14\log(\lambda/\mu)$, the lower bound when the cosine is nonnegative grows as $(\lambda r^2)^b\ge(\lambda\mu)^{b/2}$. This exceeds $\mu^b+O(\log(2d))$ uniformly on the retained indices. The same half-circle count finishes the proof. In particular one may use just a single signed output layer, or any fixed number, with the previous height floor.
