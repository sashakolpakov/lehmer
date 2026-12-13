# Four simultaneous power matches force exponential binary growth

Fix $1<\lambda\le2$. For an integer $J$ and $h=1,2,3,4$ put $j=hJ$ and $k=\lceil\lambda^j\rceil$. Say a multiplier $x$ passes at $j$ if, for some $`m\in\{2,\ldots,8\}`$, one has
```math
 [(1+x^j)(1+x^{mj})]^k\in S_{2j(m+1)k}(x),
 \qquad S_N(x)=\left\{\sum_{i\lt N}\epsilon_i x^i:\epsilon_i\in\{0,1\}\right\}.
```
An input passes the block if it passes at all four indices. The witnesses may use different $m$ and different output words. There is $c_\lambda>0$ such that in each sufficiently large prime dyad $[X,2X)$, apart from at most $X^{2c_\lambda+o(1)}$ primes, every $x\in\mathbb F_p^\times$ of order $>p^{1/3}$ passing a block at some $J$ in
```math
  \lfloor(\log\log X)^{1/3}\rfloor\le J\le\lfloor(\log\log X)^{2/3}\rfloor
```
has $|S_{\lfloor\log_2p\rfloor}(x)|\ge p^{c_\lambda}$. The exponent can be decreased and taken smaller than $1/4$. For every fixed Salem number $1<\beta<\sqrt2$ and $1<\lambda\le\beta$, a positive lower fraction of the eligible $J$ pass at every sufficiently large reducing prime, uniformly in its marked root. For fixed $\lambda>\beta$ no such blocks pass eventually. This bounds the ordinary endpoint count at the *same* multiplier. Whether arbitrary high-order slow multipliers can be forced to pass one such block remains open.

## An obstruction independent of the degree

First work natively with a nontorsion algebraic unit $\alpha$ of degree $d$ and $H=\log M(\alpha)$. There are $J_\lambda$ and $\eta_\lambda>0$ independent of the field such that a passing block at any $J\ge J_\lambda$ requires $H\ge\eta_\lambda$. Suppose otherwise and take a sequence $J\to\infty$, $H\to0$ on which all four matches hold.

A pass even at $j=J$ rules out $JH/d\to0$ on any subsequence. To see this, set $t=\alpha^J$, let $m$ be constant along a further subsequence, write $v=(1+t)(1+t^m)$ and use the absolute logarithmic height $h_{\rm W}$. From the binary identity $v^k=G(\alpha)$ of output width $N=2J(m+1)k$, the triangle inequality at each conjugate gives
```math
     h_{\rm W}(v)\le 2J(m+1)H/d+(\log N)/k .
```
There are no positive nonarchimedean contributions because $v$ is integral. If $h_{\rm W}(t)=JH/d\to0$, the degrees of the nontorsion units $t$ tend to infinity by Northcott finiteness. Bilu's theorem makes their conjugates equidistribute on the unit circle. On a fixed neighborhood of $1$, $|(1+z)(1+z^m)|>2$, so a positive fraction of those conjugates contributes at least $\log2$ to the height average for $v$. The equal multiplicities on restricting embeddings to $\mathbb Q(v)$ preserve this average. This contradicts the displayed upper bound. Thus along the supposed passing sequence $\liminf JH/d>0$, and $d=o(J)$. [Bilu's equidistribution theorem](https://people.math.harvard.edu/~demarco/Math295/Bilu_equidistribution.pdf) · [Related circle estimate for a single binomial image](when-a-binomial-image-returns-to-any-power-in-the-original-word.md)

Dimitrov's theorem gives a conjugate $z=re^{i\theta}$ of $\alpha$ with $r\le2^{-1/(4d)}$. Also $r\ge e^{-H}$ by the unit norm. Among $0,J\theta,2J\theta,3J\theta,4J\theta$ two points have circular separation at most $2\pi/5$. For some $1\le h\le4$ we have $\cos(hJ\theta)\ge\cos(2\pi/5)>0$. Put $j=hJ$. Since $d=o(J)$, one has $r^j=o(1)$. Uniformly over $m\ge2$,
```math
 |(1+z^j)(1+z^{mj})|
 \ge (1+r^j\cos(2\pi/5))(1-r^{2j})\ge1+c r^j
```
for some numerical $c>0$ eventually. The log of the modulus of its $`k`$th power is at least $(c/2)(\lambda r)^j$, which grows exponentially in $J$ since $H\to0$. Every ordinary output at this embedding has modulus at most $(1-r)^{-1}=O(d)$. This contradicts the asserted match at that $h$ and proves the obstruction for all signatures. [Dimitrov's theorem](https://annals.math.princeton.edu/articles/22975)

More quantitatively, if one already knows $d=o(J)$, the same angular argument directly gives $H\ge\log\lambda-O(\log\log(3d)/J)$ at any native passing block. The single-index version with a growing menu can be used at the four indices with this degree hypothesis because the lower bound on the contracting modulus is uniform in $m\ge2$. For example take $J=\lfloor(\log\log p)^{2/3}\rfloor$ and $M=\lfloor\exp(J^{4/3})\rfloor$, and allow all $2\le m\le M$. For a fixed Salem source with $1<\beta<\sqrt2$ all four growing-menu tests pass at all sufficiently large reducing primes when $\lambda\le\beta$, and all fail when $\lambda>\beta$. Indeed $\log M/J\to\infty$ absorbs the fixed-source lower bounds on character denominators at $hJ$, and $\log M+4J\log2=o(\log\log p)$ transfers every equality. For varying marked nontorsion units with bounded $H$ and $d=o(J)$, this same transfer works uniformly since $\log |N(G(\alpha)-v^k)|\le HN+d\log(4^k+N)=o(\log p)$ for nonzero differences. When also faithful at the natural width the finite-word atom bound gives log support per site at least $I(\log\lambda)-o(1)$, with $I$ defined in the linked estimate. [Fixed-source menu and character bound](which-ordinary-salem-sums-have-ordinary-binary-powers.md#four-terms-recover-the-full-limiting-fraction) · [Native binary atom bound](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

For the existence of a positive exponent one can drop the fourth match and remove the choice of $m$ entirely. At $h=1,2,3$ prescribe $m=3,5,8$, respectively. Among $0,J\theta,2J\theta,3J\theta$ there is a pair with circular separation at most $\pi/2$. For the corresponding $j=hJ$ one has $|1+z^j|\ge\sqrt{1+r^{2j}}$ and $|1+z^{mj}|\ge1-r^{3j}$. Their product is at least $1+c r^{2j}$ for small $r^j$, with a numerical $c>0$. Along $H\to0$ one has $\lambda r^2\ge\lambda e^{-2H}>1$ by a fixed margin. The same contradiction, resultant sieve, and fixed-Salem positive-density construction therefore apply to just these three predetermined matches, with a possibly smaller exponent. With the degree assumption their direct bound is $H\ge(\log\lambda)/2-O(\log\log(3d)/J)$.

## A numerical threshold independent of degree

One may take $\eta_\lambda=\min(2^{-24},(\log\lambda)/4)$ for the three prescribed matches and for the original four. Consequently one explicit permissible finite-field exponent is
```math
         c_\lambda=\min\{1/8,I(\eta_\lambda)/(2\log2)\}.
```
Here is a direct angular estimate supplying the constants. Let $u$ be an algebraic number of degree $D\ge2$ with conjugates $z_i\ne0$ and absolute logarithmic height $h_u$. Put $w_i=z_i/\max(1,|z_i|)^2$. For each pair,
```math
 |z_i-z_j|\le\max(1,|z_i|)\max(1,|z_j|)\,|1-w_i\overline{w_j}|.
```
For two points in the closed disk this follows by squaring. Reflect both points for two exterior points; for points on opposite sides there is equality. For $|v|\le1$ and $0<s<1$, $|1-v|\le[2/(1+s)]|1-sv|$ by the maximum principle, or by squaring on the unit circle. The integral discriminant bounds the log product of the differences below by $-2(D-1)\log a$, where $a>0$ is the leading coefficient of the primitive minimal polynomial. Combining these estimates and using $D h_u=\log a+\sum_i\log^+|z_i|$ gives
```math
 \frac1{D^2}\sum_{i,j}-\log|1-s w_i\overline{w_j}|
 \le 2h_u+\log\frac2{1+s}+\frac1D\log\frac1{1-s}.
```
Expand the left as $\sum_{l\ge1}(s^l/l)|D^{-1}\sum_i w_i^l|^2$ and keep its first term. The mean distance from $w_i$ to $z_i/|z_i|$ is at most $D^{-1}\sum|\log|z_i||\le2h_u$. At $s=1-1/D$ this gives
```math
 \left|\frac1D\sum_i\frac{z_i}{|z_i|}\right|
 \le 2h_u+
     \sqrt{\frac{2h_u+(1+\log D)/D}{1-1/D}}.
```

Suppose $t=\alpha^J$ has height at most $2^{-20}$. For $1\le l\le9$ the nontorsion unit $t^l$ has height at most $9\cdot2^{-20}$, and its degree $D$ therefore exceeds $142$. Indeed Dimitrov gives some conjugate of modulus at most $2^{-1/(4D)}$, which for a unit gives height at least $(\log2)/(4D^2)$. The preceding estimate bounds each Fourier moment $\mathbb E e^{il\theta}$ of the conjugate phases of $t$ by $0.207$ in absolute value, using the equal multiplicities upon passing to the power.

For $B_m(z)=(1+z)(1+z^m)$, $2\le m\le8$, the four monomials have distinct exponents at most nine. Hence $\mathbb E|B_m(e^{i\theta})|^2\ge4-12\cdot0.207>1.51$. This random variable is at most $16$. The fraction with $|B_m(e^{i\theta})|>1.1$ is therefore at least $(1.516-1.21)/(16-1.21)>0.02$. The fraction with radius outside $[0.998,1.002]$ is at most $2h_{\rm W}(t)/\log(1.002)<0.001$. Within that interval the evaluation changes by less than $0.04$ on replacing the phase by the whole conjugate, since $\sup_{|z|\le1.002}|B_m'(z)|\le1+8(1.002)^7+9(1.002)^8<19$. Consequently $h_{\rm W}(B_m(t))\ge 0.019\log(1.06)>0.001$. At a successful first index the earlier height upper bound would instead give $18\cdot2^{-20}+(\log N)/k<0.001$ for large $J$, uniformly in the unit. Thus $JH/d>2^{-20}$.

If $H\le\eta_\lambda$, this gives $d/J<1/16$ and hence $r^J\le1/16$ at the contracting conjugate from Dimitrov's bound. Also $\lambda r^2\ge\sqrt\lambda$. For $0<a\le1/16$ one has both $(1+a\cos(2\pi/5))(1-a^2)\ge1+a/5$ and $\sqrt{1+a^2}(1-a^3)\ge1+a^2/3$. Thus the three-angle or four-angle estimate contradicts an ordinary output, uniformly for large $J$, since $d\le J$ and $(\sqrt\lambda)^J$ dominates $\log(2J)$. This establishes the explicit threshold.

## One common marked factor and the exceptional primes

Write $F(T)=[(1+T^j)(1+T^{mj})]^k-G(T)$ for any successful identity. This polynomial is nonzero since the coefficient at $T^j$ in the power equals $k\ge2$. In the indicated dyadic range all hosts have degree at most $`N_*=(\log X)^{o(1)}`$, coefficient sum in absolute value at most $`4^k+N_*`$, and log Mahler measure $(\log X)^{o(1)}$. Fix a primitive irreducible integer factor $f$ of the first successful host vanishing at the mark $x$. Such a factor exists since the coefficients are smaller than $p$ and $x\ne0$. Every subsequent successful host is divisible by this same $f$ in characteristic zero. Indeed for a nonzero resultant one has
```math
       |\mathop{\mathrm{Res}}(f,F)|\le M(f)^{\deg F}\|F\|_1^{\deg f},
```
whose logarithm is $(\log X)^{o(1)}<\log p$, whereas the common reduction would force $p$ to divide it. This observation also applies to more matches if they lie within the same degree and coefficient bounds. A cyclotomic $f=\Phi_e$ would give $`\mathop{\mathrm{ord}}(x)\le e\le2(\deg f)^2<p^{1/3}`$. Thus every root $\alpha$ of $f$ is nontorsion and satisfies all four native matches.

If $\alpha$ is a unit, the preceding obstruction gives $H\ge\eta_\lambda$. The finite-word atom estimate supplies at least $\exp(n I(\eta_\lambda))$ different native endpoints at every width $n$, with $I$ increasing and positive. If $\alpha$ is not an algebraic unit, all $2^n$ binary words are distinct: any collision would give a signed relation which, after trimming and normalizing, is monic with constant term $\pm1$. This deals with nonmonic factors as well.

For uniform transfer enumerate all test hosts over the dyad and their irreducible factors. They number at most $`2^{N_*}(\log X)^{o(1)}=X^{o(1)}`$ since $`N_*=o(\log X)`$. Take $n_0=\lfloor\log_2X\rfloor$ and choose a target list of $\lceil(2X)^{c_\lambda}\rceil$ distinct native representatives of width $n_0$ for each factor that has that many. Such a list exists for every passing nontorsion factor if $c_\lambda<\min(1,I(\eta_\lambda)/\log2)$. For each pair difference $R$, exclude the primes dividing the nonzero resultant $`\mathop{\mathrm{Res}}(f,R)`$. Its log is bounded by $n_0\log M(f)+(\deg f)\log n_0=(\log X)^{1+o(1)}$, giving at most $(\log X)^{o(1)}$ prime divisors of dyadic size. The number of excluded primes is thus $X^{2c_\lambda+o(1)}$. On every other prime all listed representatives at a marked factor remain distinct. The natural prime width contains $n_0$ positions, proving the stated support bound. [A related finite representative sieve](a-fixed-power-expansion-test-on-macroscopic-subset-sums.md#the-loss-and-the-degree-at-an-individual-prime)

The sufficient pattern is sparse among arbitrary high-order marks. At every prime in the dyad, at most $X^{o(1)}$ multipliers pass even one of these fixed-menu tests, since each of the $X^{o(1)}$ nonzero host polynomials has at most $`N_*`$ roots modulo $p$. Each host remains nonzero modulo $p$ by its coefficient at $T^j$. Nevertheless, with proportion $1-o(1)$ over multipliers the natural support is at least $p/O((\log p)^2)$. Indeed the expected number of ordered pairs with the same reading is at most $2^n+4^n n/(p-1)$ by the degree bound on each nonidentical pair difference. Markov's inequality and Cauchy–Schwarz give the claim, as $2^n\asymp p$. At most $O(p^{2/3})$ multipliers have order at most $p^{1/3}$ by summing the counts of possible orders. Thus high order alone cannot force the pattern, even at marks with nearly full ordinary support.

## Positive density of the four matches at fixed Salem sources

For a fixed Salem source let $\zeta_i$ denote one root in every nonreal conjugate pair. The tuples $(\zeta_i^J)_i$ equidistribute on the full torus. Take a small open box about the point where each coordinate is $e^{2\pi i/7}$. For $h=1,2,3,4$ take $m=3,5,8,6$, respectively, so $hm\equiv3\bmod7$. Since $2|1+e^{6\pi i/7}|=4\sin(\pi/14)<1$, the box can be chosen such that all four products contract at every neutral place. It has positive Haar mass. When $\lambda\le\beta$, for each of these $J$ the contracting real readings after powering have upper limit at most $e<(1-\beta^{-1})^{-1}$ and stay at least one. The fixed-source interval theorem represents all four powers within the required output widths for large $J$. When $\lambda>\beta$ the contracting real readings tend to infinity uniformly over the finite menu. The transfer norm is $o(p)$ at the whole range of indices since its logarithm is $(\log X)^{o(1)}$. Equidistribution on the interval of eligible indices follows by discarding an initial segment of relative size tending to zero. This proves the positive density and eventual exclusion claims. [Equidistribution, uniform interior lemma, and transfer bounds](which-ordinary-salem-sums-have-ordinary-binary-powers.md#how-long-an-unstable-sum-can-keep-passing)


## Which roots of unity imitate the four growing-menu matches

At a fixed cyclotomic source of order $e$, write $g=\zeta_e^{hJ}$. For each $h$, the set of possible $(1+g)(1+g^m)$ is finite. For all sufficiently large $J$ any success requires the native input to be zero or a root of unity. Indeed a nonzero algebraic integer of positive height has some conjugate of modulus $>1$, while every cyclotomic binary output has modulus at most its width $N$ and $(\log N)/k\to0$ uniformly even in the growing menu. Conversely zero always has an ordinary representation. Every root of unity in $\mathbb Q(\zeta_e)$ is $\pm\zeta_e^a$, so each power has an ordinary representation on at most $e$ sites for $e\ge2$, using the sum of the other $e-1$ residues to represent a negative sign. For $e=1$ the input is four and the test fails. The transfer to finite prime roots of order $e$ follows by the same norm bound as before.

There is some integer $m\ge2$ giving zero exactly when $g$ has even order. A nonzero root of unity $v=(1+g)(1+g^m)$ occurs for some $m$ exactly when $`\mathop{\mathrm{ord}}(g)\in\{3,5,12\}`$. To see necessity consider the vanishing sum of five roots of unity $1,g,g^m,g^{m+1},-v$. A minimal such sum is a regular pentagon up to rotation; then the ratio $g$ of two distinct terms has order five. Otherwise the sum splits into an antipodal pair and a regular triangle. If $-v$ cancels one input, the remaining three inputs include an adjacent pair of ratio $g$, forcing order three. If two inputs cancel along a side of the parallelogram, the input $v$ is zero. The remaining possibility is a diagonal cancellation, with $g^m=-g$ or $g^m=-g^{-1}$. Then $|v|=|1-g^2|=1$, so $g^2$ has order six and $g$ has order twelve. Conversely use $m=2$ at orders three and five, and $m=7$ at order twelve. [Classification of short vanishing sums](https://math.uchicago.edu/~fcale/papers/cyclotomic.pdf)

Consequently, if all four successes must use nonzero inputs, the growing menu at a fixed torsion source passes exactly when $`\mathop{\mathrm{ord}}(\zeta_e^J)=5`$, for all large $J$. Indeed at orders three and twelve for $h=1$, the indices $h=3$ and $h=2$, respectively, have disallowed orders. If zero inputs are allowed, put $`D=\mathop{\mathrm{ord}}(\zeta_e^J)`$. For $8\mid D$ every $h\le4$ leaves an even order. For $v_2(D)=1$ or $2$, the largest power-of-two $h\le4$ strips that power and leaves the odd part, which must be three or five. For odd $D$ only $D=5$ survives all four. Thus the full list is $8\mid D$ or $`D\in\{5,6,10,12,20\}`$. The choices of $m$ are fixed residue classes modulo orders dividing $e$, so the menu includes them eventually.

The same classification holds uniformly over orders $2\le e\le\exp((\log\lambda)J/3)$ for the growing menu at the four indices. In fact the degree of each nonzero nontorsion input is at most $\varphi(e)\le e$. By Dimitrov its house is at least $2^{1/(4e)}$, which to the $`k`$th power exceeds every $N\le 8J(M+1)\lceil\lambda^{4J}\rceil$ in this range since $k/e\ge\exp(2(\log\lambda)J/3)$ and $\log M\le J^{4/3}$. Transfer costs at most $e\log(4^k+N)=o(\log p)$ in log norm for the specified $J=\lfloor(\log\log p)^{2/3}\rfloor$. Suitable residue classes for $m$ can be represented within $[2,M]$ since $e=o(M)$, and output widths exceed $e$.
