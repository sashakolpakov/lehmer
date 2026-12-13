# Dissociated affine combinations of two failing multipliers at the same prime

Let $p$ be a prime, $n=\lceil\log_2 p\rceil$ and $a=\lfloor\log_2 n\rfloor$. Call $x$ eligible if its order is at least $n$. Write $B_a(x)$ for its largest set of positions in $0,\ldots,a-1$ for which each residue gets weight at most one from the nonempty subsets, each subset $S$ contributing $2^{-|S|}$ to its sum. Full dissociation at $z$ means that the first $a$ powers of $z$ have exactly $2^a$ different binary subset sums.

There is an absolute $\delta>0$ such that the following holds at **every sufficiently large prime**. Suppose $x,y$ are eligible and both weighted ranks are at most $\delta a$. Then $x+y$ has full dissociation whenever $x+y\ne0$ and $x/y$ has order different from three. There is a version for the entire integer span of each pair.

The two multipliers have native algebraic unit labels $\alpha,\beta$ of degrees $d_x,d_y$, respectively, chosen at a common place over $p$. Put $D=[\mathbb Q(\alpha,\beta):\mathbb Q]\le d_xd_y$. For any nonzero integers $u,v$ with $|u|,|v|\le p^{1/(4aD)}$, set $A=|u|$, $B=|v|$ and $w=\mathop{\mathrm{sgn}}(uv)x/y$. The whole prefix at $ux+vy$ is dissociated outside the following explicit possibilities.

* $w=-1$ and $|A-B|\le1$.
* $w$ has order three and $A=B=1$.

In both cases the linear combination is zero or a root-of-unity multiple of $y$. A test using the smaller coefficient range $p^{1/(4a d_xd_y)}$ needs only the two degrees. This concerns the internal structure of the exceptional set, including individual primes on which it may be nonempty. [Native degree and measure bounds at this width](the-polynomial-of-all-failing-weighted-power-masks.md) · [Earlier one-variable rational images](../2026-12-09/when-a-rational-function-of-a-small-unit-separates-all-binary-words.md)

## Small-height units and signed binary differences

Write $h$ for absolute logarithmic Weil height. There exists $\eta>0$ with the following property. Take algebraic units $\alpha,\beta$ of heights at most $\eta$, at least one nontorsion, and nonzero integers $u,v$. Normalize signs by putting $\gamma=\mathop{\mathrm{sgn}}(uv)\alpha/\beta$. Apart from an overall sign, $u\alpha+v\beta=\beta(A\gamma+B)$. Except for the two cases above with $\gamma$ in place of $w$, this number is nonzero and is not the root of any nonzero signed binary difference. Such a difference, after removing an initial power and choosing the leading sign, has coefficients in $`\{-1,0,1\}`$ and leading and constant coefficients of modulus one. All its roots are units with modulus strictly between $1/2$ and $2$, by the finite geometric series applied at both ends.

Prove the assertion by contradiction along a sequence with both heights tending to zero. Pass to a subsequence on which $\gamma$ is either fixed torsion or tends strictly through algebraic numbers, meaning every given number occurs only finitely many times. This dichotomy follows since $h(\gamma)\to0$ and a fixed element of height zero is torsion. In the strict case the conjugates of $\gamma$ tend in distribution to Haar measure on the unit circle. Over the embeddings of the compositum the same is true, since each conjugate occurs equally often. Also $|\beta|$ is near one outside a fraction tending to zero of those embeddings, by $\mathbb E|\ln|\sigma\beta||=2h(\beta)$. If $A=B=1$, choose a conjugate of $\gamma$ in a small fixed disk about $-1$ with $|\beta|$ near one. The resulting conjugate of $u\alpha+v\beta$ has modulus less than $1/2$. If $A+B\ge3$, use the disk $|\gamma-1|<1/10$ and $|\beta|>9/10$. At this embedding the modulus is at least $(9/10)^2(A+B)>2$. This works also for unbounded integer coefficients. The sole exact cancellation would require $\gamma=-B/A$, a rational unit, hence $\gamma=-1$. [Bilu's equidistribution theorem](https://people.math.harvard.edu/~demarco/Math295/Bilu_equidistribution.pdf)

Now suppose $\gamma$ is a fixed root of unity of order $Q$. At $Q=1,2$ the factor $A\gamma+B$ is an integer and can give a root of a signed difference only if its magnitude is one. Zero and magnitude one give exactly the stated exception for $Q=2$. At $Q=3$ and $A=B=1$, the factor is a root of unity. At $Q=4$ and $A=B=1$ the factor has norm two in $\mathbb Q(i)$ and is a nonunit even after extension. In all remaining cases choose the embedding $\gamma\mapsto e^{2\pi i/Q}$, so that the resulting radius $R=|A\gamma+B|$ satisfies $R>\sqrt2$. Indeed $R^2=A^2+B^2+2AB\cos(2\pi/Q)$. For $Q=3$ and $(A,B)\ne(1,1)$ it is at least three, and for $Q\ge5$ the choice $A=B=1$ already gives $R\ge2\cos(\pi/5)>\sqrt2$.

If $A+B$ is unbounded, $R$ tends to infinity along a subsequence since $Q\ge3$ is fixed and $R^2\ge A^2+B^2-AB$. The conjugates of $\beta$ over the prescribed embedding of $\mathbb Q(\gamma)$ tend to Haar measure on the unit circle by small-point equidistribution over a fixed number field. Here $\beta$ is nontorsion, since at least one of the two units is nontorsion and their ratio is torsion. Its height tends to zero, so its sequence is strict. Thus an embedding with $|\beta|>9/10$ rules out unbounded $R$. For bounded $A,B$ pass to a constant pair. The same equidistribution then gives conjugates of $u\alpha+v\beta$ arbitrarily close to $iR$ (up to the overall sign). [Equidistribution over a fixed number field, Corollary 2.10](https://sites.math.northwestern.edu/~demarco/preperiodic.pdf#page=10)

An open neighborhood of $iR$ for $R>\sqrt2$ excludes all signed differences, uniformly in their degree. Normalize a putative polynomial by its leading term. At $iR$ the real part of the resulting $1+\sum_{j\ge1}e_j(iR)^{-j}$ is at least $1-1/(R^2-1)>0$, since only even powers affect it. A single neighborhood works for all the words: bound the tail uniformly by a geometric series on a closed disk lying in $|z|>1$, then use continuity of the finitely many possible initial words. Negating a root preserves the signed-word root set. This proves the small-height assertion.

## Reducing at the original prime

A low weighted rank yields a nontorsion monic unit label of degree $d_x\le B_a(x)\le a$ with $\ln M(\alpha)\le12(\ln2)\delta$. The same applies to $y$. Fix a place of a common splitting field over $p$ and choose a lift of each residue root there from the complete monic factorization. Take $\delta<1/12$ so small that both absolute heights are at most $\eta$ and both log measures are at most one. Every conjugate of either lift has modulus at most $e$. If the prime-field image $z=ux+vy$ had a binary collision among $m$ sites, a nonzero signed word $W$ of degree below $m$ would vanish there. A nonzero algebraic integer $W(u\alpha+v\beta)$ would have norm divisible by $p$ and satisfy
```math
   \ln |N(W(u\alpha+v\beta))|
       \le D\big(\ln m + m\ln(e(|u|+|v|))\big).
```
Thus full dissociation holds at **any** width $m$ for which the right side is strictly below $\ln p$, outside the stated exceptions. In particular the proposed box works at $m=a$ since $D\le a^2$ and $a^3=o(\ln p)$. This reasoning includes a zero residue as soon as the width is at least two. If the native ratio has torsion order $Q$, its degree satisfies $\varphi(Q)\le D$, hence $Q\le2D^2<p$. Reduction preserves its exact order. These observations pass the two exceptions to the specified data in the cyclic group.

The cube-root exception actually persists under a hypothetical failure of the uniform positive fraction. Take a nontorsion unit $\alpha$ of arbitrarily small log measure and a primitive cube root $\zeta$. Both $\zeta\alpha$ and $(1+\zeta)\alpha$ have log measure at most $2\ln M(\alpha)$, by adjoining $\zeta$ and using its modulus one together with that of $1+\zeta$. Choose this measure small enough for all three to have limiting weighted density below a prescribed positive cutoff, by the usual integral embedding count for subset sums. At large primes splitting completely in their fixed common normal closure, the three reductions inherit the upper rank bound by dividing their prefixes into fixed finite tiles. Their orders exceed $n$ for all sufficiently large such primes, from $p\le2^{\deg f} M(f)^r$ applied to each fixed source and $M(f)<2$. Thus an entire triple $x,y,x+y$ can be exceptional at a common prime with $x/y$ of order three. [Finite tiles and native support bound](the-polynomial-of-all-failing-weighted-power-masks.md)

## An explicit grid around a single multiplier

For one eligible $x$ with $B_a(x)\le10^{-5}a$ and native label of degree $d$, set $L=\lfloor p^{1/(4ad)}\rfloor$. For every sufficiently large prime, all the $4L^2$ elements
```math
                   ux+v,\qquad 1\le|u|,|v|\le L ,
```
are distinct, and each gives $2^a$ distinct subset sums on its first $a$ powers. This statement has an explicit rank cutoff independent of the qualitative two-multiplier height constant.

To see this set $H=\ln M(\alpha)\le12(\ln2)10^{-5}<0.000084$. Voutier's inequality $H>2/(\ln(3d))^3$ gives $d>10^{11}$. Every conjugate has modulus between $e^{-H}$ and $e^H$. We show that at least one conjugate lies within $1/4$ of each of $1,-1$. [Voutier, Corollary 2](https://arxiv.org/pdf/1211.3110#page=4)

For the angular bound fold the conjugates $\alpha_j$ into the closed disk by putting $z_j=\alpha_j$ inside and $z_j=1/\overline{\alpha_j}$ outside. Put $t=e^{-1/d}$. Expanding $-\ln|1-t^2z_i\bar z_j|$ and summing shows that
```math
 \sum_{k\ge1}\frac{t^{2k}}k\left|\sum_j z_j^k\right|^2
                  \le d\big(\ln d+2+2H\big).
```
Indeed the diagonal costs at most $d\ln d$. Off the diagonal use $|1-t^2 w|\ge t^2|1-w|$ for $|w|\le1$. The folded distance satisfies $|1-z_i\bar z_j|\ge |\alpha_i-\alpha_j|/(\max(1,|\alpha_i|)\max(1,|\alpha_j|))$. The integral discriminant has modulus at least one, the denominators cost $2(d-1)H$ and the scale $t^2$ costs at most $2d$. [Discriminant proof of the folded distance inequality](../2026-12-11/how-many-independent-additive-coordinates-many-slow-multipliers-require.md#the-gram-estimate)

Since $\sum_j-\ln|z_j|=2H$, the angular moment of order $k$ has absolute mean at most
```math
 e^{k/d}\sqrt{k(\ln d+2+2H)/d}+2kH/d < 1/3000
                 \qquad (1\le k\le256).
```
The displayed expression is decreasing for $d\ge10^{11}$ at fixed $k,H$ and the inequality follows at $k=256$, $H=0.000084$. The Fejér kernel $|1+\cdots+e^{255i\theta}|^2/256$ therefore has mean over the conjugate phases, around any chosen center, at least $1-255/3000$. Outside an angular distance of $1/5$ it is at most $1/(256\sin^2(1/10))<1/2$. Hence a phase lies within $1/5$ of the center. Including the radial deviation gives the claimed Euclidean distance less than $1/4$.

For $|u|=|v|=1$ take a conjugate near $-v/u$ to make $|u\alpha_j+v|<1/2$. For $|u|+|v|\ge3$ take a conjugate near $\mathop{\mathrm{sgn}}(uv)$ and obtain modulus greater than $3(|u|+|v|)/4>2$. These native affine combinations are nonzero since $\alpha$ is nontorsion and irrational. Transfer their dissociation by the preceding norm bound with $D=d$. If two grid points agreed modulo $p$, the native linear difference would have norm at most $(2L(e+1))^d<p$. It would be zero, forcing the two coefficients to agree separately by the irrationality of $\alpha$. This proves the cardinality as well.

## Two terms drawn from one original power list

There is also an absolute $c>0$ with the following guarantee. At an eligible $x$ of weighted rank $b\le10^{-5}a$, put $T=\lfloor c d a/b\rfloor$. For all distinct $0\le i,j\le T$ and all integers $1\le |u|,|v|\le p^{1/(4ad)}$, the first $a$ binary powers at $ux^i+vx^j$ have $2^a$ distinct sums. In particular just the unordered pairs $i<j$ with coefficients one give $\binom{T+1}{2}$ **distinct** fully dissociated multipliers. One may restrict to $i,j<a$ to use only sites in the original list.

Indeed $H\le12(\ln2)b/a$. Choose $c>0$ with $12(\ln2)c<\eta$. The lifts $\alpha^i,\alpha^j$ then have absolute heights at most $TH/d<\eta$, and their ratio is nontorsion. The preceding native theorem gives dissociation for all these combinations. For the transfer put $L=\lfloor p^{1/(4ad)}\rfloor$. At each embedding the absolute value of a signed word at $u\alpha^i+v\alpha^j$ is at most $a(2L)^a\max(1,|\alpha|)^{aT}$. Its norm is consequently at most $a^d(2L)^{ad}e^{aTH}<p$.

For distinctness of the pair sums, any modular equality lifts by the bound $4^d e^{TH}<p$. Here the small measure makes the minimal polynomial reciprocal by Smyth's theorem. Its inversion automorphism preserves any native equality of pair sums and gives equality of the inverse sums as well. The common sum is nonzero because the ratio of two different powers is nontorsion. Dividing the sum by its inverse sum recovers the product. The two summands are now determined as an unordered pair by their sum and product. [Smyth's reciprocal criterion](https://doi.org/10.1112/blms/3.2.169)

## Bounded signed sums of powers of one source

For each fixed $s\ge2$ there is a $c_s>0$ for which the preceding pointwise result holds also for every integer linear combination of between two and $s$ **distinct** powers with nonzero coefficients at most $p^{1/(4ad)}$ in magnitude and exponents at most $T_s=\lfloor c_s d a/b\rfloor$. Moreover all ordinary subset sums of up to $s$ positions in $0,\ldots,T_s$ are distinct. In particular the subset sums on exactly $s$ such sites give $\binom{T_s+1}{s}$ distinct multipliers with fully dissociated power lists at the same prime. The constants may decrease with $s$.

Here are the native details. For fixed arity $l$ consider distinct exponents $i_1,\ldots,i_l$ at a nontorsion unit $\alpha$, with $\max_j i_j h(\alpha)$ tending to zero along a sequence. The conjugate phases of $(\alpha^{i_1},\ldots,\alpha^{i_l})$ converge along a subsequence to Haar measure on a connected subtorus. Indeed, by a diagonal choice, for each integer vector $v$ the relation $\sum v_j i_j=0$ has a constant eventual truth value. The vectors giving eventual zero form a saturated sublattice $\Lambda$ of $\mathbb Z^l$. On it the associated Fourier moments are one. On every other vector the algebraic numbers $\alpha^{\sum v_j i_j}$ are nontorsion of heights tending to zero, so their first phase moments tend to zero by one-dimensional equidistribution. These are precisely the Fourier moments of Haar measure on the annihilator of $\Lambda$. The coordinates have radial parts tending to one in probability by the unit height identity, and so they have the same joint weak limit. On the limiting torus the coordinate characters are distinct, since the exponents were pairwise distinct. At most one character is constant.

Let $P$ be an integer linear combination of these distinct characters. If its integer coefficients become unbounded, divide by their Euclidean norm and pass to convergent normalized coefficients. Orthogonality gives squared Haar norm one for the limit. Some open set thus gives the original combination modulus above two for all sufficiently late inputs, using weak convergence and bounded normalized coefficients. With bounded integer coefficients, pass to one fixed coefficient vector. Its squared Haar norm equals the sum of the squared coefficients, which already exceeds four when any coefficient has magnitude at least two and there are at least two terms, or whenever there are at least five terms. For two unit coefficients the ratio of the two distinct characters is surjective onto the circle. Thus $P$ vanishes somewhere on the torus and some open set has $|P|<1/2$.

For three or four unit coefficients, consider the Fourier expansion of $|P|^2$. The largest difference of two exponents in a generic linear ordering of the free character lattice occurs exactly once, and carries coefficient of magnitude one. At four sites this gives $\int |P|^4\ge 16+2$, so $\sup |P|^2\ge 18/4>4$. At three sites all six oriented differences are distinct unless the three character exponents form an arithmetic progression. In the distinct case $\int |P|^4=9+6$ gives $\sup |P|^2\ge5$. In the progression case, after removal of a unit character the polynomial is $e_0+e_1 z+e_2 z^2$ with $z$ ranging over the circle and each $e_j$ a sign. If $e_0=e_2$, one of $z=1,-1$ gives modulus three. If $e_0=-e_2$, taking $z=i$ gives squared modulus five. Thus for every combination with at least three sites an open set on the limiting torus has modulus above two. In the two-site case it suffices to avoid exact zero as well, which follows from the nontorsion ratio. Weak convergence gives a conjugate in the corresponding strict region, contradicting a signed-word root. By contradiction this holds uniformly once $\max i_j h(\alpha)$ is sufficiently small depending only on $s$.

For distinctness of the site subset sums, any nonzero signed difference has at most $2s$ sites. Its limiting squared Haar norm is the number of its terms. It cannot vanish identically at the conjugates for arbitrarily small $\max i_j h(\alpha)$. Take $c_s$ small enough for both conclusions and transfer at the prime as above, replacing $2L$ in the norm bound by $sL$ for coefficient cutoff $L$. These sparse input sets lie in the prescribed original list when the chosen exponents are further restricted to be less than $a$.

## A polynomial dependence on the number of terms

One may take $`c_s=c_*/(s^2\ln^4(2s))`$ for a single absolute $`c_*>0`$. This also allows growing arities, whenever there are enough positions in the prescribed interval. The following estimate explains the dependence.

For any nontorsion algebraic unit $z$ with $h(z)\le t$ and $0<t<1/10$, the absolute mean of its conjugate phases is
```math
                  O\big(\sqrt t\,\ln^2(2/t)\big).
```
Indeed put $e=\deg z$. The folded discriminant estimate above at frequency one bounds the mean by $e^{1/e}\sqrt{(\ln e+2)/e+2h(z)}+2h(z)$. Here $e\ge2$. If $e\ge1/t$ then $\ln(2e)/e\ll t\ln(2/t)$. Otherwise Voutier's bound $e h(z)>2/\ln^3(3e)$ gives $1/e\ll t\ln^3(3/t)$, whence $\ln(2e)/e\ll t\ln^4(3/t)$.

Let $T h(\alpha)=t$ and choose distinct sites $i_j\in[0,T]$, with at most $s$ terms. Take arbitrary real coefficients $w_j$ of Euclidean norm one. For a uniform embedding write $\sigma\alpha=r e^{i\theta}$ and $Y=\sum_j w_j e^{i i_j\theta}$. Every off-diagonal moment in its mean square is the first phase moment of a nontorsion power of height at most $t$. Thus
```math
 \mathbb E|Y|^2\ge 1-O(s\sqrt t\,\ln^2(2/t)),\qquad |Y|^2\le s.
```
Discard embeddings with $T|\ln r|>1/(100\sqrt s)$. They have probability at most $`200\sqrt s\,t`$, since $\mathbb E|\ln r|=2h(\alpha)$. Their total contribution to the mean square is at most $200s^{3/2}t$. At every remaining embedding the value of $\sum_j w_j(\sigma\alpha)^{i_j}$ differs from $Y$ by at most $\sqrt s(e^{1/(100\sqrt s)}-1)<1/50$. Choosing $t\le C/(s^2\ln^4(2s))$ with a sufficiently small absolute $C$ bounds both losses in mean square by $1/100$ each, uniformly in $s$. Some remaining embedding therefore gives
```math
         \left|\sum_j w_j(\sigma\alpha)^{i_j}\right|
                          \ge \sqrt{0.98}-1/50>0.96 .
```
After rescaling, every integer vector of squared norm at least five gives a conjugate of modulus greater than two. The remaining vectors with two or more sites have at most four sites, covered by the fixed-arity proof with an absolute threshold. The same positive bound for any coefficient vector also proves distinctness for $s$-subset sums, applying it with $2s$ in place of $s$. Shrinking $`c_*`$ absorbs this change and the factor $12\ln2$ in passing to $T_s$. In the finite-field transfer $s\le T_s+1$ whenever this many sites occur. Since $T_s\le O(ad/b)\le O(a)$ by $d\le b$, the factor $s$ in the coefficient norm contributes only $O(a^2\ln a)=o(\ln p)$, uniformly in the arity.

These results constrain the additive neighborhoods of each individual failing multiplier. The original uniform lower bound on $B_a(x)/a$ remains open.
