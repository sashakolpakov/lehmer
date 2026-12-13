# The coefficient cost of transferring a fast binomial walk to the original word

For an algebraic unit $\alpha$ of degree $d$ and $\beta\in\mathbb Z[\alpha]$, let $U_n(\beta)=\sum_{j<n}\epsilon_j\beta^j$ with independent fair binary digits. The original coefficient box is
```math
 D_{n,B}(\alpha)=\left\{\sum_{j=0}^{n-1}a_j\alpha^j:a_j\in\mathbb Z,\ |a_j|\le B\right\}.
```
For $0<q\le1$ fixed, let $B_q$ be the least integer $B\ge1$ for which a translate of this box contains probability at least $q$ under $U_n(\beta)$. At every fixed $\alpha,\beta$ one has
```math
 \lim_{n\to\infty}\frac{\ln B_q}{n}
 =\Delta(\alpha,\beta)
 =\max\left(0,\ \max_\sigma[\ln^+|\sigma\beta|-\ln^+|\sigma\alpha|]\right).
 \tag{1}
```
Here $\sigma$ ranges over embeddings of $\mathbb Q(\alpha)$, and $\ln^+|w|=\ln\max(1,|w|)$. When $\ln M(\alpha)\to0$ along nontorsion units, **every** binomial $\beta=\alpha^k\pm\alpha^l$, $k>l\ge0$, has $\Delta\ge\ln2-o(1)$ uniformly in both exponents. For $\beta=1+\alpha$ the opposite inequality $\Delta\le\ln2$ holds at every $\alpha$. Thus the elementary Pascal expansion of $U_n(1+\alpha)$ has the optimal leading exponential coefficient cost along any sequence of small units. The assertion applies even when only a fixed positive fraction of the words is required.

These statements treat representations in the native number field. The transfer cost for ordinary modular representations at the same width is computed below. The earlier affine-lane obstruction bounds how many individual neighboring powers can fit into a bounded-digit box. Here the target is the distribution of all binary words in those powers. [Earlier affine-lane estimate](../../solved-conjectures/research/lehmer-mahler-measure/why-a-fast-neighbor-cannot-supply-a-geometric-lane-at-a-slow-multiplier.md#how-many-neighbor-powers-the-original-signed-sums-can-contain)

## Interpolation and rounding

Fix a binary endpoint $v=U_n(\beta)$, with $n\ge d$. Its conjugate at $\sigma$ has modulus at most $n\exp(n\ln^+|\sigma\beta|)$. By interpolation at the distinct conjugates of $\alpha$, choose real polynomials $L,R$ of degree below $d$. At each nonexpanding embedding prescribe $L(\sigma\alpha)=\sigma v$ and $R(\sigma\alpha)=0$. At each expanding embedding prescribe $L(\sigma\alpha)=0$ and $R(\sigma\alpha)=(\sigma\alpha)^{d-n}\sigma v$. The prescribed data commute with complex conjugation, which makes both interpolants real. The inverse Vandermonde matrix and the factors $|\sigma\alpha|^d$ depend only on $\alpha$. Every coefficient of $A=L+T^{n-d}R$ is therefore bounded by $C_\alpha n e^{n\Delta}$.

Take an integral power-basis representative $A_0$ of $v$ of degree below $d$; this exists because $\beta\in\mathbb Z[\alpha]$ and $\alpha$ has monic minimal polynomial $P$. The real polynomial $A-A_0$ vanishes at all the roots of $P$, hence equals $P V$ with $\deg(PV)<n$. Round the coefficients of $V$ to the nearest integers. The resulting $A_0+P\widetilde V$ represents $v$, has degree below $n$, and its coefficients differ from those of $A$ by at most $`\|P\|_1/2`$. This proves the upper bound in (1) for every word, with translation zero.

For the lower bound suppose $\Delta>0$. Choose an embedding realizing it, write $z=\sigma\alpha$, $w=\sigma\beta$, so $|w|>1$, and let $L$ now be a positive integer with $|w|^L\ge3$. A translate of the coefficient box has image in a disk of radius $R=B n\max(1,|z|)^{n-1}$. Condition on all bits except those at indices $j$ in one progression of step $L$ above $j_0=\max(0,\lceil\ln(8R)/\ln|w|\rceil)$. Any two different choices on that progression differ in value by at least $|w|^{j_0}/2>2R$, by domination at the highest changed index. Thus the chance of the disk is at most $2^{-\lfloor(n-j_0)_+/L\rfloor}$ for every center. If $\ln B\le(\Delta-\varepsilon)n$, then $n-j_0\ge(\varepsilon n-O(\ln n))/\ln|w|$, so the chance tends to zero exponentially. If $\Delta=0$ the lower bound follows from $B\ge1$. This proves (1).

## No pair of powers lowers the native rate

Suppose $H=\ln M(\alpha)\to0$ over nontorsion units. Smyth's theorem makes every sufficiently small source reciprocal. Consequently, if $z$ is one conjugate of $\alpha$, then $1/\bar z$ is another. For $m=k-l\ge12d$, Dimitrov supplies a conjugate $|z|\ge2^{1/(4d)}$ and we have $|z^l(z^m\pm1)|\ge7$. All conjugates have modulus at most $e^H$. [Smyth's theorem](https://doi.org/10.1112/blms/3.2.169) · [Dimitrov's house bound](https://annals.math.princeton.edu/articles/22975)

For $1\le m<12d$, the non-torsion number $\alpha^m$ has logarithmic Weil height at most $12H\to0$. Its degree tends to infinity, so its conjugates approach Haar measure on the unit circle by Bilu's theorem. For the plus sign choose a conjugate $z$ of $\alpha$ with $z^m\to1$, and for the minus sign choose one with $z^m\to-1$. If $|z|<1$, replace $z$ by $1/\bar z$. This preserves convergence to the same specified point and now $|z|^l\ge1$ for every $l$. Therefore $|z^k\pm z^l|\ge2-o(1)$ at a conjugate of modulus at least one. The argument applies to every sequence of exponents, so the bound is uniform. Since $\ln^+|z|\le H$, (1) gives the asserted lower rate. For $\beta=1+\alpha$ one has $|1+z|\le2\max(1,|z|)$ at every embedding. [Bilu's equidistribution theorem](https://people.math.harvard.edu/~demarco/Math295/Bilu_equidistribution.pdf)

There is also a bound when the source and the width vary together. For each fixed $0<\varepsilon<\ln2$, all sufficiently small $H$ and sufficiently large $n$ (with cutoffs depending only on $\varepsilon$), the probability of *any* translated original box with $B\le e^{(\ln2-\varepsilon)n}$ is at most $e^{-\varepsilon n/20}$ for every such binomial. Indeed the preceding conjugate can be taken with $\ln|w|\ge\ln2-\varepsilon/8$ and $|w|\ge\sqrt3$, while $\ln^+|z|\le H<\varepsilon/8$. In the high interval $j\ge (1-\varepsilon/(4\ln2))n$ every other site can be used. The smallest $|w|^j$ exceeds $4Bn\max(1,|z|)^{n-1}$ for all sufficiently large $n$ by these inequalities. At least $\varepsilon n/(8\ln2)-2$ free bits therefore have pairwise separated outcomes after conditioning, as in the proof of (1).

## Allowing an arbitrary native dilation

Suppose the binary powers of $\beta$ are dissociated at every width, as proved for the binomials on sufficiently small sources. Let $B_q^{\rm aff}$ be the smallest cap for which $\lambda U_n(\beta)+a\in D_{n,B}(\alpha)$ has probability at least $q$, for some $a$ and $\lambda\ne0$ in $\mathbb Q(\alpha)$. Write $h$ for absolute logarithmic Weil height. Then at fixed $\alpha,\beta$ and $0<q\le1$,
```math
 \lim_{n\to\infty} n^{-1}\ln B_q^{\rm aff}=[h(\beta)-h(\alpha)]_+ .
 \tag{4}
```
In fact if $r=\lceil\log_2(2/q)\rceil\le n$, the following estimate holds at finite width, with no dependence of the constants on the degree or the binomial exponents:
```math
 \ln(4Bn)\ge(n-3r)h(\beta)-n h(\alpha)-r\ln3-2\ln r .                \tag{5}
```
One may even allow a complex scalar and translation at a chosen embedding. Once two distinct native endpoints are captured, their corresponding nonzero box difference forces the scalar into the number field.

To see the lower bound, a captured family has more than $2^{n-r}$ words, so two words in it agree on all bits beyond the first $r$. Their difference is $W(\beta)\ne0$ for a signed word of width $r$, by dissociation. We have $\lambda W(\beta)\in\mathbb Z[\alpha]$. Put $w_\sigma=|\sigma W(\beta)|$ and $E_\sigma=\ln^+|\sigma\beta|$. The signed polynomial bound and the integral norm give
```math
 \sum_\sigma\ln^- w_\sigma\le\sum_\sigma\ln^+ w_\sigma
 \le d\ln r+rd h(\beta),\qquad
 \ln|N\lambda|\ge -d\ln r-rd h(\beta),
```
where $\ln^- w=\max(0,-\ln w)$. At this pair of words, $|\sigma\lambda|w_\sigma\le2Bn\exp(nT_\sigma)$ with $T_\sigma=\ln^+|\sigma\alpha|$.

When $E_\sigma>0$, take $L_\sigma=\lceil\ln3/E_\sigma\rceil$. If $n>rL_\sigma$, reserve $r$ sites in the last $rL_\sigma$ positions in steps of $L_\sigma$. Their choices give endpoint separation at least $\exp((n-rL_\sigma)E_\sigma)/2$ before dilation. If after dilation all choices were separated by more than the diameter of the box image, the mass captured would be at most $2^{-r}<q$. Hence $4Bn\exp(nT_\sigma)\ge |\sigma\lambda|\exp(nE_\sigma-r(\ln3+E_\sigma))$. At the other embeddings $nE_\sigma\le r(\ln3+E_\sigma)$, including $E_\sigma=0$. Use the pair of words there. Altogether
```math
 \ln(4Bn)+nT_\sigma\ge\ln|\sigma\lambda|+nE_\sigma
                    -r(\ln3+E_\sigma)-\ln^- w_\sigma .
```
Sum over the embeddings and apply the two norm bounds to obtain (5).

For the upper bound in (4), put $v=h(\beta)-h(\alpha)$. The conjugate-symmetric log vector $n(v-E_\sigma+T_\sigma)$ sums to zero because $\alpha,\beta$ are algebraic integers. By Dirichlet's unit theorem choose a unit of the order $\mathbb Z[\alpha]$ whose log vector stays within $O_\alpha(1)$ of this vector in every coordinate. The unit group of the order has finite index in the maximal order's unit group, since a positive multiple of the maximal order lies in the conductor and units congruent to one modulo this multiple belong to the order together with their inverses. Using this unit for $\lambda$ keeps $\lambda U_n(\beta)$ integral in the original order. The interpolation and rounding argument above gives $B\le C_\alpha n\exp(n[v]_+)+O_\alpha(1)$ for all endpoints. Equation (5) at fixed $q$ proves (4).

For every reciprocal nontorsion unit $\alpha$, the height of every $\beta=\alpha^l(1\pm\alpha^m)$ with $l\ge0$, $m\ge1$ satisfies the uniform bound
```math
 h(\beta)\ge h(1\pm\alpha^m)\ge\tfrac14\ln((1+\sqrt5)/2)>0.12.        \tag{6}
```
For the first inequality pair the embeddings taking $\alpha$ to $z,1/z$. Write $t=\ln|z|$ and $A=\ln|1\pm z^m|$. Before multiplication by $\alpha^l$ the two log moduli are $A,A-mt$; after multiplication they are $A+lt,A-(m+l)t$. The sum stays fixed and the absolute difference increases, so the sum of their positive parts increases by convexity. All numbers are integral, hence averaging proves the first inequality. The sign choice $\alpha^k-\alpha^l$ differs from $\alpha^l(1-\alpha^m)$ only by an overall sign and has the same height.

For the second inequality put $\gamma=\alpha^m$, $v=1\pm\gamma$, $v'=1\pm\gamma^{-1}$. The numbers $v,v'$ are nonzero conjugates. They obey $v^{-1}+(v')^{-1}=1$. Equality $v+v'=1$ would give $\gamma+\gamma^{-1}=\pm1$, forcing $\gamma$ to be a root of unity. The Beukers–Zagier integer-sum theorem on $v^{-1},(v')^{-1}$ therefore gives $2h(v)\ge\frac12\ln((1+\sqrt5)/2)$. [Beukers and Zagier, Corollary 2.1](https://webspace.science.uu.nl/~beuke106/heights.pdf#page=3)

In particular, suppose $H\to0$, $n\to\infty$, and $\ln B=o(n)$. Uniformly in $k,l$, the fraction of fast binomial words any one affine native box can capture is at most $e^{-c n}$ for an absolute $c>0$. Indeed if a fraction at least $2^{-n/100}$ were captured, $r\le n/100+2$; the right side of (5) divided by $n$ is then bounded below by a positive constant from (6), while $h(\alpha)\le H\to0$. Thus, at such subexponential caps, a positive-mass representation using translates of one fixed dilated original box needs exponentially many distinct translations. This bounds how often a compression modulo a prime can agree with one chosen native lift, even when one may first change the common scalar.

## Standard digit planes at the reducing prime

Fix a nontorsion unit $\alpha$ of sufficiently small positive log measure $H$, and let $p$ run over its eligible scalar reductions $x$ with $n=\lceil\log_2p\rceil$. Let $v$ be the number of unit-circle conjugates of $\alpha$, with both members of a complex pair counted. Outside a set of primes of relative density zero that may depend on $\alpha$, the following holds for any integer schedules $0\le l<k\le p^{o(1)}$ and either sign. Write $y=x^k\pm x^l$ and $B_q^{\rm mod}$ for the least integer $B\ge1$ for which some affine copy, with nonzero multiplier, of $D_{n,B}(x)$ captures probability at least $q$ under $U_n(y)$. Then
```math
 \lim_{p\to\infty}\frac{d\ln B_q^{\rm mod}}{n}=\ln2-H.                 \tag{2}
```
The fixed-source weighted norm sieve for these binomials gives $C_n(y)\le 2^{-n}[1+n^6(1+k)^4]$ on such a single set: in the proof with the rank catalogue retain just this $P$, whose binomial images have no nonzero signed return. This also gives $p C_n(y)=\exp(o(n))$. For each $B$, before reduction the coefficient box has size at most $C_\alpha B^d e^{nH} n^v$. This follows by bounding its conjugates by $B\sum_{j<n}|\sigma\alpha|^j$ and packing using the nonzero integer norm of a difference. Cauchy–Schwarz bounds the mass of any affine copy by the square root of its size times $C_n(y)$, giving the lower bound in (2). [Fixed-source binary dissociation and the weighted sieve](binary-walks-generated-by-sums-and-differences-of-two-original-powers.md#uniform-reduction-over-the-possible-sources-and-exponents)

Conversely the fixed-polynomial digit coverage theorem gives every residue as soon as $B$ exceeds a fixed coefficient margin depending on $P$ and $B^d e^{nH}n^v\ge C'_\alpha p$. This proves (2) including $q=1$. A signed digit box at cap $B$ is a translate of the box of digits $0,\ldots,2B$. A sum of $t$ ordinary binary planes weighted by $1,2,\ldots,2^{t-1}$ has the exact digit interval $0,\ldots,2^t-1$ at every site. Hence the minimum number of these planes, allowing an affine copy and any fixed captured mass, is asymptotic to $(\ln2-H)n/(d\ln2)$. [Coverage at every reduction of one fixed unit](../../solved-conjectures/research/lehmer-mahler-measure/when-a-bounded-digit-walk-first-covers-the-prime-field.md#coverage-at-every-reduction-of-a-fixed-unit)

## Arbitrary modular weights

A separate bound needs only the cardinality $M=|A|\ge2$ of a set $A\subseteq\mathbb F_p$. Write $s=\log_M p$. The least number $t_{\rm full}$ of arbitrarily weighted copies of $A$ whose sum covers the prime field satisfies
```math
 \lceil s\rceil\le t_{\rm full}
 \le\lceil s\rceil+\lfloor\log_2 s\rfloor+2 .                           \tag{3}
```
The lower bound counts inputs. For the upper bound, use $t=\lceil s\rceil+1$ independent uniform scalar weights in $\mathbb F_p$. Two distinct $t$-tuples have the same weighted sum with probability $1/p$. For some choices the collision probability of the uniform tuple endpoints is therefore at most $1/p+M^{-t}$. Any zero weights can be replaced by nonzero weights without reducing the size of the sumset, by choosing a translate of each old set. Cauchy–Schwarz gives a covered fraction at least $1/(1+p M^{-t})$, leaving at most $1/M$ of the field missing.

If the current hole set is $T$, adding another dilate of $A$ leaves at most $|T|^2/p$ holes for some nonzero weight. Indeed two fixed distinct members of $A$ give two translates whose hole intersection, up to translation, is $T\cap(T+w)$; averaging over $w\ne0$ gives $|T|(|T|-1)/(p-1)\le |T|^2/p$. Thus each extra weight can square the missing fraction. After $\lfloor\log_2 s\rfloor+1$ such steps the number missing is below one, proving (3).

Take $A=S_n(x)$ and assume $p C_n(y)=\exp(o(\ln p))$. To capture any fixed positive fraction of the binary $y$-walk with an affine copy of a sum of $t$ dilates, its size must be $\ge q^2/C_n(y)=p^{1-o(1)}$, hence $t\ge(1-o(1))s$. If $s\to\infty$, (3) shows that the minimum for such capture and the minimum for covering the entire field are both $(1+o(1))s$. These estimates identify the compression cost at a possible slow multiplier. An absolute bound on the required number of arbitrary copies would still require a uniform positive exponent for $|S_n(x)|$.
