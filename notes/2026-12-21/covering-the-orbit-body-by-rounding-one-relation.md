# Covering the orbit body by rounding one relation

## One lattice cell for all times

Use the [finite experiment](every-shift-of-a-residue-in-one-set-of-bounded-digit-sums.md#a-finite-count-in-one-prime-cycle) at any sufficiently large width $n$ with any choice at ties. Its prime $p$ has bit length $n^2$, its multiplier $x$ has order at least $n^2$, and the selected row lattice $M$ consists of all fitting multiples of a monic integer polynomial $G$ of degree $D$ with unit constant term. We have $G(x)=0\bmod p$. This polynomial minimizes the log volume per fitting shift $t_n$.

Work in $\mathcal O=\mathbb Z[X]/(G)$ inside $V=\mathbb R[X]/(G)$, using coefficient coordinates through degree $D-1$. Denote multiplication by the variable by $X$ also. It is invertible on both spaces. For $w\ge D$ let $P_w$ be the orthogonal projection in $\mathbb R^w$ off the real span of the fitting multiples of $G$. A word is a coefficient vector in increasing order starting at zero.

Let $K\subset V$ consist of the points $z$ such that for each $0\le i\le n$, $X^iz$ has a real word $a$ of length $n$ with

~~~math
                \|a\|_\infty\le56,\qquad \|P_n a\|_2\le20000\sqrt D .
~~~

This is a symmetric convex body since all constraints are inverse images of symmetric convex bodies containing zero in their interiors, and time zero gives boundedness. Write $`A_*=K\cap\mathcal O`$ and $A$ for its reduction at $x$. The actual set $W=W_n(n)$ consists of residues for which every shift through time $n$ has an integer word with sup norm at most 63 and the same projection bound.

**Theorem.** There is a measurable fundamental domain $F$ for $\mathcal O$ in $V$, with $0\in F$, such that

~~~math
                 F\subseteq\tfrac1{10}K,\qquad A\subseteq W .           \tag{1}
~~~

Every point of $F$ has representatives at all the required times with sup norm at most 5 and projection norm at most $500\sqrt D$. Every point in $`A_*`$ has **integer** representatives at all these times with sup norm at most 61 and the original projection bound. In particular

~~~math
            (9/10)^D\mathop{\mathrm{vol}}K
                \le |A_*|\le (11/10)^D\mathop{\mathrm{vol}}K ,
~~~

where the volume uses covolume one for $\mathcal O$. Indeed the cells centered at $`A_*`$ cover $(9/10)K$ and fit in $(11/10)K$.

## Rounding with two projection constraints

For every positive semidefinite matrix $T$ of trace one on $\mathbb R^n$, and every real vector $y$ in the span of $M$, there is $f\in M$ such that

~~~math
               \|y-f\|_\infty\le5,\qquad
               \|y-f\|_T\le300,\qquad
               \|b\|_T^2=b^{\mathsf T}Tb .                           \tag{2}
~~~

In fact the [full lattice formula (2)](the-full-fitting-lattice-at-twice-the-minimum.md#comparing-the-cost-of-all-relations-with-the-shift-minimum) applies at $\lambda=\ln\sqrt2$ since $t_n<0.17$ eventually. Every rank-$`j`$ sublattice of the dual of $M$ in its span has determinant at least $2^{-j/2}$ by the quotient inequality there.

Apply [Letwin, Reis and Rothvoss, Corollary 4.2](https://hexagonmath.org/pdf/2612.01564v1#page=12) as in the [one-constraint estimate (4)](a-finite-count-of-distinct-sums-with-a-bound-in-every-direction.md#one-quadratic-constraint-at-a-time), with this dual bound. To check the constants, take the product of cosines on $[-\pi/2,\pi/2]^n$, normalized to have $L^2$ norm one and zero off the cube. Multiply by $`(1-\|b\|_T/100)_+`$. The resulting amplitude has norm at least $1-\pi/200$ by the trace bound and the variance bound $\pi^2/4$ on each coordinate. Its derivative in any unit direction has norm at most $1.01$ by parity for the cosine product and the Lipschitz bound for the multiplier. Smooth by even kernels of arbitrarily small support and normalize the squared amplitude to mass one. The mean is zero, so the cited corollary covers the span by $M$ plus the central section of the support body enlarged by a factor at most

~~~math
                  2\sqrt2\frac{1.01}{1-\pi/200}+o(1)<3 .
~~~

Use the intersection of the cube with $`\|b\|_T\le100`$, enlarged by the smoothing radius, as the support body. This proves (2).

Take $j=\lfloor n/2\rfloor$ and $k=n-j$, both at least $D$ by [the degree estimates](every-shift-of-a-residue-in-one-set-of-bounded-digit-sums.md#a-chain-of-differences-gives-the-lower-bound). Use

~~~math
                      T=(P_j\oplus P_k)/(2D)
~~~

in (2). For $y=(u,v)$ in the relation span we have $u+X^jv=0$ in $V$. Take the linear map

~~~math
                  c(y)=X^{-j}u=-v\quad\text{in }V .
~~~

It is onto since either block has length at least $D$ and represents every class. Also $c(M)\subseteq\mathcal O$. After subtracting $f$ in (2), the two residual blocks have sup norm at most 5 and separate projection norms at most $300\sqrt{2D}$. For $0\le i\le j$ represent $X^i c(y-f)$ by the negative second block shifted by $i$. For $j\le i\le n$ use the first block shifted by $i-j$. These placements all fit. Projection norm cannot increase since every placed shorter relation is still a relation in the longer width. This proves that the translates by $\mathcal O$ of the smaller body with bounds $5,500\sqrt D$ cover $V$.

Choose the domain of nearest representatives in the norm of that smaller body, breaking ties lexicographically on the representatives themselves. This gives the stated measurable fundamental domain. For any integral class with a real representative $a$ at a given time, subtract any integral representative from $a$ and apply (2) to the difference. Adding the resulting lattice vector to the integral representative gives an integer word of sup norm at most $`\|a\|_\infty+5`$ with the same projection as $a$. This proves the rest of (1).

## Complete residue systems inside the actual set

Let $P$ be an irreducible factor of $G$ vanishing at $x$ modulo $p$, and put $d=\deg P$. It is noncyclotomic by the order condition, as in the [rank recovery argument](the-full-fitting-lattice-at-twice-the-minimum.md#exact-recovery-by-one-rank-condition). Fix a root $\alpha$ of $P$. At this prime, the set $W$ has an unambiguous lift $\widetilde W$ in $\mathbb Z[\alpha]$ by using any time-zero word. All sums of at most $B$ lifted elements, each optionally shifted by $0$ through $n$, have the same equalities before and after reduction when $1\le B\le\exp(n/4)$.

Write $H_P=\ln M(P)$ and $H_G=\ln M(G)$ for log Mahler measures. Any difference polynomial $f$ has degree below $2n$ and coefficient sum in absolute value at most $126Bn$. If $f(\alpha)\ne0$, then its absolute norm has logarithm at most

~~~math
                       d\ln(126Bn)+2nH_P<\ln p
~~~

for large $n$. A modular equality would make this nonzero norm divisible by $p$. The converse follows by monic division. The lift of $A$ is precisely the image of $`A_*`$ in $\mathbb Z[\alpha]$. In particular the factor $P$ is unique up to sign. Otherwise two distinct factors vanishing at $x$ would have resultant divisible by $p$. Their absolute resultant is at most $2^{D^2/4}\exp(DH_G)$ by bounding each root difference by twice the product of the two radial maxima.

For every integer $m\ge2$, put $b=\lceil m/8\rceil$. Then

~~~math
                 bA_* \longrightarrow \mathcal O/m\mathcal O
                        \quad\text{is onto}.                           \tag{3}
~~~

In fact, given an integer class $a$, take $u\in F$ representing $a/m$ modulo $\mathcal O$. Now $m u$ is integral and is in the desired residue class modulo $m$. Subdivide $[0,m]$ at integers $0=t_0<\cdots<t_b=m$ with steps at most eight. Choose $a_i\in\mathcal O$ with $t_i u-a_i\in F$, so $a_0=0,a_b=mu$. Their differences lie in $10\cdot(1/10)K=K$ by symmetry and convexity, proving (3).

Consequently $b\widetilde A$ and $b\widetilde W$ cover all $m^d$ residue classes modulo $m\mathbb Z[\alpha]$. Already $\widetilde A$ generates $\mathbb Z[\alpha]$ additively, since the quotient by its span is finitely generated and has zero reduction at every prime. In particular the actual set has rank exactly $d$ on this lift.

For either $Z=A$ or $Z=W$, take one lifted word from $b\widetilde A$ per residue class. The translates of $m\cdot\widetilde Z$ by these words are disjoint, where $m\cdot$ denotes scalar multiplication. The same proof works with $Z$ enlarged to $X_r Z=\bigcup_{0\le i\le r}x^i Z$ since $A\subset X_r Z$. Thus for $0\le r\le n$ and $m+\lceil m/8\rceil\le B\le\exp(n/4)$,

~~~math
 \boxed{\displaystyle
                 |B(X_r Z)|\ge m^d |X_r Z| .}                        \tag{4}
~~~

In particular one can take $m=\lfloor8B/9\rfloor$ for integer $B\ge3$. This lower bound has no loss depending on the number of shifts or on the degree. It does not on its own exclude the [small expansion estimate (3)](expansion-by-powers-at-every-small-rate.md#a-necessary-condition-in-a-finite-cyclic-group), since $d$ can be much smaller than $\ln |W|$.

More generally in (4) replace $|X_r Z|$ by $|k(X_r Z)|$ for any integer $k\ge1$ with $km+\lceil m/8\rceil\le B$. The proof applies unchanged, by dilating the whole smaller sumset before adding the representatives.

## The ranks seen by different digit ranges

There is a matching description for $A$ with error $O(D)$ in the logarithm. Let $\pi:\mathcal O\to\mathbb Z[\alpha]$ be evaluation at $\alpha$, and put $\Gamma=\ker\pi$, of rank $c=D-d$. In its real span choose a centered ellipsoid $E$ such that $E$ and the section of $K$ by that span each admit a covering by $\exp(O(c))$ translates of the other. This is [Milman's ellipsoid theorem](https://homepages.cwi.nl/~dadush/papers/m-ellipsoid.pdf#page=1). Give this space the Euclidean metric in which $E$ is the ball of radius $\sqrt c$. Set $H_0=0$ and for $1\le j\le c$ take $H_j$ to be the least log covolume of a rank-$`j`$ sublattice of $\Gamma$ in this metric. For $c=0$ use only $H_0$.

For every integer $1\le B\le\exp(n/4)$,

~~~math
 \boxed{\displaystyle
       \ln\frac{|BA|}{|A|}
         =\min_{0\le j\le c}\big\{(D-j)\ln B+H_j\big\}+O(D).}        \tag{5}
~~~

In particular the possible slopes in this approximation are integers between the selected irreducible degree and the full fitting degree. Below we bound the last intercept when the other factors are cyclotomic.

Put $N(s)=|\Gamma\cap sK|$. We have

~~~math
         \ln N(s)=\max_{0\le j\le c}(j\ln s-H_j)+O(c)
                                                  \quad(s>0).         \tag{6}
~~~

We include a proof to avoid a dimension logarithm from estimates with successive minima. The mutual coverings compare $N(s)$ with $|\Gamma\cap sE|$ up to factors $\exp(O(c))$. Indeed in any translated piece subtract a single point to center it at a cost of doubling the body. For a centered symmetric convex body $U$ the lattice count in $2U$ is at most $4^c$ times the count in $U$, by taking differences within classes modulo $4\Gamma$ and dividing by four.

For the ellipsoid count scale the metric by $1/s$ on lengths and choose a sublattice $J$ of least covolume in this metric, including the zero sublattice. Then $-\ln\det J$ equals the maximum in (6). The lower bound follows by averaging translates of the ball of radius $\sqrt c/2$ in the span of $J$ and subtracting one point. Its volume is at least one since it contains the unit cube in orthonormal coordinates. For the upper bound, $J$ is saturated by minimality and both its dual in its span and the orthogonal projection of $\Gamma$ off its span are weakly stable, meaning every sublattice has covolume at least one. This follows by testing the kernels of orthogonal quotients of $J$ and lifting sublattices of the projection. By [Letwin, Reis and Rothvoss, Corollary 4.4 (4.6)](https://arxiv.org/pdf/2610.29238#page=19), the Gaussian sum with weights $`e^{-\pi\|z\|^2}`$ on each weakly stable lattice is at most $\exp(O(c))$. The sum over each translate of $J$ in its span is at most $\exp(O(c))/\det J$ by Poisson summation on $J$. Summing over the projection gives the same upper bound up to $\exp(O(c))$ for the Gaussian sum on $\Gamma$. Each point in the ball of radius $\sqrt c$ contributes at least $e^{-\pi c}$. This proves (6).

To verify (5), first $N(1)\le\exp(O(D))$. Take one integral lift in $\mathcal O$ of each reading in $T_n$ using a permitted word. Add to each lift all points counted by $N(1)$. The resulting sums in $\mathcal O$ are distinct since reduction at $x$ recovers the reading. They have quotient norm at most $40000\sqrt D$ at width $n$, where the quotient norm is the norm after $P_n$. There are at most $\exp(nt_n+O(D))$ such points by the [projected lattice count (2)](every-shift-of-a-residue-in-one-set-of-bounded-digit-sums.md#two-counting-estimates), whose proof counts the lattice points themselves. Also $\ln |T_n|=nt_n+O(D)$ by (4) there.

For $s\ge1$ the cell comparison in (1) gives

~~~math
              |\mathcal O\cap sK|=\mathop{\mathrm{vol}}(K)s^D
                                                \exp(O(D)).
~~~

Every integral point of $(B/2)K$ is a sum of $B$ elements of $`A_*`$. In fact subdivide the segment to that point into $B$ equal parts, round each vertex with residual in $F$, and take the consecutive differences. The total cost per difference is at most $1/2+2/10$ in the gauge of $K$. Every fiber of $\pi$ on this smaller body has at most $N(B)$ elements by subtraction. Conversely add $\Gamma\cap BK$ to a single lift in $`BA_*`$ of each value in $BA$. These sums are distinct in $\mathcal O\cap 2BK$. Thus for $B\ge2$,

~~~math
            \ln|BA|=\ln\mathop{\mathrm{vol}} K+D\ln B-\ln N(B)+O(D).
~~~

The same formula holds at one by (1) and $N(2)\le4^cN(1)$. Subtracting the value at one and using (6) proves (5).

## When only cyclotomic factors are discarded

Suppose $G=P C$ with $C$ cyclotomic, allowing all multiplicities. Use $t=t_n$, $h=\ln M(G)$, $Y=n(t-h)$, $\Lambda=\ln(n/D)$, $\sigma=h+(t-h)/\Lambda$ and $L=\ln(1/\sigma)$. Here $M(G)$ denotes the Mahler measure. For small $t$ and the full range of $B$ in (5),

~~~math
     \boxed{\displaystyle
            \ln |BA|=\ln |A|+d\ln B+O(D+\sigma L Y).}                 \tag{7}
~~~

We show $H_c\ll D+\sigma L Y$. This suffices by (5) since all $H_j\ge-O(D)$ by (6) at one. The case $c=0$ already follows from (5).

For a polynomial $Q$ write $d_Q=\deg Q$, $E_Q(v)=\ln T_Q(v)-v\ln M(Q)$ for the excess in the log volume of its first $v$ shifts and $\ell_Q(w)=\ln T_Q(w-d_Q)$. Put $Z=D+\sigma L Y$. For $n/3\le w\le n$ we use

~~~math
                 \ell_P(w)-\ell_G(w)\ll Z .                          \tag{8}
~~~

Here is the check at the shorter widths. In [the cyclotomic comparison (7) and the test following it](the-cost-of-the-cyclotomic-part-at-an-irreducible-minimum.md#averaging-the-same-density-over-all-these-primes), one may take the optimizer $\nu$ for $P$ at any $v=w-D$ in this range. Indeed $v\asymp n$ gives the same mean error $O(Y/(n\Lambda))$, the pushed densities divided by their multiplicities fit the cap at $n$, and all estimates on powered heights and excesses there are unchanged. The pairing of $\nu$ with the cyclotomic root measure is therefore at least $-O(Z)$, since $E_C(n)\ll Z$ and $L\delta^2Y\ll Z$ by (1) and (4) of that comparison. Test the variational formula for $G$ at $v$ with $\nu$ plus the constant density $c$. Constants pair to zero and the mass and cap are correct. Thus $E_G(v)\ge E_P(v)-O(Z)$. Concavity gives $E_P(w-d)-E_P(v)\le c E_P(v)/v\ll D$, and the linear terms differ by $ch$. This proves (8).

Use volume on $`\mathop{\mathrm{span}}\Gamma`$ normalized by giving $\Gamma$ covolume one. In the Euclidean quotient norm of width $w$, its covolume before normalization is

~~~math
       \det_w\Gamma=\exp\big(\ell_P(w)-\ell_G(w)\big).
~~~

Indeed the quotient lattice for $G$ has covolume $e^{-\ell_G(w)}$ and its orthogonal quotient modulo $\Gamma$ is the quotient lattice for $P$, of covolume $e^{-\ell_P(w)}$. In particular $\det_n\Gamma\ge1$ by the fitting minimum and $d\le D$.

For $w=j,k$ as in (2), the space of real multiples of $P$ of length $w$ perpendicular to the real multiples of $G$ maps isometrically onto $`\mathop{\mathrm{span}}\Gamma`$ in the norm of width $w$. Take the image $U_w$ of the part of this space with sup norm at most four and Euclidean norm at most $2\sqrt c$. It has normalized volume at least $\exp(-O(Z))$. Indeed a standard Gaussian on this space has ambient coordinate variances $s_i\le1$ with sum $c$. Imposing the slabs successively retains at least the fraction $\prod_i(1-s_i/16)\ge(15/16)^c$ of the probability. Conditioning on centered symmetric convex constraints cannot increase any linear second moment, by the [Gaussian section argument](a-finite-count-of-distinct-sums-with-a-bound-in-every-direction.md#volume-of-the-admissible-classes). The norm bound then retains at least three quarters of that probability by Markov. Use the maximum Gaussian density and (8) to convert to normalized volume.

Both $U_j$ and $X^j U_k$ fit in the ball of radius $2\sqrt c$ for the norm at width $n$, by padding and shifting. Their sum has normalized volume at most $\exp(O(c))$ since $\det_n\Gamma\ge1$. Multiplication by $X$ preserves $\Gamma$ and normalized volume. Consequently

~~~math
                \mathop{\mathrm{vol}}(U_j\cap X^j U_k)\ge\exp(-O(Z)).
~~~

In fact some translate has intersection at least the product of the two volumes divided by the volume of the sum, by integration. The centered intersection has at least this volume by symmetry and Brunn–Minkowski. Multiplying that intersection by $X^{-j}$ puts it inside $K$ by the same two placements as for (2). Thus $`K\cap\mathop{\mathrm{span}}\Gamma`$ has normalized volume at least $\exp(-O(Z))$. The mutual coverings transfer the bound to $E$, whose volume in its own metric is at most $\exp(O(c))$. Therefore $H_c\ll Z$, finishing (7).

When $G=P$ the corresponding estimate even holds for the original $W$ with an $O(D)$ error. Indeed every simultaneous lift to the power order is then unique, so $\widetilde W\subseteq (63/56)K$. Counting cells as in (1) gives the upper bound for $BW$ and (7) with $c=0$, or directly (5), gives the lower bound by $A\subseteq W$. For a proper factor $P$, one cannot simply assume that the representatives at different times in the definition of $W$ agree modulo $G$.

## The extra growth from shifts after taking many summands

For arbitrary $G$, write $S=\ln|A|$. Uniformly for $0\le r\le n$ and integers $1\le B\le\exp(n/4)$,

~~~math
      \boxed{\displaystyle
       \ln |B(X_r A)|\le \ln |BA|
                         +\frac rn(\ln |T_n|-S)+O(D).}                \tag{9}
~~~

In particular the error in the shift comparison is independent of the digit range, even at the scales where different ranks can appear in (5).

To see this let $K_l$ impose the constraints defining $K$ only through time $l$, so $K_n=K$. Every shift through $r$ of $`A_*`$ is in $K_{n-r}$. Choose one integral lift of each value of $B(X_r A)$ by summing such shifted points, then add all points of $\Gamma\cap BK$. The sums are distinct by reduction, and lie in $\mathcal O\cap 2BK_{n-r}$. By the cell in (1),

~~~math
      \ln|B(X_r A)|+\ln N(B)
              \le D\ln B+\ln\mathop{\mathrm{vol}}K_{n-r}+O(D).
~~~

Subtract the identity just before (5) was proved, namely the formula for $\ln|BA|$ in terms of $N(B)$ and $`\mathop{\mathrm{vol}}K`$. By the [chord bound (9)](a-convex-body-for-every-shift-at-every-width.md#a-chord-bound-for-the-number-of-runs) for $\ln|K_l\cap\mathcal O|$, which equals $`\ln\mathop{\mathrm{vol}}K_l+O(D)`$ by the same cell, the result is (9). Here the endpoint logs are $\ln|T_n|+O(D)$ and $S+O(D)$ by (5) of that note. This uses only the covering part of our argument in the proof of the chord bound.

For instance if $G=PC$ as in (7) and $t$ is sufficiently small, for $B\ge2$ in this range and $rh\le S$ one has

~~~math
      \ln |B(X_r A)|= S+d\ln B+rh+
                   O\left(D+\sigma L Y+\frac{r(S/n+h)}{\Lambda}\right).
~~~

Indeed $S=Y+O(D+Y/\Lambda)$ with $S\asymp Y$ by [the orbit body size estimate (1)](a-convex-body-for-every-shift-at-every-width.md#a-subset-in-the-same-prime-cycle). Thus (7) and (9) give the upper estimate. For the lower bound use the [two prescribed shifts estimate (15)](a-lower-bound-for-sums-of-shifted-full-orbits.md#two-prescribed-shifts-of-the-convex-body-subset-at-every-width) and (4) with $k=2$, $m=\lfloor B/3\rfloor$ when $B\ge6$. For smaller $B$ use inclusion, since $d\ln B=O(D)$ there. In particular the lower estimate with error $O(D+rh/\Lambda)$ works for arbitrary $G$ in the same range and also for $W$ with the same main term defined using $S=\ln|A|$.
