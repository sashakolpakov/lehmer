# Ordinary subset growth from two short windows at adjacent prime multipliers

Let $p$ be prime, $Q=\ln p$, $n=\lceil\log_2 p\rceil$, and let $x,y=x+1$ be nonzero in $\mathbb F_p$. Let $Y_j(z)$ count the sums of subsets of $1,z,\ldots,z^{j-1}$. Let $h_j(z)$ be the Shannon entropy in nats of the sum using independent fair bits, with $h_0=0$. Put

~~~math
 J=\int_0^1\ln^+|1+e^{2\pi i v}|\,dv
   =\frac{2}{\pi}\int_0^{\pi/3}\ln(2\cos v)\,dv
   =0.323065947\ldots .
~~~

Fix $0<\epsilon<1$. Suppose the two marks have ordinary binary collisions within respective windows of lengths $b_x,b_y\ge2$, and put $s=\min(b_x,b_y)$, $t=\max(b_x,b_y)$. Assume

~~~math
                       st\le (1-\epsilon)Q/J .                         \tag{1}
~~~

**A fixed information loss at either window gives exponential growth at both marks of large order.** More precisely, fix $\eta>0$ and suppose that at one of the marks $z$,

~~~math
             h_{b_z}(z)-h_{b_z-1}(z)\le\ln2-\eta .                    \tag{2}
~~~

Then at every sufficiently large prime both marks are simultaneous scalar reductions of a pair from one finite set of adjacent algebraic integers depending only on $\epsilon,\eta$. There exist $c>0$ and $B<\infty$ depending only on these two parameters such that each mark $z\in\{x,y\}$ of order greater than $B$ satisfies $Y_n(z)\ge e^{cn}$. In particular this holds at both targets when their orders are at least $n$. At least one target satisfies it at every order whenever $x^2+x+1\ne0\bmod p$.

The ordinary count $Y_{b_z}(z)\le\exp((\ln 2-\eta)b_z)$ suffices for (2), since consecutive entropy increments decrease and $h_{b_z}\le\ln Y_{b_z}$. The other collision can have any number of nonzero coefficients. Equal window lengths up to $\sqrt{(1-\epsilon)Q/J}$ are allowed, as are unequal lengths satisfying (1). Earlier the two-collision test required bounded weight on one witness. [Earlier test and evaluation of the integral](the-first-ordinary-binary-collision-at-a-shifted-power-of-a-slow-multiplier.md#two-observed-collisions-at-unbounded-spans)

## A common algebraic model for the two windows

Call the mark with the shorter observed window $u$ and write the other as $u+e$ with $e\in\{-1,1\}$. Trim the first signed collision at $u$ to nonzero constant coefficient, and reverse its sign if needed. The result is a monic polynomial $A$ of degree below $s$, with signed coefficients and constant coefficient $\pm1$. Choose any monic irreducible factor $P$ vanishing at $u\bmod p$, and let $\alpha$ be a root. Write $d=\deg P<s$ and $\beta=\alpha+e$. The map $\mathbb Z[\alpha]\to\mathbb F_p$, $\alpha\mapsto u$, reduces $\beta$ at the other mark. Both numbers have degree $d$. Write $H_z$ for the log Mahler measure of the minimal polynomial of an algebraic integer $z$, so its absolute logarithmic Weil height is $H_z/\deg z$. Then

~~~math
 H_\alpha\le\ln M(A)\le\tfrac12\ln s,\qquad
       \tfrac12<|\sigma\alpha|<2,\qquad |\sigma\beta|<3               \tag{3}
~~~

for each embedding $\sigma$. The measure bound follows from Jensen and Parseval. At radius at least two the leading term of a signed polynomial strictly dominates the remaining finite geometric sum. Apply this also to the reversed polynomial.

As $s\to\infty$, uniformly over the marks and the chosen factor,

~~~math
                          H_\beta\le (J+o(1))s .                       \tag{4}
~~~

Indeed on any subsequence with $d/s\to0$ the bound $H_\beta\le d\ln3$ suffices. Otherwise pass to a subsequence with $d/s$ bounded below. Then $d\to\infty$ and $H_\alpha/d\to0$ by (3). Bilu's theorem implies that the conjugate measures of $\alpha$ converge to Haar probability on the unit circle. This includes roots of unity of increasing degree. The continuous test $\ln^+|z+e|$, given value zero at $-e$, is bounded on the disk $|z|\le2$. Its circle integral is $J$ for either sign. The mean over conjugates is $H_\beta/d$. This proves (4). [Bilu, Theorem 1.1](https://people.math.harvard.edu/~demarco/Math295/Bilu_equidistribution.pdf)

If a signed word difference of width $t$ is nonzero at $\beta$, its nonzero integral norm has log absolute value at most $d\ln t+(t-1)H_\beta$. The first term is $o(Q)$, since $s\le\sqrt{Q/J}$ and $t=O(Q)$. By (1) and (4) the sum is strictly less than $Q$ for sufficiently large $s,p$. Such a difference cannot vanish at the reduced mark. All native equalities reduce, so the complete binary partition through $t$ lifts to $\beta$. The short partition lifts to $\alpha$ by the same norm argument, since $d\ln s+(s-1)H_\alpha=O(s\ln s)=o(Q)$. In particular $\beta$ satisfies a trimmed signed collision polynomial too. It is a unit and $1/2<|\sigma\beta|<2$ for every embedding.

There are absolute $c_0>0$ and $d_0$ such that any such pair of signed roots of degree $d\ge d_0$ has

~~~math
                         \min(H_\alpha,H_\beta)\ge c_0 d .             \tag{5}
~~~

Otherwise some coordinate would have Weil height tending to zero at unbounded degree. Bilu's theorem puts conjugates of that coordinate in any fixed small disk about $1$ or $-1$ on the circle. Choose the sign which sends its companion to zero under translation. A disk of radius smaller than $1/2$ contradicts the companion's lower radius bound. This argument uses only the signed-root annuli. In view of (3), $d\ll\ln(2+s)$ in the whole range where the two partitions lift.

## Passing from an observed deficit to both full words

For a native algebraic unit of log measure $H$ the fair binary peak at every width $j$ is at most $e^{-j I(H)}$, where $I(0)=0$, $I$ is increasing and $I(H)\uparrow\ln 2$ as $H\to\infty$. Thus the native Shannon entropy rate is at least $I(H)$. Each consecutive Shannon increment is at least that rate: adding independent earlier digits decreases the information about the fresh bit in the sum, and shifting the list scales it by a nonzero constant. Since the labeled partitions lift, (2) bounds $H$ at its own coordinate by a constant depending on $\eta$. Now (5) bounds the common degree. The conjugate bounds (3) give only finitely many possible monic polynomials in bounded degree. If $s$ stays bounded, the shorter signed word already comes from a finite list, and it determines the other mark by translation even when that longer partition does not lift. This gives the asserted finite set uniformly, by the preceding subsequence arguments. [Native peak bound and formula for its exponent](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

A nonzero nontorsion algebraic integer $z$ in this finite set has a conjugate $z'$ of modulus greater than one by Kronecker's theorem. Choose $k$ with $|z'|^k\ge2$. Its binary sums on the sites $0,k,2k,\ldots$ are distinct by leading-term dominance. Every binary equality through $m=\lfloor c_1 n\rfloor$ lifts at all sufficiently large reduction primes if $c_1>0$ is small enough, since $d\ln m+(m-1)H_z<Q$. These sites therefore give exponential growth at the reduced mark. Choose the constants over the finite set. Its roots of unity reduce to bounded order. If both lifts are roots of unity then $|\alpha|=|\alpha+e|=1$, giving $x^2+x+1=0\bmod p$ in the original order of the pair. This proves the claims at every order.

## A bound with two collisions alone

With (1) alone there are constants $c_\epsilon>0$, $B_\epsilon<\infty$ such that each of the two marks $z$ with order above $B_\epsilon$ has, at every sufficiently large prime,

~~~math
       \frac{\ln Y_n(z)}n
            \ge c_\epsilon\frac{\ln\ln(4+s)}{\ln(3+s)} .               \tag{6}
~~~

For bounded $s$ the preceding finite-source argument applies directly. When $s$ is unbounded the common source has $d\ll\ln(2+s)$, and bounded $d$ again gives a fixed finite set by (3). For $d\to\infty$ it suffices to consider $g=(\ln Y_n(z))/n\to0$. The measured-rank inverse, before its cyclotomic exclusion, gives a second monic irreducible unit source $\gamma$ of degree $D=O(ng)$ and log measure $O(g)$, with normalized native log support at most $g+O(e^{-c/g})$. This part works at every order. In its first $n$ powers there are $\lfloor n/D\rfloor$ disjoint rational bases. Their ordinary support has at least $(1+\lfloor n/D\rfloor)^D$ points. Indeed the support dominates the number of independent sublists by deletion and projection along a vector. Any independent $j$-set has at least $\lfloor n/D\rfloor(D-j)$ one-element extensions. Consequently $D\ll ng/\ln(1/g)$. [Measured-rank lifting at arbitrary order](../../research/lehmer-mahler-measure/how-many-algebraic-sources-can-explain-a-small-dissociated-rank.md#the-order-cutoff-in-terms-of-the-rank) · [Native support error, equation (4)](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md) · [Disjoint bases and their ordinary support](../2026-12-15/a-variable-prefix-for-slow-binary-subset-sums.md)

The native coordinate $z_0$ of degree $d$ has $c_0d\le H_{z_0}\le d\ln3$ by (3)–(5). Its minimal polynomial is distinct from that of $\gamma$. Their common scalar root modulo $p$ forces $p$ to divide the nonzero resultant. Bounding each root difference by twice the product of the two positive-part radii gives $Q\le dD\ln2+D H_{z_0}+d H_\gamma\ll dD$. Thus $g/\ln(1/g)\gg1/d$, which gives $g\gg\ln(2d)/d$ and proves (6).

There is a quantitative version for a vanishing observed information loss. Write $\eta_*$ for the larger of $\ln2-(h_{b_z}(z)-h_{b_z-1}(z))$ at the two marks. Along any sequence satisfying (1) where a target of unbounded order has $g\to0$, its common degree must tend to infinity by the finite-source argument. Both window partitions then lift and (5) applies. The formula for $I$ gives $\ln2-I(H)=O((1+H)e^{-2H})$ as $H\to\infty$, by expanding the binary entropy at $(1-\sqrt{1-e^{-2H}})/2$. Since $d\gg\ln(1/g)/g$, this proves

~~~math
                     \eta_*\le \exp[-c\ln(1/g)/g]
~~~

for an absolute $c>0$ eventually. A constant exponent without (2) at arbitrary unbounded window lengths remains open.
