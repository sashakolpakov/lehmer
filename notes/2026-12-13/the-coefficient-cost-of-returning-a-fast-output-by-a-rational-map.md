# The coefficient cost of returning a fast output by a rational map

At a prime $p$ put $a=\lfloor\log_2\lceil\log_2p\rceil\rfloor$. Let $x$ have order at least $\lceil\log_2p\rceil$, and suppose the first $a$ powers have a binary collision. Let $\alpha$ be the native unit, $d$ its degree, $h$ the absolute logarithmic Weil height and $H=d h(\alpha)$. Write $Y$ for the number of distinct original subset sums and $T=(\ln Y)/d$. Each such residue $y$ lifts uniquely among the native subset sums to a value $v$. Let $U_a(y)$ be the random sum of independent fair bits on the first $a$ powers of $y$. Allow the target to use any integer digits of absolute value at most $B$ on the original $a$ powers of $x$, and denote this set by $D_{a,B}(x)$. [Native lift and size bound](a-local-weighted-subset-test-on-arbitrarily-short-prime-power-prefixes.md)

For every fixed positive density $q$, if a projectivity over $\mathbb F_p$ puts probability at least $q$ of $U_a(y)$ into $D_{a,B}(x)$ and $h(v)>\ln2$, then
```math
       (a-2r+1)h(v)\le (a-1)h(\alpha)+\ln(2aBr),
       \qquad r=\lceil\log_2(4/q^2)\rceil.                              \tag{1}
```
This holds at every sufficiently large prime with $2r\le a$, also for varying $q$. A pole counts as a miss. Over a fixed native field, (1) gives the exact optimal asymptotic rate for the digit cap, even after arbitrary projective changes. The rate is $[h(v)-h(\alpha)]_+$, since native affine changes already attain this upper bound. [Affine upper bound, equation (4)](the-coefficient-cost-of-transferring-a-fast-binomial-walk-to-the-original-word.md#allowing-an-arbitrary-native-dilation)

More generally, fix a positive degree $k$. Let $B=\lfloor e^a\rfloor$. At every sufficiently large prime, except for at most $C_k^d$ of the $Y$ choices of $y$, both of the following are true simultaneously for **every** nonconstant rational function $F$ of degree at most $k$ over the prime field:
```math
 \Pr[F(U_a(y))\in D_{a,B}(x)]\le 2^{-c_k a},\qquad
 \Pr[U_a(y)\in F(D_{a,B}(x))]\le 2^{-c_k a},                          \tag{2}
```
where $c_k>0$ and $C_k$ depend only on $k$. For original weighted rank $o(a)$ the number of exceptions is $Y^{o(1)}$. The box contains at least $(2B+1)^d$ distinct residues from the first $d$ powers alone. Hence it already has more than $2^a$ elements. Its size alone cannot explain (2). The inequalities bound the transfer from an individual output back to its source. They leave open exponential growth at the original multiplier.

There is also a criterion that gives growth at the **original** multiplier. Suppose each original $y$ admits a family of at most $Y^s$ rational maps of degree at most $k$ (all nonconstant), whose tests in (2), in either direction, collectively capture at least one half of its fair words. For fixed $s>0$ and $k$, this forces $Y\ge 2^{c_{k,s}a}$ with $c_{k,s}>0$. Indeed when $d\ge\delta a$, the first $d$ powers already give this conclusion. For smaller $d$, take $\delta>0$ small enough in terms of $k$ that the block bound below gives $Y>C_k^d$. At one of the remaining outputs, the union bound requires $2Y^s2^{-c_k a}\ge1/2$. The family may be chosen separately at every multiplier and output. Constructing such a covering family remains open.

## Heights of the distinct outputs

In any number field of degree $d$, the number of algebraic integers of height at most $R$ is at most
```math
                 \exp\{d[R+\ln(1+R)+C]\} .                              \tag{3}
```
For one embedding from each complex pair and each real embedding, record $j=\lfloor\ln^+|\sigma v|\rfloor$ (take zero for $v=0$). The sum of these integers, counted with local weights $e=1$ or $2$, is at most $dR$. There are at most $\binom{d+\lfloor dR\rfloor}{d}$ profiles. For a given profile cover each real interval or complex disk of radius $\exp(j+1)$ by intervals or squares of diameter strictly below one. This uses at most $C^d\exp(\sum e j)$ product cells. Two different algebraic integers in one cell would have difference of absolute integral norm strictly below one. This proves (3).

For sublinear weighted rank, $d=o(a)$, and consecutive blocks of $d$ powers give $Y\ge(\sqrt{\lfloor a/d\rfloor}/C)^d$. Thus $T\to\infty$. Equation (3) shows that except for $Y^{o(1)}$ original residues one has $h(v)\ge\sqrt T$. More quantitatively, at most $Y^{\eta+o(1)}$ have $h(v)\le\eta T$ for any fixed $\eta>0$. For fixed $0<\eta<1$ and fixed positive $q$, (1) therefore requires $\ln B\ge(\eta-o(1))aT$ except for at most $Y^{\eta+o(1)}$ outputs. Here $h(\alpha)\le\ln2$ because it is a signed root. Every $v$ with $h(v)>\ln2$ has dissociated binary powers at every native width. A nonzero trimmed signed relation makes $v$ an algebraic unit with all absolute conjugates below two, contrary to that height. [Block atom bound and transfer to the prime field](which-original-subset-sums-give-fully-dissociated-multipliers.md)

## Four captured corners

First work in the native field and put $L=(a-1)h(\alpha)+\ln(2aB)$. Fix the middle bits so the fraction captured on the two end blocks of $r$ bits is at least $q$. The occupied cells form a bipartite graph with $N=2^r$ vertices on either side. It contains a rectangle for $q^2N\ge4$. Indeed the number of pairs of occupied cells in the same row is at least $N(qN)(qN-1)/2$ by convexity, exceeding $\binom N2$.

The four native source values have the form $z,z+c,z+b,z+b+c$, with $c=P(v)$ and $b=v^{a-r}Q(v)$ for nonzero signed words $P,Q$ of degrees below $r$. They are distinct by dissociation. Their cross-ratio in a suitable order is $(b/c)^2$. At the four target values $u_i$, its numerator and denominator are each products of two differences. At every embedding each such difference has absolute value at most $2aB\max(1,|\sigma\alpha|)^{a-1}$. All differences are integral, so the projective height of the ratio of the products is at most $2L$. Likewise the simultaneous bound on $P(v)$ and $Q(v)$ gives $h(Q(v)/P(v))\le(r-1)h(v)+\ln r$. Applying the height triangle inequality to $b/c$ proves (1). The argument uses no height bound on the projectivity.

## Rational functions in either direction

Here all heights refer to the native field. For any density $q>0$ use $r=\lceil\log_2((2k+2)/q)\rceil$, assuming $2r\le a$. Fix the middle bits as before. Rows with at most $2k$ occupied cells contribute at most $2kN$ cells, and columns with at most one contribute at most $N$ cells. Since $qN^2>(2k+1)N$, there is a captured cell in a row containing at least $2k+1$ cells and a column containing at least two. Subtract its source value from every source value. The $2k+1$ row anchors $z_i$ now satisfy $h(z_i)\le S=(r-1)h(v)+\ln r$, being signed words from the low block. At a different occupied cell in the same column the source difference $`z_*`$ satisfies
```math
                h(z_*)\ge(a-2r+1)h(v)-\ln r                             \tag{4}
```
by the high-block formula $`z_*=v^{a-r}Q(v)`$. All associated target coordinates $`u_i,u_*`$ have height at most $L$. In the reverse direction choose one preimage $u$ for each captured source value. Distinct source values then have distinct preimages.

Use the actual degree $k$ of the rational function. For a graph relation $u=F(z)$ in the shifted coordinates, the coefficient vector of $F$ spans the kernel of the $2k+1$ anchor rows $(1,z_i,\ldots,z_i^k,-u_i,\ldots,-u_i z_i^k)$. Indeed any other solution represents the same function by cross multiplication at $2k+1$ distinct inputs, and coprimality and exact degree then allow only a common scalar. The vector of signed maximal minors has projective height at most
```math
                     J=(2k+1)(L+kS)+\ln((2k+1)!) .
```
This follows by multiplying the local row bounds and summing over places. At the last cell the polynomial numerator minus $`u_*`$ times the denominator is nonzero because $F$ is nonconstant. Its coefficient height is at most $J+L+\ln2$. Every root of a nonzero polynomial of degree at most $k$ and coefficient height $V$ has height at most $V+\ln(k+1)$ by local leading-term dominance and the product formula for the leading coefficient. Consequently
```math
 h(z_*)\le (2k+2)L+k(2k+1)S+\ln((2k+1)!)+\ln(2k+2).                  \tag{5}
```
For the graph relation $z=F(u)$ the anchors give coefficient height at most $(2k+1)(kL+S)+\ln((2k+1)!)$ by reversing the two coordinates. Evaluating at $`u_*`$ yields
```math
 h(z_*)\le k(2k+2)L+(2k+1)S+\ln((2k+1)!)+\ln(k+1).                   \tag{6}
```
For $B=\lfloor e^a\rfloor$ one has $L\le2a$ for large $a$, since $h(\alpha)\le\ln2$. Choose $q=2^{-c_k a}$ with $c_k>0$ small enough that $(2+k(2k+1))c_k<1/2$. Substituting the expressions for $S,r$ into (4) and either (5) or (6), the terms proportional to $r h(v)$ can be absorbed on the left. Thus any captured fraction at least $q$ requires $h(v)=O_k(1)$. This also covers the outputs with $h(v)\le\ln2$ that were excluded to ensure dissociation. Bound (3) gives at most $C_k^d$ such outputs, proving (2) in both directions.

## Passing the incidence bounds to finite characteristic

For (1) one may assume $B\le e^{a^3}$, since the conclusion for larger $B$ follows from $h(v)\le\ln a+(a-1)h(\alpha)$ and $H\le(\ln a)/2$. Each field entry at an anchor or last cell has an integral lift in $\mathbb Z[\alpha]$. The native $u_i$ are chosen by lifting any one digit word that gives the required residue. The $`z_i,z_*`$ are differences of full-width words at $v$. At all complex embeddings these lifts satisfy
```math
 \ln^+|u_i|\le \ln(aB)+(a-1)H,\qquad
 \ln^+|z_i|\le \ln a+(a-1)(\ln a+(a-1)H).
```
The same bounds hold at the last cell and for the unshifted binary source values. Thus the numerator of any cross-ratio comparison after clearing denominators, any signed word at $v$ of width $a$, and every square minor of either interpolation matrix including the last cell, have absolute norms at most $\exp(O_k(a^4))<p$ at sufficiently large $a$ when nonzero. Here $d<a$ and $\ln p\gg2^a$. In particular the prime-field and native binary outputs are both distinct for distinct words. This norm test also separates all target words on the first $d$ sites with coefficients in $[-B,B]$, since the first $d$ powers are linearly independent.

The modular anchor matrix has full row rank for the true degree $k$, so its signed minors give a nonzero native vector reducing projectively to the modular coefficient vector. The last determinant vanishes modularly, hence natively. The native numerator and denominator are coprime and of full rational degree $k$ because their homogenizations to degree $k$ have nonzero resultant after reduction since the reduced vector represents the given map of degree $k$. In particular the two polynomials cannot vanish together at the last native input. This justifies evaluation in (6) and the nonconstant polynomial test in (5) even when the original rational function has arbitrarily large modular coefficients. For (1) only the single cleared cross-ratio identity is needed.
