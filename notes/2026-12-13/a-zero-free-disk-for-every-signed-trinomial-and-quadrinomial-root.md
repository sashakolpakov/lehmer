# A zero-free disk for every signed trinomial and quadrinomial root

For a multiplier $y$ and any finite set $I$ of nonnegative integer exponents, define the full signed-return polynomial

$$
 Z_{I,y}(z)=\sum_{W(y)=0} z^{|\operatorname{supp}W|},\qquad
 W(T)=\sum_{i\in I}\epsilon_i T^i,\quad \epsilon_i\in\{-1,0,1\}.
$$

There is an absolute $r_0>0$ such that $Z_{I,\alpha}$ has **no individual zero** in $|z|\le r_0$ whenever $\alpha$ is a nonzero nontorsion root of a signed trinomial or quadrinomial. Here all nonzero coefficients of the defining polynomial are $\pm1$. The same conclusion holds with a separate complex weight $z_i$ on each occupied site, throughout $\max_i|z_i|\le r_0$. The degree, the gaps in the defining polynomial and the set $I$ are arbitrary.

At prime width $n=\lceil\log_2p\rceil$, take $I=[0,n)\cap\mathbb Z$. For every fixed $\epsilon>0$ there is $r_\epsilon>0$ such that, outside at most $X^\epsilon$ primes on each sufficiently large dyad $X<p\le2X$, the same individual zero exclusion holds on $\max_i|z_i|\le r_\epsilon$ simultaneously at every $x\in\mathbb F_p^\times$ of order greater than $2n^2$ having a signed three- or four-term return on $I$. This includes moving native degrees and partial lifting of the modular returns. A uniform wedge reaching the origin could still fail for other families of high-order marks.

## The graph from the integral quotient

We use the following established form of the integral quotient estimate. For every such $\alpha$, there are nonzero integer Laurent polynomials $f,a$ with $f(\alpha)=0$, $a(\alpha)\ne0$, and with $|\operatorname{supp}f|$, $|\operatorname{supp}a|$ bounded by absolute constants. For every signed $W$ vanishing at $\alpha$ there is an integer Laurent polynomial $V$ satisfying

$$
 fV=aW,\qquad \|V\|_1\le C_0|\operatorname{supp}W|.                   \tag{1}
$$

The constant $C_0$ is absolute. In that construction $f$ may be taken to be the defining polynomial and $a=(f(T^{-1}))^6$, except that in four exceptional quadrinomial families one uses a signed trinomial factor instead. The division identity determines $V$ uniquely. Conversely any pair satisfying the identity has $W(\alpha)=0$, by evaluation. [Integral quotient estimate and the four exceptional families](../2026-12-11/counting-primitive-returns-at-all-roots-of-signed-trinomials-and-quadrinomials.md)

Use a graph on two copies of $\mathbb Z$. To vertex $(i,1)$ attach the footprint $i+\operatorname{supp}f$, and to $(i,2)$ attach $i+\operatorname{supp}a$. Join distinct vertices when their footprints meet. The maximum degree $\Delta$ is bounded absolutely. In any solution of (1) the occupied vertices are the supports of $V$ and $W$ in the first and second copies, respectively. Different connected components have disjoint footprints. Thus each component satisfies $fV'=aW'$ separately, and has $W'\ne0$ because $fV'=0$ forces $V'=0$. In particular (1) applied to $W'$ bounds that component's vertex count by $c_0 s$, where $c_0=1+C_0$ and $s=|\operatorname{supp}W'|$.

Call such a connected pair a polymer. Two polymers are compatible when their vertex sets are disjoint and nonadjacent. Any compatible collection assembles into a single signed word since their second-type supports are disjoint. The sum of their first-type polynomials satisfies (1)'s division identity for that word. By uniqueness it is exactly the word's integral quotient, and its graph components recover the collection. Hence the return enumerator is the partition function of compatible collections, where a polymer has weight $\prod_{i\in\operatorname{supp}W'}z_i$. This counts even those signed words admitting several decompositions into minimal vanishing subsums, each with its correct multiplicity one.

For a prescribed vertex of either type the number of polymers containing that vertex and having $s$ occupied signed sites is at most $A^s$ for an absolute $A$. Indeed, a spanning tree of the connected vertex set has a traversal from the prescribed vertex of length at most $2c_0s$. The number of walks up to this length is exponential in $s$ with absolute base. The visited vertices determine the second-type support, its signs cost at most $2^s$ choices, and they already determine the whole first-type polynomial by uniqueness. For a fixed finite $I$ the union of the allowed polymers is finite, since there are only finitely many signed words supported there and each has at most one quotient.

## Excluding the zeros one vertex at a time

For any subset $U$ of that finite vertex union let $F(U)$ be the partition function of polymers whose vertex sets lie in $U$. If $v\in U$ and $N[\gamma]$ is the closed graph neighborhood of the vertex set of a polymer $\gamma$, then

$$
 F(U)=F(U\setminus\{v\})+
 \sum_{\gamma\ni v,\ \gamma\subseteq U} w(\gamma)F(U\setminus N[\gamma]).
$$

Every compatible collection covering $v$ uses exactly one of the displayed polymers. We show inductively that every $F(U)$ is nonzero and $|F(U)/F(U\setminus\{v\})-1|\le1/2$ for all $v\in U$. The empty set has partition function one. For the summand of signed size $s$, successive deletions starting from $U\setminus\{v\}$ increase the modulus of the partition function by a factor of at most two per deletion, by induction. At most $(\Delta+1)c_0s$ vertices must be removed to reach $U\setminus N[\gamma]$. Therefore the desired ratio differs from one in modulus by at most

$$
 \sum_{s\ge1}\big(A\max_{i\in I}|z_i|\,2^{(\Delta+1)c_0}\big)^s.
$$

Taking $r_0=(3A\,2^{(\Delta+1)c_0})^{-1}$ makes the sum at most $1/2$. The induction proves the native assertion. In particular the known uniform exponential bound on primitive templates is supplemented here by an exact partition function with a bounded-degree compatibility graph.

## Transfer with a sublinear or linear cutoff

Write $N=\lceil\log_2(2X)\rceil$ and fix an integer $4\le K\le N/2$. Outside

$$
 N^{O(1)}\sum_{j=0}^K 2^j\binom Nj                                      \tag{2}
$$

primes of the dyad, simultaneously for every indicated high-order mark with a three- or four-term return there is one nontorsion marked native factor $P$ of its short word such that all signed return indicators through weight $K$ agree. To see this, strip powers of $T$ and normalize leading signs. Catalogue the monic irreducible factors of the three- and four-term words and the factors of all words of weight at most $K$ at width $N$. There are only $N^{O(1)}$ factors in the first catalogue. Exclude the prime divisors of resultants of unequal factors from the two catalogues. Their degrees are at most $N$, and Jensen bounds their Mahler measures by $\sqrt N$. The logarithm of each nonzero absolute resultant is $O(N^2)$, costing $O(N)$ dyadic prime factors. Each word supplies at most $N$ factors, which gives (2). At a remaining prime choose any factor $P$ of the short word vanishing at the mark. The resultant exclusion gives the claimed equivalence for all words of weight at most $K$. A cyclotomic factor of the short word has index $q\le 2\varphi(q)^2\le2n^2$, and its reductions have order dividing $q$, so $P$ is nontorsion. [Sparse resultant comparison at the prime width](../../solved-conjectures/research/lehmer-mahler-measure/when-the-zeros-in-a-fixed-disk-come-from-one-algebraic-binary-return.md#one-sieve-for-all-multipliers-and-all-radii)

For any such root $\alpha$ of $P$, coefficient agreement is multivariate since it holds for the signed words separately. Whenever

$$
 0<R\le\min\{r_0/2,\ K/(100n)\},                                       \tag{3}
$$

the multivariate modular polynomial is zero-free on $\max_i |z_i|\le R$. Fix a point of this polydisk and write $g(t)=Z_{I,\alpha}(t z_0,\ldots,t z_{n-1})$. On $|t|\le2$ it is nonvanishing by the native theorem, and $|g(t)|\le(1+4R)^n$. The nonnegative harmonic function $n\ln(1+4R)-\ln|g(t)|$ has value $n\ln(1+4R)$ at zero. Harnack's inequality at $t=1$ gives $\ln|g(1)|\ge-2n\ln(1+4R)\ge-8nR$. At the same point, the absolute difference between modular and native polynomials is at most

$$
 \sum_{j>K}\binom nj (2R)^j
 \le 2\left(\frac{2\mathrm e nR}{K+1}\right)^{K+1}<e^{-8nR}.
$$

The first inequality uses the fact that every native return reduces to a modular one. For the second, $\binom nj\le(\mathrm e n/j)^j$ and (3) give a geometric majorant with ratio at most $2\mathrm e/100$. The strict final inequality follows from $8nR\le0.08K$. This proves (3), including the exclusion of a single zero. For the fixed $\epsilon$ statement take $K=\lfloor a N\rfloor$ with $a>0$ small enough that $-a\ln a-(1-a)\ln(1-a)+a\ln2<\epsilon\ln2$. The same estimate gives an exceptional count $X^{o(1)}$ for $K=o(n)$, with radius proportional to $K/n$ once (3)'s native cutoff permits it. Whenever all signed returns lift faithfully, the original radius $r_0$ transfers directly without the sieve.

## A critical base with modular wraparound

At $x=2$ a separate argument gives a sharp uniform disk, $\max_i |z_i|\le1/2$, at every odd prime. Again $I=[0,n)\cap\mathbb Z$ and $n=\lceil\log_2p\rceil$. A modular return represents one of $0,p,-p$ as an integer since $|W(2)|\le2^n-1<2p$. The empty word is the unique representation of zero, by the largest-power bound. Consider two ordinary $n$-bit words. Each signed difference of weight $k$ has $2^{n-k}$ ordered preimages. Exactly $2^n-p$ ordered pairs have integer difference $p$, and equally many have difference $-p$. Thus on the indicated polydisk the difference from the constant one has modulus at most $Z_{I,2}(1/2)-1=2(1-p/2^n)<1$. Reorienting digits and reversing the sites give the same disk at $-2$ and the two inverse multipliers. This example permits modular returns even when the corresponding integer equation has none.

## Zeros approaching the positive weight one half at full binary support

The same base gives actual zeros at angle tending to zero on prime graphs whose binary sums cover every residue. Put $N_0=2^n$, fix $1/2<a<b<1$, and take primes $aN_0<p<bN_0$. Apart from $O(N_0/n^3)$ exceptions, for each fixed integer $j$ the ordinary scalar polynomial at $x=2$ has a zero

$$
 z_{j,p}=\tfrac12\exp\big((w_{j,p}+o(1))/n\big),\qquad
 w_{j,p}=2\ln\frac{1}{2(1-p/N_0)}+2(2j+1)\pi i.                       \tag{4}
$$

More generally for every $J_n=o(\sqrt{n/\ln n})$ one can take the errors uniformly over all $|j|\le J_n$ at the same retained primes. These are distinct zeros, one in each disjoint disk of vanishing radius in the $w$ coordinate. There can therefore be a diverging number of zeros approaching the positive axis even at full ordinary support. The limiting fugacity here is $1/2$, so this excludes a wedge of any fixed positive opening extending beyond that value. It does not produce zeros approaching the origin.

To prove (4), let $V$ be uniform on the $n$-bit integers and let $K_p$ be the Hamming distance between $V$ and $(V+p)\bmod N_0$ in binary. Write $H_p=\{V<N_0-p\}$ and $c_p=1-p/N_0$. In binary differences of two ordinary words representing the integer $p$, a signed word of weight $k$ occurs $2^{n-k}$ times, since every agreeing bit is free. There are $N_0-p$ such ordered pairs and the returning signed words for the integer $-p$ are their negatives. The exact identity in the complex variable $w$ is

$$
 Z_{I,2}(e^{w/n}/2)=1+2c_p\,\mathbb E_V[e^{w K_p/n}\mid H_p].        \tag{5}
$$

For the concentration required here let $t,V$ be independent uniform $n$-bit integers. Then $V,(V+t)\bmod N_0$ are independent and uniform, whence $K_t$ has binomial law with parameters $n,1/2$. The binomial Chernoff bound gives $\Pr(|K_t-n/2|\ge v\sqrt n)\le2e^{-2v^2}$, so $\mathbb E_{t,V}\exp((K_t-n/2)^2/n)\le3$ by integration. Apart from $O(N_0/n^3)$ integers $t$, its conditional expectation at that $t$ is at most $n^3$. At a retained prime $p$, conditioning further on $H_p$ costs at most $(1-b)^{-1}$. Jensen followed by Cauchy–Schwarz yields

$$
 \mathbb E_V[|K_p/n-1/2|\mid H_p]\ll_b\sqrt{\ln n/n}.
$$

Consequently on any strip $|\operatorname{Re}w|\le B$, (5) differs from $1+2c_pe^{w/2}$ by at most $O_{b,B}(|w|\sqrt{\ln n/n})$: integrate the derivative of $e^{wt}$ on the real segment joining $K_p/n$ to $1/2$. The real parts of the indicated $w_{j,p}$ are bounded in terms of $a,b$, and the model function takes the value $1-e^{v/2}$ at $w_{j,p}+v$. Its modulus is bounded below by a constant times $|v|$ on sufficiently small circles there. Choose radii tending to zero more slowly than $(1+J_n)\sqrt{\ln n/n}$. Rouché's theorem gives exactly one zero per circle in the $w$ variable, proving (4). The exponential is injective on this union of disks for large $n$ since their total imaginary range is $o(n)$.

The same retained primes give an asymptotic count on every larger shrinking scale. If $s=s_n\to0$ and $ns\to\infty$, then, counting multiplicities,

$$
 \#\{z: Z_{I,2}(z)=0,\ |2z-1|\le s\}
             =\left(\frac1{2\pi}+o(1)\right)ns.                       \tag{6}
$$

Indeed set $\delta=\max(s,(\ln n)/n)^{1/4}$. Conditional on $H_p$, the exceptional probability of $|K_p/n-1/2|>\delta$ is at most $n^3(1-b)^{-1}\exp(-n\delta^2)$. Here $n\delta^2\gg ns+\ln n$ with ratio tending to infinity. On each compact $w$-set, split the expectation in (5), now evaluated at $nsw$ in place of $w$, according to that event. The exceptional contribution is exponentially small compared with $\exp(-Bns)$ for each fixed $B$. On its complement the modulus of the integrand is at most $\exp(ns(\operatorname{Re}w/2+O(\delta)))$. At real positive $w$ the same good event gives the matching lower exponent, and at real negative $w$ the constant term gives a lower bound of one. Consequently the subharmonic functions $\ln|Z_{I,2}(e^{s w}/2)|/(ns)$ have local upper envelope $(\operatorname{Re}w/2)_++o(1)$, attained in the limit at each fixed nonzero real $w$. In this formula $v_+=\max(0,v)$.

Subharmonic compactness gives subsequential limits in local $L^1$, since the real witness at zero excludes collapse to minus infinity. The upper semicontinuous representative of each limit obeys the same envelope and attains it at one real point of each open half-plane by the submean inequality. The maximum principle forces agreement with the envelope on both half-planes. Applying the distributional Laplacian divided by $2\pi$ thus gives local convergence of zero measures, divided by $ns$, to length measure on the imaginary axis divided by $4\pi$. In the inverse branch near $z=1/2$, the disk $|2z-1|\le s$ is squeezed between the images of the $w$-disks of radii $1-O(s)$ and $1+O(s)$. The limiting measure gives their common unit circle boundary mass zero, proving (6). [Subharmonic argument for signed-return polynomials](sparse-signed-returns-at-a-near-one-salem-number.md#counting-complex-zeros-near-the-critical-weight)

These intervals contain $\asymp_{a,b}N_0/n$ primes by the prime number theorem. Only polynomially many can have $\operatorname{ord}_p(2)\le2n^2$, by taking the prime divisors of $\prod_{j\le2n^2}(2^j-1)$. One can also demand $\operatorname{ord}_p(2)>\sqrt p$ on a positive proportion for suitable fixed endpoints. The logarithmic mass removed by orders at most $\sqrt{bN_0}$ is at most $(b\ln2/2+o(1))N_0$ by the same product estimate. The prime interval has logarithmic mass $(b-a+o(1))N_0$. For example $a=0.51,b=0.9$ leaves a positive difference. All these prime graphs have full binary support since the $n$ ordinary bits represent every integer from $0$ to $N_0-1$. The distinction between (3) and (4) concerns both the family of marks and the distance from the origin.
