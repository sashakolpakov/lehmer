# Comparing all noisy binary phase readings at a slow multiplier

Let $n=\lceil\log_2p\rceil$ and let $K_n(p,x)$ count the distinct sums of subsets of $1,x,\ldots,x^{n-1}$ in $\mathbb F_p$. For a field element $v$ write $[v]_p$ for its residue from zero through $p-1$. For offsets $\theta_j$ in the circle of turns, take a uniform $t\in\mathbb F_p$ and record the $n$ signs

~~~math
 s\bigl(\theta_j+[t x^j]_p/p\bigr),\qquad
 s(u)=2\mathbf1_{[0,1/2)}(u)-1,\qquad 0\le j\lt n .
~~~

Flip each sign independently with probability $\eta$, where $0\le\eta\le1/2$. Write $\mu_{x,\theta,\eta}$ for the resulting law on all $2^n$ sign words. Each comparison uses the same offsets for both laws. Let $\kappa=(1-2\eta)^2$. There are an absolute constant $C$ and a set of primes of relative natural density one with the following property. At every sufficiently large prime in the set, if $x$ has order at least $n$ and $K_n(p,x)<e^{n/16}$, then simultaneously for all $\eta$,

~~~math
 \mathbb E_\theta\bigl\|\mu_{x,\theta,\eta}
              -\mu_{x^{-1},\theta,\eta}\bigr\|_{\rm TV}^2
 \le\frac{e^{Cn/\log n}}p(1+\kappa)^n .
 \tag{1}
~~~

The offsets are independent and uniform. In particular, even for $\eta\to0$ with $\eta\log n\to\infty$, the mean total variation is at most $\exp(-(1-o(1))\eta n)$. The estimate compares the full joint distribution. Excess above the bound certifies at least $e^{n/16}$ ordinary subset sums. A finite rational test below dispenses with sampling offsets. [Three-coordinate box bound at the fixed threshold](box-discrepancy-of-three-powers-at-a-fixed-binary-growth-threshold.md) · [Earlier coupling in per-site Hamming distance](../2026-12-09/the-binary-trace-code-in-the-semicircle-signs-of-an-original-orbit.md)

## A finite test on the original prime

Set $y=x^{-1}$ and $`g_p(v)=1-4\|[v]_p/p\|`$, where $`\|\cdot\|`$ is distance to the nearest integer. Form

~~~math
 B(a,b)=\frac1{p^2}\sum_{t,u\in\mathbb F_p}
       \prod_{j=0}^{n-1}\bigl(1+\kappa g_p(ta^j-ub^j)\bigr),
 \qquad D=B(x,x)+B(y,y)-2B(x,y).
~~~

In fact $D\ge0$ and it satisfies the right side of (1), after enlarging $C$. For rational $\eta$ every term is rational. For example at $\eta=1/4$ any $D\ge p^{-\log_2(8/5)+\delta}$, for fixed $\delta>0$, certifies $K_n(p,x)\ge e^{n/16}$ at the stated primes. The condition leaves open the case of small $D$ at every positive noise level.

For a mask $`S\subseteq\{0,\ldots,n-1\}`$ denote by $m_{x,S}(\theta)$ the mean product of its signs before the flips. Since $`\int s(v+\theta)s(w+\theta)\,d\theta=1-4\|v-w\|`$, expanding the three products gives exactly

~~~math
 D=\sum_S\kappa^{|S|}\int
           |m_{x,S}(\theta)-m_{y,S}(\theta)|^2\,d\theta .
 \tag{2}
~~~

The Walsh coefficient of the noisy law on $S$ is $(1-2\eta)^{|S|}m_{x,S}$. Cauchy–Schwarz followed by Parseval on the finite sign cube bounds the squared total variation by one quarter of the sum of the squared Walsh coefficient differences. Thus $D$ itself gives an upper bound for the left side of (1).

A single weighted relation can give a lower bound for $D$. Suppose $W(T)=\sum_{j\in S}h_jT^j$ has nonzero odd coefficients and vanishes at exactly one of $x,x^{-1}$ modulo $p$. By Parseval in the offsets, its Fourier mode alone contributes $\kappa^{|S|}\prod_{j\in S}4/(\pi^2 h_j^2)$ to (2), as follows from the same extraction as (3) below. For example $x=3$ and $W=T-3$ give $D\ge16\kappa^2/(9\pi^4)$ at every prime $p>3$. No nonzero polynomial with coefficients in $`\{-1,0,1\}`$ vanishes at the integer $3$, by domination of its leading term. The weighted mode detects this asymmetry already on two sites.

## Comparing the readings to one algebraic unit

In each dyad $2^{n-1}<p\le2^n$ there is a catalogue of $\exp(O(n/\log n))$ monic reciprocal nontorsion unit polynomials $P$ of degree $d<n$ and log Mahler measure $H<7/25$. Every multiplier under the growth threshold is a residue root of such a $P$. Take any root $\alpha$ of a qualifying $P$. A uniformly random additive character of $\mathbb Z[\alpha]$ assigns a circle phase to each power $\alpha^j$ and defines a comparison law by the same signs and noise. Write $m_{\alpha,S}$ for its sign moments. Reciprocity makes $P(x^{-1})=0$ as well, so the same comparison law works in both directions. [Catalogue and fixed growth threshold](the-ordinary-subset-sum-determinant-at-a-reducing-prime.md#an-exponential-count-outside-a-short-list-at-every-prime)

For each nonempty $S$, take independent nonzero odd integers $h_j$ with probabilities $4/(\pi^2 h_j^2)$, counting both signs. These are the squared Fourier coefficients of $s$ and sum to one by Parseval. For $W(T)=\sum_{j\in S}h_jT^j$, orthogonality of the field and algebraic characters followed by Parseval in the offsets gives

~~~math
 \int |m_{x,S}-m_{\alpha,S}|^2\,d\theta
          =\Pr_h\{W(x)=0\bmod p,\ P\nmid W\}.
 \tag{3}
~~~

Indeed evaluation on a nonzero element of the additive lattice averages a character to zero, and every multiple of $P$ vanishes at $x$. Translations and averaging over characters commute with Fourier coefficient extraction for the bounded sign product. This proves (3) without any pointwise Fourier convergence assumption.

Whenever $P\nmid W$, the integer resultant is nonzero, and its logarithmic absolute value is at most $d\log(\sum_j|h_j|)+(n-1)H$. This follows by bounding each factor at a conjugate of $\alpha$. Since $\Pr(|h_j|\ge t)=O(1/t)$, the union bound and integration of the tail give $\mathbb E\log(\sum_j|h_j|)=O(\log(2n))$. Every prime charged by (3) divides the resultant and costs at least $(n-1)\log2$ in its logarithm. At each prime there are at most $d$ residue roots. Summing (3) over primes in the dyad, all catalogue polynomials, all their residue roots and all masks of size $k$ therefore costs at most $\binom nk\exp(O(n/\log n))$. The empty mask has discrepancy zero.

Divide by $\binom nk$ and sum over $0\le k\le n$. Markov's inequality discards at most $O(2^n e^{-n/\log n}/n)$ primes while ensuring at every remaining prime, for *every* $k$, that the sum at that prime over roots, polynomials and size-$`k`$ masks is at most $\binom nk e^{Cn/\log n}/p$. Enlarging $C$ absorbs the polynomial factors. The dyadic exceptional counts give relative natural density zero by the prime number theorem. Apply the triangle inequality for squared differences with intermediate moment $m_{\alpha,S}$ and sum with weights $\kappa^{|S|}$. This proves the claimed bound on (2) and gives (1). The same proof bounds the mean squared total variation to the comparison law itself by the right side of (1).

With zero flips and an arbitrary choice of at most $cn$ sites for fixed $0<c<1/2$, sum only through weight $\lfloor cn\rfloor$. All such marginal laws have mean squared total variation to their algebraic laws at most $p^{h_2(c)-1+o(1)}$, with $h_2$ the binary entropy in bits. For one preassigned mask of size $k$ depending only on the dyadic width, repeat the sum just over its $2^k$ submasks, which gives $2^ke^{Cn/\log n}/p$. This last bound decays exponentially for a preassigned fraction of sites strictly smaller than one.

## Two full-width tests using one multiplier

For a nonempty mask $S$, the following rational statistic uses just a sum over the original prime cycle:

~~~math
  L_x(S)=\frac1p\sum_{t\in\mathbb F_p}\prod_{j\in S}g_p(t x^j)
        =\int |m_{x,S}(\theta)|^2\,d\theta .
~~~

The equality follows by integrating the signs in two independent readings; the difference of their two frequency indices is uniform. Put $A_S(T)=\sum_{j\in S}T^j$ over $\mathbb F_2$ and write $\bar P$ for the reduction of the same catalogue polynomial in (3). When $\bar P\nmid A_S$, every vector of odd coefficients in (3) gives $P\nmid W$. Therefore the entire algebraic Walsh moment vanishes and (3) equals $L_x(S)$. In particular the weighted sum of $L_x(S)$ over all such masks, with weights $\kappa^{|S|}$, is at most $(1+\kappa)^n e^{Cn/\log n}/p$ at the slow multiplier.

One can take a small list of masks without the factor $(1+\kappa)^n$. For every dyadic width choose in advance at most $\exp(O(n/\log n))$ nonempty masks. Sum (3) over this list before applying Markov. At all but a density-zero set of primes, every listed mask with $L_x(S)>e^{C'n/\log n}/p$ is divisible in the sense $\bar P\mid A_S$, at every slow multiplier. The constant also accounts for the size of the list. For instance, choose the full $n$ sites and all $n$ masks omitting just one site. If the full statistic and any punctured statistic are both at least $p^{-1+\delta}$ for fixed $\delta>0$, the original word has $K_n(p,x)\ge e^{n/16}$. Indeed the two binary polynomials differ by a monomial, and no nonconstant $\bar P$ with constant one divides both. This conclusion uses masks with $n$ and $n-1$ sites and needs only the field element $x$. If several punctures alone exceed the threshold at a slow multiplier, their deleted indices are all in one residue class modulo the multiplicative order of $T$ in $\mathbb F_2[T]/(\bar P)$, by subtracting their binary polynomials.

An averaged test can use exponentially many masks without a loss. Pair sites by $i\leftrightarrow n-1-i$, setting aside the fixed site if $n$ is odd. In the innermost pair keep only the lower site $j$. In every other pair include either both sites or neither, by independent fair choices. Every resulting $A_S$ differs from its length-$`n`$ reversal by $T^j(1+T^v)$ with $v=1$ or $2$. If $\bar P\mid A_S$, reciprocity would give $\bar P\mid1+T^v$ and $d\le2$. There is no nontorsion reciprocal unit of degree at most two with $H<7/25$, by the integral trace of a real quadratic norm-one unit. Thus all these algebraic moments vanish. Average (3) over the mask law before counting primes; its total mass is one. It follows that at the slow multiplier the following single nonnegative rational statistic is at most $e^{C'n/\log n}/p$:

~~~math
 \frac1p\sum_{t\in\mathbb F_p}g_p(t x^j)
           \prod_{\substack{i\lt n-1-i\\i\ne j}}
           \frac{1+g_p(t x^i)g_p(t x^{n-1-i})}{2}.
~~~

The product averages the paired choices exactly. The same upper bound holds for any probability law on these masks fixed before the dyadic prime selection, with the density-one set allowed to depend on that law.

## Boxes and ordinary binary collisions

At these primes, after further density-zero exclusions, deterministic box probabilities on any $k=o(n/\log n)$ original positions agree with the corresponding algebraic character probabilities to absolute error $p^{-1+o(1)}$, uniformly over the box and positions. For a half-open interval convolve its indicator with the Fejér kernel of cutoff $2^n$. The kernel has mean distance to zero $O(n/2^n)$, by integrating its bound $`O(\min(2^n,1/(2^n\|u\|^2)))`$. A shift by $u$ changes the interval on arcs of total length at most $`2\|u\|`$. Each single field phase is uniform on the $p$-grid and each algebraic phase is uniform on the circle. Telescoping the product therefore costs $O(kn/2^n+k/p)$ in the two expectations. The smoothed factors have Fourier coefficients bounded by $1/\max(1,|h|)$ and supported on $|h|\le2^n$.

In the difference of smoothed expectations only modular zeros that are nonzeros at $\alpha$ contribute. Sum their absolute weights by the same prime-divisor argument as in (3), now with coefficient sum per mask at most $(C_1 n)^k$ and log norm per nonnative vector $O(n^2)$. Over $\binom nk$ choices of sites and the whole catalogue the dyadic cost is at most $\binom nk(C_1n)^k e^{O(n/\log n)}$. Normalize by the first two factors and repeat Markov over $k$. The resulting bound for a box probability discrepancy is $p^{-1}e^{O(n/\log n)}\binom nk(C_1n)^k$, absorbing the smoothing error. This proves the assertion, also when many rational relations among the powers prevent uniform distribution on the full $k$-torus.

For the fair ordinary binary word, using $\cos^2(\pi u)$ at each coordinate assigns Fourier weights $1/2,1/4,1/4$ to $0,1,-1$. They sum to one. The same prime count at full width thus bounds the excess modular collision probability over its algebraic value by $e^{O(n/\log n)}/p$. This comparison leaves the algebraic collision probability itself to be bounded. [Earlier fair-word resultant transfer and reversal](../2026-12-11/how-often-a-binary-collision-at-a-prime-survives-reversal.md)

## A degree cutoff from the observed punctures

Even one puncture suffices in many positions. If the statistic after deleting $j$ is at least $p^{-1+\delta}$ for fixed $\delta>0$, every catalogue lift at a slow multiplier satisfies

~~~math
                  d\le\gcd(j,n-1)+\gcd(j+1,n+1).
                  \tag{4}
~~~

Indeed let $A=1+T+\cdots+T^{n-1}$. The reciprocal polynomial $\bar P$ divides $A+T^j$, so also divides the reversal $A+T^{n-1-j}$ taken at length $n$. This gives $T^{n-1-2j}=1$ in the quotient, where $T$ is invertible. Multiplying the first relation by $T+1$ and replacing $T^n$ by $T^{2j+1}$ gives $\bar P\mid(T^j+1)(T^{j+1}+1)$. Set $m=|n-1-2j|$. When $m>0$, take the gcd of this product with $T^m-1$. Its degree is at most $\gcd(j,m)+\gcd(j+1,m)$ since the gcd with a product divides the product of the two gcds. The binomial gcd identity works in every characteristic and gives the same bound at $j=0$ using $\gcd(0,m)=m$. The two integer gcds equal those in (4). For $m=0$ the right side is $n$ and the bound holds directly.

In particular, at **every** width deletion of site $j=1$ forces $d\le3$ if its statistic is strong and growth is slow. The test can be strong on arbitrarily long words. Let $x$ be any residue root of $T^3-T-1$ and $n=7k+5$. In the cubic power basis the first seven powers have columns $(1,0,0),(0,1,0),(0,0,1),(1,1,0),(0,1,1),(1,1,1),(1,2,1)$. Directly summing these columns with signs gives two zero sign words on sites $0,2,3,4$ and eight on all seven sites. Concatenate the first choice with $k$ translated seven-site blocks. Every such odd-coefficient word vanishes at $x$. The nonnegative Fourier formula for $L_x$ therefore gives

~~~math
            L_x(\{0,\ldots,n-1\}\setminus\{1\})
            \ge 2(4/\pi^2)^4\bigl(8(4/\pi^2)^7\bigr)^k
            =p^{-0.87442083\ldots+o(1)} .
~~~

Chebotarev gives a positive proportion of completely splitting primes in every sufficiently large dyad of the indicated widths. Their residue roots have order at least $n$ for large $n$, since the nonzero norm of $\rho^a-1$ at the plastic root $\rho$ is at most $8\rho^a<p$ for $1\le a<n$. [Dyadic splitting at the plastic root](the-critical-proportion-for-square-root-growth-at-two-prime-strides.md#ordinary-words-giving-the-matching-upper-bound)

Fix $\delta>0$. Let $J$ contain all deleted positions whose punctured statistic is at least $p^{-1+\delta}$, and suppose it contains at least two indices. Set

~~~math
 g=\gcd\{|j-j_0|:j\in J\},\qquad j_0\in J.
~~~

At a sufficiently large prime in the density-one set, every lift under the threshold $K_n<e^{n/16}$ has **degree at most $g$**. Indeed the preceding puncture divisibilities give $T^{j-j_0}=1$ in $\mathbb F_2[T]/(\bar P)$ for each $j\in J$, since $T$ is invertible there. Bézout gives $T^g=1$ in the same quotient. Hence $\bar P$ divides $T^g-1$ and $d=\deg\bar P\le g$. This uses the gcd even if every pair of observed indices is far apart.

For $g\le55$, or for any single qualifying puncture with right side of (4) at most 55, this proves $K_n(p,x)\ge e^{n/16}$. The degree minima through 55 and the odd-degree nonreciprocal bound give $M(P)>7/6$. Write $H=\log M(P)$. For the units in the catalogue the largest native binary atom is at most $e^{-n I(H)}$, where $I(H)>(1/2+1/2000)H$ throughout $0<H\le\log3$. The native collision probability obeys the same upper bound. Since $\log(7/6)/2>1/16$, the modular collision excess above leaves the full collision probability below $e^{-n/16}$. Its reciprocal is a lower bound on the number of endpoints by Cauchy–Schwarz. [Degree minima of Mossinghoff, Rhin and Wu](https://doi.org/10.1080/10586458.2008.10128872) · [Odd-degree bound](https://arxiv.org/pdf/1211.3110#page=2) · [Finite-width bound for the largest binary atom](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

For $g\le10{,}233{,}881{,}290{,}511{,}792{,}007$ the degree certificate gives $H>1/2000$, so the same proof gives $K_n(p,x)\ge e^{n/4000}$. More generally at any fixed cutoff $g\le G$ with $G\ge2$, Voutier gives $H>2/\log^3(3G)$, yielding $K_n(p,x)\ge \exp(n\min(1/16,1/\log^3(3G)))$ for all sufficiently large good primes. The strict factor $1/2+1/2000$ absorbs the modular error uniformly. [Powered-discriminant degree certificate](an-all-prime-binary-subset-bound-through-four-septillion-positions.md#what-the-next-window-requires-of-the-conjugates) · [Voutier, Corollary 2](https://arxiv.org/pdf/1211.3110#page=4)

One infinite family of gcds admits the same positive conclusion with unbounded $g$ and $d$. Let $b$ be the odd part of $g$. Since $T^b-1$ is squarefree modulo two, all irreducible factors of $\bar P$ divide it, and their multiplicities in $\bar P$ are each at most $d$. Hence $\bar P$ divides $T^m-1$ for $`m=b\,2^{\lceil\log_2d\rceil}<2bd`$. This puts $\alpha^m-1$ in $2\mathbb Z[\alpha]$ and $\alpha^{2m}-1$ in $4\mathbb Z[\alpha]$. Its nonzero absolute norm is at least $4^d$ and at most $2^d e^{2mH}$, by taking the product over the conjugates. Thus $H>\log2/(4b)$. Whenever $b$ is fixed the preceding collision bound gives

~~~math
                    K_n(p,x)\ge
               \exp\!\big(n\min(1/16,\log2/(8b))\big).
~~~

In particular **every power-of-two gcd gives $K_n(p,x)\ge e^{n/16}$**, irrespective of the size of the gcd. The argument still allows a multiplier with fewer than two qualifying punctures or with gcd of unbounded odd part.
