# Which finite list governs a digit sumset at exponential alphabet size?

For an odd prime $p$ put $n=\lceil\log_2p\rceil$, fix $\sigma>0$, and set $L=\lceil n e^{\sigma n}\rceil$. Let $S_n(y)$ be the set of binary subset sums of $1,y,\ldots,y^{n-1}$ in $\mathbb F_p$. Its ordinary $L$-fold sumset $L S_n(y)$ uses digits $0,\ldots,L$ independently at all $n$ positions. Use multipliers of order $>\sqrt p$. For a monic minimal polynomial $P$ of a nontorsion algebraic unit, write $d=\deg P$, $H=\ln M(P)$ and $C_\sigma(P)=H+\sigma d$.

For every fixed $0<a<\ln2$, at all sufficiently large primes and **every** such $y$,
~~~math
 |L S_n(y)|<e^{an}
 \quad\Longleftrightarrow\quad
 P(y)=0\bmod p\ \text{for some }P\text{ with }C_\sigma(P)<a.             \tag{1}
~~~
The list on the right is finite: $d<a/\sigma$, $M(P)<e^a$, and each coefficient of $P$ has magnitude at most $e^a\binom dj$ at index $j$. Equality $C_\sigma(P)=a$ is excluded by the factor $n$ in the alphabet size.

In particular, for **every** $\sigma\ge1/560$ and all sufficiently large $p$, the actual sumset at every indicated order has at least $e^{n/7}$ elements. This includes $\sigma=1/520$. It suffices to test a polynomial minimizing $C_\sigma$. Its root $\alpha$ generates the same field as every positive power: if $E=\mathbb Q(\alpha^j)$ were a proper subfield of $\mathbb Q(\alpha)$, the relative norm to $E$ would be a lower-degree nontorsion unit of no larger measure, contrary to minimality. Its $j$th power is $(\alpha^j)^{[\mathbb Q(\alpha):E]}$. Grouping the conjugates above each embedding of $E$ bounds the measure of the norm by $M(\alpha)$. Existence of a minimizing polynomial follows from the finite bounds on all competitors of any fixed candidate.

Through degree 55 the certified census gives $M(P)\ge\tau>e^{1/7}$, where $\tau$ is the degree-ten benchmark. Nonreciprocal units satisfy Smyth's larger lower bound. Odd-degree irreducible nontorsion units are nonreciprocal. At each even degree from 56 through 66, the mixed-signature determinant verification gives $H>\ln(21/20)$ for a power-stable reciprocal unit, so $H+56/560>1/7$. [Census through degree 55](../2026-12-14/the-rational-degree-series-at-bounded-stable-degree.md#the-exact-series-at-stable-degree-55-and-threshold-65) · [Mixed-signature verifier, including degree 66](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#the-unrestricted-coefficients-through-the-ninth-dyadic-width)

For $68\le d\le79$ use Voutier's strengthened constant $0.56$, valid throughout $22\le d\le190$. The ratio $\ln\ln d/\ln d$ decreases on this range. At $d=79$ it exceeds $0.337$, since $4.367<\ln79<4.37$ and $\ln4.367>1.474$. Hence $H+68/560>0.56(0.337)^3+68/560>1/7$. Finally $d\ge80$ gives $d/560\ge1/7$ on its own, with $H>0$. [Voutier, theorem and strengthened range immediately before Corollary 2](https://arxiv.org/pdf/1211.3110#page=4)

## Extracting a polynomial of bounded degree at every prime

Write $Q=\ln p$ and choose $w=\sigma n/4$. At each width $t\le n$ consider the lattice of coefficient vectors vanishing at $y$ modulo $p$. Let $d_0$ be the determinant of the part of the lattice with slopes at most $w$ in its stable filtration and let $k$ be its real codimension. The Gaussian estimate gives
~~~math
 \ln |L S_t(y)|\ge\ln d_0+(w-\ln K)k-o(1),
 \qquad K=(1-e^{-1/(2e)})^{-1},
~~~
uniformly through these widths. In the proof with Gaussian parameter $\sqrt L$, the error is at most $8n\exp[-L/(2e^{1+2w})]$, which tends to zero, and $\sqrt L>e^w$. Thus the use of a growing slope is permitted directly in the estimate. The low lattice has determinant at least one since it is integral, and the complementary projected lattice has determinant greater than $e^{wk}$ when $k>0$. Their product is $p$, so $k\le Q/w\le4\ln2/\sigma$. [Gaussian mass estimate (3) and the last equal pair of codimensions](../../research/lehmer-mahler-measure/the-mahler-exponent-for-growing-digit-alphabets-at-every-prime.md#choosing-the-prefix)

Suppose the left side of (1) holds. If $k=0$ at any prefix, then $d_0=p$ there, contradicting $Q-an\to\infty$ by padding with zero digits. Otherwise $w>2Q/n$ eventually. At the last pair of adjacent equal codimensions the shift-determinant estimate supplies a primitive integral polynomial $G$ vanishing at $y$, of degree at most $k$, with $\ln d_0\ge(n-2k)\ln M(G)$. Consequently
~~~math
 an>(n-2k)\ln M(G)+(w-\ln K)k-o(1).
~~~
Since $k>0$ and $w-\ln K>2a+1$ eventually, $\ln M(G)<a$. Some irreducible factor $P$ vanishes at $y$. It is a unit polynomial after normalization since $y\ne0$ and $M(G)<2$ excludes a nonunit endpoint coefficient. Its degree is at most $4\ln2/\sigma$, fixed. A cyclotomic factor would have degree at least $\varphi(\operatorname{ord}_p y)$, which tends to infinity. Hence (for this $\sigma,a$) **every** hit is a reduction of a member of one fixed finite family with $H<a$. [Shift determinant and marked polynomial](../../research/lehmer-mahler-measure/the-mahler-threshold-for-logarithmic-diameter-in-a-prime-cycle.md#the-determinant-at-the-last-equal-pair)

## Reading the phase of a fixed source

For a fixed $P$ and its root $\alpha$, an integer alphabet with cap $B\ge B_P$ has the native estimate
~~~math
 c_P B^d e^{nH}\le |B S_n(\alpha)|\le (1+2nB)^d e^{(n-1)H}
 \qquad(n\ge 2d).
~~~
For the lower bound, evaluate the continuous coefficient box $[B/4,3B/4]^n$ at the real and complex embeddings, using two real coordinates for each complex pair. Its volume is at least a constant times $B^d M(P)^n$. Indeed the first $d$ columns of the embedding matrix span, and their centered box contains a product of intervals and discs. The last $d$ columns give the same product scaled coordinatewise by the conjugates to power $n-d$. In their Minkowski sum take the last product at expanding places and the first one at all other places. To round, divide the real word by $P$ and round quotient and remainder coefficients to nearest integers. The resulting integral word has width at most $n$ and its coefficient error is at most $(\|P\|_1+1)/2$ at each site. For large $B$ its digits lie in $[0,B]$. In embedding space the error comes entirely from the remainder, hence lies in a fixed bounded box. The volume bound follows by covering with one such box per endpoint. For the upper bound scale each coordinate by $\max(1,|\sigma_i(\alpha)|^{n-1})^{-1}$, where $\sigma_i$ denotes an embedding. The scaled endpoint vectors have maximum absolute coordinate at most $nB$. Two distinct vectors have distance at least $M(P)^{-(n-1)/d}$ in this norm by integrality of the field norm. Disjoint translated balls of half this radius give the upper bound. [Native norm packing and the nearest-integer rounding argument](../2026-12-09/recovering-the-full-mahler-infimum-from-the-first-binary-repeat-in-a-prime-cycle.md#rounding-one-signed-relation-recovers-the-full-measure)

If $C_\sigma(P)<\ln2$, every sufficiently large prime reduction of $\alpha$ preserves this entire digit partition for $B=L$. A nonzero difference has absolute norm at most $(nL)^d e^{(n-1)H}<p$ eventually. The native bounds therefore give
~~~math
 n C_\sigma(P)+d\ln n+O_P(1)
 \ \le\ \ln |L S_n(y)|\
 \le\ n C_\sigma(P)+O_{P,\sigma}(\ln n).                              \tag{2}
~~~
In particular a source with $C_\sigma(P)=a$ stays above $an$ eventually. If a source extracted above has $C_\sigma(P)\ge\ln2$ and $H<a$, choose a fixed $0<\sigma'<\sigma$ with $a<H+d\sigma'<\ln2$. Applying (2) to the smaller alphabet and using monotonicity again rules out a hit. This proves (1), uniformly by finiteness of the extracted family.

## The exponent at individual multipliers and its lower limit

Define $E_\sigma(p,y)$ as the minimum of $\ln2$ and the $C_\sigma(P)<\ln2$ from the finite list with $P(y)=0\bmod p$. Then
~~~math
                \frac{\ln |L S_n(y)|}{n}=E_\sigma(p,y)+o(1)
~~~
uniformly over all the eligible $y$ as $p\to\infty$. The upper bound follows from reduction, the native estimate, and $|L S_n|\le p$. To prove the lower bound, any sequence violating it by a fixed margin has a subsequence with $E_\sigma(p,y)$ constant, since it takes finitely many values. Use (1) at a positive fixed $a$ strictly between the lower observed rates and this value (passing to a subsequence with rates converging). The resulting factor contradicts the definition of $E_\sigma(p,y)$.

Taking the minimum over eligible $y$ and its lower limit over primes gives exactly
~~~math
            \min\!\left(\ln2,\inf_P\{\ln M(P)+\sigma\deg P\}\right).      \tag{3}
~~~
For any fixed source below the cap, a positive proportion of primes in each large dyad split its polynomial. The fixed-source order estimate excludes only a density-zero set when requiring its reductions to have order $>\sqrt p$. Formula (2) attains its exponent along these primes. When there is no source below the cap, the pointwise formula gives the capped limit at all eligible multipliers. The right side of (3) tends to the unrestricted log-measure infimum as $\sigma\downarrow0$, by testing each fixed source. A lower bound uniform in that limit is open. The spectral entropy-energy inequality for almost invariant vectors also charges for the degree of a marked polynomial. Here the observable is the ordinary cardinality of one digit sumset. [Order estimate for a fixed source](a-partition-coefficient-at-the-square-of-the-binary-width.md#many-near-equalities-at-one-exact-order) · [Spectral degree and measure inequality (1)](../../research/lehmer-mahler-measure/what-an-almost-invariant-vector-costs-in-degree-and-mahler-measure.md)

## Exact coverage at the cap

At every sufficiently large prime and every eligible $y$, one has
~~~math
                   L S_n(y)=\mathbb F_p
                   \quad\Longleftrightarrow\quad E_\sigma(p,y)=\ln2 .     \tag{4}
~~~
For the forward direction, any member of the finite list below the cap supplies the strict upper bound in (2) for large $p$.

First consider a scalar reduction of a fixed unit polynomial with $H+d\sigma\ge\ln2$. In its real Minkowski space divide each coordinate by $\max(1,|\sigma_i(\alpha)|^n)$ and use the maximum absolute-coordinate norm. The inner digit box from the native proof, after evaluation and this rescaling, contains a translated ball of radius $c_P L$ by the first- and last-block argument. Every point of $\mathbb Z[\alpha]$ in the evaluated inner box is attained **exactly** by integral digits in $[0,L]$: the remainder upon dividing the real word by $P$ is already integral, by uniqueness of its representation in the real power basis and membership in the integral power order. Rounding the quotient preserves the value at $\alpha$.

The kernel of reduction on the power order is an ideal $J$ of index $p$. In the rescaled embedding its lattice has determinant $c'_P p e^{-nH}$. Every nonzero element has rescaled norm at least $D=(p e^{-nH})^{1/d}$ because its unscaled field norm is a nonzero multiple of $p$. Minkowski's second theorem on the unit ball then bounds the last successive minimum by $O_P(D)$: the first $d-1$ are each at least $D$ and their full product is $O_P(D^d)$. Independent vectors of length $O_P(D)$ generate a sublattice with covering radius $O_P(D)$, which bounds the covering radius of $J$. Since $p<2^n$ and $H+d\sigma\ge\ln2$, we have $D\le e^{\sigma n}$, whereas $L\ge n e^{\sigma n}$. Each coset of $J$ thus meets the translated inner ball and contributes its residue to the digit sumset. This proves exact coverage even at equality.

Finally let $\sigma'=\sigma/2$ and $L'=\lceil n e^{\sigma'n}\rceil$. If $E_\sigma(p,y)=\ln2$ but $E_{\sigma'}(p,y)<\ln2$, the multiplier is a reduction of one of the finitely many $\sigma'$-sources and has $H+d\sigma\ge\ln2$ at that source. The preceding argument applies uniformly to this finite family. If $E_{\sigma'}(p,y)=\ln2$, the pointwise formula gives $|L' S_n(y)|=\exp(n\ln2-o(n))$ uniformly. There are $\lfloor L/L'\rfloor=\exp((\sigma-\sigma')n+o(n))$ copies available. Their sum is the entire prime field by repeated Cauchy–Davenport, which gives cardinality at least $\min(p,1+\lfloor L/L'\rfloor(|L'S_n|-1))$. This completes (4).

The earlier count of almost invariant additive characters gives the same penalized minimum in (3) with $t=\sigma/\ln2$ and logarithms to base two. Its census calculation transfers to this ordinary support observable. For $\sigma\ge(\ln\tau)/46$, (3) equals
~~~math
                 \min\{\ln2,\ \ln\tau+10\sigma,\ \ln\theta+3\sigma\},
                 \qquad \theta^3=\theta+1,\quad\theta>1 .
~~~
The minimizing branch switches between degrees ten and three at $\sigma=\ln(\theta/\tau)/7$. By (4), at and above $\sigma=(\ln2-\ln\theta)/3$ every eligible mark covers the entire field at every sufficiently large prime. Below this value a fixed source has cost below the cap and supplies noncoverage on a positive proportion of primes in each large dyad. This gives the exact transition for full coverage with the specified alphabet. [Almost-invariant character count and evaluation (3)](../2026-12-13/the-sharp-count-of-almost-invariant-characters-at-exponential-tolerance.md)

## Ordinary binary growth from a missing residue at a power

Use $\sigma=(\ln2)/56$, so $L=\lceil n2^{n/56}\rceil$. Write $Y_n(\alpha)$ for the number of ordinary binary sums at an algebraic number $\alpha$. Fix $0<\epsilon<1/2$. On density-one primes, simultaneously at every $x$ of order $>\sqrt p$,
~~~math
 \bigl(\exists j\le p^{1/2-\epsilon},\ j\ge1:
            L S_n(x^j)\ne\mathbb F_p\bigr)
 \quad\Longrightarrow\quad |S_n(x)|\ge Y_n(\tau)\ge\tau^n .             \tag{5}
~~~
Here $\tau=1.176280818\ldots$ is the degree-ten benchmark. The stronger finite-width minimum $Y_n(\tau)$ is attained at a positive proportion of primes in every sufficiently large binary dyad. On the retained primes equality in the first inequality is equivalent, among multipliers satisfying its premise, to being a scalar reduction of one of $\pm\tau^{\pm1}$ or their conjugates. The exceptional set per dyad $(X,2X)$ has size at most $X^{\max(2\log_2\tau,1-2\epsilon)+o(1)}$.

Indeed $y=x^j$ has order at least $\operatorname{ord}_p(x)/j>p^\epsilon$. Both (1) and (4) hold uniformly at orders $>p^\epsilon$: the order cutoff in extraction excludes cyclotomic polynomials of bounded degree, and $\varphi(\operatorname{ord}_p y)\to\infty$ uniformly here. The exact-coverage proof uses that same extraction at two fixed parameters. Missing a residue therefore gives a scalar root $y$ of a member $Q$ of the fixed finite list $H+\sigma d<\ln2$. All have degree at most 55 since $H>0$.

It suffices to study marks with $|S_n(x)|\le Y_n(\tau)$. Fix a rational $\tau<b<\sqrt2$. Lattice packing gives $Y_n(\tau)\le O_\tau(n^{10})\tau^n<b^n$ eventually. The binary partition theorem at the full width $n$ gives, outside $X^{2\log_2 b+o(1)}$ dyadic primes, a nontorsion algebraic unit $\alpha$ reducing to $x$ with $Y_n(\alpha)=|S_n(x)|$. Its minimal polynomial $P$ has degree at most $n$ and bounded measure, hence belongs to a catalogue of size $X^{o(1)}$. [Exact partition transfer at the natural prime width](../2026-12-15/the-longest-collision-free-prefix-at-a-first-drop-in-a-prime-cycle.md#transfer-at-the-natural-prime-width)

For every such $P$ whose root has stable degree greater than 55, $R=\operatorname{Res}(P,Q(T^j))$ is nonzero: $\alpha^j$ has degree greater than $\deg Q$. A simultaneous reduction requires $p\mid R$. The bound $|R|\le\|Q\|_1^{\deg P}M(P)^{j\deg Q}$ shows that summing over the fixed list $Q$, the catalogue $P$, and $j\le (2X)^{1/2-\epsilon}$ excludes at most $X^{1-2\epsilon+o(1)}$ primes. The retained lift has stable degree at most 55. For $n\ge6000$ the exact binary minimum in that class is $Y_n(\tau)$, and equality forces the stated signed classes. For every $n$, $Y_n(\tau)\ge\tau^n$. Taking the infimum of the exceptional upper exponents over rational $b>\tau$ proves the asserted exceptional count. [Power-reading resultant sieve](what-one-seventh-growth-forces-on-the-measure-of-a-lift.md#a-power-reading-of-bounded-degree-and-height) · [Exact minimum and its equality cases at stable degree at most 55](../2026-12-15/which-degrees-can-change-the-tail-of-the-minimum-subset-sum-series.md)

Conversely $\ln\tau+10\sigma<\ln2$. Every sufficiently large scalar reduction of the benchmark preserves its full digit partition by (2), including its binary subpartition. It therefore has $|S_n(x)|=Y_n(\tau)$ and already misses a residue at $j=1$. Sign changes translate binary endpoints after reflecting digits at odd positions, and inversion simply reverses and rescales the word. The fixed-source order estimate used in (3) puts such reductions of order $>\sqrt p$ at a positive proportion of primes in each large dyad. Whether the premise of (5) can be ensured for every candidate of slow binary growth remains open.
