# How long ratios of power differences identify their exponents at a slow multiplier

Put $n=\lfloor\log_2p\rfloor$. Let $K_n(y)$ count the distinct ordinary binary subset sums of $1,y,\ldots,y^{n-1}$ in $\mathbb F_p$. Suppose $`\mathop{\mathrm{ord}}_p(y)>p^{1/3}`$. For $`1\le L<\mathop{\mathrm{ord}}_p(y)/2`$ consider the ordered pairs $(i,j)$ of distinct nonzero integers in $[-L,L]$, and the reading
```math
                          R_y(i,j)=\frac{y^i-1}{y^j-1}.
```
The results also hold on the sublist $1\le i\ne j\le L$; at the endpoint $L=\lfloor p^{1/3}\rfloor$ this positive sublist requires only $`\mathop{\mathrm{ord}}_p(y)>L`$.

There is one set of primes of relative density one with the following properties along every sequence with $K_n(y)=p^{o(1)}$.

* For each fixed $\epsilon>0$, every reading identifies its ordered pair when $L\le p^{1/5-\epsilon}$.
* At $L\le p^{1/3-\epsilon}$ a proportion $1-o(1)$ of the pairs have a reading attained by no other pair. This holds uniformly for $L\ge2$.
* At the endpoint $L=\lfloor p^{1/3}\rfloor$, the positive sublist gives at least $p^{2/3-o(1)}$ distinct ratios. At $L=\lfloor p^{1/3}/3\rfloor$ the same estimate holds for signed exponents.

In particular a three-point match between the initial power list and a nonconstant affine image of itself with nonzero translation at length $\le p^{1/5-\epsilon}$ excludes a subpower binary support on these primes. At lengths up to $p^{1/3-\epsilon}$ almost every pair of grid points with different coordinates in each projection determines a line with precisely two grid points, as the length tends to infinity. This is a condition on one multiplier. It does not require any short power to have a rational representative of small height. [Earlier all-prime bound for projective images on a shorter progression](../../solved-conjectures/research/lehmer-mahler-measure/how-projective-images-separate-a-short-geometric-progression.md)

## Native uniqueness

Let $\alpha$ be a nontorsion algebraic unit whose irreducible polynomial is reciprocal. The map $\alpha\mapsto\alpha^{-1}$ extends to a field automorphism $\iota$ of $\mathbb Q(\alpha)$. The ratio $R=R_\alpha(i,j)$ is nonzero and satisfies $\iota(R)/R=\alpha^{j-i}$. Thus equal readings for $(i,j)$ and $(k,l)$ give $t=i-j=k-l\ne0$. Cross multiplication now gives $(\alpha^t-1)(\alpha^l-\alpha^j)=0$. Nontorsion gives $l=j$ and then $k=i$. All four exponents may have either sign.

For two different index pairs, clear the denominators and negative powers in their comparison to obtain an integer polynomial $F$ of degree at most $4L$ and coefficient one-norm at most eight. Native uniqueness makes $F(\alpha)\ne0$. If the readings agree at a reduction of $\alpha$, its prime divides $N(F(\alpha))$. With $d=\deg\alpha$ and $H=\ln M(\alpha)$,
```math
                  \ln|N(F(\alpha))|\le d\ln8+4LH.                       \tag{1}
```
This product bound uses the conjugates separately; no prime splitting assumption enters.

## A dyadic bound for all lengths and multipliers

Use $X=2^n$. At each integer $e$ with $1\le e\le c n$ the finite-rank inverse theorem supplies a catalogue of at most $\exp(C_0(1+e^2/n))$ nontorsion unit polynomials covering the high-order marks with $\ln K_n(y)\le e$. Their degrees are $O(n)$ and their logarithmic measures are $O((e+1)/n)$. To apply the result formulated at $\lceil\log_2p\rceil$, the dissociated rank at that width is at most $\ln K_n(y)/\ln2+1$. With $c$ sufficiently small Smyth's gap for nonreciprocal units makes each relevant factor reciprocal. The weaker order condition in the source theorem is already implied by $`\mathop{\mathrm{ord}}_p(y)>p^{1/3}`$. [Catalogue and bounds](../../solved-conjectures/research/lehmer-mahler-measure/how-many-algebraic-sources-can-explain-a-small-dissociated-rank.md) · [Smyth's nonreciprocal bound](https://doi.org/10.1112/blms/3.2.169)

Let $T_y(L)$ count ordered comparisons of different ordered pairs with equal defined readings. At each dyadic $L\le4X$ and level $e$, sum over the primes in $[X,2X)$ the maximum of $T_y(L)$ over eligible marks at the prime, allowing only nonzero denominators. The sum is
```math
                \ll \exp(C_0(1+e^2/n))\,L^4(1+L/n).
```
Indeed for a fixed polynomial and comparison, the event at even one of its reduction roots costs at most $O(1+L/n)$ dyadic prime divisors in (1). Summing over the $O(L^4)$ comparisons and the catalogue bounds the sum of the maxima. For this upper bound it is harmless for a numerator to vanish at a modular root.

There are $O(n^2)$ combinations of level and dyadic length. Markov's inequality, followed by rounding $L$ upward on the dyadic grid, gives outside $O(X/n^3)$ primes
```math
         T_y(L)\ \ll\ \frac{n^5}{X}
                 \exp(C_0(1+e^2/n)) L^4(1+L/n)                         \tag{2}
```
simultaneously at all the levels and lengths $1\le L\le 2X$. For a subpower support take $e=\max(1,\lceil\ln K_n(y)\rceil)=o(n)$. The factor $n^5\exp(C_0(1+e^2/n))$ is $p^{o(1)}$. In the first range (2) is less than one. In the second it is $o(L^2)$, and every ambiguous pair accounts for at least one ordered comparison. At the critical length the positive sublist has $M=L(L-1)$ valid pairs. Cauchy–Schwarz gives at least $M^2/(M+T_y(L))$ different readings. This proves the three statements. For fixed $\epsilon$ the first two conclusions also hold with $K_n(y)\le p^{\delta_\epsilon}$ for some fixed $\delta_\epsilon>0$, since the catalogue cost has exponent $O(\delta_\epsilon^2)$.

## Lines through the power grid

Write $`A=\{1,y,\ldots,y^{L-1}\}`$. If $Y=aX+b$ with $ab\ne0$ contains a point $(y^s,y^t)$, normalize by these two coordinates. For every other point on the line the pair $(j,i)$ of output and input exponent differences has reading $R_y(j,i)=a y^{s-t}$. This scalar differs from one since $b\ne0$, so $j\ne i$. If there are two further points they give different ordered pairs with the same reading. The exact range of (2) therefore gives $|A\cap(aA+b)|\le2$ for all $a,b\ne0$ at once.

For the almost-everywhere assertion, a rooted ordered triple on a line with $ab\ne0$ determines, injectively, its first grid point and an ordered comparison counted by $T_y(L)$. There are at most $L^2T_y(L)$ triples. The ordered pairs on lines with at least three matches are no more numerous than those triples. Lines through zero with nonzero slope account for $O(L^3)$ ordered pairs, since their slopes are powers $y^u$ with $|u|<L$ and each such line has at most $L$ grid points. There are $L^2(L-1)^2$ ordered pairs whose two coordinates both change. Thus at $L\le p^{1/3-\epsilon}$, $L\to\infty$, all but $o(L^4)$ determine two-point lines. This count concerns affine incidence in the longer orbit; it gives no uniform lower exponent at the original binary width for a multiplier satisfying the incidence bounds.

## A growth certificate at every prime

There is an every-prime estimate in the reverse direction. Let $E=-\ln\Pr(U(y)=V(y))$ for two independent fair binary words of the original width $n$. Write $`A_L=\{y^i:0\le i<L\}`$, with $`L\le\mathop{\mathrm{ord}}_p(y)`$. If a nonmonomial nonzero $g\in\mathbb F_p[T]$ of degree $D\ge1$ maps more than $2D$ distinct members of $A_L$ back into $A_L$, then, with an absolute constant,
```math
        \ln K_n(y)\ \ge\ E
          \ \gg \frac{\ln p}
           {(D+1)\ln(2D+2)+(D+1)^2 L/n}.                               \tag{3}
```
This applies for all sufficiently large $p$ and $`\mathop{\mathrm{ord}}_p(y)>p^{1/3}`$, with unrestricted polynomial coefficients. At $D=1$, three points on an affine line with nonzero slope and intercept inside the square of a length-$`O(n)`$ power progression already certify the desired positive exponent at this specific multiplier. The conjecture would require a certificate or a different argument at every eligible multiplier.

Indeed, for $E\ge c n$ the bound is immediate. Otherwise the deterministic finite-rank theorem cited above gives a marked reciprocal unit with $d\ll E+1$ and $H\ll(E+1)/n$. The return probability is at most $1/2$ because adding the other independent bits to the first bit contracts squared collision probability, so $E+1\ll E$. For any $D+2$ of the matched pairs $(y^{i_j},y^{h_j})$, the determinant of the rows
```math
                    (1,T^{i_j},T^{2i_j},\ldots,T^{Di_j},T^{h_j})
```
vanishes at $T=y$. Its degree is at most $[D(D+1)/2+1]L$ and its coefficient one-norm is at most $(D+2)!$. If
```math
       d\ln((D+2)!)+[D(D+1)/2+1]LH < \ln p ,
```
every such determinant vanishes at $\alpha$: a nonzero value would have nonzero integral norm of magnitude below $p$ divisible by $p$. Applying the native reciprocal automorphism and reducing gives the same determinantal identities at $y^{-1}$. The rank of the first $D+1$ inverse columns is $D+1$ by Vandermonde. There is therefore a polynomial $h$ of degree at most $D$ with $h(y^{-i_j})=y^{-h_j}$ on every match. The polynomial $g(T)T^D h(1/T)-T^D$ has degree at most $2D$ and more than $2D$ roots, so $g$ divides $T^D$, a contradiction. Reversing the norm inequality gives (3). The related interpolation result allows each coordinate to be any slow multiplier. [Adaptive polynomial graphs on the entire slow set](how-many-slow-multipliers-can-a-polynomial-send-to-other-slow-multipliers.md)

## A numerical binary growth exponent from one three-point match

A different use of the ratio comparison gives a nearly sharp exponent at the original binary width. Let $\vartheta=1.324717957\ldots$ be the positive root of $T^3-T-1$. Put
```math
 A=\frac1{2\ln2}\ln
       \frac{\sum_{j\in\mathbb Z}\exp(-j^2/2)}
            {\sum_{j\in\mathbb Z}\exp(-j^2\vartheta^4/2)}
       =0.40331509\ldots .
```
On one density-one set of primes, suppose any nonconstant affine map with nonzero intercept matches three distinct points of $A_L$ to points of $A_L$. For any fixed $0\le\theta<1/5$, if $L\le p^{\theta+o(1)}$ and $`\mathop{\mathrm{ord}}_p(y)>p^{1/3}`$, then
```math
                 K_n(y)\ge p^{\min(A,\,1-5\theta)-o(1)} .               \tag{4}
```
In particular one three-point match at subpower length forces $p^{0.40331509\ldots-o(1)}$ distinct ordinary subset sums. A uniform exponent for this test cannot exceed $\log_2\vartheta=0.40568523\ldots$.

Use the rooted match to obtain two equal ratios with different pairs. For each of the $O(L^4)$ index comparisons, consider its nonzero polynomial $F$ above. It cannot have a nontorsion reciprocal irreducible factor: the reciprocal automorphism and the nonvanishing denominators at that factor would contradict native uniqueness. For a nonunit factor the same conclusion is unnecessary: distinct binary words have distinct evaluations at any nonunit other than zero since every nonzero root of a trimmed signed difference is an algebraic unit. A cyclotomic factor $\Phi_b$ has $b\le \deg(\Phi_b)(1+\log_2 b)$ by the elementary totient bound, so $b=O(L\ln(2L))$. Indeed the $i$-th smallest distinct prime divisor of $b$ is at least $i+1$, whence $b/\varphi(b)\le1+\log_2 b$. At the stated lengths the multiplicative order of $y$ excludes each cyclotomic factor for large $p$.

It remains to handle nontorsion unit factors $P$. They are nonreciprocal, so $H=\ln M(P)\ge\ln\vartheta$ by Smyth. For all $n$ the native fair collision probability $u_n(P)$ is at most $2^{-An}$. This follows by taking $r=2$, collision parameter $b=2$, in the reflected Gaussian inequality, dropping the nonnegative rank term, and using monotonicity of the denominator sum in $H$. A nonunit factor has native collision $2^{-n}$, so it satisfies the same bound. [Finite Gaussian inequality (3)](../../solved-conjectures/research/lehmer-mahler-measure/what-one-slow-binary-endpoint-costs-on-every-subset-of-its-sites.md#a-finite-bound-retaining-the-rank-in-each-arithmetic-progression) · [Smyth's theorem](https://doi.org/10.1112/blms/3.2.169)

For each fixed irreducible primitive factor $P$ of $F$ and dyadic prime $p$, write $u_n(y)$ for the modular collision probability. Any native collision survives at a root of $P\bmod p$. For an independent binary difference $W$ not divisible by $P$, every prime with a common root divides the nonzero integer resultant. The logarithm of its absolute value is at most $\deg(P)\ln n+(n-1)\ln M(P)$ by the product over the roots, including the leading coefficient. Averaging over $W$ bounds the sum over dyadic primes of the maximum excess $u_n(y)-u_n(P)$ over the reduction roots by this expression divided by $\ln X$; at a prime without a root take zero. For one $F$, the sum of the degrees of its distinct factors is at most $4L$, and the sum of their log measures is at most $\ln8$. Thus all comparisons together cost $O(L^4(1+L\ln n/n))$. The content and leading coefficient of $F$ have magnitude at most eight, so reduction at large primes always supplies an actual marked factor. Markov's inequality and $O(n)$ dyadic lengths give, outside $O(X/n^3)$ primes, excess at most $O(n^4 L^4(1+L\ln n/n)/X)$ for every such factor and root. The collision lower bound $1/K_n(y)$ now proves (4).

For sharpness in native measure, $R_\vartheta(1,-1)=-\vartheta=R_\vartheta(-2,1)$ follows from $\vartheta^3=\vartheta+1$. In the nonnegative power grid the three points $(1,\vartheta^3),(\vartheta,\vartheta^2),(\vartheta^2,1)$ lie on $Y=-\vartheta^2 X+\vartheta^5$. The other two conjugates are inside the unit disk. Hence native binary values on the real line are uniformly separated: the two contracting coordinates of any difference are bounded, and its nonzero integral norm is at least one. All values lie in a real interval of length $O(\vartheta^n)$, giving $K_n(\vartheta)=O(\vartheta^n)$. In fact $K_n(\vartheta)\gg\vartheta^n$: the attractor of the two real maps $t\mapsto t/\vartheta$ and $t\mapsto(t+1)/\vartheta$ is an interval, since $\vartheta<2$, and its $n$-fold cover by $K_n(\vartheta)$ intervals of relative length $\vartheta^{-n}$ proves the lower bound.

Completely split primes for this fixed cubic have positive natural density. Primes in $[X,2X)$ admitting a root of order at most $(2X)^{1/3}$ divide a product of nonzero norms of $\vartheta^j-1$ through that bound, whose log absolute value is $O(X^{2/3})$. They have relative density zero. For every sufficiently large reducing prime the native partition at $n$ survives exactly: a nonzero signed evaluation has absolute norm $O(\vartheta^n)<p$ by both contracting embeddings. Thus the four-site example attains $p^{\log_2\vartheta+o(1)}$ sums at eligible marks on a positive-density set. Formula (4) leaves an interval of less than $0.0024$ between the proved exponent and this example.

## The same numerical exponent through a power interval of length $p^{0.195}$

On a density-one set the conclusion $K_n(y)\ge p^{A-o(1)}$ from a three-point affine match holds throughout $L\le p^{0.195}$, with the order and affine hypotheses above. This improves (4) in the part of its range where $1-5\theta<A$.

Here are details of the label count. Outside $X^{2A+o(1)}$ primes, every mark with $u_n(y)\ge p^{-A}$ has a marked unit factor $P$ with $u_n(P)\ge(1-o(1))u_n(y)$. Indeed, take two independent nonzero returning binary differences. If their assigned marked irreducible factors differ, the squarefree part of their product has a repeated root modulo $p$. For each unconditioned pair of nonzero differences, the discriminant of this squarefree part costs $O(\ln n)$ dyadic primes: its degree is at most $2n$, its Mahler measure at most $n$, and the Vandermonde bound gives log absolute discriminant $O(n\ln n)$. Remove primes where the unconditional probability of this divisibility (both words nonzero) exceeds $(2X)^{-2A}/n$. Its conditional probability given both nonzero returns is then $o(1)$ uniformly, because an identically zero difference has probability $2^{-n}$. Two independent labels consequently agree with probability $1-o(1)$, which forces one label to have probability $1-o(1)$. It is a factor of a nonzero signed word and hence a unit of degree at most $n$. The order hypothesis excludes cyclotomic factors. [Two-return label selection](../../solved-conjectures/research/lehmer-mahler-measure/how-many-multipliers-can-have-binary-support-below-the-lehmer-number-threshold.md#finding-one-label-before-preserving-every-endpoint)

If $K_n(y)\le p^{A-\eta}$ for fixed $\eta>0$, the selected label has $H<H_0=\ln\vartheta$ for sufficiently large $p$, by the Gaussian bound used in (4). It is therefore reciprocal. Write
```math
 C(h)=\ln\sum_{j\in\mathbb Z}\exp(-j^2 e^{4h}/2),\qquad z=d/n .
```
The first $d$ independent digits give $z\le A+o(1)<1/2$. The rank term in the Gaussian inequality now gives
```math
  \tfrac12(C(0)-C(H))+z C(H)\le A\ln2+o(1),\qquad
  z\le \tfrac12(1-C(H_0)/C(H))+o(1).                                  \tag{5}
```
In counting labels it suffices to impose the bounds for $u_n(y)\ge p^{-A}$ and $H\le H_0$; these are independent of $\eta$.

Put $c=\frac12\ln(2\pi)$. Gaussian Poisson summation gives
```math
   c-2h\le C(h)\le c-2h+0.0035\qquad(0\le h\le H_0).
```
In fact the correction is $\ln(1+2\sum_{j\ge1}\exp(-2\pi^2 e^{-4h}j^2))$; bounding $j^2\ge 1+3(j-1)$ and using $\vartheta<1.32472$ gives the displayed upper bound. Combining with (5) and maximizing the resulting scalar expression yields
```math
 \frac{zH}{2\ln2}
   \le \frac{(\sqrt{c+0.0035}-\sqrt{c-2H_0})^2}{8\ln2}+o(1)
   <0.02381+o(1).
```
Indeed for $v=c+0.0035-2H$, the numerator before maximization is $(c+0.0035-v)(1-(c-2H_0)/v)$; the arithmetic–geometric mean bound gives the claimed square.

For $H\le0.27$ partition the range into fixed bins of logarithmic width at most $10^{-4}$. At a bin's upper height $`h_*>0`$ the number of polynomials of a given degree $d\to\infty$ is at most $`\exp[(1/2+o(1))dh_*]`$ by Dubickas and Konyagin's theorem (ii), since $`\exp(h_*)<\vartheta`$. Bounded degrees cost only finitely many polynomials. Replacing $H$ by the upper endpoint in $zH/(2\ln2)$ costs at most $10^{-4}/(4\ln2)+o(1)$. For $0.27<H\le H_0$ one may use their theorem (iii) at $\vartheta$ with exponent $(1+o(1))dH_0$: already (5) at $h=0.27$ gives $z<0.035+o(1)$ throughout this interval. Summing the degree and bin ranges therefore gives at most $X^{0.024+o(1)}$ labels in total. [Dubickas and Konyagin, Theorem (ii)–(iii)](https://matwbn.icm.edu.pl/ksiazki/aa/aa86/aa8643.pdf#page=3)

For each reciprocal label, a nontrivial ratio comparison always has nonzero norm, as proved above. At $L=\lceil(2X)^{0.195}\rceil$, the union of their exceptional primes has size at most $X^{0.024+5(0.195)+o(1)}=X^{0.999+o(1)}$. This and $2A<1$ give a single density-one set of primes. At every passing prime a match precludes $K_n(y)\le p^{A-\eta}$ for each fixed $\eta>0$ once $p$ is large enough for that $\eta$. The same catalogue in (2), with its size in place of the exponential level count, shows that at any mark with $K_n(y)\le p^{A-\eta}$ a proportion $1-o(1)$ of the ordered pairs still have unique readings for $L\le p^{0.325}$, since $0.024+3(0.325)<1$.

## The $0.40331509\ldots$ certificate using only the original powers

On the same type of density-one set, for all sufficiently large primes and all high-order $y$, consider the list $`A_n=\{1,y,\ldots,y^{n-1}\}`$ underlying the binary test. Suppose there is a nonmonomial $g\in\mathbb F_p[T]$ of degree
```math
                1\le D\le 0.97\,\frac{\ln p}{\ln\ln p}
```
for which more than $2D$ distinct $x\in A_n$ satisfy $g(x)\in A_n$. Then
```math
                          K_n(y)\ge p^{A-o(1)}.                          \tag{6}
```
The error is uniform over the degree, the coefficients, and the multiplier. No bound on the integer size of the coefficients is needed. This certificate only uses the same $n$ powers as the subset-sum question. The plastic example applies here with $D=1$.

Use the catalogue of at most $X^{0.024+o(1)}$ reciprocal labels from (5). For each label $P$, screen the nonzero native values of the interpolation determinants in the proof of (3). At a fixed degree $D$ there are at most $\binom n{D+2}n^{D+2}$ choices of the distinct input indices in increasing order and of their respective output indices, permitting repeated outputs. Use the maximum allowed degree $D_X=\lfloor0.97\ln(2X)/\ln\ln X\rfloor$ in the dyad. Since $D_X=o(n)$,
```math
  \ln\!\left(\sum_{1\le D\le D_X}\binom n{D+2}\,n^{D+2}\right)
   \le O(\ln n)+(D_X+2)\big(\ln n+\ln(en/(D_X+2))\big)
   \le (0.97+o(1))\ln X .
```
Here $\ln(en/(D_X+2))=O(\ln\ln n)$. Each determinant has degree $O(D^2 n)$ and one-norm at most $(D+2)!$. Its nonzero value at a label therefore has log absolute norm bounded by a fixed polynomial in $n$, uniformly in $D$ and $P$. Excluding all prime divisors costs at most $X^{0.994+o(1)}$ primes in the dyad. The cost is for the power values and their determinants; it does not enumerate any coefficient vectors over the prime field.

On every other prime all modularly vanishing determinants lift at every candidate label reducing to $y$. Applying its reciprocal automorphism gives their vanishing also at $y^{-1}$. The interpolation identity from (3) now rules out the observed nonmonomial polynomial. The catalogue argument supplies such a label whenever $K_n(y)\le p^{A-\eta}$ for any fixed $\eta>0$, once $p$ is sufficiently large in terms of $\eta$. This proves (6).

The same proof at fixed $D$ uses a longer list. In each determinant subtract the first input exponent from all input exponents and the first output exponent from all output exponents. This scales whole columns by nonzero powers. After clearing a monomial the degree is $O_D(L)$, and there are $O_D(L^{2D+2})$ normalized patterns. Thus for every fixed $\theta$ with $(2D+3)\theta+0.024<1$, the growth conclusion in (6) also holds when the matches are tested in $A_{\lfloor p^\theta\rfloor}$. The degree-one case includes $0.195$.

The interpolation certificate does not occur at every high-order multiplier. At each sufficiently large prime, the number of multipliers admitting any witness in (6) is at most $p^{0.97+o(1)}$. To see this, consider the same list of univariate determinants directly in $\mathbb F_p[T]$. If every vanishing minor of a matched data set were the zero polynomial, substitution of $T^{-1}$ would preserve every vanishing minor at $y^{-1}$, ruling out the witness by the interpolation identity. At least one nonzero polynomial on the list must therefore vanish at $y$. Its degree is $O(D_X^2 n)$, and the preceding count bounds the union of their roots. There are at most $O(p^{2/3})$ residues of order at most $p^{1/3}$, by summing the number of elements of each such order. Thus a density-one proportion of the high-order marks at each prime are outside this certificate. Many of those already have near-maximal support: summing the excess collision probability over every $y$ gives at most $n$, since each nonzero signed difference has at most $n-1$ roots. In particular for each fixed $\epsilon>0$, all but $O(n p^{1-\epsilon})$ multipliers have $K_n(y)\ge p^{1-\epsilon}$. None of these average counts removes a possible single slow multiplier.
