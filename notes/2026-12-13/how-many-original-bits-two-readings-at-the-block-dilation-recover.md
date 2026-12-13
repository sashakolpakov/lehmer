# How many original bits two readings at the block dilation recover

Take an odd prime $p$, an even $m=\lceil\log_2 p\rceil$, $s=m/2$, and $x\in\mathbb F_p^\times$ of order greater than $2m^2$. Let $S_j(x)$ be the ordinary binary subset sums on $1,x,\ldots,x^{j-1}$ and $\Delta_j$ the diameter with steps $S_j(x)-S_j(x)$. Consider the following range, which retains multipliers approaching the worst diameter ratio:
```math
    \tfrac12m^{2/3}\le\ln\Delta_s\le2m^{2/3},\qquad
                   \theta=\frac{\ln\Delta_m}{\ln\Delta_s}\ge3/4 .
                                                                         \tag{1}
```
The dilation when the word doubles is $z=x^s$. For a uniform binary polynomial $F$ on $w$ sites, let $U_w$ be the fraction of all $2^w$ words uniquely determined by the ordered pair of residues $(F(x),F(z))$. Both readings use the very same bits. Let $\widehat h$ be the Shannon entropy in nats of $F(x)$ on $m$ sites, divided by $m$. Set $`w_*=(\ln p)/(\ln2-\widehat h)`$ and $a_m=m^{7/9}\ln m$.

Outside a density-zero set of primes, simultaneously for every $x$ in (1) and every integer $m\le w\le2m$, there are absolute $c,C>0$ such that
```math
    U_w\ge1-e^{-c(\ln m)^2}\quad(w\le w_*-C a_m),\qquad
    U_w\le e^{-c(\ln m)^2}\quad(w\ge w_*+C a_m).                      \tag{2}
```
On the same primes $|S_m(z)|\ge p\exp(-C m^{2/3})$. The *entire* binary cube at $z$ on its first $\lfloor m\ln2/\ln3-C m^{2/3}\rfloor$ positions is injective. These properties of the prescribed dilation remain available even at multipliers approaching the worst diameter ratio. [Sharp diameter ratio and examples at a prescribed scale](the-ordinary-binary-support-when-repeated-half-words-miss-one-residue.md#the-exact-diameter-change-when-the-word-doubles-in-length)

Lehmer is equivalent to the existence of an absolute $0<\delta<1$ such that $U_{\lfloor(1+\delta)m\rfloor}\ge1/2$ at all the marks (1) on a density-one prime set. This asks for a fixed fraction of extra original bits decoded from two residues. Even at an individual prime, whenever the decoder is unique on half the words at $m\le w\le2m$, counting immediately gives
```math
              |S_m(x)|^2\ge |S_w(x)|\ge 2^{w-1}/p.                     \tag{3}
```
The two inequalities use the split into two words of length at most $m$ and the $p$ possible second readings. No number-field input is needed in (3).

## The same unit and the two widths

The full-diameter inverse at a mark (1) supplies a nontorsion unit polynomial $P$ with root $\alpha$, degree $d=O(m^{1/3})$, logarithmic measure $H=\ln M(P)$, and $P(x)=0\bmod p$. Its inequality at the full width gives $d(\ln\Delta_m-O(\ln m))\le\ln p-mH$. The shorter-width box bound $d(\ln\Delta_s+O(\ln m))\ge\ln p-sH$ and $\theta\ge3/4$ imply $H\le(2/5+o(1))\ln2$. Consequently all binary comparisons at $x$ through $2m$ hold exactly when they do at $\alpha$. Indeed every native signed difference on these sites has absolute norm at most $(2m)^d e^{2mH}<p$ unless it is zero. The constants here and below are uniform over (1).

At each of the widths $j=s,m$ the missed-radius pencil gives a marked irreducible factor $P_j$ with degree $O(m^{1/3})$, measure bounded by an absolute constant and
```math
      \deg(P_j)(\ln\Delta_j-O(\ln m))\le\ln p-j\ln M(P_j).
```
At width $s$ use the half-word inverse with repetition count $2(\Delta_s-1)$. Both widths use the same $P$. Distinct irreducibles of these bounded measures and total degree $b=O(m^{1/3})$ have nonzero resultant of log magnitude $O(b\ln(2b))<\ln p$, by the discriminant product identity and the Vandermonde estimate, including the integer leading coefficients. A common root modulo $p$ would force divisibility by $p$. At each width the integral conjugate box then supplies the opposite inequality since the diameter covers the prime cycle. Thus
```math
             d\ln\Delta_j=\ln p-jH+O(d\ln m),\qquad j=s,m.             \tag{4}
```
This also proves $H/(\ln2)=(1-\theta)/(1-\theta/2)+O(m^{-2/3}\ln m)$. [Half-width and full-width inverses](the-ordinary-binary-support-when-repeated-half-words-miss-one-residue.md#a-single-missed-residue-supplies-the-polynomial) · [Resultant comparison](when-repeated-binary-words-fill-a-prime-cycle-at-growing-radical-degree.md#the-two-thresholds-without-a-coefficient-restriction)

Some embedding has $\ln|\alpha_i|\ge H/d$. Dobrowolski's degree bound gives $H\gg (\ln\ln(4+d)/\ln(4+d))^3$; hence $sH/d\to\infty$ uniformly. In this embedding $|\alpha_i^s|\ge2$, so **all** binary words at $\alpha^s$ are distinct, at every length. The last changed term in a signed difference dominates the earlier terms, including when its modulus equals two. [Degree-dependent lower bound](../../solved-conjectures/research/lehmer-mahler-measure/the-degree-forced-by-the-entropy-of-binary-differences.md)

## Concentration of a native binary fiber

Let $E(n)$ be the Shannon entropy of the native $n$-bit sum at $\alpha$, and let $h=\lim E(n)/n$. The limit exists and equals the infimum by subadditivity. For a fixed total, a cut of a native word of width $n$ into two consecutive blocks has at most $(Cn)^d$ possible ordered pairs of endpoint values. Indeed differences between suffix values belonging to two such pairs equal the difference between the prefix values divided by the corresponding power of $\alpha$. In each expanding embedding the latter expression is bounded by $n$ by the negative powers, and at every other embedding the former expression is bounded by $n$. These are algebraic integers. Packing in a grid of side $1/3$ in real Minkowski coordinates bounds their number since the absolute norm of a nonzero difference is at least one. In particular $E(2n)\ge2E(n)-d\ln(2Cn)$. Iterating on dyadic widths and taking the limit gives
```math
                  0\le E(n)-nh\le C d\ln(2n).
```
Thus $\widehat h=h+O(d\ln m/m)$ by full transfer at width $m$. Also $h\le H$ by the native conjugate box at arbitrarily large widths for each fixed polynomial, even when varying the polynomial in the uniform finite estimates. [Native cut bound](the-rectangular-entropy-profile-of-two-slow-binary-readings.md#a-cut-in-a-one-dimensional-word)

For a uniformly random word $F$ of length $m\le w\le2m$ write $N(F)$ for the size of its native fiber at $\alpha$. Partition it into $b=\lfloor m^{4/9}\rfloor$ consecutive blocks of nearly equal length $n_i\asymp m^{5/9}$. Let $N_i$ be their local fiber sizes at their realized endpoints. The variables $\ln N_i$ are independent, lie in $[0,n_i\ln2]$, and have means $n_i\ln2-E(n_i)$. Their sum of means differs from $w(\ln2-h)$ by $O(bd\ln m)=O(a_m)$. Hoeffding's inequality gives an error bigger than $a_m$ with probability at most $2\exp[-c(\ln m)^2]$ around that sum of means. Conditional on the total endpoint, there are at most $(Cw)^{d(b-1)}$ possible tuples of block endpoints, using the cut bound successively. The conditional probability of the observed tuple is exactly $\prod_i N_i/N(F)$. For a distribution on $K$ points, the probability of landing at an atom below $e^{-u}/K$ is at most $e^{-u}$. Taking $u=a_m$ shows that, except with probability at most $e^{-a_m}$,
```math
      0\le\ln N(F)-\sum_i\ln N_i\le d(b-1)\ln(Cw)+a_m .
```
Consequently $\ln N(F)$ lies within $C a_m$ of $w(\ln2-\widehat h)$ with exception probability $O(e^{-c(\ln m)^2})$, uniformly.

## Why the prescribed second reading distinguishes the small fibers

In the dyad $X<p<2X$, $X=2^{m-1}$, the number of possible $P$ is at most $\exp(Cm^{2/3})$ by the elementary bounds $|P_i|\le2^d M(P)$ on the coefficients. Only use nontorsion monic candidates with the stated measure and degree bounds. For distinct words $F,G$ through $2m$, the integer $N_{\mathbb Q(\alpha)/\mathbb Q}(F(\alpha^s)-G(\alpha^s))$ is nonzero by the dominant embedding above, and has log absolute value at most $d\ln(2m)+2msH=O(m^2)$. Thus it has at most $Cm$ prime divisors in the dyad. Coincidence at the second reading at *any* scalar root forces such divisibility.

Fix $P,w$. For each word in a native fiber of size at most $X e^{-a_m}$, list all other words in the same fiber. The sum over dyadic primes of the fraction of all words in these lists' original small fibers which encounter any collision with a listed partner at some scalar root is at most $CmX e^{-a_m}$. This follows by charging a word-partner pair at the prime divisors of its norm and dividing by $2^w$. Markov's inequality, followed by the union bound over $P,w$, leaves at most $X e^{-a_m/2}$ primes where that fraction could exceed $e^{-a_m/4}$. On the other hand, in each native fiber of size greater than $2X e^{a_m}$ at most $p$ words can be singleton pair readings, giving a fraction at most $e^{-a_m}$. All native fibers at the relevant $x$ are their true prime fibers by the full transfer above. Substituting the concentration bound, and using $\ln2-\widehat h\gg1$ to convert its margin to site count, proves (2).

For the second reading alone, averaging the same prime-divisor count over two independent words of width $m$ bounds the sum over primes of the excess coincidence probability over $2^{-m}$, maximized over reducing roots, by $Cm$ for each $P$. At all but $X\exp(-m^{2/3})$ primes the excess is at most $\exp(C m^{2/3})/X$ simultaneously over candidates, by Markov and the same census. Cauchy–Schwarz proves the stated support lower bound. For exact dissociation at shorter width $v$, sieve the norms of all nonzero signed differences there, at most $3^v$ per candidate. Taking $v\le m\ln2/\ln3-Cm^{2/3}$ discards at most $X\exp(-m^{2/3})$ primes after enlarging $C$. All exceptional sets above have relative density zero.

## The overhead near a potential counterexample

If the Mahler gap is positive, the finite native atom bound gives $h\ge I(H)\ge c_0>0$ uniformly on (1), so (2) gives the positive-overhead decoding assertion for any sufficiently small fixed $\delta>0$. Conversely, if the Mahler gap fails, fix a unit $\beta$ with positive logarithmic measure as small as desired. The radical construction for $\ln\Delta_s\sim m^{2/3}$ gives on a positive proportion of primes in every large even dyad a high-order root of a unit $P(T^q)$ with this same log measure and degree $O(m^{1/3})$. The limiting ratio in (4) exceeds $3/4$ for small enough measure. Thus $h\le H$ can be as small as desired. For any proposed $\delta$, the second inequality of (2) makes the recovered fraction tend to zero on these primes. This proves the equivalence. It can also be seen in this direction by the deterministic bound (3) and the actual small support of the radical. [Positive-density examples at prescribed diameters](the-ordinary-binary-support-when-repeated-half-words-miss-one-residue.md#one-prescribed-diameter-range-retains-the-worst-ordinary-exponent)

More precisely, if $\theta\to1$ along the good primes in (1), then the greatest width $W$ between $m$ and $2m$ with $U_W\ge1/2$ satisfies
```math
                    W-m\sim 2m(1-\theta).
```
Indeed $H\to0$, and $I(H)\le h\le H$ with $I(H)/H\to1$ from the ordinary binary atom bound. Formula (4) gives $H/\ln2\sim2(1-\theta)$ because the error $m^{-2/3}\ln m$ is $o(H)$ by Dobrowolski. The interval of width $O(a_m)$ in (2) is $o(mH)$. Thus there are eligible widths above $m$ on the lower side of the transition and none past its upper side. The estimates do not establish any fixed positive overhead as $\theta$ approaches one. [Finite ordinary binary atom bound](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)
