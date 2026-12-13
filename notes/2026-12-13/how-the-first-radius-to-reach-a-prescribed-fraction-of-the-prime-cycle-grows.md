# How soon a ball of half-word sums reaches a prescribed number of residues

For a prime $p$ with even $m=\lceil\log_2p\rceil=2s$, take $x$ of multiplicative order greater than $2m^2$. Let $S$ be the subset sums of $1,x,\ldots,x^{s-1}$ and set $A=S-S$. The ball of radius $k$ in this additive Cayley graph is $kA$. Write $D$ for its diameter and $r(t)$ for the least positive radius whose ball contains at least $p^t$ residues. Use natural logarithms below. Let $`H_*`$ be the infimum of the positive logarithmic Mahler measures of algebraic units.

For every fixed $0<t<1$, on the shell $\ln D\sim(\ln m)^4$, the sharp limiting upper exponent is
```math
       \limsup_{p,x}\frac{\ln r(t)}{\ln D}
           = \max\left(0,\frac{t-H_*/(2\ln2)}{1-H_*/(2\ln2)}\right).
                                                                          \tag{1}
```
In this statement the upper bound holds along all sequences on the shell. For each fixed tolerance, examples attaining the lower bound within that tolerance exist on a positive proportion of the primes in every sufficiently large even-width dyad. At any one fixed $t$ in this interval, a positive constant saving from exponent $t$ is equivalent to Lehmer. The case $t=1/2$ also follows from averaging over dilations. Here the proof counts points in the original graph balls directly. [Square-root radius and projection argument](how-many-dilations-contract-the-half-word-diameter-as-little-as-the-next-block.md#a-single-ball-of-square-root-cardinality-replaces-the-prescribed-dilation)

For $t=1/j$, integer $j\ge2$, there is an elementary upper bound before any hypothesis on order or diameter. At $b=2k+1$, balanced digits in $[-k,k]$ represent every integer in $[-(b^j-1)/2,(b^j-1)/2]$ using $j$ base-$`b`$ places. If $b^j\ge2D+1$, apply this coordinatewise to the signed half words in $DA$. The sum of $j$ scalar multiples of $kA$ then covers the field, so $|kA|^j\ge p$. In particular
```math
                    r(1/j)\le\left\lceil
                   \frac{(2D+1)^{1/j}-1}{2}\right\rceil.
```
The required saving is in the exponent of this elementary estimate.

## Counting every radius at a bounded-measure unit

Let $\alpha$ be an algebraic unit of degree $d$ and logarithmic measure $0<H\le H_0$, with a scalar root $x$ of its minimal polynomial modulo $p$. Take any width $n\ge d$. Write $A_n$ for the signed word set at $x$, with digits $-1,0,1$. For each integer $k\ge C_{H_0}\ln(2n)$,
```math
      \ln |kA_n|=\min(\ln p,nH+d\ln k)+O_{H_0}(d\ln(2n)).              \tag{2}
```
Both the constants and the range are uniform in the degree, prime and unit. An earlier estimate around a fixed fraction of the logarithmic diameter used a power-basis digit decomposition. We combine that decomposition with the finite-width consequence of the multilevel support bound and a modular fiber bound valid at all radii. [Earlier fractional-radius profile](../2026-12-11/how-consecutive-sumset-counts-force-two-fourier-minima-apart.md) · [Several consecutive digits](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#several-consecutive-digits) · [Power-basis digit decomposition](../2026-12-09/what-all-digit-caps-must-gain-at-an-original-width-with-small-binary-support.md#counting-residue-classes)

In the power order $O=\mathbb Z[\alpha]$, let $S_{n,J}$ be the native sums with digits from zero through $J$. The multilevel bound gives
```math
     \ln |S_{n,J}|\ge n(H-\epsilon_J),\qquad
     \epsilon_J\le C_{H_0}(1+\sqrt{J/(e^H-1)})
           \exp\!\left(-\frac{\pi J}{2(e^H-1)}\right).
```
Indeed its asymptotic exponent is an infimum of normalized finite-width logarithms by submultiplicativity. The constants absorb the bounded factor $e^H$ in the prefactor. Taking $J=\lceil C_{H_0}\ln(2n)\rceil$ gives $n\epsilon_J\le1$. For $k\ge J$, set $u=\lfloor(2k+1)/(J+1)\rfloor$. Multiply all elements of $S_{n,J}$ by $u$ and independently add digits in $[0,u-1]$ on the first $d$ sites. Reduction modulo $uO$ distinguishes all $u^d$ added digit vectors because those sites are a power basis. After that reduction, ordinary cancellation recovers the original endpoint. The new digits are in $[0,2k]$, which gives a translate of the radius-$`k`$ signed word. Hence the native log cardinality is at least $nH+d\ln k-O_{H_0}(d\ln(2n))$.

At embedding $\sigma$, signed endpoints lie in a disk or interval of radius $R_\sigma=kn\max(1,|\sigma\alpha|)^{n-1}$. The product of these radii over all embeddings is $V=(kn)^d e^{(n-1)H}$. Two distinct endpoints in the same modular fiber differ by an element with absolute norm at least $p$. Indeed evaluation modulo $p$ gives a surjection $O\to\mathbb F_p$, and the principal ideal of their difference lies in its kernel. Normalize each embedding by its radius. Distinct points in one fiber have maximum separation at least $(p/V)^{1/d}$ in these normalized coordinates, using complex modulus and counting both embeddings of each pair in the product. Disjoint balls of half this separation in the product maximum norm bound the fiber size by $3^d\max(1,V/p)$. Taking the norm threshold one gives the native upper bound $3^d\max(1,V)$. Dividing the native lower count by the upper fiber size, and using the two elementary upper bounds $p$ and $3^d\max(1,V)$, proves (2).

One can retain the exact radii $U_n(r)=1+r+\cdots+r^{n-1}$. Put $V_n=\sum_\sigma\ln U_n(|\sigma\alpha|)$. If $k\ge C_{H_0}d\ln(2d)$, then
```math
           \ln |kA_n|=\min(\ln p,V_n+d\ln k)+O_{H_0}(d\ln(2d)).        \tag{3}
```
The short-annihilator rounding and volume estimate for the native zonotope gives $\ln|S_{n,B}|\ge V_n-O_{H_0}(d\ln(2d))$ for some integer $B\ll_{H_0}d\ln(2d)$. This is the estimate just before the comparison with binary doubling in the cited proof, with its coefficient cap $2B$ absorbed into the constant. Use this initial digit set in the power-basis construction and take $R_\sigma=k U_n(|\sigma\alpha|)$ in the fiber bound. This proves (3), whose error is independent of the width. [Short-annihilator rounding and native volume](../2026-12-11/what-a-small-fourth-power-loss-forces-on-the-conjugate-moduli.md#annihilating-the-digit-error-outside-a-short-initial-segment)

## The ball estimate for nonmonic polynomials

For a primitive irreducible integer polynomial $P$ with nonzero end coefficients, take any complex root $\alpha$, let $d=\deg P$, $a$ be the absolute leading coefficient and $H=\ln M(P)\le H_0$. The polynomial can have either end coefficient larger than one. Formula (2) holds at every scalar root modulo a prime for $n\ge d$ and $k\ge C_{H_0}d\ln(2d)$. This polynomial-radius version uses integer digit rounding and works also for units.

Write $\Lambda_n$ for the integer span of the first $n$ powers in the real Minkowski embedding space. Every further power beyond the first $d$ has additive order exactly $a$ modulo the span of its predecessors. Indeed the leading coefficient of an integral polynomial relation is divisible by $a$ by Gauss's lemma, and the corresponding shift of $P$ realizes $a$. Thus $[\Lambda_n:\Lambda_d]=a^{n-d}$. For any nonzero field value of a width-$`n`$ integer word $F$, the integer $a^{n-1}|N(F(\alpha))|$ is positive by the resultant formula. It is divisible by $p$ for a word vanishing at the marked root modulo $p$. These bounds apply to differences of any two different native values. Consequently a box of conjugate-coordinate radii $R_\sigma$ contains at most
```math
                 3^d\max\left(1,a^{n-1}\prod_\sigma R_\sigma/b\right)
```
points of $\Lambda_n$ in one fiber, taking $b=p$ for a modular fiber and $b=1$ for the whole lattice. This uses the same maximum-norm packing as above. All elements of $\Lambda_n$ admit integer word representatives of the stated width.

Let $Z_n$ be the real zonotope of signed coefficients in $[-1,1]$ at the first $n$ sites. Its volume with $\Lambda_n$ of covolume one is at least $\exp(nH-O_{H_0}(d))$. To see this for $n\ge2d$, use the disjoint first and last $d$ power columns. In the initial basis these are $I$ and $T^{n-d}$, where $T$ is multiplication by $\alpha$. Expanding $\det(I+YT^{n-d})$ column by column gives $2^d$ terms that are signed determinants of chosen columns times powers of $Y$. On the unit circle at least one value of its modulus is as large as its geometric mean $\exp((n-d)(H-\ln a))$, by the eigenvalues and Jensen's formula. At least one determinant therefore has absolute value at least $2^{-d}$ times this mean. The corresponding real signed parallelotope in $Z_n$ has $2^d$ times the determinant as volume. Change the covolume by $a^{n-d}$. When $d\le n<2d$, the initial basis parallelotope suffices because $nH=O_{H_0}(d)$.

Choose a nonzero integer annihilator $F$ of degree $l=O_{H_0}(d\ln(2d))$ with bounded coefficients depending only on $H_0$. Indeed on a word of width $v$ with a fixed digit alphabet $0,\ldots,c$, the above lattice count gives at most $(Ccv)^d e^{vH}$ possibilities. Taking $c+1>2e^{H_0}$ and $v=\lceil C_{H_0}d\ln(2d)\rceil$ forces a collision. In particular $`B=\lceil2+\|F\|_1/2\rceil=O_{H_0}(d\ln(2d))`$.

By averaging translates of $Z_n$ and then taking differences, $2Z_n\cap\Lambda_n$ contains at least $\mathrm{vol}_{\Lambda_n}(Z_n)$ points. Represent each by an integer polynomial $z$ of width $n$ and a real polynomial $f$ of width $n$ with coefficients of magnitude at most two. Their difference has zero image in the full real embedding space. Divide $f-z=FQ+R$ over the reals with $\deg R<l$. The evaluation vector of $R$ is zero as well. The integer polynomial $`g=z+F\,\mathrm{round}(Q)`$ represents the same point. It has width at most $n$, and at sites $l$ or higher its coefficients have magnitudes at most $B$. Its lower $l$ sites have value in $\Lambda_l\cap B Z_l$, since the low coefficients of $f+F(\mathrm{round}(Q)-Q)$ have this bound and subtracting $R$ does not change their value. The resultant packing at width $l$ bounds the number of these lower values by $(CBl)^d e^{lH}=\exp(O_{H_0}(d\ln(2d)))$. Thus the native signed digits through $B$ on width $n$ realize at least $\exp(nH-O_{H_0}(d\ln(2d)))$ values. The argument includes $n\le l$ with the high part empty. [Earlier rounding in a fixed power order](../2026-12-11/what-a-small-fourth-power-loss-forces-on-the-conjugate-moduli.md#annihilating-the-digit-error-outside-a-short-initial-segment)

These digits translate to the unsigned interval $[0,2B]$. For $k\ge C_{H_0}d\ln(2d)$ choose $u\asymp_{H_0}k/B$ coprime to $a$ and with $u(2B+1)\le2k+1$, for example $u\equiv1\bmod a$. Since the lattice index has prime factors only from $a$, the initial power basis maps bijectively from $\Lambda_d/u\Lambda_d$ to $\Lambda_n/u\Lambda_n$. Adding lower digits on this basis after scaling by $u$ again contributes $u^d$ distinct classes. Finally use resultant packing at width $n$ with radii $kn\max(1,|\sigma\alpha|)^{n-1}$. The factor $a^{n-1}$ supplies exactly the nonarchimedean part of $e^{(n-1)H}$. This proves (2) in the asserted range, at all primes where the scalar root is specified.

## Inverting the ball count on the original graph

Write $Q=\ln p$. When $\ln D/\ln m\to\infty$, the half-word inverse gives a marked primitive irreducible $P$, of degree $d=O(m/\ln D)$ and bounded logarithmic measure $H$, with
```math
                        d(\ln D-O(\ln m))\le Q-sH .
```
A cyclotomic factor is impossible because the order divides its cyclotomic index, and the totient of the order is at least the square root of half the order, exceeding $m$. If $P$ is a unit then $`H\ge H_*`$. Otherwise $`H\ge\ln2>H_*`$ by the integer end coefficients and the example of Lehmer's Salem unit. The upper bound on all native values from resultant packing, applied at radius $D$ which covers the prime cycle, gives $d\ln D=Q-sH+O(d\ln m)$ in both cases. [Half-word inverse and resultant estimate](the-ordinary-binary-support-when-repeated-half-words-miss-one-residue.md#a-single-missed-residue-supplies-the-polynomial)

The polynomial-radius form of (2) implies, for each fixed $0<t<1$,
```math
          \ln r(t)=\max(0,(tQ-sH)/d)+O(\ln m).                          \tag{4}
```
For the upper bound choose a radius a sufficiently large polynomial factor in $m$ above $\exp(\max(0,(tQ-sH)/d))$. Even the saturated lower bound in (2) exceeds $tQ$ for large $m$ since $d\ln m=o(Q)$. For the reverse bound use the native box upper bound, valid even at radius one. If $r(t)$ is superpolynomial, (4) gives $sH<tQ$ eventually. Dividing by the diameter profile now gives, up to $o(1)$,
```math
                 \frac{t-sH/Q}{1-sH/Q}.
```
Here $1-sH/Q$ is bounded away from zero because $t<1$ is fixed. This expression decreases with $H$. If $r(t)$ is at most polynomial along a subsequence its exponent is zero. These facts give the upper bound in (1), including sequences by subsequence extraction. For sharpness whenever the right side is positive, take fixed units approaching $`H_*`$ with $H<\min(2t\ln2,\ln2)$. The radical construction supplies marks with this same $H$, growing degree, and the prescribed half-word diameter on a positive proportion of primes in every large even dyad. The construction gives $d\ln D=Q-sH+O(d\ln m)$ and $d\ln m=o(Q)$ directly. Apply (2) at this actual reducing unit and invert as above. When the right side is zero the lower bound follows from $r(t)\ge1$ and the shell is nonempty, for example using Lehmer's Salem unit. [Positive-density examples on a prescribed diameter shell](the-ordinary-binary-support-when-repeated-half-words-miss-one-residue.md#one-prescribed-diameter-range-retains-the-worst-ordinary-exponent)

## The size of the unconditional saving

Set $F(v)=(\ln v/\ln\ln v)^3$ for large $v$, and let $\mathcal D$ be the liminf of $F(d)\ln M(\alpha)$ over nontorsion units of degrees $d\to\infty$. On the same shell, for each fixed $0<t<1$,
```math
   \liminf_{p,x} F(m)\left(t-\frac{\ln r(t)}{\ln D}\right)
                    =\frac{1-t}{2\ln2}\,\mathcal D .                    \tag{5}
```
In particular the unconditional lower bound for the left side is $9(1-t)/(8\ln2)$, by Louboutin's refinement of Dobrowolski. At $t=1/2$ the saving in the exponent is at least $(9/(16\ln2)-o(1))/F(m)$.

For the lower bound it suffices to consider sequences where the expression on the left stays bounded above. Formula (4) implies that such a sequence must have $H\to0$, since a height bounded away from zero either gives a polynomial hitting radius or a ratio separated below $t$. The sources are therefore units with $d\to\infty$ and $d\asymp m/(\ln m)^4$ by the diameter formula. Put $\beta=sH/Q$. The normalized error in (4) and in the diameter formula is $O(\ln m/\ln D)=o(1/F(m))$. Subtracting the quotient from $t$ gives $(1-t)\beta/(1-\beta)$ up to that error. As $F(d)/F(m)\to1$, this proves the lower bound, including the case $\mathcal D=+\infty$. [Louboutin's estimate recorded by Langevin, p. 53](https://www.imo.universite-paris-saclay.fr/~biblio/numerisation/docs/39_SEMINAIRE/pdf/39_SEMINAIRE.pdf#page=58)

For the reverse bound suppose $\mathcal D<\infty$ and choose units of increasing degrees $d$ for which $F(d)H\to\mathcal D$. In a dyad of even width with $\ln p=d(\ln d)^4+O(1)$, the degree-one prime estimate gives scalar reductions of order greater than $2m^2$. Indeed the logarithm of the field discriminant times $d^d$ is $O(d\ln d)$ by the Vandermonde estimate. The degree-scale prime count gives $\exp(d(\ln d)^4-O(d\ln d))$ distinct primes in that dyad, after discarding the polynomially many prime divisors of $N(\alpha^j-1)$ at orders $j\le2m^2$. One may choose the left endpoint of an even dyad by rounding its logarithm by at most $2\ln2$. At each such reduction the conjugate box gives $\ln D\ge(Q-sH)/d-O(\ln m)=(1+o(1))(\ln m)^4$. Thus the half-word inverse applies and its factor has degree $O(d)$ and bounded measure. It agrees with the chosen unit polynomial, since distinct primitive irreducibles of these bounds would have a common reduction root and a nonzero resultant of log magnitude $O(d\ln m)=o(Q)$ by the discriminant product formula. Now the two-sided diameter estimate places the marks on the exact asymptotic shell, and (4) gives the asserted limit along them. The stated degree-dependent prime count suffices for this limit. [Degree-scale reductions](../2026-12-12/the-dobrowolski-constant-in-long-ordinary-words-at-every-prime.md#choosing-reductions-at-the-degree-scale) · [Thorner and Zaman, Theorem 1.1](https://msp.org/ant/2019/13-5/ant-v13-n5-p02-s.pdf#page=4)

## What the ordinary binary word sees

For the ordinary unsigned half word at a marked unit on this shell, the native partition agrees with its reduction, since any nonzero resultant of a signed half-word difference has magnitude at most $s^d e^{(s-1)H}<p$ by the inverse bound. The multilevel estimate at $J=1$ and the native box bound consequently give
```math
       sH-C s H^{-1/2}\exp\!\left(-\frac{\pi}{2(e^H-1)}\right)
             \le\ln|S|\le sH+O(d\ln m)
```
for $0<H\le1/2$. In particular if $H\le(\pi/6-\eta)/\ln\ln m$ for fixed $0<\eta<\pi/6$, then $\ln|S|=sH+O(d\ln m)$. Indeed $d\asymp m/(\ln m)^4$ here by the diameter formula and small $H$, and the routing loss is $o(m/(\ln m)^3)$. Since $S\subseteq kA$, formula (2) then holds at *every* positive radius. Below $C\ln m$ the correction $d\ln k$ is already covered by the error. The unresolved quantity is a positive lower bound independent of the unit for its intercept $sH/\ln p$.

There is also a threshold for a target whose exponent tends to zero. For fixed $b>0$, set $t_m=b/F(m)$. On the same shell,
```math
  \liminf_{p,x} F(m)\frac{\ln|S|}{\ln p}=\frac{\mathcal D}{2\ln2},
  \qquad
  \limsup_{p,x} F(m)\frac{\ln r(t_m)}{\ln D}
                 =\max\left(0,b-\frac{\mathcal D}{2\ln2}\right).        \tag{6}
```
In particular, for $b<9/(8\ln2)$ the **ordinary unsigned half word alone** attains at least $p^{b/F(m)}$ residues at every sufficiently large eligible mark on the shell. For the first identity, a nonunit source gives $2^s$ distinct half words by divisibility of trimmed signed differences. For units with $H$ bounded below, the binary atom estimate gives a fixed positive rate as all half-word equalities transfer. If $H\to0$, it gives at least $sI(H)$ with $I(H)/H\to1$. Here $d\asymp m/(\ln m)^4$. This proves the lower bound. The same degree-scale marks as in (5) give the upper bound when $\mathcal D$ is finite, since $F(m)d\ln m=o(Q)$. For the second identity the error in (4) is uniform over $0\le t\le1/2$, because its saturated lower estimate has fixed slack of at least $Q/2$ before the $O(d\ln m)$ error. A sequence with $H$ bounded below has $r(t_m)=1$ eventually by the ordinary bound. When $H\to0$, apply (4), $s/Q\to1/(2\ln2)$ and $F(m)\ln m=o(\ln D)$. If $F(m)H$ is unbounded along a subsequence tending to infinity the positive part vanishes. The upper bound follows on the remaining subsequences from the definition of $\mathcal D$. The chosen degree-scale marks again attain it when the right side is positive. [Finite binary atom estimate](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

## What near-consecutive lists attain simultaneously at every radius

In the construction with a broken first block and its genuine translate by $x^s$, write $A'$ for the first-block signed steps, $r'(t)$ for their first radius reaching $p^t$, and $L=(\ln m)^4$. At the very same primitive roots, simultaneously for all $0\le t\le1$,
```math
                           \ln r'(t)=t L+O(\ln m).                       \tag{7}
```
Indeed that construction gives a box $G$ on $b$ formal independent digit sites before reduction, with $G\subseteq A'\subseteq T G$, $Q/b=L+o(1)$, $T=m^{O(1)}$, and graph diameter $D_G\le e^{Q/b}m^{O(1)}$. The upper count $(2kT+1)^b$ for a ball gives the lower bound on $r'(t)$. For the reverse bound put $v=\lfloor\exp((1-t)Q/b)\rfloor\ge1$. Divide the signed interval $[-D_G,D_G]$ into $v$ intervals of lengths at most $\lceil(2D_G+1)/v\rceil$. For $k=\lceil(2D_G+1)/v\rceil$, the full covering box is a union of at most $v^b$ translates of subsets of $kG$. Hence $|kA'|\ge p/v^b\ge p^t$, and $\ln k\le tQ/b+O(\ln m)$ even at either endpoint. This proves (7).

Thus one list with a proportion tending to one of the prescribed consecutive ratios saturates all the thresholds together, within $O(1/(\ln m)^3)$ in the normalized exponent. At the same primitive root the genuine consecutive full word takes at least $p/m^{10}$ values. The error in (7) divided by the diameter logarithm is smaller than the unconditional saving in (5) by a factor growing at least as fast as $(\ln\ln m)^3$. [Construction and exact run count](how-many-breaks-in-consecutive-powers-can-remove-the-diameter-contraction.md)
