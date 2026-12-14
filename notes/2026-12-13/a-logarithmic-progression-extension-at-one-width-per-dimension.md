# A logarithmic progression extension at one width per dimension

Let $p$ be prime, $n=\lceil\log_2p\rceil$, $a=\lfloor\log_2 n\rfloor$, and let $x$ have multiplicative order at least $n$. Consider just inputs with a collision between two ordinary binary subset sums on the first $a$ powers. In $\mathbb F_p$ form
```math
 L=4^a,\qquad S=\left\{\sum_{i=0}^{a-1}e_i x^i:e_i\in\mathbb Z,\ |e_i|\le L\right\},\qquad
 d=\mathop{\mathrm{nint}}\left(\log_2\frac{|S+S|}{|S|}\right),
```
where $`\mathop{\mathrm{nint}}`$ rounds to the nearest integer. At the large widths under consideration the nearest integer is unique.

**Open problem.** Does there exist a constant $C>0$ such that the following holds at every sufficiently large eligible colliding input satisfying the single width equation
```math
                              a=\lceil C d\ln\ln(3d)\rceil ?
```
There should exist $w\ne0$ for which $0,w,2w,\ldots,L\lceil\ln d\rceil w$ all belong to $S$. Equivalently for the existence of a working $C$, one may ask only that $w$ and $L\lceil\ln d\rceil w$ both belong to $S$. This asks for an extension of the number of available digits by a logarithmic factor at exactly one width for each dimension. All data in the test are computed modulo the given prime.

## The exact rate on the specified widths

Write $P$ for the greatest $T<p$ for which $0,w,\ldots,Tw\in S$ for some $w\ne0$, and $`H_*`$ for the infimum of the logarithmic Mahler measures of nontorsion algebraic units. More generally, prescribe any finite positive real numbers $f(d)$ with $f(d)\to\infty$. For every fixed $C>0$,
```math
      \liminf_{\substack{p\to\infty,\ x\ {\rm eligible,\ colliding}
                         \\ a=\lceil Cd f(d)\rceil}}
               \frac{\ln(P/L)}{f(d)} = C H_* .                              \tag{1}
```
No regularity or minimum speed of divergence is required of $f$. Equivalently one takes the infimum over qualifying pairs with $p\ge X$ and sends $X$ to infinity. There are qualifying pairs with arbitrarily large primes.

In particular, at $f(d)=\ln\ln(3d)$ the logarithmic extension in the open problem holds for every $C$ with $`C H_*>1`$ and fails for every $C$ with $`C H_*<1`$. In the latter case even the two specified nonzero endpoints cannot both be present for any step on an unbounded sequence of qualifying inputs. The same strict alternatives apply on a set of primes of relative density one: along the counterexample widths there are dyads in which a positive proportion of primes furnish a counterexample. The infimum of working constants is $`1/H_*`$, interpreted as infinity when $`H_*=0`$. The conjugate-wise volume bound also proves that the infimum is attained whenever finite. [Proof at equality](the-critical-progression-length-and-the-conjugates-near-the-unit-circle.md#the-boundary-constants-are-attained) In particular existence of a working $C$ is equivalent to a positive uniform rate for the original binary sums. [Binary growth equivalence](which-short-word-slopes-must-occur-on-the-even-positions.md#exact-quantifiers-at-stride-two)

At every colliding input with $a\ge20$ the widening and doubling estimate identifies $d$ with the degree of a nontorsion unit $\alpha$ reducing to $x$ and preserving the binary partitions. Write $M=M(\alpha)$. For $\eta_a=(2^{a-1}\sqrt a+1)/4^a$, Minkowski's theorem and the rounding estimate give
```math
                         P/L\ge(1-\eta_a) M^{(a-d)/d}.
```
This bound holds uniformly in the field. Along the chosen widths $d\to\infty$ as $p\to\infty$, and $(a-d)/(d f(d))\to C$. It gives the lower bound in (1). [Volume, transfer and doubling estimate at digit bound $4^a$](how-long-an-arithmetic-progression-fits-in-one-widened-power-sumset.md#a-polynomial-digit-bound-from-one-doubling-count)

## Reaching the width equation with independent residue classes

Choose a nontorsion unit of measure below two and as close to $`e^{H_*}`$ as desired. In its field, factor the largest power of two out of its class in the group of units modulo roots of unity. This writes it as $\zeta\gamma^{2^v}$, with $\gamma$ a unit whose class is indivisible by two. This class stays indivisible in $K=\mathbb Q(\gamma)$. The absolute logarithmic height of $\gamma$ is $2^{-v}$ times the original height and its degree is no larger, so its Mahler measure can only decrease. Put $d_0=[K:\mathbb Q]$ and $H=\ln M(\gamma)$.

For $l=2^j$, take any $\alpha_l$ with $\alpha_l^l=\gamma$. Its relative degree over $K$ is exactly $l$. If that degree is $e$, the relative norm $u$ of $\alpha_l$ satisfies $u^l=\gamma^e$. Since $[\gamma]$ is indivisible by two in the free abelian group of units modulo roots of unity of $K$, one integral coordinate of $[\gamma]$ is odd. Hence $l\mid e$ and $e=l$. In particular $M(\alpha_l)=M(\gamma)$ and its degree is $d_l=l d_0$.

Prescribe $a_l=\lceil C d_l f(d_l)\rceil$. In this exact width choose primes with a scalar reduction $y$ of $\gamma$ of odd order above $\sqrt p$. Such primes occupy a positive proportion of every sufficiently large dyadic interval for fixed $\gamma$. For example use the dyad $(2^{2^{a_l}-1},2^{2^{a_l}})$ throughout which $a(p)=a_l$. In the odd-order cyclic subgroup generated by $y$ there is a unique $x$ with $x^l=y$. It has the same order as $y$. The minimal polynomial of $\alpha_l$ is the minimal polynomial of $\gamma$ evaluated at $T^l$, so $x$ is a scalar reduction of $\alpha_l$. The degree and measure bounds $d_l<a_l$ and $M(\alpha_l)=M(\gamma)<2$ make the signed and widened transfer estimates uniform along these varying fields. There is a binary collision on the prescribed prefix: the words at fixed $\gamma$ have at most $O_\gamma(r^{d_0}e^{rH})$ values at length $r$, and a class of exponents modulo $l$ has length $r\ge\lfloor a_l/l\rfloor\to\infty$. Consequently the finite test recovers precisely $d_l$ from the doubling count. [High-order odd reductions](which-exact-order-contains-the-most-inverse-power-centers-from-one-line.md) · [Uniform norm test](how-long-an-arithmetic-progression-fits-in-one-widened-power-sumset.md#uniform-transfer-and-the-dimension-read-from-the-sumset)

In the native model the coordinates in the $K$-basis $1,\alpha_l,\ldots,\alpha_l^{l-1}$ vary independently. Coordinate $i$ takes the widened sums at $\gamma$ of length $`r_i\in\{\lfloor a_l/l\rfloor,\lceil a_l/l\rceil\}`$ on that residue class. The longest homogeneous progression in this product is exactly the longest in its longest coordinate. One may use a step supported there. Conversely every nonzero step has a nonzero coordinate, on which all the prescribed multiples must be available. The latter argument also applies when just the first and last nonzero terms are requested. If a nonzero coordinate $z$ and $Tz$ occur in a lane of length $r$, taking norms over the fixed field gives
```math
                        T/L\le r M(\gamma)^{(r-1)/d_0}.
```
Indeed $|N(z)|\ge1$ and each absolute conjugate of $Tz$ is at most $rL\max(1,|\sigma\gamma|^{r-1})$. The integer $T=P$ transfers with all intermediate equalities since $P\le |S|<(2L+1)^a+1$ and the norm of any nonzero word with coefficient bound $L(1+T)$ is less than $p$. The two-endpoint test at $T=L\lceil\ln d\rceil$ also lies in this range. With $r\le C d_0 f(d_l)+2$, the logarithm of the factor $r$ is $o(f(d_l))$. The upper rate is thus at most $CH$ along the prescribed widths. Letting the original measures approach the infimum finishes (1) and proves the strict converse for the two-endpoint test.

The integer-basis volume bound alone guarantees an extension of order $a/d$ over $L$ on these inputs. On the logarithmic schedule this is of order $\ln\ln d$. Proving a factor of $\ln d$ for some fixed $C$, uniformly in $d$, remains open. [Independent bases and the general finite lower bound](how-long-an-arithmetic-progression-fits-in-one-widened-power-sumset.md)

## The first open integer choice and a finite product calculation

Let $\rho=1.176280818\ldots$ be the degree-ten Salem number. The open problem fails for every $C<1/\ln\rho=6.15924\ldots$, already with the endpoint version. In particular the first open positive **integer** choice is seven. For exact separation, the degree-ten polynomial has opposite signs at $7/6$ and $59/50$, placing its unique expanding root between them. The bounds $\ln(7/6)>1/7$ and $1+1/6+1/72>59/50$ give $6<1/\ln\rho<7$. [Degree-ten source and its polynomial](a-five-fourths-sumset-test-on-a-squaring-cycle.md#two-consecutive-tests-can-fail)

At $C=7$ the full progression is guaranteed at **every qualifying input of width at least 20 with $d\le\lfloor e^{21}\rfloor$**, in particular through dimension $1{,}300{,}000{,}000$. This bound uses only the independent bases in the original list. To see it, write $k=\lceil\ln d\rceil\le21$. At $k\le1$ use step one. For $2\le k\le21$ we have $\ln(3d)>k$ and $7\ln k\ge k+1/10$. The latter follows by concavity from the endpoints two and 21. At 21, for example, $e<65/24+1/100<30/11$ by the exponential series with a geometric tail, and $(30/11)^3(70/69)<21$ bounds $e^{3+1/70}$. Thus $a/d>k+1/10$. Write $a=q d+r$, $0\le r<d$. The independent-basis bound and rounding give
```math
              P/L\ge(1-\eta_a)q^{1-r/d}(q+1)^{r/d}.
```
If $q=k$ the factor after $1-\eta_a$ is at least $k(22/21)^{1/10}$. If $q\ge k+1$ it is at least $k+1$. Since $\eta_a<1/1000$ for $a\ge20$ and $(999/1000)^{10}(22/21)>1$, both cases give $P\ge Lk$. This proves the finite-dimensional assertion directly for every prime in its range. [Independent-basis volume bound](how-long-an-arithmetic-progression-fits-in-one-widened-power-sumset.md#the-range-where-the-width-is-comparable-to-the-dimension)

For an exact calculation on the same type of product take $\gamma=(1+\sqrt5)/2$, $l=2^j$, $a=3l$ and $\alpha_l^l=\gamma$. Its negative quadratic norm makes its unit class indivisible by two, since the two roots of unity in its real quadratic field both have norm one. Thus $d=2l$. On every independent lane the three positions have weights $1,\gamma,1+\gamma$. In the integral basis their widened sums are exactly the integer pairs $(u,v)$ with $|u|,|v|,|u-v|\le2L$. Indeed the third digit must lie in the three integer intervals of radius $L$ centered at $0,u,v$, which meet exactly under those inequalities. The lane has $12L^2+6L+1$ points and its longest progression from zero has $2L$ nonzero terms, attained with step $(1,0)$. Consequently the full product has $|S|=(12L^2+6L+1)^l$ and $P=2L$, independently of $l$. This calculation also holds at sufficiently large scalar reductions on these prescribed widths constructed from the odd-order roots above. It illustrates why additional dimension on its own does not lengthen the progression when the number of positions per independent class stays fixed.

## Many multipliers at the same order in a window of widths

An interval of dimension ratios gives a counting version applying in every sufficiently large prime dyad. Let $\psi(a)\to\infty$ with $\psi(a)=o(a)$, and fix $C>0$ and $0<\epsilon<1$. Fix a nontorsion unit $\gamma$ with $M(\gamma)<2$ and degree $d_0$. At a positive proportion of primes in each sufficiently large dyadic interval there are
```math
     \gg_{\gamma,C,\epsilon}\frac{a}{\psi(a)\ln(a/\psi(a))}
```
eligible colliding multipliers at a single odd squarefree order above $\sqrt p$ whose dimensions satisfy $C\psi(a)\le a/d\le(1+\epsilon)C\psi(a)$. All satisfy
```math
         \ln(P/L)\le (1+\epsilon)C\psi(a)\ln M(\gamma)+O_{\gamma,C}(\ln(2+\psi(a))).
```
To see this, retain the high-order reductions $y$ of $\gamma$ used above. Put $U=a/(C d_0\psi(a))$ and take all primes $q\in[U/(1+\epsilon),U]$. For large $q$ the class of $\gamma$ in its field's unit group modulo torsion is indivisible by $q$, so the same norm proof gives relative degree $q$. Discard rational primes $p\equiv1\bmod q$ for any of these indices. A dyad has at most two possible widths. For each width the Brun–Titchmarsh bound charges $O(\sum_q1/q)=O_\epsilon(1/\ln U)$ of all primes in the dyad, since $q\le a$ for large $a$. The remaining positive proportion admits the unique inverse power $x^q=y$ modulo $p$ at each chosen index. All have the order of $y$, and they are distinct since $`0<|q-q'|<\mathop{\mathrm{ord}}_p(y)`$ for distinct indices. The prime number theorem supplies the displayed number of choices. The previous lane calculation applies with $l=q$ and $r\le(1+\epsilon)C d_0\psi(a)+1$. [Brun–Titchmarsh inequality](https://dms.umontreal.ca/~andrew/PDF/Book.To1.4.pdf#page=44)

For $\psi(a)=\ln\ln(3a)$, if $`CH_*<1`$ one can choose $\gamma$ and then a fixed $\epsilon>0$ small enough that $(1+\epsilon)C\ln M(\gamma)<1$. All these multipliers fail even the two-endpoint test at $T=L\lceil\ln d\rceil$, by the same coordinatewise upper bound. This density assertion uses the displayed window in $a/d$. The exact single-width equation in (1) holds along the prescribed subsequence.
