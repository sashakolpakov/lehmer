# A growing number of conjugates in the same binary subset sum

Let $P$ be the minimal polynomial of a reciprocal nontorsion algebraic unit $x$, of degree $d$ and Mahler measure $M<1.177$. Denote by $Y_n(x)$ the number of distinct subset sums of $1,x,\ldots,x^{n-1}$. Order the moduli of the conjugates $R_1\ge R_2\ge\cdots$, counting each member of a complex pair. Write $m=R_1R_2$ and let

~~~math
 J=2+\log\left(\frac{dM^2}{|\mathrm{disc}(P)|^{1/d}}\right).
~~~

**Theorem.** There are effective absolute constants $c>0$ and $d_0$ such that, for every $d\ge d_0$ and every $n>18d$,

~~~math
              Y_n(x)\ge 2^{d/2} m^n\, n^{c d/(J\log d)}.                 \tag{1}
~~~

In particular the exponent on $n$ is at least $c' d/(\log d)^2$ for an absolute $c'>0$. The estimate holds with $m$ arbitrarily close to one. The same binary digits realize the exponential and polynomial contributions. The earlier uniform estimate permitted any fixed exponent on $n$, with a degree threshold depending on that exponent. [Fixed-exponent construction](a-uniform-count-from-the-top-two-conjugates-throughout-the-small-measure-range.md)

## A zero that can move on a fixed arc

Start with one noncontracting real conjugate, two real conjugates or one complete nonreal pair. Call these the strong roots, put $p(z)=\prod(1-gz)$ over them, and write $V=\prod |g|$. Their product is at most $M$. After a simultaneous sign reflection if necessary, the real polynomial filters already constructed have degree at most twelve, constant one, coefficient tail below $1.952$, and are divisible by $p$. They vanish at $-1$ for a positive real singleton, two positive real roots or a nonreal pair of nonnegative trace. For real roots of opposite signs the additional zero is $i$. The first seed is separated from the arguments of every strong root in its cases, as are both imaginary seeds in the opposite-sign case. Write $Q_0$ for the resulting filter. Reflection preserves binary support by complementing the odd-position digits. [Explicit strong-root filters on the entire range](a-uniform-count-from-the-top-two-conjugates-throughout-the-small-measure-range.md#short-filters-at-all-exterior-radii)

In the two cases respectively take $B(z)=1+z$ or $B(z)=1+z^2$, writing $B=1-\sigma z^h$, $h=1$ or $2$. Set $D_0=N_0^{-1}\sum_{j=1}^{N_0}(\sigma z^h)^j$ and $t=2/h$. The polynomial $Q_0(1-D_0)^t$ is divisible by $pB^t$. It differs from $Q_0$ by coefficient norm at most $78(2^t-1)/N_0$, since $`\|Q_0/B\|_1\le13\|Q_0\|_1<39`$ and $`\|BD_0\|_1=2/N_0`$. Take $N_0=2^{18}$. Remove $B^t$, retaining the quotient. Its coefficient norm is bounded absolutely, since its dividend has bounded degree and norm and the two removed linear factors have unit-modulus roots.

Replace these two factors by $(1-z/\zeta)(1-z/\bar\zeta)$. There is now a fixed compact interval $I\subset(0,\pi)$ of positive length near the upper seed on which every $\zeta=e^{i\theta}$ gives a real base polynomial $Q_\theta$ with $Q_\theta(0)=1$, divisible by $p$, vanishing at both phases, and $`\|Q_\theta-1\|_1<1.96`$. Indeed the factors vary continuously and the bound on the quotient is uniform. Take $I$ sufficiently short that both arcs remain a fixed positive distance from all strong-root arguments. A distinct fixed interval is used for each of the two seed types. Their lengths, the degree bound $L_0$ and the allowed perturbation radii are all absolute and effective.

## Making the polynomial small on an arc of width proportional to the reciprocal of the logarithm

Fix an integer $b\ge2$. There is a real polynomial
~~~math
 \Phi_b(y)=1-\sum_{j=0}^{b-1}a_j y^{1+32j^2},\qquad
 \sum_j|a_j|<5/4,\qquad (1-y)^b\mid\Phi_b(y).
~~~
The coefficients are the Lagrange interpolation weights for evaluation at zero on the nodes $1+32j^2$. Writing $K=1+32(b-1)^2$, the $`b`$th derivative on the closed unit disk has magnitude at most $(5/4)K^b$. Integrating the Taylor remainder along the segment from $1$ to $y$ gives
~~~math
          |\Phi_b(y)|\le(5/4)(eK|1-y|/b)^b\qquad(|y|\le1).
~~~
[Weights, multiplicity and coefficient bound](binary-subset-sums-on-arbitrary-conjugates-close-to-the-unit-circle.md#a-rational-interpolation-polynomial) · [One-bit interpolation filters of Deift, Güntürk and Krahmer](https://arxiv.org/abs/1001.5079)

At a movable seed set $D_\zeta(z)=N^{-1}\sum_{j=1}^N(z/\zeta)^j$, where the integer $N>L_0$ is absolute. Put $W_\zeta=\Phi_b(D_\zeta)$. Since $Q_\theta(\zeta)=0$, the interior coefficients of $Q_\theta D_\zeta$ vanish, leaving $`\|Q_\theta D_\zeta\|_1\le 2L_0\|Q_\theta\|_1/N`$. In particular
~~~math
 \|Q_\theta(W_\zeta-1)\|_1
 \le(5/4)\|Q_\theta D_\zeta\|_1 .
~~~
Here $`\|D_\zeta\|_1=1`$ and every tap has positive degree. The same holds for $\bar\zeta$, and $`\|W_\zeta\|_1\le9/4`$. Hence for large fixed $N$ the real polynomial $F=Q_\theta W_\zeta W_{\bar\zeta}$ has constant one, is divisible by $p$, and has tail $`\|F-1\|_1<1.97`$, uniformly in $b$ and $\theta$. Its degree is $O(b^2)$.

For $|w|\le1$ one has $|D_\zeta(w)|\le1$ and $|1-D_\zeta(w)|\le N|w-\zeta|$ by summing differences of powers. As $K\le33 b^2$, there exists an absolute $u>0$ such that
~~~math
  |F(w)|\le 10\cdot 2^{-b}
  \quad\text{if}\quad
  \min(|w-\zeta|,|w-\bar\zeta|)\le u/b .
~~~
For instance $u=1/(200eN)$ works. Increasing $b$ leaves the coefficient margin intact. This is what makes it possible to impose exact zero conditions at a growing number of conjugates.

## Correcting the values at actual conjugates

Set $b=\lceil4\log_2 d\rceil$. Choose an integer $L=\lfloor\kappa d/J\rfloor$ for a sufficiently small absolute $\kappa>0$. The angular separation estimate on the fixed interval $I$ gives at least $c_1d/J$ distinct noncontracting upper conjugates whose angles lie in $I$, are mutually more than $12/L$ apart, and whose log radii are at most $100/(|I|d)$. Indeed insert $|I|$ and $L$ in its bound, using a sufficiently small $\kappa$ and $2\le J\le 2+\log d+2\log M$. Include their complex conjugates and, when referring to their reciprocal points $w_i=1/g_i$, take the upper half of the reciprocal points. Reflection of the argument changes neither separation nor the counts in the paired arcs. [Selection by the discriminant and a localized Fejér kernel](separated-conjugates-in-a-prescribed-angular-interval.md)

Partition $I$ into $O(b)$ equal subintervals of length at most $u/(2b)$. One contains $\gg d/(Jb)$ selected angles. Choose its midpoint for $\theta$ and retain an even number $k$ of weak conjugates, including the lower-half partners, with
~~~math
                  k\asymp \epsilon\, d/(J\log d).
~~~
Here $\epsilon>0$ is a sufficiently small absolute constant, chosen below. The two fixed arcs and their reflections are disjoint, so the full list is separated by $12/L$ for large $d$. Its radial displacement is $O(1/d)$, hence $|F(w_i)|\le10\cdot2^{-b}$. The phase separation from the strong roots gives absolute lower bounds on $|p(w_i)|$ and on $|f(g_i)|$, where $f(T)=\prod_{\rm strong}(T-g)$ is the monic strong-root polynomial.

Choose $\kappa$ also small enough that $\log |g_i|\le1/(10L)$. The separated-node interpolation lemma gives a real polynomial $E$ of degree at most $2L-1$ with $E(0)=0$, values $E(w_i)=-F(w_i)/p(w_i)$ and $`\|E\|_1=O(\sqrt{k}\,2^{-b})`$. Thus $Q=F+pE$ has constant one, is divisible by all the strong and weak reciprocal factors, and has coefficient tail below $1.98$ for large $d$. Its degree is $O(d)$. [Interpolation with a coefficient bound on the entire list](small-coefficient-interpolation-on-separated-points-near-the-unit-circle.md)

## Recovering the ordinary binary count

The separated-root volume and prefix-packing lemma applies to $Q$ with dimension $k$ in the weak coordinates. Its Fourier window $\lceil20\pi/\Delta\rceil$ for actual separation $\Delta$ is at most $6L$ for large $d$. Shrinking $\kappa$ once more makes this window at most $d$ and its product with the maximum weak log radius at most $1/8$. We obtain, uniformly for $n>18d$,
~~~math
       Y_n(x)\ge (6/V^5)^d V^n n^k\exp[-C(k+1)\log d].
~~~
The first $5d$ positions give at least $6^d$ distinct prefixes. On the remaining positions the rounding filter covers an expanding strong-coordinate region and a $k$-dimensional weak ball at once. The control of separated weak coordinates uses rectangular Fourier matrices, so the loss in this inequality has exponent proportional to $k$ rather than $k^2$. [Volume bound including the unrestricted prefixes](volume-and-prefix-packing-for-separated-nearly-unit-conjugates.md)

If one real root or a conjugation-closed pair accounts for $R_1R_2$, use $V=m$. The remaining case is one real root of modulus $v$ together with one member of a nonreal pair of modulus $r>1$. Use the preceding inequality on the real root and the $k$ weak dimensions. On the triple of strong conjugates the mixed-volume packing independently gives $Y_n(x)\ge c_2(6/(vr^2)^5)^d(vr^2)^n$, since $(vr^2)^3\le M^3<2$. Taking the geometric mean gives the preceding lower bound with $V=m=vr$ and $n^{k/2}$, with a possible change to $C$. [Mixed-volume packing for three expanding coordinates](../../research/lehmer-mahler-measure/mixed-volumes-and-independent-blocks-of-binary-powers.md)

In both cases $6/m^5>2$. Choose $\epsilon$ small enough that $C(k+1)\log d\le(d/2)\log2$ for all sufficiently large $d$. The selection provides at least this many conjugates for any such fixed choice. Absorb the loss and decrease $c$ to cover the factor two and integer parts. This proves (1).

## Exponential growth in the additional moduli

The selected $k$ weak conjugates are chosen from $P$ independently of $n$. Put $W=\prod_{i=1}^k|g_i|$. In (1) one may replace $m^n$ by $(mW^{1/4})^n$. Also $Y_n(x)\ge(mW^{1/2})^n$ at every $n\ge1$. When the strong list is already conjugation-closed and accounts for $m$, the exponents $1/4$ and $1/2$ improve to $1/2$ and $1$, respectively.

Indeed each weak pair contributes a disk to the weak ball for one block. Subsequent blocks dilate its radius geometrically. The arithmetic-geometric mean inequality on those radii retains the full block-count factor and adds $W^{(n-5d-O(L))/2}$ in the separated-root estimate. The cost $W^{-O(d)}$ is at worst $\exp[-O(k)]$ because each selected log radius is $O(1/d)$. It is absorbed in the existing bound. In the mixed case take the geometric mean with the triple estimate as before. Keeping only the final term in each geometric sum gives the full weak factor at fixed $P$ up to a positive constant independent of width. For any fixed $n$, apply that bound at $tn$, use $Y_{tn}(x)\le Y_n(x)^t$ and take $`t`$th roots. This proves the all-width assertion. The value of $W$ is one when the selected conjugates all lie on the unit circle. [Individual geometric sums in the separated coordinates](volume-and-prefix-packing-for-separated-nearly-unit-conjugates.md)

## What the estimate gives for the generating function

For a Salem number $x$ of degree $d\ge d_0$ with $M=M(x)<1.177$, let $F_x(z)=\sum_{n\ge0}Y_n(x)z^n$. Its radius of convergence is exactly $1/M$. Write $h=c d/(J\log d)$ with the constant of (1). At every $0<s<1/(19d)$ one has

~~~math
 F_x(e^{-s}/M)\ \ge\ \frac{2^{d/2}}{2e^2}\,s^{-(1+h)} .
~~~

Indeed $m=M$ for a Salem number. Restrict the sum to integers $1/s\le n\le2/s$. Each satisfies $n>18d$ and contributes at least $2^{d/2}e^{-2}s^{-h}$ by (1). There are at least $1/(2s)$ such integers. Conversely the conjugates consist of one expanding root $M$, its inverse and $d-2$ roots of modulus one. In the lattice of embeddings of $\mathbb Z[x]$, the sums lie in a box with one side $O_x(M^n)$, one bounded side and the remaining sides $O(n)$. Enlarging by a fixed fundamental parallelepiped gives $Y_n(x)\le C_x(1+n)^{d-2}M^n$. The two coefficient bounds prove the radius assertion. [Lattice counting argument](real-expanding-conjugates-and-the-markov-newman-inequality.md#counting-the-native-binary-words)

The exponent of this lower bound on the growth of $F_x$ at its positive singularity tends to infinity with $d$. Its location is still $1/M$. Even on this subfamily, using singularity locations to eliminate all large degrees would require a common $r<1$ with $1/M\le r$ for every sufficiently high-degree input. The estimate above allows the locations to approach one. For comparison, an effective cutoff in the degree variable is known for reciprocal polynomials built from Pisot seeds by shifts of at least five. [Finite determinant minimum for the Pisot shift family](../2026-12-14/when-a-degree-generating-function-certifies-a-finite-cutoff.md#a-degree-cutoff-with-the-seed-also-varying)

## Consequence in a prime cyclic group

Let $p$ be prime, $a=\lfloor\log_2\lceil\log_2p\rceil\rfloor$, and $y\in\mathbb F_p^\times$ have order at least $\lceil\log_2p\rceil$. If the binary words on the first $a$ positions have a collision, factor a nonzero signed difference after removing its initial monomial and take an irreducible factor $P$ vanishing at $y$ modulo $p$. For sufficiently large $p$ all binary equalities up to this width are exactly the equalities at a root $x$ of $P$. The degree of $P$ is less than $a$, it defines a nontorsion unit, and its entire data in (1) are determined before counting at any further width. Thus for $d\ge d_0$, $P$ reciprocal of measure below $1.177$, and $18d<n\le a$, (1) applies directly to $Y_n(y)$ in the cyclic group. An input with a larger measure already has a uniform exponential bound by the two-group estimate. [Exact short-width prime transfer and larger-measure bound](../2026-12-14/the-sharp-logarithmic-weight-for-ordinary-subset-sums-in-a-prime-cycle.md)

Writing $\tau=1.176280818\ldots$ for Lehmer's number, $Y_n(\tau)\le43n^8\tau^n$. In particular every large-degree source in (1) beating or tying this count satisfies
~~~math
 n\log(\tau/m)\ \ge\ \tfrac d2\log2
       +\big(c d/(J\log d)-8\big)\log n-\log43 .
~~~
The exponent saving now grows with the actual degree of the competing source. The estimate still permits $m\to1$ and $n/d\to\infty$ without a fixed positive lower bound on $n^{-1}\log Y_n$. A uniform positive rate in this regime is open.
