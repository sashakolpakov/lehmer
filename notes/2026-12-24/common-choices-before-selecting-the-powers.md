# Common choices before selecting the powers

## A finite consequence in one prime group

For an $n$-bit prime $p$ and an element $x$ of order at least $n$, write

~~~math
 Y_t(e)=\sum_{i=0}^{n-1}e_i x^{ti}\bmod p,\quad e\in\{0,1\}^n,\qquad
 S_t^*=\ln|\{Y_t(e):e\in\{0,1\}^n\}|,\quad S=S_1^*,\quad s=S/n .
~~~

Take $n=2^j$. Let $`s_j`$ minimize $s$ over these inputs. Use the [retained indices](../2026-12-23/doubling-near-the-smallest-ordinary-binary-count.md#a-question-with-integer-comparisons), those satisfying $`i^3s_i\ge j^3s_j`$ for $`j<i\le2j`$. All limits below are along these indices.

**Theorem.** Suppose $`s_j\to0`$ and take any exact minimizer. Put $L=\ln(1/s)$ and $`K=\lfloor c_0\sqrt{L/s}\rfloor`$ for a sufficiently small absolute $`c_0>0`$. There are sets $`D_t\subseteq\mathbb F_p`$ for $1\le t\le K$ such that

~~~math
     \ln|D_t|=(1-o(1))S_t^*\qquad(1\le t\le K)                         \tag{1}
~~~

uniformly. For every $`y\in D_1`$ and every $`I\subseteq\{2,\dots,K\}`$ with $`|I|\le c_1 K/\ln K`$,

~~~math
 \boxed{\displaystyle
     \prod_{t\in I}D_t\ \subseteq
            \ \{(Y_t(e))_{t\in I}:e\in\{0,1\}^n,\ Y_1(e)=y\}.}         \tag{2}
~~~

The sets are fixed **before** choosing $y$, the positions $I$ and their values. The realizing word may depend on all three. There is $`T\subseteq\{\lceil K/2\rceil,\ldots,K\}`$ of size at least $K/8$ with

~~~math
             \ln|D_t|\gg n\frac{\ln K}{K}\quad(t\in T),\qquad
                    \sum_{t\in T}\ln|D_t|\gg n\ln K.                 \tag{3}
~~~

Thus one binary word can realize any permitted selection of values even though all the assignments to $T$ together outnumber the words by a factor $\exp(\Omega(n\ln K))$. For sets satisfying (3), the largest number of coordinates on which all assignments could be realized is $O(K/\ln K)$ just by counting words. Equation (2) reaches this order of magnitude.

The [fixed-list theorem](independent-binary-readings-at-many-powers-of-one-multiplier.md#a-cartesian-product-inside-the-joint-image) gave choices after the set of powers to be read had been specified. Here one integral polynomial controls every such list. A covering estimate for arbitrary monic polynomials supplies a common center even when the sum of the log measures of all the powers is large.

### A lower bound stated only with binary words

Fix sufficiently small absolute constants $a,b>0$. At any input define $`k_*`$ to be the **least** integer $8\le k\le n$ for which there are $`y\in\mathbb F_p`$, a subset $`T\subseteq\{\lceil k/2\rceil,\dots,k\}`$ of size at least $k/8$, and sets $`D_t`$ of size at least $\exp(b n\ln k/k)$ on $T$, with (2) at this fixed $y$ for every subset of $T$ of size at most $\lceil a k/\ln k\rceil$. Take $`k_*=1`$ if there is no such integer. At every sufficiently large retained length and every exact minimizer,

~~~math
                    \boxed{\displaystyle
                     S\gg n\frac{\ln(2k_*)}{k_*^2}.}                 \tag{4}
~~~

If the test passes at $k$, use any $t\in T$ and its singleton prescription. The first $n$ powers of $x^t$ lie among the first $tn$ powers of $x$, which split into $t$ ordinary blocks. Thus

~~~math
                b n\ln k/k\le S_t^*\le t S\le k S.
~~~

This gives (4) for passing inputs at every prime. If no test passes, $s$ is bounded below at retained exact minima by (2)–(3), since otherwise $K$ would pass along a sequence with $s\to0$. Moreover on every such vanishing-rate sequence we have the matching estimate

~~~math
                    k_*\asymp \sqrt{\ln(1/s)/s}.
~~~

Indeed (2)–(3) give $`k_*\le K`$, while (4) gives $`k_*^2\gg 1/s`$, hence $`\ln k_*\gg\ln(1/s)`$ and then the matching lower bound. A uniform bound on $`k_*`$ for one exact minimizer at each sufficiently late retained length would suffice for exponential growth by the [retained index argument](../2026-12-23/doubling-near-the-smallest-ordinary-binary-count.md#lifting-a-choice-near-the-minimum). Establishing such a bound is open.

## A quotient of two recurrence lattices

For a monic integral polynomial $A$ with unit constant term let $`\mathcal T_A(i)`$ be the lattice of integral multiples in $i$ consecutive coefficient positions starting at zero. Write $`d_A=\deg A`$ and $`t_i(A)=\ln\det\mathcal T_A(i)`$. All determinants are covolumes in the real spans. Give a lattice quotient by a primitive sublattice the metric of orthogonal projection off that sublattice.

**Lemma.** Let $U\mid N$ be two such polynomials with $`d_N<w`$, and let $`n\ge w+d_N-d_U`$. Suppose that for some $R>0$,

~~~math
          t_w(J)-t_w(U)\ge (d_J-d_U)\ln R
                           \qquad(U\mid J\mid N).                   \tag{5}
~~~

Then every rank-$`h`$ sublattice of the dual of $`\mathcal T_U(n)/\mathcal T_N(n)`$ has determinant at least $R^h$. Consequently any real coefficient vector integral modulo $U$ can be changed by a real multiple of $U$ of sup norm at most $\pi/R$ to become integral modulo $N$.

To prove this write $B=N/U$ and $`b=d_B`$. For $w\le i\le n$ the quotient identifies as an abelian group with $\mathbb Z[T]/(B)$ by dividing by $U$ and reducing modulo $B$. Denote its metric dual lattice by $`\Gamma_i`$. The two embeddings of the shorter coefficient interval into the longer, by $1,T$, induce contractions on the quotients. Indeed they preserve lengths before projection and take the respective denominator lattices into one another. Their two dual restrictions $`\Gamma_{i+1}\to\Gamma_i`$ are contractions as well. On the integral groups they are isomorphisms given by the identity and the transpose of multiplication by $T$, since $B(0)=\pm1$.

In $`\Gamma_i`$ minimize $\ln\det M-(\mathop{\rm rank}M)\ln R$ over sublattices, choosing greatest rank. The zero lattice has value zero. The minima exist by discreteness in each exterior power, and every optimizer is primitive by saturation.

Both restrictions send the chosen optimizer into the shorter one. Indeed let $X$ be an image, $M$ the shorter optimizer and $A=X\cap M$. The quotient $X/A$ has determinant at most the determinant of the corresponding quotient before restriction by contraction. The latter determinant is at most $R^{\mathop{\rm rank}(X/A)}$ by optimality before restriction. On projecting $X$ off $M$ the determinant can only decrease further. Thus $M+X$ has objective at most that of $M$, forcing $X\subseteq M$ by greatest rank and primitivity.

If the minimum at $n$ were negative, all the minima down to $w$ would be negative by contraction. The corresponding ranks increase weakly as the width decreases and belong to $`\{1,\ldots,b\}`$. For $b=0$ the assertion is immediate. Otherwise two adjacent ranks agree at $i,i+1$ since $n-w\ge b$. The two restrictions now show that the rational span at $i$ is invariant under the transpose of multiplication by $T$. Its annihilator is an ideal in $\mathbb Q[T]/(B)$, generated by a monic divisor $J/U$ of $B$. Gauss's lemma gives an integral $J$ with unit ends. Primitivity implies that the entire minimizing lattice at $i$ is the dual of $`\mathcal T_U(i)/\mathcal T_J(i)`$ inside $`\Gamma_i`$. Indeed it consists of the integral functionals vanishing on the annihilator, and orthogonal quotients in stages give the same metric.

Its log determinant is $`t_i(J)-t_i(U)`$. This difference increases weakly with $i$, since the new log volume increment for either polynomial is the logarithm of the least norm of a real monic multiple of degree $i$, and $U\mid J$. Now (5) contradicts the negative minimum.

The [central section covering bound](../2026-12-23/the-doubling-cost-at-all-later-widths-and-alphabets.md#filling-the-inner-digit-box-for-five-or-more-copies) gives radius at most $\pi/R$ in ambient sup norm on the orthogonally projected quotient lattice. For a real vector $v$ integral modulo $U$, choose an integral $a$ with $a-v$ in the real span of $`\mathcal T_U(n)`$. Project orthogonally off the span of $`\mathcal T_N(n)`$, writing $\Pi$ for this projection. Choose $`l\in\mathcal T_U(n)`$ with $`\|\Pi(a+l-v)\|_\infty\le\pi/R`$. The vector $v+\Pi(a+l-v)$ has the required properties.

### An absolute bound with no measure restriction

For $`D=d_N>0`$ and $n\ge4D$ take $U=1$, $w=\lfloor n/2\rfloor$. For each nonconstant divisor $J$ of $N$ the [disjoint unimodular bases estimate](one-polynomial-for-all-missing-binary-remainders.md#one-choice-before-the-auxiliary-reading) gives

~~~math
                t_w(J)\ge\frac{d_J}2\ln\lfloor w/d_J\rfloor .
~~~

Thus for **any** monic integral $N$ with unit constant term, every real vector has a representative integral modulo $N$ within sup distance

~~~math
                  \frac{\pi}{\sqrt{\lfloor w/D\rfloor}}
                               \ll\sqrt{D/n}.                        \tag{6}
~~~

No bound on the coefficients, the Mahler measure or the largest projected coordinate is used here.

## A longer interval of powers

Use now any retained near-minimum with $`s\le(1+O(1/j))s_j`$ and $`s_j\to0`$. Write $\alpha$ for the retained lift, $`P_t`$ for the minimal polynomial of $\alpha^t$, $`e_t=[\mathbb Q(\alpha):\mathbb Q(\alpha^t)]`$, $`d=\deg P_1`$, $`H_t=\ln M(P_t)=tH/e_t`$, $`H=H_1`$. Put

~~~math
       X=S-nH,\qquad J=\ln n,\qquad L=\ln(1/s),\qquad M=\ln(n/X).
~~~

We prove the stronger assertion that for any initial interval of length

~~~math
      1\le K\le c_2\min\{s^{-1},\sqrt{M/s}\}                          \tag{7}
~~~

there are fixed $`D_t`$ satisfying (1) and

~~~math
      \prod_{t\in I} D_t\subseteq \{(Y_t(e))_{t\in I}:e\in\{0,1\}^n\}
             \qquad\left(I\subseteq[1,K],\ \sum_{t\in I}H_t\le c_3\right).
                                                                         \tag{8}
~~~

Here $`c_2,c_3>0`$ are sufficiently small absolute constants, with $`c_2`$ chosen after $`c_3`$. In particular (8) holds for every list with $`\sum_{t\in I}t\le c_3/(2s)`$, since $H\sim s$.

We record the needed estimates from [the powered factors (3)–(5)](independent-binary-readings-at-many-powers-of-one-multiplier.md#the-cost-of-the-powered-factors). For all $t\le K$,

~~~math
 \begin{gathered}
 H\sim s,\qquad X\ll S/J,\qquad dL\ll Xs^{1/3},\qquad
 s\gg(\ln J/J)^3,\qquad H_t\ge H,
 \\ E_{P_t}(n)\ll X,\qquad S_t^*\le nH_t+O(X).
 \end{gathered}                                                       \tag{9}
~~~

We write $`E_A(u)=t_{u+d_A}(A)-uH_A`$ with $`H_A=\ln M(A)`$. These excesses are nonnegative, nondecreasing and concave in $u$. Equality of binary readings at $x^t$ is equivalent to equality modulo $`P_t`$ by the norm test in the same reference, since every singleton satisfies the budget.

Writing $`R_0=S/X`$ gives $`R_0\gg J`$, $`M=L+\ln R_0`$, $L=O(\ln J)$. Consequently

~~~math
       KXM=o(n),\qquad X\sqrt{KM}+XM=o(S),\qquad
                          KX/n\le e^{-0.4 M}                         \tag{10}
~~~

for all sufficiently large lengths. For the middle estimate use
$`\sqrt{KM}/R_0\ll s^{-1/4}M^{3/4}/R_0\ll J^{-1/4}`$ by (9) and monotonicity in $`R_0`$. For the last one, $K\le\sqrt{M/s}$ and $L\le M$, so $K e^{-M}\le \sqrt M e^{-M/2}$.

## A multiple containing the recurrences of all admissible lists

Let $`Q=\prod_{t=1}^K P_t`$. Its factors are pairwise coprime by distinct absolute logarithmic heights. Then

~~~math
      H_Q\le 2c_2^2 M,\qquad d_Q\ll K X,\qquad E_Q(n)\ll KXM .        \tag{11}
~~~

Indeed $`H_Q\le H K(K+1)/2`$. At width $`n+d_Q`$ the log covolume for the product is at most the sum for the factors by the [intersection and sum inequality (7)](one-polynomial-for-all-missing-binary-remainders.md#two-determinant-comparisons) without a prime restriction. Subtract $`nH_Q`$ and use (9) and concavity at widths up to $2n$. The extra linear cost is at most $`d_Q H_Q`$.

Use the fixed $\delta$ of the [stable multiple construction](independent-binary-readings-at-many-powers-of-one-multiplier.md#a-stable-multiple-of-the-product). Take $w=\lfloor\delta n/2\rfloor$, $B=\lfloor ne^{-M/4}\rfloor$. By (10), $`d_Q=o(B)`$ and $B=o(w)$. Choose a monic integral multiple $U=QC$ with unit constant term, of degree $D\le B$, minimizing

~~~math
                         t_w(U)-D\ln2 .                              \tag{12}
~~~

A minimum exists by discreteness of squared covolumes at each degree. Write $`a=d_C`$ and $u=w-D$. Comparison with $Q$ gives

~~~math
           u H_C+E_U(u)
                 \le O(KXM)+a(H_Q+\ln2).                            \tag{13}
~~~

We show

~~~math
              D\ll KX,\qquad E_U(n)\ll KXM,\qquad H_U\ll M.           \tag{14}
~~~

The essential point is to keep the cost of $C$ in (13) even though $`H_Q`$ can grow. The [tilted Gram inequality (8)](independent-binary-readings-at-many-powers-of-one-multiplier.md#the-marginal-determinant-without-a-loss-of-order-d) applied with $C$ as the tilting polynomial and $Q$ as the added factor yields

~~~math
 E_C(u)-E_U(u)
         \ll\sqrt{KXM(E_C(u)+a)}+a KXM/n .                           \tag{15}
~~~

Indeed the projected intensity defect of $C$ has mass $a$ and squared energy $`O(E_C(u)+a)`$. The circle optimizer of $Q$ at $n$ has squared energy $O(KXM)$ and potential error $O(KXM/n)$ by (11). Pair the two as in the cited proof. Coprimality is unnecessary. When $a=0$ the estimate holds directly.

For $a>0$ we have $`t_{u+a}(C)\ge (a/2)\ln\lfloor(u+a)/a\rfloor\ge aM/10`$ by $a\le B$. Absorbing half of $`E_C(u)`$ in (15) gives

~~~math
           uH_C+E_U(u)\ge aM/20-O(KXM+a).
~~~

Taking $`c_2`$ sufficiently small, (11) and (13) imply $a\ll KX$. This proves the degree bound. The other assertions of (14) follow from (13), (10) and concavity up to $n$.

Now take any nonempty $I$ as in (8). Let $V$ be the [fixed-list optimizer](independent-binary-readings-at-many-powers-of-one-multiplier.md#a-stable-multiple-of-the-product) at its width $m\ge\delta n$, with positive price $\lambda=10^{-6}$. Thus $V$ is a multiple of $`\prod_{t\in I} P_t`$ and $`d_V\ll KX`$. We claim that $V\mid U$. Indeed $A=\gcd(U,V)$ contains all the required factors for $I$, and $N=\mathop{\rm lcm}(U,V)$ fits the degree bound $B$ by (10), (14). The [two determinant comparisons (7)–(8)](one-polynomial-for-all-missing-binary-remainders.md#two-determinant-comparisons) give

~~~math
 t_m(V)-t_m(A)\ge t_w(V)-t_w(A)
         \ge t_w(N)-t_w(U)\ge(d_V-d_A)\ln2 .
~~~

The last inequality is (12). At the positive price passing from $V$ to $A$ would also save $`\lambda(d_V-d_A)`$, contradicting optimality unless $V=A$. Therefore one $U$ contains the chosen recurrences for **all** admissible lists.

## Independent choices on every allowed subset

For $t\le K$ put $`A_t=U/P_t`$. We claim, uniformly at $i=w,n$, that

~~~math
           t_i(U)-t_i(A_t)\ge (i-D)H_t-o(S) .                       \tag{16}
~~~

Indeed put $v=i-D\asymp n$. Apply the same proof as (15) with added factor $`P_t`$ and use $`E_{P_t}(n)+d_t\ll X`$ from (9). Thus

~~~math
  E_{A_t}(v)-E_U(v)\ll
             \sqrt{X(E_{A_t}(v)+D)}+D X/n .
~~~

First absorb to get $`E_{A_t}(v)\ll KXM`$ by (14), then substitute to get an upper bound $O(X\sqrt{KM})$ on the difference. Extending the width $v$ to $`v+d_t`$ for $`A_t`$ adds at most $`O(d_t KXM/n)`$ by concavity. In the linear terms the loss besides $`(i-D)H_t`$ is $`d_t H_{A_t}=O(XM)`$ by (9) and (14). Now (10) proves (16).

The right side is positive at $w$, since $`nH_t\ge nH\sim S`$. Also $`d_t=o(S)`$. If $`P_t^2\mid U`$, then $`A_t`$ is a multiple of $Q$ and replacing $U$ by $`A_t`$ in (12) saves at least $`(w-D)H_t-o(S)-d_t\ln2>0`$. Hence all $`P_t`$ occur with multiplicity one.

Let $\Pi$ be the orthogonal projection off the real span of $`\mathcal T_U(n)`$. By (6) there is an integral vector $a$ such that $a$ has a real representative within $0.002$ of the half vector in sup norm modulo $U$, since $D=o(n)$. For each $t$ the projected lattice

~~~math
                     \Pi\mathcal T_{A_t}(n)
~~~

has rank $`d_t`$ and log determinant $`t_n(A_t)-t_n(U)`$. As in the [projected point count](independent-binary-readings-at-many-powers-of-one-multiplier.md#one-binary-word-for-all-the-choices), choose one lift $`l_t`$ in $`\mathcal T_{A_t}(n)`$ of each point of this lattice of sup norm at most $0.002/K$, including the zero lift. Their number is at least

~~~math
       \exp\big(t_n(U)-t_n(A_t)-O(d_t\ln(2K))\big)
                            \ge\exp\big((1-o(1))nH_t\big) .           \tag{17}
~~~

For the last inequality use (16), $D=o(n)$, $\ln(2K)=O(L)$ and $dL=o(S)$ from (9). Define

~~~math
                         D_t=\{(a+l_t)(x^t)\}
~~~

using all these lifts, viewed as coefficient polynomials.

Select any nonempty $I$ allowed in (8), and a lift at every selected position. The integral vector $`a+\sum_{t\in I}l_t`$ has a real representative within $0.004$ of the half vector modulo $U$ by adding the projected points. Since $V\mid U$, this same real vector is a representative modulo $V$. The [fixed-list rounding argument](independent-binary-readings-at-many-powers-of-one-multiplier.md#one-binary-word-for-all-the-choices) gives one binary word agreeing with the integral vector modulo $V$. As $`P_j\mid A_t`$ for $j\ne t$, it takes all the desired readings. This proves (8).

To check injectivity in the definition of $`D_t`$, use the singleton $`I=\{t\}`$. If two chosen lifts gave the same reading, their rounded words would agree modulo $`P_t`$ by (9) and the norm test. The difference of the lifts would then be divisible by $`P_t`$ as well as $`A_t`$. Since $`P_t`$ occurs only once in $U$, the lifts would have identical projections, proving injectivity. Equations (9) and (17) give (1).

## Returning to exact minima

Take $`K=\lfloor c_0\sqrt{L/s}\rfloor`$. This satisfies (7) since $L\le M$ and $sL\to0$. We have $\ln K\sim L/2$, so for $`|I|\le c_1 K/\ln K`$ the set $`I\cup\{1\}`$ satisfies the budget in (8) by taking $`c_1`$ small enough. This proves (2).

At an exact minimizer the [degree-preserving exponents](independent-binary-readings-at-many-powers-of-one-multiplier.md#the-entire-initial-interval-at-exact-minima) number at least $5K/8$ in $[1,K]$. This part of the argument is independent of the interval length. At least $K/8$ lie in its upper half. For each such $t$ we have $`H_t=tH`$, so (17) gives $`\ln|D_t|\gg n K s\gg n\ln K/K`$. This proves (3).

## One weighted sum in the same prime group

There is a single-output version with an asymptotic formula throughout the transition. Keep the exact minimizer, $K$, and the sets in (1)–(3). Put

~~~math
 r=\lfloor c_4 K/\ln K\rfloor,\qquad
 l=\lfloor\sqrt{\ln\ln K}\rfloor,\qquad
 \Delta=l!,\qquad b=1+\Delta\left(\left\lfloor\frac{K-1}{\Delta}\right\rfloor-r+1\right).
~~~

Here $`c_4`$ is sufficiently small. In particular $b$ and $r$ depend only on $K$ and the fixed constant. For $`y\in D_1`$ set

~~~math
 \begin{aligned}
   Z_u(e)&=\sum_{i=0}^{n-1} e_i x^{bi}\sum_{j=0}^{r-1}x^{j(\Delta i+u)}
                 =\sum_{j=0}^{r-1} x^{ju}Y_{b+j\Delta}(e),
   \\ F_y(u)&=\ln|\{Z_u(e):e\in\{0,1\}^n,\ Y_1(e)=y\}|.
 \end{aligned}
~~~

Each position has just one bit. Uniformly in $y$ and integers $0\le u\le 2Kn$,

~~~math
             \boxed{\displaystyle
                 F_y(u)=(1+o(1))\big(Kn+(r-1)\min(u,Kn)\big)s .}      \tag{18}
~~~

Thus the unshifted log count is asymptotic to $KS=o(n)$. Every shift from $Kn$ through $2Kn$ gives $`\exp((2c_4c_0^2+o(1))n)`$ different values in that same fiber.

**Choice of the powers.** We have $\ln\Delta\le l\ln l=o(\ln\ln K)$, hence $\Delta=o(\ln K)$ and $b\sim K$. The exponents $`t_j=b+j\Delta`$ for $0\le j\lt r$ lie in $[b,K]$. All but $o(r)$ have $`e_{t_j}=1`$. Indeed the [Galois divisibility criterion (6)](../2026-12-23/how-many-powers-of-an-entropy-minimizer-can-still-be-slow.md#a-cyclic-group-and-the-orders-of-the-conjugate-ratios) used above covers all the exceptions by multiples of integers $`w_q`$ for certain primes $q\le\sqrt K$, where $`q\mid w_q`$ and $`w_q\ge q^2`$. The exponents are one modulo $\Delta$, so $q\le l$ is excluded. For every larger $q$ the congruence $`w_q\mid b+j\Delta`$ is impossible unless $`\gcd(w_q,\Delta)=1`$, in which case it occupies at most $`r/w_q+1`$ positions. Thus the number of exceptions is $O(r/l+\sqrt K)=o(r)$.

We have $`r K H\sim 2c_4c_0^2`$. Choose $`c_4`$ so small that $`3rKH<(\ln2)/2`$ eventually and $`r\le c_1 K/\ln K`$. Each tuple of the readings on this progression has a canonical lift component by component at $\alpha$ by the norm test after (9).

**Upper bounds and exact lifting.** Put $V=Kn+(r-1)u$. Every lifted $`Z_u`$ is supported on powers of exponents less than $V$ with total coefficient norm at most $rn$. By [norm packing](../2026-12-22/from-the-first-covering-alphabet-to-a-summable-expansion-bound.md#interpolation-up-to-the-first-norm-obstruction), its log count is at most $VH+d\ln(1+2rn)$. Indeed each conjugate coordinate at $z$ has modulus at most $`rn\max(1,|z|)^V`$, and distinct algebraic integers have separation at least one in the maximum conjugate norm. Pack balls of radius $1/2$, counting a complex pair twice. Also every equality modulo $p$ lifts to an equality of these sums, since

~~~math
                      VH+d\ln(2rn)<\ln p
~~~

by our choice of $`c_4`$, $KH=o(1)$ and $d\ln n=o(S)$. The product of the individual supports gives the other upper bound $rnKH+O(rX)$ by (9). The smaller of the two bounds proves the upper side of (18) since $H\sim s$.

**Counting choices in one fiber of the weighted sum.** Vary all coordinates with $`e_{t_j}=1`$ in their fixed sets $`D_{t_j}`$ and hold the other coordinates fixed in theirs. By (2) every such tuple occurs at $y$. Write $`j_1<\cdots<j_m`$ for the variable positions, with $m\sim r$. To bound the multiplicity of any value of the weighted sum, fix its lift and expose the variable readings in order.

At $`j_a`$, $`a<m`$, condition on the previous choices. Subtract one possible lifted reading at that position from each of the others. Each resulting difference $z$ is an algebraic integer represented by a signed word in the first $`nt_{j_a}`$ positions. From equality of the weighted sums, $z/\alpha^v$ also has an integral polynomial representation of total coefficient norm at most $2rn$, where $`v=(j_{a+1}-j_a)u`$. At conjugates $\gamma$ of modulus at most one use this second representation. At the others divide the bound for the first representation by $`|\gamma|^v`$. Thus the conjugate bounds for $z/\alpha^v$ are

~~~math
                   2rn\max(1,|\gamma|)^{(nt_{j_a}-v)_+}.
~~~

The differences after division are distinct, so the same packing argument bounds the log number of choices at this stage by $`(nt_{j_a}-v)_+H+d\ln(1+4rn)`$. The last reading is determined.

For each variable coordinate (16)–(17) give $`\ln|D_{t_j}|\ge(n-D)t_jH-o(S)`$, since $d\ln(2K)=o(S)$. Subtract the successive branching bounds from the sum of these logarithms. The total error is

~~~math
         O(DrKH)+o(rS)+O(rd\ln n)=o(KS)
~~~

by $D\ll KX$, $rKH=O(1)$, $X=o(S)$ and $d\ln n=o(S)$. Hence

~~~math
 F_y(u)\ge H\left(nt_{j_m}+
    \sum_{a=1}^{m-1}\min\big(nt_{j_a},(j_{a+1}-j_a)u\big)\right)-o(KS).
~~~

All the $`t_j`$ are $(1+o(1))K$, and each spacing is at least one. As $m\sim r$, this proves the lower side of (18) even when $u=0$.

The shift separates the exponent intervals inside the weighted sum. Its exponential growth does not by itself give exponential growth for the unweighted reading $`Y_1`$.

## Many exponential counts with one denominator

The same sets in (1)–(2) give an exponential lower bound for a large fraction of numerators over a common geometric denominator. Use the same $K,r$ as in (18), any $Kn\le u\le2Kn$, and either sign $`\sigma\in\{-1,1\}`$. For any $`y\in D_1`$ define

~~~math
 R_t(e)=\sum_{i=0}^{n-1}\frac{e_i x^{ti}}{1-\sigma x^{u+i}},
             \qquad f_t=\frac1n\ln|\{R_t(e):Y_1(e)=y\}|.
~~~

These fractions are defined. Indeed a zero denominator would give a nonzero algebraic integer $1-\sigma\alpha^{u+i}$ reducing to zero with log absolute norm at most $`(2K+1)nH+d\ln2<\ln p`$.

For every $\epsilon>0$, uniformly in the allowed choices,

~~~math
      \boxed{\displaystyle
       \frac1K\#\{t:\lceil K/2\rceil\le t\le K,\ f_t\le\epsilon\}
                         \ll\epsilon+\frac{\sqrt K}r .}               \tag{19}
~~~

In particular for any fixed small $\delta>0$ all but a fraction $\delta$ of these exponents give at least $\exp(c\delta n)$ values in the fiber at all sufficiently large lengths, with an absolute $c>0$.

Take $`a<b`$ in this range with $b-a\le r$. The geometric identity is

~~~math
             R_a(e)-(\sigma x^u)^{b-a}R_b(e)
                       =\sum_{t=a}^{b-1}(\sigma x^u)^{t-a}Y_t(e).
~~~

As in (18) this sum lifts exactly for comparisons of tuples, since its exponent width is at most $Kn+ru$. Vary just the degree-preserving coordinates on the right, keeping the others fixed, which is possible by (2). With $q$ variable coordinates, each gives log size at least $(1-o(1))KnH/2$. At each stage the branching cost in the proof of (18) is at most $d\ln(1+4rn)$, since the exponent gap is at least $Kn$. The sign has no effect. Thus $`f_a+f_b\gg q K H`$. The [interval sieve (8)](../2026-12-23/how-many-powers-of-an-entropy-minimizer-can-still-be-slow.md#counting-the-powers-and-their-entropies) gives $q\ge5(b-a)/8-O(\sqrt K)$. Since $rKH$ tends to a positive constant, if both rates are at most $\epsilon$ then

~~~math
                         b-a\ll\epsilon r+\sqrt K.
~~~

Partition the upper half of the exponents into consecutive blocks of length at most $r$. In each block apply the last inequality to the extreme exceptional indices, if there are at least two. This proves (19). The estimate allows an exceptional numerator, and it does not remove the denominator.
