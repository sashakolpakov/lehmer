# One small frequency and every next digit

A single frequency at a prime can control **every frequency class at every higher power of that prime**. We give a converse by adding frequencies. The estimates preserve the length of the word and give the same limiting exponent for the two problems.

## A finite question about residues in an interval

Use $n$-bit primes $p$ and $x\bmod p$ of order greater than $p^{1/3}$. Take $m=\lceil C\ln p\rceil$ with $C\ge4$. For a unit $y$ modulo $M$ put

~~~math
    D_M(t,y)=\max_{0\le i\lt m}\left\|\frac{t y^i}{M}\right\|,
       \qquad \|u\|=\mathop{\mathrm{dist}}(u,\mathbb Z).
~~~

Consider the following radii.

~~~math
  \begin{aligned}
   b(p,x)&=\min_{t\ne0\bmod p}D_p(t,x),
   \\ R_a(y)&=\max_{s\bmod p^{a-1}}
           \ \min_{t\equiv s\bmod p^{a-1}}D_{p^a}(t,y)\qquad(a\ge2),
   \\ R(p,x)&=\min_{y\equiv x\bmod p} R_2(y),
   \\ R_\infty(p,x)&=\inf_{(y_a)}\ \sup_{a\ge2}R_a(y_a).
  \end{aligned}                                                       \tag{1}
~~~

Here $`y_1=x`$ and $`y_{a+1}\equiv y_a\bmod p^a`$ in the last infimum. Thus the whole sequence of lifts of the multiplier has to be chosen consistently. At each step any previously prescribed frequency can be extended by one digit.

**Theorem 1.** For every sufficiently large $n$, uniformly for $4\le C\le n$,

~~~math
 \boxed{\qquad b(p,x)/3\le R(p,x)\le R_\infty(p,x)
                       \le n^{10} b(p,x).\qquad}                     \tag{2}
~~~

When $b(p,x)\le n^{-10}$ the last bound improves to $n^4 b(p,x)$. In that case there is a single compatible choice of lifts on which **all binary collisions at $x$ persist to every depth**. More generally every integral relation of coefficient one-norm less than $1/(3n^4 b(p,x))$ on the same positions persists.

Here is a standalone target. Is there a fixed $C\ge4$ such that along an unbounded sequence of bit lengths, at every eligible $p,x$ and every $y\equiv x\bmod p$, one can find **one residue** $s\bmod p$ with

~~~math
   \boxed{\quad\text{for every }j=0,\ldots,p-1,\quad
            \max_{0\le i\lt m}\left\|\frac{(s+jp)y^i}{p^2}\right\|
                                    \ge e^{-\sqrt n}\ ?\quad}         \tag{3}
~~~

Equivalently, one whole residue class must escape the centered interval, with the time of escape allowed to depend on $j$. A positive answer is equivalent to uniform exponential growth of the ordinary binary subset sums on the first $N$ powers at all sufficiently large $N$-bit primes and every multiplier of order at least $N$. Under failure, for each fixed $C$, at a positive fraction of the primes at **each** sufficiently large bit length there is one $x$ admitting a compatible tower with $`R_a(y_a)\le p^{-\eta_C}`$ for every $a\ge2$, with $`\eta_C>0`$.

## An exponent with a uniform finite error

Let $`E_n(C)`$ be the maximum of $-\ln R(p,x)/\ln p$ over the indicated primes and multipliers. Replacing $R$ by $b$ or $`R_\infty`$ defines two other quantities. The following estimate holds for **each** of the three choices.

**Theorem 2.** Uniformly for $C\ge4$,

~~~math
 \boxed{\displaystyle
     E_n(C)=E(C)+O\!\left(\frac{\ln n}{n}\right),\qquad
     E(C)=\sup_\alpha\frac{(1-C H(\alpha))_+}{d(\alpha)}.}          \tag{4}
~~~

Here $\alpha$ ranges over the nontorsion algebraic units, $d$ is degree, $H$ is the natural logarithm of Mahler measure, and $`u_+=\max\{0,u\}`$. If $E(C)>0$ the supremum is attained. Indeed any trial above half the supremum has bounded degree and bounded measure.

The formula is dual to the [last incomplete length for a rectangle](the-first-collision-and-the-last-missing-residue-in-one-prime-cycle.md#the-function-measured-by-the-last-missing-residue). For $k\ge4$ the notation there gives

~~~math
                       E(C)>1/k\quad\Longleftrightarrow\quad W(k)>C.
~~~

Here $C$ fixes the time. We vary the size of the interval containing the orbit. The equivalence follows by rearranging $1-C H>d/k$.

## Carrying a frequency around the prime cycle

For any lift $y\bmod p^2$ choose a representative $`t_s`$ above each $s\bmod p$ with $`D_{p^2}(t_s,y)\le R_2(y)`$. If $`t_s+t_{s'}=t_{s+s'}`$ modulo $p^2$ for all pairs this would give an additive section, impossible since an element reducing to one has order $p^2$. Some difference is $p h$ with $h\ne0\bmod p$. It gives $`D_p(h,x)\le3R_2(y)`$. This proves the first inequality of (2), and the second is immediate.

More generally, if $J\ge2$ classes admit representatives at radius $\delta$ then

~~~math
             b(p,x)\le(2k+1)\delta,\qquad
                    k=\left\lceil\frac{p-1}{J-1}\right\rceil .       \tag{5}
~~~

The $k$-fold sum of these classes is all of $`\mathbb F_p`$ by Cauchy–Davenport. Choose representatives of radius at most $k\delta$ using such sums. Fix one original representative above a nonzero class. Adding it cannot always give the chosen representative at the next class, by iterating $p$ times. Taking that difference proves (5).

## Extracting a polynomial at the original prime

Write $L=\ln p$, $\delta=b(p,x)$ and $B=\ln(1/\delta)$. Suppose $\delta\le n^{-10}$ and $4\le C\le n$. Choose a minimizing frequency $t$ and write $`u_i`$ for the centered representative of $t x^i\bmod p$. Set

~~~math
                     h=\lceil 2 L/B\rceil .
~~~

Since $1/p\le\delta$, we have $2\le h\le3L/B$. We include the determinant argument to track the dependence on $B$.

Let $`M_v=(u_{i+j})_{0\le i<v,\ 0\le j\le m-v}`$, of rational rank $r(v)$. Every minor of size $a$ is a multiple of $p^{a-1}$ by subtracting multiples of one column from the others. A nonzero $h$-minor would imply

~~~math
                        1\le p(\sqrt h\,\delta)^h,
~~~

impossible since $hB\ge2L$ and $\ln h\le\ln n\le B/10$. Thus $`r(v)<h`$ throughout. As in the [Hankel argument](the-first-collision-and-the-last-missing-residue-in-one-prime-cycle.md#a-long-incomplete-word-gives-a-short-recurrence), the rational left kernel $`U_v`$ considered as polynomials satisfies $`U_v+T U_v\subseteq U_{v+1}`$, and is nonzero for $v\ge h$. Thus $r(v)$ is nonincreasing from $h$ onwards, and transposition makes it constant on $[h,m-h+1]$.

Call this common rank $r$. It is the maximum rank by the same monotonicity and symmetry. Already $r(r)=r$, since a nonzero left kernel at width $r$ would force all later ranks to be smaller than $r$. Hence the ranks are constant throughout $[r,m-r+1]$. Take $v=m-r$. The kernel $`U_v`$ is spanned by the first $v-r$ shifts of a primitive integral polynomial $F$ of degree at most $r$, by growth by one under shifting. Those shifts form an integral basis of the integer kernel by Gauss's lemma. The first column gives $F(x)=0\bmod p$. Its shift lattice has covolume at least $M(F)^{v-r}$ by Jensen and Parseval on the successive orthogonalizations. Its primitive orthogonal lattice has the same covolume. Any $r$ independent columns span a sublattice of the latter of index at least $p^{r-1}$ by the divisibility of maximal minors. Hadamard gives

~~~math
             (v-r)\ln M(F)
                    \le L-rB+\tfrac r2\ln v .                         \tag{6}
~~~

Since $v-r\ge m-2h$, $m\ge4L$, $\sqrt v\le n$ and $h=o(L)$, we have $\ln M(F)\le0.3$ for large $n$. After removing any initial power of $T$ both endpoints have modulus one. Choose a monic irreducible factor $P$ vanishing at $x$, of degree $d\le r$. It is nontorsion since a cyclotomic factor of degree at most $r$ has order at most $2r^2$ and reduction cannot increase that order. For a root $\alpha$ write $H=\ln M(P)$. Then

~~~math
 \begin{aligned}
       mH&\le L-r(B-\tfrac12\ln m-2H)
          \\ &\le L-d(B-\ln n-1).
 \end{aligned} \tag{7}
~~~

The root $x$ of $P$ is simple modulo $p$. Indeed the discriminant has absolute value at most $d^d\exp(2(d-1)H)$ by Hadamard on the embedding rows. Its logarithm is less than $L$ since $`d<h`$ and $h\le3L/(10\ln n)$. Let $`y_a`$ be the compatible roots of $P$ above $x$ modulo $p^a$, obtained successively by correcting the last digit using the derivative.

## Lifting a whole class by rounding

Here is a useful linear fact. Suppose $P$ is monic integral of degree $`d<m`$ and $d$ independent columns $`w_j`$ of length $m$ satisfy its recurrence over the reals. Suppose also that

~~~math
          w_j(i)\equiv t_j x^i/p\pmod1,\qquad
          \|w_j\|_\infty\le\eta\qquad (0\le j\lt d).
~~~

Then for every root $`y_a`$ of $P$ modulo $p^a$ above $x$,

~~~math
                       R_a(y_a)\le d\eta/2.                         \tag{8}
~~~

Indeed the real recurrence space has dimension $d$. For any $s\bmod p^{a-1}$, start with the phases $`s y_a^i/p^a`$ modulo one. They satisfy the recurrence modulo one, so lift to an exact real solution by choosing the first $d$ real entries and continuing by the monic recurrence. Express it in the indicated columns and subtract the nearest integers times those columns. This changes $s$ by a multiple of $p^{a-1}$ modulo $p^a$ and leaves sup norm at most $d\eta/2$. Each step works for every previous frequency, so the choices can also be made successively starting from any frequency at any depth.

For comparison, at the shorter width $v=m-r$ in (6), the $r$ independent Hankel columns divided by $p$ already permit this rounding with bound $r\delta/2$. Indeed the target phases annihilate all shifts of $F$ in the integer kernel modulo one. That kernel is primitive, so its basis extends to an integral basis of $\mathbb Z^v$. Thus the phases have a real representative perpendicular to the kernel by subtracting an integer vector. The independent columns span this perpendicular space.

### Supplying all the positions

For any nontorsion algebraic unit $\alpha$ with a reduction $x$ modulo $p$, degree $`d<m`$ and $H\le0.3$, put

~~~math
                \eta=4d\exp(((m+d)H-L)/d).
~~~

If $`\eta<1`$, the columns for (8) exist. To prove this let $O=\mathbb Z[\alpha]$ and let $I$ be the kernel of the reduction onto $`\mathbb F_p`$. Use coordinates on real linear functionals on $O\otimes\mathbb R$ given by their values at the first $d$ powers. Functionals integral on $I$ form a lattice of covolume $1/p$ in these coordinates. For the conjugates $`z_i`$, impose conjugate symmetry on coefficients $`\lambda_i`$ and use

~~~math
              \ell(\alpha^j)=\sum_{i=1}^d\lambda_i z_i^j .
~~~

Take intervals or complex disks defined by

~~~math
       |\lambda_i|\le\frac{\eta}{d}\max(1,|z_i|)^{-(m+d)} .
~~~

The absolute Jacobian to the first $d$ values is the magnitude of the Vandermonde determinant times two for each complex pair, hence at least one. The volume of the resulting symmetric body is at least $(\eta/d)^d e^{-(m+d)H}=4^d/p$. By Minkowski it contains a nonzero functional integral on $I$. Modulo one the functional factors through $O/I$, so its values have the form $t x^j/p$ modulo one. The first $d$ values are bounded by $`\eta<1`$, hence $t\ne0\bmod p$.

Take $`w_j(i)=\ell(\alpha^{i+j})`$ for $`0\le j<d`$. A dependence, since the first $d$ columns of the power basis span the field, would give a singular matrix $`(\ell(\alpha^{i+j}))_{0\le i,j<d}`$. The matrix is rational because $\ell$ is integral on $I$. A nonzero rational kernel vector would give a nonzero element of the field whose products with all basis elements are killed by $\ell$. This contradicts invertibility of multiplication by that element. The columns therefore give (8), at the full width $m$.

By (7) we have $\eta\le 4e^{1.3} d n\delta$. In particular $`\eta<1`$ and $d\eta/2\le n^4\delta$ for large $n$. This proves the sharpened upper bound of (2). When $\delta>n^{-10}$ even the trivial radius $1/2$ suffices.

## Extra positions and a unique choice of lift

For the polynomial $P$ of (7), an integral relation $U(x)=0\bmod p$ with coefficient one-norm less than $1/(3n^4\delta)$ on $m$ sites must vanish throughout the tower. Indeed if it vanishes modulo $p^{a-1}$ and not modulo $p^a$ at the next lift, the phase $`tU(y_a)/p^a`$ can be made to have distance at least $1/3$ from the integers by prescribing $t\bmod p$. The small representative in (8) gives a contradiction.

In fact for binary comparisons the original window can be extended to

~~~math
                 m+\left\lfloor\frac{rB}{2H}\right\rfloor .          \tag{9}
~~~

The [degree bound](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution), (7) and $rB\le3L$ make this width $O(n\ln^3 n)$. If $U(\alpha)\ne0$ for a signed difference in (9), its log absolute norm is at most

~~~math
          mH+rB/2+d(\ln n+3\ln\ln n+O(1))\lt L
~~~

by the first inequality of (7) and $B\ge10\ln n$. A collision modulo $p$ is therefore impossible unless $P$ divides $U$.

### A short certificate for the unique tower

In fact throughout $\delta\le n^{-10}$ there is an integer polynomial $S$ such that

~~~math
        \deg S<2d,\qquad \|S\|_1\ll d^{3/2},\qquad
         S(x)=0,\quad S'(x)\ne0\quad\bmod p,\qquad P\mid S.          \tag{10}
~~~

In particular its digit corrections alone determine the tower. These coefficients are allowed to be integers.

To see this take the rank-$`d`$ lattice of integral multiples of $P$ of degree below $2d$. Its log covolume is at most $2dH+(d/2)\ln(2d)$ by [Vandermonde and the complementary minors](a-common-grid-in-the-differences-at-the-quadratic-width.md#a-short-multiplier-between-two-relation-lattices). Explicitly the orthogonal row lattice of the remainders on $2d$ sites has the same covolume. Its initial $d$ columns are the identity. Passing to evaluation rows multiplies the covolume by the absolute Vandermonde determinant, at least one, and Hadamard on these rows gives the bound. Minkowski in dimension $d$ now gives a nonzero multiple $S$ of Euclidean norm $O(d)$, giving (10)'s size bound. Its degree prevents divisibility by $P^2$, so $S'(\alpha)\ne0$. Its log absolute norm is at most

~~~math
          2dH+d\ln(2d\|S\|_1)\le \tfrac52 d\ln d+O(d)\lt L
~~~

since $`d<h\le3L/(10\ln n)`$. Thus $S'(x)$ cannot vanish.

Fix $a\ge2$ and a competing lift $z$ of $`y_{a-1}`$ different from $`y_a`$. For any radius $\tau$ the number of classes $s\bmod p^{a-1}$ with even one extension $t$ satisfying $`D_{p^a}(t,z)\le\tau`$ is at most

~~~math
               \boxed{p^{a-1}\big(2\tau\|S\|_1+1/p\big).}            \tag{11}
~~~

Indeed $S(z)\equiv cp^{a-1}\bmod p^a$ with $c\ne0\bmod p$ by simplicity. The extension would force $`\|sc/p\|\le\tau\|S\|_1`$ by its first $2d$ phases. Counting the possibilities modulo $p$ proves (11).

Thus the selected tower has all classes at radius $n^4\delta$, while at the first deviation even radius $n^{-6}$ permits only an $O(n^{-9/2})$ fraction of the classes. This proves uniqueness at the polynomial threshold itself.

## Uniformity in the length parameter

For $4\le C\le n$ the bound (7) gives

~~~math
              B/L\le E(C)+O(\ln n/n)
~~~

when $\delta\le n^{-10}$. Otherwise $B/L\ll\ln n/n$ directly. By (2) the upper bound holds with each choice of radius.

For the opposite inequality suppose $E(C)>K\ln n/n$ for a sufficiently large absolute $K$. Take a maximizing unit $\alpha$. Then

~~~math
            d<\frac n{K\ln n},\qquad H<1/C,\qquad
                    C H=1-d E(C).
~~~

There exists an $n$-bit prime with an eligible reduction of $\alpha$. We record the uniformity in this use of the [prime realization estimate](one-prescribed-width-for-the-tauberian-rank-test.md#realizing-a-competitor-at-many-primes).

Take the field $\mathbb Q(\alpha)$ itself and $X=2^n$. Its discriminant $\Delta$ satisfies $`\ln(|\Delta|d^d)\ll d\ln(2d)\ll n/K`$. Apply [Thorner and Zaman, Theorem 1.1 and (1.4)](https://arxiv.org/pdf/1803.02823#page=2) to the identity extension of this field. For sufficiently large fixed $K$ the relative errors at $X$ and $X/2$ are below $1/20$ by the two exponential terms in their estimate. The main term at $X/2$ is at most $2^{-1/2}$ times the one at $X$ for large $X$. Indeed in the exceptional-zero case it has the form $`\int_\beta^1 X^s\,ds/s`$ at $X$, with $\beta>1/2$. The usual logarithmic integral case follows by its asymptotic. Even in the exceptional case the main term at $X$ is $\gg X\min(1/\ln X,1-\beta)$, hence exceeds $X^{9/10}$ by (1.4) after increasing $K$. There are at most $d\sqrt X$ prime ideals of higher residue degree in the interval, and each rational prime gives at most $d$ degree-one ideals. Excluding orders up to $X^{1/3}$ costs at most $O(d X^{1/3}+H X^{2/3})$ rational primes by the product of the norms of $\alpha^i-1$ through that bound. An eligible prime remains.

Its residue root is simple by the same discriminant bound. At $m=\lceil C L\rceil$ the construction of (8) gives

~~~math
            \eta\le 4d e^{2H}p^{-E(C)},\qquad
            b(p,x)\le\eta,\qquad R_\infty(p,x)\le d\eta/2 .
~~~

Here $`\eta<1`$ by the hypothesis on $K$. This proves (4) on $4\le C\le n$, since the required lower bound is trivial when $E(C)\le K\ln n/n$. For $C>n$ use monotonicity and $E(n)\le1/n$ for large $n$. Indeed degrees at most $n$ give zero there by the degree bound, and larger degrees contribute at most $1/n$. This finishes the proof of Theorem 2.

The [fixed-unit criterion](counting-zeros-of-a-polynomial-of-two-row-ratios.md#a-zero-count-with-an-integer-limit) says uniform growth is equivalent to a positive infimum of $H$. In that case $E(C)=0$ for some finite $C$, so (4) gives $R(p,x)\ge n^{-O(1)}$ and (3) follows. Under failure $E(C)>0$ for every fixed $C$. Use the same fixed maximizing unit at each bit length. The prime ideal argument now gives a positive proportion of the primes at every sufficiently large length, since the field and any exceptional zero are fixed. At these primes (8) gives $`R_\infty(p,x)\le p^{-E(C)/2}`$ for large $n$. This proves the stated converse to (3).

## How many choices follow each digit

The preceding construction gives branching as well as existence. Use the $d$ columns from (8). Starting at a representative of radius $d\eta/2$ in any frequency class at any step, change it by any combination of those columns with integral coefficients of modulus at most $J$. All choices belong to the same class and have radius at most $(J+1/2)d\eta$. If $`2Jd\eta<1`$, they give

~~~math
                            (2J+1)^d
~~~

different extensions. Indeed a coincidence would make the difference of two column combinations integral, of norm strictly less than one, hence zero, contrary to real independence.

For example, under failure fix $C\ge4$ and $`0<\kappa<1`$. Choose a fixed unit with $`CH<\kappa/2`$. On the positive fraction of primes obtained from this unit, $`\eta\ll_d p^{-(1-\kappa/2)/d}`$. Take $J=\lfloor p^{(1-\kappa)/d}\rfloor$. For sufficiently large $p$, **above every previously given frequency at every digit** there are at least $p^{1-\kappa}$ extensions with radius at most $p^{-\kappa/(3d)}$ at the new digit. The same tower of multipliers works throughout.

This gives a test on counts alone. In (3) it suffices to find, for every eligible input and lift, one class with **fewer than $p^{1-\kappa}$** representatives of radius below $e^{-\sqrt n}$. The full implication follows since (3) would give zero such representatives, whereas the failure construction supplies at least $p^{1-\kappa}$. The estimate is proved here only with a length parameter allowed to increase. For example $C=(\ln n)^4$ suffices at all large $n$ by (4) and the degree bound applied through degree $n$. Proving it for one fixed $C$ remains open.

## The ordinary binary counts at all competing lifts

At the radius in (3) there is a stronger conclusion about **the actual binary words**. Fix $C\ge128$ and suppose

~~~math
                         b(p,x)\le e^{-\sqrt n}.
~~~

Then $d=O(\sqrt n)$ by the rank bound and $H\le1/C$ by (7). For all sufficiently large $n$, precisely **one** lift of $x$ modulo $p^2$ preserves the original binary partition at length $m$. Every other lift $z$ satisfies

~~~math
 \boxed{\begin{aligned}
      \ln|A_m(x;p)| &=mH+O(d\ln m),
      \\ \ln|A_m(z;p^2)|&=2mH+O(d\ln m).
 \end{aligned}}                                                      \tag{12}
~~~

Here $`A_l(z;M)`$ consists of the ordinary sums of the first $l$ powers modulo $M$. Thus at the other $p-1$ lifts the log count increases by a factor $2+o(1)$, uniformly. All those lifts have the **same partition as one another**. A single pair of words of length $O(\sqrt n(\ln n)^4)$ already distinguishes the exceptional lift from every other lift.

More generally take any lift $z$ modulo $p^a$ and define

~~~math
        b_0=\max\{i\le a:z\equiv y_i\bmod p^i\},
            \qquad j=\lceil a/b_0\rceil .
~~~

At **every depth** equality at $z$ modulo $p^a$ is exactly equality of the two word polynomials modulo $P^j$ over the integers. For $jH\le1/50$ the log count is

~~~math
                    jmH+O(j^2 d\ln m).                              \tag{13}
~~~

For larger $j$ the log count is at least $\lfloor 1/(50H)\rfloor mH$, hence at least $m/100$. Once $j>(\ln m)/(2H)$, all $2^m$ words are distinct. These assertions are uniform in $a$.

Indeed $`v_p(P(z))`$ truncated at $a$ is $`b_0`$ by simplicity. If $P^j$ divides a difference $U$ the congruence follows. Otherwise write $U=P^i W$ with $`i<j`$ and $P\nmid W$. Since $`i b_0<a`$, a congruence would imply $W(x)=0\bmod p$. Define the Hasse derivative $U^{[i]}(T)$ by extracting the coefficient of $V^i$ from the expansion of $U(T+V)$. Then

~~~math
             U^{[i]}(x)=0\bmod p,\qquad
             U^{[i]}(\alpha)=P'(\alpha)^i W(\alpha)\ne0 .
~~~

For every possible multiplicity $i$ the log absolute norm of the latter is at most

~~~math
                  mH+(i+1)d\ln m\lt L .
~~~

Indeed Jensen and Parseval give $iH\le\ln M(U)\le(\ln m)/2$ for any nonzero signed difference divisible by $P^i$. Since $1/H\ll(\ln n)^3$ by the degree bound, we have $i\ll(\ln n)^4$ and $(i+1)\ln m=o(B)$ with $B\ge\sqrt n$. Thus (7) gives the strict inequality, impossible by divisibility by $p$. The same multiplicity bound proves complete injectivity beyond the stated threshold.

The [contracting volume bound for powers of a polynomial](../2026-12-21/an-exact-abel-bound-for-scalar-weighted-subset-sums.md#counting-prefixes-by-volume-with-an-endpoint-gain) gives the lower bound at powers through $\lfloor1/(50H)\rfloor$. For larger powers use monotonicity of the log count. For the upper bound, the Hasse derivative readings of orders $0,\ldots,j-1$ at $\alpha$ determine the remainder. At each order $i$ the embedding radii are at most $`m^{i+1}\max(1,|\sigma\alpha|)^m`$. Packing by the nonzero integer norm of a difference gives log count at most $mH+O((i+1)d\ln m)$ for that order. Sum over $i$. The relative error in (13) tends uniformly to zero since $j/H\ll(\ln n)^6$ and $d=O(\sqrt n)$.

Finally take $l=\lceil K d\ln(2d)/H\rceil$ for a sufficiently large absolute $K$. This is $O(\sqrt n(\ln n)^4)=o(m)$. At this length the log count modulo $P^2$ is at least $2lH$, while that modulo $P$ is at most $`lH+d\ln(8l)<2lH`$ by norm packing and the degree bound. Some binary difference is divisible by $P$ and not $P^2$. By the partition result at width $m$, padding with zeros, it separates at every competing lift. Its derivative at $x$ is nonzero, so it identifies $`y_2`$ by one linear congruence. Its simple root also determines every later $`y_a`$.

Likewise, for each $`1\le i<\lfloor1/(50H)\rfloor`$ some pair of length at most $\lceil K d\ln(2d)/H^3\rceil=o(n^{2/3})$ has difference divisible by $P^i$ but not $P^{i+1}$. Compare the lower bound at power $i+1$ with the upper bound at power $i$ at this shorter length, taking $K$ sufficiently large to absorb $O(i^2d\ln l)$ in $lH$ with $l$ now the new length. The valuation of that difference at every lift, truncated at $a$, is $`\min(a,i b_0)`$ by the same derivative argument.

### The remaining test on one specified lift

Fix the **initial** length $m=\lceil128\ln p\rceil$, and retain only $x$ having $b(p,x)\le e^{-\sqrt n}$ at this length. Find any two distinct words at length at most $\lfloor n^{2/3}\rfloor$ whose difference $U$ satisfies $U(x)=0$ and $U'(x)\ne0$ modulo $p$. By the preceding proof such a pair exists for all large $n$. For any integer representative $`x_0`$ put

~~~math
                y=x_0+p t,\qquad
           t\equiv-\frac{U(x_0)}p\,U'(x)^{-1}\pmod p.
~~~

This gives the same $y\bmod p^2$ for every choice of the pair. It remains to prove that at some absolute integer $K$,

~~~math
                   |A_{Kn}(y;p^2)|>|A_{Kn}(x;p)|                   \tag{14}
~~~

for these specified lifts. It suffices on a fraction tending to one of the primes along an unbounded sequence of bit lengths.

Indeed under uniform growth even the [unrestricted assertion](one-binary-polynomial-constant-on-the-lifts-of-a-residue.md#one-new-value-suffices) holds. If growth fails, fix $K$ and use a fixed unit with $`H<\min(1/256,(\ln2)/(4K))`$. Its reductions at a positive fraction of the primes have $b(p,x)\le e^{-\sqrt n}$ at the initial length by the construction of (8). At its simple lift every collision through both the initial length and $Kn$ lifts by the elementary norm bound $`lH+d\ln l<L`$ at each of these lengths. Thus this lift must be the specified one by uniqueness at the initial length, and (14) fails. This proves the equivalence. Formula (12) settles every competing lift at the retained inputs. The fixed $K$ for (14) remains open.

## A single prime, multiplier and lift per bit length

There is a quantitative version requiring (14) at only **one** input per bit length. The input is chosen before testing the long words. Use the following rules for large $n$.

1. Put $r=\lfloor(\ln\ln n)/2\rfloor$, $w=r^3$. Use the least $n$-bit prime at which every monic signed polynomial of degree at most $r$ splits into linear factors, with multiplicities allowed, and all its nonzero roots have order either at most $2r^2$ or greater than $p^{1/3}$. Signed coefficients are in $`\{-1,0,1\}`$.
2. Among the roots $x$ of order greater than $p^{1/3}$ **simple in at least one** of those polynomials, take one minimizing $`|A_w(x;p)|`$, with ties settled by least positive representative. Require $`|A_w(x;p)|^{1000}\le2^w`$. If the list is empty or the minimum fails the requirement, put $`\tau_n=0`$.
3. Otherwise use a polynomial $U$ witnessing simplicity to compute $y\bmod p^2$ by the correction preceding (14). Put $`\tau_n`$ equal to the first length $l$ with $`|A_l(y;p^2)|>|A_l(x;p)|`$. This is independent of the witnessing polynomial. The search can be stopped at $n^2$ for all sufficiently large $n$.

For **every integer $K\ge2000$** one has the exact equivalence

~~~math
 \boxed{\quad
    \tau_n\le Kn\ \text{for infinitely many }n
       \quad\Longleftrightarrow\quad
    \inf_\alpha H(\alpha)\ge\frac{\ln2}{K}.
        \quad}                                                       \tag{15}
~~~

In the affirmative case the inequality for $`\tau_n`$ holds at all large $n$. Thus the equality case is included. The cutoff $K\ge2000$ is used only to make the short-count requirement harmless for the converse.

For the proof, the [prime selection argument](the-full-binary-row-at-one-prime-for-every-collision-test.md#one-prescribed-prime-at-each-bit-length) supplies $2^n\exp(-n^{o(1)})$ candidate primes before the order test, since at most $n^{o(1)}$ degree-one prime ideals lie above each rational prime. There are at most $r3^{r+1}$ complex roots in the list. A torsion root has order at most $2r^2$. For each nonzero nontorsion root the log product of the absolute norms of its powers minus one through exponent $2^{n/3}$ is $O(r2^{n/3}+2^{2n/3}\ln(2r))$, since its log measure is at most $\tfrac12\ln(r+1)$. Discarding all prime divisors of these products leaves a candidate and ensures high order for every reduction of every nontorsion root there. For the **least** passing prime, the order test alone excludes intermediate orders. Low orders for a nontorsion root are impossible at any prime in the interval by the same norm bound through $2r^2$ alone.

Let $`H_r`$ be the minimum log measure of a nontorsion unit which is a simple root of a monic signed polynomial of degree at most $r$, with value infinity for an empty list. At the chosen prime each tested $x$ corresponds to a unique monic irreducible factor $P$ over the integers, with a root $\alpha$ of degree $d\le r$. Indeed two distinct factors sharing the residue root would have a nonzero resultant divisible by $p$. Such resultants have log absolute value $O(r^2)$ since every complex root has modulus at most two. Discriminants of individual factors satisfy the same bound and are nonzero. This also transfers simplicity, and shows that every witness for $x$ gives the lift solving $P(y)=0\bmod p^2$. All units in the minimum occur by splitting and the order argument.

Every binary comparison through width $w$ agrees in characteristic zero and at the prime, since $`wH+d\ln w<\ln p`$ for all these units. For a passing minimum the [rate bounds](the-abel-test-from-the-first-collision-in-one-ordinary-binary-row.md#a-rate-with-a-uniform-finite-error) force $H\le(\ln2)/1000$, and give

~~~math
                   H_r\le H\le H_r+O(\ln(2r)/r^2).
~~~

For the upper bound compare with a unit attaining $`H_r`$, using norm packing there. Conversely if $`H_r\le(\ln2)/2000`$, that comparison alone ensures the list passes for large $n$.

For a passing input we have a two-sided estimate with an exact upper endpoint,

~~~math
          \ln p-d\ln \tau_n\le \tau_n H,\qquad
                 \tau_n\le\lfloor(\ln p)/H\rfloor+1 .                \tag{16}
~~~

Indeed the upper endpoint $l$ is below $n^2$ by the degree bound. At least $e^{lH}>p$ different algebraic readings occur there by contracting volume. Some two distinct ones agree at $x$. Their nonzero difference has log absolute norm at most $`lH+d\ln l<2\ln p`$, so cannot vanish at $y$ modulo $p^2$. For the reverse estimate, a difference at the first split must have nonzero algebraic value of absolute norm at least $p$. This proves (16). In particular whenever the list passes,

~~~math
          \frac{\tau_n}{\ln p}
             =\frac1{H_r}+O\left(\frac{\ln^7(2r)}{r^2}\right).       \tag{17}
~~~

Use $`1/H_r\ll(\ln(2r))^3`$ and $r\ln n/H=o(n/r^2)$.

Now if the infimum is at least $(\ln2)/K$, then $`\ln p<n\ln2`$ gives $\lfloor(\ln p)/H\rfloor+1\le Kn$ even at equality. Otherwise fix a unit $\alpha$ with $`H'=H(\alpha)<(\ln2)/K`$. This unit is a simple root of a signed polynomial of some finite degree. Indeed at sufficiently large $l$ the count modulo the square of its minimal polynomial is at least $e^{2lH'}$ and the count modulo the polynomial is at most $e^{lH'}(8l)^{\deg\alpha}$, exactly as in the short-pair argument. Thus eventually $`H_r\le H'`$, the list passes, and (17) gives $`\tau_n>Kn`$ at all large $n$. This proves (15).

Unconditionally $`\tau_n\ll n(\ln(2r)/\ln\ln(5r))^3`$ by (16) and the degree bound. Here $r$ grows very slowly, but still grows without bound. No fixed $K$ in (15) has been proved to work.

### Allowing the prime to depend on the short counts

One can test much larger signed degrees by allowing a search over primes at the short stage. Put

~~~math
         r=\left\lfloor\frac{n}{(\ln n)^{10}}\right\rfloor,
            \qquad w=\left\lfloor\frac{n}{\ln n}\right\rfloor .
~~~

Minimize $`|A_w(x;p)|`$ over pairs consisting of an $n$-bit prime and a root of order greater than $p^{1/3}$ simple in some monic signed polynomial of degree at most $r$. Break ties by the least pair in lexicographic order. Keep the same short-count requirement and default. Again only one lift is tested on the long words. Equations (15) and (16) still hold, and on passing inputs

~~~math
              \frac{\tau_n}{\ln p}
                      =\frac1{H_r}+O\big((\ln n)^{-2}\big).
~~~

Indeed every irreducible factor $P$ in the list has $H\le\tfrac12\ln(r+1)$. For each such $P$ and each product $F=PQ$ of two distinct such factors, log absolute discriminants are $O(r\ln(2r))=o(n)$ by Hadamard on the Vandermonde matrix, since $\ln M(F)\le\ln(r+1)$. The discriminant product formula gives the same bound on log absolute resultants. This proves uniqueness and simplicity as above. Every nontorsion factor occurs at some eligible prime by the [prime realization argument](#uniformity-in-the-length-parameter). Its discriminant satisfies $`\ln(|\Delta|d^d)=o(n)`$ and the excluded order count is still $O(r2^{n/3}+2^{2n/3}\ln(2r))$.

Now $`wH+d\ln w\le(1/2+o(1))n<\ln p`$ at every candidate. Norm packing gives $`0\le H-H_r\ll r\ln(8w)/w\ll(\ln n)^{-8}`$ on passing inputs. In (16) the norm error $d\ln l$ is still $o(n)$ for $l\le n^2$. Thus the reciprocal error from changing $H$ to $`H_r`$ is $O((\ln n)^{-8}(\ln n)^6)$, while the rounding and norm errors contribute $O((\ln n)^{-6})$. This proves the estimate and the same proof of (15) applies.
