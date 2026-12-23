# One residue class of binary sums and an alphabet for every number of blocks

## The finite addition problem

For a prime $p$ of $n^3$ bits and $x$ of order at least $n^3$ in $`\mathbb F_p^\times`$, write

~~~math
   A_j=\sum_{i=0}^{j-1}\{0,x^i\},\qquad A=A_n,\qquad S_j=\ln|A_j|.
~~~

A single test uses the maximum size of a fiber

~~~math
               U_q=\max_z\#\{(a,b)\in A^2:a+qb=z\}.
~~~

It counts distinct pairs of residues, without multiplicity from words. In this note $q$ is an ordinary positive integer.

**Theorem.** If uniform exponential growth at the original bit length fails, then for **every** fixed $`0<\tau<\ln 2`$ there are arbitrarily large $n$ and inputs as above with

~~~math
 \boxed{\begin{aligned}
        S_j&>\tau j\quad (1\le j\lt n),\qquad
               \tau(n-1)\lt S_n\le \tau n,
        \\ \max_{2n\le q\le 2^{n}} \ln U_q&=o(n).
 \end{aligned}}                                                       \tag{1}
~~~

The same sequence works with the lower cutoff replaced by $`\lceil\sqrt n\,f(n)\rceil`$ for **any** $f(n)\to\infty$ for which the interval is nonempty. There are at least $2^{n^3-O(n\ln n)}$ primes at each selected $n$ with these properties.

Consequently it suffices to prove, for just one fixed $\tau$, that at every sufficiently large first crossing in (1) there is some $2n\le q\le 2^n$ for which $`U_q\ge e^{c n}`$, for any fixed $c>0$. This one-width condition can be too strong. The [interval test](#one-success-in-an-interval-is-necessary-and-sufficient) below avoids that problem and uses only the slope twice the tested width. A sufficient upper bound would be $`|A+q\cdot A|\le |A|^{2-\epsilon}`$, for fixed $\epsilon>0$, where $`q\cdot A=\{qa:a\in A\}`$. Indeed the largest fiber has size at least $`|A|^2/|A+q\cdot A|`$.

The proof gives a positive construction from a single large fiber. It also gives an exact alternative test using residue classes of integer polynomials.

## An alphabet that concatenates without collisions

Let $\alpha$ be any algebraic unit, $P$ its monic minimal polynomial, $d=\deg P$, $O=\mathbb Z[\alpha]$, and $H=\ln M(P)$ its log Mahler measure. Use $`\mathcal A_n`$ for the binary sums evaluated at $\alpha$. For $q\ge2$ put

~~~math
    B_q(n)=\max_{v\in O}\#\big(\mathcal A_n\cap(v+qO)\big).
~~~

Congruence is measured in the power basis of $O$. Thus one can calculate the classes by ordinary polynomial remaindering modulo $P$ and then reducing the $d$ integer coordinates modulo $q$.

Let $q>1/(2^{1/n}-1)$, in particular $q=2n$ works. Take $T$ to be **any** subset of one class in the definition of $`B_q(n)`$. For any $k\ge1$ and positions $`0\le h_1<\cdots<h_k`$ with successive gaps at least $n$,

~~~math
       \boxed{\displaystyle
                (u_1,\ldots,u_k)\longmapsto
                        \sum_{j=1}^k\alpha^{h_j}u_j
                  \quad\text{is injective on }T^k.}                    \tag{2}
~~~

One can even take a different class at each position. If $a+qb=z$ with $`a,b\in\mathcal A_n`$, the possible **first** entries form such an alphabet, with as many elements as pairs in the fiber.

For the proof take the last different block of two colliding tuples and call its difference $u\ne0$. Then $u\in qO$. At an embedding with $`\rho=|\sigma\alpha|\le1`$ the current block gives $`|\sigma u|\le n`$. For $\rho>1$ use both the current block and all the earlier blocks after shifting the current one to position zero. All coefficients in the earlier expression lie in $`\{0,1,-1\}`$ and use **distinct negative positions**. Thus

~~~math
     |\sigma u|\le
      \min\left(\sum_{l=0}^{n-1}\rho^l,\ \sum_{l\ge1}\rho^{-l}\right)
       \le \frac1{2^{1/n}-1}.
~~~

The increasing and decreasing bounds intersect at $2^{1/n}$. The bound there is at least $n$. Now $u/q$ is a nonzero algebraic integer of absolute value less than one at every embedding. This contradicts integrality of its norm.

For completeness, norm packing gives

~~~math
             \ln|\mathcal A_m|\le mH+d\ln(1+2m).                      \tag{3}
~~~

Indeed at each embedding the absolute value of a reading is at most $`m\max(1,|\sigma\alpha|^m)`$. Around each reading in the real embedding space take a product of open intervals and complex disks of radius $1/2$. The translates are disjoint by the norm applied to a difference. The ratio of bounding volumes gives (3), counting both members of a complex conjugate pair. Taking $`h_j=(j-1)n`$ in (2) and letting $k\to\infty$ in (3) proves

~~~math
       \boxed{\displaystyle
        \ln\max_z\#\{(a,b)\in\mathcal A_n^2:a+qb=z\}
                  \le \ln B_q(n)\le nH .}                            \tag{4}
~~~

Here and below the set in a fiber is a set of ordered pairs.

## The converse estimate and a repeated alphabet

Suppose $`0<H\le\ln(49/48)`$. The [binary lower bound by triangular rounding](equal-steps-in-the-ordinary-counts-at-one-prime.md#a-fixed-number-of-copies) gives $`\ln|\mathcal A_n|\ge nH`$. For $q=2n$ we obtain

~~~math
 \begin{aligned}
  nH-d\ln(1+2n(1+2n))
   &\le 2\ln|\mathcal A_n|-\ln|\mathcal A_n+2n\cdot\mathcal A_n|
   \\ &\le \ln\max_z\#\{(a,b)\in\mathcal A_n^2:a+2nb=z\}
       \le\ln B_{2n}(n)\le nH .
 \end{aligned} \tag{5}
~~~

The first line uses the packing proof of (3) with digits up to $1+2n$, and the second uses the average fiber size. Also $`\ln B_{2n}(n)\ge nH-d\ln(2n)`$ simply by the number of residue classes. Dividing by $n$, each of the three intervening quantities has supremum and limit equal to $H$ for each fixed unit in this range. In particular a positive certificate from **any one width** is valid for the infinite sequence. The lower bounds still lose a degree term.

There is a consequence at the original width in characteristic zero. Let $q>1/(2^{1/n}-1)$ be an integer and let $L$ be the number of occupied residue classes of $`\mathcal A_n`$ modulo $qO$. For $k\ge1$,

~~~math
  \ln\left|\sum_{j=0}^{k-1}q^j\cdot\mathcal A_n\right|
    \ge \ln|\mathcal A_n|+(k-1)\ln L
    \ge k\ln|\mathcal A_n|-(k-1)nH .                                 \tag{6}
~~~

Use one representative per class in all but the last digit, and allow any last digit. Reduction modulo $qO$ recovers the first representative. Subtraction and division by $q$ then allow the same argument for the next digit. For the second inequality use (4). The two uses of an alphabet are complementary. One class gives independent blocks in powers of $\alpha$, and representatives of distinct classes give independent digits in powers of $q$.

## A square root cutoff

There is an absolute $C$ such that for every integer $q\ge\sqrt n$ with $q\ge2$,

~~~math
 \boxed{\displaystyle
      \ln B_q(n)\le nH+E(n,q),\qquad
      E(n,q)= C\frac{n^2}{q^2}\ln(2+q^2/n).}                         \tag{7}
~~~

One may take $E(n,q)=0$ for $q>1/(2^{1/n}-1)$ by (4). In particular $q/\sqrt n\to\infty$ gives $E(n,q)=o(n)$ uniformly in the unit.

Choose a representing polynomial $f$ of degree less than $n$ and with binary coefficients for each element in one class. On the $16n$-th roots of unity, divide each real and imaginary part of $f$ by $q/32$ and truncate toward zero to get an integer label vector. By the orthogonality of the characters of the cycle of order $16n$, the squared Euclidean norm of this vector is at most $16\cdot32^2 n^2/q^2$. Its one-norm is at most the same number by integrality. Therefore there are at most

~~~math
                 \binom{64n+h}{h},\qquad
                 h=\lfloor 16\cdot32^2 n^2/q^2\rfloor
~~~

labels, by encoding positive and negative parts separately. The log of this number is at most $E(n,q)$ with a suitable constant, by $\binom{u+h}{h}\le (\exp(1)(1+u/h))^h$ for $h\ge1$.

If two representatives have the same label, their difference $g$ has modulus less than $`\sqrt2\,q/16`$ at every grid point, since each real coordinate changes by less than $q/16$, including in the bin containing zero. Put $`M=\max_{|z|=1}|g(z)|`$. The maximum modulus principle applied also to the reversed polynomial gives $`|g(z)|\le M\max(1,|z|^{n-1})`$. Cauchy's derivative estimate on circles of radius $1/n$ centered on the unit circle bounds $`|g'|`$ there by $\exp(1)nM$. The nearest grid point has angular distance at most $\pi/(16n)$, so $`M<\sqrt2\,q/(16-\exp(1)\pi)<q/4`$.

We can now concatenate all the letters of one label as in (2). For $\rho\le1$ a last different block gives $`|\sigma u|\le q/4`$. For $\rho>1$ use the last block and then the preceding blocks separately to get

~~~math
      |\sigma u|\le\frac q4
            \min\left(\rho^n,\frac{\rho^n}{\rho^n-1}\right)\le q/2 .
~~~

Indeed preceding blocks have starting positions at distances at least $n,2n,\ldots$ and each difference has the same circle bound. As $u/q\in O$, the same contradiction proves injectivity. Each label therefore has at most $e^{nH}$ elements. This proves (7).

## Two different ways of placing the same blocks in the prime cycle

Take the prime and order in (1), with $n$ sufficiently large. Suppose only that $`|A|<2^n`$. Fix an integer $2n\le q\le 2^n$. For every $2\le k\le n$ put

~~~math
 \begin{aligned}
     X_k&=\sum_{j=0}^{k-1} x^{jn}\cdot A=A_{kn},\qquad
     Y_k(q)=\sum_{j=0}^{k-1} q^j\cdot A,
     \\ M_k(q)&=\max_z\#\left\{(a_0,\ldots,a_{k-1})\in A^k:
                              \sum_{j=0}^{k-1}q^j a_j=z\right\}.
 \end{aligned}
~~~

Then the following statements use only finite sums in this one prime cycle,

~~~math
 \boxed{\begin{aligned}
            U_q^k&\le |X_k|,
            \\ M_k(q)&\le |X_{k-1}|,\qquad
            |Y_k(q)|\,|X_{k-1}|\ge |A|^k .
 \end{aligned}}                                                       \tag{8}
~~~

Here $`X_1=A`$. More precisely any fiber of $a+qb$ gives an alphabet of first entries with exact decoding on all $k$ consecutive blocks of $`X_k`$.

Indeed take a nonzero difference polynomial witnessing a collision on $A$. Strip any initial zeros and change its sign if needed to be monic. Choose a monic irreducible factor $P$ vanishing at $x$ modulo $p$. It has unit constant coefficient and degree $`d<n`$. At a root $\alpha$ of $P$, we have $H\le(\ln n)/2$ by Jensen and Parseval on the original difference polynomial. For any nonzero evaluation of an integer polynomial $g$,

~~~math
             \ln|N_{\mathbb Q(\alpha)/\mathbb Q} g(\alpha)|
                        \le (\deg g)H+d\ln\|g\|_1.
~~~

If $g(x)=0$, the norm is divisible by $p$. For a difference at $`X_k`$ the bound is at most $n^2H+d\ln(n^2)$. For a difference at $`Y_k(q)`$ it is at most $nH+d\ln(nk)+d(k-1)n\ln2$. Both are less than $\ln p$ for large $n$, even at $k=n$, since $`d<n`$. The binary and both block partitions therefore agree with those at $\alpha$.

For the first line of (8) apply (2). For the second, in a fiber of the $q$-power sum at $\alpha$, the first digit is determined modulo $qO$, giving at most $`B_q(n)`$ choices. Once that digit is fixed, divide the remainder by $q$ and repeat. The final digit is determined. Hence $`M_k(q)\le B_q(n)^{k-1}`$, and (2) bounds the latter by $`|X_{k-1}|`$. Counting the input tuples proves the product inequality.

For $\sqrt n\le q\le2^n$, $q\ge2$, the same assertions hold with an extra factor $\exp(kE(n,q))$ multiplying the right side of the first inequality and a factor $\exp((k-1)E(n,q))$ multiplying $`|X_{k-1}|`$ in the other two. Indeed each residue class splits into at most $\exp(E(n,q))$ labels satisfying (2).

## A first crossing at any prescribed positive rate

We prove (1). Under failure of uniform growth the [unit criterion](two-nearly-smallest-ordinary-readings-in-one-prime-cycle.md#the-minimum-over-units) supplies nontorsion algebraic units with $H\to0$. Their degrees tend to infinity by the coefficient bounds at fixed degree and bounded measure. For each such unit take the first $n$ with $`\ln|\mathcal A_n|\le\tau n`$. This exists by (3) once $`H<\tau`$, and $n>d$ by independence of the first $d$ powers. Thus $n\to\infty$, and monotonicity gives the first line of (1).

Apply the [degree-one prime estimate](one-prescribed-width-for-the-tauberian-rank-test.md#realizing-a-competitor-at-many-primes) with $X=2^{n^3}$ and field $\mathbb Q(\sqrt\alpha)$. Its degree is at most $2n$, and the log discriminant bound there is $O(n\ln n)$. Thus the same estimate gives $2^{n^3-O(n\ln n)}$ distinct primes in $(X/2,X)$ with a reduction into the prime field. In detail the two ratios required there tend to infinity since $\ln X=n^3\ln2$. To discard orders below $n^3$ we exclude divisors of the norms of $\alpha^j-1$ for $`1\le j<n^3`$, of total log cost $O(dn^3+H n^6)$. This leaves the stated prime count. All binary and mixed partitions transfer by the norm check for (8). Now (4) and (7) give the second line of (1), including the smaller cutoff.

In fact the same inputs satisfy simultaneously for all $\lceil\ln^2 n\rceil\le k\le n$ and $q$ in either range,

~~~math
 \boxed{\displaystyle
   \frac{\ln |X_k|}{kn}=o(1),\qquad
   \frac{\ln M_k(q)}{kn}=o(1),\qquad
   \frac{\ln|Y_k(q)|}{kn}=\tau+o(1).}                                \tag{9}
~~~

For the first use (3), since $`d<n`$ and $\ln(kn)/k=o(1)$. The others follow from (8) with its error term and $`|Y_k(q)|\le |A|^k`$. These assertions concern the very same $k$ blocks and the same starting support. There is no average over the dilates.

Thus at a first crossing of a fixed positive rate, finding **one** integer $q$ in the indicated range for which some fiber on two blocks has positive exponential size would suffice, uniformly over the inputs. One can also exhibit a fixed fractional deficit in $`\ln|Y_k(q)|`$ relative to $`k\ln|A|`$ at even one allowed block count, which can depend on the input. Neither lower bound on repetition has been established.

## A smaller cutoff when the starting rate is small

Using only the embeddings actually present improves the loss at smaller $q$. Put $\ln^+ y=\max(0,\ln y)$. For $d\le n$ and **all** integers $q\ge2$, the splitting into alphabets satisfying (2) works with log number of labels at most

~~~math
 \boxed{\displaystyle
          E_d(n,q)=C d\left(1+\ln^+\frac{n}{q\sqrt d}\right).}       \tag{10}
~~~

Consequently (7) and the estimates with errors following (8) hold with $`E_d`$ in place of $E$. For (8) one can use any irreducible unit factor lifting the binary partition and the two block partitions.

Use the $d$ real coordinates consisting of the real embeddings and the real and imaginary parts at one embedding in each complex pair. Normalize both coordinates at each embedding by dividing by $`\max(1,|\sigma\alpha|^n)`$. The matrix on the $n$ digits now has every entry bounded by one in absolute value. Its image of the unit cube is a zonotope $Z$.

Partition the normalized space into half-open cubes of side $a=q/16$. The number meeting $Z$ is at most $`|Z+[-a,a]^d|/a^d`$ in volume, by disjoint interiors. This ratio is at most

~~~math
              \sum_{h=0}^d 2^{d-h}\binom dh\binom nh
                                  h^{h/2}a^{-h} .                    \tag{11}
~~~

Use one for the zeroth power at $h=0$. Indeed the volume of a zonotope is the sum of the absolute determinants of generator bases, by adding segments one at a time and taking orthogonal projections. Select $h$ digit columns and $d-h$ coordinate segments. Expansion in those coordinate columns leaves a minor bounded by $h^{h/2}$ by Hadamard's inequality. For $h\ge1$ the last three factors in (11) after $\binom dh$ are at most

~~~math
  \left(\frac{\exp(1)n}{a\sqrt d}\right)^h
                         \left(\frac d h\right)^{h/2}.
~~~

Since $h\ln(d/h)\le d/\exp(1)$, the log count is bounded by (10). In a fixed cube any difference $u$ satisfies $`|\sigma u|\le(q/4)\max(1,|\sigma\alpha|^n)`$. This suffices in the last-block proof of (7). A common residue class and cube therefore give the claimed alphabet.

In particular take nontorsion units with $H\to0$ and now take the first crossing of $\sqrt H$ instead of a fixed $\tau$. Write $`s=S_n/n`$ and $\ell=\ln(1/s)$ at that crossing. We have $s\sim\sqrt H$ and, by the [degree bound (1)](a-common-lift-through-the-saturation-width-from-two-ordinary-strides.md#a-degree-bound-and-an-exact-range-for-all-coefficients),

~~~math
                       d\ll s^{1/3} S_n/\ell .
~~~

For precision, the marked factor given by that result at our reduction is this very $P$. If it differed from $P$, their nonzero integral resultant would be divisible by $p$. Evaluating the second factor at the roots of the first bounds its log absolute value by $O(n^2)$, since each has coefficient one-norm at most $2^n e$ and log measure at most one. This is impossible at an $n^3$-bit prime.

Consequently (1) with error measured relative to $`S_n`$ holds in the following form,

~~~math
       \boxed{\displaystyle
         \max_{\substack{2\le q\le 2^n
                   \\ q\ge\sqrt n\exp(-s^{-1/3}\sqrt\ell)}}
              \frac{\ln U_q}{S_n}
                       \ll \frac{1}{\sqrt\ell}.}                      \tag{12}
~~~

Indeed $`nH/S_n=O(s)`$ and

~~~math
   E_d(n,q)\ll d\big(1+\ln(n/d)+s^{-1/3}\sqrt\ell\big)
                                          \ll S_n/\sqrt\ell
~~~

by monotonicity of $v(1+\ln(n/v))$ for $v\le n$. The same estimate bounds $`\ln M_k(q)/(k S_n)`$ for every $2\le k\le n$ by the residue argument. Thus a single fixed fractional loss in the exponent of a repeated sum of dilates, even with this smaller lower cutoff on $q$, would exclude the indicated failure sequence. The bound is conditional on the sequence, and gives no existence claim for it.

## One success in an interval is necessary and sufficient

Here is a test with both directions proved. Fix $\tau=(\ln2)/2$, so the first crossing is given by the integer comparisons

~~~math
               |A_j|^2>2^j\quad(1\le j\lt n),\qquad |A_n|^2\le2^n .
~~~

Keep the same $n^3$-bit prime and multiplier of order at least $n^3$. Write

~~~math
             V_m=\max_z\#\{(a,b)\in A_m^2:a+2mb=z\}
                     \qquad(n\le m\le n^2).
~~~

**Uniform exponential growth is equivalent to the existence of an absolute $c>0$ such that every sufficiently large first crossing has**

~~~math
              \boxed{\displaystyle
                       \max_{n\le m\le n^2}\frac{\ln V_m}{m}\ge c.}     \tag{13}
~~~

In fact when uniform growth holds, $m=n^2$ works. Another equivalent test is

~~~math
           \max_{n\le m\le n^2}
               \frac{2 S_m-\ln|A_m+2m\cdot A_m|}{m}\ge c             \tag{14}
~~~

with the same quantifiers, allowing a different $c$. A single successful width suffices in either test. The implication from (13) to growth still works when the slope can be chosen separately at any integer from $2m$ to $2^n$.

To prove this, use a monic irreducible factor lifting the crossing as in (8). It is nontorsion. Indeed a cyclotomic factor of order $b$ would give $b\ge n^3$, whereas $\varphi(b)\ge\sqrt{b/2}$ by the prime power formula, contradicting $`d<n`$. The log norm bound for all mixed tests in (13)–(14), even allowing the indicated choice of slope, is at most

~~~math
                   n^2 H+d\ln\big(n^2(1+2^n)\big)<\ln p
~~~

for large $n$, since initially $H\le(\ln n)/2$. Thus all tests agree with those on the unit. In particular (4) bounds the maximum in (13) by $H$, and the same holds for the enlarged list. Under failure, the first crossings in the proof of (1) have $H\to0$, ruling out (13).

Conversely, the [first sign prediction bound](how-many-powers-of-an-entropy-minimizer-can-still-be-slow.md#counting-the-powers-and-their-entropies) gives

~~~math
        2 S_m/m\ge 1-\exp(-2H)
~~~

at every tested length. Hence $`H\le-\frac12\ln(1-\ln2)<0.60`$ by the initial crossing. Over $0\le H\le0.60$ we have $1-\exp(-2H)-H\ge H/10$ by concavity and the two endpoint values. The same packing argument as in (5) now gives

~~~math
   \frac{2S_m-\ln|A_m+2m\cdot A_m|}{m}
           \ge H/10-\frac d m\ln(1+2m(1+2m)).
~~~

At $m=n^2$ the error is $O(\ln(n)/n)$. If uniform growth holds then all nontorsion units have $H$ bounded away from zero by the [unit criterion](two-nearly-smallest-ordinary-readings-in-one-prime-cycle.md#the-minimum-over-units). This proves (14), which implies (13) by averaging. The interval can also end at $\lceil n\ln(n)f(n)\rceil$ for any prescribed $f(n)\to\infty$ with this endpoint at most $n^2$. The same error then tends to zero.

### The sharp order of the interval

In fact the following is equivalent to uniform growth. There exist **two absolute constants** $C,c>0$ such that at all sufficiently large first crossings, at the **one** width

~~~math
                     m=\lceil C n\ln n\rceil
~~~

the left side of (14) evaluated at $m$ is at least $c$. Indeed the error in its lower bound is at most $(2+o(1))/C$ since $`d<n`$. If growth holds, take $C$ sufficiently large in terms of the positive lower bound on $H$. Conversely this width lies in (13) for large $n$. The same equivalence holds with $`\ln V_m/m`$.

The order $n\ln n$ is necessary for this test over arbitrary first crossings. In an explicit family, even allowing all widths from $n$ up to a sufficiently small constant times $n\ln n$ gives only singleton fibers.

Let $\theta$ be the real root greater than one of $X^3-X-1$. The rational root test gives irreducibility and both other roots are complex of modulus $\theta^{-1/2}$. Thus $`H_0=\ln M(\theta)=\ln\theta<\tau`$ since $`\theta<\sqrt2`$.

Take arbitrarily large primes $t$ and $\alpha=\theta^{1/t}$. Then $[\mathbb Q(\alpha):\mathbb Q(\theta)]=t$ for all sufficiently large $t$. Otherwise the relative norm $u$ of $\alpha$ to $\mathbb Q(\theta)$ satisfies $u^t=\theta^a$ with $`1\le a<t`$. By Bézout, $\theta$ has a $t$-th root in this fixed field. Such roots would be nontorsion units of degree at most three with log measures tending to zero, impossible by bounded coefficients.

Splitting the positions modulo $t$ therefore identifies the binary sums at $\alpha$ with independent coordinates of ordinary sums at $\theta$. Up to length $t$ the binary count is full. For some fixed $L$ the rate at $\theta$ on $L$ positions is below $\tau$ by (3), so the first crossing at $\alpha$ occurs at a length $`t<n\le Lt`$.

Write $`B_l`$ for the ordinary binary sums of length $l$ at $\theta$ and

~~~math
           W_l(q)=\max_z\#\{(a,b)\in B_l^2:a+qb=z\}.
~~~

With absolute constants, uniformly in $l\ge1$ and integers $q\ge2$,

~~~math
      \boxed{\displaystyle
        \max\{1,c_0\theta^l/q^3\}
           \le W_l(q)\le 1+C_0\theta^l/q^3 .}                         \tag{15}
~~~

Indeed $`|B_l|\ge\theta^l`$. The intervals $[0,1/(\theta-1)]$ and $1+[0,1/(\theta-1)]$ overlap and together cover $[0,\theta/(\theta-1)]$. By iterating this identity, $`B_l+[0,1/(\theta-1)]`$ covers $[0,\theta^l/(\theta-1)]$, giving the bound by lengths. Under a nonreal embedding all readings are bounded by $(1-\theta^{-1/2})^{-1}$. Thus the mixed outputs lie in a real interval of length $O(q\theta^l)$ and a complex disk of radius $O(q)$. Packing as in (3) gives $O(q^3\theta^l)$ outputs. Averaging proves the lower bound.

For the upper bound, the second entries in a fiber have real diameter $O(\theta^l/q)$. The nonreal absolute value of any difference of second entries is $O(1/q)$ by the same fiber equation. For a nonzero difference, integrality of its norm forces its real absolute value to be at least a constant times $q^2$. Packing on the real line gives (15).

For $n\le m\le n^2$ let $`l_1,\ldots,l_t`$ be the sizes of the residue lists modulo $t$ among the $m$ positions. They differ from $m/t$ by less than one. Independence of the coordinates gives $`V_m=\prod_{j=1}^t W_{l_j}(2m)`$ after transfer to primes obtained by the realization argument for (1), which only needs bounded $`H=H_0`$ here. Indeed $`d=3t<n`$ by the collision at $n$, and the preceding norm test applies to every one of these widths. In particular for every fixed $D>0$,

~~~math
        \boxed{\displaystyle
          \lim_{t\to\infty}\frac{\ln V_{\lceil D t\ln t\rceil}}
                                   {\lceil D t\ln t\rceil}
                       =(H_0-3/D)_+.}                               \tag{16}
~~~

This follows by summing $`\ln W_l(2m)=(l H_0-3\ln(2m))_++O(1)`$ over the lists. For $`0<D<3/H_0`$, **every** $n\le m\le D t\ln t$ gives $`V_m=1`$ eventually. In (15) the excess in the upper bound is $`O(t^{D H_0-3})=o(1)`$, and each fiber maximum is an integer. Since $n\le Lt$, this includes all $m$ through a fixed positive multiple of $n\ln n$.

The example rules out reducing the upper endpoint to $o(n\ln n)$ without restrictions on the inputs. The open step is to prove a positive bound at some absolute multiple of $n\ln n$ for **all** first crossings.

### The transition in terms of the first crossing

One can give the precise obstruction to the constant $C$ in this family. Put $`b_l=|B_l|`$ with $`b_0=1`$. For $j=at+v$ with $0\le v\le t$ the count is $`b_a^{t-v}b_{a+1}^v`$. Thus $n=\lceil\kappa t\rceil$, where $\kappa$ is the first positive zero of the linear interpolation of $`\ln b_l-l\tau`$. In fact

~~~math
 b_{47}=12432332,\qquad b_{48}=16479802,\qquad
 \kappa=47+\frac{\ln b_{47}-47\tau}{\tau+\ln b_{47}-\ln b_{48}}
          \simeq47.723716.
~~~

Here is a reproducible integer check of the first crossing. Evaluate at $620$ modulo $P(620)$ with $P(X)=X^3-X-1$. This preserves every equality through length $48$. Indeed a nonzero difference has norm of absolute value at most $`4(1.325)^{48}8^2<P(620)`$ by $`1.32<\theta<1.325`$ and $`\theta^{-1/2}<7/8`$. A zero reduction would force divisibility of that norm by $P(620)$, since $\mathbb Z[\theta]/(620-\theta)$ has that cardinality. No primality assumption is needed.

~~~python
r = 620
modulus = r**3 - r - 1
mask = (1 << modulus) - 1
bits = power = 1
sizes = [1]
for length in range(1, 49):
    bits |= ((bits << power) & mask) | (bits >> (modulus - power))
    sizes.append(bits.bit_count())
    power = power * r % modulus
assert sizes[-2:] == [12432332, 16479802]
assert all(sizes[j]**2 > 2**j for j in range(1, 48))
assert sizes[48]**2 <= 2**48
~~~

The proof of (16) works whenever $m/(t\ln t)\to D>0$. Hence

~~~math
 \boxed{\displaystyle
      \lim_{t\to\infty}\frac{\ln V_m}{m}
       = \left(H_0-\frac{3}{C\kappa}\right)_+,
                      \qquad m=\lceil C n\ln n\rceil .}               \tag{17}
~~~

Any universal $C$ for this slope and this first crossing must therefore **strictly exceed** $`3/(\kappa H_0)\simeq0.223549`$. This does not establish sufficiency above that constant. With a different slope and a short test on larger digits, [one collision suffices](a-single-intersection-and-the-exact-delay-in-a-prime-cycle.md#one-common-nonzero-difference) in place of exponential fiber size.
