# Ordinary subset sums from cyclic pair differences on an auxiliary circle

Let $p$ be an odd prime, $n=\lceil\log_2 p\rceil$, and $x$ a multiplier of order $r\ge n$. Let $Y_n(x)$ count the distinct ordinary subset sums of its first $n$ powers. For a set $B$ of four distinct positions in $\mathbb Z/D\mathbb Z$, write $c_j$ for the number of ordered pairs in $B^2$ with difference $j$ modulo $D$. The following congruence at the original multiplier gives a positive growth result:

~~~math
                2(1+x^D)+\sum_{j=1}^{D-1}c_j x^j=0 \pmod p.           \tag{1}
~~~

If $D=o(n/\ln n)$ then (1) gives $Y_n(x)\ge p^{1-o(1)}$ at every sufficiently large prime, uniformly in the set and its positions. At spans $D\le32n$ it gives $Y_n(x)>e^{n/55}$. The congruence uses all the ordered differences on a separate cycle. It can hold even when the ordinary powers of $x$ have distinct unordered pair sums through $p^{1/4}/\ln p$, as shown below.

## Nonnegative Fourier values force circle roots

Take any reciprocal integer polynomial $F$ of degree $D$, with positive leading coefficient $A$. Suppose that $F(\zeta)\ge0$ at every $`D`$th root of unity. These values are real by reciprocity. Then every complex zero of $F$ is on the unit circle. Indeed, for $\epsilon>0$ put $F_\epsilon=F+\epsilon(1+T^D)$. The real function $e^{-iDt/2}F_\epsilon(e^{it})$ has strictly alternating signs at $t=2\pi j/D$, $0\le j\le D$. The $D$ open intervals give $D$ distinct circle roots. Continuity of the roots, with leading coefficient tending to $A>0$, proves the assertion with multiplicities.

For a nonzero integer weight $b_i$ on a finite collection of positions, set $c_j=\sum_{i\bmod D}b_i b_{i+j}$, with weight zero elsewhere. The polynomial
~~~math
         c_0(1+T^D)+2\sum_{j=1}^{D-1}c_j T^j
~~~
is reciprocal and takes the value $2|\sum_i b_i\zeta^i|^2$ at $\zeta^D=1$. This works for signed weights and for the multiplicities of a multiset. Dividing by a positive common divisor of its integer coefficients preserves the sign property. For indicator weights on a four-element set, division by two gives exactly (1) and $A=2$.

## At every prime

Assume $p\nmid A$, $F(x)=0$, and $\varphi(r)>D$, where $\varphi$ is Euler's totient. Remove all monic cyclotomic factors of $F$, retaining the leading coefficient $A$, and write $Q$ for the quotient and $d$ for its degree. The removed factors do not vanish at $x$. Indeed the roots of $\Phi_t$ modulo $p$, for $t=p^a u$ with $p\nmid u$, have order $u$ and $\varphi(t)\ge\varphi(u)$. Thus $Q(x)=0$ and $d>0$. No complex root of $Q$ is an algebraic unit, since all its conjugates have modulus one and Kronecker's theorem would make it a root of unity. [Kronecker's theorem, Dubickas and Smyth](https://webhomes.maths.ed.ac.uk/~chris/papers/variations1905-4.pdf#page=1)

For $1\le m\le n$ the following two bounds hold:

~~~math
 \begin{aligned}
 A^{m-1}m^d\lt p &\quad\Longrightarrow\quad Y_n(x)\ge 2^m,
 \\ A^{m-1}(2m)^{d/2}\lt p &\quad\Longrightarrow\quad Y_n(x)\ge 2^{m-1}.
 \end{aligned}                                                         \tag{2}
~~~

Two distinct binary words of width $m$ give a nonzero difference $W$. After trimming zero end coefficients and normalizing the sign its roots are algebraic units. Hence $\mathrm{Res}(Q,W)$ is nonzero. If their endpoints agree, it is a multiple of $p$. At the complex roots $\gamma$ of $Q$ the bound $|W(\gamma)|\le m$ gives the first implication. Trimming the initial monomial leaves these absolute values unchanged.

For the second implication use fair independent bits $e_j$. The expected sum over the $d$ roots of $|\sum_{j<m}(e_j-1/2)\gamma^j|^2$ equals $dm/4$. At least half the words give a sum at most $dm/2$. On that set each difference satisfies $\sum_\gamma |W(\gamma)|^2\le2dm$ by the triangle inequality for the Euclidean norm. The geometric mean of the squared magnitudes is at most their arithmetic mean, proving the claimed resultant bound. In (1), $A=2$, and $\varphi(r)\ge r/(1+\log_2 r)$ follows by bounding the $`i`$th prime divisor below by $i+1$ and telescoping $r/\varphi(r)$. This exceeds $D$ for $r\ge n$ and $D=o(n/\ln n)$. Taking $m=n-o(n)$ just below the second cutoff proves the first assertion.

At the larger span $D\le32n$ the order assumption $r\ge n$ alone suffices for the weaker growth bound with (1). Indeed, for $n\ge256$ the established inverse at $Y_n(x)\le e^{n/55}$ supplies a reciprocal nontorsion unit polynomial $P$ reducing to zero at $x$, with $\deg P\le(\ln p)/12$ and $\ln M(P)<3/160$. Its complex roots cannot occur in $F$ by the circle-root argument. The two distinct residues $x,x^{-1}$ are common roots modulo $p$, so $p^2$ divides the nonzero resultant by the nullity of multiplication by $F$ on the integral power basis of $P$. For any such $F$ with $`\ln\|F\|_1\le12`$, this gives
~~~math
       2\ln p\le (\deg P)\ln\|F\|_1+D\ln M(P)
                 \le \ln p+3n/5<2\ln p .
~~~
The polynomial in (1) has coefficient norm $16$. For $n<256$, adding a nonzero direction to a proper nonempty subset of the prime group adds at least one element, yielding $Y_n\ge n+1>e^{n/55}$. [Fixed-scale inverse and constants](../2026-12-15/erasing-binary-positions-to-separate-the-two-halves-of-an-ordinary-sum.md#positive-ordinary-growth-from-a-relation-beyond-the-word)

## Simultaneous congruences at typical primes

In each dyad $X=2^{n-1}<p<2X$, choose in advance a family of $J\ge1$ such circle polynomials with degrees and logarithms of leading coefficients at most $n^C$ for fixed $C$. At all but $O_C(X/n^2)$ primes, every marked root of any member satisfies
~~~math
          Y_n(x)\ge\frac{p}{1+J n^{C+4}}
          \qquad\text{if }\ \varphi(r)>\min(D,n-1) .                    \tag{3}
~~~
Here $D$ is the degree of the relevant member, and bounds are for sufficiently large $n$. The statement includes roots at which an entire polynomial reduces to zero.

For a nonzero difference $W$ of two independent fair words at width $n$, remove from $F$ all copies of each common irreducible factor of $F$ and the trimmed, normalized $W$. These common factors are monic cyclotomics of degree at most $\min(D,n-1)$. Their removal preserves any marked zero satisfying the order condition. The quotient has leading coefficient $A$ and all roots on the circle. The resulting nonzero resultant with the trimmed word has log magnitude at most $n\ln A+D\ln n$. Each prime in the dyad witnessing a collision at a qualifying root divides this integer. Thus, for fixed $W\ne0$, the union across the family costs $O_C(Jn^C)$ primes. After averaging over the two words, the sum over primes of the probability of such a nonidentical collision somewhere in the family has this same bound. Outside the stated exceptional set the probability at each individual mark is at most $2^{-n}+O_C(Jn^{C+2}/X)$. The first term is the probability of identical words. Cauchy–Schwarz on the probabilities of all endpoints proves (3), absorbing constants at large $n$.

In particular for $0<\delta<1$ one may test simultaneously **all sets** of positions at every $D\le\delta n$, using their indicator autocorrelations. There are at most $2^{\delta n+1}$ polynomials before normalization. Equation (3) gives $Y_n(x)\ge p^{1-\delta-o(1)}$ when $\varphi(r)>D$. For any fixed number of positions at all $D\le n^a$ the number of sets is polynomial in $n$, giving $Y_n(x)\ge p/n^{O(1)}$ at every qualifying root. The same bounds for multisets use the actual family size in (3). The dyadic exceptional counts sum to a set of primes of relative natural density zero. [Related averaged resultant estimate for prescribed polynomials](../2026-12-17/how-a-distant-pair-sum-collision-bounds-the-original-ordinary-subset-sums.md#averaging-the-primes-where-a-short-word-acquires-an-extra-zero)

There is also a positive exponent for the indicator family $D\le\delta n$ at **every** eligible order on a density-one set of primes. If $\varphi(r)\le D$, the elementary bound for $\varphi$ above implies $r=O(n\ln n)$, within the square-root order range. The established uniform lower bound there is $Y_n(x)>e^{0.2265n}$. Combined with (3), the exponent of $p$ is at least $\min(1-\delta,0.2265/\ln2)-o(1)$. [Growth at all eligible orders through the square root](a-discrete-gaussian-lower-bound-for-binary-sums-of-roots-of-unity.md)

## Dense masks at every prime

The norm budget can grow with the prime. Write $g=\ln Y_n(x)/n$ and $v=\ln(1/g)$. On every sequence of the above congruences with $g\to0$, arbitrary varying degree $D$ and coefficient norm $`L=\|F\|_1`$ satisfy

~~~math
       g\max\left(\frac Dn,\frac{\ln L}{v}\right)\ge 2\ln2-o(1).
       \tag{4}
~~~

To prove this, the varying-scale inverse provides a marked reciprocal nontorsion unit polynomial $P$ with $H=\ln M(P)$, degree $d$ and
$H+(d/n)(v-\ln v-O(1))\le g+O(g^3)$. Reciprocity follows also from $H\to0$ by Smyth's bound. The two common roots modulo $p$ again give $2\ln p\le d\ln L+D H$. Divide by $n$ and bound the right side by the joint inverse inequality times $\max(D/n,\ln L/(v-\ln v-O(1)))$. Since $(v-\ln v-O(1))/v\to1$, this proves (4). [Joint inverse estimate at the original prime, equation (1)](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md)

For every fixed $C>0$, suppose $D=O(n)$ and the sum of the absolute integer weights on the auxiliary circle is at most $n^C$. Then $L\le 2n^{2C}$, even with signed weights and with multiplicities. Along all such eligible inputs,

~~~math
       \frac{\ln Y_n(x)}{n}
            \ \ge\ \left(\frac{\ln2}{C}-o(1)\right)
                         \frac{\ln\ln n}{\ln n}.
       \tag{5}
~~~

Indeed it suffices to consider subsequences with $g\ln n/\ln\ln n$ bounded. There $g\to0$ and $v\ge(1-o(1))\ln\ln n$. The $D/n$ term in (4) costs $o(1)$ after multiplication by $g$. Substituting $\ln L\le2C\ln n+\ln2$ proves (5). In particular, at every sufficiently large prime an arbitrary nonempty set of positions at $D=O(n)$ gives the constant $\ln2$ in (5), since its total weight is $O(n)$ and hence $\ln L\le 2\ln n+O(1)$. All such conclusions assume that its cyclic pair-difference polynomial vanishes at $x$. For any fixed number of positions on the same linear span, (4) instead bounds $g$ away from zero.

## The Fourier values improve the bound and give exponential growth at fixed leading coefficient

For a Fourier-positive $F$ of degree $D=O(n)$ and leading coefficient $A$, write $B_n=\ln A+\ln\ln n$ and $\Psi(v)=v^{3/2}/\sqrt{\ln v}$ for $v\ge3$, extended constantly down to zero. Write $u=-n^{-1}\ln\max_y\Pr(\sum_{j<n}e_jx^j=y)$ for the normalized min-entropy of the fair ordinary word. In particular $g\ge u$. Then

~~~math
     g\ge (2\ln2-o(1))\frac{\ln B_n}{B_n},\qquad
     u\gg\frac{\Psi(\ln B_n)}{B_n}.                                    \tag{6}
~~~

For indicator masks $A\le |B|$, so the first bound improves the constant in (5) to $2\ln2/C$ when $|B|\le n^C$. The second improves its asymptotic order. An additional estimate proves a fixed positive exponential rate for every fixed $A$, even allowing arbitrarily many nonzero interior coefficients.

Indeed, on the disk the analytic function $J(z)=F(z)/(1-z^D)$ has positive real part. Fourier interpolation of $F(z)-A(z^D-1)$ gives
~~~math
       J(z)=\frac1{2D}\sum_{\zeta^D=1}F(\zeta)
                                \frac{1+z/\zeta}{1-z/\zeta}.
~~~
The weights are nonnegative and $J(0)=A>0$. For fixed $0<s<1$, the branch of $J^s$ positive at zero satisfies $\cos(\pi s/2)|J|^s\le\Re J^s$. Taking interior circle means and passing to the boundary by Fatou for $F$ gives $`\|F\|_{L^s}\le2A/\cos(\pi s/2)^{1/s}`$ with normalized angular measure.

For a monic irreducible unit polynomial $P$ coprime to $F$, with degree $d$ and log measure $H\le1/2$, the fractional-moment norm inequality gives
~~~math
 \ln|\mathrm{Res}(P,F)|\le DH+d\ln A+
           \frac ds\ln\!\left(C_s(1+D/d)\ln(2d)\right).                \tag{7}
~~~
The cited inequality has $`d\ln\|F\|_{L^s}`$ in place of $d\ln A$. The preceding circle-mean bound absorbs the difference in $C_s$. [Resultant inequality (R2) and its proof](fourier-norm-of-an-integer-word-hitting-a-nonintegral-fraction.md#a-norm-bound-using-fractional-moments)

To prove the first assertion in (6) restrict to subsequences with $g B_n/\ln B_n$ bounded. For the marked polynomial from (4), $\delta=d/n\le(1+o(1))g/v\to0$ and $H=O(g)$. Formula (7) and the two residues give $2\ln2\le\delta B_n/s+o(1)$ since $\delta\ln(1+D/d)=o(1)$. Also $v\ge(1-o(1))\ln B_n$. Let $s$ increase to one after taking the lower limit. For the min-entropy bound use the all-prime largest-atom inverse instead. On sequences with $u\to0$ it supplies a reciprocal nontorsion marked polynomial with $H=O(u)$ and $\delta\ll u/\Psi(\ln(1/u))$. With $s=1/2$, (7) forces $\delta\gg1/B_n$. When $u\le B_n^{-1/2}$ this implies the second inequality of (6). Larger $u$ already satisfies it. [Largest-atom inverse at eligible orders](../2026-12-17/how-many-multipliers-at-one-prime-have-a-small-ordinary-subset-sumset.md#applying-the-census-at-a-single-prime)

For the degree-independent conclusion put $E_A=(2+A)^4\ln^8(2+A)$. Then
~~~math
                         u\gg\frac{\Psi(\ln E_A)}{E_A}.                 \tag{8}
~~~
The implied constant may depend on the fixed bound for $D/n$. Fold the endpoints of $F$ into the same coefficient on $\mathbb Z/D\mathbb Z$. Its integer coefficient function $f$ has $f(0)=2A$ and each normalized Fourier coefficient is a nonnegative sample $F(\zeta)/D$. Thus its Fourier norm equals $2A$. Sanders's quantitative idempotent theorem writes $f$ as an integer linear combination of cosets of at most $4A$ distinct subgroups, with total absolute coefficient sum at most $\exp(O(E_A))$. In positions $0,\ldots,D-1$, a coset with stride $j\mid D$ is an arithmetic progression whose polynomial becomes a binomial upon multiplication by $1-T^j$. [Sanders, Theorem 12.3](https://arxiv.org/pdf/1610.07092#page=51) · [Normalized finite-group formulation and stride count](fourier-norm-of-an-integer-word-hitting-a-nonintegral-fraction.md#counting-distinct-subgroup-directions)

Multiply $F$ by one such binomial per distinct stride. Its folded part becomes a polynomial of coefficient norm at most $2^{4A}\exp(O(E_A))$ and the correction $A(T^D-1)$ adds at most $`2A\,2^{4A}`$ to this bound. The nonzero product still has only unit-circle roots, degree at most $(1+4A)D$, and vanishes at $x,x^{-1}$. Its resultant with the min-entropy inverse polynomial therefore gives $2\ln p/n\ll (1+A)u+E_A u/\Psi(\ln(1/u))$ for small $u$. For bounded $A$ this rules out $u\to0$. For $A\to\infty$ it suffices to consider $u\le E_A^{-1/2}$, when $(1+A)u=o(1)$ and $\Psi(\ln(1/u))\gg\Psi(\ln E_A)$. This proves (8).

## A four-point example with a long Sidon window

Use four of the five positions of $\mathbb Z/5\mathbb Z$. Equation (1) factors as
~~~math
  (T+1)Q(T),\qquad Q(T)=2T^4+T^3+2T^2+T+2 .
~~~
All roots of $Q$ lie on the unit circle, and none is torsion. In fact $Q(T)/T^2=2u^2+u-2$ at $u=T+T^{-1}$. The irreducible quadratic has roots of trace $-1/2$, so neither is integral, while a root of unity would give integral $u$. For every root $\alpha$ of $Q$, powers of $\alpha$ have distinct unordered pair sums over the complex numbers. A chord with nonzero midpoint on the unit circle is determined by its midpoint, including repeated endpoints. A zero midpoint would give antipodal powers and force torsion.

Take $L=\lfloor(2X)^{1/4}/\ln X\rfloor$ on the same dyad. Pair collisions through exponent $L$ give at most $O(L^3)$ nonzero signed polynomials up to translation, allowing coefficient two and pair repetitions. None vanishes at a root of $Q$, by the chord argument. Their resultants have log magnitudes at most $L\ln2+4\ln4$, so the union of their prime divisors in the dyad has size $O(L^4/\ln X)=o(X/\ln X)$. Completely split primes in the splitting field of $Q$ have positive density. Excluding the sparse exceptional primes and those dividing the leading coefficient or discriminant preserves positive density. At the remaining split primes every root gives a Sidon window through $p^{1/4}/\ln p$ and has order greater than this length. By (2) with $d=4$ these same multipliers have $Y_n(x)\gg p/n^2$. Thus the circular difference criterion applies on an explicit family beyond the pair-collision hypothesis. A proof that it or other growth criteria cover every slow mark remains open. [Chebotarev density theorem, Milne, Corollary 8.32](https://www.math.ucsd.edu/~csorense/teaching/math204B_W19/Milne_ANT.pdf#page=148)

## Allowing one interval of negative Fourier values

The same argument admits signed Fourier samples and simultaneous relations. Fix $C,K>0$. At a mark $x$ consider any nonempty family of reciprocal integer polynomials $F$ with positive leading coefficients, degrees $1\le D\le Cn$, and
~~~math
          F(x)=0\bmod p,\qquad D^{-1}\sum_{\zeta^D=1}|F(\zeta)|\le K .
~~~
If the family has no common irreducible factor over $\mathbb Q$ which is the minimal polynomial of a nontorsion unit, then $Y_n(x)\ge \exp(c_{C,K}n)$ for some $c_{C,K}>0$. In fact the same lower exponent holds for the reciprocal of the largest atom. The family size and the degrees of its individual members can vary with the mark.

Indeed, suppose instead that the normalized min-entropy $u$ tends to zero. The largest-atom inverse supplies one marked nontorsion unit polynomial $P$, independent of the family, with $\deg P=o(n)$ and $\ln M(P)=o(1)$. For each $F$, the folded coefficients have Fourier norm at most $K$ by hypothesis. Its leading coefficient is at most $K/2$, since its doubled value is the mean of the grid samples. By Sanders's theorem and the same clearing of progressions as above, some product $F_1=F\prod_j(1-T^j)$ has degree $O_{C,K}(n)$ and coefficient norm $O_K(1)$. If $P$ did not divide $F$, then $\mathrm{Res}(P,F_1)$ would be a nonzero multiple of $p$. Its logarithmic absolute value is at most $`\deg P\ln\|F_1\|_1+(\deg F_1)\ln M(P)=o(n)`$ uniformly in the family, a contradiction. Thus one $P$ divides every $F$ for sufficiently small $u$ along the sequence. Finitely many bounded widths can be absorbed by decreasing the exponent.

For a concrete test, suppose two members $F_+,F_-$ have even degree and in each grid the strictly negative samples form a single nonempty proper cyclic interval. Suppose $F_+(1)<0$ and $F_-(-1)<0$. Then the exponential bound follows. For either polynomial perturb by $\epsilon(1+T^D)$ so that zero grid samples become positive and all originally negative ones stay negative. On every pair of consecutive grid points having the same sample sign, the dephased real values have opposite signs. There are $D-2$ such arcs, so passage to the limit leaves at most two zeros off the circle, counted with multiplicity. The positive leading coefficient and $F_+(1)<0$ force a real root above one, and reciprocity supplies its positive inverse. Even degree and $F_-(-1)<0$ force instead a real root below minus one and its reciprocal in $(-1,0)$. The two polynomials therefore share no off-circle root. A common factor belonging to a nontorsion unit would have one by Kronecker's theorem.

With only the first of these two witnesses, the same proof gives a restriction on any sequence with $u\to0$. Its common marked factor must contain an escaping positive real root and its inverse, and every other conjugate has modulus one. For all large indices its degree exceeds two since its measure tends to one. It is then a Salem polynomial. A single negative interval at $-1$ gives the corresponding conclusion after changing the sign of the roots. These deductions concern marks admitting the stated witnesses.
