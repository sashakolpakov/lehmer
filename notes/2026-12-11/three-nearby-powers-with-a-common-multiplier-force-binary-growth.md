# Three nearby powers with a common multiplier force ordinary binary growth

Let $n=\lfloor\log_2 p\rfloor$ and write $S_n(x)$ for the ordinary subset sums of $1,x,\ldots,x^{n-1}$ in $\mathbb F_p$. Form $B_n(x)$ by taking the ordinary subset sums of $1-x^i$ on the same sites. The most direct test is
```math
  t,xt,x^2t\in B_n(x),\quad t\ne0\qquad\Longrightarrow\qquad
                              |S_n(x)|\ge p^{0.40357}
```
on a density-one set of sufficiently large primes, simultaneously for every nonzero $x$ except those of order six. At order six the triple exists and the ordinary support is only quadratic in $n$. A six-site example of unbounded order gives an upper bound of $0.40568523\ldots$ on the optimal exponent. [Numerical lower bound and six-site example](#numerical-exponent-for-three-consecutive-ordinary-sums)

For the more general statement, let $D_{n,x}(t)$ be the minimum coefficient one-norm of an integral polynomial of degree below $n$ representing $t$ at $x$. Put $J=\lfloor\log_3 n\rfloor$. Call $s\in\mathbb F_p^\times$ admissible if for some $1\le j\le J$ we have

```math
                            D_{n,x}((2-s)^j)\le2^j .
```

On a set of primes of relative natural density one, at every sufficiently large prime and every $x$ of order greater than $n^2$, the following holds simultaneously. Suppose $t,tx^u,tx^v$ are admissible for some nonzero $t$ and integers $0<u<v$. The exponents $j$ and the original representatives can be different at the three points. Then

```math
 \frac{\ln |S_n(x)|}{n}\gg
        \left(\frac{\ln\ln(4+v)}{\ln(4+v)}\right)^3.                  \tag{1}
```

The constant is absolute. In particular, **three hits in any interval of bounded width imply a positive growth exponent**, independent of the starting point and without any progression condition on the three indices. In testing the earlier strides $a_0<a_1<a_2$ use $t=x^{2a_0}$, $u=2(a_1-a_0)$ and $v=2(a_2-a_0)$. Allowing an arbitrary multiplier $t$ makes two adjacent hits a different endpoint: the corresponding uniform positive-exponent assertion for the two points $t,tx$, even at the prescribed exponent $j=J$, is equivalent to Lehmer's conjecture. [Single-stride test and notation](forcing-a-quadratic-return-by-choosing-the-stride.md)

## How often three phases fail the semicircle test

Write $e(s)=\exp(2\pi i s)$. For integers $0<u<v$ and uniform $s\in\mathbb R/\mathbb Z$, the probability that $1,e(us),e(vs)$ are contained in no closed semicircle is at least $1/6$. Equality occurs at $(u,v)=(1,3)$. For two independent uniform phases in place of $e(us),e(vs)$ the probability is $1/4$.

Here is the exact one-variable calculation. Divide $u,v$ by their gcd, and set $w=v-u$. For positive integers $k,l$, define $C(k,l)$ to be their square-wave correlation, the integral of $\mathop{\mathrm{sgn}}(\sin(2\pi ks))\mathop{\mathrm{sgn}}(\sin(2\pi ls))$. If $g=\gcd(k,l)$, it equals $g^2/(kl)$ when $k/g,l/g$ are both odd and zero otherwise. Indeed the sine series of the square wave has coefficient $4/(\pi m)$ for each odd $m\ge1$ and zero for the other positive frequencies. The $L^2$ inner product selects matching frequencies, and the normalization is fixed by $C(1,1)=1$.

Except on a null set there are no coincidences or antipodal pairs. When the points fit in a semicircle, there is a unique one from which the other two lie within the next positive half turn, since the complementary cyclic gap exceeds one half. Sum these three probabilities by writing the indicator of a positive sine as one half of one plus its sign. The required probability of failing is

```math
          \frac{1-C(u,v)+C(u,w)-C(v,w)}4 .                            \tag{2}
```

The normalized integers $u,v,w$ are pairwise coprime and exactly two are odd. If $v$ is even, the probability is at least $1/4$. If $v$ is odd, the product in the single subtracted nonzero correlation is at least three, giving $1/6$. The independent-phase case follows by conditioning at any of the three possible starting points, each contributing $1/4$ to the probability of fitting. [Exact interval check of (2)](verify_three_phase_semicircle_probability.py)

## Angular separation costs height in proportion to the inverse span

Let $h(y)$ denote absolute logarithmic Weil height. There exists an absolute $c_0>0$ with the following property. If $y$ is a nontorsion algebraic unit and for **every** conjugate $z$ the phases of $1,z^u,z^v$ fit in a closed semicircle (the semicircle may vary with $z$), then

```math
                              v h(y)\ge c_0 .                           \tag{3}
```

Suppose instead there were a sequence with $v h(y)\to0$. If the coprime pair $(u/g,v/g)$, $g=\gcd(u,v)$, remains bounded along a subsequence, pass to one fixed pair. The nontorsion units $y^g$ have heights tending to zero; their conjugate phases equidistribute on the circle by Bilu. The images under the two fixed powers therefore have limiting probability at least $1/6$ in the open set of triples which fail the semicircle test, by (2). Multiplicity of conjugates under powering is constant, so the pushforward uses the correct uniform Galois-orbit measure.

In the other case pass to a subsequence with $v/g\to\infty$. For any fixed integer pair $(b,c)\ne(0,0)$, the integer $m=bu+cv$ is eventually nonzero. The units $y^m$ are nontorsion and $h(y^m)\le(|b|+|c|)v h(y)\to0$. Bilu gives vanishing of the corresponding nonconstant Fourier coefficient of the joint phase measures of $(z^u,z^v)$. Thus their weak limit is Haar measure on the two-torus, by trigonometric polynomial approximation. Its probability of failing is $1/4$. Both cases contradict avoidance of this open set. The same proof shows that along any sequence with $v h(y)\to0$, the lower limit of the proportion of conjugates failing the test is at least $1/6$. This proof of (3) is qualitative in $c_0$. [Bilu, *Limit distribution of small points on algebraic tori*](https://people.math.harvard.edu/~demarco/Math295/Bilu_equidistribution.pdf)

## Eliminating the unknown common multiplier at the prime

Write $s_x=n^{-1}\ln |S_n(x)|$. When $s_x$ is below a sufficiently small absolute constant the every-prime inverse supplies a nontorsion unit $y$ of degree $d\le n+1$ and logarithmic Mahler measure $H\le C s_x$, whose minimal polynomial vanishes at $x$. In particular $y$ is reciprocal by Smyth's nonreciprocal lower bound. Work first with $v\le n^2$. The bounded-measure list of labels has size $\exp(O(n/\ln n))$. The possible representative words $U_i$ at each of the three sites have cost at most $S=2^J\le n^{\log_3 2}$. There are at most $2^S\binom{n+S}{S}=\exp(o(n))$ choices for each. [Every-prime inverse](how-many-high-order-multipliers-have-a-small-binary-set-at-one-prime.md#the-degree-and-height-of-a-factor-at-a-slow-multiplier) · [Bounded-measure list](bounded-mahler-polynomial-count-for-the-prime-stride-proof.md)

In $K=\mathbb Q(y)$ and with $(e_0,e_1,e_2)=(0,u,v)$, form the three polynomials

```math
                       F_i(T)=(2-T y^{e_i})^{j_i}-U_i(y) .
```

Strip each polynomial's largest factor that is a power of $T$, leaving $G_i$. Since $t\ne0$, every proposed modular solution still annihilates all three specialized $G_i$. Their leading coefficients are algebraic units. If any $G_i$ is constant, that constant is a unit and rules out the modular solution. If the three have no common root over an algebraic closure of $K$, choose an integer $0\le k\le J$ such that $G_1+kG_2$ vanishes at no root of $G_0$. Each of the at most $J$ distinct roots forbids at most one $k$. Then $R=\mathop{\mathrm{Res}}(G_0,G_1+kG_2)$ is a nonzero algebraic integer whose norm must be divisible by any prime admitting the indicated modular solution. This test also works when different pairs of the three polynomials share different roots.

The log of the absolute norm is polynomial in $n$. In fact the Sylvester determinant has at most $2J$ rows, and the entry bounds at an embedding $z$ are at most $(1+J)(3^J+S)\max(1,|z|)^{\max(n,Jv)}$. Summing the log bounds over embeddings uses $\sum_z\ln^+|z|=H$. The list of all tests per dyad has size $\exp(o(n))$ after including the choices of the three exponents and of $u,v\le n^2$. Discard all dyadic primes dividing any of the nonzero norms. This discards $\exp(o(n))$ primes from the dyad, hence a set of relative natural density zero. There is no enumeration of the common multiplier or the absolute starting index.

At any surviving solution the native $G_i$ have a common root $b\ne0$. At each conjugate $z$ of $y$ with $|z|\le1$, extend the embedding to $b$, writing its image as $b_z$. Then $|2-b_z z^{e_i}|\le2$ because $|U_i(z)|\le2^{j_i}$. Hence $\mathop{\mathrm{Re}}(b_z z^{e_i})\ge |b_z z^{e_i}|^2/4>0$. The three phases fit in a common open semicircle. Inversion of phases transfers the property to outside conjugates by reciprocity. Equation (3) implies $v H/d\ge c_0$. For $v>n^2$ the same inequality holds for sufficiently large $n$, without testing any resultants, since $d\le n+1$ and Dobrowolski's lower bound for $H$ decays more slowly than $1/n$. We thus have $d\ll v H\ll v$ on the small-support branch. Inserting that degree bound into Dobrowolski and using $H\le C s_x$ proves (1); outside that branch it follows by decreasing the absolute constant. [Dobrowolski's lower bound](https://doi.org/10.4064/aa-34-4-391-401)

For the same label let $`E=\{a\in\mathbb Z:t_0x^a\text{ is admissible}\}`$ for any $t_0\ne0$. Consecutive triples in $E$ have span at least $c_0 d/H$. In an interval of length $L$ this gives

```math
                       |E\cap I|\le 2+2L H/(c_0 d).                    \tag{4}
```

Indeed the sum of the spans of all consecutive triples in the interval is at most $2L$, since each intervening gap occurs at most twice. In particular $m\ge3$ hits in any interval of length $L$ give (1) with $v$ replaced, up to an absolute factor, by $L/(m-2)$. The bound is uniform even over intervals starting anywhere in the multiplicative orbit.

## Why two tests have the full strength of Lehmer

There is an exact existence criterion for a fixed nontorsion algebraic unit $y$ and any finite list of nonnegative offsets $e_i$. A common nonzero scalar can be chosen in $\mathbb Z[y]$ so that **all** targets $(2-t y^{e_i})^j$ have integral cost at most $2^j$ on the first $n$ sites, for $j=J$ and all sufficiently large $n$, if and only if at each $|z|\le1$ the phases of the $z^{e_i}$ lie in some open semicircle. Necessity is the preceding embedding inequality and already follows from a single set of successful tests. For sufficiency choose a nonzero scalar at each inside or neutral archimedean place which rotates the listed points strictly into the right half-plane. Take its magnitude sufficiently small to give $|2-t_z z^{e_i}|<2$ for every $i$. At a real embedding the scalar can be taken real. At complex conjugate embeddings use conjugate choices.

The projection of $\mathbb Z[y]$ to the product of these places is dense. To verify this, any real linear form taking integer values on its image would extend by zero on the expanding places to a member of the dual lattice of the order. Such a form is given by the trace pairing with an element of $K$ (apply the nondegenerate rational trace pairing to an integral basis of the order). A nonzero element has nonzero image at every embedding, whereas the form is zero at at least one expanding place. Thus only the zero form is integral on the projected group. The character criterion for density of an additive subgroup of Euclidean space gives the claim. Choose $t\in\mathbb Z[y]$ in the open neighborhoods just constructed.

Each target now has a real polynomial representative with coefficient cost $O_y(R^j)$ for a fixed $R<2$ at a width $m=O_{y,t,e}(j)$. Choose $m$ with sufficiently large linear coefficient to suppress the finitely many expanding embeddings. Precisely, interpolate at the conjugates using their fixed Lagrange cardinal polynomials, multiplying each outside cardinal polynomial by $(T/z)^{m-d}$. All coefficients of the real interpolant satisfy the asserted cost bound in aggregate. Divide the difference from an integral representative of degree below $m$ by the minimal polynomial and round the real quotient coefficientwise. The additional cost is $O_y(m)$, so for large $j$ the integral cost is at most $2^j$. The base polynomial representing $t$ is fixed, hence $m$ can accommodate the original representatives as well. All three parameters $y,t,e$ are fixed in this argument. [Interpolation and rounding](which-short-dual-characters-detect-the-coefficient-cost-of-a-chosen-residue.md)

In particular consider the assertion that for some absolute $c>0$, on a density-one set of primes, two successful tests at $t,tx$ with $j=J$ and $\mathrm{ord}_p(x)>n^2$ imply $|S_n(x)|\ge p^c$. Lehmer implies it by the ordinary finite-field theorem. Conversely if Lehmer fails, take a nontorsion algebraic unit of arbitrarily small positive log measure. Replace it by a unit $w$ of the same log measure whose distinct conjugates never have torsion quotient: partition the conjugates by that equivalence and take the product in the class of the original unit. The conjugates of the product correspond to the classes, and their log measures add to the same total. Put $y=w^2$, whose log measure is at most twice the original. It has no negative real conjugate: a square of a real conjugate is positive, and a nonreal purely imaginary conjugate of $w$ would differ from its complex conjugate by a sign. Thus at every inside place the two offsets $0,1$ lie in an open semicircle. The construction gives a fixed nonzero $t$ and simultaneous native witnesses. On a positive-density set of completely split primes, the reduction of $t$ is nonzero, and the order of a reduction of $y$ exceeds $n^2$ after a density-zero deletion. The ordinary support is at most $O_y(n^d M(y)^n)$ by the fixed embedding-lattice count. Choosing $\log_2 M(y)<c/2$ contradicts the assertion. This proves the equivalence for two translated targets. [Power-stable unit of the same measure](one-fixed-power-removes-every-bounded-arity-test-on-a-small-measure-line.md#the-stable-power-field-and-the-threshold) · [Published finite-field theorem and word count](https://arxiv.org/pdf/1810.13363#page=3)

## A test using ordinary subset sums alone

Define a second ordinary binary subset-sum set on the same sites by

```math
       B_n(x)=\left\{\sum_{i\in A}(1-x^i): A\subset\{0,\ldots,n-1\}\right\}.
```

Then $|S_n(x)|/(n+1)\le |B_n(x)|\le(n+1)|S_n(x)|$, by grouping words according to their number of selected sites. On a common set of primes of relative density one, at order greater than $n^2$ the estimate (1) holds whenever

```math
               B_n(x)\cap x^{-u}B_n(x)\cap x^{-v}B_n(x)
                                  \ \text{contains a nonzero element}.   \tag{5}
```

There are no transformed powers in (5). The same result holds for sums of at most $n$ terms $1\pm x^i$ with repetitions allowed. Both forms give the occupancy bound (4) on the small-support branch.

Here are the additional details required to lift these larger sets. For small $s_x$ use the density-one inverse with an original native support bound: take a nontorsion reciprocal unit label $y$ of degree $d\le n+1$, bounded measure, with $|S_n(y)|\le2|S_n(x)|$ and $H\ll s_x$. This follows from the native atom bound and the comparison of representatives at the same label. Native collision probability at least $1/(2|S_n(x)|)$ gives $I(H)\le s_x+(\ln2)/n$, with $I(H)\gg H$ on the bounded range. The harmless $1/n$ is absorbed since the original support contains at least two elements. [Native support and atom comparison](the-last-shifted-power-that-can-return-to-a-small-ordinary-binary-set.md#bounding-the-mahler-measure-at-small-original-support) · [Native atom bound](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

For a genuine subset in $B_n$, record its cardinality $m$ and its value as a binary sum at $y$. At most $(n+1)|S_n(y)|$ such records are needed, since we may keep one original representative per record. For the repeated version, each point has the form $m-U(x)$ with $m\le n$, $`\|U\|_1\le m`$, where $U$ uses the original sites. The number of native values of cost at most $n$ is at most

```math
           2^{\lfloor n/b\rfloor}\binom{n+\lfloor n/b\rfloor}{\lfloor n/b\rfloor}
                                        |S_n(y)|^{2b}
```

for each integer $b\ge2$. Divide every coefficient toward zero by $b$. The quotients have cost at most $n/b$ and the remainders are a difference of two sums of $b$ binary words. Retain a minimum-cost representative per native value, to preserve each cap $m$. Taking $b$ large enough and then the threshold on $s_x$ small enough bounds the number of possible representative values by $2^{n/5}$ per label for large $n$. Make the label selection independently of $x$ by retaining all bounded-measure labels with native support below the common cutoff $2\exp(n s_0)$, where $s_0$ is the chosen threshold.

For $v\le n^2$, test each triple of records $m_i,U_i$ and the two differences $(m_i-U_i(y))-y^{e_i}(m_0-U_0(y))$, $i=1,2$. Deleting prime divisors of their nonzero norms costs at most $2^{3n/5+o(n)}$ primes in a dyad. Indeed each log norm is polynomial in $n$ and there are polynomially many choices of the cardinalities and gaps. At a surviving modular solution the native common element $b_0=m_0-U_0(y)$ is nonzero because its reduction is nonzero. At every inside conjugate $z$, $|m_i-(b_0)_z z^{e_i}|\le m_i$ and $m_i>0$. This puts the phases of the triple in an open semicircle exactly as before and proves the claims. No enumeration of all binary subsets is required.

For a fixed Salem number $\beta$ and any fixed positive gap $q$, a pair of nonzero points at ratio $\beta^q$ can always be found in the **repeated unsigned** version, with bounded cost depending on $\beta,q$. Here is a real-cone proof. In $V=\mathbb Q(\beta)\otimes_\mathbb Q\mathbb R$ take the vectors $g_i=1-\beta^i$ and $-\beta^qg_i$ for $i\ge1$. If their positive span were contained in a closed half-space through zero, there would be a nonzero real linear form $\ell$ with $\ell_i=\ell(\beta^i)$ satisfying $\ell_i\le\ell_0$ for $i\ge1$ and $\ell_{i+q}\ge\ell_q$ for $i\ge1$. The tail is bounded on both sides, so the coefficient at the expanding place vanishes. The remaining sequence is $\ell_i=c\beta^{-i}+\sum_k\mathop{\mathrm{Re}}(a_k z_k^i)$ over one neutral member per pair. Its limsup and liminf are $\pm S$, with $S=\sum_k |a_k|$, by independence of the Salem angles. Therefore $\ell_0\ge S$ implies $c\ge0$, and $\ell_q\le-S$ implies $c\le0$. At $c=0$, equality at time zero forces each $a_k$ to be nonnegative real; equality at $q$ would require $z_k^q=-1$ for every nonzero $a_k$. This is impossible. All coefficients vanish, a contradiction. [Independence of the angles and elementary proof](forcing-a-quadratic-return-by-choosing-the-stride.md#exactly-how-many-strides-work-at-a-salem-number)

By compactness of the unit sphere of linear forms, already a finite set of the vectors lies in no closed half-space through zero. Its convex hull contains zero in its interior. The coordinates in a power basis are rational, so a nontrivial nonnegative rational combination sums to zero (equivalently, solve the rational linear system with weights summing to one). Clear denominators. The embedding at $\beta^{-1}$ makes every $g_i$ strictly positive and every $-\beta^qg_i$ strictly negative there, so both sides of the resulting equality are nonempty and nonzero. It gives two sums of positive integer multiplicities of $1-\beta^i$ at the required ratio. These two sums reduce at every sufficiently large reducing prime, where their fixed costs eventually lie below $n$. This construction uses repeated sites. The no-repetition conclusion proved here is the sufficient three-point test (5).

## An estimate at every prime for straight subset sums

For three witnesses in (5) each using at most $k$ sites, the following holds at **every** sufficiently large prime of the stipulated order, including the primes omitted by the density-one sieve:
```math
 s_x\gg \min\left\{
       \left(\frac{\ln\ln(4+v)}{\ln(4+v)}\right)^3,
       \ \frac{1}{1+\ln(2k)+v/n}\right\}.                                 \tag{6}
```
The same bound permits repeated signed sites in the preceding sense, provided each budget is at most $k$. Thus at bounded span and bounded weight the exponent is uniform at all sufficiently large primes. At bounded span and unrestricted binary weight it gives $|S_n(x)|\ge\exp(cn/\ln(2n))$ at every such prime.

Indeed the every-prime inverse alone gives $d\ll n s_x$ and $H\ll s_x$ for a reciprocal nontorsion label whenever $s_x$ is sufficiently small. Use the three actual words at the prime. If one of the two native differences above is nonzero, its norm is divisible by $p$ and has absolute value at most $(4k)^d M(y)^{n-1+v}$. Hence $\ln p\le d\ln(4k)+(n-1+v)H$, giving the second bound in (6). Otherwise both native identities hold with nonzero common element and (3) gives the first bound as before.

For $v\le n$, the degree refinement in the every-prime inverse improves the second term in (6) for large $k$. Write $W=\ln(4k)$ and $F(t)=t^{3/2}/\sqrt{\ln t}$ for $t\ge3$. In the nonzero-norm branch,
```math
                 1\ll s_x\left(1+\frac{W}{F(\ln(1/s_x))}\right).
```
This uses $d\ll n s_x/F(\ln(1/s_x))$. If $s_x$ is small, the term without $W$ can be absorbed. If $s_x\le W^{-1/2}$, monotonicity then gives $s_x\gg F(\tfrac12\ln W)/W$. If $s_x>W^{-1/2}$, the same conclusion already holds for large $W$. Thus at fixed span even unrestricted binary witnesses give an every-prime exponent $s_x\gg (\ln\ln n)^{3/2}/(\ln n\sqrt{\ln\ln\ln n})$ for all sufficiently large $n$.

## Absence of triples is compatible with an original exponent arbitrarily close to one

Fix an integer $D\ge2$ and $0<\epsilon<1$. On a positive-density set of primes there is an $x$ of order greater than $n^2$ for which $|S_n(x)|>p^{1-\epsilon}$, yet (5) fails **for every** $0<u<v\le D$. In fact (5) fails there even for repeated sums of at most $n$ terms $1\pm x^i$. Thus a triple cannot be required at every multiplier simply by choosing a sufficiently large fixed search window.

To construct the examples, consider
```math
           F_k(T)=T^{k+1}-2T^k+2T-1,\qquad k>3 .
```
It has a zero $\beta_k\in(1,2)$ tending to two: $F_k'(1)=3-k<0$, $F_k(2)=3$, and $F_k(s)<0$ eventually at every fixed $1<s<2$. On the circle its zeros satisfy $T^k=(T-1/2)/(1-T/2)$. The derivative of the argument of the right side at $e^{i\theta}$ is $(1-1/4)/|e^{i\theta}-1/2|^2\le3$, and its winding number is one. Thus the argument difference increases strictly through $k-1$ turns and yields exactly $k-1$ simple roots on the circle. Anti-reciprocity gives the remaining root $\beta_k^{-1}$. The monic irreducible factor of $\beta_k$ has constant term of modulus one, so it includes $\beta_k^{-1}$. It cannot be quadratic because $2<\beta_k+\beta_k^{-1}<5/2$ is not an integer. Hence $\beta_k$ is Salem and $M(\beta_k)=\beta_k$. Their degrees tend to infinity by finiteness in bounded degree and measure, so $h(\beta_k)\to0$. Bilu and (2) imply that for all sufficiently large $k$, each of the finitely many shapes $(0,u,v)$ through $D$ has a conjugate whose phases fail the semicircle test. The two positive real conjugates cannot fail it, so the obstruction in each case comes from a neutral conjugate.

Fix such a $\beta=\beta_k$ also satisfying $\log_2\beta>1-\epsilon$. For every sufficiently large reducing prime a nonzero native difference in the proof of (6) has norm at most $(4n)^{\deg\beta}\beta^{n-1+D}<p$. Every modular triple would lift with a nonzero common value and violate the neutral conjugate obstruction. The same argument with bound $n^{\deg\beta}\beta^{n-1}<p$ gives exact native/modular agreement of ordinary binary sums. In the expanding real embedding the width-$`n`$ binary sums run from zero to $(\beta^n-1)/(\beta-1)$ with successive gaps at most one. Indeed passing from width $k$ to $k+1$ adjoins a translate by $\beta^k$; if the two ranges are disjoint their intervening gap is at most one since $\beta\le2$. This gives the required lower bound for $|S_n(x)|$. Finally, completely split primes have positive density and deleting those admitting order at most $n^2$ costs only polynomially many primes per dyad via norms of $\beta^i-1$. This supplies the claimed high-order examples.

## Numerical exponent for three consecutive ordinary sums

For the literal set $B_n$ in (5) and $(u,v)=(1,2)$, one can take
```math
                              |S_n(x)|\ge p^{0.40357}                   \tag{7}
```
simultaneously for every $x\in\mathbb F_p^\times$ of order different from six, apart from at most $X^{0.80714+o(1)}$ exceptional primes in $X<p\le2X$. The best possible uniform exponent in this assertion is at most $\log_2\theta=0.40568523\ldots$, where $\theta$ is the positive root of $T^3-T-1$.

To prove (7), write $\delta=0.40357$ and consider marks with $|S_n(x)|< p^\delta$. The exact-partition sieve supplies a marked unit $y$ of bounded measure and degree below $n$ such that $|S_n(y)|=|S_n(x)|$, except at $X^{2\delta+o(1)}$ primes per dyad. Keep the cyclotomic factors in this sieve. The averaged collision bound applies to all nonzero marks, and the cyclotomic factors already have measure one and belong to the same bounded-measure list. The comparison of representatives by their difference norms is unchanged. Retain on each dyad all candidate labels with native support at most $2^{\delta(n+1)}$. For a literal $B_n$ record there are only $(n+1)|S_n(y)|$ native representatives including the cardinality. To lift (5) at the common label, test the difference between records $0,1$, and separately between $0,2$. Each is a **pair** test. The total number of dyadic prime divisors of nonzero norms is at most $2^{2\delta n+o(n)}$. Hence at every remaining mark the nonzero triple lifts to the same label. [Exact binary partition below the square-root threshold](the-plastic-lower-bound-at-every-signed-two-site-multiplicative-relation.md#the-sharp-ordinary-support-bound-on-a-density-one-set-of-primes)

At any conjugate $z$ with $|z|\le1$, each summand $1-z^i$ has nonnegative real part and has zero real part only when the summand is zero. Each of the three lifted sums has nonzero image at every embedding, so all three have strictly positive real part. Thus the phases of $1,z,z^2$ fit in an open semicircle, implying $\mathop{\mathrm{Re}} z>0$. Indeed lift the three arguments to an interval of length less than $\pi$; the two differences must equal the same principal argument and their sum has magnitude less than $\pi$.

If $y$ has finite order $m$, every primitive $`m`$th root must therefore have positive real part. For odd $m\ge3$, the residue $(m-1)/2$ is primitive and lies between $m/4$ and $3m/4$. When $4\mid m$ use $m/2-1$, and when $m\equiv2\pmod 4$ and $m\ge10$ use $m/2-2$. These residues are coprime to $m$ and yield nonpositive real part. Order two gives $-1$, and at order one every centered sum vanishes. Only order six remains. For $p>3$ every root of $T^2-T+1$ modulo $p$ has exact order six. Conversely, for every such $x$ put $g_i=1-x^i$. Then $g_1=x^{-1}$, $g_5=x$, and $g_1+g_5=1$, giving the triple with $t=x^{-1}$. The six powers in one period have coordinates in $`\{0,1,-1\}`$ in the basis $1,y$ of the sixth cyclotomic ring before reduction. Every width-$`n`$ binary sum therefore reduces from a pair of integer coordinates in $[-n,n]^2$, giving $|S_n(x)|\le(2n+1)^2$. This exception occurs at every sufficiently large prime congruent to one modulo six.

If $y$ is nontorsion and reciprocal, every conjugate has positive real part. The Rhin–Smyth sector bound gives $M(y)^{1/d}\ge1.12933793\ldots$ for $d\ge3$, so $M(y)>4/3$. For degree two a reciprocal nontorsion unit with positive real parts has positive real reciprocal roots and integral trace at least three; nonreal reciprocal quadratic roots would be torsion. Degree one is impossible. [Rhin and Smyth, sector theorem](https://doi.org/10.1090/S0025-5718-1995-1257579-6)

For nonreciprocal $y$, Smyth's theorem and the Dixon–Dubickas isolation give either $M(y)=\theta$ or $M(y)>1.32497$. At equality the signed plastic radical classification and the independence of its residue classes of powers give $|S_n(y)|\ge\theta^n$. In the remaining cases, including the reciprocal case above, the finite Gaussian bound on two groups of powers gives a uniform lower bound strictly above $0.40357$ for $n^{-1}\log_2|S_n(y)|$ at the fixed measure cutoff $1.32497$. The fixed margin absorbs the floor in $n$. [Classification, finite bound, and certified numerical margin](how-often-a-binary-collision-at-a-prime-survives-reversal.md#what-one-failure-forces-at-the-original-multiplier)

For the upper example put $y=\theta^{-1}$ and $g_i=1-y^i$. The identities $y^2+y^3=1$ and $y^5=1-y$ give
```math
                         1=g_2+g_3,\qquad y=g_5,\qquad y^2=g_3 .
```
Thus the three points already occur with distinct sites in a window of width six and a nonzero common multiplier equal to one. At positive-density high-order reductions these witnesses persist. Reversal of a width-$`n`$ word preserves its partition after multiplying by $y^{n-1}$ when switching to $\theta$. At the real root $1<\theta<2$ the gap bound gives at least a fixed multiple of $\theta^n$ values. The fixed embedding box gives at most $O(n^3\theta^n)$, and every nonzero ordinary word difference has norm below $p$ at sufficiently large reducing primes. Thus $|S_n(x)|=p^{\log_2\theta+o(1)}$ on the example. The small interval between the two exponents in this specific criterion remains unresolved.
