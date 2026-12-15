# A finite degree calculation for the density of prime root indices

An exact degree cutoff is possible for the following statistic of ordinary subset sums. At growth base $45/32$, the cubic $X^3-X-1$ alone attains the worst asymptotic fraction, up to sign, inversion and conjugacy. At bases arbitrarily close to one, the same statistic is computable with a certified absolute error. Proving it is exactly zero at some such base would settle the uniform exponential bound.

## What is counted

Fix a rational $1<\lambda<\sqrt 2$. For an odd prime $p$ let $n=\lceil\log_2 p\rceil$ and let $K_j(x)$ count the distinct sums of subsets of $1,x,\ldots,x^{j-1}$ in the field. At each $x$ of multiplicative order greater than $\sqrt{8p}$, count the primes $q\le n$ with $q\nmid p-1$ for which the unique $y^q=x$ satisfies the following conditions. Both $K_n(x)$ and $K_n(y)$ are below $\lambda^n$, and, writing $n=qh+r$ with $0\le r<q$, one has

~~~math
                    K_n(y)=K_h(x)^{q-r}K_{h+1}(x)^r .                  \tag{1}
~~~

This equality tests whether splitting the word into its exponent classes modulo $q$ preserves every distinction between tuples of shorter endpoints. Write $U_p(\lambda)$ for the maximum count over $x$, divided by the number $\pi(n)$ of primes up to $n$, taking the maximum of an empty list to be zero. This uses only the ordinary binary sums. [Earlier test allowing all integer root indices](exact-interleaving-at-many-roots-of-one-slow-multiplier.md)

For a nontorsion algebraic unit $\alpha$, let $K_j(\alpha)$ count the same sums in its number field. On $1/(h+1)\le t\le1/h$ put

~~~math
 f_\alpha(t)=((h+1)t-1)\log K_h(\alpha)+(1-ht)\log K_{h+1}(\alpha).
~~~

These affine functions agree at endpoints, where $f_\alpha(1/h)=h^{-1}\log K_h(\alpha)$. Let $V_\alpha(\lambda)$ be the length of the subset of $(0,1]$ on which $f_\alpha(t)<\log\lambda$, and put $V(\lambda)=\sup_\alpha V_\alpha(\lambda)$. Then

~~~math
                       \limsup_{p\to\infty} U_p(\lambda)=V(\lambda).    \tag{2}
~~~

For every $\epsilon>0$, a positive proportion of primes in every sufficiently large dyadic interval satisfy $U_p(\lambda)>V(\lambda)-\epsilon$. The proof is given below.

## An exact cutoff at base 45/32

Let $\rho$ be the real root of $X^3-X-1$, and put $a_h=K_h(\rho)$. The rational generating function for the $a_h$ and the unrestricted minimum through width 53 give three finite checks at $\lambda=45/32$.

* The minimum of $K_h(\alpha)$ over all nontorsion units exceeds $\lambda^h$ for $1\le h\le52$.
* $a_h<\lambda^h$ for every $53\le h\le105$. Splitting a word after 53 positions gives $a_{h+53}\le a_{53}a_h$. Induction now gives $a_h<\lambda^h$ for **every** $h\ge53$.
* The cubic class uniquely minimizes both $K_{52}$ and $K_{53}$, with $A=a_{52}=50{,}844{,}706$ and $B=a_{53}=67{,}376{,}948$.

All threshold comparisons use integers. [Unrestricted minima through width 48](binary-subset-sum-minima-through-width-48.md) · [Unrestricted minima at widths 49 through 56](the-exact-minimum-subset-sum-series-for-units-of-pisot-measure.md#unrestricted-widths-49-through-56) · [Rational generating function](the-exact-complex-poles-of-the-plastic-subset-count.md) · [Integer checks used here](verify_prime_root_index_cutoff.py)

Write $t(A,B)$ for the unique point between $1/53$ and $1/52$ where the interpolation from $B$ to $A$ meets the threshold. Explicitly,

~~~math
 t(A,B)=\frac{\log\lambda-\log(B/A)}{53\log A-52\log B}.
~~~

For $\rho$ the entire sublevel set is $(0,t(A,B))$. For every unit, the first check excludes $t\ge1/52$, and both coefficients in the interpolation on $[1/53,1/52]$ are nonnegative. Thus

~~~math
             V(45/32)=t(A,B)=0.01913102543096\ldots .
~~~

For every other class replace $A,B$ by $A+1,B+1$ to obtain the strict upper bound $V_\alpha(45/32)\le t(A+1,B+1)<t(A,B)$. The endpoint inequalities still hold with the added ones. This proves a uniform separation from the entire remaining degree list.

The same cubic attains the exact maximum for every rational $a_{56}^{1/56}<\lambda<\sqrt2$, an interval containing $1401/1000$. For each $47\le h\le55$ the verifier checks that the unrestricted minima at widths $1\le r\le h$ have $`r`$th roots at least $a_h^{1/h}$, and that $a_r^{1/r}\le a_{h+1}^{1/(h+1)}$ for $h+1\le r\le2h+1$. The successive crossing values decrease strictly from $a_{47}^{1/47}>\sqrt2$. For a rational base between the indicated endpoints choose the unique cell with $a_{h+1}^{1/(h+1)}<\lambda<a_h^{1/h}$. Equality at an endpoint is impossible for a nonintegral rational base. Concatenation in blocks of $h+1$ now covers the entire later range. The formula for $t$ uses $h+1,h,a_h,a_{h+1}$ in place of $53,52,A,B$. Strict uniqueness at the crossing follows from the unrestricted census.

It also gives an exact prime density. For any fixed $t(A+1,B+1)<c<t(A,B)$, the proportion of primes with $U_p(45/32)>c$ tends to $2/3$, including in dyadic intervals. Indeed the finite-list upper bound below forces a scalar root from the cubic class at such primes once $p$ is large. All four sign and inverse choices have a scalar root at exactly the same primes. Conversely, outside a density-zero set, any such prime has the cubic profile to within any prescribed accuracy. The cubic is irreducible and has discriminant $-23$. In its splitting group $S_3$, four of the six elements fix a root. The claim follows by Chebotarev.

## Finite computation at any positive resolution

Given an integer $L\ge2$, restrict the length defining $V$ to $[1/L,1]$, and call the resulting supremum $V^{(L)}$. A unit contributing positive length there has $K_j(\alpha)<\lambda^j<2^j$ for some $j\le L$, by affine interpolation. Two binary words at that width agree. Removing their common initial power gives a nonzero monic signed polynomial of degree at most $L-1$ with constant term $\pm1$. Enumerate these polynomials, factor them, keep the noncyclotomic irreducible factors, and compute the first $L$ counts by polynomial remainders. This gives the exact lengths as finite sums of interval lengths, and their finite maximum. Comparisons at the endpoints use integer powers of the numerator and denominator of $\lambda$. In particular

~~~math
                    V^{(L)}\le V(\lambda)\le V^{(L)}+1/L .               \tag{3}
~~~

There is a separate degree bound. The first $d=[\mathbb Q(\alpha):\mathbb Q]$ powers are independent, so $K_j(\alpha)\ge2^{\min(j,d)}$. Interpolation gives $f_\alpha(t)\ge\min(1,dt)\log2$. Consequently

~~~math
                  V_\alpha(\lambda)\le\frac{\log\lambda}{d\log2}.
~~~

In particular a strictly positive value of $V$ always admits an **exact finite calculation**. Increase $L$ until $V^{(L)}>1/L$, which terminates whenever $V>0$ by (3). Only the finite list with a strict crossing through width $L$ can now maximize. For each member pick a crossing width $j$, put $D=K_j(\alpha)/\lambda^j<1$, and choose an integer $k$ with $D^k(2/\lambda)^{j-1}<1$. For $h=mj+r$ with $m\ge k$ and $0\le r<j$, concatenation gives $K_h(\alpha)/\lambda^h\le D^m(2/\lambda)^r<1$. Thus its remaining interval $(0,1/(kj)]$ contributes exactly its length, and every other interval needed for the maximum is a finite calculation. The strict stopping comparison for $V^{(L)}$ can be implemented by computing lower rational enclosures for all $L$ in parallel.

At $\lambda=2049/2048$, the native lower bound through $L_0=4.55\cdot10^{24}$ gives $V^{(L_0)}=0$, since $\log(2049/2048)<1/2002$. In particular $V(2049/2048)\le1/L_0<2.20\cdot10^{-25}$. The same width bound in the prime field excludes **every** index $q/n\ge1/L_0$ in (1) at sufficiently large primes by applying it to the two shorter widths with nonzero coefficients. The remaining interval reaches down to zero. [Native and finite-field bounds through the stated width](an-all-prime-binary-subset-bound-through-four-septillion-positions.md)

## Transfer between algebraic units and primes

Fix $L$. For $q/n\ge1/L$ a passing index at $x$ supplies a signed relation of width at most $L$, by (1) and the same endpoint interpolation. Choose an irreducible factor $P$ vanishing at $x$ modulo $p$. Every signed word difference of width at most $L$ coprime to $P$ has nonzero integral resultant with $P$. Excluding the prime divisors of the finitely many such resultants identifies **all** the partitions through width $L$ at $x$ with those at a root $\alpha$ of $P$. A cyclotomic factor would force $x$ to have bounded order. This one $\alpha$ therefore accounts for every passing index at the same $x$ in the truncated range. The prime number theorem counts $q/n$ in any fixed subinterval by its length times $\pi(n)$ up to $o(\pi(n))$. There are finitely many intervals and polynomials at fixed $L$. Indices below $n/L$ contribute at most $1/L+o(1)$ to the fraction. This proves the upper bound in (2) at all large primes by sending $L$ to infinity.

For the reverse bound fix a contributing $\alpha$ with minimal polynomial $P$ and degree $d$. Its image in the free part of the unit group of $\mathbb Q(\alpha)$ is a nonzero vector with some coordinate gcd $g$. For every prime $q\nmid g$ and any $u^q=\alpha$, taking norms to $\mathbb Q(\alpha)$ shows $q\mid [\mathbb Q(u):\mathbb Q(\alpha)]g$. Hence the extension has degree $q$, and $P(T^q)$ is the minimal polynomial of $u$. Its independent exponent classes give (1) in characteristic zero, with log count $nf_\alpha(q/n)$. A strict crossing at some width forces $K_n(\alpha)<\lambda^n$ eventually by the same concatenation argument as above. This also bounds the anchor count at every scalar reduction.

Set $X=2^{n-1}$. For every $q$ with $f_\alpha(q/n)<\log\lambda$, choose one ordinary word per distinct endpoint at $u$. There are fewer than $\lambda^n$ choices. Each nonzero difference has absolute norm at most $n^{dq}M(\alpha)^{n-1}$ since $M(u)=M(\alpha)$. A prime where two such representatives become equal divides this nonzero integer. Summing over pairs and $q\le n$ costs at most $O_\alpha(n^4\lambda^{2n})=o(X/\log X)$ exceptional primes because $\lambda^2<2$. Outside them every indicated endpoint distinction survives wherever $P(T^q)$ has a scalar reduction. For $n/L\le q\le n$ the proportion of primes $X<p\le2X$ with even one such prime $q$ dividing $p-1$ is $O_L(1/\log n)$ by Brun–Titchmarsh and the prime number theorem. All remaining $q$ in this range have a unique root at every scalar anchor. This proves both directions of the comparison with the truncated profile there. [Norm and prime-sieve details for interleaved words](exact-interleaving-at-many-roots-of-one-slow-multiplier.md#preserving-all-the-endpoint-distinctions)

For completeness, every scalar reduction of a **fixed** nontorsion unit has order greater than $\sqrt{8p}$ outside a density-zero set of primes. For fixed $C>1$, primes in the dyad having a reduction of order at most $\sqrt X/C$ divide the norms of $\alpha^j-1$ up to that index. Their total log weight is $O_\alpha(X/C^2+\sqrt X)$ by the bound $|\mathrm N(\alpha^j-1)|\le2^dM(\alpha)^j$. An order between $\sqrt X/C$ and $4\sqrt X$ requires a divisor of $p-1$ in that interval. Ford's shifted-prime divisor bound makes this $o_C(X/\log X)$ primes. Indeed at upper argument $64X$ cover the interval by a fixed number of intervals $(y,2y]$ with $y$ comparable to $\sqrt X$, using his ordinary divisor estimate and Theorem 6. Send $C$ to infinity after taking the upper density. By Chebotarev a positive proportion of primes in every large dyad admit a scalar root of $P$. At those primes outside the preceding exceptions the fraction is within $1/L+o(1)$ of $V_\alpha(\lambda)$. Taking $L$ sufficiently large and a source within any target accuracy of $V$ proves (2) and the positive-proportion assertion. [Ford, Corollary 2 and Theorem 6](https://arxiv.org/pdf/math/0401223)

## A generating function for the unresolved small bases

Put $\lambda_j=1+2^{-j}$ and $v_j=V(\lambda_j)$ for $j\ge2$. For each fixed unit, submultiplicativity gives a native exponential rate $h_\alpha=\inf_k k^{-1}\log K_k(\alpha)$. Thus $V_\alpha(\lambda)>0$ exactly when $h_\alpha<\log\lambda$. Writing $H=\log M(\alpha)$, the native atom bound and the embedding box give $(1-e^{-2H})/2\le h_\alpha\le H$. The upper bound follows, for example, by counting endpoints in the archimedean embedding lattice of the fixed unit, giving $K_k\le C_\alpha k^d e^{kH}$. Hence **the uniform gap is equivalent to $v_j=0$ for some $j$**. Monotonicity then gives zero at every subsequent index. [Native all-width lower bound](an-explicit-all-prime-bound-for-ordinary-binary-words.md#transfer-from-a-short-collision) · [Finite-field equivalence, Theorem 4](https://arxiv.org/pdf/1810.13363#page=3)

The series $G(z)=\sum_{j\ge2}v_j z^j$ is unconditionally entire. Indeed a unit contributing at $s=\log\lambda_j$ has $H<-\tfrac12\log(1-2s)\le s/(1-2s)$. Voutier gives $H>2/\log^3(3d)$. Since $s<2^{-j}\le1/4$, the degree bound on the length gives

~~~math
                   0\le v_j\le\frac{3}{\log2}\,2^{-j}
                                      \exp(-2^{j/3}).                  \tag{4}
~~~

This controls the tail on every prescribed disk. At radius $R>0$ the ratio of successive terms of the majorant is $(R/2)\exp(-(2^{1/3}-1)2^{j/3})$. Once this is at most $1/2$, the tail is bounded by twice its first majorant term. Together with (3), every value can be computed to prescribed precision. [Voutier, Corollary 2](https://arxiv.org/pdf/1211.3110#page=4)

There is a precise Wilf-style stopping rule. Suppose a proved recurrence $\sum_{i=0}^k p_i(j)v_{j+i}=0$ with integer polynomial coefficients holds for $j\ge J$, with $p_0$ nonzero. Take an integer $N\ge\max(2,J)$ beyond the nonnegative integer roots of $p_0$. Then **$`v_N=0`$ and $M(\alpha)\ge1+2^{-N}$ for every nontorsion unit**. Indeed monotonicity gives $v_j\le C j^B v_{j+1}$ for $j\ge N$, since $|p_0(j)|\ge1$ there and $\sum_{i>0}|p_i(j)|\le Cj^B$. Iteration multiplies the bound at $N+m$ by at most $\exp(O_{N,C,B}(m\log(2m)))$. Equation (4) forces the product to zero. Thus a proved recurrence gives a numerical margin directly from its onset and first coefficient. Equivalently a polynomial growth bound for $G(R)$ along an unbounded sequence of positive radii forces $G$ to be a polynomial by coefficient positivity. Establishing either property for these coefficients remains open.

For the original Gram determinant test, a bound at a single argument would suffice. Write $R(P)=\Delta_{d^2}(P)/\Delta_{d^2-1}(P)$ for an admissible polynomial of degree $d$. If one proves $\sum_P(q/R(P))^{d^2}\le C$ for some $q>1$, every $P$ with $R(P)\le u$ at a chosen $1<u<q$ must have $d^2\le\log\max(1,C)/\log(q/u)$. Each such polynomial contributes at least $(q/u)^{d^2}$ to that sum. The established tail for this determinant series holds on the closed unit disk. Extending its bound to one $q>1$ is still open. [Degree series, explicit remainder and stopping rule](a-finite-degree-cutoff-from-one-arc-of-the-determinant-series.md)
