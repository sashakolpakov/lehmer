# The first extra collision and the growth of a slow prime word

Let $p$ be an odd prime, $Q=\log p$, $n=\lceil\log_2 p\rceil$, and $x\in\mathbb F_p^\times$ of multiplicative order at least $n$. At width $k$ use independent fair bits on $1,x,\ldots,x^{k-1}$. Write $Y_k(x)$ for the number of distinct sums, $L_k(x)$ for minus the logarithm of the largest endpoint probability, and $g=(\log Y_n(x))/n$. All limits below have $p\to\infty$.

Suppose for some fixed $0<\eta<2\log 2$ that
~~~math
                 g\le (2\log 2-\eta)\frac{\log\log n}{\log n}.          \tag{1}
~~~
At **every** such sufficiently large prime there is a monic irreducible nontorsion unit polynomial $P$ with $P(x)=0\bmod p$ such that, for each fixed $0<\epsilon<1$, the binary words have exactly the same partition by endpoint at $x$ and at a complex root $\alpha$ of $P$ through width $\lfloor(1-\epsilon)Q/g\rfloor$. The selected $P$ is independent of $\epsilon$. The factor $2$ in (1) uses the squared coefficient norm of the signed difference word. The optimal constant in (1) is unknown. [Reflected resultant estimate (3)](../../research/lehmer-mahler-measure/exact-word-relations-from-a-reflected-resultant-bound.md#evaluating-a-bounded-word-on-a-full-conjugacy-class) · [Previous all-prime and density-one width bounds](../../research/lehmer-mahler-measure/how-long-the-full-binary-partition-lifts-at-a-slow-prime-multiplier.md)

There is a sharp asymptotic in the smaller range $g=o(\log\log n/\log n)$. Put $H=\log M(\alpha)$. The first width $K$ admitting two words equal at $x$ and different at $\alpha$ satisfies $KH/Q\to1$. The support and even its largest atom give the same limiting profile:
~~~math
 \frac{\log Y_{\lfloor tQ/H\rfloor}(x)}{Q},\quad
 \frac{L_{\lfloor tQ/H\rfloor}(x)}{Q}
               \ \longrightarrow\ \min(t,1)\qquad(t>0).                \tag{2}
~~~

This can be measured entirely in $C_p$. Fix $0<a<1$. Let $T_a$ be the first width with at least $p^a$ distinct sums and $U_a$ the first width at which every endpoint has probability at most $p^{-a}$. Then $T_a\sim U_a\sim aQ/H$. In particular $U_{2/3}/T_{1/3}\to2$, and at width $\lfloor tT_{1/2}\rfloor$ both logarithms in (2), divided by $Q$, tend to $\min(t/2,1)$. These assertions concern logarithmic sizes and masses. The estimate $Y_k=p^{1-o(1)}$ allows some residues to be missing.

## Lifting the signed differences

Use the marked polynomial from the inverse bound for the full binary support. Write $d=\deg P$, $z=d/n$, $v=\log(1/g)$, and $b=v-\log v-C$ with the absolute constant for the exponent three in that bound. We have
~~~math
               H+zb\le g+O(g^3),\qquad P(x)=0\pmod p.                  \tag{3}
~~~
In particular $H=O(g)$ and $z=O(g/v)$. If $W$ is a signed word of width $m$ with $P\nmid W$ and $W(x)=0\bmod p$, its nonzero integral resultant with $P$ is divisible by $p$. For $m=\lfloor(1-\epsilon)Q/g\rfloor$, the reflected resultant bound gives
~~~math
 \frac1n\log|\mathop{\rm Res}(P,W)|
 \le\frac mn H+\frac z2\log m+
       \frac z2\log\!\left[C'\left(1+\frac md(\log(2m)+H)\right)\right]
 \le\frac mn H+\frac z2\log n+o(1).                                   \tag{4}
~~~
For the last inequality $\log m\le\log n+v+O(1)$. Also $g\ge(\log 2)/n$ because the support contains at least two residues. Thus $\log\log(2m)=O(\log\log n)$, $zv=O(g)$, and $z\log(1/z)=O(g)$ for small $g$. Finally $z\log\log n=o(1)$ throughout (1). These estimates also bound the logarithm of $m/d$ occurring in (4). [Marked polynomial and the joint degree-height bound (1)](how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md)

In (1) we have $v\ge\log\log n-\log\log\log n-O(1)$, so $b\ge(1-o(1))\log\log n$. Consequently $g\log n/(2b)\le\log2-\eta/2+o(1)$. The right side of (4) is at most
~~~math
       \max\!\left(\frac mn,\frac{\log n}{2b}\right)(g+O(g^3))+o(1)
                   \ <\ Q/n
~~~
for sufficiently large $p$, since $(m/n)g\le(1-\epsilon)Q/n$ and $Q/n\to\log2$. This contradicts divisibility by $p$. Every modular equality therefore lifts, and every native equality reduces since $P(x)=0\bmod p$. Padding with zero digits gives the claim at all smaller widths.

There is a weight bound with **no restriction (1)**. For every sequence with $g\to0$ and order at least $n$, keep the same $P$ from (3). For fixed $0<\epsilon<1$ and $0<\eta<\log2$, every signed return of width at most $(1-\epsilon)Q/g$ and weight at most
~~~math
                 \exp\!\left((\log2-\eta)\frac{\log(1/g)}{g}\right)
~~~
is divisible by $P$. Here weight counts the nonzero coefficients. Indeed with weight $w$ the elementary norm bound is $w^d\exp((m-1)H)$. In the last maximum argument replace $(\log n)/(2b)$ by $(\log w)/b$. Since $b/v\to1$, this gives a bound strictly below $Q$ on the logarithm of a nonzero resultant. Thus any two modularly equal words with *different* native sums must differ in more than this many positions at those widths. This extends the earlier sparse transfer at width $n$ and weight $\exp(c/g)$.

More precisely, for each fixed $K>0$ use (3) with the original error $O_A(g^A)$ for any $A>K+1$, and write $b_A=v-\log v-C_A$. All signed differences with both
~~~math
         m\le(1-g^K)Q/g,\qquad \log w\le(1-g^K)(Q/n)b_A/g
~~~
lift. Indeed the log norm is at most $(1-g^K)(Q/g)(H+zb_A)<Q$. The unknown absolute constants in the inverse bound affect the onset of this asymptotic test.

## Locating the first new collision

More generally the profile (2) and the assertion on $K$ hold for any marked sequence of monic irreducible nontorsion unit polynomials with $H\to0$ and
~~~math
                  d\log(2+Q/H)=o(Q).                                   \tag{5}
~~~
In the smaller range stated above, (3) gives $d\log n=o(n)$. Voutier's bound $H>2/\log^3(3d)$ gives $\log(2+Q/H)=O(\log n)$, since $d\le n$ eventually. This proves (5). [Voutier, Corollary 2](https://arxiv.org/pdf/1211.3110#page=4)

For any marked polynomial, the elementary resultant bound $|\mathop{\rm Res}(P,W)|\le m^d\exp((m-1)H)$ protects the full partition as long as its right side is below $p$. Thus (5) protects every width through $\lfloor(1-\epsilon)Q/H\rfloor$. At a complex root the finite largest-atom inequality gives
~~~math
       \log Y_m(\alpha)\ge L_m(\alpha)\ge m J(H),\qquad
                    J(H)=\tfrac12(1-e^{-2H})\sim H .
~~~
At $m=\lceil(1+\epsilon)Q/H\rceil$ this supplies more than $p$ native endpoints. Two of them must coincide modulo $p$, proving $KH/Q\to1$. [Finite native atom estimate (1)](../2026-12-14/how-the-finite-determinant-ratios-bound-every-binary-sum-fiber.md)

For the matching upper bound on native support, the absolute value of the endpoint at a conjugate $u$ is at most $m\max(1,|u|)^{m-1}$. Partition each real coordinate, and the real and imaginary coordinates of one representative of each complex pair, into half-open intervals of length $1/2$. Two native endpoints in the same box would differ by an algebraic integer all of whose conjugates have modulus less than one, hence they would agree. The number of boxes meeting the product of these coordinate ranges is at most $(6m)^d e^{(m-1)H}$. This gives $\log Y_m(x)\le\min(Q,mH+d\log(6m))$ by reduction.

At $m=\lfloor tQ/H\rfloor$ with $0<t<1$ the partitions agree, and these upper and lower bounds prove (2). For $t\ge1$, adding independent bits cannot decrease the support or increase the largest atom. Apply the lower bound at each fixed $1-\epsilon$ and then let $\epsilon$ decrease to zero. The upper bound is $Q$. Monotonicity and the continuity of $\min(t,1)$ give uniform convergence for all $t\ge0$. Use a finite grid on $[0,1]$, with the empty word at zero; beyond one the lower bound at one and the upper bound $Q$ suffice. They also give the statements about the first crossing of any fixed exponent $a\in(0,1)$. Every Rényi entropy of nonnegative order, with the usual endpoint conventions at zero and infinity, is between the two quantities in (2), so the same profile holds for it.

A finite error bound also follows. Set $U=Q/H$, $\theta=d\log(6(U+1))/Q$ and assume $\theta<1$, $U\ge1$. For every integer $k\ge0$ and every Rényi entropy $E_k$ of the modular word,
~~~math
  \left|\frac{E_k}{Q}-\min(k/U,1)\right|
       \le \theta+1-J(H)/H+1/U .                                      \tag{A}
~~~
The norm bound protects the partition to $k_0=\lfloor(1-\theta)U\rfloor$. Up to that width use the native atom bound. Thereafter use the atom bound at $k_0$ and monotonicity. For the upper bound use the support box through $U$ and the group size after $U$. The same proof replaces $1-J(H)/H$ by $Ce^{-c/H}$ for all sufficiently small $H$, using the all-width native largest-atom estimate with $c=\pi^2\log(2)/8$. [High Fourier moments, equation (5)](../../research/lehmer-mahler-measure/total-variation-cutoff-at-degree-one-primes-of-a-fixed-algebraic-unit.md#high-fourier-moments-and-disjoint-complete-binary-sums)

The first extra collision also isolates its marked root. Under (5), a signed $W$ witnessing this first collision has $p\mid\mathop{\rm Res}(P,W)$ and $\log|\mathop{\rm Res}(P,W)|\le K H+d\log K=(1+o(1))Q$. Hence $p^2$ cannot divide that resultant, and
~~~math
                  \gcd(P\bmod p,W\bmod p)=X-x
~~~
with monic normalization, even if $P\bmod p$ has repeated factors. Indeed multiplication by $W$ on $\mathbb Z[X]/P$ has determinant the resultant and its nullity modulo $p$ is the degree of this gcd. Smith normal form gives divisibility by $p$ to that degree.

More generally at any $s$ distinct scalar roots of $P\bmod p$, record the $s$ endpoints of the **same** binary word jointly. If a difference of distinct native values vanishes at all $s$, its resultant is divisible by $p^s$. The joint support has at most $p^s$ values. The same norm and pigeonhole bounds now give first extra collision width $(1+o(1))sQ/H$ and profile (2) with $sQ$ in place of $Q$, for the joint reading. The errors under (5) are uniform even for varying $s$: $d\log(6(sQ/H+1))/(sQ)$ is at most the corresponding error at $s=1$, since $\log(6(1+t))/t$ decreases. Thus in the small-$`g`$ regime a slow reading at one scalar root supplies collision-time information at every subset of roots of its selected polynomial.

The joint argument applies to every monic divisor $D$ of $P\bmod p$ of degree $s$, using the additive group of $\mathbb F_p[X]/D$ of size $p^s$. It also applies to a scalar lift in $\mathbb Z/p^s$ whenever the marked root lifts as a root of $P$. Indeed the evaluation ideal $I$ in the integral power order then has index $p^s$, since constants map onto this cyclic ring. For a nonzero $W(\alpha)\in I$, the principal ideal it generates is contained in $I$, so $p^s$ divides its norm. In the range (5), $p$ eventually misses the discriminant: Hadamard on the root Vandermonde gives $|\mathrm{disc}(P)|\le d^d e^{2(d-1)H}<p$ since (5) gives $d\le Q$ eventually and $d\log d=o(Q)$. At such simple roots Hensel lifting supplies all cyclic lifts. For the first-collision and entropy bounds in a group of size $p^s$, it already suffices to have $d\log(6(sQ/H+1))=o(sQ)$ and $H\to0$, whatever the rate of the original $g$. This holds for the marked source from (3) if $g\to0$ and $g\log n/[s\log(1/g)]\to0$, by Voutier and $d=O(ng/\log(1/g))$. Taking $D=P\bmod p$ always supplies the case $s=d$.

## Predicting when the last residue is reached

There is a stronger finite-group conclusion after a prime sieve. In the dyad $X<p\le2X$ prescribe any positive bound $s_X=o(\log\log\log X/\log\log X)$ on the observed $g$. Outside a fraction tending to zero of the dyad's primes, **simultaneously for every multiplier with order at least $n$ and $g\le s_X$**, let $T_{\rm all}$ be the first width with all $p$ subset sums present. Then
~~~math
                T_{\rm all}=(2+o(1))T_{1/2}.                            \tag{6}
~~~
For every fixed $0<\delta<1$, at $\lfloor(2-\delta)T_{1/2}\rfloor$ the occupied fraction tends to zero. At $\lceil(2+\delta)T_{1/2}\rceil$ the probability of each individual residue is $(1+o(1))/p$, uniformly over the residues and marked multipliers.

Indeed (3) gives $H\le C s_X$ and $d\le D_X=\lceil C(\log X)s_X/\log(1/s_X)\rceil$ for an absolute $C$ and all large $X$. Then $(D_X+1)\log\log X=o(\log X)$. For example, $s_X=o(\log\log\log X/\log\log X)$ gives $\log(1/s_X)\ge(1-o(1))\log\log\log X$. The simultaneous pointwise mixing estimate for prime reductions applies at all such sources. Choose a parameter $\eta_X\to0$ with $(Cs_X)^3+(D_X+1)\log\log X/\log X=o(\eta_X)$ and $\eta_X\log X/\log\log X\to\infty$. It omits $O(X^{1-c\eta_X})=o(X/\log X)$ primes. Its pointwise estimate applies above width $(1+o(1))Q/H$, with an error in relative probability tending to zero. The all-prime profile gives $T_{1/2}=(1+o(1))Q/(2H)$ and the vanishing occupied fraction below the transition. The use of a common envelope $s_X$ makes all error bounds uniform over its marks. [Simultaneous pointwise mixing, equation (1)](../../research/lehmer-mahler-measure/simultaneous-pointwise-mixing-at-prime-reductions-of-small-measure-units.md)

## A restriction on possible counterexamples using only the finite group

If the uniform Mahler gap fails, choose nontorsion units $\alpha_i$ with $H_i=\log M(\alpha_i)\to0$. For each fixed $i$ there are arbitrarily large primes splitting its minimal polynomial at which all its roots have order greater than $p^{1/3}$. Indeed primes splitting the fixed splitting field have positive density. In a dyad $X<p\le2X$, a smaller order forces $p$ to divide the product of the nonzero resultants with $T^j-1$ for $j\le(2X)^{1/3}$. Its logarithm is $O_{\alpha_i}(X^{2/3})$, so these primes have density zero. Choose one split prime $p_i$ sufficiently large that $d_i\log(6n_i)=o(n_iH_i)$ along the sequence and (5) holds. Also require $n_i^{d_i} e^{(n_i-1)H_i}<p_i$, possible for each sufficiently late $i$ since $H_i<\log2$. Then the partition at the natural width is the native one. The two native bounds give $g_i/H_i\to1$. [Splitting-prime order argument](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md#one-prime-one-root-and-two-choices-of-width)

Hence any failure supplies high-order multipliers with $g_i\to0$ for which the following both hold, with no source polynomial needed to state or measure them:
~~~math
     \frac{g_i T_{1/2}}{\log p_i}\to\tfrac12,\qquad
     \frac{\log Y_{\lfloor tT_{1/2}\rfloor}(x_i)}{\log p_i},\quad
     \frac{L_{\lfloor tT_{1/2}\rfloor}(x_i)}{\log p_i}
                        \to\min(t/2,1)\quad(t>0).                       \tag{7}
~~~
Conversely, any sequence with $g_i\to0$ at these orders gives nontorsion units with $H_i\to0$ by (3). Thus ruling out low rates just among sequences with (7) suffices for the unrestricted gap. The construction in this paragraph only requires (5) and does not imply that every failure supplies $g_i=o(\log\log n_i/\log n_i)$. A uniform positive lower bound for the rates in (7) remains open.

The witnesses in (7) can also be required to cover the field at $(2+o(1))T_{1/2}$ and to have the pointwise probability estimate above for every fixed $\delta>0$. For each source let $\delta_i>0$ be the density of completely split primes in its fixed splitting field. Choose the dyads $X_i$ sufficiently large, in addition to the preceding requirements, that their split primes of order above $p^{1/3}$ on all roots have proportion at least $\delta_i/2$. Take, for instance, $\eta_i=\sqrt{H_i}$ after discarding a finite prefix. Increase $X_i$ so that $(d_i+1)\log\log X_i/\log X_i=o(\eta_i)$ and $\eta_i\log X_i/(\log\log X_i+|\log\delta_i|)\to\infty$. Apply the same simultaneous mixing theorem along these dyads with degree cap $d_i$ and height cap $H_i$. The exponents guarantee the omitted fraction is $o(\delta_i)$, so a split high-order prime survives for each sufficiently large $i$. This argument uses the actual degrees of the chosen sources and does not impose a relation between $g_i$ and $\log\log n_i/\log n_i$.

## A two-width test with integer comparisons

The extra premise in this equivalent finite-group problem concerns only one additional width. At each prime and multiplier of order greater than $p^{1/3}$, form $Y=Y_n(x)$ and compute
~~~math
 m=\min\{k\ge1:Y^k\ge p^n\},\qquad
 h=\max\{j\ge0:Y^j\le2^n\},\qquad B=2^h .
~~~
Let $C_m$ be the largest number of length-$`m`$ binary words with one common endpoint in $C_p$. **It suffices to prove a fixed positive exponential rate at width $n$ just for the marks which pass**
~~~math
                        p^{B-1}C_m^{B}\le2^{mB}.                        \tag{8}
~~~
Concretely, the remaining theorem in this formulation asks for a constant $a>0$ such that $Y\ge e^{an}$ at every sufficiently large prime for each of these marks. No algebraic polynomial occurs in (8).

To see the equivalence, the gap gives the positive rate at all these orders by (3). If the gap fails, take the split high-order prime construction above, enlarging each dyad further. For its fixed source we can arrange $d_i\log(6n_i)/(n_i H_i)$, $\theta_i$ in (A), and $1/U_i$ all less than $e^{-2c/H_i}$. Native partitions and the sharp native atom bound then give $g_i/H_i=1+O(e^{-c/H_i})$. In (A) one may replace $kH_i/Q_i$ inside the minimum by $kg_i/Q_i$ at a cost $O(e^{-c/H_i})$ uniformly in $k$, since scaling its argument by a factor near one changes the clipped function by at most the relative scale error. Consequently for each fixed $b<c$ the discrepancy for all entropies at all widths is at most $e^{-b/g_i}$ for all sufficiently late $i$. The fixed-source construction of a normalized profile and cutoff on split prime dyads is recorded in the earlier work. Here the comparison uses the measured rate $g_i$ with an exponentially small tolerance. [Earlier fixed-source dyads and native Fourier estimate](../../research/lehmer-mahler-measure/total-variation-cutoff-at-degree-one-primes-of-a-fixed-algebraic-unit.md#slowly-growing-prime-cycle-times)

Now $m=\lceil Q/g_i\rceil$ and $1/B\ge\exp[-(\log2)^2/g_i]$. Choose $(\log2)^2<b<c$. At this one width the min-entropy is at least $(1-1/B)Q$, which is exactly (8) after writing the largest probability as $C_m/2^m$. These marks thus pass (8) while $g_i\to0$. They also obey a **single-width** integer test if only the observed fibers at the original $n$ are available. In fact native transfer there gives $L_n/n\ge H_i(1-Ce^{-c/H_i})$, whereas $g_i/H_i=1+O(e^{-c/H_i})$. For the largest original fiber $C_n$ this implies
~~~math
                         Y^{B-1}C_n^B\le 2^{nB}.                         \tag{9}
~~~
Indeed the relative loss from $\log Y$ to $L_n$ is $O(e^{-c/H_i})<1/B$ eventually. A positive rate proved for all marks passing (9) alone would already suffice, as would a positive rate just for marks passing both (8) and (9). The restriction (9) refers only to the number of distinct subset sums and the maximal fiber size of that same cube. A proof of the asserted positive rate on this restricted set remains open.
