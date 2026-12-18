# How many rare binary Fourier frequencies fit a fixed total loss

Let $P$ be the fixed monic minimal polynomial of a nontorsion algebraic unit $\alpha$, with $0<H=\ln M(P)<\ln2$. At every prime with a root $x$ of $P$ modulo $p$, put $n=\lceil\log_2 p\rceil$. For the fair subset sum of $1,x,\ldots,x^{n-1}$ let

~~~math
 U(h)=\prod_{j=0}^{n-1}|\cos(\pi h x^j/p)|,\qquad
 N(L)=\#\{h\in\mathbb F_p:-\ln U(h)\le L\}.
~~~

These are the actual Fourier amplitudes at the original word length. Write $u$ for the number of conjugates of modulus one, counting both members of a complex pair. For $t\in\mathbb R/\mathbb Z$ define $\psi(t)=-\ln|\cos(\pi t)|$, with value $+\infty$ at $1/2$. Let $A$ be the infimum of $\sum_{j\in\mathbb Z}\psi(v_j)$ over nonzero bilateral phase sequences $v$ satisfying the recurrence $P(S)v=0$ modulo one, with $S$ the forward shift. The infimum of an empty family of finite actions is infinity.

**Fixed loss.** If $P$ has no unit-circle conjugate, $0<A<\infty$. At every fixed $L>0$ the count satisfies

~~~math
 N(L)\asymp_{P,L} p\,e^{-nH}n^{\lceil L/A\rceil-1}.                    \tag{1}
~~~

A new power of $n$ enters only when the budget strictly exceeds the corresponding multiple of $A$. If $P$ has a unit-circle conjugate then $A=\infty$ and $`N(L)\asymp_{P,L}p\,e^{-nH}n^{-u/2}`$ at every fixed $L>0$, as in the earlier fixed-threshold theorem. That theorem allowed an unspecified polynomial factor for hyperbolic units. [Fixed-threshold estimates and shrinking ellipsoids](../2026-12-12/counting-large-binary-fourier-amplitudes-at-a-fixed-algebraic-unit.md)

**Growing loss.** For every sequence $L\to\infty$, $L=o(n)$, at all reducing roots,

~~~math
 \frac{\ln\big(N(L)/(p e^{-nH}n^{-u/2})\big)}
 {L\ln(n/L)}\longrightarrow\frac1A ,                                   \tag{2}
~~~

where $1/\infty=0$. Thus the auxiliary factor in the upper bound is $\exp(o(L\ln(n/L)))$ for every Salem unit. Formula (2) also allows the cutoff to grow arbitrarily slowly. A related entropy law for the bounded one-site energy $1-\cos(2\pi t)$ takes the width limit first at fixed energy density. Here the potential is the logarithm of the original binary amplitude and the total loss may be fixed. [Bounded-potential entropy law](../../research/lehmer-mahler-measure/the-entropy-of-slow-modes-at-reductions-of-an-algebraic-unit.md#the-first-order-term-at-the-endpoint)

## Local cost of an integer recurrence error

Write the phases as representatives $v_j\in[-1/2,1/2]$. The integers $b_i=\sum_{h=0}^dP_hv_{i+h}$, $d=\deg P$, belong to a fixed finite alphabet. Finite bilateral action implies $v\in\ell^2(\mathbb Z)$ because $\psi(t)\ge\pi^2t^2/2$ on the centered interval. Its integer error sequence is square summable and therefore finitely supported. With the forward-shift Fourier convention, the transform of $v$ is $B(z)/P(z)$ for an integer Laurent polynomial $B$. A homogeneous square-summable solution is zero. A nonzero error also requires some $`|v_j|\ge1/\|P\|_1`$, giving a strictly positive action lower bound.

If $P$ has a neutral root, square integrability forces $B$ to vanish there. Irreducibility and monicity give $B/P\in\mathbb Z[z,z^{-1}]$, and the centered integer coefficients must all be zero. In the hyperbolic case $B/P$ has exponentially decaying Laurent coefficients because $1/P$ is analytic on an annulus about the circle. A finite-action nonzero orbit exists even with the logarithmic singularity: take the Laurent coefficients of $1/P$, reversing indices as needed, and multiply by a common positive integer clearing the denominators of the finitely many algebraic numbers $1/P'(z)$ at the roots. Partial fractions and the unit property make every resulting coefficient an algebraic integer. None is a nonintegral half-integer. The coefficients decay and cannot all be integers, as $D/P$ is not a Laurent polynomial for nonzero constant $D$. Their reductions give a nonzero orbit with finite binary action. [Full construction for the binary potential](../2026-12-12/how-the-deficit-in-ordinary-collision-growth-forces-bulk-fourier-energy.md#strict-deficit-at-a-fixed-unit-with-no-neutral-conjugate) · [Homoclinic points for algebraic actions, Lind and Schmidt](https://sites.math.washington.edu/~lind/Papers/HomoclinicPoints.pdf)

For each fixed $0<a<A$ there exists $R=R(P,a)\ge d$ such that any nonzero error at $i$ costs more than $a$ on $[i-R,i+R]$, provided the whole interval of sites is observed. Otherwise translate the error to zero and take a diagonal limit on growing intervals. The nonzero integer at the center can be kept fixed on a subsequence. Lower semicontinuity of $\psi$ gives total bilateral action at most $a$. Finite action excludes the two half-integer endpoints, so the limiting centered sequence defines a nonzero orbit, a contradiction.

Choose a maximal collection of interior nonzero errors with mutually disjoint radius-$`R`$ intervals. If there are $j$ centers, the loss exceeds $ja$ whenever $j>0$. Every other error lies either within $2R$ of a center or within $O_P(R)$ sites of the ends. For a fixed choice of centers at most $C^{j+1}$ error strings occur, where $C=C(P,a)$. Thus the number of strings with a given $j$ is at most $C^{j+1}\binom nj$.

For a hyperbolic source the infimum $A$ is attained and isolated. For any fixed $A<C<2A$ choose $C/2<a<A$. A bilateral orbit of action at most $C$ has no two disjoint radius-$`R`$ intervals centered at nonzero errors. Translating one error to zero leaves every other error in $[-2R,2R]$. Only finitely many strings are possible, and each has at most one square-summable real inverse under $P(S)$. Thus there are finitely many such nonzero orbits up to translation. Applying this to a minimizing sequence proves both assertions.

## Counting frequencies with one error string

Use the real embedding coordinates for $K=\mathbb Q(\alpha)$ and put $O=\mathbb Z[\alpha]$, $I=\ker(O\to\mathbb F_p)$ at $x$. Characters of the reduction are $I^\vee/O^\vee$ under the trace pairing. Differences of phases with the same string satisfy the exact homogeneous recurrence; they have the form $`\mathop{\mathrm{Tr}}(c\alpha^i)`$ with $c\in I^\vee$ by solving the rational trace system on the first $d$ sites. The residues on the power basis characterize membership in the trace dual. Inverting the fixed Vandermonde on the first and last $d$ sites bounds $|\sigma c|\max(1,|\sigma\alpha|^{n-1})$ by a constant depending only on $P$, since all phase differences are bounded by one. A nonzero lattice difference has absolute norm $\gg_P 1/p$, as $c I\subset O^\vee$. After the indicated scaling the box has bounded size and the lattice separation is $\gg_P(p e^{-nH})^{-1/d}$ in the maximum norm. Consequently each string contains $O_P(p e^{-nH})$ frequencies for every sufficiently large reducing prime.

We also use a lower count valid around any specified torus orbit, with a fixed small tolerance $r>0$ in the Euclidean norm of the $n$ phase displacements. In each embedding take side scale
~~~math
 R_\sigma=\left(\sum_{i=0}^{n-1}|\sigma\alpha|^{2i}\right)^{-1/2}.
~~~
The product of the scales in real dimension $d$ is $V_n\asymp_P e^{-nH}n^{-u/2}$. Scale $I^\vee$ by their reciprocals, applying the same scale to the two coordinates of each complex place. Its covolume is $\asymp_P(pV_n)^{-1}$, and the norm bound gives first minimum $\gg_P(pV_n)^{-1/d}$. Minkowski's second theorem bounds its last minimum, hence its covering radius, by $O_P((pV_n)^{-1/d})$. This tends to zero because $H<\ln2$. Every translate of a fixed cube of sufficiently small side proportional to $r$ therefore contains $\gg_{P,r} pV_n$ lattice points, by Voronoi cell volumes. The real trace map parametrizes every torus orbit from its first $d$ phases. Differences from the center in the cube have total squared trace displacement at most $r^2$ by the definition of $R_\sigma$. Distinct lattice points give distinct characters if $r<1/4$, since otherwise their first $d$ trace differences would be integers of magnitude less than one. This proves the lower count. In particular the zero orbit gives this many frequencies at arbitrarily small fixed positive loss. [Trace dual and scaled minimum estimates](../2026-12-12/counting-large-binary-fourier-amplitudes-at-a-fixed-algebraic-unit.md#a-shrinking-annulus-with-an-asymptotic-constant)

## Separated translates of a finite-action orbit

Suppose $P$ is hyperbolic. Choose a nonzero finite-action orbit with centered real representative $w$ and action $A(w)<A+\epsilon$. Its coefficients decay exponentially and stay a positive distance from the half-integers. Place a subset $J$ of centers on a grid of fixed sufficiently large spacing $D$, with a fixed nonintegral observation of each translate of $w$ inside the word. The sum of the translates modulo one is another orbit. Its loss on the word is at most $(A+2\epsilon)|J|$. Indeed, on all integers assigned to a nearest occupied center compare with that center alone. The other translates have total absolute size uniformly smaller than half the margin from the singularity when $D$ is large. Their sum in absolute value over all assigned integers is at most $|J|\sum_{|i|\ge D/2}|w_i|$, since each nonnearest term is in the tail of its own translate. The periodic potential has bounded derivative in these neighborhoods. At an observation attached to a center where two sets differ, the main difference exceeds the sum of the tails by a fixed positive amount for large $D$. Thus the two orbits are separated uniformly in maximum phase distance on the word.

Take the translated neighborhoods from the preceding section with fixed sufficiently small $r$, so they are disjoint and stay away from the singularity. Their extra loss is $O_{P,w}(r\sqrt{|J|}+r^2)$. Away from the half-integers one has $|\psi'|\le C\sqrt{\psi}$ and the second derivative is bounded on a slightly larger closed neighborhood. Apply Taylor's theorem and Cauchy–Schwarz. Each neighborhood supplies $\gg_{P,w,r}pV_n$ frequencies.

For fixed $L$ take any nonnegative integer $j$ with $jA<L$. Choose $\epsilon,r$ small enough that all sets $J$ of size $j$ are admissible. There are $\gg_{P,L}n^j$ for large $n$. Conversely the string count, with $a<A$ sufficiently close, gives $O_{P,L}(p e^{-nH}n^{\lfloor L/A\rfloor})$. This proves (1) off the critical losses. At a neutral source take $a>L$ so that only boundary errors remain. For each of the boundedly many strings, phase differences have squared norm $O_L(1)$. Summing the inverse Vandermonde bounds over all successive $d$-site windows gives $|\sigma c|\ll_{P,L}R_\sigma$, since the sums of the powers $|\sigma\alpha|^{2i}$ through $n-d$ and $n-1$ are comparable. Packing in these coordinates gives $O_{P,L}(pV_n)$, matching the lower count at zero.

For growing $L=o(n)$ the upper bound is
~~~math
 N(L)\le C p e^{-nH}\sum_{j\le L/a}C^{j}\binom nj .
~~~
The logarithm of the sum is at most $(1/a+o(1))L\ln(n/L)$. The omitted factor $n^{u/2}$ costs $O_P(\ln n)=o(L\ln(n/L))$. For $A=\infty$ let $a\to\infty$ and use the lower count at zero. For finite $A$ take $j=\lfloor L/(A+3\epsilon)\rfloor$. The extra loss of a neighborhood is $O_{P,w}(\sqrt j+1)$, and choosing $j$ from $n/D+O(1)$ centers gives log count at least $(1/(A+3\epsilon)+o(1))L\ln(n/L)$ beyond the factor $pV_n$. Let $\epsilon\downarrow0$ and $a\uparrow A$ for (2).

## What happens at exactly a multiple of the minimum action

For $L=kA$, $k\ge1$, the lower polynomial exponent is exact. Choose $a<A$ so close that $L/a<k+1$. At most $k$ disjoint centers occur. Strings with fewer centers already give $O_{P,L}(p e^{-nH}n^{k-1})$. For $k$ centers let $g$ be the smallest gap between successive centers or between an end center and the corresponding end of the word. For each fixed $g$ there are $O_k(n^{k-1})$ such tuples, by specifying which gap equals $g$. Bounded $g$ gives the required count.

For large $g$, collect the errors within $2R$ of each center into one packet. Each packet is nonempty. Remaining errors lie within a fixed distance of the endpoints. Each interior packet is a translate of one of finitely many bounded integer lists. Convolve it on the full line with the exponentially decaying inverse of $P(S)$ to obtain a real sequence $w^{(l)}$ with exactly that error packet. Its exponential tail bound is uniform over the list types. Subtract all these real solutions from the centered observations. On deleting a fixed number of sites at both ends the remainder obeys the exact homogeneous recurrence. It is bounded there and decays from the two ends: its absolute value at any site at distance $t$ from both ends is at most $Ce^{-ct}$. Use the first $d$ consecutive sites to bound the coefficients of all root modes and the last $d$ sites to bound their terminal amplitudes. Contracting modes decay from the left and expanding modes decay from the right.

On the interval of radius $\lfloor g/3\rfloor$ about each center $l$, the centered observations therefore differ from $w^{(l)}$ by $O(e^{-c'g})$. The observations stay a fixed distance from half-integers because their total loss is at most $L$. For sufficiently large $g$ the same holds for each $w^{(l)}$, using its small tails outside its interval. If this sequence were integer valued, it would vanish throughout the comparison interval by closeness to the centered observations and outside it by exponential decay. Its error packet would be empty. Thus its reduction is nonzero and its total action is at least $A$. Its tail outside its interval costs $O(e^{-c''g})$. Comparing the potentials inside costs $O(g e^{-c'g})$ by a bounded derivative. The $k$ disjoint intervals thus consume at least $kA-Ce^{-c_1g}$ of the loss.

Only $O(e^{-c_1g})$ loss is left at the ends. The first and last $d$ centered readings each have magnitude $O(e^{-c_2g})$. Within a single string the homogeneous differences of these readings are therefore in a box of side $O(e^{-c_2g})$ after the two endpoint Vandermonde scalings. The separation estimate gives at most $C(1+p e^{-nH}e^{-c_3g})$ frequencies per string. Sum over the boundedly many strings for each center tuple. The additive ones cost $O(n^k)$, absorbed since $p e^{-nH}$ grows exponentially. The exponential terms cost $O(p e^{-nH}n^{k-1}\sum_{g\ge0}e^{-c_3g})$. This gives the upper bound at equality, and the lower bound with $j=k-1$ was proved above.

## Independent ordinary words and high powers of the Fourier product

For an integer $m\ge1$ define $h_m$ as the limiting exponent $-n^{-1}\ln(p^{-1}\sum_h U(h)^{2m})$ along the reducing primes. It is the collision exponent of a sum of $m$ independent copies of the ordinary word. The limit exists because each nonzero native difference of these sums has absolute norm at most $(mn)^d e^{(n-1)H}<p$ eventually for fixed $m$. Thus all collisions agree with those over $\mathbb Z[\alpha]$, and concatenating independent zero differences makes the native collision probability supermultiplicative in the width. Then
~~~math
 \lim_{m\to\infty}-\frac1{2m}\ln(H-h_m)=A,                              \tag{3}
~~~
with $-\ln0=+\infty$. In the presence of a neutral conjugate $H-h_m$ is smaller than every fixed exponential in $m$, allowing equality. For a hyperbolic unit the excess is positive and its exponential rate is exactly the threshold in (1).

The lower count at zero gives $h_m\le H$. For each fixed $a<A$, choose a maximal disjoint collection of centers for every error string, breaking ties in order. Every frequency with that string has loss at least $ja$ for $j$ centers, regardless of the budget. Summing the binomial string counts gives
~~~math
                   H-h_m\le \ln(1+C(P,a)e^{-2ma}).
~~~
For finite $A$ the grid neighborhoods have loss at most $(A+2\epsilon)j+O_{P,w}(\sqrt j+1)$. At each fixed $m$ the last term costs $o(n)$ in the log moment. Summing over all grid subsets before letting $n\to\infty$ gives $H-h_m\ge D^{-1}\ln(1+e^{-2m(A+2\epsilon)})$. Taking $m\to\infty$ and then $a\uparrow A$, $\epsilon\downarrow0$ proves (3), with the infinite case following from the upper bound alone.

The dimension-independent inequality $HA\ge\max_{r\ge1,\ r\in\mathbb Z}2rH e^{-2rH}$ follows from $\psi(t)\ge(1-\cos(2\pi t))/4$: the bounded-potential action times $H$ is at least $\max_r 8rH e^{-2rH}$. Consequently a fixed upper bound on the first action across a family of hyperbolic units would give a positive measure gap there. The neighborhoods used in the finite-field count depend on the source. A uniform action upper bound in the hyperbolic case and a uniform positive lower bound on $H$ in the neutral case remain open. [Dimension-independent action estimate](../../research/lehmer-mahler-measure/the-entropy-of-slow-modes-at-reductions-of-an-algebraic-unit.md#a-relative-error-bound-independent-of-the-degree)

## Reading a positive subset-sum rate from two Fourier cutoffs

For a fixed $L>0$, take the ratio $N(L)/N(L/2)$ at the same reducing root. Its logarithm divided by $\ln n$ tends to $\lceil L/A\rceil-\lceil L/(2A)\rceil$ for a hyperbolic source, and to zero for a source with a neutral conjugate. This follows from (1) and the fixed-loss neutral estimate because the exponential factors cancel. The infimum of the cutoffs with a positive limit is exactly $A$, with the convention that the empty set has infinite infimum.

In particular, polynomial growth of this ratio with any positive exponent along an infinite subsequence at a fixed $L$ gives $A<L$. The linked dimension-independent bound gives $HA\ge(\ln2)/2$. Consequently $H>(\ln2)/(2L)$ for every fixed source satisfying this Fourier test. Its first $n$ powers at every sufficiently large reducing prime therefore have at least $\exp(n I((\ln2)/(2L)))$ ordinary subset sums, where
~~~math
 I(s)=\tfrac12[(1+r)\ln(1+r)+(1-r)\ln(1-r)],\qquad r=\sqrt{1-e^{-2s}} .
~~~
Indeed the native largest-fiber inequality gives native log support at least $nI(H)$, and $I$ increases. For each fixed source and large $p$ the norm of every nonzero native signed difference is at most $n^d e^{(n-1)H}<p$, giving equality of the native and reduced support sizes. The exponent depends only on the observed cutoff. The prime at which transfer becomes exact may depend on the polynomial. [Native word-fiber inequality](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)
