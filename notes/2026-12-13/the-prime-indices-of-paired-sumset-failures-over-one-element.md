# The prime indices of paired sumset failures over one element

For a prime $p$ put $n=\lceil\log_2 p\rceil$, $a=\lfloor\log_2 n\rfloor$, and $m=\lfloor a/2\rfloor$. Let $\Sigma_b(v)$ be the set of binary subset sums of $1,v,\ldots,v^{b-1}$, including zero. Fix $w=2^J$ with $J\ge1$. Say $z$ gives a paired failure when $z,z^w$ both have order at least $n$ and both choices $v=z,z^w$ satisfy
```math
                  |\Sigma_{2m}(v)|^4\le |\Sigma_m(v^2)|^5 .
```
For each $y\in\mathbb F_p^\times$ count the primes $q\le a$ coprime to $p-1$ for which the unique solution of $z^q=y$ gives a paired failure. Let $Z_w(p)$ be the maximum of this count over $y$, divided by $\pi(a)$. Every $y$ is admitted regardless of its own test results. [Two-endpoint inequality, transfer, and its connection to the uniform fraction](a-five-fourths-sumset-test-on-a-squaring-cycle.md)

For each fixed $w$ exactly one of the following holds.

* For every fixed $0<\epsilon<1$, at all sufficiently large primes each $y$ admits **at most one** such prime $q$ in $[\epsilon a,a]$. Then $Z_w(p)\to0$.
* There is a fixed interval $0<c<d<1$ such that at a positive lower proportion of the primes in each large dyad, one $y$ has a paired failure at **every prime** $ca<q<da$, all of which are coprime to $p-1$.

Consequently, seeing two such indices in $[\epsilon a,a]$ for one $y$ at arbitrarily large primes forces the second alternative. A proof of the first alternative for one fixed $w$ would give the uniform positive fraction in the original weighted selection problem.

## Recovering a bounded-degree unit from two inverse indices

Fix $\epsilon$. For each qualifying $q\in[\epsilon a,a]$, the transfer at $z$ gives a nontorsion unit $\beta_q$ of degree at most $a$ and logarithmic Mahler measure $H(\beta_q)<h_0=\tfrac12\ln(19/5)$. The minimal polynomial of $\beta_q^q$ has $y$ as a scalar root modulo $p$, degree at most $a$ and logarithmic measure at most $ah_0$. Two such minimal polynomials have resultant divisible by $p$. If nonzero, its logarithmic absolute value is at most $a^2\ln2+2a^2h_0<\ln p$ eventually, by the product over the roots. The minimal polynomials therefore coincide. Choose a root $\alpha$ of this common polynomial, conjugating each $\beta_q$ to arrange $\beta_q^q=\alpha$.

Let $s=\deg\alpha$ and write the class of $\alpha$ modulo roots of unity in the units of $F=\mathbb Q(\alpha)$ as $u$ times a primitive class represented by $\gamma$. For $e=[F(\beta_q):F]$ taking the norm of $\beta_q^q=\alpha$ gives $q\mid eu$. Also $uH(\gamma)\le H(\alpha)\le ah_0$. Voutier's Corollary 2 in degree at most $a$ gives $u\ll a(\ln(3a))^3$. At most one prime $q\ge\epsilon a$ can divide $u$ for large $a$. If two indices work, one has $q\nmid u$, hence $e=q$. The height identity and degree bound give
```math
               H(\alpha)=H(\beta_q)\lt h_0,\qquad s\le a/q\le1/\epsilon .
```
Only finitely many monic irreducibles satisfy these two bounds, by the elementary symmetric function coefficient bound. For this finite list all sufficiently large $q$ are coprime to the corresponding $u$. [Voutier, Corollary 2](https://arxiv.org/pdf/1211.3110#page=4) · [Signed transfer at a failed sumset inequality](a-five-fourths-sumset-test-on-a-squaring-cycle.md#proof-of-the-sumset-criterion)

## Which prime indices work for a fixed algebraic unit

For any fixed nontorsion algebraic unit $\alpha$ and positive integer $k$, let $L_k(t)$ be the linear interpolation through the values $\ln|\Sigma_b(\alpha^k)|$ at integers $b\ge0$. Write
```math
    F_k(t)=4L_k(2t)-5L_{2k}(t),\qquad
    C_\alpha(w)=\int_0^1
    \mathbf 1\{F_1(1/(2x))\le0,\ F_w(1/(2x))\le0\}\,dx .
```
This number depends only on the conjugacy class of $\alpha$. On each compact subinterval of $t>0$, the set where both inequalities hold is a finite union of closed intervals and points.

Suppose $y$ is a scalar reduction of $\alpha$ and $q$ is a sufficiently large prime with $q\le a$ and $q\nmid p-1$. For each root $\beta$ of $T^q-\alpha$ we have $[F(\beta):F]=q$ by the preceding norm argument, and $f_\alpha(T^q)$ is irreducible. For $k=1,2,w,2w$ the first $q$ powers of $\beta^k$ again form a basis over $F$, by Bézout. Split a binary word of length $b$ at $\beta^k$ into its $q$ residue classes of positions. Their coefficients run independently over the subset sums at $\alpha^k$. Their lengths are the two integers adjacent to $b/q$, with multiplicities given by the remainder of $b$ modulo $q$. Therefore
```math
                       \ln |\Sigma_b(\beta^k)|=q L_k(b/q).
```
This identity transfers to $z^q=y$ for $b\le2m$ uniformly in $q\le a$. For a signed word $P$ of width $b$, the resultant of $f_\alpha(T^q)$ with $P(T^k)$ is divisible by $p$ at a modular collision. If nonzero its logarithmic absolute value is at most $q\deg(\alpha)\ln b+kb H(\alpha)<\ln p$ eventually. Conversely a native collision gives divisibility of $P(T^k)$ by the monic irreducible $f_\alpha(T^q)$ and hence the corresponding modular collision. At eligible orders the paired failure is thus exactly $F_1(m/q),F_w(m/q)\le0$.

For each fixed $\alpha$, outside a set of primes of relative density zero all its scalar roots $y$ have order greater than $wn$. Indeed a smaller order on a dyad $(X,2X]$ would make its prime divide one of the nonzero norms of $\alpha^j-1$ for $j\ll_w\ln X$. The logarithm of their entire product in absolute value is $O_{\alpha,w}((\ln X)^2)$. These remaining roots have eligible $z,z^w$, since $\gcd(q,p-1)=1$. Moreover, for each fixed $\epsilon>0$ all the primes $q\in[\epsilon a,a]$ are coprime to $p-1$ outside a further fraction $O_\epsilon(1/\ln a)$ of dyadic primes. Sum Brun–Titchmarsh over the prime moduli in this interval, using $\sum 1/(q-1)=O_\epsilon(1/\ln a)$. The dyad has at most two adjacent widths and the union of their excluded ranges gives the same bound. [Prime divisor bounds in dyadic intervals](a-ramification-independent-factor-budget-for-the-squarefree-order-test.md#positive-density-primes-with-a-prescribed-set-of-inverse-indices)

It follows from the prime number theorem in fixed relative intervals that the proportion of all $q\le a$ admitted at an available scalar root tends to $C_\alpha(w)$ in probability over dyadic primes. To see this, first restrict to $q\ge\epsilon a$ and apply the finite interval description, with $m/a\to1/2$. Isolated endpoints cost $o(\pi(a))$. The discarded primes have proportion at most $\epsilon+o(1)$, and $\epsilon$ can decrease to zero. For simultaneous assertions one can take any fixed finite list of units.

## The dichotomy and the limiting law

Set $A(w)=\sup_\alpha C_\alpha(w)$ over nontorsion units. If the integrand is positive at $x$, then $\deg\alpha<1/x$. Indeed through width $\deg\alpha$ the full binary sums are all distinct by linear independence, and $L_2(t)\le t\ln2$. Thus $C_\alpha(w)\le1/\deg\alpha$. Also $C_\alpha(w)>0$ forces $H(\alpha)<h_0$. In fact $L_1(2t)\ge2t I(H(\alpha))$ by interpolating the finite-width entropy inequality. The test requires $I(H(\alpha))\le(5/8)\ln2<I(h_0)$. There are only finitely many possible conjugacy classes with $C_\alpha(w)\ge b$ for any fixed $b>0$. [Entropy bound and the sign at the cutoff](a-five-fourths-sumset-test-on-a-squaring-cycle.md#numerical-constants-and-a-test-that-passes-at-the-original-multiplier)

If $A(w)>0$, some fixed $\alpha$ supplies an open interval $c<x<d$ of positive integrand. Shrink it so the inequalities hold in a neighborhood of its closure. In every sufficiently large dyad take the positive proportion of primes splitting completely in the normal closure of $\mathbb Q(\alpha)$, discarding the exceptional sets above. At any reduction $y$ all prime inverse indices in $(ca,da)$ qualify. This proves the second alternative.

If $A(w)=0$, suppose two indices $q\ge\epsilon a$ work over one $y$. Their common $\alpha$ is drawn from the finite list of the first section. On the compact range of $m/q$ involved, the acceptable values form only finitely many points, since an interval of positive length in $t>1/2$ would give $C_\alpha(w)>0$. For $0<t\le1/2$ the first linear pieces give $F_1(t)=3t\ln2>0$. Every realized point is rational with reduced denominator $1$ or $q$. Since the list of points is fixed and $q\to\infty$, each qualifying $q$ divides $m$. Two distinct such primes have product at least $\epsilon^2a^2>m$, a contradiction. This proves the first alternative at every sufficiently large prime.

For a random prime in $(X,2X]$, the variable $Z_w(p)$ converges in law to
```math
  Z=\sup\{C_\alpha(w):\sigma(\alpha)=\alpha\},
```
where $\sigma$ is Haar-distributed in the absolute Galois group of $\mathbb Q$, with supremum zero for an empty set. To verify this, retain the finitely many units of degree at most $1/\epsilon$ and measure $H<h_0$. Take the maximum of their constants over all scalar reductions at the prime. For available roots in this list the prime-index computation gives their constants with error tending to zero in probability. An anchor outside the reductions of this list has at most one contributing $q\ge\epsilon a$. All its other indices contribute at most $\epsilon+o(1)$ after normalization. Chebotarev in the common splitting field gives convergence of the finite maximum to the corresponding maximum on fixed labels. Omitted labels have constants at most $\epsilon$. Decreasing $\epsilon$ proves the law. Its support is countable with zero as its only possible accumulation point. The mass at each positive atom is rational because the corresponding event depends on a finite Galois group. When $A(w)>0$ it is attained, and splitting completely in the field of a maximizing label puts positive probability at this top value. [Frobenius-fixed labels and scalar roots](counting-independent-primitive-centers-in-the-prime-step-graph.md#what-each-fixed-tuple-contributes-on-reduction)

For calibration at $w=2$, the degree-ten real unit $\rho=1.17628081825\ldots$ gives $A(2)\ge1/4000$. For $k=1,2$, the endpoint lattice bound at $\rho^k$ and the real diameter bound at $1<\rho^{2k}<2$ imply
```math
                   F_k(t)\le 40\ln(6\lceil2t\rceil)-2kt\ln\rho
                       \qquad(t\ge1).
```
Indeed the lattice bound contributes at most $10\ln(6\lceil2t\rceil)$ to $L_k(2t)$ beyond $2kt\ln\rho$, and $L_{2k}(t)\ge2kt\ln\rho$ by interpolation. Since $\rho>7/6$, $\ln\rho>1/7$. At $t=2000$, $40\ln(18t)<440<2t/7$, using $e^{11}>36000$. For all larger $t$ the right derivative $2/7$ exceeds $40/t$. Consequently both profiles are strictly negative throughout $0<x\le1/4000$ under $t=1/(2x)$. [Degree-ten isolating interval and its real support count](a-five-fourths-sumset-test-on-a-squaring-cycle.md#two-consecutive-tests-can-fail)

Finally, a uniform positive weighted fraction supplies some fixed $w$ with success at one of $z,z^w$ for every sufficiently large prime whenever both are eligible. Conversely, if nontorsion units have arbitrarily small positive measure, take a power-stable unit $\alpha$ with $wH(\alpha)\le1/10$. For $k=1,w$ put $h=kH(\alpha)$. The fixed-unit support upper bound and the entropy lower bound at $\alpha^{2k}$ give
```math
        \limsup_{t\to\infty} F_k(t)/t
                       \le 8h-\tfrac52(1-e^{-4h})<0.
```
The strict inequality follows from $1-e^{-4h}>4h-8h^2$ at $0<h\le1/10$. Both profiles are negative for all sufficiently large $t$, so $C_\alpha(w)>0$. The first alternative for any fixed $w$ excludes such a small unit and yields the uniform positive fraction. Whether $A(w)=0$ for some fixed $w$ remains open. [Small-unit normalization and quantitative implication for the original positions](a-five-fourths-sumset-test-on-a-squaring-cycle.md#proof-of-the-sumset-criterion)

## Computing the obstruction to a prescribed accuracy in one finite field

Fix integers $N\ge1$ and $w=2^J$. Define $A_N(w)$ by truncating each defining integral of $C_\alpha(w)$ to $1/(2N)\le x\le1$ before taking the maximum, with zero included. Then
```math
                    0\le A(w)-A_N(w)\le 1/(2N).
```
Whenever the integrand is one on that truncated domain, there is a binary collision at $\alpha$ through width $2N$. Otherwise $L_1(2t)=2t\ln2$ for $1/2\le t\le N$ while $L_2(t)\le t\ln2$, forcing $F_1(t)>0$. Thus it suffices to factor the nonzero signed words of width $2N$, fewer than $3^{2N}$ polynomials regardless of $w$. Strip powers of $T$ and normalize the leading sign. Each remaining irreducible factor $f$ is monic with constant coefficient $\pm1$, degree $d<2N$, and $\ln M(f)\le\tfrac12\ln(2N)$ by the coefficient two-norm bound on the original signed word.

For a computation with residues, choose a prime $l$ above $(4N)^{8N^2+4Nw+4N}$ for which the product of the distinct irreducible factors splits into distinct linear factors. A search through primes terminates by complete splitting in the fixed normal closure. For each $y\in\mathbb F_l^\times$ of order greater than $8N^2$ use the same interpolated functions, now counting subsets in $\mathbb F_l$. The maximum of the resulting truncated integrals is **exactly** $A_N(w)$.

Indeed for any $b\le2N$, $k=1,2,w,2w$, and nonzero signed word $P$ of width $b$, any nonzero resultant of $f(T)$ and $P(T^k)$ has logarithmic absolute value at most $d\ln(2N)+2Nk\ln M(f)<\ln l$. Thus all the listed native partitions agree with the scalar ones. For a nontorsion root $\alpha$ of $f$, the norms of $\alpha^j-1$ at $1\le j\le8N^2$ are nonzero and bounded in log absolute value by $d\ln2+8N^2\ln M(f)<\ln l$. Its reductions all have order above the cutoff. For a torsion root of order $r$ one has $\varphi(r)=d$ and $r\le2\varphi(r)^2<8N^2$, using the prime-power product for $\varphi$. Conversely, a contributing scalar $y$ must satisfy a signed collision through width $2N$ by the same numerator argument, so it belongs to a listed factor. This proves the equality.

Here is one rational error bound which avoids testing equality of real logarithmic ratios. On $1/2\le t\le N$ use a grid with spacing $1/(16N^2)$ and include both endpoints. Each grid cell lies between consecutive half-integers. On each such larger interval the two functions $F_1,F_w$ are affine, so their simultaneous acceptance set is an interval, a point, or empty. Count the cells whose **two endpoints** meet **both** inequalities, measuring their lengths in $x=1/(2t)$. At any rational endpoint the sign of $F_k$ is tested exactly by clearing denominators and comparing products of positive integers. On each half-integer interval at most two cells worth of accepted length is omitted. Since $|dx/dt|\le2$, the total omitted length over at most $2N$ half-integer intervals is at most $1/(2N)$. The maximum of these rational lower estimates over the finite group is therefore between $A(w)-1/N$ and $A(w)$. Taking $N\ge1/\eta$ gives prescribed absolute error $\eta>0$ uniformly in $w$. In particular $A(w)>0$ always has a finite certificate consisting of one irreducible nontorsion signed factor and a rational interval of positive length inside one affine cell, with the inequalities verified at both endpoints. Deciding whether $A(w)$ equals zero for some fixed $w$ requires the unbounded-width assertion.
