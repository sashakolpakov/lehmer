# Perfect powers in one interval of ordinary subset counts

For a nontorsion algebraic unit $\alpha$ let $Y_j(\alpha)$ count the distinct subset sums of $1,\alpha,\ldots,\alpha^{j-1}$, with $Y_0=1$. Let $s(\alpha)=\inf_{j\ge1}\ln Y_j(\alpha)/j$, which is also the limit by subadditivity, and let $`s_*`$ be its infimum over $\alpha$. Fix $J=(u,v)$ with $0<u<v<\ln2$. At every integer width $A$ form the following finite set of **distinct positive integers**:

~~~math
  \mathcal B_A(J)=
    \{Y_A(\alpha):\ e^{uA}\lt Y_A(\alpha)\lt e^{vA}\}.
~~~

To compute it, factor the nonzero polynomials of degree less than $A$ with coefficients $0,\pm1$ and retain all their nontorsion unit factors. At each factor count different binary remainders by integer arithmetic. Every colliding source occurs, and the full count $2^A$ is outside $J$. For endpoints which are logarithms of positive rationals the band check is also an exact rational comparison.

If $`s_*\ge v`$ then every list is empty. If $`s_*<v`$, there are $c>0$ and a fixed rational $R>1$ such that for **every** sufficiently large $A$, the finite list contains at least $cA$ consecutive terms of a geometric progression of ratio $R$. Both constants may depend on $J$ and on a single algebraic source. In particular, to prove the full lower bound with exponent $v$ it suffices to prove a sublinear upper bound on the longest geometric progression in these integer lists along any unbounded sequence of widths, including just prime widths. A fixed-margin upper bound of this kind remains open. [Equivalence with the prime-field growth assertion](counting-subset-sum-rates-in-one-interior-interval-at-a-common-order.md)

## The integer progression and the finite cutoff at a fixed ratio

Choose $\alpha$ with $s(\alpha)<v$ and minimal polynomial $P$. Write $b_i=\ln Y_i(\alpha)$. For extensions $\beta^E=\alpha$ of full relative degree $E$, let $k=\lfloor A/E\rfloor$. Splitting the sites by their residue classes modulo $E$ gives

~~~math
  Y_A(\beta)=Y_k(\alpha)^{(k+1)E-A}\,Y_{k+1}(\alpha)^{A-kE}.          \tag{1}
~~~

The normalized log of this expression is continuous and piecewise affine in $E/A$, from the limit $s(\alpha)$ at zero up to $\ln2$ at one. On the segment $1/(k+1)\le E/A\le1/k$ the slope is $\ln q$, where $q=Y_k^{k+1}/Y_{k+1}^k$. A flat segment can only have rate $\ln2$, since equality $Y_k^{k+1}=Y_{k+1}^k$ forces $Y_k=t^k$ and $Y_{k+1}=t^{k+1}$ with $1<t\le2$ an integer. Choose a nondegenerate closed subinterval $[L,U]$ of the interior of one segment, throughout which the rates lie in $J$. [Block splitting and continuous interpolation](counting-subset-sum-rates-in-one-interior-interval-at-a-common-order.md#moving-the-growth-rate-while-preserving-the-order)

Take $D$ divisible by two, by every odd prime $q$ for which $\alpha$ is a $q$-th power in $\mathbb Q(\alpha)$, and by the primes ramified in the splitting field of $P$. There are only finitely many extraction primes by the unit theorem. For every $LA\le E\le UA$ with $E\equiv1\bmod D$, the binomial irreducibility criterion gives the full degree of $\beta$. As $E$ increases by $D$, (1) changes by the fixed rational factor $q^D$. Its logarithm has nonzero slope, so reversing the list when necessary gives the claimed distinct progression with $R=\max(q^D,q^{-D})$.

The reduced rational $q$ carries a last-width bound. On a nonflat segment, $1<Y_{k+1}/Y_k<2$. Adding a nonzero translate strictly enlarges a finite set in a torsion-free group. Equality with $2Y_k$ means the translate is disjoint. An earlier signed collision can be shifted so that its final term has degree $k$, contradicting disjointness. Thus doubling could occur only on a full, flat segment. Write $Y_{k+1}/Y_k=s/t$ in lowest terms. Then $t\ge2$, and the integrality of $Y_{k+1}=q(s/t)^{k+1}$ gives

~~~math
               t^{k+1}\mid\mathop{\rm num}(q),\qquad \mathop{\rm num}(q)\ge 2^{k+1}.
~~~

In particular $k\le\lfloor\log_2\mathop{\rm num}(q)\rfloor-1$. For every prescribed height bound $H$ on the larger of the reduced numerator and denominator, enumerating signed factors up to width $\lfloor\log_2 H\rfloor$ therefore gives *all* possible adjacent transitions for that step bound. A collision first appearing at width $k+1$ is included by factoring through degree $k$. The least of the smaller endpoint rates of these nonflat segments decreases to $`s_*`$ as $H\to\infty$: each finite minimum is at least $`s_*`$, and every source of rate below $\ln2$ eventually has nonflat segments with both endpoints tending to its rate. The minimum is taken only after a segment has appeared. A positive lower bound uniform in $H$ remains open. The cutoff here describes ratios from (1); unrelated entries in the same cardinality list can also form geometric progressions.

For a numerical instance, the only nonflat transitions with rational height at most $512$ are $(k,Y_k,Y_{k+1})=(2,4,7)$ and $(3,8,14)$. Their ratios are $64/49$ and $512/343$. Thus no nonflat step has height below $64$, and the least endpoint rate up to height $512$ is exactly $\ln(7)/3$. The cutoff $k\le8$ makes the following certificate exhaustive. It factors all normalized signed words of degrees two through eight, retaining the nontorsion factors. The independent powers at widths one and two give the full counts two and four. [Exact binary remainder counting routine](../2026-12-13/verify_finite_binary_support_minima.py)

~~~python
from fractions import Fraction
from itertools import product
from flint import fmpz_poly

factors = set()
for degree in range(2, 9):
    for middle in product((-1, 0, 1), repeat=degree-1):
        for constant in (-1, 1):
            word = fmpz_poly([constant, *middle, 1])
            for f, _ in word.factor()[1]:
                if f.degree() > 1 and not f.is_cyclotomic():
                    factors.add(tuple(map(int, f.coeffs())))

steps = set()
for f in factors:
    d = len(f)-1
    power = (1,) + (0,)*(d-1)
    values = {(0,)*d}
    previous = 1
    for k in range(9):
        values.update({tuple(a+b for a,b in zip(x,power)) for x in values})
        size = len(values)
        if k:
            ratio = Fraction(previous**(k+1), size**k)
            if 1 < max(ratio.numerator, ratio.denominator) <= 512:
                steps.add((k, previous, size))
        previous = size
        power = tuple((power[i-1] if i else 0)-power[-1]*f[i] for i in range(d))

assert steps == {(2, 4, 7), (3, 8, 14)}
~~~

## The same progression as exact prime powers at a single order

Fix a sufficiently large **prime** $A$ and the progression of integers $B_E$ in (1). For every sufficiently large prime $\ell$ put $X_\ell=2^{2^{A\ell}}$. At all primes $X_\ell<p\le2X_\ell$ the original width $a=\lfloor\log_2\lceil\log_2p\rceil\rfloor$ equals the semiprime $A\ell$. On a positive proportion of primes in every one of these dyads, **all** the values $B_E^\ell$ are attained by generators of a single subgroup of order at least $\lceil\log_2p\rceil$. The proportion can depend on $A$.

Indeed let $m$ be the least common multiple of the finitely many $E$. Its primes are unramified in the splitting field of $P$. The intersection of that field with $\mathbb Q(\zeta_m)$ is unramified at all finite primes and therefore is $\mathbb Q$ by Minkowski. Use Chebotarev to take primes splitting in the first field and congruent to $-1$ modulo $m$; since $m$ is odd, every $E$ is then coprime to $p-1$. Discard primes $p\equiv1\bmod\ell$, which have proportion $O(1/\ell)$ by Brun–Titchmarsh on this dyad. The fixed-source norm sieve also discards a density-zero set so that every root $y$ of $P$ has eligible order. For each remaining prime fix one such $y$ and solve $x_E^{E\ell}=y$ uniquely. All solutions have the same order as $y$. For sufficiently large $\ell$ the exponent $E\ell$ is coprime to the extraction primes and is odd, so $P(T^{E\ell})$ is irreducible. At that polynomial all signed equalities through width $a$ persist after specialization in both directions, since a nonzero word norm has magnitude at most $a^{E\ell\deg P} M(P)^a<p$. Applying (1) with both width and exponent multiplied by $\ell$ proves the claim. [Dyadic sieve and norm estimates](counting-subset-sum-rates-in-one-interior-interval-at-a-common-order.md#the-prime-mean-for-generators-of-the-same-subgroup)

These multipliers have exactly the same normalized rates for every $\ell$, namely $\ln B_E/A$. The positive algebraic integer $Y_a(x_E)^{1/a}$ has degree exactly $A$ because $1<B_E<2^A$ makes an integral $A$-th root impossible and $A$ is prime. In particular one sufficient criterion for the gap is as follows: for some $J$, at semiprime widths $a=A\ell$ the largest prime $q\mid a$ for which a support size in the band is a perfect $q$-th power is $o(a)$, on a density-one set of primes. Assign value zero if there is no such $q$. If the gap at $v$ fails, fixing $A$ as above gives $q=\ell=a/A$ on a positive fraction of arbitrarily large dyads, inconsistent with natural density one.

## A converse at bounded stable degree

Fix integers $A\ge2$ and $1<B<2^A$ and a bound $D_0$ for stable degree, the minimum rational degree among powers of a unit. Suppose $a=A\ell$ with $\ell$ prime. For all sufficiently large $\ell$, the eligible multipliers having $Y_a(x)=B^\ell$ whose marked collision factor has stable degree at most $D_0$ are exactly the eligible roots of

~~~math
                        Q(T^\ell)=0\bmod p,                             \tag{2}
~~~

where $Q$ runs over the monic nontorsion irreducible factors of signed polynomials of degree below $A$ with stable degree at most $D_0$ and $Y_A(Q)=B$. Here $Y_j(Q)$ denotes the count at any root of $Q$. This list is a finite integer computation even if neither the large prime nor the large width is specified. The proof gives eventual classification; it does not supply an effective onset when a candidate template's limiting rate is undecided.

To prove necessity, in characteristic zero let the marked collision factor be $P_0(T^e)$ with exponent gcd $e$ maximal, and let $\gamma$ be a root of $P_0$. The lifted count agrees with the count modulo $p$. The native growth rate at the lifted unit is at most $(\ln B)/A<\ln2$, hence its Mahler measure is bounded in terms of $A,B$ by the increasing atom bound tending to $\ln2$. The measure and stable degree are preserved on passing to $P_0$. The degree bound for exponent-gcd-one polynomials at bounded measure and stable degree leaves only finitely many $P_0$. This uses the degree estimate (2) in the reference, whose proof applies at any fixed measure ceiling. [Source transfer and atom bound](the-sharp-logarithmic-weight-for-ordinary-subset-sums-in-a-prime-cycle.md) · [Degree bound for the primitive templates](the-rational-degree-series-at-bounded-stable-degree.md#the-finite-list-of-polynomials-before-substitution)

For each of these finitely many templates set $w=(\ln B)/A$. The interpolation formula (1) with $e$ and $A\ell$ in place of $E$ and $A$ must have rate $w$. The shared-digit estimate $Y_j(\gamma)\ge2\exp((j-1)s(\gamma))$ forces $s(\gamma)<w$ at any solution. Indeed the two endpoint rates of every segment with $j\ge1$ are strictly above $s(\gamma)$ whenever $s(\gamma)<\ln2$; for $s(\gamma)=\ln2$ every endpoint is full. Rates tend to $s(\gamma)$ as $e/(A\ell)\to0$. Thus the solutions for this template lie on finitely many nonflat segments. On each one the exact value $w$ fixes $e/\ell$. If this value occurs at two distinct primes $\ell$, its reduced denominator divides both, so $e/\ell$ is an integer. The other segments supply at most one exceptional prime each. Hence $\ell\mid e$ eventually. Now put $Q=P_0(T^{e/\ell})$, irreducible because $Q(T^\ell)$ is irreducible. Applying (1) in $\ell$ lanes shows $Y_A(Q)=B$, which is below full, so $Q$ divides a signed polynomial of degree less than $A$. The converse follows by irreducibility of every $Q(T^\ell)$ for sufficiently large primes $\ell$ from the same finite extraction argument and by the signed-word norm bound. A signed relation at width $A$ yields a signed relation at width $A\ell$ by substitution, so the marked factor in (2) is indeed the unique factor at the stated eligible root. [Uniqueness of the collision factor](ordinary-subset-sums-at-all-lifts-of-one-prime-multiplier.md#which-equalities-survive-each-lift)

For instance at width $a=3\ell$, within any fixed stable-degree bound of at least two, the only perfect $\ell$-th power strictly between one and $8^\ell$ is $7^\ell$ whenever such a power occurs. The nontorsion monic factors of signed polynomials of degree below three can only be $T^2\pm T-1$. At either quadratic a single pair of the eight words agrees, giving seven values. At all large $\ell$, apart from a vanishing fraction of primes in each indicated dyad, there are exactly four eligible multipliers with that count for $p\equiv\pm1\bmod5$ and zero otherwise, within the stable-degree bound. Both quadratics split in the former residue classes, at distinct roots, and $x\mapsto x^\ell$ is bijective after the same negligible sieve. Thus the limiting visible-prime fraction is $1/2$. [Finite binary-support minima](../2026-12-13/the-golden-and-plastic-minima-of-finite-binary-support.md)
