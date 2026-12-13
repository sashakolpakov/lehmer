# Which primes have many eigenvalues in a polynomially small energy annulus

Fix $\tau>0$, let $p$ run over primes, and put $n=\lfloor\log_2 p\rfloor$. For a multiplier $x$ of order greater than $p^{1/3}$ count additive characters in a factor-two interval of **total** lazy Cayley energy,
```math
 B_p(x)=\#\left\{h:p^{-\tau}\le\sum_{j=0}^{n-1}\sin^2(\pi h x^j/p)
                                      \le2p^{-\tau}\right\},
               \qquad B_p=\max_x B_p(x).
```
For a nontorsion algebraic unit $y$ write $H_y=\ln M(y)$, let $d_y$ be its degree and set $a_y=1-H_y/\ln2-\tau d_y/2$. Then
```math
 \limsup_{p\to\infty}\frac{\ln(1+B_p)}{\ln p}
   =\max\left(0,1-\inf_y\left(\frac{H_y}{\ln2}+
                                       \frac{\tau d_y}{2}\right)\right).   \tag{1}
```
The same limsup holds after removing any zero-density set of primes. A finite Galois group gives the prime density of each possible limiting exponent. A fixed-source asymptotic also distinguishes the behavior at exponent zero according to the presence of unit-circle conjugates. The normalized cumulative count and an annulus whose two exponents differ by a positive constant have the same envelope. [Earlier cumulative and wider-annulus formulas](../2026-12-11/counting-the-lowest-eigenvalues-at-a-cutoff-chosen-before-the-prime.md#cutoffs-at-a-fixed-power-of-the-prime)

## The shell at a fixed source

Fix the source $y$ and put $d=d_y$, $H=H_y$, $a=a_y$. Let $u$ count the conjugates of modulus one, counting both members of a complex pair. Uniformly in all root reductions $x$ at sufficiently large primes, including roots without the order restriction, the following alternatives hold:

* If $a>0$, there is $b_y>0$ independent of $\tau$ such that
```math
 B_p(x)=(1+o_y(1))b_y(2^{d/2}-1)\,
                            p^{1-\tau d/2} e^{-nH} n^{-u/2}.              \tag{2}
```
  Here $\tau$ is held fixed when taking the limit.
* If $a<0$, or if $a=0$ and $u>0$, the shell is eventually empty.
* If $a=0$ and $u=0$, the shell contains $O_y(1)$ points; in particular its exponent after adding one is zero.

Indeed at $E=\sum_{j<n}\sin^2(\pi h x^j/p)\le c p^{-\tau}$ for fixed $c$ all centered phases in turns have size $O(p^{-\tau/2})$. The recurrence with the minimal polynomial has integer readings of size less than one, so they vanish. The centered trajectory therefore lifts uniquely to the traces $`V_n(\gamma)=(\mathop{\mathrm{Tr}}(\gamma y^j))_{j<n}`$ of a point of the evaluation ideal's trace-dual lattice. Taylor's formula sandwiches the threshold between ellipsoids of radii $`\sqrt c\,p^{-\tau/2}/\pi`$ and $`(1+O(p^{-\tau}))\sqrt c\,p^{-\tau/2}/\pi`$ for the norm $`\|V_n(\gamma)\|_2`$. The fixed-source determinant is asymptotic to a constant times $e^{nH}n^{u/2}$. After scaling to fixed covolume the ellipsoids have uniformly bounded eccentricity and their radii are comparable to $p^{a/d}n^{-u/(2d)}$. The rescaled lattice has shortest length bounded below and covering radius bounded above uniformly over the reducing primes. [Lifting, Gram determinant and lattice bounds](../../solved-conjectures/research/lehmer-mahler-measure/how-the-mahler-measure-governs-small-set-expansion-in-prime-fields.md#how-many-nonconstant-characters-have-polynomially-small-eigenvalue)

If the radii tend to infinity, tiling by the lattice's bounded Voronoi cells gives the ball asymptotic $b_y c^{d/2}p^{1-\tau d/2}e^{-nH}n^{-u/2}$. The open and closed balls have the same asymptotic by the same tiling. Subtracting the inner ball from the outer gives (2). If the radii tend to zero, only the trivial character survives the outer cutoff, and it lies outside the shell. If the radii stay bounded, the uniform shortest-length bound gives bounded multiplicity by packing. The factor $n^{-u/2}$ here comes from fixing the total energy; the radius contains no factor $\sqrt n$.

## The list of possible exponents at a prime

At an eligible mark with $B_p(x)>0$, the least positive **normalized** energy is at most $2p^{-\tau}/n$. The inverse theorem at a very low frequency gives a marked nontorsion unit polynomial with $H\le\ln2$ and $d=O(1/\tau)$. Only finitely many polynomials have these bounds by the elementary coefficient bound for monic polynomials of bounded measure. Thus the fixed-source estimates apply simultaneously to every contributing mark. [Very-low-frequency inverse at natural width](../2026-12-11/which-recurrence-every-low-frequency-must-satisfy.md#the-short-common-recurrence)

Let $\mathcal P$ consist of all distinct nontorsion unit minimal polynomials with positive score $a_P>0$. It is finite since $H<\ln2$ and $d<2/\tau$. Let $G$ be the Galois group of the compositum of their splitting fields, using the trivial group when the list is empty. For $g\in G$ define
```math
             b(g)=\max\bigl(\{0\}\cup
                 \{a_P:P\in\mathcal P,\ g\text{ fixes a root of }P\}\bigr).
```
Outside a density-zero set of primes,
```math
             \frac{\ln(1+B_p)}{\ln p}=b(\mathop{\mathrm{Frob}}_p)+o(1).       \tag{3}
```
In fact the upper bound with $o(1)$ holds at every sufficiently large unramified prime by the finite-list argument, since a prime-field root is a Frobenius fixed point. For the reverse inequality, discard primes where any reduction of any $P\in\mathcal P$ has order at most $p^{1/3}$. In a dyad $[X,2X]$ these divide norms of $y^k-1$, for $k\le(2X)^{1/3}$ and finitely many fixed $y$. The sum of their logarithms with multiplicity is $O_{\mathcal P}(X^{2/3})$. Thus the deletion has relative density zero. Every remaining fixed root realizes its full positive exponent by (2). [Frobenius fixed points for a finite list](../2026-12-11/primes-avoiding-every-polynomial-on-a-fixed-small-measure-list.md#a-simultaneous-derangement-of-the-conjugate-lines)

Chebotarev now gives the density at score $v$ as $`|\{g:b(g)=v\}|/|G|`$, meaning that one counts primes in any fixed small neighborhood of $v$ excluding all other scores. The identity class realizes the largest score on a positive-density set. This proves (1), including the case of no positive scores, since the finite-label upper bound holds even at the discarded primes. The degree penalty makes the infimum in (1) attainable for each fixed $\tau>0$: any sublevel containing one candidate bounds both $d$ and $H$ and so contains only finitely many minimal polynomials. Taking $\tau\downarrow0$ recovers the unresolved infimum of $H_y$ alone.

## Two different counts at the cubic and Salem crossover

Let $\vartheta$ be the plastic number and $\ell$ Lehmer's degree-ten Salem number. At $\tau_c=(2/7)\log_2(\vartheta/\ell)$ the two scores agree at the global maximum $`a_*>0`$. Up to inversion of the roots and sign of the variable they are the only maximizing polynomials. At this parameter there are three different prime behaviors:

| Count of characters in the factor-two energy interval | Relative prime density |
| --- | --- |
| $`B_p\asymp p^{a_*}`$ | $2/3$ |
| $`B_p\asymp p^{a_*}n^{-4}`$ | $21/160$ |
| $`1+B_p\le p^{a_*-\epsilon}`$ for some fixed $\epsilon>0$ | $97/480$ |

The root events for the two polynomials are independent with densities $2/3$ and $756/1920$. For the densities above one may discard every small-order reduction of either polynomial. Formula (2) at the plastic cubic has $u=0$, and at Lehmer's polynomial it has $u=8$. The bounded floor correction in $e^{-nH}$ is absorbed in the comparison constants. Thus the middle row occurs when the degree-ten polynomial has a root but the cubic does not, of density $(1/3)(756/1920)=21/160$. When neither has a root the finite set of lower scores leaves a fixed positive gap to $`a_*`$. [Extremal classification and the two fixed-root densities](../2026-12-11/counting-the-lowest-eigenvalues-at-a-cutoff-chosen-before-the-prime.md#an-explicit-range-with-two-extremal-polynomials)
