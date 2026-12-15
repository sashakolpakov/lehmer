# The least doubling needed to cover a positive fraction of the powers

Let $p$ be prime, $a=\lfloor\log_2\lceil\log_2p\rceil\rfloor$, and $`W=\{1,x,\ldots,x^{a-1}\}`$ in $\mathbb F_p$. Fix $0<\theta<1$ and $0<\eta\le1$. Suppose $x$ is any scalar reduction of a fixed nontorsion algebraic unit $\alpha$ of degree $d$, and every positive power of $\alpha$ generates $\mathbb Q(\alpha)$. Then along these primes
```math
 \lim_{p\to\infty}
 \ \min_{\substack{|A|\le p^\theta
             \\ \#\{0\le j\lt a:x^j\in A\}\ge\eta a}}
             \frac{|A+A|}{|A|}
             =2^{\lfloor(1-\theta)d\rfloor+1}.                         \tag{1}
```
For nonintegral $(1-\theta)d$, the same limit holds if the required number of visits is any prescribed integer $m(a)\to\infty$ with $m(a)\le a$. For the golden ratio, at $\theta=1/2$ the limit for a positive visit fraction is four. For $1/2<\theta<1$ it is two.

There is also a uniform degree test on colliding inputs, with no power-stability hypothesis. Write $L$ for the least number of terms in an arithmetic progression of arbitrary step and start containing all the powers. At every sufficiently large eligible colliding prime, the degree of the marked irreducible factor of a signed return equals the nearest integer to
```math
                          \frac{\ln p}{\ln(p/L)}.                        \tag{2}
```
The same formula holds if the progression must contain **all binary subset sums** of the powers. The two claims use different information: (2) uses the complete list, whereas the doubled set in (1) may be selected after observing any allowed fraction of its positions.

## Covering the complete list by progressions of each rank

Write $V_r(E)$ for the minimum actual cardinality of a translated progression of rank at most $r$ containing $E$. Let $E$ be either $W$ or its full binary sumset. For a colliding input of order at least $\lceil\log_2p\rceil$, stripping the initial monomial of a signed return gives a monic irreducible marked factor with root $\alpha$, degree $d<a$, and $H=\ln M(\alpha)\le(\ln a)/2$. Its conjugates have modulus at most two. All binary equalities on the row lift, since the absolute norm of a signed word of width $a$ is at most $a^d e^{(a-1)H}<p$. The norm of any nonzero algebraic integer reducing to zero is divisible by $p$. Uniformly in the input and $1\le r\le d$,
```math
            \ln V_r(E)=(1-r/d)\ln p+O(a^2).                            \tag{3}
```
For any fixed marked unit, (3) also holds as $p\to\infty$ without a signed return, with the error constant allowed to depend on the unit. [Native lift and affine rank](how-many-binary-sums-a-small-progression-forces-at-every-prime.md#affine-rank-from-the-size-of-the-progression)

For the lower bound take the independent differences $(\alpha-1)\alpha^i$ for $0\le i<d$. All of their reductions belong to $B-B$ when $W\subseteq B$. The $(h+1)^d$ combinations of these differences with digits in $[0,h]$ are distinct modulo $p$ for $h=\lfloor p^{1/d}/(4d e^H)\rfloor$: a nonzero difference has absolute norm at most $(2dh)^d e^{dH}<p$. They lie in at most $(2dh+1)^r$ translates of $B$ by covering each enlarged coordinate interval with translates of the original interval. This gives the lower bound in (3), with error $O(d\ln(2a))$.

For the upper bound the power-basis coordinates of every binary endpoint have Euclidean norm at most $C^a$ for an absolute $C$. Indeed, write $P$ for the minimal polynomial. It has coefficient one-norm at most $2^d\sqrt a$. The reciprocal series of $T^d P(1/T)$ has $`k`$th coefficient of magnitude at most $2^k\binom{k+d-1}{d-1}$ by multiplication over the roots. For $0\le k\le a-d$ this is at most $4^a$. Long division of each $T^j$ for $j<a$ uses at most $a$ of these coefficients in its quotient by $P$. Summing the remainders of at most $a$ monomials proves the bound. At a fixed unit the same argument uses a constant $C_\alpha$.

Apply the lattice compression bound (3) of the linked note to the reading of these vectors on $1,x,\ldots,x^{d-1}$. For $1\le r<d$ it gives a progression of presentation volume at most $(3C^a)^r c_r d^{(d-r)/2}p^{1-r/d}$, where $\ln c_r=O(r\ln(2r))$. Its size hypotheses $d^{(d-r)/2}<p^{r/d}$ and $c_r<p$ hold uniformly since $d<a$ and $\ln p\gg 2^a$. At $r=d$ use the coordinate box itself. This proves (3). For $r=1$ its error changes the expression in (2) from $d$ by $O(a^2d^2/\ln p)=o(1)$. [Lattice compression of integer vectors, bound (3)](the-progression-size-of-a-dense-mask-of-salem-powers.md#compressing-an-integer-ball-into-a-progression)

## How many sites can lie in a proper affine subspace?

For the fixed power-stable unit let $`s=2\mathop{\mathrm{ord}}(T\bmod \overline P)`$ in the units of $\mathbb F_2[T]/\overline P$. Every proper rational affine subspace of $\mathbb Q(\alpha)$ contains at most
```math
                            E_0=2(d+1)s                                \tag{4}
```
members of the entire sequence of nonnegative powers. For a hyperplane take an equation $`\mathop{\mathrm{Tr}}(v z)=t`$ with $v\ne0$. On a residue class modulo $s$, put $\beta=\alpha^s$. The trace equation is the vanishing of an exponential sum with the $d$ distinct conjugates of $\beta$ as bases and the additional base one. All bases belong to $1+4\mathcal O_{\mathbb C_2}$, and none of the conjugates is one. The coefficients on the $d$ conjugates are nonzero. The sum does not vanish identically, by the Vandermonde determinant. The Strassmann argument for $e=d+1$ bases therefore gives fewer than $2(d+1)$ zeros per class. In detail the $`k`$th derivative at zero is a linear combination of the $`k`$th powers of the logarithms of these bases, each divisible by four. If $U$ is the largest $2$-adic norm of the first $e$ derivatives, the linear recurrence bounds subsequent derivative norms by $U2^{-2(k-e+1)}$. Division by $k!$ leaves all Taylor coefficients of index $k\ge2e$ strictly below $U$. This proves (4). [Period and Strassmann argument](when-the-period-modulo-two-forces-growth-on-sparse-visits-to-a-progression.md#the-field-spanned-by-one-sufficiently-occupied-class)

Consequently, any progression $B$ of fixed rank $r<d$ containing more than $E_0$ powers has
```math
                  \ln |B|\ge (1-r/d)\ln p-O_\alpha(a+\ln(2a)).          \tag{5}
```
Select $d$ independent differences from a common anchor in the visits. Repeat the lower bound proof of (3) with $h=\lfloor p^{1/d}e^{-(a-1)H/d}/(4d)\rfloor$. The norm bound for the differences now uses the whole row. In particular any progression of size at most $p^\theta$ and rank strictly below $(1-\theta)d$ contains at most $E_0$ powers, for all sufficiently large $p$.

## The strict threshold at a positive visit fraction

If $B$ contains at least $\delta a$ powers, where $\delta>0$ is fixed, and $1\le r<d$, then for all sufficiently large $p$
```math
               |B|\ge c_{\alpha,\delta,r}\,
                         p^{1-r/d}\exp(c_\delta a rH/d).                \tag{6}
```
Choose a fixed block length $b>8E_0/\delta$. Partition the row into such blocks and a final shorter block. The blocks containing more than $E_0$ visits occupy at least $\delta a/2$ positions for large $a$, since the other blocks contribute at most $E_0\lceil a/b\rceil$ visits. Two of their starts are separated by $n\ge\delta a/3$. After shifting the first block to zero, each of the two blocks contains a basis of differences by (4). Write these as $v_1,\ldots,v_d$ and $\alpha^n v'_1,\ldots,\alpha^n v'_d$. The unshifted bases $v,v'$ come from finitely many shapes since their positions lie in $[0,b)$. All the modular directions belong to one common scalar multiple of $B-B$.

Put $O=\mathbb Z[\alpha]$ in its real embedding space, using a complex plane at each nonreal pair. Choose a fixed positive integer $D$ such that the integer span of every unshifted basis shape contains $DO$. On each shape the coefficients of a member of $DO$ are bounded by a fixed constant times its largest embedding norm. Take $t=c p^{1/d}e^{-nH/d}$ for a sufficiently small fixed $c>0$. In the lattice $DO$ consider the box with real intervals and complex disks
```math
                       |w_\sigma|\le t\max(1,|\sigma\alpha|^n).
```
It contains $\gg t^d e^{nH}$ points. For instance shrink all radii by a fixed covering radius of a fundamental cell and compare volumes. All sides tend to infinity. Differences of points have absolute norm at most $(2t)^d e^{nH}<p$, so the points stay distinct modulo $p$.

Each point is a sum of the $2d$ chosen directions with integer coefficients $O(t)$. Over the real embedding space first write $w=y+\alpha^n z$ by assigning contracting and neutral coordinates to $y$ and expanding coordinates to $\alpha^n z$. Both vectors have largest coordinate norm at most $t$. Round $z$ to $z'\in DO$ with bounded embedding error. Then $w-\alpha^n z'$ belongs to $DO$ and has largest norm at most $t+O_\alpha(\max_\sigma(1,|\sigma\alpha|)^n)=O(t)$. Here $n\le a=O(\ln\ln p)$ while $\alpha$ is fixed. Express $w-\alpha^n z'$ in the first basis and $z'$ in the second unshifted basis. The reduced points thus lie in $O_{\alpha,\delta,r}(t^r)$ translates of a scalar multiple of $B$. Comparison with their count yields (6).

## Passing from progressions to arbitrary sets of small doubling

Let $R=\lfloor(1-\theta)d\rfloor+1$. Since $1-R/d<\theta$, (3) supplies a rank-$`R`$ progression of size at most $p^\theta$ containing the entire row. It has doubling at most $2^R$, by covering its doubled coordinate box with at most $2^R$ translates. This proves the upper bound in (1).

Fix $K<2^R$. Any $A$ allowed in (1) of doubling at most $K$ can be covered by a bounded number of translates of a progression of rank at most $R-1$ and size at most $|A|$. Indeed the Green–Ruzsa diameter theorem places a common affine image of $A$ within an interval shorter than $p/3$, since $|A|/p\le p^{\theta-1}$ and $K$ is fixed. In integer coordinates no two distinct pair sums can agree modulo $p$, so doubling is preserved. Apply the Green–Tao covering theorem with $\epsilon>0$ such that $\lfloor\log_2 K+\epsilon\rfloor<R$, then reduce the integer progressions modulo $p$ and undo the common affine map. Singleton sets can be covered directly. [Green and Ruzsa, Definition 1.1 and Theorem 1.2](https://arxiv.org/pdf/math/0403338#page=2) · [Green and Tao, Theorem 1.7](https://arxiv.org/pdf/math/0511069#page=3)

One translate receives a positive fraction of all the sites. Rank zero is impossible for large $p$, since the complete row consists of distinct residues: for $0<i<a$ the nonzero norm of $\alpha^i-1$ has magnitude at most $2^d e^{aH}<p$. For positive rank $r\le R-1$, (6) contradicts $|B|\le p^\theta$, including at $r=(1-\theta)d$ since $H>0$. This proves (1). For nonintegral $(1-\theta)d$, every such rank is strictly below the threshold. Then (5) bounds all visits to the bounded union by a constant, proving the assertion for arbitrary $m(a)\to\infty$.

## A restriction on inverses for slow growth

Fix **any** divergent function $F(a)$. If the original uniform positive binary growth exponent fails, there are eligible primes and multipliers with $\ln|\Sigma(W)|/a\to0$ for which the following holds simultaneously for every fixed $\theta<1$ and $K<\infty$: eventually each set of size at most $p^\theta$ and doubling at most $K$ contains at most $F(a)$ of the powers.

Indeed failure gives nontorsion units with $H\to0$. Taking the norm over each torsion-quotient class of conjugates preserves $H$ and yields power-stable units. Their degrees tend to infinity by bounded-degree finiteness. For the $`j`$th such unit one may take $d$ so large that $\lfloor\log_2 j+1\rfloor<d/j$. Use $\theta_j=1-1/j$ and $K_j=j$, for $j\ge2$. The covering theorem and (5) bound the number of sites in any qualifying set by $C_j E_0$, where $C_j$ depends only on $j$ and $E_0$ on the unit. Choose the prime sufficiently large at this fixed source to have $F(a)\ge C_j E_0$. At this source the embedding box of native binary sums has radii at most $a\max(1,|\sigma\alpha|^{a-1})$, so its lattice point count is $O_\alpha(a^d e^{aH})$. Enlarge the width until its normalized logarithm is at most $H+1/j$. There are arbitrarily large eligible degree-one reductions: completely split primes have fixed positive density for this fixed source, and primes in $(X,2X]$ with a root of order $\le\lceil\log_2(2X)\rceil$ divide the product of $N(\alpha^k-1)$ up to that order bound. Its logarithm is $O_\alpha((\ln X)^2)$, excluding only $O_\alpha(\ln X)$ such primes. This proves the assertion. In particular, extracting even a prescribed slowly diverging number of visits beyond $F(a)$ to one fixed-doubling set of fixed size exponent from **every** slow input would already settle uniform positive growth. [Power-stable class norm](counting-common-factors-with-one-prescribed-exponent-gcd.md#normalizing-the-source-and-keeping-every-stride) · [Equivalence with the ordinary binary rate](testing-binary-growth-on-one-growing-prime-stride.md)

The sharp ordinary binary exponent can also be tested at any prescribed intermediate progression length. Fix $k(a)\to\infty$ with $k(a)=o(a)$ and any fixed $\epsilon>0$. Keep only eligible colliding inputs satisfying $|\ln p/[k(a)\ln(p/L)]-1|<\epsilon$. The exponents $c>0$ for which $|\Sigma(W)|\ge e^{ca}$ eventually holds on this class are exactly those for the full test. Indeed for each inadmissible $c$, the growing-prime-stride theorem supplies a fixed reciprocal source of degree $d_0$ and native binary rate below $c$. Choose the prescribed stride to be the first prime $q\ge k(a)/d_0$, so $d_0 q\sim k(a)$ by the prime number theorem. The construction in that theorem gives a positive fraction of primes in every large dyad with a colliding mark of native degree exactly $d_0q$, whose normalized log support tends to the chosen rate. By (2) all these marks satisfy the interval restriction for large $a$. Every admissible exponent holds on the subclass by inclusion. [Growing-prime-stride realization and exact lane count](testing-binary-growth-on-one-growing-prime-stride.md#primes-realizing-every-failed-exponent)

For a finite check of (2), take $p=65519$, $x=30134$ and $a=4$. The marked polynomial is $T^2-T-1$. The following exhaustive search gives a shortest progression of 338 terms, and (2) rounds to two.

```python
from math import log

p, x = 65519, 30134
a = (p-1).bit_length().bit_length()-1
assert a == 4 and (x*x-x-1) % p == 0
assert all(pow(x, j, p) != 1 for j in range(1, (p-1).bit_length()))
sites = [pow(x, j, p) for j in range(a)]
best = p
for t in range(1, p//2+1):
    b = sorted(t*v % p for v in sites)
    gaps = [y-z for z, y in zip(b, b[1:])] + [p+b[0]-b[-1]]
    best = min(best, p-max(gaps)+1)
assert best == 338 and round(log(p)/log(p/best)) == 2
```
