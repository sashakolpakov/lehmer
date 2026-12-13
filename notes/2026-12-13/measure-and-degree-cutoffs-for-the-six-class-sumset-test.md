# Measure and degree cutoffs for the six-class sumset test

Let $\Sigma_b(z)$ be the ordinary subset sums of the first $b$ powers starting at one. For a prime $p$ put $n=\lceil\log_2p\rceil$, $a=\lfloor\log_2 n\rfloor$, and take $x$ of order at least $n$. For $2\le k\le a$ and $m=\lfloor a/k\rfloor$ the test is $|\Sigma_{km}(x)|^4>|\Sigma_m(x^k)|^5$. At $k=6$, a single failure implies a reciprocal unit $\alpha$ with
```math
               1\lt M(\alpha)<1.1553551,\qquad
               \mathbb Q(\alpha^6)=\mathbb Q(\alpha).
```
If $M(\alpha)\ge 2^{5/24}=1.1553526968\ldots$, that failure requires $6m>333333\deg\alpha$ and at least five conjugates on each side of the unit circle. In particular a failure with $6m\le333333\deg\alpha$ gives the stronger strict bound $M(\alpha)<2^{5/24}$. In the other direction, success at one fixed $k$ in the sufficient prime family forces every nontorsion unit to have $M>(48/25)^{1/k}$. [Original finite test, degree bound and choice of primes](a-single-sumset-test-on-the-residue-classes-of-the-original-powers.md)

## Upper bound at one finite width

Write $b=6m$, $u=5\ln2/24$, $d=\deg\alpha$ and $H=\ln M(\alpha)$. A failure supplies the nontorsion lift $\alpha$ with the same binary partitions. Its full log support per position is at most $u$. For any $t\ge1$ integral let $\Theta(Y)=\sum_{j\in\mathbb Z}\exp(-Yj^2)$, $C_t(H)=\ln\Theta(e^{2tH}/t)$ and $A_t(H)=(C_t(0)-C_t(H))/t$. The energy of two independent binary words gives the finite-width inequality
```math
 u\ge\frac{\ln|\Sigma_b(\alpha)|}{b}
        \ge A_t(H)+\min(d/b,1/t)C_t(H).
```
Indeed the support size bounds the inverse collision probability from below. The reflected Gaussian bound for that probability retains the term in the degree. Poisson summation with $Y=\pi^2t e^{-2tH}$ gives
```math
 0\le H-A_t(H)=\frac{\ln\Theta(Y)-\ln\Theta(\pi^2t)}{t}
            \le\frac{2e^{-Y}}{t(1-e^{-3Y})}.
```
Here $C_t$ decreases and $A_t$ increases. [Finite Gaussian bound for binary collisions](../../research/lehmer-mahler-measure/what-one-slow-binary-endpoint-costs-on-every-subset-of-its-sites.md#a-finite-bound-retaining-the-rank-in-each-arithmetic-progression) · [Theta transformation in this normalization](../../research/lehmer-mahler-measure/how-close-the-quadratic-character-test-comes-to-the-exact-mahler-threshold.md#the-finite-width-restriction)

Take $t=4$, $q=11553551/10^7$, $h=\ln q$, and $E=1/500000$. The rational checks
```math
 q^{24}(1-24E)>32,\qquad
 4(314159/100000)^2/q^8>1243/100,\qquad
 \sum_{i=0}^{31}\frac{(1243/100)^i}{i!}>250100
```
give $h-u>E$ and $h-A_4(h)<E$, using $2/[4\cdot250100(1-250100^{-3})]<E$. Thus even $H=h$ is excluded. Moreover $4(314159/100000)/q^8>39/10>e^{4/3}$, with the last bound obtained by summing through degree six and majorizing the tail from degree seven by a geometric series of ratio $1/6$. Poisson summation gives $C_4(h)\ge\tfrac12\ln(4\pi)-4h>2/3$. If $H\ge u$, the degree term is less than $u-A_4(u)<E$. Consequently $d/b<3E/2$, giving the asserted restriction on the width.

For the conjugate count let $G(v)=\lim_j j^{-1}\ln|\Sigma_j(v)|$. The shared-position inequality gives $\ln|\Sigma_b(v)|\ge\ln2+(b-1)G(v)$. Thus here $G(\alpha)<u$. Also $G(\alpha^4)\le4G(\alpha)<\ln2$ because the powers spaced by four occur in the full list. Some finite binary words therefore collide at $\alpha^4$. The path projection bound for four residue classes gives that the four largest positive logarithms of the conjugate moduli sum to at most $G(\alpha)$, with the same bound on the inverse side. If there are fewer than four, use all the positive ones. At $H\ge u$ both totals equal $H$ since $\alpha$ is a unit. At least five conjugates on each side are necessary. [Shared-position inequality](../../research/lehmer-mahler-measure/the-exact-binary-cutoff-on-a-salem-division-line.md) · [Four-dimensional projection from a collision](a-five-fourths-sumset-test-on-a-squaring-cycle.md#testing-several-conjugate-moduli-with-one-extra-subset-count)

The reciprocal minimal polynomial vanishes modulo $p$ at both $x$ and $x^{-1}$. These are distinct when $a\ge6$. Its resultant with the cyclotomic polynomial at $`R=\mathop{\mathrm{ord}}_p x`$ is therefore divisible by $p^2$, by reduction of the multiplication matrix at the two distinct roots. The root product bound gives $H\ge2\ln p/\varphi(R)-o(1)$ uniformly on this schedule. Hence the six-class test succeeds at every sufficiently large prime with $\varphi(R)\le9.5998n$. The strict comparison is $2^{10000}>q^{47999}$. [Reciprocity from the small measure and degree theorem](a-single-sumset-test-on-the-residue-classes-of-the-original-powers.md#why-six-is-the-first-open-choice) · [Divisibility at distinct roots and cyclotomic coefficient bound](totient-bounds-for-dissociated-power-positions-at-the-double-logarithmic-width.md#a-resultant-at-the-actual-order)

## An unconditional finite range for six classes

The six-class inequality holds at every eligible prime with $6\le a\le1211$. To see this let $P(s)$ be the linear interpolation of $\ln(1+j)$ at nonnegative integers $s=j$. For $N$ consecutive powers of an algebraic number of degree $d$, deletion and projection along one power give the lower bound $\ln|\Sigma_N|\ge dP(N/d)$. In detail, each full block of $d$ consecutive powers is a rational basis, and the remaining block of $j$ powers is independent. Adding a vector $v$ adds at least one new sum for every class of old sums modulo the rational line through $v$. In that quotient the preceding full bases still contain bases in dimension $d-1$, and the other vectors of the last independent block remain independent. Induction gives $(r+1)^{d-j}(r+2)^j$ sums from $r$ complete bases and the last $j$ sites, which is the stated bound. [Complete proof of the basis count](a-parity-obstruction-for-the-fourth-power-sumset-test.md)

At a six-class failure, with $s=m/d$, this would give $P(6s)\le(5s/4)\ln2$. Concavity and $P(0)=0$ make $P(6s)/s$ nonincreasing. At $s=201/56$ the reverse inequality follows from $22^{104}23^{120}>2^{1005}$. Hence $m/d>201/56$. Since the verified degree cutoff is $d\ge56$, we must have $m\ge202$ and $a\ge1212$.

## A lower bound forced by one working choice of k

For $0<s\le s_0=\ln(48/25)$ we have $A_1(s)>4s/5$. To prove this, write $Y=\pi^2 e^{-2s}$ and $E(s)=s-A_1(s)=\ln\Theta(Y)-\ln\Theta(\pi^2)$. With $j\in\mathbb Z$ drawn with probability proportional to $e^{-Yj^2}$, put $M_2=\mathbb E[j^2]$. Differentiation gives
```math
 E''(s)=4Y\big(Y\mathop{\mathrm{Var}}(j^2)-M_2\big)
         \ge 4YM_2\big(Y(1-M_2)-1\big).
```
Throughout the interval $Y\ge(3.141\cdot25/48)^2>2.676$ and $e^{-Y}<1/10$. Hence $M_2\le2\sum_{j\ge1}j^2/10^j=220/729<1/2$, which proves convexity. Since $E(0)=0$ it suffices that $E(s_0)<s_0/5$. Set $v=69/1000$. The Taylor sum through degree eight at $2.676$ exceeds $1/v$, and $[1+2v/(1-v^3)]^5<48/25$. These rational inequalities prove the desired strict bound on $\Theta(Y)$.

If a nontorsion unit has $H\le s_0/k$, normalize it, preserving $H$, so every power generates its field. The support at $\alpha^k$ through width $m$ has logarithm at least $m A_1(kH)>4mkH/5$. The numerator at $\alpha$ has logarithm at most $kmH+O_\alpha(\ln(km))$. The strict slope inequality gives failure for all sufficiently large widths. The scalar-reduction theorem for each fixed nontorsion unit transfers this to a positive proportion of primes in every sufficiently large dyad, with reducing multiplier of odd squarefree order above $\sqrt p$. Therefore any single fixed $k$ passing on the stated density-one family forces $H>s_0/k$ for all nontorsion units. The explicit retained fraction is then $0.67/\lceil k\ln(23)/(2\ln(48/25))\rceil$. [Prime family for fixed nontorsion units](which-exact-order-contains-the-most-inverse-power-centers-from-one-line.md) · [Extracting positions with distinct sums](how-many-original-power-positions-survive-deleting-disjoint-signed-returns.md)
