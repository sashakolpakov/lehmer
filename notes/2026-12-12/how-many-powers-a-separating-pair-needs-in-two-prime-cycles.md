# How many powers a separating pair needs in two prime cycles

Let the primary multiplier $x$ modulo $p$ realize the entire width-$`n`$ binary partition of a nontorsion unit $\alpha$ of degree $d\le\ln n$ and bounded log Mahler measure $H>0$. For a second prime $q$ where the minimal polynomial $P$ has a root, let $y$ be any root. Write $w_n(q,y)$ for the minimum number of nonzero coefficients of a signed polynomial $F$ of degree below $n$ with $F(y)=0$ modulo $q$ and $F(x)\ne0$ modulo $p$. Use $+\infty$ if there is no such polynomial. Each coefficient specifies an ordinary binary position belonging to just one of the two subsets. [The two-prime criterion](when-one-pair-of-binary-words-separates-two-prime-cycles.md)

Suppose $\alpha$ is a Salem number with $H\to0$, and fix $0<a<1$. Put $X=\exp(a nH)$ and $u=\ln(1/H)$. For all but a proportion tending to zero of the primes $q\in(X,2X]$ where $P$ has a root, **every root** satisfies
```math
     (a-o(1))\frac{nH}{u}\ \le\ w_n(q,y)                 \le (2a+o(1))\frac{nH}{u}.                              \tag{1}
```
The upper bound holds at **every** compatible prime. Its two subsets can have equal cardinality, and the powers on each side can be separated by at least $\lceil-\ln(1-e^{-H})/H\rceil$ positions. The constants $a$ and $2a$ in (1) leave a factor of two in the minimum weight. The asymptotic applies to any family with the stated hypotheses and does not assume the existence of Salem numbers tending to one.

## Why lighter signed words miss almost all secondary primes

This direction applies in every signature. A signed word with $F(x)\ne0$ has nonzero native norm bounded in absolute value by $n^d e^{(n-1)H}$. Every compatible prime giving $F(y)=0$ divides that integer. Since $1/H\ll(1+d)^2$ and $d\le\ln n$, its log is at most $(1+o(1))nH$. Thus a single word can hit $O_a(1)$ primes in the dyad. The prime-ideal estimate for the original family supplies at least $X^{1-o(1)}$ distinct compatible primes there, since its lower bound for prime ideals is $(X/\ln X)\exp[-O(d\ln(2d))]$, each rational prime accounts for at most $d$ ideals, and higher residue degrees contribute $O(d\sqrt X)$. [Dyadic prime estimate and norm bound](when-one-pair-of-binary-words-separates-two-prime-cycles.md#bounds-for-the-smallest-prime-with-the-same-word-partition)

There are at most $(k+1)(2en/k)^k$ signed words of weight at most $k\le n/2$. For $k=\lfloor(a-\delta)nH/u\rfloor$ with $0<\delta<a$ fixed, the log of this count is at most $(a-\delta+o(1))nH$. Hence the exceptional proportion is at most $\exp[-(\delta-o(1))nH]$. Taking successively smaller fixed $\delta$ gives the lower statement with an $o(1)$ loss. More explicitly, the finite count bounds the number of exceptional primes by $O_a((k+1)(2en/k)^k)$ without any root multiplicity factor.

## The two sparse subsets at every prime

Let $D=\lceil-\ln(1-e^{-H})/H\rceil$ and let $r>1$ solve $1-r^{-1}=r^{-D}$. Every length-$`m`$ word with successive ones at least $D$ sites apart gives a distinct native sum. Indeed at the largest differing site, the lower powers on the opposite side have normalized sum strictly smaller than $e^{-H}/(1-e^{-DH})\le1$. Each word uses at most $1+(m-1)/D$ sites. Their number is at least $r^m$ by the independent-set recurrence on a path with this spacing. [Finite separated-word count](../2026-12-09/how-much-ordinary-subset-growth-survives-a-minimum-space-between-ones.md#interval-coverage-for-the-real-base)

We have $D\sim u/H$ and $\ln r/H\to1$. For the latter write $f(h)=-\ln(1-e^{-h})/h$. Then $f$ decreases, $f(\ln r)=D$, and $0\le D-f(H)<1$. On $(0,H]$ its derivative has magnitude at least $-\ln(1-e^{-H})/H^2$, so $0\le H-\ln r=O(H^2/u)$. Choose
```math
                   m=\left\lceil\frac{\ln q+2\ln(n+1)}{\ln r}\right\rceil .
```
At large widths $m=(a+o(1))n<n$. Some cardinality layer of the separated words has more than $q$ distinct primary labels, since there are at most $n+1$ layers and $r^m\ge q(n+1)^2$. Two words in this layer give the same secondary residue. Removing their common positions gives (1). In fact this existence argument works with an arbitrary secondary multiplier, whether or not it is a root of $P$.

One can impose further integer equalities. For any integer $s\ge1$ with $s^2\ln(n+1)=o(nH)$, both subsets can have the same first $s$ binomial moments, retaining the same upper bound in (1). Classify a set $A$ by $\sum_{i\in A}\binom{i}{j}$ for $0\le j<s$. At most $(n+1)^{s(s+1)/2}$ classes occur by summing the binomial coefficients on the entire interval. Take $m$ as above with $2\ln(n+1)$ replaced by $(1+s(s+1)/2)\ln(n+1)$. Each moment is the coefficient of $Z^j$ in the corresponding word at $T=1+Z$, so the resulting signed witness is divisible by $(T-1)^s$ over the integers.

The same bound in (1) holds for a full radical $\gamma$ of a positive Salem number $\beta$ of small log measure $H$, provided $\gamma^b=\beta$, $[\mathbb Q(\gamma):\mathbb Q(\beta)]=b$, and the total degree of $\gamma$ is at most $\ln n$. The absolute-height formula gives $\ln M(\gamma)=H$. In the $b$ residue classes of the exponents modulo $b$, use the separated code at $\beta$ independently. The lane sums determine their total uniquely because the first $b$ powers of $\gamma$ are a basis over $\mathbb Q(\beta)$. On the first $m$ sites there are at least $r^m$ primary labels and each set uses at most $m/D+b$ sites. Here $b\le d\le\ln n=o(nH/u)$, so the conclusion and the extra moment conditions follow unchanged. The spacing for this extension is within each lane.

For the degree-ten Lehmer polynomial, the roots $4355$ modulo $65537$ and $16$ modulo $67$ give a concrete moment-preserving pair. The two index sets are $`\{0,15,28\}`$ and $`\{2,14,27\}`$. Each has cardinality three, index sum $43$, and gaps at least twelve. Their values modulo $67$ both equal $5$, and their values modulo $65537$ are $26627$ and $28276$ respectively. Thus the witness is divisible by $(T-1)^2$ and separates the two ordinary prime cycles.

The lower counting bound reaches the same order at any signature with $H\to0$. For a complex expanding conjugate of log modulus $h$, the separated-code argument can also use $D=\lceil\ln(2/(1-e^{-h}))/h\rceil$: the combined tail of both words, divided by the leading modulus, is strictly less than $(e^{-h}+e^{-Dh})/(1-e^{-Dh})\le1$. Its rate is asymptotic to $h$ as $h\to0$. This proves the upper weight scale $2\ln q/\ln(1/h)$ whenever $\ln n=o(\ln q)$ and $\limsup (\ln q)/(nh)<1$. If $h/H$ tends to zero the argument only guarantees existence in those smaller prime cycles. The fixed positive exponent in the unrestricted Lehmer problem remains open.

## The minimum number of distinct powers needed to reach a residue

On the same Salem family with $X=\exp(a nH)$, let $l_y(z)$ be the least size of a subset of the first $n$ positions with sum $z$ in $C_q$. Give zero the empty representation and write $l_y^+(0)$ if the representing subset must be nonempty. At a proportion tending to one of the compatible primes $q\in(X,2X]$, every root $y$ has both of the following properties.

* A proportion tending to one of the residues $z$ satisfy $l_y(z)=(1+o(1))a nH/u$.
* **Every** residue has a nonempty representation using at most $(2+o(1))a nH/u$ distinct positions. This includes zero. Any such positive zero sum is nonzero at the primary mark, since its native value is strictly positive at the real Salem conjugate.

Thus the typical cost has leading constant one. For nonempty zero sums the lower bound in (1) still applies outside its exceptional primes, because each positive zero sum is a signed witness. Its worst-target upper bound retains the factor two. The outputs are computed using the original powers, each usable once.

Here is the uniform estimate giving these statements. Fix $\delta>0$ with $a+\delta<\min(1,2a)$. Use just the first $m=\lceil(a+\delta)n\rceil$ positions. Separate the even and odd exponents into two lists. Independently on each list use the separated-word construction at the real base $\alpha^2=e^{2H}$ with gap $D_2=\lceil-\ln(1-e^{-2H})/(2H)\rceil$ in its own list. Omit the empty word, then sample uniformly among the remaining words. Each list has $J=m/2+O(1)$ sites. All its native values are distinct by the real separation inequality, including on the odd list by multiplying by the unit $\alpha$. Its number of values satisfies $K\ge r_2^J-1=\exp[(a+\delta+o(1))nH]$, where $1-r_2^{-1}=r_2^{-D_2}$. Every word uses at most $1+J/D_2=(a+\delta+o(1))nH/u$ powers. Here $\ln r_2\sim 2H$ and $D_2\sim u/(2H)$.

Apply the rectangular additive large sieve to the probability measure on each of the two native lists separately. Its squared $\ell^2$ norm is $1/K$. Its archimedean box has volume at most $n^d e^{mH}$ in real embedding coordinates, with two coordinates per complex pair. The field discriminant obeys $\ln|\Delta|=O(d\ln(2d))$. The bound, summed over degree-one prime ideals of norm in the dyad and their nontrivial characters, is consequently
```math
  C^d\big(n^d e^{mH}+|\Delta|X^2\big)/K
              \le \exp[(a-\delta+o(1))nH].
```
The choice $a+\delta<2a$ was used in the last step. Primes dividing the power-basis index are below the dyad since $`\ln|\mathop{\mathrm{disc}}(P)|=o(\ln X)`$, so each root corresponds to such an ideal. Excluding at most $\exp[(a-\delta/2+o(1))nH]$ rational primes, both lists at every root have nontrivial Fourier energy $E=\sum_{h\ne0}|\widehat\mu(h)|^2\le\exp(-\delta nH/2)$. This is a vanishing fraction among compatible primes by the count above. [Rectangular sieve with the degree and discriminant explicit](../../solved-conjectures/research/lehmer-mahler-measure/simultaneous-pointwise-mixing-at-prime-reductions-of-small-measure-units.md#a-rectangular-large-sieve-with-the-discriminant-visible)

For one list the fraction of missing residues is at most $E$, by Plancherel applied to $q\mu(z)-1$. This gives the typical upper bound. The total number of subsets of all $n$ positions of size at most $(a-\delta)nH/u$ is at most $\exp[(a-\delta+o(1))nH]$, giving the typical lower bound at every prime. For the sum of the two lists the nontrivial Fourier absolute sum is at most the geometric mean of their energies by Cauchy–Schwarz. Thus every residue has relative probability within $\exp(-\delta nH/2)$ of uniform under the sum, and the two disjoint lists give a genuine subset with at most $(2a+2\delta+o(1))nH/u$ positions. One can let $\delta$ decrease to zero along a diagonal, using the estimates for each fixed $\delta$. The full radical extension above follows by using even and odd positions **within each lane** and the independent basis across lanes. The $O(b)$ endpoint corrections in the bit counts and the $O(bH)$ logarithmic cost of partially filled lanes are negligible; one may omit only the all-empty configuration in each entire list.

## A fixed-source consequence at Lehmer's degree-ten Salem number

There is also an unconditional conclusion without a small-height limit. For a fixed Salem base $1<\beta<\sqrt2$, let $H=\ln\beta$, $a\in(0,1)$, $X=e^{anH}$, and put
```math
      D_j=\left\lfloor\frac{-\ln(1-\beta^{-j})}{j\ln\beta}\right\rfloor,
             \qquad j=1,2.
```
For $z$ uniform in $C_q$, a proportion $1-o(1)$ of targets at a proportion $1-o(1)$ of compatible dyadic primes are representable by at most $(a/D_1+o(1))n$ distinct powers. Every target at those primes has a nonempty representation of size at most $(a/D_2+o(1))n$. The estimates hold simultaneously at every root. For Lehmer's polynomial these two denominators are $11$ and $3$.

To see this, use the interval-coverage form of the separated-word bound. For base $\beta^j$ and spacing $D_j$, it supplies at least $(\beta^j)^J$ **distinct** native values on $J$ sites: the first-digit maps cover an interval and each width-$`J`$ continuation has diameter at most $(\beta^j)^{-J}$ times the interval's length. Choose one admissible representative per value. On a single prefix of length $(a+\delta)n$ at $j=1$, the sieve bound above covers almost all targets. At $j=2$ apply it independently on the two parity lists of the same prefix, removing the empty value in both lists, to cover every target. Take successively smaller $\delta>0$. [Separated words and interval coverage](../2026-12-09/how-much-ordinary-subset-growth-survives-a-minimum-space-between-ones.md#interval-coverage-for-the-real-base)

The same fixed-source code at spacing $D_1$ gives a sparse sampling law for secondary collision primes. Draw two independent words by sampling their **distinct admissible native values** uniformly, then taking the chosen representative. If they differ, the signed difference uses at most $2+2n/D_1$ powers. Its normalized ranked log prime divisors at degree-one reductions have the Poisson–Dirichlet limit with parameter one. Indeed the collision probability of the two native values is at most $e^{-nH}$ by interval coverage, and the available logarithmic norm bound is $B=(n-1)H+d\ln n=nH+o(n)$. These are exactly the hypotheses of the multiple-prime collision argument. For Lehmer's number the sampler uses at most $1+n/11$ powers per set. [Multi-prime collision criterion](which-secondary-prime-cycles-identify-two-random-ordinary-words.md#from-simultaneous-collisions-to-the-ranked-list)

At width $96$ there is a finite instance where zero actually costs more than every other target. At $y=3971$ modulo $7457$, a root of Lehmer's polynomial, **each of the $7456$ nonzero residues is a sum of exactly three distinct powers on the first $96$ sites, while zero is not**. The counts of residues with minimum ordinary costs $0,1,2,3$ are respectively $1,96,3624,3736$. The cheapest nonempty zero costs four, attained by positions $`\{0,2,34,42\}`$. A minimum-cost dynamic program and direct enumeration of all singletons, pairs and triples gave these counts independently. The positive four-term word survives at any faithful primary mark since it is positive at the real Salem root. The following finite check uses the exact-weight sets.
```python
from itertools import combinations

q, y, n = 7457, 3971, 96
powers = [pow(y, i, q) for i in range(n)]
reached = set()
for k in range(4):
    residues = {sum(terms) % q for terms in combinations(powers, k)}
    print(k, len(residues), 0 in residues, len(residues - reached))
    reached.update(residues)
assert sum(powers[i] for i in (0, 2, 34, 42)) % q == 0
```
