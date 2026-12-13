# How many short block tests detect a hidden radical at one prime

Write $n=\lceil\log_2p\rceil$. A query selects a set $J\subset[0,n)$ and receives the entire partition of $\{0,1\}^J$ by equality of the binary sums at a multiplier $x$. A free answer means every word has its own endpoint. This includes tests of support sizes, fiber multiplicities, and arbitrary choices of binary block lists on the queried sites. The prime is public. The multiplier is accessed through these partitions. Giving its numerical residue would allow direct evaluation.

Fix a nontorsion algebraic unit $\alpha$ with $H=\ln M(\alpha)<\ln2$, and fix $0<\epsilon<\ln2-H$. On a positive proportion of primes in every sufficiently large width dyad, the following comparison holds on the same prime.

* The ordinary support at $2$ is all of $\mathbb F_p$. There are at least $c n$ distinct multipliers $x_b$ with support of size at most $e^{(H+\epsilon)n}$. All these multipliers, including $2$, have order greater than $p^{1/3}$.
* For a query in at most $t$ intervals of length at most $m$ with $m=o(n)$, at most $C_\alpha t(t-1)m$ of the listed marks can give a nonfree answer. The constant may also depend on $\epsilon$. At $2$ every such answer is free simultaneously, provided $t(\ln(2n)+m\ln3)\le(\ln2-\eta)n$ for a fixed $\eta>0$. In particular this covers arbitrarily placed logarithmic blocks and any fixed $t$.
* For fixed $t,m=m(n)$ in this range, a procedure that distinguishes $2$ from every listed mark must therefore use $\Omega_{\alpha,\epsilon,t}(n/m)$ queries when $t\ge2$. This also holds for randomized procedures with error at most $1/3$ on each input and a uniform bound on the number of queries. For a sufficiently large fixed $t$ depending on the seed, $O_{\alpha,\epsilon}(1+n/m)$ queries suffice. For consecutive tests of total span smaller than $c'n$ every slow mark gives a free answer, however many tests are run.

The support exponent can be made arbitrarily small if Lehmer fails by fixing the seed and tolerance after the desired exponent. The prime proportion and the constants in the query bounds then depend on that choice. Earlier work supplies linear-degree packets and a long free prefix, as well as mixed Fourier moments on four or five dispersed windows. The query bound concerns adaptive choices of arbitrarily placed windows and the explicit comparator $2$ at the same prime. [Linear-degree radical packets](../2026-12-09/how-much-native-degree-the-collisions-on-every-dense-layout-can-require.md) · [Five-window moments](five-signed-powers-and-mixed-moments-on-a-dense-set-of-short-windows.md) · [Finite block criterion](multiplying-independent-short-word-lists-at-every-prime.md#the-missing-uniform-exponent)

## Constructing the comparison

Take a sufficiently large constant $U$, and consider integers $n/U\le b\le2n/U$. Put $K=\mathbb Q(\alpha)$ and let $P$ be the minimal polynomial of $\alpha$. There is a fixed product $D$ of primes, including 2, such that $P(T^b)$ is irreducible whenever $(b,D)=1$. Indeed the class of $\alpha$ in the unit group of $K$ modulo torsion is a nonzero integer vector, so $\alpha$ is a prime power in $K$ for only finitely many prime exponents. Apply the binomial criterion over $K$ at odd $b$ and multiply the relative degree by $[K:\mathbb Q]$. A root $\gamma^b=\alpha$ then has independent coordinates $1,\gamma,\ldots,\gamma^{b-1}$ over $K$. [Capelli's criterion, Theorems 8.1–8.2](https://arxiv.org/pdf/0904.3057#page=27)

Start at primes splitting completely in a fixed normal closure of $K$, and take one reduction $y$ of $\alpha$. On a positive proportion of all dyadic primes at least $c n$ values of $b$ in the interval have $(b,D(p-1))=1$. To recall the count, exclude primes up to a large fixed cutoff $E$ containing those of $D$ from $b$ first. The surviving relative fraction tends to $\delta_E=\prod_{\ell\le E}(1-1/\ell)$. Over all dyadic primes, the mean of $\sum_{E<\ell\le2n/U,\,\ell\mid p-1}1/\ell$ over prime $\ell$ is $O(1/E)$ by Brun–Titchmarsh. Each such prime removes fraction $O(1/\ell)$ of the $b$ interval. Choose $E$ so that $E\delta_E$ is sufficiently large relative to the reciprocal split density, then use Markov. This also works with any larger fixed $U$. By the norms of $\alpha^j-1$ and $2^j-1$ for $j\le(2^n)^{1/3}$, only $O_\alpha(2^{2n/3}/n)$ dyadic primes yield a small order for either seed. Put $x_b=y^{b^{-1}\bmod(p-1)}$. Its order equals that of $y$. Equality of two such roots would force that order to divide $b-b'$, so the marks are distinct. [Dyadic packet count](../2026-12-09/how-much-native-degree-the-collisions-on-every-dense-layout-can-require.md#a-planted-return-with-linear-stride)

All full-width signed returns at these marks can simultaneously be taken to agree exactly with those at $\gamma$. At the seed the signed supports on $l$ sites have size at most $e^{lH+O_\alpha(\ln(2l))}$ by counting order points in the embedding box. Take $U$ so large that this size is at most $e^{l(H+\epsilon/2)}$ for all lane lengths $\lfloor n/b\rfloor,\lceil n/b\rceil$. Grouping by residue class modulo $b$ gives at most $e^{n(H+\epsilon/2)}$ signed values at $\gamma$. For each distinct nonzero value keep one polynomial $W$. Its nonzero integer norm has log magnitude at most $b\deg(P)\ln n+nH$. Each costs only polynomially many dyadic prime divisors, also after summing over $b$. Since $H+\epsilon/2<\ln2$ all these exclusions together have relative density zero. Every evaluation map taking $\gamma$ to $x_b$ preserves each signed relation, and a spurious zero would be detected by one of the chosen norms. The support upper bound follows from the same lane count. [Signed-value prime sieve](../2026-12-09/how-much-native-degree-the-collisions-on-every-dense-layout-can-require.md#degree-independence-and-decoding) · [Fixed-field embedding bound](https://arxiv.org/pdf/1810.13363#page=4)

A potential return on $J$ must have at least two distinct sites in one residue class modulo $b$, by coordinate independence. Within a window this is impossible for $m<n/U$. For two different windows their positive differences lie in at most two intervals of at most $2m-1$ integers each. A positive difference equal to $lb$ has $1\le l\le U$. Counting the possible $b$ for every such $l$ gives at most $O_U(m)$ per pair of windows. This proves the per-query bound and also proves exact freedom on all intervals of span at most $n/U$.

For the mark $2$, any nonzero signed polynomial on $n$ sites gives an integer of absolute value in $[1,2^n-1]$ by dominance. It can have at most one dyadic prime divisor. There are at most $(2n)^t3^{tm}$ such tests on all eligible window configurations, since one can enlarge each window to length $m$ in $[0,n)$ and pad the list of windows. The assumed exponential margin makes the total prime exclusions negligible. Finally the $n$ ordinary binary bits at $2$ represent every integer in $[0,2^n)$.

For an adaptive procedure follow its sequence of queries on free answers. A union bound on this one sequence leaves at least $cn-C_\alpha\sum_i t_i(t_i-1)m_i$ indistinguishable marks. The proof applies to mixed query budgets as long as the indicated window families give free answers at $2$. For a randomized procedure couple its coins on input $2$ and on a uniform hidden mark. The probability of ever producing different answers is at most $C_\alpha\sum_i t_i(t_i-1)m_i/(cn)$ for any uniform cost bound. Distinguishing with error $1/3$ on each input requires an output probability difference of at least $1/3$.

For the matching upper bound select a fixed nonzero signed return $W(\alpha)=0$, with minimal exponent zero, degree $s$ and weight $u$. It exists since $H<\ln2$ and the binary support bound eventually drops below the word count. Choose $U>4s$. A query at trial stride $b_0$ takes one interval of length $m$ starting at $e b_0$ for each exponent $e$ used by $W$. For every integer $b_0\le b\le b_0+\lfloor(m-1)/s\rfloor$, its sites include all exponents of $W(T^b)$. Scanning the stipulated stride interval therefore detects a collision for every hidden mark in $O_s(1+n/m)$ queries using $u$ windows each. All queries fit inside the physical width for $m=o(n)$. At $2$ the answers are free under the same negligible exclusion for $u$ windows. In particular the order of the lower bound is attained when that fixed arity is available.

## A fixed number of windows can give identical answers at every placement

There is also an unconditional distinction for every fixed $t\ge2$, with an explicit support loss depending on $t$. Take the real multinacci unit $\beta_t\in(1,2)$ satisfying $\beta_t^t=1+\cdots+\beta_t^{t-1}$. Its other conjugates are contracting, so $M(\beta_t)=\beta_t$. In a nonzero signed return, its largest power $\beta_t^N$ cannot be balanced by $t-1$ or fewer smaller distinct powers. Even the sum of the $t$ immediately preceding powers only equals $\beta_t^N$. Thus the minimum signed weight is exactly $t+1$. [Multinacci minimal polynomial and conjugates](../../solved-conjectures/research/lehmer-mahler-measure/exact-first-meeting-times-at-moving-multinacci-roots.md)

With this seed every union of $t$ windows of length $m\le n/U$ places at most $t$ sites in any one residue class modulo $b$. Every such union is free at *all* the listed marks. Taking $m=O(\ln n)$ gives simultaneous freedom at $2$ as well. With $t+1$ singleton sites $0,b,\ldots,tb$ a collision occurs. Choose $\epsilon=(\ln2-\ln\beta_t)/2$. Since $2-\beta_t=\beta_t^{-t}\ge2^{-t}$ we get
$$
   |S_n(x_b)|\le 2^n\exp(-2^{-t-2}n)<2p\exp(-2^{-t-2}n).
$$
This yields unlimited identical $t$-window answers. At arity $t+1$, the preceding query bounds give the exact order $\Theta_t(n/m)$ for this family when $m=O(\ln n)$. The gap here is relative to full binary growth. Ruling out every positive support exponent requires the small-measure hypothesis above.

For a finite example take $p=8273$, $n=14$, and $x=1992$ of order $4136$. Its cube is $3549$, a root of $T^3-T^2-T-1$ modulo $p$. The order of $2$ is $2068$. Both marks are free on every union of three windows of length two. There are 276 distinct masks obtained from three distinct starts, and these also cover every shorter test by restriction. Full support sizes are respectively $7307$ and $8273$. Four singleton sites expose $1+3549+3895=7445$ at $x$, on exponents $0,3,6,9$. The following integer calculation verifies the counts.

```python
from itertools import combinations

p, n = 8273, 14
masks = {
    tuple(sorted({j for i in starts for j in (i, i + 1)}))
    for starts in combinations(range(n - 1), 3)
}

def support(a, sites):
    values = {0}
    for j in sites:
        weight = pow(a, j, p)
        values |= {(v + weight) % p for v in values}
    return len(values)

assert len(masks) == 276
for a in (1992, 2):
    assert all(support(a, sites) == 2**len(sites) for sites in masks)
assert [support(a, range(n)) for a in (1992, 2)] == [7307, 8273]
assert [pow(1992, j, p) for j in (0, 3, 6, 9)] == [1, 3549, 3895, 7445]
```
