# Which degrees can change the tail of the minimum subset-sum series?

For a nontorsion algebraic unit $x$, write $Y_n(x)$ for the number of distinct sums of subsets of $1,x,\ldots,x^{n-1}$. Write $b_n$ for the minimum over all such units, and let $\tau=1.176280818\ldots$ be the exterior root of $X^{10}+X^9-X^7-X^6-X^5-X^4-X^3+X+1$. The stable degree of $x$ is the least algebraic degree of a positive power of $x$.

There is a fixed degree cutoff on the class of stable degree at most 55. **Ordinary degrees through 49 suffice at every width**, even though the class contains units of unbounded ordinary degree. At widths from 3 onward every minimizing polynomial in this class has degree at most 49. The proof also removes every polynomial of degree at least 50 and measure at least $6/5$ from the unrestricted minimization at these widths.

For **every width $n\ge6000$**, a unit attaining $b_n$ is either $\tau$, up to sign, inversion and conjugacy, or has all the following properties.

* Its minimal polynomial $P$ is reciprocal and has even degree $d$, with $56\le d<n/16$.
* Every positive power of $x$ has degree at least 56.
* $1<M(P)<1.188$, and the nonzero exponents of $P$ have greatest common divisor one.

For **every $n\ge262144$**, the same assertion holds with $d<n/18$ and $M(P)<1.177$. Both assertions concern the actual minimizers at each width. In particular, on allowing arbitrarily large degrees but restricting the stable degree to 55, **the unique minimizing class is the degree-ten class at every width from 6000 onward**. The difference of its ordinary minimum generating function and $\sum_nY_n(\tau)z^n$ is a polynomial of degree at most 5999. Each coefficient of that polynomial is an effective finite integer calculation. The theorem specifies its degree bound without having to enumerate its coefficients. [Small-measure classification at stable degree 55](../2026-12-14/the-rational-degree-series-at-bounded-stable-degree.md#the-exact-series-at-stable-degree-55-and-threshold-65) · [Mossinghoff, Rhin and Wu, degree minima and complete low-degree lists](https://doi.org/10.1080/10586458.2008.10128872)

There is also a sharp positive bound. **For every $n\ge1$ and every unit of stable degree at most 55, $Y_n(x)\ge\tau^n$.** Indeed take an integer $j$ with $nj\ge6000$. Concatenation and the tail minimum give $Y_n(x)^j\ge Y_{nj}(x)\ge Y_{nj}(\tau)\ge\tau^{nj}$. The last inequality holds because the ordered real binary sums at $1<\tau<2$ have consecutive gaps at most one and span $(\tau^{nj}-1)/(\tau-1)$. The lattice upper bound gives $Y_n(\tau)^{1/n}\to\tau$, proving optimality. Proving the sharp exponential lower bound in this class requires no calculation of the remaining 5999 prefix coefficients. The same lower bound holds at every degree and every width when $M(x)\ge1.17633$, by the two-group inequality below: its exponential base at that threshold exceeds $1.176281>\tau$. [Real gap and lattice estimates](when-lehmer-subset-sums-become-fewer-than-plastic-subset-sums.md#an-upper-bound-from-lattice-volume-in-the-neutral-embeddings)

## Comparing exponential growth with an explicit remainder

For $n\ge236$ the lattice volume bound for $\tau$ is $Y_n(\tau)\le U_n=C(n+7/10)^8h^n$, with $h=117629/100000$ and an explicit rational $C$. The two-group collision estimate with $\Theta(t)=\sum_{j\in\mathbb Z}e^{-tj^2}$ gives $Y_n(x)^2\ge [\Theta(1/2)/\Theta(M(x)^4/2)]^n$. The following strict inequalities hold in each row.

~~~math
      U_N\lt R^N,\qquad
      h\left(1+\frac{1}{N+7/10}\right)^8\lt R,\qquad
      R^2\Theta(m^4/2)<\Theta(1/2),\qquad R^k\lt k+1 .
~~~

| $N$ | $m$ | $R$ | $k$ |
| ---: | ---: | ---: | ---: |
| 6000 | 1.188 | 1.1878 | 16 |
| 262144 | 1.177 | 1.1768 | 18 |

The ratio $U_{n+1}/U_n$ decreases. Hence the first two comparisons prove $U_n<R^n$ throughout $n\ge N$. Monotonicity of theta and the third comparison then eliminate every $M\ge m$ in every degree. The verifier below uses a finite lower sum in the binomial expansion of $(R/h)^N$ and Taylor inequalities for theta. [Lattice-volume constant and proof](when-lehmer-subset-sums-become-fewer-than-plastic-subset-sums.md#an-upper-bound-from-lattice-volume-in-the-neutral-embeddings) · [Two-group Gaussian inequality](../2026-12-12/optimizing-the-gaussian-bound-for-a-failure-of-digit-reversal.md#the-temperature-and-the-original-fair-word)

If $d\ge n$, every sum is distinct. For $d<n$ write $n=qd+t$ with $0\le t<d$. The independent-sublist bound gives $Y_n(x)\ge(q+1)^{d-t}(q+2)^t$. If $d\ge n/k$, the $d$ integers consisting of $d-t$ copies of $q$ and $t$ copies of $q+1$ sum to $n$ and are each at most $k$. Since $\log(1+j)/j$ decreases, $j+1\ge(k+1)^{j/k}$. Thus $Y_n(x)\ge(k+1)^{n/k}>R^n$ by the fourth comparison. The same inequality holds for the collision-free case. This removes the entire range $d\ge n/k$ at each late width. [Counting independent sublists in consecutive power bases](binary-subset-sum-minima-through-width-48.md#excluding-all-degrees-above-eight)

## A fixed degree cutoff independent of the width

Both $\tau$ and the plastic root $\rho$ have stable degree at most 55, so either supplies an upper bound for the minimum in both problems. Suppose $d\ge50$ and $M\ge6/5$. Retain the degree factor in the two-group collision bound. With $A=2.5066<\Theta(1/2)$ and $B=1.74097>\Theta((6/5)^4/2)$ it gives

~~~math
             Y_n(x)^2\ge A^n/B^{\max(n-100,0)} .
~~~

At $3\le n\le50$, all $2^n$ values differ, and the golden ratio supplies a collision. At widths 51 through 235 the right side strictly exceeds $Y_n(\rho)^2$, checked from its exact rational series. For $n\ge236$ form $J_n=U_n^2B^{n-100}/A^n$. Its successive ratio is $h^2(B/A)(1+1/(n+7/10))^{16}$, strictly decreasing in $n$. Exact comparisons put this ratio above one at 401 and below one at 402. **The single rational comparison $J_{402}<5/9$ settles the entire tail.** Every such $x$ strictly loses to $\tau$ on this tail.

For the remaining $M<6/5$ at stable degree at most 55, the classification and strict substitution argument below leave only the degrees 10 and 18 for a minimizer. This proves the fixed cutoff 49. One fixed finite list of integer polynomials actually suffices. At $n\ge49$ all $M\ge8/5$ are excluded by the one-group theta comparison against the plastic count, uniformly in degree. This follows at widths 49 through 104 by the finite comparisons and at later widths already with the smaller threshold $69/50$. At widths 3 through 48 the minimizing golden and plastic classes are known. Enumerate monic unit polynomials of degree $d\le49$ with $|P_j|\le(8/5)\binom dj$, retaining the noncyclotomic irreducibles with measure below $8/5$. All of them automatically have stable degree at most 55. This finite list and the tail at width 6000 determine the restricted series. [Exact one-group comparisons and minimum through 56](the-exact-minimum-subset-sum-series-for-units-of-pisot-measure.md)

## Why a proper power substitution cannot minimize

At every width $n\ge3$ the golden ratio gives a collision, so $b_n<2^n$. Suppose a minimizer has minimal polynomial $P(X)=Q(X^j)$ for some $j>1$. With $y=x^j$ one has $[\mathbb Q(x):\mathbb Q(y)]=j$ by irreducibility and the degrees. The independent exponent classes modulo $j$ factor $Y_n(x)$ into the product of the individual counts $Y_l(y)$, with lengths summing to $n$. This product is at least $Y_n(y)$ by concatenation. In particular $Y_n(y)<2^n$.

Choose a signed relation at $y$ of least possible exponent span $L$. It has nonzero endpoints, and $L\le n-1$. For every cut $0<u<n$, shifting it to start at $\max(0,u-L)$ keeps it in the word and places an endpoint on each side. Each side has span less than $L$, so its contribution is nonzero. The two words defined by the positive and negative terms give different endpoint pairs before concatenation and the same endpoint afterwards. Hence $Y_u(y)Y_{n-u}(y)>Y_n(y)$ for every nontrivial cut. There are at least two nonempty exponent classes, and grouping them into two parts gives $Y_n(x)>Y_n(y)$, a contradiction. The same argument applies within the bounded-stable-degree class because taking $x^j$ preserves the stable degree.

The remaining unrestricted minimizers are reciprocal by Smyth's bound, which exceeds both table values of $m$. Irreducible reciprocal nontorsion polynomials have even degree. For a unit of stable degree at most 55 and measure below $6/5$, the classification cited above leaves only substitutions into the two signed Salem classes of degrees 10 and 18. The degree-18 measure exceeds $297/250$, as one can check at that rational point in its polynomial with unique exterior root. The degree-ten class is $\tau$. Within the bounded-stable-degree minimization, the same comparisons against $Y_n(\tau)$ hold, and the preceding strict inequality excludes every proper substitution. This proves uniqueness there. [Smyth’s nonreciprocal bound](https://doi.org/10.1112/blms/3.2.169) · [Census and substitution classification](../2026-12-14/the-rational-degree-series-at-bounded-stable-degree.md#the-exact-series-at-stable-degree-55-and-threshold-65)

For the finite prefix at stable degree at most 55, enumerate all nonzero signed collision polynomials of span below $n$. Only their noncyclotomic irreducible factors can improve the collision-free value $2^n$. Count binary remainders for each factor in the class. Membership is decidable: for a polynomial of degree $d$ a root ratio which is a root of unity has order $v$ with $\varphi(v)\le d^2$, hence $v\le2d^4$. Power all roots to the least common multiple of the positive integers up to $2d^4$ and count the distinct results by squarefree factorization. This gives the stable degree. The fixed degree-49 list above gives the smaller uniform enumeration for this prefix. The degree-ten source suffices on the entire tail.

## The remaining unrestricted generating function

For each $n\ge6000$, minimize $Y_n$ over $\tau$ and the reciprocal units in the indicated degree and measure range, using the tighter range from 262144 onward. Call this finite minimum $w_n$. At fixed $n$ the degree and measure bounds give finitely many possible integer coefficient lists. The theorem proves $w_n=b_n$ at all these widths. Consequently the exponential generating functions $\sum_{n\ge0}b_n z^n/n!$ and $\sum_{n\ge6000}w_n z^n/n!$ differ by a polynomial. Either both or neither satisfy the bound on the negative real axis

~~~math
  \limsup_{t\to\infty}\frac1t\log
        \left|\sum_{n\ge6000}w_n\frac{(-t)^n}{n!}\right|\le\frac12 .
~~~

A proof of this bound gives $M(x)\ge101/100$ in every degree by the integer recurrence criterion. The displayed estimate for the remaining units, or a constant upper cutoff on their degrees, is open. The bound $d<n/18$ still permits degrees tending to infinity with $n$. [Negative-ray criterion and explicit one-percent margin](a-one-percent-gap-from-binomial-differences.md)

A constant degree cutoff for the unrestricted minimizers would itself prove a uniform gap. Indeed, suppose that at every sufficiently large width some minimizer has degree at most a given $D$. These minimizers have measure below $8/5$ by the comparison above. Enumerate the finite list of monic unit polynomials with $d\le D$ and $|P_j|\le(8/5)\binom dj$, omitting cyclotomic and reducible polynomials. For each remaining polynomial choose an embedding with root modulus greater than one, which exists by Kronecker's theorem. Take one integer $K$ for which all the selected moduli raised to $K$ exceed two. Every $`K`$th original power then has distinct binary subset sums by dominance of the largest differing term. It follows that $b_n\ge2^{\lceil n/K\rceil}$ at every sufficiently large width. For each fixed unit $x$, lattice counting gives $\limsup Y_n(x)^{1/n}\le M(x)$, hence $M(x)\ge 2^{1/K}$ in every degree. This explains precisely the force of upgrading the moving degree bound to a fixed one. [Embedding-box count](a-finite-degree-test-from-binomial-differences-of-subset-sum-minima.md#the-integer-sequence-and-its-lower-growth)

Run this certificate from the repository root.

~~~python
from fractions import Fraction as F
from math import comb
import sys

sys.path.insert(0, "notes/2026-12-15")
from verify_eventual_reciprocal_minimizers import THETA_LOWER, check_gaussian_bounds, theta_upper
from verify_lehmer_plastic_support_crossover import LEHMER, LOW, HIGH, evaluate, plastic_lexicographic_counts

check_gaussian_bounds()
endpoint = F(1176281,1000000)
assert evaluate(LEHMER,endpoint) > 0 and LOW < endpoint < HIGH
assert endpoint**2 * theta_upper(F(117633,100000)**4/2) < THETA_LOWER
C = F(1001,1000)**2 * LOW/(LOW-1)**2 * F(16,36497) * F(32,35)**8 / (24*F(314,100)**4)
A, B = THETA_LOWER, F(174097,100000)
assert theta_upper(F(6,5)**4/2) < B
plastic = [1] + plastic_lexicographic_counts(235)
assert all(plastic[n]**2 * B**max(n-100,0) < A**n for n in range(51,236))
ratio = lambda n: HIGH**2 * B/A * (1+1/(n+F(7,10)))**16
assert ratio(401) > 1 > ratio(402)
assert (C*(402+F(7,10))**8*HIGH**402)**2 * B**302 < F(5,9)*A**402

for N, m, R, k in [(6000,F(297,250),F(5939,5000),16),
                     (262144,F(1177,1000),F(1471,1250),18)]:
    assert sum(comb(N,j)*(R/HIGH-1)**j for j in range(180)) > C*(N+F(7,10))**8
    assert HIGH*(1+1/(N+F(7,10)))**8 < R
    assert R**2 * theta_upper(m**4/2) < THETA_LOWER
    assert R**k < k+1

S = [1,-1,1,-1,0,0,-1,1,-1,1,-1,1,-1,0,0,-1,1,-1,1]
assert sum(a*F(297,250)**j for j,a in enumerate(S)) < 0
~~~
