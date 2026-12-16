# What one-seventh growth forces on the measure of a lift

At an odd prime $p$ put $n=\lceil\log_2p\rceil$ and let $Y_m(x)$ count the subset sums of $1,x,\ldots,x^{m-1}$. All logarithms written $\ln$ are natural. Say a multiplier hits the window if
~~~math
                   \left|\ln Y_n(x)-n/7\right|<n^{-1/4},
                   \qquad r=\operatorname{ord}_p(x)>\sqrt p,\qquad 4r\mid p-1 .
~~~
The primes admitting a hit have relative density zero **if and only if every nontorsion algebraic unit has limiting binary log support rate at least $1/7$**. This includes equality at the infimum. Outside at most $X^{2/(7\ln2)+o(1)}$ primes per binary dyad $(X,2X)$, any hit gives a nontorsion algebraic unit $\alpha$, reducing to $x$, with
~~~math
              \ln M(\alpha)<\frac17+\frac{171}{10^8},
                  \qquad M(\alpha)<1.153567 .                              \tag{1}
~~~
Its stable degree, the smallest degree of any of its positive powers, is at least 56. If $\ln M(\alpha)\ge1/7$, its ordinary degree is less than $n/400000$ for all sufficiently large $n$. In that remaining interval the four largest expanding log moduli, taking all if fewer than four, sum to less than $1/7$. The same holds for the inverse. Thus at least five conjugates lie strictly on each side of the unit circle in this interval.

There is also a positive lower bound directly on a family of multipliers. On density-one primes the growth rate exceeds $1/7$ by a fixed margin whenever $r>\sqrt p$ and some power $x^j$, $1\le j\le p^\kappa$, satisfies a nonzero integer polynomial of degree at most 55 and coefficient magnitudes at most $p^\lambda$, provided $\kappa,\lambda\ge0$ and
~~~math
                   2\kappa+56\lambda<1.                     \tag{2}
~~~
The margin and the prime set may depend on $\kappa,\lambda$. This includes all powers through $p^{1/2-\epsilon}$ for each fixed $0<\epsilon<1/2$ at which the degree-ten benchmark is read, by taking $\lambda=0$.

## Exact growth threshold and the field at a hit

For an algebraic unit $\alpha$ put $s(\alpha)=\inf_{k\ge1}k^{-1}\ln Y_k(\alpha)$, the limiting log support rate by concatenation. Set $N=n-1=\lfloor\log_2p\rfloor$. For each fixed $\delta>1/(7\ln2)$ with $\delta<1/2$, every hit has $Y_N(x)\le p^\delta$ for sufficiently large primes. The finite support transfer at floor width supplies a marked nontorsion unit $\alpha$ with $Y_N(\alpha)=Y_N(x)$ outside $X^{2\delta+o(1)}$ dyadic primes. Here $r>\sqrt p$ exceeds the required squared-logarithm order threshold. The set of primes with a hit having no such exact lift is contained in this exceptional set for each fixed $\delta$, giving the exponent $2/(7\ln2)+o(1)$ by taking the upper limit of its logarithm divided by $\ln X$. [Exact binary partition census, after (8)](../2026-12-11/a-subexponential-count-of-bounded-mahler-polynomials-and-slow-prime-field-multipliers.md#a-fixed-positive-rate-at-every-sufficiently-large-prime)

The shared-digit inequality gives $\ln Y_N(\alpha)\ge\ln2+(N-1)s(\alpha)$. If $s(\alpha)\ge1/7$ this exceeds $n/7$ by at least $\ln2-2/7$, which contradicts the window at large $n$. Thus $s(\alpha)<1/7$ at every retained hit. Conversely any fixed unit with $s(\alpha)<1/7$ supplies hits at a positive proportion of primes in each of infinitely many binary dyads by the shrinking-window theorem. Those dyads alone contradict relative density zero. The same proof works with $7$ replaced by any integer $q\ge3$. [Shared-position bound and iteration](../../research/lehmer-mahler-measure/one-shared-digit-in-binary-subset-sums.md#counting-along-the-cut) · [Prime construction at a prescribed rate](how-large-the-gaps-between-subset-counts-can-be-at-one-exact-order.md#one-prescribed-count-across-many-primes-with-a-shrinking-error)

## A theta inequality with the degree term retained

Let $H=\ln M(\alpha)$, $d=[\mathbb Q(\alpha):\mathbb Q]$, $u=1/7$ and $h_0=u+171/10^8$. Put
~~~math
 \vartheta(y)=\sum_{k\in\mathbb Z}e^{-yk^2},\qquad
 C(H)=\ln\vartheta(e^{8H}/4),\qquad A(H)=(C(0)-C(H))/4 .
~~~
At every $N$ the four-progression two-word Gaussian bound gives
~~~math
   \frac{\ln Y_N(\alpha)}N\ge A(H)+\min(d/N,1/4)\,C(H).                 \tag{3}
~~~
It permits a degree drop on taking powers: one takes the stride $4e$ where $e=[\mathbb Q(\alpha):\mathbb Q(\alpha^{4e})]$. The sum of rational ranks in that estimate, divided by four, is $\min(d,N/4)$. In its notation the standard deviation on each powered progression is $\sqrt2$ for the two-word comparison, and the powered unit has log measure $4H$. [Finite Gaussian bound (3) and progression decomposition](../../research/lehmer-mahler-measure/what-one-slow-binary-endpoint-costs-on-every-subset-of-its-sites.md#a-finite-bound-retaining-the-rank-in-each-arithmetic-progression)

The function $A$ is increasing and $C$ is decreasing. Poisson summation gives
~~~math
 Y=4\pi^2 e^{-8H},\qquad
 0\le H-A(H)=\frac14\ln\frac{\vartheta(Y)}{\vartheta(4\pi^2)}
            \le\frac{2e^{-Y}}{4(1-e^{-3Y})}.
~~~
At $H=h_0$ one has $Y>12.588$ and $e^{12.588}>293000$, so $h_0-A(h_0)<171/10^8$ and $A(h_0)>u$. These inequalities may be checked rationally: take $\pi>314159/100000$, substitute the degree-eleven Taylor sum for $e^{-8h_0}$ as a lower bound, and take the degree-thirty Taylor sum for $e^{12.588}$. The omitted alternating tail in the former is positive. The degree-ten Taylor sum for $e^{h_0}$ plus its next term times $(1-h_0/12)^{-1}$ is below $1153567/10^6$.

In particular $s(\alpha)\ge A(H)$ by (3), so $s(\alpha)<u$ implies (1). Suppose $u\le H<h_0$. Then $C(H)\ge C(h_0)\ge\frac12\ln(4\pi)-4h_0>0.69$ by Poisson summation. Combining (3) with the hit's upper bound $\ln Y_N(\alpha)\le nu+n^{-1/4}$ gives
~~~math
 \limsup\min(d/N,1/4)
     \le \frac{u-A(u)}{C(h_0)}
     <\frac{171/10^8}{0.69}<\frac1{400000}.
~~~
This upper limit applies along any sequence of retained hits with $H\ge u$.

Since $4s(\alpha)<4/7<\ln2$, grouping into four lanes gives $s(\alpha^4)\le4s(\alpha)<\ln2$ by restricting to the digits on every fourth site. A binary collision at $\alpha^4$ thus exists. Apply the four-direction path bound to the largest expanding log moduli, and again after inversion. The resulting sums of at most four largest log moduli on either side are at most $s(\alpha)<u$. This includes a complex conjugate pair split by the cutoff, as the path bound uses real projection of the last direction in that case. [Projection and path argument for four expanding directions](../2026-12-11/how-close-the-quadratic-character-test-comes-to-the-exact-mahler-threshold.md#a-restriction-on-the-conjugates-in-the-remaining-interval)

If $K=\mathbb Q(\alpha)$ and $E=\mathbb Q(\alpha^b)$ realizes the stable degree, then $\gamma=N_{K/E}(\alpha)$ is a unit and $\gamma^b=(\alpha^b)^{[K:E]}$ is nontorsion. Multiplying conjugates in each norm group gives $M(\gamma)\le M(\alpha)$. In degrees through 55, every nontorsion unit has measure at least the benchmark $\tau>1.176$. This follows from the certified catalogue and the same norm reduction to a power-stable field. Thus (1) rules out stable degree through 55, including unbounded radical degrees above such a field. Smyth's theorem also shows the extracted polynomial is reciprocal, since its measure is below the plastic constant. [Stable-degree census, including the ordinary degree bounds](../2026-12-14/the-rational-degree-series-at-bounded-stable-degree.md#the-exact-series-at-stable-degree-55-and-threshold-65)

## A power reading of bounded degree and height

Fix $1\le D\le55$ and $\kappa,\lambda\ge0$ with $2\kappa+(D+1)\lambda<1$. Take $a$ strictly between $u$ and $A(\ln\tau)$, where $\tau$ is the degree-ten benchmark, with $a<(\ln2)/2$. For some $\delta<1/2$ above $a/\ln2$, the exact lifting theorem supplies, outside $X^{2\delta+o(1)}$ primes per dyad, a unit $\alpha$ of degree $d\le n$, bounded Mahler measure and $Y_{n-1}(\alpha)=Y_{n-1}(x)$ whenever $r>\sqrt p$ and $Y_n(x)\le e^{an}$. Apply (3) to get $A(\ln M(\alpha))\le an/(n-1)<A(\ln\tau)$ for large $n$. Thus the lift has measure strictly below $\tau$ and stable degree greater than 55. The total number of candidate minimal polynomials $P$ is $X^{o(1)}$ by the bounded-measure catalogue, including the moving degrees. [Catalogue size and exact reduction, (2) and the exact census](../2026-12-11/a-subexponential-count-of-bounded-mahler-polynomials-and-slow-prime-field-multipliers.md)

For every such $P$ of stable degree greater than 55, every positive $j\le(2X)^\kappa$, and every nonzero $Q\in\mathbb Z[T]$ of degree at most $D$ with coefficient magnitudes at most $(2X)^\lambda$, we have
~~~math
  1\le |\operatorname{Res}(P,Q(T^j))|
     \le ((D+1)(2X)^\lambda)^d M(P)^{Dj}.
~~~
Indeed $\alpha^j$ has degree at least 56, and the upper bound follows by evaluation at all conjugates of $\alpha$. A prime at which $P(x)=Q(x^j)=0$ divides this nonzero integer. Dividing the log bound by $\ln X$, summing over $O(X^{(D+1)\lambda})$ polynomials $Q$, over the indices, and over the subpower catalogue discards at most $X^{(D+1)\lambda+2\kappa+o(1)}$ dyadic primes. The strict exponent inequality makes this $o(X/\ln X)$. At every remaining prime, simultaneous growth $Y_n(x)>e^{an}$ follows for every high-order multiplier having any of the specified readings. This proves (2), including the stated fixed positive growth margin.

For example for $j=1$ and $1\le D\le55$, at all hits on a density-one set of primes, the least coefficient height of a nonzero integer polynomial of degree at most $D$ vanishing at $x$ is
~~~math
                              p^{1/(D+1)+o(1)} .
~~~
The lower estimate follows by the sieve at each fixed $\lambda<1/(D+1)$ and diagonalization. For the upper estimate compare all polynomials of degree at most $D$ with coefficients from $0$ through $\lceil p^{1/(D+1)}\rceil$. Two evaluations coincide by pigeonhole, and their nonzero difference has the required height. Thus the lower estimate at a hit reaches the largest possible exponent for this approximation problem. More generally for $j\le p^\kappa$, the simultaneous lower exponent is $(1-2\kappa)/(D+1)-o(1)$ at each fixed $\kappa<1/2$.

The test still leaves high-order multipliers whose powers avoid the bounded-degree readings in (2). No estimate here excludes all of them from the one-seventh window.
