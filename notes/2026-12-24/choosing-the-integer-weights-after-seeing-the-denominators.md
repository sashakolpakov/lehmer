# Choosing the integer weights after seeing the denominators

## An estimate for triples and longer lists

At an $n$-bit prime $p$, let $x$ have order at least $n$ modulo $p$. Write

~~~math
    A=\sum_{i=0}^{n-1}\{0,x^i\},\quad B=A\setminus\{0\},
       \quad S=\ln|A|,\quad N=|B|,\quad g=\frac{\ln p}{S}.
~~~

For $k\ge3$ count ordered tuples $`(y_1,\ldots,y_k)\in B^k`$ for which **there are** nonzero integer weights $`h_i`$ with

~~~math
 \prod_i|h_i|\le L,\qquad
 \sum_i h_i/y_i=0\bmod p,\qquad
                  h_i/y_i+h_j/y_j\ne0\bmod p\quad(i\ne j).            \tag{1}
~~~

Call this count $`U_k(L)`$. Count a tuple once regardless of its number of witnesses. The weights may be chosen separately for every tuple.

Consider [retained inputs of vanishing rate](three-factors-inside-the-ordinary-binary-sums.md#a-fourier-bound-at-every-retained-input). Thus $n=2^j$, $`s_i`$ is the minimum of the log binary count divided by the length at bit length $2^i$, $`s_j\to0`$, $`i^3s_i\ge j^3s_j`$ for $`j<i\le2j`$, and $`S/n\le(1+C/j)s_j`$ for fixed $C\ge0$.

**Theorem.** Outside a set of primes negligible even among the primes admitting an exact minimizer, simultaneously for these inputs, $3\le k\le 2g$ and $`1\le L<p`$,

~~~math
                 \boxed{U_k(L)\le N^{k/3+o(k)}
                                 +N^{k+o(1)}\frac{L}{p}.}           \tag{2}
~~~

In particular, for **every** $1\le L\le p/N^2$,

~~~math
                              U_3(L)=N^{1+o(1)}.                     \tag{3}
~~~

The same estimate holds with the entries required to be distinct even up to sign. The lower bound already holds at $L=1$ at every retained input by the [three-term construction](constructing-reciprocal-relations-in-the-binary-set.md#the-exponents-for-three-and-four-entries). For fixed $k$ divisible by three this construction likewise attains the exponent $k/3$ throughout $1\le L\le p/N^{2k/3}$.

For a fixed triple the modular equation in (1) cannot have a canceling pair when all three weights are nonzero modulo $p$. Thus (3) counts exactly those triples with a relation using all three positions. In particular every fixed box $`1\le |h_i|\le N^D`$ is allowed eventually. The earlier [one-variable bound](poisson-counts-of-products-at-the-transition.md#two-estimates-on-a-new-entry) gave an upper bound of $N^{2+o(1)}$ such triples at every retained prime.

## A finite test using just triples

At each dyadic bit length consider all inputs minimizing $`|A|`$. Uniform exponential binary growth is equivalent to the following assertion. For some fixed $D,\epsilon>0$, at each sufficiently late length and every minimizing input, at least $N^{1+\epsilon}$ ordered triples of distinct nonzero binary readings admit nonzero integer weights of modulus at most $N^D$, nonzero also modulo $p$, with

~~~math
                 \frac{h_1}{y_1}+\frac{h_2}{y_2}
                               +\frac{h_3}{y_3}=0\bmod p .
~~~

Under growth $N^D\ge p$ eventually for a sufficiently large fixed $D$. Every triple then works by taking representatives of $`y_1,y_2,-2y_3`$. Conversely, under failure there are [arbitrarily late retained lengths with vanishing minimum rate](../2026-12-23/an-upper-bound-on-doubling-at-the-retained-lengths.md#the-bounds). At each such late length there exists a minimizing prime outside the exceptional set, and $N^{3D}\le p/N^2$ eventually. Equation (3) contradicts the assertion there. It suffices equally to require the lower bound at a fixed positive fraction of primes admitting a minimizer, for some minimizing multiplier at each of those primes. The lower bound remains open.

## Rational equations use a small list of coefficient vectors

The [retained lift](the-affine-minimum-at-logarithmic-precision.md#the-uniform-estimate) gives a nontorsion algebraic unit $\alpha$ of degree $d$ and log Mahler measure $H$ with $T=nH+d\ln n\sim S$, $d\ln n=o(S)$ and $H\sim S/n$. The [degree estimate (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution) gives $g=O((\ln d)^3)$, in particular $g^2=o(d)$ and $g=O((\ln n)^3)$. Also $\ln S\sim\ln n$. Lift $B$ bijectively to the nonzero binary readings at $\alpha$, using the norm bound.

First consider all lifted tuples admitting **any rational** relation on their reciprocals with nonzero coefficients and no canceling pair in $K=\mathbb Q(\alpha)$. We show that their number is at most $N^{k/3+o(k)}$ uniformly in the stated range. There is no height restriction here.

Put $`Y_i=\prod_{l\ne i}y_l`$ in $K$ and form the $d$ by $k$ matrix of the conjugates of the $`Y_i`$. This matrix has the same kernel over the splitting field as the matrix of rational power-basis coordinates, by Vandermonde invertibility. Let $`r<k`$ be its rank. Pick $r$ independent rows and a nonzero maximal minor at some $r$ columns. Divide all maximal minors on those same rows by that minor. Every quotient is rational, by expressing the row basis in terms of independent rows of the rational matrix.

Clearing denominators, let $`M_I`$ be the primitive integer vector of these minors, where $I$ runs over the $r$-subsets of columns. We have

~~~math
            \ln\max_I |M_I|
                   \le \ln(r!)+r(k-1)T/d .                        \tag{4}
~~~

Indeed the minors are $`\lambda M_I`$ for a common nonzero $\lambda$ in the splitting field. This $\lambda$ is integral as an integer linear combination of integral minors by primitivity. At each embedding the maximum minor is bounded by $r!$ times the product of the $r$ selected row bounds $`W_\sigma^{k-1}`$, with $`W_\sigma=n\max(1,|\sigma\alpha|)^n`$. Averaging the log bounds over all embeddings of the splitting field gives the right side of (4) by transitivity. The average log of $`|\lambda|`$ is nonnegative by integrality.

Cramer's rule now gives an integer basis over the rationals of the relation space, with entries bounded by $`\max_I |M_I|`$. In this space each forbidden equality $`h_i=0`$ or $`h_iY_i+h_jY_j=0`$ cuts out a proper subspace by assumption. Take a linear combination of the basis vectors with coefficients from $1,\ldots,2k^2$. Each forbidden equality excludes at most a fraction $1/(2k^2)$ of this grid, by fixing all but one coordinate. Thus the same tuple admits an integer witness with

~~~math
                      \ln\max_i |h_i|\ll k\ln(2k)+k^2T/d.           \tag{5}
~~~

These witnesses form a list of size $\exp(O(k^2\ln(2k)+k^3 T/d))=\exp(o(kS))$. Each vector meets the coefficient bound (3) of the [arbitrary-weight estimate](one-third-for-reciprocal-relations-with-arbitrary-coefficients.md#the-cost-for-a-single-index-or-a-pair). Apply its number-field version and sum over the list. This proves the required bound for the tuples admitting rational relations. The small list is important since the original weights could have been much larger than (5).

## Counting the relations that appear on reduction

Write $`P_0=n\ln 2`$ and $`S_*=ns_j\sim S`$. The [prime count for this same range](covering-the-prime-cycle-by-reciprocals-alone.md#averaging-at-the-original-prime-size) gives $`\exp(o(S_*))`$ possible lift polynomials and at least $`\exp(P_0-o(S_*))`$ primes realizing an exact minimizer.

Fix one such polynomial and $k$. For $1\le L\le 2^n$ there are at most

~~~math
                         2^k L(1+\ln L)^{k-1}
~~~

lists of nonzero integers of product of moduli at most $L$, by summing over the first $k-1$ absolute values using the harmonic sum. For a tuple and list with $`\sum_i h_i Y_i\ne0`$ in $K$, this sum can vanish under reduction at any root only at primes dividing its nonzero norm. The log absolute norm is at most

~~~math
                        (k-1)T+d\ln(kL).
~~~

There are therefore at most $O(k+d)$ such $n$-bit primes. Thus if $V(p)$ counts the tuples for which at least one such list gives a relation at some reduction over $p$, we have

~~~math
                 \sum_p V(p)\le N^k L\exp(o(S_*)) .                 \tag{6}
~~~

This bound does not require the pair exclusions. In the error, $k=O((\ln n)^3)$, so $`k\ln n=o(S_*)`$.

Use dyadic $L$ up to $2^n$, all the indicated $k$ and all lift polynomials. Take $`E=o(S_*)`$ tending to infinity sufficiently rapidly that the log losses in the prime and polynomial counts, in (6), and from these extra choices are $o(E)$. Remove all primes with $V(p)>e^E N^k L/p$ for any of the choices. At most $`\exp(P_0-E+o(E))`$ primes are removed, negligible even compared with the count realizing an exact minimum. Rounding $L$ up to the next dyadic value costs at most a factor two.

On every remaining input, any tuple counted by (1) either has a witness from (6) or its relation already holds in the field. In the latter case no pair cancels upstairs since a zero would reduce to a zero. The estimate following (5) and the bound on $V(p)$ prove (2).

## One triple with a gap between two boxes

There is also a test requiring just **one** triple at each minimizing input. Fix any $`0<\gamma<1/3`$. For some fixed $D>\gamma$, require the existence of three distinct $`y_i\in B`$ such that

* no nonzero integer vector of maximum norm at most $N^\gamma$ gives a modular relation on their reciprocals, even allowing zero coordinates,
* some vector with all three coordinates nonzero modulo $p$ and maximum norm at most $N^D$ gives such a relation.

These conditions at every sufficiently late dyadic length and every minimizing input are again equivalent to uniform exponential growth. One can again use a fixed positive fraction of the primes admitting a minimizer, choosing a minimizing input there.

For the forward direction at most $O(N^{2+3\gamma})=o(N^3)$ triples fail the first condition. For each small nonzero vector, fix two entries and solve for the entry having a nonzero coefficient. The second condition holds for every triple under growth by the same choice as above.

In the other direction, at the remaining primes in (6) with $k=3$ and $L=N^{3D}$ we have

~~~math
                       V(p)\le N^{3+3D+o(1)}/p=o(1).
~~~

Thus **all** the larger-box relations with three nonzero coordinates lift. By (5) any such triple has a nonzero integer relation of maximum norm $N^{o(1)}$, contradicting the first condition after reduction. This explains the gap in available coefficient sizes. At these primes one cannot enter the larger box for the first time at an intermediate power of $N$. Proving that even one triple enters there at the required lengths remains open.

In fact one may replace the smaller threshold $N^\gamma$ by $N^{\gamma/g^a}$ for any fixed $a\ge0$. Here $g\ge1$ since $A$ lies in the prime field. The union bound for the forward direction only improves. On the retained sequence $`\ln\max_i|h_i|\ll1+T/d=o(S/g^a)`$ in (5) at $k=3$ because $g=O((\ln d)^3)$.

## One large subset for all coefficient boxes

At the same remaining inputs there exists a single $B'\subseteq B$ with $`|B'|=N^{1-o(1)}`$ having the following property. For some $`\xi=\xi_n\to0`$ and every list of $2\le k\le 2g$ distinct $`y_i\in B'`$, no nonzero integer vector satisfies

~~~math
         \prod_{i=1}^k\max(1,|h_i|)\le \frac{p}{N^{k-1+\xi}},
                \qquad \sum_i h_i/y_i=0\bmod p .                   \tag{7}
~~~

Consequently all digit boxes with a product of side lengths up to that threshold map injectively under the weighted sum of the chosen reciprocals. The sides of each box can be chosen after selecting the denominators. At fixed $k$ the threshold is $p^{1-o(1)}$.

Start with the [subset from distinct rational primes](high-moments-of-reciprocals-of-ordinary-sums.md#a-large-subset-with-unique-sums-of-reciprocals). It has $N^{1-o(1)}$ members and each lift has a prime ideal divisor above its own prime of size $N^{1-o(1)}$, dividing no other selected entry. Every collection of at most $2g$ of their reciprocals is linearly independent over $\mathbb Q$. Indeed any dependence would yield a nonzero integer vector by (4) and Cramer's rule with entries bounded by $\exp(O(k\ln(2k)+k^2T/d))=N^{o(1)}$. Reduce the cleared equation at the assigned prime ideal of an entry with nonzero coefficient. Exactly one term is nonzero there, a contradiction.

Use (6), including $k=2$ by the identical estimate. At cutoff $p/N^{k-1+\xi}$ the number of bad ordered tuples of distinct entries for any one $k$ is at most $N^{1-\xi+o(1)}$, counting vectors without zero coordinates. This holds because no such relation lifts. If the cutoff is below one there is nothing to remove. Choose $\xi\to0$ slowly enough that the sum over $k$ of these bounds is little-oh of the starting subset size. Delete one endpoint of each bad tuple. A vector with some zeros reduces to the same test on fewer positions with a weakly larger threshold, and one position alone cannot give a nonzero relation with coefficient of modulus below $p$. This proves (7). For injectivity subtract any two points in the box.
