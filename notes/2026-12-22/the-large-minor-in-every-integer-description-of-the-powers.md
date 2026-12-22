# The large minor in every integer description of the powers

Write weights $`y_1,\ldots,y_m`$ in an abelian group as

~~~math
                   y_i=\sum_{j=1}^{R} V_{ji}g_j
                     \qquad(V\in\mathbb Z^{R\times m}).
~~~

The generators $`g_j`$ may be arbitrary group elements. We require neither independence of the generators nor injectivity of this description on the set of all subset sums. Write $`\Delta_l(V)`$ for the maximum absolute value of an $l$-row, $l$-column minor of $V$, with $`\Delta_0=1`$.

## The large minor

Let $`y_i`$ be powers in one of the following settings.

* Take $m$ distinct integer exponents at a nontorsion algebraic unit with $H=\ln M(\alpha)\to0$, and set $\sigma=H$. This includes reductions preserving the binary equality partition on the chosen sites.
* At an odd $n$-bit prime $P$ take a multiplier $x$ of order at least $n$. Choose any $m$ positions among the first $n$ powers. Take $`0<\sigma\le1/100`$ with $\sigma\to0$, at most the log Mahler measure of every nontorsion unit of degree at most $n/20$ whose minimal polynomial vanishes at $x\bmod P$.

Let $M=m\sigma\to\infty$. Every integer description with $R=O(M)$ has a minor satisfying

~~~math
       \boxed{\displaystyle
             l=o(M),\qquad \ln\Delta_l(V)\ge(1-o(1))M.}              \tag{1}
~~~

Equivalently, for fixed $C,\epsilon,\delta>0$, eventually every such matrix with $R\le CM$ has a minor of order at most $\delta M$ and magnitude at least $\exp((1-\epsilon)M)$. In particular it suffices to control the small minors to exclude slow growth. This permits dense columns and even minors of exponential size at larger orders. A [finite criterion](#a-test-in-one-prime-cycle) is given below.

## The determinant bound

Let $B$ be the vector of independent Bernoulli digits of mean $q$, $X=VB$ and $`Y=\sum_i B_i y_i`$. For every $A\ge1$,

~~~math
 \boxed{\begin{aligned}
  \mathsf H(Y)\le \mathsf H(X)
  &\le R\,e(A)+\tfrac12\ln\det\!\left(I_R+Aq VV^{\mathsf T}\right),

  \\ \det\!\left(I_R+Aq VV^{\mathsf T}\right)
  &\le\sum_{l=0}^{\min(m,R)}
       \binom Rl\binom ml(Aq)^l\Delta_l(V)^2 ,
 \end{aligned}}                                                     \tag{2}
~~~

in nats, where $e(A)\to0$ as $A\to\infty$. The inequalities hold for all lists and descriptions above, with no assumptions on the powers, size or digit density.

Indeed let $G$ be an independent centered Gaussian vector with covariance $`A^{-1} I_R`$. Round each entry of $G$ to the nearest integer and let $e(A)$ be the entropy of one rounded entry. Its mean absolute value is at most $2/\sqrt A$. The geometric maximum entropy bound on the magnitude, plus at most $\ln 2$ times the probability of a nonzero magnitude for the sign, gives the asserted convergence. Given $X+G$ and the rounded noise we recover $X$ since $X$ is integral. Thus $`\mathsf H(X\mid X+G)\le R\,e(A)`$. Gaussian maximal differential entropy for a given covariance gives

~~~math
    \mathsf I(X;X+G)\le
           \tfrac12\ln\det\!\left(I_R+Aq(1-q) VV^{\mathsf T}\right).
~~~

This proves the first line of (2). Expand the determinant into principal minors and apply Cauchy–Binet to each to obtain the second line. The small rounding entropy is needed because $R$ may be as large as a constant times the target entropy.

## Keeping only small minors

Fix $C,\delta>0$, $`0<\epsilon<1`$ and any scale $M\to\infty$. Suppose $R\le CM$ and every minor of order at most $\delta M$ is bounded by $\exp((1-\epsilon)M)$. For every sufficiently small fixed $\lambda>0$ depending only on $C,\delta,\epsilon$, whenever $qm\le\lambda M$,

~~~math
                    \mathsf H(Y)\le (1-\epsilon/2)M .               \tag{3}
~~~

To see this, choose an integer $b>C/\delta$ independent of $M$. Split any square submatrix into $b$ groups of rows of nearly equal size, possibly empty. Each group has at most $\delta M$ rows eventually. Laplace expansion over partitions of its columns into matching groups has at most $b^R$ terms. Thus all minors have magnitude at most $\exp(DM)$ for $D=C\ln b+b$.

Choose $A$ with $`C e(A)<\epsilon/8`$. For every $l\ge1$ the factor multiplying $`\Delta_l^2`$ in (2) satisfies

~~~math
   \binom Rl\binom ml(Aq)^l
        \le \left(\frac{\mathrm e^2 C A\lambda M^2}{l^2}\right)^l
        \le \exp(2M\sqrt{C A\lambda}).
~~~

The last bound follows by maximizing over real $l>0$. For $l>\delta M$ the first upper bound is at most $\exp(-2DM)$ for sufficiently small fixed $\lambda$. Thus those summands cost at most one each. Take $\lambda$ small enough also that $`\sqrt{C A\lambda}<\epsilon/8`$. As there are $O(M)$ terms, (2) gives (3).

In the settings of (1) take $q=\lambda\sigma$. The [sparse entropy theorem (1)](../2026-12-19/sparse-shannon-entropy-in-every-set-of-prime-cycle-powers.md#statement) gives $\mathsf H(Y)\ge(1-o(1))M$ for every fixed $\lambda>0$, a contradiction. This proves (1).

## Sharpness and stable versions

For the first $m$ powers at a unit of degree $d$ with $d\ln(6m)=o(M)$, the constant one in (1) cannot be increased. Use the integer description on $1,\alpha,\ldots,\alpha^{d-1}$. All minors have magnitude at most

~~~math
                           d^{d/2}\exp(mH)=\exp(M+o(M)).
~~~

Indeed every nonzero minor can be extended by identity columns to a full minor. Multiply the latter matrix by the square Vandermonde matrix on all conjugates. The absolute determinant of the Vandermonde matrix is at least one by the discriminant bound, and a row of the product at $z$ has norm at most $`\sqrt d\max(1,|z|)^m`$. Apply Hadamard. The same description works upon reduction to a prime where the equality partition is preserved.

One can impose arbitrary choices **after sampling**. In the same two settings of (1) let $`V_0`$ be a uniform $k$-subset of the $m$ positions, where $M=o(k)$. Fix $`0<a\le1`$, $\delta,C>0$ and $`0<\epsilon<a`$. The probability that **some** $`J\subseteq V_0`$ of size at least $ak$ has an integer description on at most $CM$ generators with all minors through order $\delta M$ bounded by $\exp((a-\epsilon)M)$ is at most

~~~math
                  \exp\big(-k D(a\Vert a-\epsilon/2)+o(k)\big),       \tag{4}
~~~

where $D$ is binary relative entropy in nats. Apply (3) at scale $aM$ with parameters $C/a,\delta/a,\epsilon/a$ and digit density $q=\lambda a M/k$. The resulting bound $\mathsf H(Y)\le(a-\epsilon/2)M$ implies (4) by the [sampling theorem (1)](a-sharp-entropy-bound-for-all-subsets-of-a-sparse-random-sample.md#the-sampling-theorem). In particular, if the minors are bounded by $K^l$ at order $l$ for a fixed $K$, the $k$-th root of the probability tends to zero. For this last conclusion use (3) at arbitrarily small positive multiples of $M$, choosing the small-minor cutoff to make the hypothesis hold there, and then send the entropy fraction to zero in the sampling theorem.

## A test in one prime cycle

At an $n$-bit prime $P$, take any $x$ of order at least $n$. Write $S$ for the log number of ordinary binary sums of its first $n$ powers, and $r$ for the largest dissociated size. Then **uniform exponential growth of the ordinary sums is equivalent** to the following assertion.

There exist constants $C,\delta>0$ and $`0<\epsilon<a\le1`$ such that at infinitely many bit lengths, for every eligible input of that length, at least $an$ positions admit a common integer description on at most $Cr$ generators with

~~~math
        \boxed{\displaystyle
             \ln\Delta_l(V)\le(a-\epsilon) S
                       \qquad(1\le l\le\delta r).}                   \tag{5}
~~~

Take zero for a largest minor when there are no such minors and $\ln 0=-\infty$. The criterion remains equivalent with $S$ in the generator and order cutoffs in place of $r$. The generators may depend on the input. On the right hand side one may also restrict to orders greater than $P^{1/3}$.

Indeed under uniform exponential growth $S\gg n$ and $r\gg n$ by the [binary Sauer inequality](../2026-12-19/one-step-loss-of-the-signed-walk-and-uniform-binary-growth.md#from-the-independent-set-to-the-full-support). The identity matrix works. Conversely under failure take the [long reductions at every sufficiently large bit length](sparse-sums-exclude-binary-matroids-on-every-positive-fraction-of-the-powers.md#proof-of-the-equivalence). At these inputs $nH\to\infty$ and $S\le(1+o(1))nH$. Also $r\ln 2\le S$ and $r\gg nH$ by the [deletion theorem (1)](../2026-12-21/distinct-sums-after-deletions-up-to-the-logarithm-of-the-difference-alphabet.md#a-bound-at-every-prime). On any $m\ge an$ positions as in (5), the hypotheses of (1) therefore hold with $M=mH\ge anH$. It gives an $l=o(r)$ minor of log magnitude at least $(a-o(1))S$, a contradiction.

The same proof permits restricting the descriptions to signed matrices with generators among the powers, whenever such descriptions with (5) exist. In particular, fix **any maximum dissociated set** of the full word and express the powers on it using coefficients $0,\pm1$, which is possible by maximality. On the selected inputs under failure, (1) forces a minor of log magnitude $(1-o(1))S$ or larger on every such matrix, at order $o(r)$. This conclusion applies to every simultaneous choice of the signed expressions.

### A sufficient discrepancy bound

It would suffice to give a description on $O(r)$ generators for a fixed positive fraction of the powers with the following property. Every subset of the described columns admits a signing for which the signed column sum has all entries bounded in magnitude by a fixed constant $K$. This is bounded hereditary discrepancy. The condition allows arbitrarily many nonzero coordinates per column.

Indeed it implies $`\Delta_l(V)\le (2K)^l`$. For any square nonsingular submatrix $B$ round a dyadic vector in $[0,1]^l$ to a zero-one vector, starting at the smallest binary place and rounding the odd numerators up or down according to a signing on their columns. At denominator $2^j$ the change after applying $B$ is at most $2^{-j}K$ in each coordinate. Summing, then using density and closedness, every vector of $B[0,1]^l$ is within $K$ in each coordinate of a point of $B\mathbb Z^l$. Translates of $[-K,K]^l$ by this lattice cover space, giving the determinant bound by volume. Now use $r\ln 2\le S$ and choose $\delta$ small enough in (5).

The unconditional bound on the minors from signed entries alone is $l^{l/2}$. The needed improvement in (5), even on a positive fraction of the list, remains open.
