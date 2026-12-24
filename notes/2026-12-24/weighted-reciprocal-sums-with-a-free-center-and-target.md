# Weighted reciprocal sums with a free center and target

## A simultaneous choice of all parameters

At an $n$-bit prime $p$ let $x$ have order at least $n$. Write

~~~math
          A=\sum_{j=0}^{n-1}\{0,x^j\},\qquad N=|A|,\quad S=\ln N.
~~~

Use the [lift hypotheses](one-third-for-reciprocal-relations-with-arbitrary-coefficients.md#a-bound-uniform-over-all-choices-of-weights) valid at retained near-minima of vanishing rate. In particular the unit lift $\alpha$ has degree $d\to\infty$, log Mahler measure $H$ and

~~~math
                 T=nH+d\ln n\sim S=o(\ln p),\qquad d\ln n=o(S).
~~~

Fix $k\ge1$. Choose any $`c,t\in\mathbb F_p`$ and any nonzero $`a_1,\ldots,a_k`$ in the prime field. The number of ordered tuples with $`y_i\in A\setminus\{c\}`$ satisfying

~~~math
           \sum_i\frac{a_i}{y_i-c}=t,\qquad
           \frac{a_i}{y_i-c}+\frac{a_j}{y_j-c}\ne0
                                      \quad(i\ne j)                  \tag{1}
~~~

is at most $N^{k/3+o(1)}$, uniformly in the parameters. Repeated entries are allowed. Only $k$ must remain fixed. In particular, in the [finite test with arbitrary prescribed weights](one-third-for-reciprocal-relations-with-arbitrary-coefficients.md#a-finite-condition-with-any-prescribed-weights) one may also choose both the center and target to maximize the count. The required lower bound with a fixed positive margin in the exponent remains open.

We first assume distinct entries. For $k=1$ the result is immediate, and an empty collection also needs no argument.

## Lifting the parameters together

Write $K=\mathbb Q(\alpha)$ and choose the reduction sending $\alpha$ to $x$. Each reading lifts uniquely to a binary value in $K$, of modulus at most $`W_\sigma=n\max(1,|\sigma\alpha|)^n`$ at each embedding $\sigma$. Thus $`\sum_\sigma\ln W_\sigma=T`$.

For every solution form a row of $k+1$ polynomials in $Z$ by multiplying

~~~math
                  (1/(y_1-Z),\ldots,1/(y_k-Z),1)
~~~

by $`\prod_i(y_i-Z)`$, using the lifts. On reduction at $Z=c$ the matrix of these rows has rank $r\le k$ since $`(a_1,\ldots,a_k,-t)`$ lies in the kernel. Fix $r$ rows and columns witnessing this rank.

Consider all minors of size $r+1$ as polynomials in $Z$. Their degrees are bounded solely in terms of $k$ and the coefficients have embedding bounds $`B_\sigma=(2W_\sigma)^{O_k(1)}`$ by expansion. Every nonzero polynomial among them preserves its degree on reduction. If any are nonzero, the [common-root argument](reciprocals-in-affine-images-of-binary-words.md#lifting-a-free-pole) gives a common root $z$ reducing to $c$. Indeed all minors in the shifted coefficient matrix used there have log absolute norm $`O_k(T)<\ln p`$ when nonzero. Put $F=K(z)$, $`e=[F:K]=O_k(1)`$. For the leading coefficient $a$ of one nonzero minor polynomial, $az$ is integral and $`|\tau(az)|\le2B_\sigma`$ for $\tau\mid\sigma$ by the polynomial root bound. All readings in the rows avoid the pole, and the witnessing minor stays nonzero.

At $z$ take a kernel basis by Cramer's rule on the chosen rows and columns, with the witnessing minor as common free-coordinate multiplier. The reductions span the full kernel at $c$. For each tuple, the conditions of nonzero first $k$ coefficients and no canceling pair exclude at most $k+\binom k2$ proper hyperplanes in this basis, as is seen on reduction using the given vector. A grid of bounded positive integers in the free coordinates therefore gives a list of $`O_k(1)`$ vectors covering every tuple. Multiply the resulting coefficients by a common power $`a^{O_k(1)}`$ to make them integral, absorbing a minus sign in the last coordinate.

If every polynomial minor of size $r+1$ vanishes identically, use the same Cramer vectors as polynomials in $Z$. For each tuple choose a grid vector working on reduction at $c$. The requirements for this vector, including nonvanishing of the witnessing minor, avoidance of the poles, and noncancellation after clearing denominators, exclude the roots of $`O_k(1)`$ nonzero polynomials of degrees $`O_k(1)`$. Thus some $z$ from a fixed grid of $`O_k(1)`$ ordinary integers works for this tuple. Include all choices in the list and use $F=K$ and $a=1$. No reduction condition on this substitute $z$ is needed.

We have reduced to $`O_k(1)`$ fixed equations

~~~math
               \sum_i b_i/w_i=b_0,\qquad w_i=y_i-z ,                 \tag{2}
~~~

with nonzero denominators and first $k$ weights, no canceling pair and integral coefficients in $F$. The determinant construction and root bounds give

~~~math
        \sum_\tau\ln\max(1,|\tau a|,|\tau(az)|,\max_{0\le i\le k}
                             |\tau b_i|)=O_k(T).
~~~

## The levels away from a fixed set of primes

Divide log norms in $F$ by $e$. Use the [translation estimates](ordinary-integer-relations-at-every-translated-center.md#separating-the-size-of-the-translation). Write $`Q_f`$ for the normalized log norm of the denominator ideal of $z$ and put

~~~math
 Q_a=\frac1e\sum_{\tau\mid\sigma}\ln\max(1,|\tau z|/W_\sigma),
 \qquad Q=Q_a+Q_f,\qquad U=T+Q+d\ln2 .
~~~

Here the sum runs over all embeddings $\tau$, using their restrictions $\sigma$. We have $`Q=O_k(T)`$, since $az$ is integral and the norm of $a$ is at least one. The normalized log norm $`d_i`$ of the numerator ideal of $`w_i`$ satisfies

~~~math
                   d_i=Q_f+\frac1e\sum_\tau\ln|\tau w_i|\le U.
~~~

Exclude primes dividing $`a\prod_{i=1}^k b_i`$. For $e>1$ also exclude all primes over the relative polynomial discriminant of $az$ over $K$. This discriminant is nonzero and integral and its log absolute norm is $`O_k(T)`$ by the bounds on all conjugates of $az$. The excluded primes therefore lie in the support of an integral ideal of log norm $`O_k(T)`$. All numerator valuations there can be specified at total log cost $o(T)$, by [the small-ideal and divisor counts](high-moments-of-reciprocals-of-ordinary-sums.md#bookkeeping-for-ideals-and-generators). For clarity, use the cutoff $T^{1/4}$ on prime ideal norms. The small prime count in $K$ increases by at most $`e=O_k(1)`$ in $F$, so their valuation lists cost $`O_k((d+T^{3/4})\ln T)=o(T)`$. The larger excluded primes number $`O_k(T/\ln T)`$ and all endpoint valuations there sum to $`O_k(T/\ln T)`$, giving the claim by the binomial bound. Record also the integer bins of $`\ln|\tau w_i|`$ at cost $`O_k(d\ln T)=o(T)`$ by the same embedding and norm bounds.

On other primes form the valuation levels of the $`w_i`$ as in the [block argument](one-third-for-reciprocal-relations-with-arbitrary-coefficients.md#the-cost-for-a-single-index-or-a-pair), now weighting each by $(\ln\mathrm N\mathfrak q)/e$ before normalization by $U$. The maximum positive valuation must still occur twice, since $`b_0`$ is integral. Write $`s_{ij}`$ for the total shared weight and $`m_{ij}`$ for that supported on just $i,j$, both before division by $U$. Group $i,j$ if $`m_{ij}+s_{ij}>U`$.

If $e\ge2$ there are no such pairs. At an unexcluded base prime $\mathfrak p$, a prime above it dividing $`w_i`$ forces $az$ to reduce to the specified value $`ay_i`$ in the base residue field. There is at most one such prime and its ramification index and residue degree are one. Indeed the power basis of $az$ is maximal locally since the trace pairing has unit determinant, so reduction gives the quotient by the separable reduced polynomial. The specified linear factor occurs at most once. Thus at this prime the shared exponent is at most $`v_{\mathfrak p}(y_i-y_j)`$. The entries are distinct and consequently

~~~math
                   s_{ij}\le\frac{T+d\ln2}{e}\le U/2 .
~~~

Here and below one may exclude all primes over contractions of the excluded primes, still at log norm cost $`O_k(T)`$.

## Costs in an arbitrary order

Collapse paired indices to blocks, dropping levels internal to one block. Write $`F_D,L_D`$ for the weights of remaining levels beginning and ending at block $D$, still before dividing by $U$. Each is at most $U$. The order, level lists and rounded values of all the weight totals used below cost $o(T)$ in logs. Indeed there are boundedly many support types at fixed $k$. At small primes use the advance valuation records, and at larger primes list once the members of each level as soon as an endpoint is specified, with $`O_k(T/\ln T)`$ total incidences. Rounding totals to the next integer costs $`O_k(\ln T)`$.

At a singleton $`D=\{i\}`$ the known modulus for differences of two choices has normalized log norm at least $`d_i-F_D+L_D`$, including the excluded numerator factors. This follows by subtracting (2) at two completions as in the [last-index argument](the-third-power-saving-for-unpaired-reciprocal-relations.md#one-index-at-a-time). The weights are units at each prime used for the extra congruence and the target disappears. By the [packing bound for differences in the base field](ordinary-integer-relations-at-every-translated-center.md#a-smaller-packing-cost-than-the-translated-height), their log radii sum to at most $`d_i-Q+O(d)`$. Thus the log cost is at most

~~~math
           (F_D-L_D-Q)_++O(d)
                  \le\frac{U-Q}{U}(F_D-L_D)_++O(d).                 \tag{3}
~~~

For a paired block $`D=\{i,j\}`$ we have $F=K$. Split $`F_D=f+h`$, where $f$ counts the new external levels meeting just one endpoint and $h$ those meeting both. We prove a log cost bound

~~~math
        (f-Q)_++(h-Q)_++o(T)
                    \le\frac{U-Q}{U}F_D+o(T).                       \tag{4}
~~~

**First specify the ratio $`R=w_i/w_j`$.** Let $C$ be the log norm of the common part of the two numerator ideals, including excluded primes. Let $`K_i,K_j`$ be the log norms of the individual excess over this common part on previously visited levels, also including every such excess at excluded primes. These excess ideals are known from the records. Their definitions give

~~~math
                  d_i+d_j-2C-K_i-K_j=f .
~~~

The common part itself need not be known. Use the bins to count ratios as in the [projective determinant estimate](a-sharp-fourth-moment-for-every-translated-reciprocal-set.md#counting-a-ratio-with-a-prescribed-modulus). We include the details because the cost from the pole matters twice.

For two candidates with different ratios put $`\Delta=w_iw'_j-w'_iw_j`$. At primes away from the denominator ideal of $z$ both products contain the common numerator parts of both candidates and both known excess ideals. At poles of $z$, expansion cancels the quadratic term in $z$, so the denominator divides the first power of that ideal. Hence

~~~math
               \ln|\mathrm N\Delta|\ge 2C+K_i+K_j-Q_f-O(1),          \tag{5}
~~~

using the common rounded weight record.

At each embedding normalize the ratio by multiplying by $`\exp(\beta_{\sigma j}-\beta_{\sigma i})`$, with $`\beta_{\sigma l}`$ the upper bin endpoint for $`\ln|\sigma w_l|`$. The resulting coordinate has bounded modulus. With $`q_\sigma=\ln\max(1,|\sigma z|/W_\sigma)`$ it lies in a disc or interval of radius $`O(e^{-q_\sigma})`$. Indeed for $`|\sigma z|\ge2W_\sigma`$ the unscaled ratio is $`1+O(e^{-q_\sigma})`$ and the scaling is bounded. Elsewhere $`q_\sigma`$ is bounded. For $`0<\theta\le1`$ use cells of diameter $`\theta e^{-q_\sigma}`$, respecting conjugation. There are at most $\exp(O(d))\theta^{-d}$ product cells. In a common cell, $`\Delta=w_jw'_j(R-R')`$ gives

~~~math
            \ln|\mathrm N\Delta|\le
              d_i+d_j-2Q_f-Q_a+d\ln\theta+O(d).                     \tag{6}
~~~

Comparing (5) and (6), take $`-d\ln\theta=(f-Q)_++O(d)`$ with a sufficiently large positive additive constant times $d$. Each cell contains at most one ratio. This proves the first cost in (4).

**Then specify the common scale.** The levels supported on just $i,j$ give an ideal $J$ whose exponent at each such prime is at most the valuation of

~~~math
           b_i+b_jR=w_i\left(b_0-\sum_{l\ne i,j}b_l/w_l\right).
~~~

Indeed $`v(w_i)=v(w_j)`$ exceeds all other valuations and zero by at least that exponent. The displayed element is nonzero by the pair exclusion. Its numerator has log norm $`O_k(T)`$, by writing it as $`(b_iw_j+b_jw_i)/w_j`$ and clearing with $a$. For this bound take any representative pair of the now fixed ratio. Thus $J$ costs $o(T)$ by the divisor estimate.

The ratio determines the entire individual excess ideal for $`w_j`$, by taking the denominator ideal of $R$. The common levels already visited, the excluded common parts and $J$ are also known. Only the common external levels first seen here remain, with log norm $h$. Consequently differences of possible $`w_j`$ are divisible by an ideal of log norm at least $`d_j-h`$. The same radii as in (3) give log cost at most $`(h-Q)_++O(d)`$. Now $`w_i=Rw_j`$ is determined, and both endpoints are available to read all newly visited level lists. This proves (4).

The [block averaging inequality](one-third-for-reciprocal-relations-with-arbitrary-coefficients.md#paying-for-the-effect-of-grouping-on-other-indices) applies to the weights normalized by $U$. There is an order with

~~~math
              \sum_{\text{single }D}(F_D-L_D)_+
                   +\sum_{\text{paired }D}F_D\le kU/3.
~~~

Equations (3) and (4) give total log cost at most $k(U-Q)/3+o(T)=kT/3+o(T)$, as required.

## Repetitions

Partition the positions according to equal readings. Add the coefficients in each class. A class with zero coefficient has at least three positions by (1), so its one free reading costs at most $N$ choices. If two remaining classes cancel, remove them together. Their two readings determine one another and they occupy at least three original positions, again by (1). Repeat until the remaining classes have nonzero coefficients and no canceling pairs. Apply the distinct-entry result to these classes, or use just one choice for the empty tuple. All partitions and removals cost a bounded factor at fixed $k$. This proves the claimed exponent with repetitions.
