# The product of input length and the number of free scalars at conjugate multipliers

The [all-scalar test](all-scalar-projections-of-many-copies-of-the-same-binary-partition.md) used $r$ independent binary words and $r$ independently chosen scalars. The determinant count there allowed $r$ of order $1/\sqrt u$, where $u$ is the log support per bit. Here we reach

~~~math
                       R=\frac{\ln 2}{u}-O(1)
~~~

multipliers simultaneously. This is the number of independent words whose product of support sizes almost fills the prime field in log size.

* With **one common word**, every scalar projection has small fibers, including after dividing that word into pieces and translating and reusing the pieces differently in every coordinate.
* With **independent words**, the same estimate holds for every choice of independent translations of the words and a large class of weights. At the full length $RN$ we have one free field scalar. With two free field scalars we can use total length $RN/2$.
* In general the product of total input length and number of free field scalars can be as large as $RN$. Thus the two uses of the number of rows in the former quadratic condition separate.

All tests hold at the same prime, and imposing them in the overlap-price comparison costs a summable absolute error. Arbitrary independent scalars on all $R$ full independent words are still outside this result.

## The finite tests

Put $N=2^{k^4}$ and $m=\lfloor\sqrt k\rfloor$. At a prime of $N$ bits use $R$ multipliers $y_i$ of order at least $N$ which give precisely the same equality partition of the binary words through length $2N$. Write

~~~math
  A_i=\{F(y_i): F\text{ a binary word of length }N\},\qquad
  S=\ln |A_i|,\qquad u=S/N ,
~~~

identifying a word with its polynomial in order of increasing degree. Let $M$ be the common log maximum number of ordered pairs of values $a,b\in A_i$ giving a specified $a+y_i^N b$. Require

~~~math
 \frac{\ln2}{u}-2\le R\le\frac{\ln2}{u}-\frac12,\qquad
 \prod_i y_i^{v_i}\ne1\quad
       \left(v\in\mathbb Z^R,\quad 0<\|v\|_\infty\le2^{N/(2R)}\right).
                                                                         \tag{1}
~~~

For a finite collection of allowed translations and integer coefficients take $\mathcal P$ to be the integer polynomials on sites $0,\ldots,N$ with at most $N^{1/4}$ nonzero coefficients, each of absolute value at most $2^{N^{1/4}}$. Include zero.

Fix $1\le h\le R$. Allow any vector $c$ with all entries nonzero of the form

~~~math
                  c_i=\sum_{a=1}^h Q_{ia}(y_i)t_a ,
       \qquad Q_{ia}\in\mathcal P,\qquad t_a\in\mathbb F_p .          \tag{2}
~~~

Let $\mathcal X_h$ be the union of the following sets of vectors. Use any list of at most $N^{1/8}$ binary words $F_j$ of lengths $1\le n_j\le N$ and any array $P_{ij}\in\mathcal P$. Put

~~~math
        X_i=\sum_j P_{ij}(y_i)F_j(y_i),\qquad
                       h\sum_j n_j\le RN .                            \tag{3}
~~~

Both the lengths and the array can change from vector to vector. Require for every such $h,c$ and every $z\in\mathbb F_p$,

~~~math
 \boxed{\displaystyle
       \#\{X\in\mathcal X_h:\ \textstyle\sum_i c_i X_i=z\}
             \le \exp\big(2^{-\lfloor R^{1/4}\rfloor} S\big).}         \tag{4}
~~~

The count is of distinct vectors. In particular, arbitrary repetitions in the description (3) do not enter the bound.

**Theorem.** If uniform exponential growth fails, then for each sufficiently large $k$ there are $2^{N-o(N)}$ primes admitting such families with $u\to0$ and $M\le2^{k-2m}$. Every multiplier can also satisfy the [joint power tests and order bound](joint-binary-sums-and-an-exponential-interval-of-powers-at-one-prime.md#a-restriction-on-the-finite-search) at length $N$.

For $h=R$ take the identity matrix in (2). Setting $X_i=F(y_i)$ with one common word gives a set of $e^S$ vectors by the common partition. One can instead take independent words on different pieces, with each piece shifted by individually chosen amounts in each coordinate. The same bound applies to their union. Thus it would suffice for uniform growth to force a large fiber of even one scalar projection on that union in every sufficiently slow family as in (1).

For $h=1$ take all $R$ independent words, one per coordinate, in (3). Then **every** $c_i=Q_i(y_i)\ne0$ with $Q_i\in\mathcal P$ gives

~~~math
                \ln\left|\sum_i c_i A_i\right|
                       \ge \big(R-2^{-\lfloor R^{1/4}\rfloor}\big)S
                       \ge \ln p-3S .                               \tag{5}
~~~

In particular independent translates in the exponents are allowed. To see the two-scalar implication, form two sums over disjoint groups of multipliers using independent full words on at most $\lfloor R/2\rfloor$ multipliers in total. Each first sumset intersects any translate of any nonzero dilation of the second sumset in at most the bound in (4). Indeed use weights $1$ and the negative of the dilation, and set unused coordinates to zero. For each point in the intersection choose one tuple exhibiting it. Different points give different tuples.

## Choosing more conjugates

We use the [degree trial and conjugate selection](all-scalar-projections-of-many-copies-of-the-same-binary-partition.md#choosing-the-conjugates) for $k-2m\le x\le k-m+1$, writing $\ell=\lceil 9\log_2 k\rceil$. Suppose the minimum positive log measure $H$ through degree $2^{x-\ell}$ is below a sufficiently small fixed cap $\tau$. Choose a unit attaining it of least degree $d$. Put

~~~math
       R=\left\lfloor\frac{\ln2}{H}\right\rfloor-1,\qquad
       d\le 2^x/k^9,\qquad H\gg(\ln k/k)^3 .
~~~

The last estimate follows from the [degree bound](../2026-12-18/a-tauberian-test-using-only-the-first-bit-of-a-minimizing-ordinary-word.md#the-exact-series-and-its-error). Its weaker form $H\gg(\ln(3d))^{-3}$ gives $\ln(3d)\gg R^{1/3}$. Thus the same alternating block of size $b\gg d/(\ln(3d))^{212}$ accommodates $R$ oriented conjugates $\alpha_i$, with

~~~math
       [\mathbb Q(\alpha_1,\ldots,\alpha_R):
                      \mathbb Q(\alpha_j:j\ne i)]\ge b-R+1 .          \tag{6}
~~~

The compositum $E=\mathbb Q(\alpha_1,\ldots,\alpha_R)$ has degree

~~~math
                   D\le d^R\le 2^{O(k^4/(\ln k)^3)}=N^{o(1)} .
~~~

This is the reason for keeping the logarithm in the degree bound. With $\epsilon=2^{-k^2}$ the same [prime count and norm arguments](all-scalar-projections-of-many-copies-of-the-same-binary-partition.md#preserving-all-ranks-with-one-reduction) apply. Indeed $\ln(\Delta_E D^D)\ll D(\ln(2D)+RdH)=o(N\epsilon)$ for the absolute discriminant. There are at least $2^N\exp(-o(N\epsilon))$ primes with a simultaneous reduction, even after the individual power and order tests and the second condition of (1). The exclusions for the latter cost at most $2^{3N/4+o(N)}$ primes by multiplicative independence. These steps use no determinant count on the Cartesian product.

The common partition is preserved through length $2N$, with

~~~math
                   H\le u\le H+d\ln(2N)/N,\qquad M\le 2^x .
~~~

Since $u-H=o(H^2)$ the first condition of (1) holds as well. In particular there is still a gap of at least $NH$ between $RN H$ and $N\ln2$.

## Counting determinants with a common source of the rows

Fix $h$, the arrays $P,Q$ and the lengths in (2)–(3). Work in $E$. Replace $y_i$ by $\alpha_i$ to obtain vectors $X$ and a matrix $T$ of size $R$ by $h$ with entries $Q_{ia}(\alpha_i)$. We need rows of length $h$ of two types,

~~~math
                  (X-X')T,\qquad e_i^{\mathsf T} T,                  \tag{7}
~~~

where $X,X'$ are written as rows from the **same** fixed array and lengths, and $e_i$ is the $`i`$th coordinate vector.

For each $j$ the tuple of all $`F_j(\alpha_i)-F'_j(\alpha_i)`$ is determined by the value at just one conjugate. Equality there is divisibility by the common minimal polynomial. The log number of possibilities is at most $n_jH+d\ln(3N)$ by the [embedding packing bound (4)](all-scalar-projections-of-many-copies-of-the-same-binary-partition.md#a-dimension-bound-with-arbitrary-coefficients). Thus the log number of rows in (7) is at most

~~~math
               H\sum_j n_j+O(N^{1/8}d\ln(3N)+\ln(2R)).
~~~

We must preserve all square minors, through size $h$, of arrays built from these rows. For these fixed data their log count is at most

~~~math
            h H\sum_j n_j+O(RN^{1/8} d\ln(3N)+R\ln(2R))
                            \le RN H+o(NH).                          \tag{8}
~~~

Neither the free scalars nor the total occur in (8). The number of choices of the fixed data has log $o(NH)$ as well. Indeed $\ln|\mathcal P|=O(N^{1/2})$, and we need at most $RN^{1/8}+R^2$ entries and at most $N^{1/8}$ lengths, with $R=N^{o(1)}$ and $H=N^{-o(1)}$.

Each entry of (7) is an algebraic integer whose log positive modulus at any embedding is $O(NH+N^{1/4}+\ln N)$, by the maximum polynomial degrees and $|\sigma\alpha_i|\le e^H$. Thus the log absolute norm of any nonzero minor is $O(DR(N+\ln R))$. Discard primes dividing any such norm. By (8) the number discarded is at most

~~~math
               \exp(RNH+o(NH))\le 2^N\exp(-(1-o(1))NH),
~~~

negligible compared to the prime count since $\epsilon=o(H)$. All ranks for (7) are now preserved, including after adjoining any individual row $e_i^{\mathsf T} T$.

## Lifting the effect of arbitrary scalars

At a remaining prime fix $h$, all data and a vector $t$ in (2) giving nonzero coefficients in every coordinate. Fix a nonempty fiber. Lift each vector in the fiber by choosing one list of words giving it with these data, then subtract a fixed lifted vector from every lift. Make the differences the rows of a matrix $B$ with $R$ columns.

Modulo the chosen prime of $E$, the matrix $BT$ kills $t$ and each $e_i^{\mathsf T} T$ pairs nontrivially with $t$. Thus adjoining that row to $BT$ increases its rank. The rank comparison in (7) gives the same increase over $E$. For each $i$ there exists a vector $t'$ over $E$ with $BTt'=0$ and $`(Tt')_i\ne0`$. It can depend on $i$. Hence **each column of $B$ lies in the span of the others**.

Apply the [dimension argument (3)](all-scalar-projections-of-many-copies-of-the-same-binary-partition.md#a-dimension-bound-with-arbitrary-coefficients) using (6). The entries of each column $i$ lie in $\mathbb Q(\alpha_i)$ in a rational space of dimension at most $d(R-1)/(b-R+1)$. To pack these entries, each difference in that column is represented by an integer polynomial on powers through $2N$ with coefficient one-norm at most $W=\exp(O(N^{1/4}+\ln N))$. In the norm

~~~math
             \max_\sigma |\sigma v|/\max(1,|\sigma\alpha_i|)^{2N}
~~~

the entries lie in the radius $W$ ball. Distinct entries are separated by $e^{-2NH/d}$ by the integer norm. Thus the log number of possible rows in the fiber is at most

~~~math
    \frac{R d(R-1)}{b-R+1}\ln(1+2W e^{2NH/d})
             \ll \frac{R^2}{b} S \ll e^{-c R^{1/3}} S
~~~

for an absolute $c>0$, using $d\ln(2W)=o(NH)$. Reduction can only lower the number. Finally summing over all possible **input** arrays and lengths increases the logarithm by $O(N^{5/8+o(1)})=o(2^{-\lfloor R^{1/4}\rfloor} S)$. This proves (4), including the union in (3), on choosing $\tau$ small enough. Under failure choose $x=k-2m$ to get the theorem.

## Overlap prices

Let $W_k^\circ(x)$ be the minimum $u$ in the above finite test, imposing also $M\le 2^x$ and the joint power and order tests. Cap at $\tau$ even if empty. Form

~~~math
         p_k^\circ=\frac1m\ln
                  \frac{W_k^\circ(k-2m+1)}{W_k^\circ(k-m+1)} .
~~~

The [price comparison](all-scalar-projections-of-many-copies-of-the-same-binary-partition.md#comparison-with-the-original-prices) is unchanged. Its lower bound on $\ln(\tau/W_k^\circ(x))$ follows from the same degree trial with the same error, by the construction just proved. Its upper bound uses only the first multiplier and its overlap. Hence with the [original price (1)](absolute-errors-in-comparing-the-overlap-price-to-the-original-binary-minimum.md#two-constrained-minima-per-width),

~~~math
                 \sum_{k\ge J}|p_k^\circ-p_k|
                              \ll(\ln J)^2/\sqrt J .
~~~

Convergence of the price sum, or a forced violation of (4) for every sufficiently slow eligible family, would imply uniform growth. Neither is established by the rank argument.
