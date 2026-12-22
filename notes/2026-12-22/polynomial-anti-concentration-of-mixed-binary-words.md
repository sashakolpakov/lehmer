# Polynomial anti-concentration of mixed binary words

Fix a field $F$ and distinct $`z_1,\ldots,z_k\in F^\times`$. Suppose $c>0$ and $n\ge1$ satisfy

~~~math
   S_m(z_j):=\ln\left|\left\{\sum_{i=0}^{m-1} e_i z_j^i:
                   e_i\in\{0,1\}\right\}\right|\ge cm
            \qquad (1\le j\le k,\ 1\le m\le n).                     \tag{1}
~~~

Choose independent fair bits $`\epsilon_0,\ldots,\epsilon_{n-1}`$. Write

~~~math
       f(T)=\sum_{i=0}^{n-1}\epsilon_i T^i,\qquad
       W=(f(z_1),\ldots,f(z_k)).
~~~

In particular **every coordinate uses the same word**. Let $`P\in F[T_1,\ldots,T_k]`$ be a nonzero polynomial of total degree $D\ge1$. Assume $F$ has characteristic zero or characteristic greater than $D$. Then

~~~math
 \boxed{\displaystyle
   \Pr(P(W)=0)\le 2\exp\left(-\frac{c}{192k}
        \left(\left\lfloor\frac{n}{2^D-1}\right\rfloor-k+1\right)_+\right).}       \tag{2}
~~~

Here $`x_+=\max(x,0)`$. The bound is uniform in the points and the polynomial. For each fixed choice the probability is over the bits. A common exceptional set of words for a specified finite family is obtained by summing these bounds. The points and polynomial in (2) must be specified independently of the word.

Applied to a square grid of mixed products, (2) gives a rank obstruction to extracting the diagonal word from sums of products of separate readings. In the prime field we obtain a simultaneous obstruction at **every** eligible slow pair, using only its small powers. In characteristic zero one pair of conjugates suffices because a rational identity is preserved by the splitting group.

## Linear forms on any consecutive interval

Let $L$ be a nonzero linear form on $F^k$ and set $`a_i=L(z_1^i,\ldots,z_k^i)`$. For any interval $J\subseteq[0,n)$ of $m$ consecutive integer sites and any $y\in F$,

~~~math
        \Pr\left(\sum_{i\in J}\epsilon_i a_i=y\right)
               \le\exp\left(-\frac{c}{96k}(m-k+1)_+\right).          \tag{3}
~~~

Suppose $m\ge k$. Fix $j$ with nonzero coefficient in $L$. The Vandermonde matrix on the $k$ distinct points is invertible. Hence a fixed linear combination of $`a_i,\ldots,a_{i+k-1}`$ equals $`z_j^i`$ for all $i$. For a word on the first $m-k+1$ sites of $J$, its sum at $`z_j`$ is a linear combination of the $k$ corresponding sums on translated sites using the sequence $a$. Each of those sums belongs to the full binary support on $J$, by setting unused bits to zero. If that support has size $N$, then

~~~math
                     e^{c(m-k+1)}\le N^k.
~~~

Indeed translating the sites for $`z_j`$ multiplies all sums by a nonzero scalar. Apply the [largest-atom comparison (1) for any abelian group](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) to the additive group of $F$. It gives $`\ln N\le96(-\ln\max_y\Pr(\sum_{i\in J}\epsilon_i a_i=y))`$, proving (3).

## Lowering the degree by resampling one interval

For an interval of length at least $(2^D-1)m$, we prove the right side of (2) with $m$ in place of the floor. We can take $m\ge k$, since otherwise the bound is trivial. The assertion for $D=1$ follows from (3), including a constant term. For $D\ge2$ let $A$ be the contribution of the first $m$ sites to the vector of readings on the interval and $B$ that of the remaining sites. With $A'$ an independent copy of $A$, conditioning on $B$ and squaring gives

~~~math
   \Pr(P(A+B)=0)^2\le
       \Pr(P(A+B)=P(A'+B)=0)
       \le\Pr(P(A+B)-P(A'+B)=0).
~~~

Write $`P_D`$ for the leading homogeneous part of $P$. As a polynomial of $T$, the degree-$`(D-1)`$ part of $P(A+T)-P(A'+T)$ equals

~~~math
                          (A-A')\cdot\nabla P_D(T).
~~~

At least one coefficient here is a nonzero linear form in $A-A'$, by the characteristic assumption. Conditioning on $A'$ and using (3), the probability of a degree drop below $D-1$ is at most $\exp(-c(m-k+1)/(96k))$.

Off this event, condition on $A,A'$ and apply the induction hypothesis to $B$. Its interval has length at least $(2^{D-1}-1)2m$. Let $a=c/(192k)$. We obtain

~~~math
   \Pr(P(A+B)=0)^2
      \le e^{-2a(m-k+1)}+2e^{-a(2m-k+1)}
      \le3e^{-2a(m-k+1)} .
~~~

Taking square roots proves the induction. Taking $m=\lfloor n/(2^D-1)\rfloor$ gives (2).

## The rank of a common word on a product grid

Take $r\ge1$ and elements $`x_1,\ldots,x_r,y_1,\ldots,y_r\in F^\times`$. Suppose the $r^2$ products $`x_i y_j`$ are distinct and satisfy (1). Assume characteristic zero or characteristic greater than $r$. The matrix

~~~math
      M_f=\big(f(x_i y_j)\big)_{1\le i,j\le r}
         =\sum_{a=0}^{n-1}\epsilon_a
                 \left((x_i^a)_{i=1}^r\right)\left((y_j^a)_{j=1}^r\right)^{\mathsf T}
~~~

uses only equal exponents in its two factors. The determinant in $r^2$ indeterminates is a nonzero polynomial of degree $r$. Hence

~~~math
      \Pr(\mathop{\rm rank} M_f\lt r)
           \le 2\exp\left(-\frac{c}{192r^2}
              \left(\left\lfloor\frac n{2^r-1}\right\rfloor-r^2+1\right)_+
                          \right).                                  \tag{4}
~~~

For fixed $c$ and any fixed $`0<\delta<1`$ this tends to zero uniformly for $`r\le(1-\delta)\log_2 n`$.

Full rank means that any representation

~~~math
               f(x_i y_j)=\sum_{a=1}^R U_{ia} V_{ja}
                       \qquad(1\le i,j\le r)                         \tag{5}
~~~

requires $R\ge r$. The factors may depend arbitrarily on the word and on the grid. What matters is that each column of $U$ is shared across all $j$ and each column of $V$ across all $i$. This is the simultaneous requirement. Formula (4) gives no such lower bound for a single field value with arbitrary factors, for which one term always suffices.

There is a deterministic witness whenever $n\ge r$. Take the word supported on exactly $r$ consecutive sites, with all other bits zero. Then $`M_f`$ is the product of two invertible square Vandermonde matrices, one transposed, with nonzero row and column scalings. This observation requires only distinctness within each of the two lists.

## One prime and every pair of slow multipliers

Put $X=2^n$ and $`X/2<p\le X`$. Use the absolute constant $`s_0`$ of the [mixed-product growth theorem](ordinary-binary-growth-at-products-of-slow-multipliers.md#a-statement-entirely-in-the-prime-field), decreased if necessary. Consider all $`x,y\in\mathbb F_p^\times`$ with

~~~math
 \begin{gathered}
   \mathop{\mathrm{ord}}_p(x),\mathop{\mathrm{ord}}_p(y)\ge n,\qquad
               S_n(x),S_n(y)\le s_0 n,
   \\ x^a\ne y^b\qquad (1\le|a|,|b|\le n^8).
 \end{gathered}                                                       \tag{6}
~~~

Outside $X^{o(1)}$ primes, (4) holds with $c=(\ln2)/68$ at every grid

~~~math
                       M_f=\big(f(x^i y^j)\big)_{1\le i,j\le r},
                             \qquad 1\le r\le n .                    \tag{7}
~~~

Indeed a coincidence between two products either contradicts one of the order bounds or gives a forbidden short power equation. Apply the smaller-exception estimate (4) of the mixed-product theorem with two inputs and $`B_0=1`$ to get (1) at each entry. The prime exceptions are simultaneous for all the grids. For fixed $x,y$, summing (4) gives probability $1-o(1)$ of full rank simultaneously at all sizes through $`(1-\delta)\log_2 n`$ for fixed $`0<\delta<1`$.

There is a **single high-probability set of words** that works for all the pairs in (6) at once. Fix $`0<\delta<1`$ and fix a prime outside the stated exceptional set. With probability $1-o(1)$ one has

~~~math
               \mathop{\rm rank}\big(f(x^i y^j)\big)_{1\le i,j\le r}
                       =r\qquad
       \left(1\le r\le (1-\delta)\log_2\ln n\right)                  \tag{8}
~~~

for every pair in (6). The exceptional words here may depend on the prime.

To prove (8), the [one-in-sixty-eight bound](../2026-12-19/the-original-binary-count-at-the-one-in-sixty-eight-cutoff.md#a-bound-at-every-prime) gives a lift of each slow input at the selected prime to a unit of degree at most $n$ and log measure at most one. By the [bounded-measure count (1)](../2026-12-11/counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md), there are $\exp(O(n/\ln n))$ possible polynomials. Each has at most $n$ reductions of its roots in the prime field. Thus at the selected prime the number of pairs is $\exp(O(n/\ln n))$. In the size range of (8), the negative exponent in (4) has magnitude at least

~~~math
                  \gg \frac{n}{(\ln n)^{1-\delta}(\ln\ln n)^2}
                        \gg \frac{n}{\ln n}(\ln n)^{\delta/2}
~~~

for sufficiently large $n$. Summing (4) over all pairs and sizes proves (8).

In particular a uniformly bounded number of terms in (5) cannot give these simultaneous readings on typical words along a sequence admitting such pairs. For $`S_n(x),S_n(y)\le sn`$ even the separate powers have $`S_n(x^i),S_n(y^i)\le isn`$ by embedding the stride in a word of length $in$ split into $i$ consecutive blocks. Thus if $s\to0$ one may let $r\to\infty$ slowly enough that all separate powers still have log counts $o(n)$.

## A single identity at two conjugates

Let $\alpha,\beta$ be two distinct oriented representatives from one block of a sufficiently large reciprocal strict degree record as in [the multiplicative lattice theorem (1)](the-multiplicative-lattice-of-a-large-reciprocal-record.md#the-two-possible-lattices). Let $b$ be the block size and take $1\le r\le b/2$. For each word $f$ suppose that, at this one pair,

~~~math
                 f(\alpha\beta)
                    =\sum_{a=1}^R F_a(\alpha)G_a(\beta),             \tag{9}
~~~

where $`F_a,G_a`$ are rational functions over $\mathbb Q$ defined at their respective arguments. The functions may be chosen after the word is known. Then (4) bounds the probability that such a representation exists with $`R<r`$, with $c=(\ln2)/68$.

Indeed choose two disjoint lists of $r$ oriented representatives in this block. Every ordered pair from different lists is the image of $(\alpha,\beta)$ under an ordinary alternating permutation of the block, since this action is doubly transitive. The splitting group contains these ordinary permutations. Applying the automorphisms to (9) gives (5) with rational-function evaluations as the factors. The products are distinct by [the ordinary product count (3)](the-multiplicative-lattice-of-a-large-reciprocal-record.md#ordinary-products-and-their-total-height). Every such product $z$ has log measure tending to infinity with the degree of the record, by [the mixed-product height theorem (2)](no-short-relations-between-distinct-lines-of-small-measure.md#a-simultaneous-independence-theorem) applied to two distinct lines. Thus $M(z)\ge2$ in sufficiently large degree. The [outer-factor bound (1)](../../research/lehmer-mahler-measure/an-outer-factor-bound-for-signed-relations-and-dissociated-powers.md) bounds the collision probability of any length-$`m`$ reading by

~~~math
          2^{-m}\left(\sum_{j\in\mathbb Z}2^{-4j^2}\right)^m
                     \le (17/30)^m .
~~~

This proves (1) with the stated constant and finishes the proof. The consecutive witness above needs $R\ge r$ already at length $r$.

### Using all pairs in the block

For a fixed record satisfying the hypotheses above, one can obtain almost the whole block size as $n\to\infty$. Put

~~~math
               q=\max\{a\in\mathbb Z_{\ge0}:a(a+1)/2\le b\}.
~~~

Except with probability $`O_b(e^{-c_b n})`$ for some $`c_b>0`$, every representation (9) has

~~~math
                             R\ge b-q .                              \tag{10}
~~~

The constants here can depend on $b$. List the $b$ oriented representatives in this block as $`u_1,\ldots,u_b`$. Apply automorphisms to (9) on every ordered pair of distinct slots. The resulting off-diagonal entries $`f(u_i u_j)`$ must then have a completion to a matrix of rank at most $R$, by taking the same sum of products on the diagonal too. This completed matrix is symmetric since its off-diagonal entries are symmetric.

For clarity, all off-diagonal lists with a symmetric completion of rank at most $b-q-1$ lie in the zero set of a single nonzero rational polynomial in the $b(b-1)/2$ entries above the diagonal, depending only on $b$. Indeed, at rank $j$ a symmetric matrix has a nonsingular principal $j$ by $j$ submatrix. Take a subset of coordinate vectors mapping to a basis modulo the radical of its symmetric bilinear form. After reordering coordinates write the principal submatrix as $A$ and the upper right block as $B$. The remaining principal block must equal $B^{\mathsf T}A^{-1}B$ by the rank condition. The entries above the diagonal therefore lie in the image of rational functions in

~~~math
           j(j+1)/2+j(b-j)=b(b+1)/2-(b-j)(b-j+1)/2
                           < b(b-1)/2
~~~

parameters when $j\le b-q-1$. The rational functions are algebraically dependent over $\mathbb Q$. Any resulting nonzero polynomial identity applies at every such specialization with $A$ invertible. Rank zero has only the zero list. Multiply the finitely many polynomial identities over ranks and principal index sets to get the claimed polynomial.

The $b(b-1)/2$ products indexed above the diagonal are distinct, and each satisfies (1) as already proved. Apply (2) to that polynomial in characteristic zero. This proves (10).

The obstruction in (9) uses rational coefficients and the full conjugate action. A scalar relation at one reduction need not propagate to the other pairs. These arguments do not give an absolute positive lower bound for the growth at one isolated multiplier.
