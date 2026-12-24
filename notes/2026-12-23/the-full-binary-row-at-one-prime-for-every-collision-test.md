# The full binary row at one prime for every collision test

## A finite graph of first collisions and counts

Fix an $n$-bit prime $p$ and allow every $`x\in\mathbb F_p^\times`$ of order at least $n$. Take just the ordinary binary row

~~~math
       A_j(x)=\sum_{i=0}^{j-1}\{0,x^i\},
       \qquad q(x)=\max\{j\le n:|A_j(x)|=2^j\},\quad
       D(x)=|A_n(x)|.
~~~

Draw the points $(q(x),\ln D(x))$, together with the reference point $(0,n\ln2)$. At price $k=2^t$ choose the point with $`q<k`$ maximizing

~~~math
                        \frac{k-q}{\ln D}.
~~~

Equivalently take the line of least absolute slope from $(k,0)$ to a point on its left. Use smallest $q$ at ties. Call the winning first coordinate $`q_t(p)`$. This needs only integer comparisons of the form $`D_1^{k-q_2}\le D_2^{k-q_1}`$. All prices use the **same** prime and the **same** counts. Define

~~~math
                  B_T(p)=\sum_{t=1}^T\frac{q_t(p)}{2^t} .             \tag{1}
~~~

**Theorem.** Take any integer $T=T(n)$ tending to infinity, however slowly, with $2^T\le n$. The following statements are equivalent.

1. There is a constant $c>0$ such that $`|A_n(x)|\ge e^{cn}`$ for every sufficiently large $n$, every $n$-bit prime and every allowed multiplier.
2. The sums $`B_T(p)`$ are bounded by an absolute constant.
3. There is a constant $C$ and an unbounded sequence of bit lengths along which a fraction tending to one of the primes satisfy $`B_T(p)\le C`$.

In fact if growth fails, for **each** fixed $C$ there are a fixed finite $J$ and $\delta>0$ such that for **every** sufficiently large $n$, at least a fraction $\delta$ of the $n$-bit primes have $`B_J(p)>C`$. The constants may depend on $C$. This is why density one suffices in 3.

There is also a deterministic choice of **one prime at each bit length** [below](#one-prescribed-prime-at-each-bit-length). A bounded subsequence at those primes suffices. No comparison of the sizes of sumsets at different primes enters the finite test.

## An unconditional estimate at every prime

Normalize the maximum at any real $y\ge1$ as

~~~math
               V_p(y)=\max_{q\lt y}\frac{(1-q/y)n}{\ln D}.
~~~

It is at least $1/\ln2$. At $k=2^t$ write $`a_t=q_t(p)/k`$. Testing its winner at the next and preceding prices gives

~~~math
   \frac{V_p(2k)}{V_p(k)}\ge\frac{1-a_t/2}{1-a_t},\qquad
   \frac{V_p(k/2)}{V_p(k)}\ge\frac{1-2a_t}{1-a_t}.                    \tag{2}
~~~

A nonpositive lower bound in the second test is automatic. The first ratio has logarithm at least $`a_t/2+3a_t^2/8`$ by the log series. Therefore

~~~math
     \boxed{\displaystyle
      B_T(p)+\frac34\sum_{t=1}^T a_t^2
             \le 2\ln\frac{V_p(2^{T+1})}{V_p(2)}.}                   \tag{3}
~~~

In particular 1 implies 2, and 2 implies 3.

Uniformly for $1\le k\le 2n$,

~~~math
           V_p(k)\ll 1+
                   \left(\frac{\ln(3k)}{\ln\ln(3k)}\right)^3 .        \tag{4}
~~~

First assume $k\le\sqrt n$. Every genuine candidate has a first collision polynomial of degree $`q<k`$ with signed coefficients. An irreducible factor vanishing at $x$ supplies a nontorsion algebraic unit $\alpha$ of degree $d\le q$ and log measure $H\le\frac12\ln k$. Indeed a cyclotomic factor of order $r$ would require $r\ge n$ and $\varphi(r)\le\sqrt n$. This is impossible for large $n$ since $\varphi(r)/\sqrt r$ tends to infinity. To see the last fact, $\varphi(\ell^b)/\sqrt{\ell^b}=\ell^{b/2}(1-1/\ell)$ is at least one except at the prime two with $b=1$, and tends to infinity with the prime power. The largest prime power dividing $r$ tends to infinity with $r$.

At $l$ sites a signed difference nonzero at $\alpha$ has absolute norm at most $l^d e^{lH}$, so for $`lH+d\ln l<\ln p`$ the partition lifts exactly. Use the [rate bounds (3) and the following paragraph](the-abel-test-from-the-first-collision-in-one-ordinary-binary-row.md#a-rate-with-a-uniform-finite-error). If $H\le 1/50$ take $l=n$. Then $\ln D\ge nH$ and the [degree lower bound](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution) gives (4). Otherwise take $l=\lfloor n/(2+\ln k)\rfloor$. The log norm is at most $n/2+o(n)$, and $\ln D\ge l(\ln2)/150$. This gives $`V_p(k)\ll1+\ln k`$ for these candidates.

If $`\sqrt n<k\le 2n`$ we may use [the missing-residue theorem (1)](full-binary-coverage-at-the-degree-threshold-for-every-multiplier.md#a-missing-residue-at-the-original-length) with $m=n$ and $j=1$. When $\ln D/n$ is sufficiently small it supplies a unit of degree at most $n$ with log measure at most $\ln D/n$. Apply the same degree bound and $\ln k\asymp\ln n$. Rates above the smallness threshold already give a constant bound. Thus (3) gives, at every prime as $T\to\infty$,

~~~math
        B_T(p)+\frac34\sum_{t=1}^T a_t^2
                        \le 6\ln T-6\ln\ln T+O(1).                  \tag{5}
~~~

For slowly growing $T$ with $2^{T+1}\le\sqrt n$, only the short-collision argument is used.

## A fixed finite obstruction on a positive fraction of primes

We prove the converse by forcing a fixed contribution on each of finitely many disjoint intervals. Write $U(k)$ for a fixed finite upper bound in (4), enlarged to cover all bit lengths under consideration. If $`a_t\le1/4`$, the backward comparison in (2) gives

~~~math
        \ln\frac{V_p(2^t)}{V_p(2^{t-1})}
            \le\ln\left(1+\frac{a_t}{1-2a_t}\right)\le2a_t .
~~~

Hence for $`u<v`$,

~~~math
     V_p(2^v)>2 V_p(2^u)
                \quad\Longrightarrow\quad
                         \sum_{t=u+1}^v a_t>1/4.                     \tag{6}
~~~

Indeed either a single term exceeds $1/4$ or the sum is at least $(\ln2)/2$.

Suppose uniform growth fails. Then there exist nontorsion algebraic units of arbitrarily small positive log measure. For instance apply the [missing-residue theorem](full-binary-coverage-at-the-degree-threshold-for-every-multiplier.md#a-missing-residue-at-the-original-length) at $m=n$ along any sequence of rates tending to zero. Start with $u=1$. Choose one such unit $\alpha$ with

~~~math
                    0\lt H<\min\{1/50,1/(10 U(2^u))\}.
~~~

It has a finite first collision length $q(\alpha)$ by [norm packing (3)](the-abel-test-from-the-first-collision-in-one-ordinary-binary-row.md#a-rate-with-a-uniform-finite-error). Fix $v>u$ with $2^v\ge 2q(\alpha)$. At every sufficiently large $n$ and every $n$-bit prime where $\alpha$ has a reduction $x$ in the prime field,

~~~math
               q(x)\le q(\alpha),\qquad
               \ln D(x)\le nH+O_\alpha(\ln n)\le 2nH .
~~~

The order is at least $n$. For $`1\le j<n`$ the nonzero integer norm of $\alpha^j-1$ has magnitude at most $`2^d e^{nH}<p`$, where $d$ is fixed. Thus

~~~math
                V_p(2^v)\ge 1/(4H)>2 U(2^u).
~~~

This forces (6) on that interval.

Restart with $u=v$. After any fixed number $b>4C$ of steps we have a **finite** list of units, ending at a fixed $J$. Every sufficiently large prime admitting all these reductions satisfies $`B_J(p)>C`$. For a positive fraction of the primes in each sufficiently large dyadic interval this holds simultaneously. Indeed take the fixed common splitting field of the minimal polynomials. The prime ideal theorem for this field gives $\asymp 2^n/n$ prime ideals of norm in the interval. Higher residue degrees cost $O(2^{n/2})$ for the fixed field, and each rational prime accounts for at most the field degree. After discarding ramified primes the remaining primes split completely since the field is Galois. This proves the assertion about density and contradicts 3.

## One prescribed prime at each bit length

For large $n$ put $r=\lfloor\sqrt{\ln\ln n}\rfloor$. Take the least $n$-bit prime at which **every** polynomial of degree at most $r$ with coefficients in $`\{-1,0,1\}`$ and leading coefficient one splits into linear factors, allowing multiplicities. One can also use $r=\lfloor c\ln\ln n\rfloor$ for any fixed $`0<c<1/\ln 3`$. This selection takes no information about $D(x)$. At that prime compute (1) with any allowed $T(n)$, for example $`T(n)=\lfloor\log_2 r\rfloor`$.

Such primes exist for every sufficiently large $n$. Here are details on the uniformity. Let $E$ be the common splitting field of the finite list, $N=[E:\mathbb Q]$, and $b$ the number of distinct complex roots in the list. Then

~~~math
             b\le r3^{r+1},\qquad N\le(r!)^{3^{r+1}}=n^{o(1)} .
~~~

Indeed $\ln N\le 3^{r+1}r\ln r=o(\ln n)$ in both cases. The roots are integral of modulus at most two. A linear combination of all the roots with coefficients in $`\{0,\ldots,N^2\}`$ separates all embeddings. For any pair a differing root fixes at most one value of its coefficient once the others are chosen, so the union of the bad fractions is less than one. The resulting primitive element has conjugates of modulus at most $2bN^2$. The discriminant of its power basis gives

~~~math
                    \ln(|\Delta_E|N^N)
                         \ll N^2\ln(4bN^2)=n^{o(1)} .
~~~

Use the [uniform prime ideal argument](one-prescribed-width-for-the-tauberian-rank-test.md#realizing-a-competitor-at-many-primes) for the identity extension $E/E$, with $X=2^n$. In detail the relative errors at $X$ and $X/2$ tend to zero by [Thorner and Zaman, Theorem 1.1](https://arxiv.org/pdf/1803.02823#page=2). Even with an exceptional real zero $\beta>1/2$, the main term $`\int_\beta^1 X^s\,ds/s`$ is at least $X\exp(-n^{o(1)})$ by their (1.4), and at $X/2$ is at most $2^{-\beta}$ times the value at $X$. Without such a zero the usual logarithmic integral suffices. Discarding at most $N\sqrt X$ higher-degree prime ideals leaves a degree-one prime ideal. Reduction there of all the linear factorizations gives the stated property.

The minimal polynomial of each fixed unit used for (6) divides a monic signed collision polynomial in $\mathbb Z[X]$. Consequently, for all sufficiently large $n$, each has a reduction at the prescribed prime. Thus under failure $`B_{T(n)}`$ tends to infinity there. Under growth (3) gives a uniform bound. This proves the single-prime assertion.

The fast growth of the required bit lengths makes this a structural reduction. The bound independent of $T$ in (1) remains open.

## An exact Abel integral and the reverse implication

At a real price $y\ge1$ take the maximizing first coordinate $`q_p(y)`$, with the same tie convention. For $\sigma>0$ form

~~~math
        F_p(\sigma)=\int_1^\infty
                \frac{q_p(y)}{y-q_p(y)}\frac{dy}{y^{1+\sigma}} .
~~~

Only the finite set of points above is needed. Put $`G_p(u)=\ln(V_p(e^u)\ln2)`$, so $`G_p(0)=0`$. This is a continuous, nondecreasing function and is piecewise smooth with finitely many pieces. Indeed after multiplication by $y$ the competitors are lines. At every price except their breakpoints,

~~~math
      G_p'(u)=\frac{q_p(e^u)}{e^u-q_p(e^u)} .
~~~

Consequently

~~~math
    \boxed{\displaystyle
      F_p(\sigma)=\sigma\int_0^\infty e^{-\sigma u}G_p(u)\,du,
      \qquad G_p(U)\le e^{\sigma U}F_p(\sigma).}                      \tag{7}
~~~

The equality follows by integration by parts. The second inequality uses monotonicity on $[U,\infty)$. At a single prime the limit at zero is $`\ln(n\ln2/\min_x\ln D(x))`$, including the reference point.

For arbitrary $`\sigma_n>0`$ tending to zero, the uniform growth assertion is equivalent to boundedness of $`F_p(\sigma_n)`$ along a fraction tending to one of the primes on an unbounded sequence of bit lengths. It is also equivalent to a bounded subsequence just at the prescribed primes above. Indeed growth bounds $`G_p`$ uniformly. Conversely choose $T(n)$ tending to infinity with $2^T\le n$ and $`\sigma_n(T+1)\ln2\le 1`$ eventually. Apply (7) with $U=(T+1)\ln2$ and then (3). This is the Tauberian step. It uses no assumed speed of approach to zero.

Unconditionally, uniformly over all primes, as $\sigma\downarrow0$,

~~~math
              F_p(\sigma)\le 3\ln(1/\sigma)
                           -3\ln\ln(1/\sigma)+O(1).                   \tag{8}
~~~

Indeed (4) extends to $y>2n$ because every trial there has at most twice its value at $2n$ and the bound is eventually increasing. Thus $`G_p(u)\le3\ln(e+u)-3\ln\ln(e+u)+O(1)`$. Under the exponential density in (7) the expectation of the first log is at most $\ln(e+1/\sigma)$ by Jensen. The second log is nonnegative and on $u\ge\sigma^{-1/2}$ it is at least $\ln\ln(1/\sigma)-\ln2$. This event has probability $e^{-\sqrt\sigma}$. This proves (8). The outstanding bound is $O(1)$ along an approach permitted by (7).
