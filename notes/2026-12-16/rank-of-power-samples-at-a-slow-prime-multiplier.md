# Rank of power samples at a slow prime multiplier

Let $p$ be prime, $n=\lceil\log_2p\rceil$ and $x\in\mathbb F_p^\times$ have order at least $n$. Write $Y$ for the number of ordinary subset sums of the first $n$ powers of $x$. For finite sets $U,E$ of distinct integer indices form the matrix $V=(x^{ue})_{u\in U,e\in E}$. An element of its kernel gives a weighted sum $\sum_{e\in E} c_e x^{ue}$ that vanishes at every sample $u$. The weights can be chosen in the whole prime field after the sites and the multiplier have been inspected. Translating either index set merely rescales rows or columns.

Each of the following observations implies $Y>\exp(n/55)$ at **every prime**.

* Both index sets have at least ten members, $\operatorname{diam}(E)\operatorname{diam}(U)\le13n$, and $\operatorname{rank}V\le3$.
* The two index sets have four members each, in increasing order $e_1,\ldots,e_4$ and $u_1,\ldots,u_4$. Their matrix is singular and

~~~math
 \sum_{i=1}^4e_i(u_i-u_{5-i})\le26n,\qquad
 \min_{1\le i<4}(e_{i+1}-e_i)(u_{i+1}-u_i)\ge 11n/10.
~~~

The first test allows arbitrary clustering of the samples. The second needs only one determinant and allows the gaps on both axes to vary independently. For example the area and gap bounds allow both axes to have all their gaps between $1.05\sqrt n$ and $1.5\sqrt n$ for large $n$. More generally fix $k\ge1$ and $C>0$. If both sets have more than $k^2$ elements, their diameter product is at most $Cn$, and their power matrix has rank at most $k$, then $Y\ge\exp(c_{k,C}n)$ for some $c_{k,C}>0$ at every sufficiently large prime. For any fixed square size $s\ge2$, a singular minor also gives a positive rate whenever its exponent span is at most $Cn$ and the least matched gap product is at least $\eta n$, with $\eta>0$ fixed. Earlier all-prime three-point results treat collinearity in the power grid, and moment reconstruction from consecutive strides allows an additional product observation. [Three-point result](../2026-12-15/when-three-points-on-a-line-force-exponential-cyclic-subset-growth.md) · [Consecutive moment recovery](../2026-12-15/when-the-sum-and-product-recover-three-ordinary-endpoint-directions.md)

## Lifting a family of vanishing minors

For any square choice of $s$ increasing indices on both axes, the polynomial obtained by taking the determinant of $(T^{e_i u_j})$ is a Laurent polynomial of coefficient one-norm at most $s!$. Its exponent span is exactly

~~~math
        W=\sum_{i=1}^s e_i(u_i-u_{s+1-i})
          \le \lfloor s/2\rfloor\operatorname{diam}(E)\operatorname{diam}(U).
~~~

The extreme terms are unique by strict rearrangement. Pairing positions $i$ and $s+1-i$ in the sum gives the inequality. After removing the lowest monomial its degree is $W$.

Assume $g=\ln Y/n\le1/55$. The fixed-scale inverse theorem gives $n\ge256$ and a monic irreducible nontorsion unit polynomial $P$ marked at $x$, of degree $d\le(\ln p)/12$ and log Mahler measure $H<3/160$. For $s=4$, $W\le26n$ gives

~~~math
               d\ln24+WH
                  <\frac{\ln24}{12}\ln p+\frac{78}{160}n<\ln p .
~~~

The last inequality uses $\ln p>(n-1)\ln2$ for odd primes. Every such minor vanishing at $x$ must therefore vanish at each root $\beta$ of $P$. Otherwise its nonzero integral norm is divisible by $p$ and has logarithm at most $d\ln24+WH$. For general $s$ the sufficient condition is $d\ln(s!)+WH<\ln p$. It applies with any fixed $s$, $W\le C' n$, along any sequence where $g\to0$, since the all-prime inverse gives $H\le g+O(g^3)$ and $d/n=O(g/\ln(1/g))$. The same $P$ works for all minors. [Fixed-scale inverse and the degree and height bounds](../2026-12-15/erasing-binary-positions-to-separate-the-two-halves-of-an-ordinary-sum.md#positive-ordinary-growth-from-a-relation-beyond-the-word) · [Simultaneous inverse at the observed rate](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md)

## Multiplying two conjugate matrices

Choose a root $\beta$ with $|\beta|>1$. Such a root exists by Kronecker's theorem. A rank bound $k$ at $x$ makes all $(k+1)$-rowed minors vanish. Under the lifting condition both $(\beta^{ue})$ and its entrywise conjugate have rank at most $k$. Their entrywise product is the positive real matrix $(|\beta|^{2ue})$ and has rank at most $k^2$. Indeed a sum of $k$ rank-one matrices times a second such sum, entry by entry, expands into $k^2$ rank-one matrices.

For any $R>1$ the matrix $(R^{ue})$ has rank $\min(|U|,|E|)$. In a square minor with $t$ distinct column indices, a real linear dependence would give a nonzero Laurent polynomial on at most $t$ monomials vanishing at the $t$ distinct positive numbers $R^u$. This is impossible by Descartes' rule of signs after shifting the exponents. Thus $\min(|U|,|E|)\le k^2$ under the rank and lifting conditions. In the explicit case $k=3$ every four-rowed minor has $W\le26n$. This proves the first test, and the sequence criterion proves its general form.

## A separated square minor

For a selected $s$ by $s$ minor set $\delta=\min_i(e_{i+1}-e_i)(u_{i+1}-u_i)$. The unique largest exponent exceeds the second largest by exactly $\delta$. Indeed any nonidentity permutation can be sorted by adjacent inversions increasing the exponent sum. Its final swap adds one of these matched gap products, and a single swap attains their minimum. Consequently the determinant at $\beta$ cannot vanish when $|\beta|^\delta>s!-1$, since the leading term dominates all the others combined.

Dimitrov's house bound permits $\ln|\beta|\ge(\ln2)/(4d)$ for the marked unit. At $s=4$ and $\delta\ge11n/10$, the explicit degree bound gives $\delta\ln|\beta|\ge3\delta(\ln2)/\ln p>3.3>\ln23$. This contradicts vanishing of the lifted determinant. At any fixed $s$, the condition $\delta\ge\eta n$ works along any sequence with $g\to0$, since $d=o(n)$. More quantitatively, a singular minor under the lifting condition must have $\delta\le4d\ln(s!-1)/\ln2$. [Dimitrov's house theorem](https://annals.math.princeton.edu/articles/22975)

There is also a uniform zero count when there are $s$ frequencies and arbitrarily clustered samples. For fixed $s,C$, under $\operatorname{diam}(E)\operatorname{diam}(U)\le Cn$, either $Y\ge\exp(c_{s,C}n)$ or every nonzero frequency vector has at most $(8s)^{4s^5}$ zero samples. Otherwise the $s$-rowed minors on those samples vanish at a common nontorsion $\beta$. A nonzero native kernel vector then gives a simple recurrence $\sum_j b_j(\beta^{e_j})^u$, with at most $s$ distinct bases and nontorsion ratios. The characteristic-zero bound for a simple recurrence allows at most $(8s)^{4s^5}$ progressions of zeros. Each must be a singleton because a full progression of zeros contradicts Vandermonde inversion at the distinct powered bases. This bound has no dependence on the coefficient representatives or on the locations of the windows. No rank defect or repeated zero pattern of the required kind has been forced for all eligible multipliers. [Amoroso and Viada, simple recurrence bound](https://www.impan.pl/shop/publication/transaction/download/product/83761#page=2)
