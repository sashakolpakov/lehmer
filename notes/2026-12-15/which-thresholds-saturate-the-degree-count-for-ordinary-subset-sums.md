# Which thresholds saturate the degree count for ordinary subset sums?

Let $\rho=1.324717957\ldots$ be the real root of $A(T)=T^3-T-1$. For **every fixed threshold $\lambda>\rho$ below two**, every sufficiently large even degree attains the maximum coefficient in both of the degree generating functions below. Consequently the proposed bound $S_\lambda(Y)=O(Y^{5/4})$ fails at every such threshold. At the critical value $\lambda=\rho$, both counts satisfy $S_\rho(Y)\gg Y(\log Y)^2$. This leaves room for the proposed bound at $\rho$ and at smaller thresholds, including $59/50$.

For a monic irreducible polynomial $P$ of a nontorsion unit, put $N=\deg P$ and let $d(P)$ be $N$ divided by the gcd of its positive exponents with nonzero coefficients. Write $R_m(P)$ for the ratio of the Gram determinants of the first $m$ and $m-1$ shifts of $P$, starting with the coefficient vector of $P$. Write $K_m(P)$ for the number of distinct sums of subsets of the first $m$ powers of a root, starting with $1$. In the Gram version retain $P$ if $R_{N^2}(P)<\lambda^2$. In the binary version retain it if $K_{N^2}(P)<\lambda^{N^2}$. In each case sum $d(P)^2$ over the retained polynomials of degree $N$, truncate the sum to $b(N)=\min(N,\lfloor\sqrt{200N}\rfloor)$ to get $a_N$, and put $S_\lambda(Y)=\sum_{N\le Y}a_N$. We allow the algebraic threshold $\rho$ itself since both tests still compare real algebraic numbers. [Degree counts and the quarter-power criterion](a-quarter-power-bound-for-the-abel-mean-would-cut-off-the-degree-tail.md)

## Even degrees above the plastic number

Write $`A^*(T)=T^3A(1/T)`$. At each sufficiently large even degree $d$, there is a Salem polynomial $B$ of degree $d$ dividing a host $`T^jA\pm A^*`$. Its unique exterior root $\alpha>1$ approaches $\rho$ as $d\to\infty$, uniformly through these hosts. The multiplicity at each large even degree lies between one and eight. For each fixed sign, $j-d$ depends only on $j\bmod360$ for large $j$. These facts come from the exact cyclotomic factor calculation for the plastic seed. [Multiplicity in every degree and its period](the-degree-coefficients-for-all-pisot-shifts-of-at-least-three.md#counting-the-plastic-seed-in-each-degree)

Such a $B$ has exponent gcd one, since a nontrivial rotational symmetry of its roots would give a second exterior root. At $m=d^2$ the finite Gram and binary estimates give

~~~math
 \tfrac12\log R_m(B)\le \log\alpha+O(\log d/d),
 \qquad m^{-1}\log K_m(B)\le \log\alpha+O(\log d/d).
~~~

For fixed $\lambda>\rho$ both tests pass for every sufficiently large even $d$. The single weight $d^2$ fills $b(d)$. Hence $a_{2n}=b(2n)$ eventually, and $S_\lambda(Y)\asymp Y^{3/2}$ for either test. [Uniform finite estimates](a-quarter-power-bound-for-the-abel-mean-would-cut-off-the-degree-tail.md#one-low-measure-unit-forces-a-large-mean-at-a-specified-radius)

For the Gram test one also gets the exact odd-degree coefficients in the interval $\rho<\lambda\le1.32497$. An irreducible nontorsion unit of odd degree is nonreciprocal, since reciprocity in odd degree forces a root at $1$ or $-1$. The Gram test gives $M(P)\le\sqrt{R_{N^2}(P)}<\lambda$. Smyth's minimum and the isolation estimate in Dixon and Dubickas force $M(P)=\rho$. In the equality classification a root has, up to conjugacy and inversion, a positive power equal to $\pm\rho$. If that power is $k$ and the relative field degree is $e$, the height identity gives $\rho^k=\rho^e$. Hence $N=3k$ and $P=B(T^k)$ for one of the four signed or inverted plastic cubics. Conversely, at odd $k$ all four substitutions are irreducible. An in-field prime root of the cubic unit would generate the same cubic field and have measure strictly between one and $\rho$, contrary to the nonreciprocal minimum. The binomial irreducibility criterion now applies, and $R_{9k}(B)\to\rho^2$ gives eventual acceptance. Thus on the odd degrees $`a_N=36\,\mathbf1_{3\mid N}`$ eventually. In particular $S_\lambda(Y)/Y^{3/2}\to\sqrt{200}/3$ throughout this interval for the Gram test. [Isolation, proof of Theorem 15](https://people.math.carleton.ca/~jdixon/Mahler.pdf#page=19) · [Equality cases and signed powers](the-exact-minimum-subset-sum-series-for-units-of-pisot-measure.md#all-units-of-plastic-measure)

## The contribution at the critical threshold

The minus hosts have roots $\alpha_j$ tending to $\rho$ from below. Their Salem polynomials have degrees $d=j+O(1)$. Uniformly along these shifts,

~~~math
                 \log(\rho/\alpha_j)\asymp\rho^{-d}.
~~~

Indeed $`\alpha_j^j A(\alpha_j)=A^*(\alpha_j)`$, where $`A^*(\rho)\ne0`$ and $A'(\rho)\ne0$. The mean value theorem first gives $\rho-\alpha_j=O(\eta^{-j})$ for any fixed $1<\eta<\rho$. Thus $\alpha_j^j/\rho^j\to1$, and the same identity gives the two-sided estimate. By taking $j$ in one residue class modulo 360, all sufficiently large degrees in one arithmetic progression occur. [Hosts approaching from below](../2026-12-14/the-degree-generating-polynomial-for-pisot-shifts-at-least-three.md#why-the-finite-check-is-exhaustive)

For each such degree $d$, retain one root $\alpha_j$ and write $K=\mathbb Q(\alpha_j)$. Choose a unit $\beta_d\in K$ of smallest measure among those having some positive power equal to $\pm\alpha_j$. Each candidate with exponent $e$ generates $K$, has measure $\alpha_j^{1/e}$, and has exactly one expanding conjugate. The coefficient bound at fixed $d$ and bounded measure makes the choice finite. Neither sign of $\beta_d$ is a prime power in $K$, since an in-field root would be another candidate of strictly smaller measure. Its minimal polynomial $B_d$ therefore has exponent gcd one, and $B_d(T^k)$ is irreducible for **every** $k\ge1$. The binomial criterion's additional obstruction when $4\mid k$ would make $-\beta_d$ a square and is excluded as well. [Binomial criterion and the degree tower](an-abel-mean-that-bounds-the-last-degree-to-check.md#how-one-unit-contributes-to-infinitely-many-degrees)

Take $d\le(\log Y)/(2\log\rho)$ in the chosen arithmetic progression and $Y/2\le N=dk\le Y$. The two finite tests for $B_d(T^k)$ reduce to the tests for $B_d$ at $m=d^2k=dN$. Both upper errors in the normalized logarithms are $O(\log(dY)/Y)$ uniformly, while $\log(\rho/M(B_d))\gg Y^{-1/2}$. Thus both tests pass for every such $d,k$ when $Y$ is large. The polynomials contributing at one $N$ have different compressed degrees $d$. Even the sum of all their weights at that degree is $O((\log Y)^3)$, below the cap. Each $d$ gives $\gg Y/d$ multiples in the interval. Therefore

~~~math
                S_\rho(Y)\gg Y\sum_d d\gg Y(\log Y)^2
~~~

for both series. [Exact substitution rules and finite-width estimates](a-quarter-power-bound-for-the-abel-mean-would-cut-off-the-degree-tail.md#one-low-measure-unit-forces-a-large-mean-at-a-specified-radius)

The total at $\rho$ from substitutions of the **original** plastic host factors alone is $O(Y(\log Y)^2)$ in both series. For the Gram test any degree-$`d`$ polynomial $B$ having a unit-circle root satisfies

~~~math
 R_m(B)\ge M(B)^2\bigl(1+1/(m+d-1)\bigr).
~~~

Indeed $R_m(B)$ is the least squared coefficient norm of $BQ$ for real monic $Q$ of degree $m-1$. Reflect all its roots inside the circle to obtain a polynomial with the same boundary modulus, then divide by a constant of modulus $M(BQ)$ to normalize its constant coefficient to one. Root zero, if present, contributes the constant one on reflection. This normalized polynomial has degree at most $m+d-1$ and vanishes at the specified unit root. Its remaining coefficients thus have squared norm at least $1/(m+d-1)$ by Cauchy–Schwarz. Parseval and $M(BQ)\ge M(B)$ give the bound.

For the binary test, the first $d$ powers at the real Salem root $\alpha$ give $2^d$ distinct sums. The sums of the next $m-d$ powers before scaling by $\alpha^d$ have gaps at most one, by induction using $1<\alpha<2$. Greedily select tail sums at distances strictly greater than $t=(1-\alpha^{-d})/(\alpha-1)$. Successive selections are at most $t+1$ apart and the last lies within $t$ of the maximum. The resulting translates of the first $d$ sums are disjoint, giving $K_m\ge 2^d(\alpha^{m-d}-1)/\alpha$. [Real gap and disjoint-translate argument](when-lehmer-subset-sums-become-fewer-than-plastic-subset-sums.md)

Above-branch factors with $\alpha\ge\rho$ cannot pass either test. For binary sums this follows directly from the real gap bound $K_m\ge 1+(\alpha^m-1)/(\alpha-1)\ge\alpha^m$ for $1<\alpha\le2$. When $\alpha>2$, all sums differ. For a below-branch factor at a passing substitution $N=dk$, $m=dN$, the Gram bound gives $1/(dN+d-1)\ll\rho^{-d}$. The binary bound gives $dN\log(\rho/\alpha)\ge d\log(2/\alpha)-O(1)$ in large degree. In either case $d=O(\log(2N))$. There are boundedly many original factors per $d$, and each contributes at most $d^2\lfloor Y/d\rfloor$ below $Y$. Summing proves the claimed upper bound for this family. A bound on all other sources at or below $\rho$ remains open.
