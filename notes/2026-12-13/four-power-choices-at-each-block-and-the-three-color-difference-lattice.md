# Four power choices per block and the lattice of color differences

Let $\alpha$ be a nontorsion algebraic unit, $M$ its multiplicative Mahler measure, and $m\ge1$. Independently choose $i_j$ uniformly from $0,1,2,3$ for $0\le j<m$. Set $\beta=\alpha^4$, $E=\mathbb Q(\beta)$, $e=[\mathbb Q(\alpha):E]$ and
```math
 P_m=\max_y\Pr\left(\sum_{j\lt m}\beta^j\alpha^{i_j}=y\right).
```
If $P_m>(3/4)^m$, then **$`M<1.104`$**. If $e\le2$, the stronger bound **$`M<1.094`$** holds. Consequently a failure with $1.094\le M<1.104$ has four independent coordinates over $E$. The known converse starts at $M<(4/3)^{1/3}=1.100642\ldots$ for primitive sources whose full fourth roots supply the four independent coordinates. The interval between that converse and the sufficient bound remains open. The native bound transfers to the original prime prefix wherever a lift preserves its binary equalities. [Prime-prefix transfer, block test and converse](choosing-one-power-in-every-block-of-equal-size.md)

## Four phases and six ternary kernels

For phases $z_i$ on the unit circle put $a_{ih}=|z_i-z_h|^2/4$, $s=\sum_{i<h}a_{ih}$ and $q=16/25$. The six edges of the complete graph on the four options give the bound
```math
 \left|\tfrac14\sum_i z_i\right|^6=(1-s/4)^3
        \le\prod_{i\lt h}(1-q a_{ih}).
```
Indeed $a_{ih}\le s/2$, since $s=\sum_i|z_i-\bar z|^2$ for the mean $\bar z$, and the squared difference between two centered values is at most twice the sum of their squared moduli. For $0<s\le2$, concavity of $\ln(1-qu)$ on $[0,s/2]$ bounds the product below by $(1-qs/2)^2$. The convex function $(1-s/4)^{3/2}$ lies below its chord on $[0,2]$, hence below $1-qs/2$ since $1-q\ge2^{-3/2}$. For $2\le s\le4$, the chord on $[0,1]$ gives the lower bound $(1-q)^s$. Concavity of $\ln(1-s/4)$ makes $\ln(1-s/4)/s$ decreasing, so $(1-s/4)^{3/s}\le2^{-3/2}$. The endpoints follow directly.

At angle difference $2\pi u$, each factor is $K(u)=1-q\sin^2(\pi u)$. Its Fourier coefficients at $0,\pm1$ are $p_0=17/25$ and $p_0\lambda$ with $\lambda=4/17$.

## Grouping independent edges and time classes

The square tower gives $`e\in\{1,2,4\}`$ and $M(\beta)=M^{4/e}$. Suppose $e=1$ or $2$. Partition the six differences $d_{ih}=\alpha^i-\alpha^h$ into $6/e$ sets, each $E$-linearly independent of size $e$. For $e=1$ each difference is nonzero. For $e=2$ the four points are distinct and are affinely spanning, since $\alpha-1$ and $\alpha(\alpha-1)$ are independent. A parallel class among their six edges has at most three edges. Indeed the parallel lines partition the four points into proper parts, contributing at most $\binom32$. Arrange the six edges in consecutive parallel classes and match the first three to the last three in order. Each pair is independent.

Select $b=el$ with $l=[E:\mathbb Q(\beta^b)]$. Starting with $b=e$ and replacing $b$ by $e[E:\mathbb Q(\beta^b)]$ produces an increasing divisibility chain bounded by $e[E:\mathbb Q]$. For $w=\beta^b$ we have $M(w)=M(\beta)^e=M^4$. Split times $0\le j<m$ into $e$ classes by $\lfloor j/l\rfloor\bmod e$. In Fourier inversion on the character torus of $\mathbb Z[\alpha]$, apply the pointwise inequality and group kernel factors by the edge set and time class. There are six groups, so Hölder with exponent six removes all sixth roots. For an edge set and a time class, the elements $d_{ih}\beta^{cl+v}$ for its edges and $0\le v<l$ are independent over $\mathbb Q(w)$, since the edges are independent over $E$ and $1,\ldots,\beta^{l-1}$ form a power basis of $E/\mathbb Q(w)$. Character integration therefore forces a separate polynomial relation at $w$ in each edge and residue progression.

For a progression of length $n$ the integral of the product of $K$ equals $p_0^n$ times the sum of $\lambda^{\sum_j c_j^2}$ over ternary relations $\sum_j c_j w^j=0$. It is at most $[p_0\Theta(\lambda^{M(w)^2})]^n$, where $\Theta(u)=\sum_{h\in\mathbb Z}u^{h^2}$. Indeed extend the sum to all integer relations. Writing each such polynomial as its integral cofactor times the monic minimal polynomial of $w$, reflect the roots inside the circle to obtain a polynomial with the same boundary modulus and constant coefficient of modulus $M(w)$. Parseval preserves the squared coefficient norm. Retain the first $\max(0,n-\deg w)$ squared coefficients and sum over cofactor coefficients in reverse order. Each shifted Gaussian sum is maximized at zero shift by Poisson summation. This gives at most one theta factor per site. There are $6m$ kernels across the six integrals. Hölder gives
```math
 P_m\le [p_0\Theta(\lambda^{M^8})]^m.
```
At $M\ge547/500$, we have $M^8>4103/2000$ and $(4/17)^{4103/2000}<257/5000$ by raising to integer powers. For $x=257/5000$, the bound $\Theta(x)\le1+2x/(1-x^3)$ gives $p_0\Theta(x)<3/4$.

## The eighth moment for a full fourth root

Now $e=4$. The endpoint fixes four color subtotals over $E$, and their sum is deterministic. Read the first three and give the fourth character the constant value one. For phases evaluated on $\beta^j$ the Fourier factor remains $\phi_j=(z_1+z_2+z_3+1)/4$. Its eighth absolute power has Fourier coefficients $4^{-8}C(c)$ indexed by the root lattice $`A_3=\{c\in\mathbb Z^4:\sum c_i=0\}`$ via its first three entries. Here
```math
 C(c)=\sum_{a-b=c}\binom4{a_1,a_2,a_3,a_4}\binom4{b_1,b_2,b_3,b_4},
 \qquad a_i,b_i\ge0,\quad \sum a_i=\sum b_i=4 .
```
Set $\theta=199/250$. Then $`C(c)\le2716\theta^{\|c\|^2}`$. The maxima by squared length give the finite check below. To reproduce it, enumerate the 35 weak compositions $a$ of four into four parts and the same 35 choices for $b$, add the factorial products to each $c=a-b$, then maximize within each squared length.

| Squared length | 0 | 2 | 4 | 6 | 8 | 10 | 12 | 14 | 16 | 18 | 20 | 22 | 24 | 26 | 32 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Maximum | 2716 | 1720 | 1056 | 684 | 436 | 240 | 168 | 100 | 36 | 40 | 16 | 12 | 6 | 4 | 1 |

Choose $b=8l$, $l=[E:\mathbb Q(\beta^b)]$ by the same divisibility iteration. For $w=\beta^b$, $M(w)=M(\beta)^8=M^8$. Split times by $\lfloor j/l\rfloor\bmod8$ and apply Hölder with exponent eight. In each class the eighth moments now impose separate $A_3$-valued polynomial relations in its $l$ independent progressions. In one progression of length $n$ the unrestricted Gaussian sum over such relations is at most
```math
 \Theta_{A_3}(\theta^{M^{16}})^{\max(0,n-\deg w)},
 \qquad \Theta_{A_3}(u)=\sum_{c\in A_3}u^{\|c\|^2}.
```
Indeed divide each coordinate by the monic minimal polynomial of $w$. The sum of the four cofactors is zero, so their coefficient vectors lie in $A_3$. Use the scalar reflected polynomial on all four coordinates at once. In reverse cofactor order each sum ranges over a translate of $M(w)A_3$ in its real span. Poisson summation on this lattice again maximizes the shifted Gaussian sum at zero. For the zero relation alone the bound is also valid. The eighth-moment coefficient normalization and Hölder give
```math
 P_m\le\left[\frac{2716}{4^8}\Theta_{A_3}(\theta^{M^{16}})\right]^{m/8}.
```
For $M\ge138/125$, $M^{16}>243/50$ and $(199/250)^{243/50}<33/100$. To check $\Theta_{A_3}(u)<3^8/2716$ at $u=33/100$, sum over $\max|c_i|\le3$. The counts by lengths $0,2,4,6,8,10,12,14,16,18,20,26,36$ there are respectively $1,12,6,24,12,24,8,48,6,36,24,24,6$. Bound the complement by selecting one of the four coordinates of magnitude at least four and dropping the zero-sum constraint on the other three. This adds at most
```math
 \frac{8u^{16}}{1-u^9}\left(1+\frac{2u}{1-u^3}\right)^3 .
```
The two rational bounds sum to less than $2.412<3^8/2716$. This proves the four-coordinate estimate at every finite width.
