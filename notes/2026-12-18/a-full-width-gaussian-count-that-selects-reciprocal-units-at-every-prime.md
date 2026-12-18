# A full-width Gaussian count that selects reciprocal units at every prime

Let $n=\lceil\log_2 p\rceil$, let $x\in\mathbb F_p^\times$ have order at least $n$, and take $24\le L\le\ln n$. Put $B=p^{1/L}$. Sample $n$ independent integers $Z_i$ with probabilities proportional to $e^{-\pi k^2/B^2}$. Define

~~~math
 A_{p,x}(L)=\mathbb P\left(\sum_{i=0}^{n-1} Z_i=0\ \text{in }\mathbb Z,\quad
                   \sum_{i=0}^{n-1} Z_i x^i=0\ \text{in }\mathbb F_p\right).
~~~

The numerator is the theta series of the rank-$`(n-1)`$ even lattice defined by the two equations, evaluated at $z=i/B^2$ with weights $`\exp(\pi iz\|v\|^2)`$. Evenness follows from $\sum_i v_i^2\equiv\sum_i v_i=0\bmod2$. Dividing by the $n$ unrestricted one-site theta values gives the stated probability. The width is the original binary width. [Modular level and transformation at zero](the-modular-level-at-a-prime-of-the-size-matched-subset-series.md)

**Theorem.** At every sufficiently large prime, uniformly in $x,L$, if $A_{p,x}(L)\ge p^{-1/3}$, there is a nontorsion reciprocal monic irreducible unit polynomial $P$ vanishing at $x$ modulo $p$. Its degree is $d\le L/3+1$, and $M(P)\le2^{1/3}+o(1)$. Every ordinary binary equality at the full width holds at $x$ exactly when it holds at a root of $P$. This remains true for integer difference polynomials with coefficients of magnitude at most $\lceil nB\rceil$. For the joint equations the divisor is $Q=(T-1)P$.

Write $r=d+1$ and let $D_n(Q)$ be the covolume in its span of the lattice of integral multiples of $Q$ of degree below $n$. Then

~~~math
 A_{p,x}(L)=\frac{B^{-r}}{D_n(Q)}(1+O(e^{-c n^2})),\qquad
 -\log_p A_{p,x}(L)=\frac{d+1}{L}+\log_2 M(P)+O\left(\frac{(d+1)\ln n}{n}\right).
 \tag{1}
~~~

Here $c>0$ is absolute. The individual inverse theorem has a hypothesis on $A$. The limiting test below uses all eligible multipliers.

## A large full-width probability forces an algebraic source

Set $R=\lceil nB\rceil$, $m=\lfloor L/3\rfloor+2$, and $\vartheta_B=\sum_{k\in\mathbb Z}\exp(-\pi k^2/B^2)=B(1+O(e^{-\pi B^2}))$. Poisson summation gives the last identity. The probability that any digit leaves $[-R,R]$ is $O(e^{-c n^2})$ by the one-dimensional Gaussian tail and a union bound. At width $j$ let $G_j$ impose just the modular equation, using the same $B$. The probabilities are nonincreasing in $j$ since the one-site characteristic functions are positive by Poisson summation and bounded by one; average their products over the characters. Thus $G_j\ge G_n\ge A_{p,x}(L)$ for $j\le n$.

If there is no nonzero polynomial in the box at width $m$ vanishing at $x$, then $G_m\le\vartheta_B^{-m}+O(e^{-c n^2})<p^{-1/3}$. Otherwise choose a primitive irreducible factor $P$ of such a polynomial vanishing at $x$, with positive leading coefficient. The content is at most $R<p$ and $x\ne0$. In particular $P(0)\ne0$. Jensen, Parseval and multiplicativity give $H=\ln M(P)\le\ln(R\sqrt m)=\ln B+O(\ln n)$, and $d=\deg P\le L/3+1$.

For any polynomial $F$ of width $w\le n$ in the box the root formula gives $|\mathrm{Res}(P,F)|\le(nR)^d M(P)^{w-1}$, including when $P$ is nonmonic. If $F(x)=0$ its resultant is divisible by $p$. Thus wherever $d\ln(nR)+(w-1)H<\ln p$, all modular relations in the box are exactly the integral multiples of $P$, by primitivity. This inequality holds through $m$ since its left side is at most $2(1/3+1/L)\ln p+O(L\ln n)<\ln p$. A cyclotomic factor of degree $d$ has conductor at most $2d^2<n$, incompatible with the order of $x$.

Suppose the norm inequality first fails at $w+1\le n$. Through $w$ the native and modular Gaussian probabilities differ by at most $O(e^{-c n^2})$ since their events agree inside the box. In the native lattice the first $d$ normalized return ratios equal $\vartheta_B^{-1}$. Every later ratio is at most $\vartheta_{B/M(P)}/\vartheta_B$. Indeed the last shifted copy of $P$ has distance at least $M(P)$ from the real span of the preceding shifts, by Jensen and Parseval applied to a monic cofactor. Slicing by the last cofactor coefficient and applying Poisson summation to the translates proves the bound. [Gaussian slice proof](the-self-dual-theta-ratio-at-the-full-binary-width.md#the-support-of-the-ordinary-binary-word)

Consequently the negative log native probability at $w$ is at least

~~~math
                           d\ln B+(w-d)H-o(n).                              \tag{2}
~~~

For $M(P)\le B/n$, Poisson summation gives $\vartheta_{B/M(P)}/\vartheta_B\le M(P)^{-1}(1+O(e^{-\pi n^2}))$. Otherwise $H>\ln B-\ln n$ and the successful norm inequality at $w$ gives $w=O(L)$. The integral bound $\vartheta_s\le1+s$ then gives a per-step loss of at most $\ln(1+M(P)/B)=O(\ln n)$ relative to $H$. Thus the total loss in this case is $O(L\ln n)=o(n)$.

Failure at $w+1$ says $d\ln(nR)+wH\ge\ln p$. Since $dH\le(1/3+1/L)\ln p+O(L\ln n)$, expression (2) is at least $(2/3-1/L)\ln p-o(n)$. But $G_w\ge p^{-1/3}$, so even allowing its exponentially small error from the native probability gives an upper bound $(\ln p)/3+o(1)$ on the negative logarithm. This contradiction extends the divisibility conclusion to every bounded relation through width $n$ at this prime.

At $n$ the same slice gives $p^{-1/3}-O(e^{-c n^2})\le B^{-d}(B^{-1}+M(P)^{-1})^{n-d}$. Since $d=O(\ln n)$, this forces $M(P)\le 2^{1/3}+o(1)$. Its nonzero integral end coefficients now have absolute value one. Smyth's lower bound $1.3247\ldots>2^{1/3}$ for nonreciprocal algebraic integers makes $P$ reciprocal. Matching the total size is exactly divisibility by $T-1$, coprime to $P$. [Smyth's nonreciprocal bound](https://www.maths.ed.ac.uk/~chris/papers/Smyth240707.pdf#page=7)

## What the Gaussian mass and its covariance measure

Write $S$ for the matrix with columns the $n-r$ shifts of $Q$. These columns form an integral basis of the lattice $\Lambda$ of its multiples. Convolution has operator norm $`\|S\|\le\|Q\|_1\le2^r M(P)`$. Its covolume satisfies

~~~math
 M(P)^{n-r}\sqrt{n/r}\ \le D_n(Q)\le n^{r/2}M(P)^{n-1}.               \tag{3}
~~~

For the lower bound multiply the last-shift distances $\delta_j\ge M(P)\sqrt{j/(j-1)}$ for $r<j\le n$. This extra square root decides the equality case for an individual threshold. The upper bound follows by Hadamard applied to the root evaluation matrix, using that the discriminant of the monic squarefree $Q$ is a nonzero integer. [Last-shift estimate](theta-series-for-size-matched-subsets-and-the-first-drop.md#the-strict-upper-bound-from-equal-sizes) · [Determinant upper bound](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md)

In the span of $\Lambda$, the map $y\mapsto S^\top y$ identifies its dual lattice with $\mathbb Z^{n-r}$. We have $`\|y\|\ge\|S^\top y\|/\|S\|`$. Poisson summation thus gives

~~~math
 \sum_{z\in\Lambda} e^{-\pi\|z\|^2/B^2}
   =\frac{B^{n-r}}{D_n(Q)}\left(1+O(e^{-c n^2})\right).
~~~

Indeed $`B/\|S\|`$ grows faster than any fixed power of $n$. The nonzero dual contribution is bounded by the corresponding product of one-dimensional theta sums minus one. The original and algebraic return events agree in the box, whose exterior has probability $O(e^{-cn^2})$. Their probabilities are at least $p^{-1/3}-O(e^{-cn^2})$ under the theorem's hypothesis. Dividing by $\vartheta_B^n$ proves the relative estimate in (1). Taking logs and applying (3) proves its exponent estimate.

Let $\mathcal C$ be $2\pi/B^2$ times the covariance of the digit vector conditioned on both equations for $A$. Its conditional mean is zero by sign symmetry. If $\Pi$ projects orthogonally onto the span of $S$, then

~~~math
 \|\mathcal C-\Pi\|_{\rm op}=O(e^{-c n^2}),\qquad
 v=\mathcal C_{n-1,n-1}=\delta_n^{-2}+O(e^{-c n^2}).
~~~

On the algebraic lattice, differentiating Poisson summation with respect to a linear character gives the scaled covariance $\Pi-2\pi B^2\mathbb E(yy^\top)$ with dual weights proportional to $`e^{-\pi B^2\|y\|^2}`$. The bound $t e^{-\pi t}\ll e^{-\pi t/2}$ controls its operator error by the same dual sum. Replacing the conditioning event changes the scaled second moments by $O(e^{-c n^2})$, by Cauchy–Schwarz, the box tail and $`\mathbb E\|Z/B\|^4=O(n^2)`$. The residual of the last column after projecting off earlier shifts has last coordinate one and norm $\delta_n$. Earlier shifts have last coordinate zero. This proves the formula for $v$.

Exactly $r$ eigenvalues of $\mathcal C$ lie below $1/2$. The distances $\delta_j$ decrease with $j$ since shifting a trial cofactor preserves its norm. Thus $M(P)\le\delta_n\le D_n(Q)^{1/(n-r)}$. Formula (3) gives $|\ln M(P)+\tfrac12\ln v|=O(r\ln n/n)$.

Let $Y_n(x)$ count the distinct ordinary subset sums. They coincide in number with those at a complex root of $P$ by the bounded relation theorem. The latter support has log at least $n(1-M(P)^{-2})/2$ and at most $(n-1)\ln M(P)+O(d\ln n)$. Consequently $(1-v)/2-O(r\ln n/n)\le n^{-1}\ln Y_n(x)\le-\tfrac12\ln v+O(r\ln n/n)$. [Finite binary lower bound](../2026-12-16/ordinary-binary-growth-from-one-nonintegral-rational-digit-sum.md#a-small-catalogue-without-a-specified-collision-width) · [Embedding bound](the-self-dual-theta-ratio-at-the-full-binary-width.md#one-terminal-ratio-at-the-fixed-point)

## Which multipliers pass a fixed threshold

Fix $L\ge24$ and $0<a\le1/3$. For each nontorsion monic irreducible unit polynomial put

~~~math
 c_L(P)=\frac{\deg P+1}{L}+\log_2 M(P),\qquad
 \mathcal P_{L,a}=\{P:c_L(P)\lt a\}.
~~~

For all sufficiently large primes the following sets of elements of $\mathbb F_p^\times$ coincide:

* All $x$ of order at least $n$ with $A_{p,x}(L)\ge p^{-a}$.
* The roots modulo $p$ of the polynomials in $\mathcal P_{L,a}$.

The catalogue is finite since the degrees and measures bound every coefficient. The same applies to all possible polynomials in (1) for fixed $L$. Formula (1) excludes $c_L(P)>a$ at any qualifying mark for large primes. Equality is excluded too. In that case (1) and (3) give

~~~math
 p^a A_{p,x}(L)\le(1+o(1))M(P)^r\sqrt{r/n},
~~~

since $p^{\log_2 M(P)}\le M(P)^n$. This tends to zero.

Conversely let $P$ be in the catalogue. Any root $x$ modulo a large prime has order at least $n$ because $x^j=1$ for $1\le j<n$ would give $`p\le|\mathop{\mathrm{Res}}(P,T^j-1)|\le2^dM(P)^j<p`$. All multiples of $(T-1)P$ satisfy the two equations. Even without a lower hypothesis on $A$, just the zero term in the dual theta sum and the upper bound in (3) give

~~~math
 A_{p,x}(L)\ge(1-o(1))B^{-r}n^{-r/2}M(P)^{-(n-1)} .                  \tag{4}
~~~

For fixed $P$ with $c_L(P)<a$ this exceeds $p^{-a}$ eventually. Distinct catalogue polynomials have disjoint and simple roots modulo all sufficiently large primes by their pairwise resultants and individual discriminants.

Write $b_p(L,a)$ for the number of eligible multipliers in the first set, using the same definition also at small primes. In the joint splitting field of the catalogue its distribution over primes is the distribution of the number of fixed roots of a uniform Galois group element on the disjoint union of the root sets. In particular

~~~math
 b(L,a):=\lim_{X\to\infty}\frac{1}{\pi(X)}\sum_{p\le X} b_p(L,a)
       =\#\mathcal P_{L,a}.                                             \tag{5}
~~~

This follows from Chebotarev and the orbit-counting lemma since each irreducible polynomial supplies one orbit. Removing any set of primes of density zero preserves the result, as the counts are eventually bounded at fixed $L$. [Chebotarev's theorem and its factorization interpretation](https://websites.math.leidenuniv.nl/algebra/Lenstra-Chebotarev.pdf#page=3)

For $L\ge128$ the smallest cost $F(L)=\min_P c_L(P)$ is strictly below $1/3$ by the degree-ten example of measure $\tau=1.17628\ldots$. By (1) and (4), $F(L)$ equals the lower limit over primes of the minimum of $-\log_p A_{p,x}(L)$ over eligible $x$. The lower limit is the same on every density-one prime set since a fixed minimizing polynomial has roots on a positive-density set. On each compact interval $128\le L\le L_0$, this is the minimum of finitely many affine functions of $1/L$. Only degrees below $L_0/3$ and measures below $2^{1/3}$ can contribute.

## One theta value with varying scale

Choose any $L=L(n)\to\infty$ with $24\le L\le\ln n$ eventually and fix $1<t<2^{1/3}$. Every nontorsion unit has measure at least $t$ if and only if at every sufficiently large prime all eligible $x$ satisfy

~~~math
                  A_{p,x}(L)\le B^{-1}t^{-n}.
~~~

Indeed $p^{-1/3}<B^{-1}t^{-n}$ eventually by the strict bound on $t$. Above the threshold $p^{-1/3}$, apply (1) and (3) with $M(P)\ge t$ to get $A_{p,x}\le(1+o(1))t^{-n}(t/B)^r$. Here $r\ge2$ and $B\to\infty$. Conversely any fixed unit of measure $u<t$ has eligible roots on a positive-density set of primes. At these primes (4) exceeds even $t^{-n}$ eventually since $\ln B=o(n)$. Thus the lower limit of the minimum exponent on every density-one prime set is $\log_2\inf_P M(P)$ for this varying scale. The infimum lies below $2^{1/3}$ by the degree-ten example. If the infimum is one, nonnegativity gives the lower inequality directly.

There is also a one-sided covariance test. Under the lower bound $M(P)\ge t$ for all nontorsion units, at every eligible mark with $A_{p,x}\ge p^{-1/3}$ the formula for $v$ and the root-one shift bound give $v\le(1-1/(2n))t^{-2}$ for all sufficiently large $p$. A fixed unit of measure $u<t$ produces marks passing the probability threshold on its splitting primes by (4). Their marked polynomial equals the fixed one because the latter has bounded coefficients and vanishes in the box. There $v\to u^{-2}>t^{-2}$.

## The Euler product from the prime counts

At fixed $L,a$ form the Dirichlet series by its Euler product

~~~math
 Z_{L,a}(s)=\prod_p(1-p^{-s})^{-b_p(L,a)}\qquad(\Re s>1).
~~~

It admits a meromorphic continuation to $\Re s>1/2$. There it equals

~~~math
 Z_{L,a}(s)=H_{L,a}(s)\prod_{P\in\mathcal P_{L,a}}\zeta_{\mathbb Q[T]/(P)}(s)
~~~

with $H_{L,a}$ holomorphic and nowhere zero. Indeed at all but finitely many primes the number of degree-one prime ideals across these fields equals the count $b_p(L,a)$. To pass from the product of field zetas to $Z_{L,a}$ remove the Euler factors for prime ideals of residue degree at least two. The log of this correction converges absolutely and locally uniformly on $\Re s>1/2$ since the total degree of the finite catalogue is fixed. The finitely many exceptional local corrections are holomorphic and nonvanishing on $\Re s>0$. Each Dedekind zeta has a simple pole at one with positive residue. The pole order of $Z_{L,a}$ there is therefore exactly $b(L,a)$, with order zero meaning a finite nonzero value. [Dedekind zeta and its simple pole](https://ocw.mit.edu/courses/18-785-number-theory-i-fall-2021/mit18_785f21_lec19.pdf#page=9)

Fix $1<t<2^{1/3}$ and take $a=\log_2 t$. If every nontorsion unit has measure at least $t$, this pole order is zero at every scale. If one degree-$`d`$ unit has measure $u<t$, put $\gamma=\log_2(t/u)>0$. At every scale, let $J$ be the number of positive integers $j$ satisfying $jd+1<L\gamma$. Then

~~~math
 b(L,\log_2 t)\ \ge J,\qquad
 \limsup_{p\to\infty} b_p(L,\log_2 t)\ \ge\ dJ(J+1)/2 .
~~~

To prove this let $P$ be the minimal polynomial of that unit. Every irreducible factor of $P(T^j)$ is monic, nontorsion, of degree at most $jd$, and has measure at most $u$. Indeed $M(P(T^j))=M(P)$ and measures of integral factors are at least one. All roots of these factors have the same positive absolute logarithmic Weil height $h(\alpha)/j$, where $\alpha$ is any root of $P$. This follows from $h(\beta^j)=j h(\beta)$ and invariance under conjugation. Different $j$ thus give disjoint lists of polynomials. For the specified $j$ every factor belongs to the strict catalogue. Their degrees for each $j$ add to $jd$, since $P(T^j)$ has simple nonzero roots. Formula (5) proves the first bound. On the positive-density primes splitting the joint catalogue completely the count equals its total degree, proving the second.

In particular a first drop below the degree-ten benchmark forces pole order with lower slope at least $\log_2(\tau/u)/d$ as $L\to\infty$. A proof that the pole order is $o(L)$ along even one unbounded sequence would exclude every drop. The corresponding sufficient bound on the prime limsup is $o(L^2)$ along a sequence. Both bounds remain open. The limits over primes here are taken at each fixed $L$ before letting $L$ grow. The benchmark-to-drop equivalence uses the separate arithmetic comparison of Graeffe scores. [Benchmark comparison and its level-31 modular unit](../2026-12-15/a-level-31-modular-unit-for-the-first-graeffe-drop.md)
