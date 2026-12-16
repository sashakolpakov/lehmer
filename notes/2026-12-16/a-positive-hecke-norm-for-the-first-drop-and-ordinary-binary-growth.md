# A positive Hecke norm for the first drop and ordinary binary growth

Along the degree-two isogenies, the threshold product has a fixed positive change of its logarithmic norm at each depth while the dyadic index is present. Once that index is missing, the change is exactly zero at that and every greater depth. For ordinary subset sums the same observable, with their growth rates as exponents, approximates the dyadic growth rate within one percent at one fixed real argument.

## The norm of an Euler product

For a bounded nonnegative sequence $b_m$ put

~~~math
 A_b(q)=\exp\!\left(\sum_{m\ge1} b_m\log(1-q^m)\right),\qquad |q|<1 .
~~~

Use the analytic logarithm with value zero at the origin in each factor. Fix $0<q<1$ and a prime $\ell$. Write $z_j=e^{2\pi i j/\ell}q^{1/\ell}$ for $0\le j<\ell$, and define

~~~math
 K_{\ell,k}=\frac1\ell\log(1-q^{\ell k})-\log(1-q^k)>0 .
~~~

The $\ell+1$ arguments $q^\ell,z_0,\ldots,z_{\ell-1}$ describe the usual degree-$\ell$ Hecke correspondence in the nome at primes away from the level. Two analytic identities hold at every prime for every such sequence:

~~~math
 \begin{aligned}
 \frac1\ell\log\frac{A_b(q)}{\prod_j |A_b(z_j)|}
     &=\sum_{k\ge1} b_{\ell k}K_{\ell,k},                                      \tag{1}\\
 \frac1\ell\log\frac{A_b(q^\ell)\prod_j |A_b(z_j)|}{A_b(q)^{\ell+1}}
     &=\sum_{k\ge1}(b_k-b_{\ell k})K_{\ell,k}.                                 \tag{2}
 \end{aligned}
~~~

Indeed, when $\ell\nmid m$, the product of $1-z_j^m$ over $j$ is $1-q^m$. When $m=\ell k$ the product is $(1-q^k)^\ell$. Taking logarithms of absolute values and grouping yields (1). Subtracting (1) from $\ell^{-1}\log A_b(q^\ell)-\log A_b(q)$ gives (2). Absolute convergence justifies the grouping. Multiplying $A_b$ by a monomial in $q$ leaves both ratios unchanged in absolute value. The identities require no modularity assumption on $A_b$. [Multiplicative Hecke operators and their relation to eta quotients](https://arxiv.org/abs/2404.01042)

## A fixed tolerance for a first drop

Let $S$ be a set of positive integers closed under taking divisors and containing $1$. Use $b_m=\mathbf1_{m\in S}$ in (2), take $q=1/3$, and let $J_\ell$ be the exponential of the left side. Then

~~~math
 \ell\in S\ \Longrightarrow\ 1\le J_\ell\le 6/5,
 \qquad \ell\notin S\ \Longrightarrow\ J_\ell\ge\sqrt2 .               \tag{3}
~~~

Every term in (2) is nonnegative. If $\ell\in S$, the $k=1$ term vanishes, and $J_\ell\le\prod_{k\ge2}(1-3^{-k})^{-1}\le6/5$ because $\sum_{k\ge2}3^{-k}=1/6$. Otherwise the $k=1$ factor alone gives $(1-3^{-\ell})^{1/\ell}/(1-1/3)\ge\sqrt2$, using $\ell\ge2$. This proves (3).

For the Graeffe scores $G_m=\min_P 2^{\deg P}\|P^{[m]}\|_1$, $P$ runs over minimal polynomials of nontorsion units and $P^{[m]}$ raises all roots to power $m$ with multiplicity. Fix $1<t\le2$ and take $S=\{m:3\nmid m,\ G_m\ge t^m\}$. The inequality $G_{ak}\le G_k^a$ follows by forming the product of the rotated copies of $P^{[k]}$ over $a$th roots of unity and using submultiplicativity of the coefficient norm. Hence $S$ is closed under divisors. Monicity and the unit constant term give $G_1\ge2$, so $1\in S$. If every unit has measure at least $t$, then $S$ consists of all indices prime to three, and (2) vanishes at all primes $\ell\ne3$. If a fixed $P$ has measure below $t$, its score is at most $4^{\deg P} M(P)^m$, so $S$ is finite. Consequently

~~~math
 \inf_P M(P)\ge t
 \quad\Longleftrightarrow\quad
 \liminf_{\ell\to\infty,\ \ell\ {\rm prime}} J_\ell<\sqrt2 .
~~~

Here $q^{-1} A_b^{12}$ specializes to $(\eta(z)/\eta(3z))^{12}$ in the full case. Thus $J_\ell$ is also the absolute Hecke norm ratio of the threshold product raised to the power $1/(12\ell)$. In the finite case (2) gives the sharper limit $J_\ell\to\prod_{k\in S}(1-3^{-k})^{-1}\ge3/2$. The same bounds apply to the original first-drop parity selector, using level 31 and its fourth power in place of level three and the twelfth power. In that application the conclusion concerns optimality of the degree-ten benchmark. [Level-three cubic and score comparison](a-cubic-modular-equation-at-any-fixed-growth-threshold.md) · [Divisor closure of the level-31 selector](../2026-12-15/the-local-hecke-spectral-measure-of-the-first-drop-generating-function.md)

## One fixed prime through all depths

Keep $0<q<1$ fixed. On the branches with nomes $q^{1/d}e^{2\pi i j/d}$, corresponding to the lattices with parameters $(z+j)/d$, set

~~~math
 R_d(q)=\sum_{j=0}^{d-1}\log|A_b(q^{1/d} e^{2\pi i j/d})|,
 \qquad D_d(q)=\frac{R_{d/2}(q)-R_d(q)}{d}\quad (d=2^a,\ a\ge1).
~~~

The cancellation between adjacent depths is exact:

~~~math
             D_d(q)=\sum_{k\ge1}b_{dk}\,\operatorname{arctanh}(q^k).             \tag{6}
~~~

Indeed the contribution of index $m$ to $R_d$ is $b_m g\log(1-q^{m/g})$, where $g=\gcd(d,m)$. If $d\nmid m$, the gcd at $d/2$ is the same and this contribution cancels. At $m=dk$, the remaining kernel is $\tfrac12\log(1-q^{2k})-\log(1-q^k)=\operatorname{arctanh}(q^k)$. This uses the displayed family of branches at each depth. It requires no eigenfunction property of the input.

For $b_m=\mathbf1_{m\in S}$ with $S$ closed under divisors, (6) is either zero if $d\notin S$, or at least $\operatorname{arctanh}(q)$ if $d\in S$. At $q=1/3$ the positive lower bound is $\log\sqrt2$. At both modular benchmarks above, multiplication by $d$ preserves membership and $D_d$ has the same positive value at every depth. After a drop it becomes identically zero beyond a finite depth. For $q^{-1}A_b^{12}$ the same depth difference is simply multiplied by twelve, since the $q^{-1}$ contribution to $R_d$ is independent of $d$. Thus even a late loss has fixed amplitude at this real argument. Excluding an eventual zero for the actual selector at some fixed $t>1$ remains open.

## Reading growth directly from ordinary subset sums

Let $Y_m$ be the number of residues represented by subset sums of $1,x,\ldots,x^{m-1}$ at any prime $p$ with $x\ne0$. Put $b_m=(\log Y_m)/m$ and denote the left side of (1) at $q=1/3$ by $T_\ell(p,x)$. For every prime $\ell$,

~~~math
 (\log\sqrt2)\frac{\log Y_\ell}{\ell}
 \ \le\ T_\ell(p,x)\ \le\ \frac34\frac{\log Y_\ell}{\ell}.              \tag{4}
~~~

Indeed $Y_{\ell k}\le Y_\ell^k$ by cutting the word into $k$ consecutive blocks. Thus $b_{\ell k}\le b_\ell$. Keeping $k=1$ proves the lower bound. For the upper bound,
$\sum_{k\ge1}K_{\ell,k}\le\sum_{k\ge1}-\log(1-3^{-k})\le(3/2)\sum_{k\ge1}3^{-k}=3/4$.

Take $n=\lceil\log_2p\rceil\ge2$ and any prime $n\le\ell<2n$. Monotonicity and the same block argument give $Y_n\le Y_\ell\le Y_n^2$. In particular

~~~math
 \frac{\log\sqrt2}{2}\,\frac{\log Y_n}{n}
 \ \le\ T_\ell(p,x)\ \le\ \frac32\,\frac{\log Y_n}{n}.                \tag{5}
~~~

Consequently a uniform positive lower bound for this average at the indicated primes and multipliers would give the required exponential growth. The average uses the unthresholded finite-group counts. Its sign and the comparison constants are unconditional. An independent uniform lower bound is open.

The dyadic comparison can be arbitrarily accurate. With $g_j=(\log Y_j)/j$ use $b_j=g_j$ in (6). By $0\le g_{dk}\le g_d$ and convexity of $\operatorname{arctanh}$ on $[0,1)$,

~~~math
          g_d\ \le\ \frac{D_d(q)}{\operatorname{arctanh}(q)}
              \ \le\ \frac{g_d}{1-q}.                                             \tag{7}
~~~

For the upper bound use $\operatorname{arctanh}(q^k)\le q^{k-1}\operatorname{arctanh}(q)$. Taking $q=1/101$ gives the factor $1.01$ at every depth, every prime and every multiplier. For the natural width $n=\lceil\log_2p\rceil$, take $n\le d<2n$, so $g_n/2\le g_d\le2g_n$. Thus a single fixed-prime family of branches gives the same positive-growth criterion. If the order of $x$ is at least $n$ and a signed binary collision already occurs in $B\le\lfloor\log_2n\rfloor$ sites, (7) and the arithmetic lower bound for $g_n$ give $D_d(q)/\operatorname{arctanh}(q)\ge(9/8-o(1))(\log\log B/\log B)^3$ as $B\to\infty$. The estimate is uniform at every such prime. [Growth from one short collision](the-ordinary-growth-rate-and-cubic-valuation-from-one-short-binary-collision.md)

There is also an exact limit for the corresponding actual score sequence $b_m=(\log G_m)/m$. With $T_\ell$ defined by (1) for these exponents and $C(q)=\sum_{k\ge1}-\log(1-q^k)$, one has

~~~math
 \lim_{\ell\to\infty,\ \ell\ {\rm prime}}\frac{T_\ell}{C(q)}
 =\inf_P\log M(P)\qquad(0<q<1).
~~~

The score exponents converge to that infimum and are bounded. The kernel $K_{\ell,k}$ tends to $-\log(1-q^k)$ and is bounded by that summable function of $k$. Apply dominated convergence to (1). On the single dyadic tower, (6) gives the same limit $\inf_P\log M(P)$ for $D_{2^a}(q)/\sum_{k\ge1}\operatorname{arctanh}(q^k)$ as $a\to\infty$. [Convergence of the score exponents](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md)
