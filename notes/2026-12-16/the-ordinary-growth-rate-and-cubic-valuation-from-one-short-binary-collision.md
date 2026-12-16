# The ordinary growth rate and cubic valuation from one short binary collision

Let $p$ be prime, $Q=\ln p$, $n=\lceil\log_2p\rceil$, and $x\in\mathbb F_p^\times$ have order at least $n$. Let $Y_j$ count the distinct sums of subsets of $1,x,\ldots,x^{j-1}$, and put $g_n=(\ln Y_n)/n$. Suppose two different binary words give the same sum on some interval of $B\le\lfloor\log_2n\rfloor$ consecutive sites. At **every** such prime,

~~~math
         g_n\ge\left(\frac94-o(1)\right)
                       \left(\frac{\ln\ln B}{\ln B}\right)^3 ,
                  \qquad B\longrightarrow\infty .                     \tag{1}
~~~

The error is uniform in $p$ and $x$. For each bounded $B$ there is a positive constant lower bound. Equivalently, as $g_n\to0$, a colliding interval in this range must satisfy $\ln B\ge((1/12)^{1/3}-o(1))g_n^{-1/3}\ln(1/g_n)$.

At every sufficiently large prime the collision also identifies an irreducible unit polynomial $P$ by factoring its signed difference and retaining the unique factor that vanishes at $x$ modulo $p$. Write $H=\ln M(P)$. For every fixed $0<\delta<1$, let $w_\delta$ be the least $j$ with $Y_j\ge p^\delta$. Along $H\to0$ one has, uniformly in the input,

~~~math
   g_n=H\big(1+O(e^{-c/H})\big),\qquad
   w_\delta=\frac{\delta Q}{H}\big(1+O_\delta(e^{-c/H})\big),
              \qquad c=\pi^2\ln(2)/8 .                                \tag{2}
~~~

At those primes the directly observable condition $Y_B\le e^{B/8}$ already forces $P$ reciprocal and $0<H\le H_*=(\ln(4/3))/2$. Equation (2) applies when these measured sources tend to zero. It also applies without that prefix condition whenever $g_n=o(1/\ln B)$.

## The marked factor and the protected widths

Translate all sites to start at zero, trim the zero ends of the difference polynomial $F$ and normalize its leading sign. It is monic with constant term $\pm1$ and degree below $B$. Parseval and Jensen give $M(F)\le\|F\|_2\le\sqrt B$. Thus every irreducible factor is a unit polynomial, and a marked one exists with $d=\deg P<B$ and $H\le(\ln B)/2$. A cyclotomic label $\Phi_k$ would require $r=\operatorname{ord}_p(x)\mid k$ since $\Phi_k\mid T^k-1$. Then $\varphi(k)\ge\varphi(r)\ge\sqrt{r/2}\ge\sqrt{n/2}>B$ for all sufficiently large $n$. The elementary totient bound follows by taking the product of $\varphi(\ell^a)^2/\ell^a$ over prime powers, each factor at least one except $\ell^a=2$ which contributes $1/2$.

For sufficiently large $n$ the marked factor is unique even across different signed collisions of width at most $B$. If distinct marked factors $P_1,P_2$ occurred, their nonzero resultant would be divisible by $p$. The product over differences of their roots gives an absolute bound $2^{d_1d_2}\exp(d_1H_2+d_2H_1)=\exp(O(B^2))<p$. Thus $H$ in (2) is recoverable from any one short witness.

Let $\alpha$ be a root of $P$. All ordinary binary word partitions at $\alpha$ and $x$ agree at every width $k$ for which $d\ln k+(k-1)H<Q$. Indeed a signed difference with nonzero native value has nonzero integral norm at most $k^d e^{(k-1)H}$, and a modular zero would force $p$ to divide this norm. In particular this works at $B$. For every $j\ge1$ the ordinary native support satisfies

~~~math
 jJ(H)\le\ln Y_j(\alpha)\le jH+d\ln(6j),
                  \qquad J(H)=\tfrac12(1-e^{-2H}).
~~~

The lower bound follows from the largest-atom estimate, and the upper bound counts separated integral points in the conjugate box. For all sufficiently small $H$ the stronger lower bound is $jH(1-Ce^{-c/H})$ with absolute $C$ and the $c$ in (2). [Finite native bounds and norm transfer](../2026-12-15/the-first-extra-collision-and-the-growth-of-a-slow-prime-word.md#lifting-the-signed-differences) · [All-width native largest-atom estimate, equation (5)](../../research/lehmer-mahler-measure/total-variation-cutoff-at-degree-one-primes-of-a-fixed-algebraic-unit.md#high-fourier-moments-and-disjoint-complete-binary-sums)

Use the protected width $k=\min(n,\lfloor(Q-d\ln n-1)/H\rfloor)$. Here $d\ln n=o(Q)$ uniformly. Thus $g_n\ge(k/n)J(H)$ by monotonicity. For $H\ge\eta>0$, this is $\gg_\eta 1/\ln(2B)$, which dominates the right side of (1) as $B\to\infty$. If $H\to0$ the entire width $n$ is protected and $J(H)=(1-o(1))H$. Louboutin's degree bound gives $H\ge(9/4-o(1))(\ln\ln B/\ln B)^3$, since $d<B$, the ratio decreases at large degrees, and bounded-degree units have a fixed gap. This proves (1) and the claim for bounded $B$, absorbing finitely many small primes. To invert (1), it first gives $\ln B\gg g_n^{-1/3}$ and hence $\ln\ln B\ge\tfrac13\ln(1/g_n)-O(1)$. [Louboutin's asymptotic constant, Smyth §4.2](https://arxiv.org/pdf/math/0701397#page=5)

## The first reaching width and the cubic valuation

If $Y_B\le e^{B/8}$, exact transfer at $B$ gives $J(H)\le1/8$, hence $H\le H_*$, below Smyth's nonreciprocal lower bound. More generally $H\to0$ whenever $g_n=o(1/\ln B)$ by the preceding split. [Smyth's nonreciprocal bound](https://doi.org/10.1112/blms/3.2.169)

Set $U=Q/H$. Along $H\to0$ the degree bound gives $1/H\ll(\ln(3B))^3$. For every fixed $A>0$ one therefore has

~~~math
 \frac{d\ln(6(U+2))}{Q}+\frac{1}{U}
       +\frac{d\ln(6n)}{nH}=o(e^{-A/H}).
~~~

Indeed $B\le\log_2n$, $Q\asymp n$ and the left side is at most a polynomial in $B$ times $2^{-B}$, by monotonicity of $\ln n/n$ for large $n$. Since $n$ is protected, the two native bounds give the first formula in (2). For the second choose $k=\lceil\delta U/(1-Ce^{-c/H})\rceil$. Then $k/U\to\delta<1$, so $d\ln k+(k-1)H<Q$ and the lower native bound gives $w_\delta\le k$. At $w_\delta$ the upper native bound gives $\delta Q\le w_\delta H+d\ln(6k)$, by reduction. The error estimate absorbs the rounding and proves (2).

For a finite consequence without assuming $H\to0$, take $Y_B\le e^{B/8}$ and fix $0<\delta<1/(4\ln(4/3))$. Then at all sufficiently large eligible primes $k=\lceil\delta Q/J(H)\rceil$ is protected, since $J(H)/H\ge J(H_*)/H_*=1/(4\ln(4/3))$ and $d\ln k=o(Q)$. Thus $w_\delta\le k$, giving

~~~math
   \limsup_{B\to\infty}\frac{w_\delta}{Q}
                      \left(\frac{\ln\ln B}{\ln B}\right)^3
                 \le \frac{4\delta}{9}.
~~~

On subsequences with $H\to0$ this follows from (1)'s degree estimate and $J(H)\sim H$. On all subsequences with $H$ bounded away from zero the normalized width tends to zero.

The cubic test forms $V(q)=q^{-1}\prod_{3\nmid j,\ Y_j<p^\delta}(1-q^j)^{12}$ over positive indices, and uses $\Phi(X,Y)=(X+Y)^3-XY(X+27)(Y+27)$. Its exact valuation is $v_5(\Phi(V(5),V(25)))=w_\delta+\mathbf1_{3\mid w_\delta}-6$. Consequently this valuation obeys the same limsup bound. Along $H\to0$, it equals $(\delta Q/g_n)(1+O_\delta(e^{-c/g_n}))$ by (2) and the bound on $1/U$. All the quantities in this last comparison are ordinary prime-cycle observables. An absolute lower bound for $g_n$ when the allowed collision width tends to infinity remains open. [Cubic valuation identity](a-cubic-modular-equation-at-any-fixed-growth-threshold.md#the-same-equation-directly-in-a-prime-cycle)
