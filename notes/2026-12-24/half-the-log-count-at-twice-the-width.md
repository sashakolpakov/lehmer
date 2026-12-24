# Half the log count at twice the width

## A bound down to signed binary digits

For an $n$-bit prime $p$ and a multiplier $x$ of order at least $n$, write

~~~math
 \begin{aligned}
 S_v(R)&=\ln\left|\sum_{i=0}^{v-1}\{0,\ldots,R\}x^i\right|,\qquad
 E_R=\sum_{i=1}^n\{0,\ldots,R\}(x^i-x^{-i}),
 \\ D_R&=-\ln\min_{0\ne z\in E_R-E_R}\frac{|z|_p}{p},
 \qquad m=2n,\quad S=S_m(1),\quad s=S/m,\quad \ell=\ln(1/s).
 \end{aligned}
~~~

Here $R$ is a positive integer and $`|z|_p`$ is circular distance to zero. The spacing of $`E_R`$ gives $`D_R\ge\ln|E_R|`$.

**Theorem.** Suppose $s$ is sufficiently small. There is a monic irreducible polynomial $P$ of a reciprocal nontorsion unit with $P(x)=0\bmod p$. Write $d=\deg P$, $H=\ln M(P)$ and $X=S-mH$. We have $X>0$ and $d\ell\ll s^{1/3}X$. Simultaneously for every $R$ with $`S_m(R)\le(\ln p)/2`$,

~~~math
 \boxed{\begin{aligned}
 \ln |E_R|&=\tfrac12 S_m(R)+O(X/\ell),
 \\ D_R&\ge nH+\tfrac d2\ln R+
                  \left(\tfrac12-O(1/\ell)\right)X .
 \end{aligned}}                                                       \tag{1}
~~~

The hypotheses hold as soon as $`D_R\le c\ln p`$ for a sufficiently small absolute $c>0$. In particular there is no lower threshold on $\ln R$. The last term is positive and at least a constant times $d\ell s^{-1/3}$. The earlier [pointwise cutoff](a-degree-cutoff-from-one-missing-short-sum.md#an-explicit-finite-cutoff-and-a-lower-bound-for-the-exponent) still gives explicit constants at a specified threshold for larger alphabets.

## The estimates used at the two widths

For $v=n,m$ use the lattice of integer relations at $x$ on positions zero through $v-1$. Write $`M_v`$ for the greatest-rank minimizer of log covolume plus $\ln\sqrt2$ times codimension within that kernel, with codimension measured in $\mathbb R^v$. Put $`k_v=v-\mathrm{rank}\,M_v`$, and let $`G_v`$ be the primitive gcd with positive leading coefficient of its rows viewed as polynomials. Use

~~~math
         Y_v=S_v(1)-v\ln M(G_v),\qquad s_v=S_v(1)/v .
~~~

We record the width dependence of the earlier arguments. Since $`S_n(1)\le S\le 2 S_n(1)`$, we have $`s\le s_n\le 2s`$. The [order bound (10)](../2026-12-23/a-common-lift-through-the-saturation-width-from-two-ordinary-strides.md#consequences-for-order-short-relations-and-substitutions) at $n$ gives order at least $m$ for small $s$.

At both widths the [one algebraic reading argument (4)–(6)](../2026-12-23/the-original-prime-size-and-the-same-minimizing-partitions.md#one-algebraic-reading-at-a-given-multiplier) applies. Here are the details of extending its prime range at $m$. We have $(\ln 2)/3\le(\ln p)/v\le\ln 2$ for large $n$. Thus the initial cost $`\le48v s_v`$ excludes full rank and gives $`k_v\ll vs_v`$. In the [choice of the polynomial](../2026-12-23/the-original-prime-size-and-the-same-minimizing-partitions.md#choosing-the-polynomial-before-counting-fibers) the weighted starting cost $`O(vs_v\ln(1/s_v))`$ is below $`\ln p-(1+(\ln p)/v)k_v`$ by at least $v(\ln2)/6$ for small $s$. The chosen price therefore exceeds $\ln\sqrt2$ by at least $`v(\ln2)/(6k_v)`$. The shift sum takes at most $`k_v`$ steps at cost at most $(\ln p)/v$ per step, leaving the total strictly below $\ln p$. These estimates give the same marked irreducible factor $`P_v`$ of $`G_v`$ throughout the price range up to that choice, in the sense that the minimizing lattices consist of multiples of $`P_v`$. The cycle exclusion uses only order at least $v$. The [bound on the fibers](../2026-12-23/the-original-prime-size-and-the-same-minimizing-partitions.md#small-fibers-well-before-saturation) uses the lower bound on the price just checked. Finally the margin at saturation is $`O(k_v)`$ since $(\ln p)/v$ is bounded above.

Consequently the same optimizer $`M_v`$ works for evaluation at a root of $`P_v`$ and the binary log count there differs by $`O(v\exp(-c_1 v/k_v))=o(k_v)`$ as $s\to0$. The [gcd and degree estimates (5)–(7)](../2026-12-23/a-common-lift-through-the-saturation-width-from-two-ordinary-strides.md#choosing-the-recurrence-and-bounding-its-degree) now give, at both widths,

~~~math
   0\lt Y_v,\qquad k_v\ell\ll Y_v,\qquad
   (\deg P_v)\ell\ll s^{1/3}Y_v .
~~~

Indeed after the binary comparison those estimates use only the algebraic bounds, the order condition and reduction. Each $`P_v`$ is reciprocal. Take $`P=P_m`$. Since Mahler measure is multiplicative, $`Y_m\le X`$. Also $`G_m`$ divides $`G_n`$ by [shift inclusion](../2026-12-23/a-submodular-formula-for-all-alphabets.md#exact-submodularity-and-shift-inclusion) for the Euclidean optimum. Explicitly, intersect $`M_m`$ with $`M_n`$ padded by zeros and use their sum as a trial in width $m$. Submodularity of log covolume and optimality force the sum to be optimal, so it lies in $`M_m`$ by maximality and saturation inside the kernel. The binary log support modulo $`G_m`$ at width $n$ is at most $`n\ln M(G_m)+O(Y_m)`$ by the cited (7), and dominates $`S_n(1)`$ by reduction. This proves $`Y_n\ll Y_m`$.

For every kernel containing $`M_v`$, the [common metric formula (1)](../2026-12-23/one-metric-for-all-alphabets-and-all-images.md#a-minimum-of-affine-functions) therefore has error $`O(k_v+s^{1/48}Y_v)=O(X/\ell)`$. Its slopes in $\ln R$ lie between zero and $`k_v`$. In particular changing the alphabet bound by a bounded factor costs $O(X/\ell)$ in log count. Write $`S_m^P(R)`$ for the log count at width $m$ modulo $P$. The comparison at saturation just justified gives

~~~math
         S_m(R)=\min(\ln p,S_m^P(R))+O(X/\ell).
~~~

As $X\le S$ the error is small compared with $\ln p$. If $`S_m(R)\le(\ln p)/2`$ the minimum is the second term. All lattices in the metric formula for $P$ have codimension at least $d$, since they lie in the kernel modulo $P$. Comparing the minimum of the affine functions at $R$ and at one gives

~~~math
             S_m(R)\ge S+d\ln R-O(X/\ell).                          \tag{2}
~~~

## Reading the centered word

Take $f$ with exponents $-n,\ldots,n-1$ and digits in $[0,R]$. Both

~~~math
       f(x)-f(x^{-1}),\qquad xf(x)-x^{-1}f(x^{-1})
~~~

belong to $`E_R-E_R`$ by pairing opposite positions. They determine $f(x)$ since $x\ne x^{-1}$. The kernel defining $`E_R`$ contains $`M_n`$, because its rows vanish at both $x$ and $x^{-1}$ by divisibility by $`P_n`$. As $`E_R-E_R`$ is a translate of $`E_{2R}`$, the alphabet comparison at width $n$ gives

~~~math
        S_m(R)\le 2\ln|E_R-E_R|\le 2\ln|E_R|+O(X/\ell).             \tag{3}
~~~

This did not require a restriction on $R$. Also $`S_n(1)\le2\ln|E_R|`$ by [the two adjacent evaluations](one-short-nonzero-sum-of-forward-and-reverse-powers.md#two-adjacent-evaluations-give-the-forward-implication), so $`S\le4D_R`$. Thus $`D_R\le c\ln p`$ first forces small $s$ and then by (3) forces $`S_m(R)\le(\ln p)/2`$. Combining (2) and (3) proves the lower bounds in (1).

For the reverse count, take $`a,b\in E_R`$ represented by the antisymmetric Laurent polynomials $A,B$ with coefficients bounded by $R$ and exponents in $[-n,n]$. Put

~~~math
             W(T)=A(T)+(T-T^{-1})B(T).
~~~

Then $W(x)$ and $W(x^{-1})$ recover $a,b$ by subtraction and addition. Both readings are determined by $T^{n+1}W(T)$ modulo $P$ since $P$ vanishes at both residues. This ordinary polynomial has width $m+3$ and coefficients in $[-3R,3R]$.

Removing the three last positions costs only $O(d)$ in log count. To see this let $`L=\|P\|_1\le 2^d e^H`$. At each step partition the current leading coefficient range $[-6R,6R]$ into $O(L)$ integer intervals of diameter at most $\lfloor R/L\rfloor$. Record the interval and split the coefficient into its left endpoint and a remainder. Keep the endpoint as a recorded term and cancel the remainder by subtracting a shifted multiple of the monic $P$. This changes every lower coefficient by at most $R$. The three records have at most $O(L^3)$ possibilities and the surviving coefficients have modulus at most $6R$. Consequently

~~~math
    2\ln|E_R|\le S_m^P(12R)+O(d)
                   \le S_m(R)+O(X/\ell),
~~~

using the bounded alphabet change at $P$ and then the comparison at $R$. This finishes (1).

## A consequence with coefficients zero and plus or minus one

Uniformly over the stated primes and multipliers,

~~~math
 \boxed{\displaystyle
     D_1\ge (9/4-o(1))n
                  \left(\frac{\ln\ln n}{\ln n}\right)^3.}
~~~

Indeed any sequence violating the bound by a fixed amount in the leading coefficient has $`D_1=o(n)`$. Then (1) gives $`D_1\ge nH`$ eventually. Hence $H\to0$, and $d\to\infty$ by finiteness in bounded degree and measure. Now $d\le 2n$ and the [degree estimate (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution) gives the result by eventual monotonicity. The same estimate holds with the extra condition that the signed digits sum to zero. In fact a largest class of ordinary binary words grouped by their digit sum represents at least $`|E_1|/(n+1)`$ distinct readings, by taking one representative per value before grouping. Adjacent distinct readings in this class give the balanced difference, at a loss of at most $\ln(n+1)$ in the exponent.

The estimate still permits $`D_1/n`$ to approach zero. A positive uniform lower bound for that ratio is open.
