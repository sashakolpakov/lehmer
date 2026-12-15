# How small a degree tail can look on the closed unit disk

Write $F(z)=\sum_d c_d z^{d^2}$ for the determinant degree series. Each $c_d$ is a finite sum of $R(P)^{-d^2}$ over the admissible polynomials of degree $d$, where $R(P)=\Delta_{d^2}(P)/\Delta_{d^2-1}(P)$. The coefficients are nonnegative, and the series and its derivatives converge on the closed unit disk. A radius greater than one gives a uniform determinant margin. The following stopping rule and example locate the precision required of derivative estimates. [Full coefficient definition and radius formula](a-finite-degree-cutoff-from-one-arc-of-the-determinant-series.md#what-the-coefficients-actually-measure)

## A cutoff from sampled derivatives

Let $1\le k_1<k_2<\cdots$ be integer orders with $k_{i+1}\le Bk_i$. Suppose specified $A,C\ge1$ satisfy $F^{(k_i)}(1)/k_i!\le AC^{k_i}$ for every $i$. Then

~~~math
                 c_d\le A\,2^{-d^2/(2BC)}\qquad(d^2\ge2Ck_1).           \tag{1}
~~~

Indeed, put $m=d^2$ and take the last sampled $k\le m/(2C)$. Then $k>m/(2BC)$. Positivity and $\binom mk\ge(m/k)^k$ give $c_d\le A(Ck/m)^k\le A2^{-k}$. Every polynomial with $R(P)\le s$, for $1<s<2^{1/(2BC)}$, therefore has

~~~math
          d^2\le\max\left(2Ck_1,\frac{\log A}{(\log2)/(2BC)-\log s}\right).
~~~

This uses ordinary derivatives at one on a prescribed sequence of orders. The [dyadic stopping rule for power moments](a-degree-cutoff-from-dyadic-moments-of-the-determinant-series.md) instead uses the powers $d^{2k}$ and expresses its hypothesis through doubling ratios.

## Any unbounded loss can hide an infinite tail

Fix any finite degree prefix through $N$, any $\varepsilon>0$, and any nondecreasing positive sequence $L_k\to\infty$. There is a series $U$ supported on even degrees $d_j>N$, with coefficients consisting of one positive rational ratio at each chosen degree, such that

~~~math
 U(z)=\sum_{j\ge1}(1+1/j)^{-d_j^2}z^{d_j^2},\qquad
 \sup_{|z|\le1}|U^{(k)}(z)|\le\varepsilon\, k! L_k^k
                  \quad\text{for every }k\ge0.                           \tag{2}
~~~

The unit circle is its natural boundary. For example take $`L_k=1+\log^* (k+2)`$, where $`\log^* t`$ counts the natural logarithms needed to reach a number at most one. Thus every derivative on the entire closed disk can satisfy (2) with an arbitrarily slowly growing loss. By comparison a bounded $L_k$ in (2) would give radius greater than one by (1).

To construct the series, set $H_j=\sup_{k\ge0}(2j/L_k)^k<\infty$, with the zeroth power one. For $|z|\le1$ the Cauchy estimate on the circle of radius $1/(2j)$ about $z$ bounds the $`k`$th derivative of the $`j`$th summand, divided by $k!L_k^k$, by

~~~math
                  H_j\left(\frac{1+1/(2j)}{1+1/j}\right)^{d_j^2}.
~~~

Choose the degrees successively, each a multiple of $2j!$ and large enough that this is at most $\varepsilon 2^{-j}$. Summing proves (2), including uniform convergence of every derivative. The coefficient root test gives radius one because $(1+1/j)^{-1}\to1$. If the series were analytic across one, the Taylor series there would converge at some $1+u$ with $u>0$. By nonnegativity, expanding $(1+u)^{d_j^2}$ and summing in either order would then give $U(1+u)<\infty$. At each root of unity $\zeta$, the tail satisfies $U(\zeta z)=U(z)$ after omitting finitely many summands on both sides since $j!$ is eventually divisible by the order of $\zeta$. Analytic continuation at $\zeta$ would consequently give it at one. The roots of unity are dense on the circle.

One can add $U$ to the exact determinant coefficients through any specified $N$, followed for example by the known [plastic-family tail of radius greater than one](a-finite-degree-cutoff-from-one-arc-of-the-determinant-series.md#a-family-with-an-actual-last-degree). The two resulting series, with and without $U$, then have the same exact prefix, and (2) bounds the difference of every derivative. The inserted rational ratios are formal. Their construction establishes an obstruction to deducing a cutoff from the derivative estimates alone. Realizing those ratios by actual Gram determinants would require a separate arithmetic argument.

## Sharpness of the allowed sampling gaps

If $\sup_i k_{i+1}/k_i=\infty$, an example of the form (2) can even satisfy $\sup_{|z|\le1}|U^{(k_i)}(z)|/k_i!\le\varepsilon$ at every sampled order. At step $j$, choose a sufficiently late gap $(a,b)=(k_i,k_{i+1})$ with $b/a$ sufficiently large. Choose a multiple $d_j$ of $2j!$ with $b/3\le m=d_j^2\le b/2$ and $d_j>d_{j-1}$ beyond the prefix (at the first step require only $d_1>N$). For $k\ge b$ the derivative of this monomial vanishes. For $k\le a<m/2$, its derivative divided by $k!$ has supremum at most

~~~math
                  \exp\big(a\log(em/a)-m\log(1+1/j)\big).
~~~

This follows from $\binom mk\le\binom ma\le(em/a)^a$. The exponent divided by $m$ tends to $-\log(1+1/j)$ as $m/a\to\infty$ at this fixed step. We can make this bound and the Cauchy bound used in (2) both at most $\varepsilon 2^{-j}$. No sampled order lies strictly between $a$ and $b$. Thus bounded multiplicative gaps suffice for (1) and the more widely spaced samples cannot enforce a positive margin for general series of this positive rational form. The missing input for the actual determinant series is a bound such as the hypothesis of (1) derived from the polynomials.

## A finite Taylor sum at arbitrarily sparse orders

For $D\ge23$ let $q_D$ be the minimum Gram ratio over the admissible polynomials of all degrees through $D$, evaluating each at the common index $D^2$. A polynomial stays eligible at all subsequent cutoffs and its ratio decreases with the index. Thus $q_D$ decreases to $q=\exp(2\inf_P\log M(P))$. Use the separate series $G(z)=\sum_{D\ge23}q_D^{-D^2}z^{D^2}$. Its normalized derivative at one and its finite truncation are

~~~math
 A_k=\frac{G^{(k)}(1)}{k!}=\sum_{D\ge23}\binom{D^2}{k}q_D^{-D^2},
 \qquad B_k=\sum_{23\le D\le k}\binom{D^2}{k}q_D^{-D^2}.
~~~

Here $G^{(k)}(1)$ is the derivative from inside the disk. All these sums converge even if $q=1$, since Voutier gives $q_D>\exp(4/\log^3(3D))$. The exact limits, allowing $+\infty$, are

~~~math
       \lim_{k\to\infty}B_k^{1/k}
       =\lim_{k\to\infty}A_k^{1/k}=\frac1{q-1}.                         \tag{3}
~~~

For $q>1$ the upper bound follows by summing $\binom{N}{k}q^{-N}$ over all $N\ge k$, obtaining $q/(q-1)^{k+1}$. For fixed $t>1$ take $D=\lceil\sqrt{tk}\rceil\le k$ eventually. By Stirling's formula this one term of $B_k$ has $`k`$th root tending to $t^t/((t-1)^{t-1}q^t)$. At $q>1$ choose $t=q/(q-1)$. At $q=1$ let $t$ increase without bound. This proves (3). [Common-index minimum and its limit](counting-zeros-of-the-determinant-degree-series.md#one-minimizing-polynomial-per-cutoff-removes-the-choice-of-scales)

One term suffices even without knowing $q$. For $k\ge529$ set $j=\lceil\sqrt k\rceil$, $t_k=\min(\sqrt k,q_j/(q_j-1))$ and $D_k=\lceil\sqrt{k t_k}\rceil$. For $q>1$ the preceding saddle calculation still applies since $t_k\to q/(q-1)$. If $q=1$, then $t_k\to\infty$ and $(D_k^2/k)\log q_{D_k}\le1+o(1)$ by $D_k\ge j$ and $t_k\log q_j\le q_j\log q_j/(q_j-1)$. The elementary inequality $\binom{N}{k}\ge(N/k)^k$ proves divergence of the single term's $`k`$th root. Thus it also has limit (3).

Consequently a **proved** upper bound $0<C<\infty$ for the lower limit of any of these $`k`$th roots, even along an arbitrarily sparse unbounded sequence, gives $M(P)\ge\sqrt{1+1/C}$ in every degree on the admissible lists. No degree search or bound on the first good order is needed for that margin. One observed finite truncation only uses the lists through its cutoff, and a nonincreasing sequence can match any finite prefix before decreasing to a smaller limit. An upper bound for a single measured term has the same limitation.

## An unconditional range through Taylor order ten to the thirty-second

For every $7000\le k\le10^{32}$ one has $B_k\le A_k<1001^k$. For $D\le D_0=10^{19}$ the powered-discriminant bound gives $q_D>e^{1/1000}>1001/1000$. Summing over all integer exponents with this last base bounds the total from these degrees by $1001\cdot1000^k$. [Integer certificate for the degree bound](a-degree-bound-of-ten-to-the-nineteenth-from-powered-discriminants.md)

For $D>D_0$ and $K=10^{32}$ we have

~~~math
 k\log(eD^2/k)\le K\log(eD^2/K)\le\frac{2D^2}{\log^3(3D)} .
~~~

The first expression increases in $k$ up to $D^2$. At $D=D_0$ the second inequality follows from $1+6\log 10<15$ and $2\cdot10^6/46^3>20$. It persists because the logarithmic derivative of $D^2/[\log^3(3D)\log(eD^2/K)]$ with respect to $\log D$ is $2-3/\log(3D)-2/\log(eD^2/K)>0$. Combining $\binom{D^2}{k}\le(eD^2/k)^k$ with the Voutier bound shows that each remaining term is at most $\exp(-2D^2/\log^3(3D))\le e^{-D}$. Their sum is less than one. Finally $(1+1/1000)^{1000}>27/10$ by the first five binomial terms, and $(27/10)^7>1002$. This proves the claimed range. To apply (3) with $C=1001$, the same upper rate would need to hold at unbounded orders.
