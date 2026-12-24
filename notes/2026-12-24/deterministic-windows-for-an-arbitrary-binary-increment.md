# Deterministic windows for an arbitrary binary increment

## A formula in ordinary subset counts

Take an $n$-bit prime $p$ and a multiplier $x\ne2$ of order at least $n$ modulo $p$. Read an integer's binary digits at $x$ modulo $p$, starting with the units bit at $x^0$, and denote the result by $`F_x`$. For $`0\le s<2^n`$ fixed and $B$ uniform on $[0,2^n)$, include the overflow bit in $`F_x(B+s)`$ and use

~~~math
 A(s)=-\ln\max_z\Pr(F_x(B+s)-F_x(B)=z),\qquad
 S(I)=\ln\left|\sum_{i\in I}\{0,x^i\}\right|.
~~~

Let $E$ consist of the sites $a$ with $`s_a\ne s_{a-1}`$, where $`s_i`$ are the digits of $s$ and $`s_{-1}=0`$. For a positive integer $L$ put

~~~math
        C_L(E)=(E+[0,L))\cap[0,n).
~~~

All intervals of sites use integers only.

**Theorem.** With absolute constants, uniformly over the string $s$,

~~~math
 \boxed{\displaystyle
 A(s)\asymp \min_{\ell}
 \left[
 S\left(\bigcup_{a\in E}[a,a+\ell_a)\right)
       +\sum_{\substack{a\in E\\\ell_a\lt n-a}}2^{-\ell_a}
 \right].}                                                       \tag{1}
~~~

The lengths $`\ell_a`$ can be any integers from $1$ through $n-a$. In particular the transitions can have irregular spacings, and the lengths need not be the same. We give a single choice attaining this estimate up to constants from the relation lattice on $E$ alone.

There is also a lower bound with leading constant one. Write $h(n)$ for the least positive log Mahler measure of an algebraic unit of degree at most $n$, and $`W_n=(\ln\ln n/\ln n)^3`$. If $h(n)\to0$, uniformly in the prime, multiplier and shift,

~~~math
           A(s)\ge (1-o(1))h(n)\,
                    |C_{\lceil\log_2(1/h(n))\rceil}(E)|.           \tag{2}
~~~

Unconditionally,

~~~math
 \boxed{\displaystyle
           A(s)\ge (9/4-o(1))W_n\,
                    |C_{\lceil\log_2(1/W_n)\rceil}(E)|.}           \tag{3}
~~~

For example, if the marks are separated by at least $`3\log_2\ln n`$ and the final mark leaves at least this many sites, then

~~~math
       A(s)\ge \left(\frac{27}{4\ln2}-o(1)\right)
                       |E|\frac{(\ln\ln n)^4}{(\ln n)^3}.
~~~

We can use the [stride argument](one-sparse-integer-increment-in-the-original-prime-cycle.md#why-the-logarithmic-factor-survives-a-drop-of-degree) to reduce the degree parameter in (2) and (3). Choose any subset $T\subseteq E$ containing a fixed positive fraction of the marks and at least two sites. Put

~~~math
 q=\gcd\{|a-b|:a,b\in T\},\qquad
 k=1+\frac{\max T-\min T}{q}.
~~~

For $k\to\infty$ one may replace $h(n)$ by $h(k)$ throughout (2) when $h(k)\to0$, and $`W_n`$ by $`W_k`$ throughout (3). Both estimates still count the windows of **all** the marks, even if only the chosen fraction lies on the progression. The stride $q$ is unrestricted. A fixed positive rate per mark is open.

## Costs and active sites

Use the [carry comparison (1)–(2)](the-largest-atom-of-a-binary-carry-sum.md#a-comparison-with-independently-sampled-positions). It gives $A(s)\asymp\mathbb E S(J)$ for a set $J$ formed by independent inclusion with probabilities $`p_i`$, zero before the first mark and satisfying

~~~math
                    2^{-j}/4\le p_{a+j}\le2^{-j}/2                 \tag{4}
~~~

from each mark $a$ up to but excluding the next mark. Indeed the increment up to a constant is the sum of outgoing carries weighted by $(x-2)x^i$.

For any lengths in (1), the sites of $J$ outside the windows contribute at most $\ln2$ per site. Their expected number is at most the sum in (1) by a geometric tail starting at each mark. This proves the upper bound. We now prove the reverse.

For a list in an abelian group and a site set $I$ write $`\Lambda_I`$ for the lattice of integer relations on the indicated sublist. Use

~~~math
       B_t(I)=\min_{M\subseteq\Lambda_I}
                  \big(\ln\det M+t(|I|-\mathrm{rank}\,M)\big),
         \qquad u=\ln\sqrt2,\qquad f(I)=B_u(I).
~~~

Here $\det$ is Euclidean covolume and the zero lattice has covolume one. Use the greatest-rank minimizing lattice $`M_t(I)`$. By the [binary comparison](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) we have $S(I)\le2f(I)\le96S(I)$ with $S$ the log binary support on this list.

We recall the [minimizer comparisons](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans). The chosen lattices are nested under enlarging the list and increasing the threshold. For fixed $t$, the cost is increasing and submodular. For submodularity use the sum and intersection of the two optimizing lattices as trials. Their ranks add to the sum of the original ranks, and their determinant product is at most the original product by projecting off the intersection and using the volume inequality for two spans. The common span is rational and the lattices are saturated inside their respective kernels. For monotonicity intersect with a coordinate hyperplane, which loses at most one in rank and cannot increase the determinant since a nonzero coordinate image has index at least one in $\mathbb Z$.

Call a site active if some row of $`M_t(I)`$ uses it. Write $`k_t^+(I)`$ for the number of active sites minus the rank, and $`D_t(I)=\ln\det M_t(I)`$.

## A relative bound on the active codimension

Suppose $C\subseteq I$, $`0<s\le t<1/4`$ and every site of $C$ is active at price $s$ on $C$. Then

~~~math
 \boxed{\displaystyle
        k_t^+(I)\le k_s^+(C)+
                \frac{2(D_t(I)-D_s(C))}{\ln(1/(2t))}.}              \tag{5}
~~~

Write $`M=M_t(I)`$, $`N=M_s(C)`$ and $R$ for the active sites of $M$ outside $C$. Let $P$ be the lattice obtained by restricting $M$ to $R$. The kernel of this restriction is a lattice $L$ on $C$ containing $N$. Optimality of $N$ gives $\ln\det L\ge\ln\det N$. The restriction is contractive on the orthogonal quotient by $L$, so

~~~math
                    \ln\det P\le D_t(I)-D_s(C).
~~~

Every coordinate vector on $R$ has squared distance at most $2t$ from the span of $P$. Indeed the same holds before restriction by the [active coordinate estimate (4)](../2026-12-18/retaining-the-lattice-cost-on-a-random-mask-of-the-ordinary-powers.md#what-deleting-one-coordinate-costs). Project the integer coordinate lattice of $R$ off the span of $P$. Its determinant is the reciprocal of that of the saturation of $P$, by completing a basis. Hadamard on a maximal independent collection of projected coordinate vectors gives

~~~math
                (\det P)^{-1}\le (2t)^{(|R|-\mathrm{rank}\,P)/2}.
~~~

Since $`\mathrm{rank}\,M=\mathrm{rank}\,P+\mathrm{rank}\,L`$, this proves (5).

## Simultaneous thinning at different probabilities

The following bound holds for any finite list. Take a sufficiently large absolute dyadic integer $D$ and nested sets $`F_b\supseteq F_{2b}`$ indexed by $b=D,2D,4D,\ldots$, eventually empty. Suppose each $`F_b`$ is fully active on itself at price $2^{-b}$. There is an absolute $\delta>0$ such that sampling independently on $`F_b\setminus F_{2b}`$ at probability $e^{-\delta b}$, with output $Y$, satisfies

~~~math
                          \mathbb E f(Y)\ge f(F_D)/2.                \tag{6}
~~~

Set $`k_b=k_{2^{-b}}^+(F_b)`$, $`D_b=D_{2^{-b}}(F_b)`$, and $`M_b=f(F_b)-f(F_{2b})`$. By (5),

~~~math
       (k_b-k_{2b})_+\ll (D_b-D_{2b})/b,\qquad
                    \sum_b b k_b\ll f(F_D).                        \tag{7}
~~~

Indeed $`D_b\ge D_{2b}`$ by the determinant comparison above and $`D_D\le f(F_D)`$. The second estimate follows by summing the positive increments with geometric weights. This is why charging the full cost separately at each scale is unnecessary.

Fix $b$, put $`C=F_{2b}`$, and keep $C$ throughout the following estimate. For $`C\subseteq I\subseteq F_b`$ and $2^{-b}\le t\le 2^{-b/2}$, (5) gives

~~~math
              k_t^+(I)\ll k_{2b}+M_b/b=:K_b .                        \tag{8}
~~~

Indeed $`D_t(I)\le f(F_b)`$ and $`D_{2b}\ge f(C)-u k_{2b}`$ by testing its optimizer at $u$.

Here is the short deletion argument. For $v$ sufficiently small let $`d_i(v)=B_v(I)-B_v(I\setminus\{i\})`$. Then

~~~math
          \sum_{i\in I}d_i(v)\le C_1 k_{v/2}^+(I)
                    +4\big(B_v(I)-B_{v/4}(I)\big)
~~~

for an absolute $`C_1`$. In fact, on sites active at $v/2$, [the coordinate deletion bound (5)](../2026-12-18/retaining-the-lattice-cost-on-a-random-mask-of-the-ordinary-powers.md#what-deleting-one-coordinate-costs) bounds the loss by an absolute multiple of the squared distance of the coordinate vector from the minimizing span at $v/2$. Their sum of squared distances is $`k_{v/2}^+(I)`$ by the trace. On inactive sites use $`d_i(v)\le v`$. They stay inactive at all prices from $v/4$ to $v/2$, so the right derivative of $`B_t(I)`$ on that interval is at least their number.

Let $`I_z`$ consist of $C$ and a sample of $`F_b\setminus C`$ at probability $e^{-z}$. For $`v_j=2^{-b/2-2j}`$, $0\le j\le b/4$, put $`G_j(z)=\mathbb E B_{v_j}(I_z)`$. Differentiating the finite expectation by deletion at rate one and using (8) yields for $`j<b/4`$

~~~math
                G_j'\ge -4 G_j+4G_{j+1}-C_0 K_b ,
~~~

with an absolute constant $`C_0`$. Every $`G_j(0)`$ is at least $`B_{2^{-b}}(F_b)`$. Adding $`C_0 K_b z`$ to every $`G_j`$, then iterating the integrating factor $e^{4z}$ with the last function bounded below by zero, gives

~~~math
   \mathbb E f(I_z)
       \ge G_0(z)\ge B_{2^{-b}}(F_b)
                  \Pr(\mathrm{Pois}(4z)\lt b/4)-C_0 K_b z .
~~~

For $z=\delta b$ with $\delta\le1/64$, the Poisson tail is at most $e^{-c b}$ with absolute $c>0$ by the exponential moment bound. Thus

~~~math
         f(F_b)-\mathbb E f(I_{\delta b})
           \le u k_b+e^{-c b}f(F_D)+O(\delta b K_b).
~~~

Now sum. In building $Y$ from larger $b$ to smaller $b$, the actual previously sampled set is contained in $C$. By submodularity the expected gain on the new sites is at least $`\mathbb E f(I_{\delta b})-f(C)`$. Therefore

~~~math
 f(F_D)-\mathbb E f(Y)\ll
                  (D^{-1}+e^{-cD}+\delta) f(F_D)
~~~

by (7), (8) and $`\sum_b M_b=f(F_D)`$. First choose $\delta$ sufficiently small, then $D$ sufficiently large. This proves (6).

## Choosing the windows on the marks alone

Suppose $E\ne\varnothing$. Denote by $`U_t`$ the active sites of $`M_t(E)`$. Define

~~~math
       l_a=1+\max\big(\{0\}\cup\{j\ge1:a\in U_{2^{-j}}\}\big),
          \qquad W=\bigcup_{a\in E}[a,a+l_a).
~~~

These lengths are $`O(\ln(2|E|))`$. Indeed every nonzero sublattice of the kernel has determinant at least $\sqrt2$, since determinant one would give a coordinate sublattice by the integral minor formula, whereas the list entries are nonzero. Compare with the zero trial when $`t|E|<\ln\sqrt2`$.

The windows in (1) will have lengths $`\ell_a=\min(l_a,n-a)`$. Their penalty is at most

~~~math
   \sum_{j\ge1}2^{-j}|E\setminus U_{2^{-j}}|
               \le 2 B_{1/2}(E)\ll f(E).
~~~

For the first inequality each $a$ is inactive at $`2^{-l_a}`$. For the second integrate the codimension over each interval $[2^{-j-1},2^{-j}]$. Concavity in the price gives the final comparison. Also $f(E)\ll\mathbb E S(J)$ since every mark is sampled at probability at least $1/4$ by (4). For example, a uniform partition of $E$ into four colors by independent assignments has a color class stochastically dominated by $J$, and the sum of log supports of the four classes is at least $S(E)$.

We may extend the powers past $n$ temporarily. Put $`W'=\bigcup_{a\in E}[a,a+\lceil l_a/D\rceil)`$. Increase the absolute dyadic $D$ of (6) further if needed. We claim

~~~math
                        f(W)\le D f(W').                             \tag{9}
~~~

More generally extending any family of integer intervals by multiplying all lengths by $D$ at their original left endpoints increases the cost of the union by at most a factor $D$. Process intervals by nonincreasing original length. When adding one of length $l$, every translate of the previous original union by $jl$, $`0\le j<D`$, is contained in the previous extended union. By submodularity and translation invariance, each of the $D$ copies in the extension of the new interval adds at most the marginal cost of that original interval. Summation proves (9).

For the part beyond the initial mark in each shortened window use the sets

~~~math
                 F_b=\bigcup_{j\ge1:\,Dj\ge b}
                               (U_{2^{-Dj}}+j),\qquad b=D,2D,\ldots .
~~~

These are nested, $`W'=E\cup F_D`$, and every site of $`F_b`$ is active at price $2^{-b}$ there. Indeed an optimizer restricted to its active sites is still minimizing and uses all of them. Translate that sublist and use nesting in the coordinate set and price.

For $`i\in F_b\setminus F_{2b}`$ with $`i<n`$, some $a\in E$ satisfies $i=a+j$ with $`Dj<2b`$. A more recent mark can only improve the bound $`p_i\ge2^{-j}/4`$. Hence $`p_i\ge e^{-\delta b}`$ on taking $D$ sufficiently large. The sample of (6) on the sites below $n$ is therefore stochastically dominated by $J$. Sites beyond the end can contribute at most $`O(\ln(2|E|))`$ in total by the length bound. This is $O(S(E))$ since zero and all singleton readings on $E$ are distinct. Thus (6) gives

~~~math
          f(F_D)\ll\mathbb E S(J)+S(E)\ll\mathbb E S(J).
~~~

Subadditivity and (9) now give $S(W)\ll A(s)$. Clipping can only lower the log count. Together with the penalty bound this proves (1). When $E$ is empty all terms are zero.

## The lower bound on the union of windows

More generally let $`0<v\le h(n)`$ tend to zero, set $`R=\log_2(1/v)`$ and $L=\lceil R\rceil$. We prove

~~~math
                  A(s)\ge(1-o(1))v |C_L(E)| .                        \tag{10}
~~~

It suffices to consider nonempty $E$ and $`A(s)\le v|C_L(E)|`$. Then $`S(E)/|E|\ll vL=o(1)`$ by the comparison above. Use [the single-mask lift](../2026-12-19/a-common-lift-from-a-single-sparse-binary-count.md#one-factor-for-every-selection) at $E$. We have a nontorsion unit $\alpha$ of degree at most $n$ reducing to $x$, of log measure $H$ with $v\le H=o(1)$. Indeed the price-nine optimizing lattice on $E$ vanishes at $\alpha$ and has cost $O(S(E))$ by testing the optimizer at $u$. Thus its rank is $`(1-o(1))|E|`$ and its log determinant is $O(S(E))$. Its log determinant is at least its rank times $H$ by the integral echelon argument in that proof.

Use $l=\lfloor R-\sqrt R\rfloor$, $`I=C_l(E)`$. Then $`|I|\ge (l/L)|C_L(E)|`$ by summing the gaps between consecutive marks, including the terminal gap, truncated at each of the two lengths. By (4), $`p_i\ge2^{-l-1}`$ on $I$, which is much larger than $v$. The [pointwise carry estimate (3)](the-largest-atom-of-a-binary-carry-sum.md#the-forward-estimate) and Fourier inversion therefore give

~~~math
       e^{-A(s)}\le\mathbb E_\chi\exp
                  \left(-v\sum_{i\in I}(1-\Re\chi(x^i))\right).
~~~

Here the nonzero factor $x-2$ was absorbed into the character. Replace $e^{v\cos\theta}$ by $1+v\cos\theta$ at a cost of $\exp(O(v^2))$ per site. Writing $`Z_I^z(t)`$ for the signed zero sums on $I$ at $z$ weighted by $t$ per occupied site gives

~~~math
      -A(s)\le -v|I|+O(v^2|I|)+\ln Z_I^x(v/2).
~~~

The [signed-series transfer (3)](../2026-12-19/sparse-signed-counts-and-distinct-binary-sums-on-every-mask.md#transferring-the-signed-series) at parameter $v/(1+v)$ lets us replace $x$ by $\alpha$ with error $`O(v^3|I|)`$. By the [pressure bound for arbitrary gaps](../2026-12-19/sparse-signed-counts-and-distinct-binary-sums-on-every-mask.md#arbitrary-gaps-between-the-selected-positions),

~~~math
       \ln Z_I^\alpha(v/2)\le |I|\,P_\alpha(v)
           \le |I|\frac vH P_\alpha(H)=o(v|I|).
~~~

Here $`P_\alpha`$ is the limiting log exponential moment per site of the sum of the cosines. The second inequality is convexity from zero and the last equality is the [full limiting estimate (1)](../2026-12-19/the-full-limiting-pressure-for-arbitrary-contracting-conjugates.md#statement). This proves (10).

Taking $v=h(n)$ proves (2) in its stated regime. The [degree bound (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution) and finiteness at bounded degree and measure permit $`v=(9/4-o(1))W_n`$ unconditionally. Changing $L$ by a bounded amount costs only a $1+O(1/L)$ factor by the truncated gap comparison. This proves (3).

## A progression containing only some marks

In fact for $T,q,k$ as above it suffices for (10) that $v\to0$, $v\le h(k)$ and

~~~math
                      v|C_L(E)|=o(|T|).
~~~

The last condition follows from $vL\to0$ if $`|T|`$ is a fixed positive fraction of $`|E|`$. Assume again $`A(s)\le v|C_L(E)|`$. This gives $`S(E)\ll v|C_L(E)|=o(|T|)`$. In the proof of (10) we still obtain the common lift $\alpha$ with $H=o(1)$. The only step needing a lower bound on $H$ is the pressure comparison.

The optimizer $`M_9(T)`$ lies in $`M_9(E)`$ by nesting. Its codimension is at most $`B_9(T)/9\ll S(E)`$, so its rank $r$ is positive. Every row vanishes at $\alpha$. Factoring out $\alpha^{\min T}$ and removing the common stride gives $r$ independent polynomials of degree below $k$ vanishing at $\alpha^q$. Thus

~~~math
             [\mathbb Q(\alpha^q):\mathbb Q]\le k-r.
~~~

The relative norm $u$ of $\alpha$ down to $\mathbb Q(\alpha^q)$ is a unit, and if $e=[\mathbb Q(\alpha):\mathbb Q(\alpha^q)]$ then $u^q=(\alpha^q)^e$. In particular $u$ is nontorsion, so $k-r$ is at least two. Its log measure is at most $H$. Indeed over each embedding of the smaller field, the positive part of the log absolute value of the norm is at most the sum of the positive parts over its extensions. Summing over the smaller field counts each conjugate of $u$ at least once. Consequently

~~~math
                   H\ge\ln M(u)\ge h(k-r)\ge h(k)\ge v .
~~~

This bound has no loss in $q$. The same pressure estimate on $`C_l(E)`$ proves (10) for these parameters. Taking $v=h(k)$ or $`v=(9/4-o(1))W_k`$ gives the two claimed refinements.
