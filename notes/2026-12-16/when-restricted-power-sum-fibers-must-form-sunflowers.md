# When restricted power-sum fibers must form sunflowers

Let $p$ be prime, let $n=\lceil\log_2 p\rceil$, and let $x\in\mathbb F_p^\times$ have multiplicative order at least $n$. Write $Y_n$ for the number of ordinary subset sums of the first $n$ powers and $g=(\ln Y_n)/n$. Choose $m\ge h\ge2$ and $k\ge1$. To each $h$-subset $A$ of the positions $0,\ldots,m-1$ assign its vector of $k$ power sums

~~~math
 B_k(A)=\left(\sum_{i\in A} x^{ti}\right)_{1\le t\le k}\in\mathbb F_p^k.
~~~

The following two configurations each imply the lower bound (1).

* For $h\le2k+1$, three distinct sets with the same vector have pairwise intersections that are not all identical.
* For $h\le2k$, call an $h$-set ambiguous if another $h$-set has its vector. Put $j=\lfloor h/2\rfloor$. For every real $\theta$ there is an ambiguous set $A$ for which all the points $i\theta\bmod 1$, $i\in A$, belong to one of the half-open intervals $[a/(2j),(a+1)/(2j))$, $0\le a<2j$. In particular, it suffices that the hypergraph of ambiguous sets cannot be properly colored in $2j$ colors. The vectors of its edges can be different.

At every eligible prime, with an absolute implied constant, either configuration gives

~~~math
 g\gg\min\left\{1,\ \frac{n}{k(m-1)},\ \frac{\ln\ln(4h)}{\ln(2h)}\right\}.                 \tag{1}
~~~

There is also an explicit margin. Under either configuration, $Y_n>e^{n/55}$ whenever

~~~math
 \frac{\ln(2h)}{12}+\frac{3k(m-1)}{160\ln p}\le1.                     \tag{2}
~~~

For example, with four-site sets and the first two readings, three equal readings with different pair intersections certify $Y_n>e^{n/55}$ throughout $m\le 12n$ for $n\ge256$. In that same range, it suffices that the ambiguous quadruples cannot be colored in four colors. For $m=n$, (1) shows that whenever $g$ tends to zero, all fibers form sunflowers simultaneously for $k\le c/g$ and $h\le2k+1$, with a sufficiently small absolute $c>0$. A sunflower here is a family in which each pair of distinct members has the same intersection. The existence of a violating family at all remaining multipliers is open.

The rotation test uses at most $1+jm(m-1)$ values of $\theta$. Indeed each site $i>0$ changes sector only at multiples of $1/(2ji)$, and all colors on $[0,1)$ are right-continuous. One can also test strides without determining any coloring. Fix $L\ge h$. For each $1\le r\le 2j(L-1)+1$, find an ambiguous $h$-set contained in some translate of $r\{0,\ldots,L-1\}$; its other representative can be anywhere in the $m$-site window. Finding such a set at every listed stride also proves (1), and proves $Y_n>e^{n/55}$ under (2). For four-site sets this tests $4L-3$ strides. In particular one can choose $L$ of order $\sqrt n$ within $m=12n$ so that every stride has a progression of the required length in the window.

## Power sums at a reciprocal algebraic number

Let $\alpha$ be a nontorsion algebraic number with a field automorphism $\sigma$ sending $\alpha$ to $\alpha^{-1}$. For each set $A$ let $e_r(A)$ be the $r$th elementary symmetric function of the distinct numbers $\alpha^i$ for $i\in A$, with $e_0=1$. Put $P_A=e_h(A)$. Products on complementary subsets give

~~~math
 e_{h-r}(A)=P_A\sigma(e_r(A)).
~~~

In a fiber of the first $k$ power sums at $\alpha$, Newton's identities fix all $e_r$ for $0\le r\le\min(k,h)$. If $h\le k$ this determines the set. Otherwise, when $h\le2k+1$, each remaining coefficient of $f_A(Z)=\prod_{i\in A}(Z-\alpha^i)$ is a fixed scalar times $P_A$. Consequently $f_A=U+P_A V$ for fixed polynomials $U,V$, obtained by grouping its coefficients at $r\le k$ and $r>k$. Distinct members have distinct $P_A$, since equality of the monic polynomials identifies every exponent. The gcd of any two different members' polynomials is the monic gcd of $U$ and $V$; taking linear combinations in both directions proves this. Thus every pair has the same intersection $C$. After removing $C$, each member has at least $k+1$ sites, since its first $k$ power sums still agree with those of all the other petals. In particular a fiber of size at least two has at most $\lfloor(m-|C|)/(h-|C|)\rfloor$ members.

For $h\le 2k$, both $e_j$ and $e_{h-j}$ are fixed throughout a fiber. Two different products $P_A$ in the displayed identity therefore force $e_j=0$. Write $\theta=\arg(\alpha)/(2\pi)$ in any one complex embedding. If the arguments of all sites of an $h$-set belong to one of the $2j$ sectors above, the arguments of its $j$-fold products, lifted to the real line, lie in an interval of length strictly less than $\pi$. This uses the finite number of sites and the half-open intervals. Rotating this interval into the open right half-plane shows that their sum $e_j$ is nonzero. Every monochromatic set is therefore determined among **all** $h$-sets by its readings. Some sector contains at least $\lceil m/(2j)\rceil$ sites. If $\alpha$ has a positive real conjugate, the same argument in that embedding makes every $h$-set unique for $h\le2k$.

The nonvanishing argument also works after any rotation of the sectors. Set $Q=2j(L-1)+1$. Dividing the circle into $Q$ equal intervals and placing $0,\theta,\ldots,Q\theta$ in them gives a stride $1\le r\le Q$ with $\|r\theta\|\le 1/Q$, where $\|\cdot\|$ denotes distance to the nearest integer. Every progression of length $L$ at that stride fits inside a rotated arc of length in turns at most $(L-1)/Q<1/(2j)$. Thus all its $h$-sets have globally unique readings. This proves the finite stride test after lifting.

## Lifting the prescribed readings

At sufficiently small $g$ and all sufficiently large eligible primes, the observed-atom inverse theorem supplies a nontorsion reciprocal algebraic unit $\alpha$ reducing to $x$, with degree $d\ll ng/\ln(1/g)$ and $H=\ln M(\alpha)\ll g$. Indeed, the negative logarithm of the largest binary atom is at most $ng$. The inverse theorem gives these bounds in terms of that smaller exponent. Its cyclotomic case costs $\gg n$ at the assumed order, and Smyth's bound excludes nonreciprocal factors for sufficiently small $g$. Reciprocity supplies the automorphism used above. [Observed-atom inverse, degree bound and cyclotomic case](../../research/lehmer-mahler-measure/binary-growth-from-the-order-or-a-moving-rational-return.md#lifting-with-the-observed-atom) · [Smyth's nonreciprocal bound](https://doi.org/10.1112/blms/3.2.169)

Equality of any pair of prescribed readings at $x$ gives an integer polynomial relation of degree at most $k(m-1)$ and coefficient one-norm at most $2h$. If it fails at $\alpha$, its nonzero integral norm is divisible by $p$, since reduction at the mark kills it. The product over embeddings bounds the logarithm of its absolute norm by $d\ln(2h)+k(m-1)H$. If all such relations lift, the preceding pencil and sector arguments apply to every finite fiber under consideration. Thus either violation forces

~~~math
 1\ll \frac{g\ln(2h)}{\ln(1/g)}+\frac{k(m-1)g}{n}.
~~~

If the second term is bounded below, this gives the middle term of (1). If the first is bounded below, the increasing function $u/\ln(1/u)$ on $(0,1)$ gives $g\gg\ln\ln(4h)/\ln(2h)$, by substitution. Adjust the absolute constant for bounded $p$ or $g$ bounded below. For (2), supposing $g\le 1/55$ forces $n\ge256$ and yields $d\le(\ln p)/12$ and $H<3/160$. The norm bound is then strictly smaller than $\ln p$, contradicting either violation. The numerical example uses $\ln p/n>11/16$ for $n\ge256$. [Explicit inverse and norm bounds](../2026-12-15/erasing-binary-positions-to-separate-the-two-halves-of-an-ordinary-sum.md#positive-ordinary-growth-from-a-relation-beyond-the-word)
