# Full Mahler growth at every prime below the logarithmic support threshold

Let $p$ be a sufficiently large prime, $n=\lceil\log_2 p\rceil$ and $x\in\mathbb F_p^\times$ of order at least $n$. For independent fair bits $B_i$ put
~~~math
       W_j=\sum_{i=0}^{j-1}B_i x^i,\qquad
       Y_j=|\mathop{\rm supp} W_j|,\qquad
       v=-\frac1n\ln\Pr(W_n=W'_n),
~~~
where the prime on $W'_n$ means an independent copy. Write $Y_{j,k}$ for the support size on the subsets of cardinality $k$.

**Theorem.** Fix $0<c<1/4$. If $v\ln n\le c$, there is a single nontorsion algebraic unit $\alpha$ reducing to $x$ with degree $D$ and log Mahler measure $H$ satisfying
~~~math
       H\le v,\qquad D\ll_c\frac{n}{\ln n\ln\ln n}.
                                                                    \tag{1}
~~~
In particular the hypothesis follows from $Y_n\le\exp(cn/\ln n)$. The following assertions hold for this same unit.

* At the unit, the number of ordinary binary sums at **every** width $j\ge1$ is at least $e^{jH}$ and its limiting log growth per site is exactly $H$.
* At the prime, for every fixed $0<\epsilon<1$ and $A>0$, every equality between digit sums with digits in $[0,n^A]\cap\mathbb Z$ is exactly an equality at $\alpha$ through all widths $j\le(1-\epsilon)\ln p/H$, once $p$ is sufficiently large in terms of $c,\epsilon,A$. In this range
~~~math
       \ln Y_j\ge jH,\qquad
       \ln Y_{j,k}\ge jH-O_c(D+\ln(2j))
              \quad\text{for } |2k/j-1|\le\rho_c                       \tag{2}
~~~
for some $\rho_c>0$.
* Uniformly in $j\ge1$ we have
~~~math
            \ln Y_j=\min(jH,\ln p)+O_c(D\ln n).                         \tag{3}
~~~
The same two-sided estimate holds for $\ln Y_{j,k}$ at all the proportions in (2). The error in (3) is $o(n)$, so it is useful near the transition to nearly full support. For shorter words (2) gives the exact lower coefficient one.

Thus, writing $h_m$ for the least log measure of a nontorsion unit of degree at most $m$, there is $C_c>0$ such that at **every** sufficiently large eligible prime,
~~~math
        \frac{\ln Y_n}{n}\ge
                \min\left(\frac{c}{\ln n},
                    h_{\lfloor C_c n/(\ln n\ln\ln n)\rfloor}\right).      \tag{4}
~~~
The first entry tends to zero, and positivity of the infimum of the second entry remains open. There is no exceptional set of primes in these conclusions.

## An elementary lift at the original width

We give the initial lifting argument directly with a set of dissociated powers. Call a set of positions dissociated if its binary subset sums are distinct. If $b$ positions are dissociated, conditioning on all other bits gives peak probability at most $2^{-b}$. The collision probability is no greater than the peak. Thus such a set in the first $n$ positions has size at most $vn/\ln2$. The same bound holds for every dissociated sublist in an interval of length $n$ by scaling the powers by a common nonzero scalar.

Choose a maximal dissociated sublist of the first $n$ powers, of size $b\le vn/\ln2$. By maximality, every one of the $n$ powers is a signed sum of that sublist with coefficients $0,\pm1$. Thus for an integral $n$ by $b$ matrix $S$ of such coefficients including the identity rows, and integer representatives $z$ of the chosen powers, we have
~~~math
              Sz\equiv(1,x,\ldots,x^{n-1})^{\mathsf T}\pmod p .
~~~
The lattice $\Lambda=\mathbb Z^b+\mathbb Z z/p$ has determinant $1/p$. In $\mathbb R^b$ the ellipsoid $`\|Su\|_2<1/\sqrt n`$ has volume at least
~~~math
       \frac{(2/\sqrt{nb})^b}{\sqrt{\det(S^{\mathsf T}S)}}
                 \ge \left(\frac{2}{n\sqrt b}\right)^b .
~~~
Here a cube fits in the Euclidean ball and each column of $S$ has norm at most $\sqrt n$. The volume exceeds $2^b/p$ since
~~~math
       b\ln(n\sqrt b)\le(3c/(2\ln2)+o(1))n<\ln p
~~~
using $3/8<(\ln2)^2$. By Minkowski there is a nonzero $u\in\Lambda$ in the ellipsoid. The identity rows exclude integral $u$. Put $y=pSu$. This integer sequence satisfies
~~~math
       y_i\equiv \xi x^i\bmod p\quad(0\le i\lt n),\qquad
       \xi\not\equiv0\bmod p,\qquad \|y\|_2\lt p/\sqrt n .
~~~
For every signed polynomial $F$ of degree less than $n$ with $F(x)=0$, every fitting translate of its coefficients has dot product zero with $y$. Indeed the dot product is divisible by $p$ and has magnitude strictly below $p$ by Cauchy–Schwarz.

The first $\lfloor vn/\ln2\rfloor+1$ powers are dependent in the signed sense. Trim a relation of monomial factors and choose its sign to obtain a monic $P_0$ with constant coefficient $\pm1$, degree $a\le vn/\ln2<n$ and $P_0(x)=0$. The preceding dot products extend $y$ uniquely to a forward linear recurrence of characteristic polynomial $P_0$. For any signed $F$ vanishing at $x$ of degree less than $l=n-a$, applying $F$ in the shift operator gives a sequence obeying that same recurrence and vanishing at its first $a$ entries. It vanishes everywhere.

The monic minimal recurrence polynomial divides $P_0$ and every such $F$ over $\mathbb Q$, by the ideal of annihilators. It is integral by Gauss's lemma, and its equation at the first entry, reduced modulo $p$, shows that it vanishes at $x$. Choose one irreducible factor marked at $x$. It defines an algebraic unit $\alpha$ with $D\le a$. Every binary equality through width $l$ holds at $\alpha$, and the reverse follows by reduction. This lift works for all these equalities simultaneously.

The unit cannot be a root of unity. Its order would be at least $n$ since the reduced order divides it. For an order $r\ge n$ one has $\varphi(r)\ge r/(1+\log_2 r)$ by ordering the distinct prime divisors and bounding the $`i`$th one below by $i+1$. This exceeds $vn/\ln 2$ for large $n$ because $c<1/4<(\ln2)^2$ and $r/(1+\log_2 r)$ increases on this range.

## Keeping the degree term in the collision estimate

At width $l=n-a$ the lifted collision law is identical to the modular one. Its negative log collision probability is at most $nv$ since convolution with the remaining bits cannot increase collision probability. As $l=(1-o(1))n$, the rate at width $l$ is at most $(1+o(1))v$. The [three-strip inequality (6)](the-ordinary-support-rate-on-large-families-of-subsets.md#collision-of-sums-of-several-independent-ordinary-words) for one word implies $H=O(v)$, since $f_{3,1}$ is increasing and has positive derivative at zero. For the derivative one can also use the Poisson expression there, whose numerator $\sum_j\exp(-e^{6H}j^2/3)$ has strictly negative derivative at zero.

Recall the [native strip bound (3) with the rank term](../../research/lehmer-mahler-measure/what-one-slow-binary-endpoint-costs-on-every-subset-of-its-sites.md#a-finite-bound-retaining-the-rank-in-each-arithmetic-progression). With $D_s=\sum_{j\in\mathbb Z} e^{-j^2/(2s^2)}$, $\sigma^2=r/2$ and $r$ any positive integer, it gives for a native word at width $j$ with collision entropy $E_j$
~~~math
        E_j\ge \frac jr \ln\frac{D_\sigma}{D_{\sigma e^{-rH}}}
                     +\min(D,j/r)\ln D_{\sigma e^{-rH}}.                \tag{5}
~~~
In particular the first term is nonnegative. Take $r=\lfloor\sqrt{\ln n}\rfloor$. Then $rH=o(1)$, $D\le vn/\ln2\lt l/r$, and $\ln D_{\sigma e^{-rH}}\gg\ln\ln n$ by summing over integers of magnitude at most $\sigma e^{-rH}$. Apply (5) at $j=l$ with $E_l\le nv$. This proves the degree assertion of (1).

We can now recover every binary equality through width $n$. The norm of any nonzero native difference has magnitude at most $n^D e^{(n-1)H}=\exp(o(n))<p$ for large $n$. If a difference vanished at $x$ this integer would be divisible by $p$ by the resultant formula. Consequently $E_n=nv$ exactly.

Now take $j=n$ and $r$ nearest to $1/(2H)$. The first term of (5) is at least
~~~math
               nH-O\bigl(nH e^{-\pi^2/(2\mathrm e H)}\bigr).
~~~
Indeed Poisson summation gives $D_s=\sqrt{2\pi}s\sum_j e^{-2\pi^2s^2 j^2}$, and the exponent at the first nonzero term of the denominator is $\pi^2 r e^{-2rH}=\pi^2/(2\mathrm e H)+O(H)$. The second term in (5) is at least $\tfrac12\min(D,nH)\ln(C/H)$ for an absolute $C>0$ by the same formula. First using only the first term yields $H\le(1+o(1))v$. Thus $H\ln n\le c+o(1)$ and the absolute error in the displayed estimate is $o(1)$. The positive second term absorbs the error since $nH\to\infty$ by [Dobrowolski's degree bound](https://doi.org/10.4064/aa-34-4-391-401) and $D\le n$. In fact
~~~math
                 nv\ge nH+\tfrac13\min(D,nH)\ln(1/H)                    \tag{6}
~~~
for sufficiently large $n$. This proves (1).

The expanding dimension $d$ of $\alpha$ satisfies $d\le D\le n$. We now have $H\ln d\le c$ while $H$ tends to zero. Thus the [signed rounding theorem (9) and (10)](signed-digit-rounding-for-cyclic-contractions-in-logarithmic-dimension.md#consequence-for-the-count-of-ordinary-binary-sums) applies, giving the native growth claims for arbitrarily long words on this particular unit. This step goes beyond the range where the first term of (5) can retain coefficient one by absorbing its error in the rank term.

## From one lift to all lengths up to the transition

For an integer polynomial $F$ of degree less than $j$ with coefficients of magnitude at most $n^A$, if $F(x)=0$ but $F(\alpha)\ne0$ then
~~~math
                 p\le|N_{\mathbb Q(\alpha)/\mathbb Q}F(\alpha)|
                     \le (jn^A)^D e^{(j-1)H}.                           \tag{7}
~~~
Divisibility follows from the resultant with the marked monic minimal polynomial, and the upper bound follows by evaluating at each conjugate. By Dobrowolski's bound we have $\ln p/H\le n^2$ for sufficiently large $n$. Since $D\ln n=o(n)$, (7) is impossible at $j\le(1-\epsilon)\ln p/H$. This proves the full equality statement and (2).

For (3) take
~~~math
                 j_0=\left\lfloor\frac{\ln p-4D\ln n}{H}\right\rfloor .
~~~
The same argument with binary differences gives exact transfer through $j_0$. For $j\le j_0$, (2)'s lower bounds therefore apply, while norm packing at $\alpha$ gives $\ln Y_j\le jH+D\ln(1+2j)$ and the same upper bound holds on every layer. For $j>j_0$ use the prefix of length $j_0$. For the prescribed layer, take a prefix cardinality $k_0$ nearest to $j_0 k/j$. This leaves a feasible suffix cardinality by rounding, since both endpoints of the feasible interval are integers. Use half the native constant $\rho_c$ in (2) and (3) to leave room for this rounding at $j_0\to\infty$. Append one fixed suffix. Thus both log counts are at least $j_0 H-O_c(D+\ln n)=\ln p-O_c(D\ln n)$ and at most $\ln p$. This proves (3). The conclusion only asserts nearly full support on the logarithmic scale, without pointwise mixing.

Finally $v\le\ln Y_n/n$ by Cauchy–Schwarz. If $v\ln n>c$ the first term in (4) suffices, and otherwise (1) proves (4). The argument does not rule out $v\to0$ when $v\ln n$ is unbounded, or when $v\ln n\le c$ and the lifted measures themselves tend to one.
