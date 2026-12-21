# Three copies of a digit box at every multiplier

## The test

At each large integer $n$ use all primes $p$ of bit length $n^6$ and **every** $x\in\mathbb F_p^\times$ of order at least $n^4$. In the cyclic group of order $p$ write

~~~math
 \begin{aligned}
       B&=2^{n^2},\qquad r=n^3+2n,
       \\ A&=\left\{\sum_{i=0}^{n-1}a_i x^i:0\le a_i\lt B,\ a_i\in\mathbb Z\right\},
       \\ U&=A+x^n A,\qquad V=U+x^r A .
 \end{aligned}
~~~

These three copies use independent digits. All positions and the digit range are fixed by $n$ alone. Equivalently, for each of the three starting positions $s=0,n,r$ the list for ordinary subset sums is $2^j x^{s+i}$ for $0\le i<n$ and $0\le j<n^2$.

**Problem.** Find a constant $\delta>0$ such that at every sufficiently large width and every indicated input,

~~~math
           \boxed{\displaystyle |A+x^n A+x^{n^3+2n}A|
                                      \ \ge\ |A|^{1+\delta}.}        \tag{1}
~~~

The test makes no assumption on the number of collisions in any shorter list. It uses no selected polynomial or matrix.

**Theorem.** Put

~~~math
            b_n=\min_{p,x}\frac{\ln |V|}{\ln |A|}-1 .
~~~

Write $`H_*`$ for the infimum of log Mahler measure over nontorsion algebraic units. Then

~~~math
             \boxed{\displaystyle \lim_{n\to\infty} b_n=H_*/\ln2 .}   \tag{2}
~~~

Thus (1) is equivalent to uniform exponential growth for the [ordinary binary subset sums at the original prime size](an-abel-series-for-the-last-coordinate-of-a-minimum-volume-word.md#passing-to-ordinary-subset-counts). Even a fixed positive bound on $b_n$ along **any unbounded sequence** of widths suffices. The [two-copy test](two-copies-of-a-proper-digit-box-at-a-fixed-shift.md#the-finite-problem) uses one fewer box under two extra conditions on the input.

## Why a failure in the first two copies controls the third

Put $S=\ln|A|$, so $0<S\le n^3\ln2$ since the digits at one position alone are distinct. If $|U|=B^{2n}$ then $|V|\ge |U|\ge |A|^2$ and this input already gives an exponent at least one.

Otherwise two distinct digit vectors of length $2n$ agree at $x$. Their difference is a nonzero integral polynomial of degree below $2n$ with all coefficients smaller than $B$ in magnitude. Its content is prime to $p$. Choose a primitive irreducible factor $P$ with positive leading coefficient $a$ vanishing at $x$. Let $\alpha$ be a root, $d=\deg P$ and

~~~math
             H=\ln a+\sum_\sigma\ln^+|\sigma\alpha|=\ln M(P),
~~~

where $\sigma$ ranges over the embeddings. We have $1\le d<2n$ and $H\le\ln(\sqrt{2n}B)$ by Parseval, Jensen and multiplicativity. As in the [order argument](two-copies-of-a-proper-digit-box-at-a-fixed-shift.md#what-one-collision-forces), $P$ has nonzero constant term and is noncyclotomic. We allow nonmonic factors here.

Every equality in the three boxes lifts to evaluation at $\alpha$. Indeed a nonzero difference polynomial $f$ has coefficient one-norm at most $3nB$ and degree below $r+n$. If $f(\alpha)\ne0$ then

~~~math
     1\le |\mathop{\mathrm{Res}}(P,f)|
             \le (3nB)^d\exp((r+n)H)=\exp(O(n^5))\lt p .
~~~

A common root modulo $p$ would force divisibility by $p$. In the other direction, vanishing at $\alpha$ implies divisibility by $P$ in $\mathbb Z[X]$ by primitivity. In particular

~~~math
       \ln |U|\ge \max(S,d\ln B),\qquad
                     S\ge \min(d,n)\ln B.                              \tag{3}
~~~

This uses the linear independence of the first $d$ powers.

## Packing each fiber, including nonmonic factors

Fix a value of $u+\alpha^r v$, where $u,v$ run over the lifted **distinct** members of $U,A$. The second entry determines the first. For two distinct representations let $z$ be the difference of the second entries. Then $z$ and $\alpha^r z$ have integer polynomial representatives with digits of magnitude below $B$, of lengths $n$ and $2n$ respectively. Writing $R_\sigma=\max(1,|\sigma\alpha|)$ gives

~~~math
             |\sigma z| R_\sigma^{r-2n}\le 2nB .                       \tag{4}
~~~

We also have $|N(z)|\ge a^{r-2n}$. Indeed at any finite place $w$ above a rational prime $l$ use $|l|_w=1/l$ and denote the local degree by $d_w$. Integrality of the coefficients in both representatives gives $|z|_w\le\max(1,|\alpha|_w)^{-(r-2n)}$. The product over $w\mid l$ of $\max(1,|\alpha|_w)^{d_w}$ is $|a|_l^{-1}$. This follows by factoring $P$ over the algebraic closure of the local field and using multiplicativity of the coefficient maximum norm, which is one for $P$ by primitivity. The product formula proves the assertion.

Scale the embedding coordinates of the second entries by $R_\sigma^{r-2n}$, counting conjugate pairs twice in the squared norm. By (4) the resulting diameter is at most $`2\sqrt d\, nB`$. The product of the scaled absolute differences is at least $\exp((r-2n)H)$, including the leading coefficient just accounted for. Thus distances are at least $`\sqrt d\,\exp((r-2n)H/d)`$. Packing disjoint balls of half this radius in real dimension $d$, inside a ball about a chosen point enlarged by the diameter, gives

~~~math
        \ln\#\text{fiber}\le
              (d\ln B-n^3H)_++d\ln(1+4n).
~~~

Using (3),

~~~math
 \begin{aligned}
     \ln|V|-S
        &\ge\max(S,d\ln B)-(d\ln B-n^3H)_+-d\ln(1+4n)
        \\ &\ge\min(S,n^3H)-d\ln(1+4n).
 \end{aligned}
~~~

In the second line, when the positive part is nonzero, the $d\ln B$ from the two adjacent boxes pays for its full first term. This is why no condition on $A$ is needed. Since $d/S\le 2/(n^2\ln2)$, this proves

~~~math
        \boxed{\displaystyle
           \frac{\ln |V|}S-1
                 \ge \min(1,H/\ln2)-\frac{2\ln(1+4n)}{n^2\ln2}.}    \tag{5}
~~~

For any nonunit here $H\ge\ln2$, from the leading or constant coefficient. This proves the lower side of (2). We also obtain $b_n\gg(\ln\ln n/\ln n)^3$ by the [degree-dependent bound (2)](a-radial-saving-in-the-powered-discriminant-bound.md#choosing-the-weights).

## The upper bound at every sufficiently large width

Fix a nontorsion unit $\beta$ of log measure at most $0.35$. The [minimum-height argument](two-copies-of-a-proper-digit-box-at-a-fixed-shift.md#why-factorial-widths-suffice) gives a fixed degree $d_0$ and, at every multiple of $d_0$, a unit of exactly that degree and the same log measure $H\le\ln M(\beta)$. Use

~~~math
                    d=d_0\lfloor n/d_0\rfloor=n-O_\beta(1).
~~~

For each sufficiently large $n$ take the corresponding unit $\alpha$. By the [prime estimate and order check](two-copies-of-a-proper-digit-box-at-a-fixed-shift.md#realizing-a-prescribed-degree) there is a prime of bit length $n^6$ and a root $x$ of the minimal polynomial of order at least $n^4$. That argument only needs $d\le n$. At this input $S\ge d\ln B$ by the norm test for the first $d$ powers.

At a complex embedding, every lifted member of $V$ has modulus at most $3nB R_\sigma^{r+n}$. Rescale each embedding by $R_\sigma^{-(r+n)}$. The points have norm at most $`3\sqrt d\, nB`$, and distinct lifted values have distance at least $`\sqrt d\,\exp(-(r+n)H/d)`$ by the norm of a nonzero algebraic integer. Thus

~~~math
     \ln |V|\le d\ln B+(r+n)H+d\ln(1+6n).
~~~

It follows that

~~~math
       b_n\le\frac{(n^3+3n)H}{d n^2\ln2}
                    +\frac{\ln(1+6n)}{n^2\ln2}
              \longrightarrow H/\ln 2
~~~

in the sense that the displayed upper bound tends to this value. Now let $\ln M(\beta)$ approach $`H_*`$. This proves (2). The uniform lower bound in (1) remains open.

## An exact tradeoff between two ordinary sumsets

For the same input write

~~~math
                 g_j=\frac{\ln |A+x^j A|}{S}-1 .
~~~

For every fixed positive integer $k$,

~~~math
          \boxed{\displaystyle
             \lim_{n\to\infty}\min_{p,x}(g_n+k g_r)
                         =\min(1,kH_*/\ln2).}                        \tag{6}
~~~

This compares two counts, each involving just two copies. For example, a fixed integer $k$ with $g_n+k g_r\ge1$ at every sufficiently large width and every eligible input would give the lower bound $`H_*\ge(\ln2)/k`$.

If there is no short collision then $g_n=1$. Otherwise lift as above. The count at shift $kr$ still lifts, since $k$ is fixed. In the number field, use the triangle inequality for sumsets on consecutive dilates. To account for signs, note that the digit box is symmetric about its center, so replacing a copy by its negative just translates a sumset. Thus $k g_r\ge g_{kr}$. Indeed the difference inequality $|U-W||Y|\le |U-Y||Y-W|$ follows by taking a fixed representation for each difference, subtracting and adding the same element of $Y$, and observing that the pair of outputs recovers the original difference and that element. Applying it repeatedly with intervening powers gives the claim.

The same fiber packing estimate at shift $kr$, with the first entry now in $A$, gives

~~~math
       kS g_r\ge S-(d\ln B-(kr-2n)H)_+-d\ln(1+4n).
~~~

Add $Sg_n\ge\max(0,d\ln B-S)$ and use $kr-2n\ge k n^3$. This proves the lower side of (6).

For the first upper bound take the same family of units of degree $n-O_\beta(1)$ as above. Embedding packing at shift $n$ gives $g_n=o(1)$, while at $r$ we have $\limsup g_r\le H/\ln2$. This gives the upper bound $`kH_*/\ln2`$. For the other bound use a root of $X^r-2$, irreducible by Eisenstein. The [prime argument for (17)](../2026-12-18/a-tauberian-test-from-two-binary-collisions-at-the-same-multiplier.md#a-median-degree-in-the-finite-experiment) still gives a prime of bit length $n^6$ with such a root. Indeed the polynomial discriminant has magnitude $r^r 2^{r-1}$, with logarithm $O(n^3\ln n)=o(n^6)$. The proof there uses the height restriction only to bound the discriminant and the norms of powers minus one. Here at a complex root $\alpha$ these norms are at most $2^{r+j}$ for $j<n^4$, so the selected order is at least $n^4$. Now $x^r=2$ gives $|A+x^r A|\le(3B)^n$ and $|A|=B^n$ by the norm test and $r>n$. Thus $g_r=o(1)$ and $g_n\le1$, finishing (6). This example also shows why testing just the distant pair at every multiplier cannot give a uniform exponent without an additional condition.
