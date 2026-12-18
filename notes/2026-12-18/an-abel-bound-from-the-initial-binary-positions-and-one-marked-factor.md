# An Abel bound from the initial binary positions and one marked factor

Let $p$ be prime, $Q=\ln p$, $n=\lceil\log_2 p\rceil$ and $x\in\mathbb F_p^\times$. With independent fair bits $B_i$ put
~~~math
        X_i=2B_i-1,\qquad Y_j=\sum_{0\le i\lt j} B_i x^i,\qquad
        s_j=\mathsf H(Y_j),\qquad i_j=s_j-s_{j-1},\quad s_0=0 .
~~~
Use entropy in nats. Write $D_j$ for the expected squared conditional covariance of $X_0,X_j$ given $Y_{j+1}$. We may also set the covariance to zero on each conditional table with a row or column of probability below $1/16$. Put
~~~math
        \mathcal A_\epsilon=
         \frac{2Q-\sum_{j\ge1}jD_j\exp(-\epsilon^2 j/Q)}{Q\epsilon},
                    \qquad \kappa=2\ln2-1 .
~~~

**Theorem.** Along any sequence with $\epsilon\downarrow0$ and $\limsup \epsilon\ln n\le c<\infty$,

~~~math
             \liminf\mathcal A_\epsilon\ge
             \min_{0\le y\le1}
               \left\{4\sqrt2(1-y)\sqrt{1+y}
                      +\frac{16}3 y^{3/2}+\frac{2\kappa}c y\right\}.     \tag{1}
~~~

For $c=0$ use only $y=0$. In particular

~~~math
       \limsup\epsilon\ln n\le\frac{2\ln2-1}{\sqrt2}
              \quad\Longrightarrow\quad
                        \liminf\mathcal A_\epsilon\ge4\sqrt2.             \tag{2}
~~~

There are no restrictions on the order of $x$, the number of factors in a relation, or the number of slopes of the limiting entropy curve. The right side of (1) is strictly larger than $16/3$ for every finite $c$. As $c\to\infty$ it is $16/3+2\kappa/c+O(c^{-3/2})$.

The [bound for finitely many slopes](the-whole-entropy-curve-from-divisors-of-one-short-polynomial.md#a-lower-bound-for-the-abel-transform-with-a-bounded-number-of-slopes) gives $4\sqrt2$ for a single positive slope and $16/3$ without a restriction. Here any deviation from a single slope requires a positive intercept at one irreducible factor. Its degree forces a contribution from the initial binary positions, which occur before every fixed positive time in the rescaled curve. The proof keeps this contribution in addition to the integral bound. The result concerns a joint limit and does not settle the [iterated limit for uniform growth](the-whole-entropy-curve-from-divisors-of-one-short-polynomial.md#why-the-irreducible-case-still-decides-uniform-growth).

## The initial contribution

Pass to a subsequence attaining a finite liminf. By the [compactness argument for the Abel bound](the-whole-entropy-curve-from-divisors-of-one-short-polynomial.md#a-lower-bound-for-the-abel-transform-with-a-bounded-number-of-slopes), $Q\to\infty$, $\sum_j i_j^2=O(Q\epsilon)$ and $s_n=O(Q\sqrt\epsilon)$. On a further subsequence the linear interpolation of $s_j/Q$ at times $t_j=j\epsilon/Q$ converges locally uniformly to a nondecreasing concave function $f$ with $f(0)=0$. Write $u=f'$ almost everywhere. Then $u\ge0$ and $\int_0^\infty u=1$.

Fix a sufficiently large constant $w$ in the [lattice construction and estimates (3)–(4)](the-whole-entropy-curve-from-divisors-of-one-short-polynomial.md#a-determinant-estimate-uniform-over-the-horizon). At width $j$ the chosen lattice of modular relations minimizes $`\ln\det M+w(j-\mathop{\mathrm{rank}}M)`$, taking the greatest rank at a tie. Write $k_j$ for its codimension. Let $h=\max_{j\le n}k_j$. The first $h$ observations augmented by the orthogonal projection off the relation span reveal all their bits. In fact the span is zero for these widths, and once it is nonzero the codimension is nonincreasing. Thus the first $h$ augmented information increments are $\ln2$. Estimate (4) there gives, with an absolute constant for all large $w$,

~~~math
        \sum_{j\le h} i_j\ge (\ln2-O(e^{-w}))h,\qquad
              h\ll\sum_{j\le n}i_j^2\ll Q\epsilon .                    \tag{3}
~~~

The second inequality follows by Cauchy–Schwarz. Extract a subsequence on which $h/(Q\epsilon)\to\lambda$. These possible limits are bounded uniformly in $w$ by (3).

Write $R_j=\mathbb E[\mathbb E(X_0\mid Y_j)^2]$. We have $\sum_{k\ge j}D_k\le R_j\le1$. Indeed the fall $R_k-R_{k+1}$ is the mean conditional variance of the predictor gained by learning $X_k$ in addition to $Y_{k+1}$. Given these two observations we recover $Y_k$, and $X_k$ was independent of the preceding word. Within each table the gain is the squared covariance divided by the conditional variance of $X_k$, with gain zero when this variance vanishes.

Set $v_j=j e^{-\epsilon^2 j/Q}-(j-1)e^{-\epsilon^2(j-1)/Q}$. By [summation by parts in (13)](the-fourth-moment-law-at-arbitrary-slow-prime-multipliers.md#the-abel-lower-bound), the terms of the numerator of $\mathcal A_\epsilon$ are
~~~math
                       2i_j-v_j\sum_{k\ge j}D_k .
~~~
They are nonnegative and $v_j\le1$. Their sum through $h$ is at least $(\kappa-O(e^{-w}))h$ by (3). Also $t_h=O(\epsilon^2)$. On each compact interval of positive times the argument for [the integral bound (8)](the-whole-entropy-curve-from-divisors-of-one-short-polynomial.md#a-lower-bound-for-the-abel-transform-with-a-bounded-number-of-slopes) applies without any slope count. The compact interval and the first $h$ positions are eventually disjoint. Adding their contributions, then exhausting the positive half-line, gives

~~~math
     \liminf\mathcal A_\epsilon\ge
        (\kappa-O(e^{-w}))\lambda
            +4\int_0^\infty (u(t)^2+t u(t))\,dt .                       \tag{4}
~~~

## What one irreducible factor costs

Take the polynomial $F$ of the [entropy curve theorem (1)–(2)](the-whole-entropy-curve-from-divisors-of-one-short-polynomial.md), at the same $w$. Its degree is at most $h$, since it is the codimension at a regular width below $n$. Among its irreducible factors vanishing at $x$ modulo $p$, choose $P$ of least log Mahler measure $H_P$, and put $d=\deg P$. We allow $H_P=0$.

For every marked monic divisor $R$ of $F$ write $H_R=\ln M(R)$ and, with $m=4\lfloor n/10\rfloor$, put
~~~math
       L_R(v)=\ln T_R(m)+(v-m-\deg R)H_R,\qquad
          B(v)=\min\left(Q,\min_R L_R(v)\right).
~~~
Here $T_R(m)$ is the volume of the coefficient vectors of the first $m$ shifts of $R$. We use the minimum over all marked divisors. Each contains a marked irreducible factor, so $H_R\ge H_P$. Jensen gives $\ln T_R(m)\ge mH_R$. For $P$, which has nonzero integral discriminant, the [power basis Gram bound (2)](a-gram-determinant-upper-bound-on-the-first-bit-loss.md#the-two-gram-matrices) gives
~~~math
             \ln T_P(m)\le (m+d-1)H_P+\tfrac d2\ln(m+d).
~~~
The proof by the Vandermonde matrix also applies to cyclotomic $P$. Since $m+d\le n$ eventually, for $v\ge n$ we obtain
~~~math
      \min(Q,(v-h)H_P)\le B(v)\le v H_P+\tfrac h2\ln n .               \tag{5}
~~~

For fixed $w$, the [uniform approximation by the divisor lines](the-whole-entropy-curve-from-divisors-of-one-short-polynomial.md#uniform-approximation-by-the-lines) gives $B(tQ/\epsilon)/Q\to f(t)$ for each $t>0$. Indeed the error after scaling is $O_w(\sqrt\epsilon(1+\ln(1/\epsilon)))$ on compact intervals of positive times, and interpolation costs $o(1)$. By (5), $H_P/\epsilon$ stays bounded, since $f(t)<1$ at some small positive $t$ and $h\epsilon/Q\to0$. Extract a further limit $H_P/\epsilon\to z\ge0$. Then

~~~math
     f(t)\le zt+c\lambda/2,\qquad u(t)\ge z
                    \quad\text{almost everywhere on }\{f<1\}.          \tag{6}
~~~

For the derivative assertion take $0<t_1<t_2$ with $f(t_2)<1$. Eventually the cap at $Q$ is inactive at $t_2$. A minimizing line there has slope at least $H_P$, and its value at $t_1$ bounds the minimum from above. Thus $f(t_2)-f(t_1)\ge z(t_2-t_1)$.

## Optimizing the integral with the initial cost

If $z>0$, (5) gives $f(t)\ge\min(1,zt)$, so $`T=\min\{t:f(t)=1\}`$ is positive and finite. Put $y=1-zT$. Then $0\le y\le1$ and $y\le c\lambda/2$ by (6). On $(0,T)$ write $u=z+r$ with $r\ge0$. We have $\int_0^T r=y$ and
~~~math
 \begin{aligned}
    \int_0^\infty (u^2+t u)\,dt
        &=\frac{1-y^2}{T}+\frac{1-y}{2}T+
                                 \int_0^T(r^2+t r)\,dt
        \\ &\ge\sqrt2(1-y)\sqrt{1+y}+\frac43 y^{3/2}.
 \end{aligned} \tag{7}
~~~
Use the arithmetic-geometric mean inequality for the first two terms. For the last integrate $`r^2+t r\ge2\sqrt y\,r-(\sqrt y-t/2)_+^2`$ on the half-line after extending $r$ by zero. If $z=0$, take $y=1$ and $r=u$. Then $1\le c\lambda/2$ by (6) and $f(t)\to1$, and the last inequality gives (7) again.

For $c>0$ insert (7) into (4), using $\lambda\ge2y/c$ for the main part of the initial cost. For $c=0$ we necessarily have $y=0$. The error $O(e^{-w})\lambda$ tends to zero as $w\to\infty$, since the bound on $\lambda$ is uniform even though the subsequences can depend on $w$. This proves (1).

For clarity, write $G(y)$ for the first two terms in braces in (1). Its derivative is
~~~math
         G'(y)=8\sqrt y-\frac{2\sqrt2(1+3y)}{\sqrt{1+y}} .
~~~
It increases strictly from $-2\sqrt2$ to zero. Indeed the sign of the second derivative on $(0,1)$ follows from $8(1+y)^3-y(5+3y)^2=(1-y)(8+7y+y^2)>0$. Thus $G(1)=16/3$ is its minimum and the minimizing $y$ in (1) is zero when $c\le\kappa/\sqrt2$. For larger $c$ it is the unique interior solution of $G'(y)=-2\kappa/c$. Rationalizing $-G'(y)$ gives $-G'(y)\sim(1-y)^2/4$ as $y\uparrow1$. Consequently $1-y=O(c^{-1/2})$ and $G(y)-G(1)=O((1-y)^3)$ there, proving the stated large-$`c`$ expansion.
