# Abel and moving averages of secant directions

## A test in the prime plane

Let $p$ be an $n$-bit prime with $n\ge3$ and let $`x\in\mathbb F_p^\times`$ have order at least $n$. In the affine plane over $`\mathbb F_p`$ form the nested sets

~~~math
 U_m=\left\{\big(f(x),f(x^{-1})\big):
                  f(T)=\sum_{i=0}^{m-1}\epsilon_iT^i,\quad
                         \epsilon_i\in\{0,1\}\right\}.
~~~

Write $`D_m`$ for the number of directions of lines through two distinct members of $`U_m`$, including the vertical direction when it occurs. Thus $`D_1=1`$. Put $`L_m=\ln D_m`$ and $`a_m=L_{m+1}-L_m`$. The $`a_m`$ are nonnegative and eventually zero at each input. Consider the best stretch of $w$ consecutive increments and the best translated Abel average,

~~~math
 B_w=\max_{t\ge1}\frac{L_{t+w}-L_t}{w},\qquad
 F_r=\max_{t\ge1}(1-r)\sum_{j\ge0}r^ja_{t+j}\qquad(0\lt r<1).
~~~

These are finite operations. By $(p-1)^2$ sites the first two independent columns have occurred at least $p-1$ times apiece, giving the entire plane.

Set $b=1/100$ and let $`h_*`$ be the infimum of $\ln M(\alpha)$ over nontorsion algebraic units. Minimize separately at each $n$ over all the indicated primes and multipliers.

**Theorem.** For any $`w_n\to\infty`$ with $`w_n\le n-1`$, and any $`r_n\to1`$ from below with $`n(1-r_n)\to\infty`$,

~~~math
 \boxed{\displaystyle
 \lim_{n\to\infty}\min\{b,\min_{p,x} B_{w_n}\}
 =\lim_{n\to\infty}\min\{b,\min_{p,x} F_{r_n}\}
 =\min\{b,h_*\}.}                                                    \tag{1}
~~~

One may omit any $o(1)$ fraction of the primes at each length. The cutoff preserves the question of positivity. Thus for any one such $`w_n`$ it suffices to find an absolute $c>0$ such that at arbitrarily large $n$ each input has **some** $t$ with

~~~math
                         D_{t+w_n}\ge e^{cw_n}D_t .                   \tag{2}
~~~

There is no required location for the increase. By the [ordinary minimum theorem](../2026-12-19/a-single-power-and-a-tauberian-bound-for-the-minimum-ordinary-support.md#lifting-the-counts-and-comparing-widths), positivity is equivalent to uniform exponential growth of the original binary sums. The positive lower bound in (2) remains open.

For an Abel average truncated at $n-1$ terms, with normalization $(1-r)/(1-r^{n-1})$, the same limit holds for **every** $`r_n\to1`$ from below. All of these assertions allow the lengths and weights to depend on the input under uniform versions of the stated restrictions.

## The direction count at short lengths

Write $`Y_m(x)`$ for the first-coordinate projection of $`U_m`$. For $m\ge2$ the origin and the first two columns are noncollinear. By [Szőnyi's direction theorem, stated as Theorem 1.1 by Martin, White and Yip](https://arxiv.org/pdf/2107.01311#page=1), a noncollinear set of $k\le p$ points determines at least $(k+3)/2$ directions. For more than $p$ points every direction occurs by partitioning into parallel lines. Consequently

~~~math
        \ln |Y_m(x)|-\ln 2\le L_m\le \min(m\ln3,\ln(p+1)).            \tag{3}
~~~

The upper bound counts signed differences. The lower bound also holds at $m=1$.

Let $`g=\min(b,h_*)`$. The [all-prime estimate (2)](../2026-12-19/the-original-binary-count-at-the-one-in-sixty-eight-cutoff.md#a-bound-at-every-prime) gives $`\ln|Y_m(x)|\ge mg`$ for $m\le n$ since $`b<(\ln 2)/68`$. Thus

~~~math
                L_{1+k}-L_1\ge kg-\ln 2\qquad(1\le k\lt n).             \tag{4}
~~~

This proves the lower bound in (1) for the moving average already at $t=1$.

## Why late increases cannot change the upper limit

Assume $`h_*<b`$. Fix any nontorsion unit $\alpha$ of log measure $`H<b`$ close to the infimum. It is reciprocal by [Smyth's bound](../2026-12-21/the-first-drop-of-binary-rank-in-one-prime-cycle.md#one-pair-of-binary-words-separated-by-reversal). At each sufficiently large bit length a positive proportion of primes admit a reduction $x$ of this unit, by the [fixed-field prime count](../2026-12-21/recovering-the-collision-radius-at-the-full-prime-width.md#keeping-the-probability-after-reduction). At any such place the order exceeds $n$ for large $n$ since $`\ln |N(\alpha^j-1)|\le d\ln2+jH<\ln p`$ for $1\le j\le n$, where $d$ is the degree.

Write $\nu$ for the number of conjugates of modulus one. At these reductions, simultaneously for **all** $m\ge1$,

~~~math
        \boxed{\displaystyle L_m=\min(mH+\nu\ln m,\ln p)
                                      +O_\alpha(1).}                 \tag{5}
~~~

To prove this put $`V_m=mH+\nu\ln m`$. At an embedding taking $\alpha$ to $\gamma$ the signed sums are bounded by $m$ when $`|\gamma|=1`$ and by a constant depending on $\alpha$ times $`\max(1,|\gamma|)^m`$ otherwise. The product of bounds is $`O_\alpha(e^{V_m})`$. Distinct integral values have differences with absolute norm at least one, so there are $`O_\alpha(e^{V_m})`$ values. Explicitly, scale each coordinate by its bound. In the real space of conjugate tuples the sup separation is $`\gg_\alpha e^{-V_m/d}`$, and comparison of disjoint balls gives the assertion.

One signed value at $\alpha$ determines the signed value at $\alpha^{-1}$ by the involution. Reduction of this pair determines the direction when the vector is nonzero. This proves the upper bound in (5) together with the field size.

Conversely, if $`V_m\le\ln p-C_\alpha`$ for a sufficiently large constant, all distinct ordinary binary sums at $\alpha$ stay distinct after reduction. Indeed a nonzero difference would have absolute norm below $p$ by the same bounds. The [ordinary count with neutral conjugates](../2026-12-21/a-uniform-count-at-all-degrees-for-binary-sums-with-neutral-conjugates.md#the-number-of-distinct-sums) and (3) give $`L_m\ge V_m-O_\alpha(1)`$. Beyond this range use monotonicity at the last such width and $`V_{m+1}-V_m\le H+\nu\ln 2`$. This proves (5).

In particular every interval, even one starting after the original bit length, satisfies

~~~math
        L_{t+k}-L_t\le kH+\nu\ln(1+k)+O_\alpha(1).                  \tag{6}
~~~

The bounded error in (5) is useful here. An error growing like $\ln t$ could mask the entire increase on a short interval at a late location.

## Passing between averages

There is a finite Tauberian comparison at each input. For every $w\ge1$,

~~~math
 \boxed{\displaystyle
 \frac{B_w}{1+r/(w(1-r))}
       \le F_r\le\frac{w(1-r)}{1-r^w}B_w.}                            \tag{7}
~~~

For the right side, group the geometric sum into blocks of length $w$, using the first weight in each as an upper bound. For the left side write $`f_t=(1-r)\sum_{j\ge0}r^ja_{t+j}`$. Sum $`(1-r)a_t=f_t-rf_{t+1}`$ over a maximizing block. The first term contributes at most $`F_r`$, the interior terms at most $`(w-1)(1-r)F_r`$ and the last term is nonpositive. This proves (7). One can transfer a positive Abel bound to any width $w$ with $w(1-r)\le1$ and a positive block bound to any $r$ with $w(1-r)\ge1$.

For the exact limit, allow any decreasing probability weights $`q_0\ge q_1\ge\cdots\ge0`$ with

~~~math
               q_0=o(1),\qquad \sum_{j\ge n-1}q_j=o(1).
~~~

The conditions are uniform if weights depend on the input. Write $`A(q)=\max_t\sum_{j\ge0}q_j a_{t+j}`$. By (4), summation by parts with the weights cut off after $j=n-2$ gives

~~~math
                  A(q)\ge g\sum_{j=0}^{n-2}q_j-q_0\ln2.              \tag{8}
~~~

This uses $t=1$ and discards only nonnegative terms. For the fixed unit examples in (6), summing by parts at any $t$ gives

~~~math
 A(q)\le H+\nu\sum_{k\ge1}(q_{k-1}-q_k)\ln(1+k)+O_\alpha(q_0)
       \le H+\nu q_0\ln(1+1/q_0)+O_\alpha(q_0).                       \tag{9}
~~~

Indeed the differences have mass $`q_0`$ and first moment one, so concavity gives the last inequality. Equations (8) and (9) prove (1) for all these weights by taking $n\to\infty$ first and then $`H\downarrow h_*`$. If $`h_*\ge b`$, the lower bound and the cutoff alone suffice. The three averages in the theorem are special cases.

## Even disconnected sets of sites

The same conclusion holds for probability weights on the nonnegative integers, extended by zero to negative indices, if

~~~math
 \delta_n=\sum_{j\in\mathbb Z}|q_j-q_{j-1}|\longrightarrow0,\qquad
             \sum_{j\ge0}q_j\min(1,j/n)\longrightarrow0.              \tag{10}
~~~

For example one can average on any union of disjoint integer intervals in $[0,o(n)]$ with mean interval length tending to infinity. For the lower bound average the translates $1\le t\le n-1$. For each $j$ the telescoping sum of the increments is at least

~~~math
                L_{n+j}-L_{1+j}\ge ng-O(1+\min(j,n))
~~~

by (3), (4) and monotonicity. Thus some translate gives at least $g-o(1)$. This half requires only the second condition in (10).

For the other direction at the fixed unit, (6) bounds every increment by $`O_\alpha(1)`$. Average $q$ with its first $k-1$ right shifts, including the original weights. The $\ell^1$ distance between the new weights and the old ones is at most $`k\delta_n`$. The new average of increments is a convex combination of length-$`k`$ block averages. Hence

~~~math
       A(q)\le H+O_\alpha\left(\frac{\ln(1+k)}{k}+k\delta_n\right).
~~~

Take $k\to\infty$ with $`k\delta_n\to0`$. Thus the test still works if the interval or the averaging rule is chosen after all the directions have been seen, subject to the uniform bounds above.

## A positive series at a single argument

One can dispense with prescribing the rate of divergence. Fix $`0<c\le b`$ and use the finite statistic

~~~math
   \mathcal R_n(c)=\min_{p,x}\ \max_{1\le t\le n}
             \sum_{k=0}^{n-t} e^{-ck}\frac{D_{t+k}}{D_t}.
~~~

Here too an arbitrary vanishing proportion of primes may be removed. There is a sharp alternative,

~~~math
 \boxed{\begin{aligned}
     c>h_* &\quad\Longrightarrow\quad \mathcal R_n(c)=O_c(1),
     \\ c\le h_* &\quad\Longrightarrow\quad \mathcal R_n(c)\ge n/2.
 \end{aligned}}                                                     \tag{11}
~~~

In the first case fix a unit with $`H<c`$ and bound every translated sum by (6) and the convergent series $`\sum_{k\ge0}e^{-(c-H)k}(1+k)^\nu`$. In the second case take $t=1$ in (4). Thus even **unboundedness along a subsequence** for one fixed $c>0$ in this range suffices for growth.

The boundary case has a further distinction. For $`0<c\le b`$ with $`c\le h_*`$,

~~~math
 \boxed{\displaystyle
   \liminf_{n\to\infty}\frac{\mathcal R_n(c)}n<\infty
   \quad\Longleftrightarrow\quad
   \begin{gathered}
   \text{some nontorsion unit has log measure }c
   \\ \text{and no conjugate of modulus one.}
   \end{gathered}}                                                  \tag{12}
~~~

For the reverse implication use that unit in (6), allowing $H=b$ in (5) since the ordinary count includes equality. Here $\nu=0$ and the sum is $O(n)$.

For the forward implication suppose there is no such unit. We show uniformly over the inputs as $m\to\infty$ with $m\le n$ that

~~~math
                        L_m-cm\longrightarrow+\infty.               \tag{13}
~~~

Otherwise (3) gives a sequence with $`\ln|Y_m(x)|\le cm+O(1)`$. Since $`c<(\ln2)/68`$, the [degree gain in (1)](../2026-12-19/the-original-binary-count-at-the-one-in-sixty-eight-cutoff.md#a-bound-at-every-prime) gives on that sequence a nontorsion unit reducing to $x$ with

~~~math
                  cm+O(1)\ge mH+0.38d\ge cm+0.38d .
~~~

Hence the degrees are bounded, as are the measures. Only finitely many units are possible by bounding each elementary symmetric function of the conjugates. Pass to a fixed unit along a subsequence. It has $H=c$, so by assumption $\nu>0$. Equation (5) now contradicts bounded $`L_m-cm`$ since $m\le n$ places $cm+\nu\ln m$ below $\ln p$ for large $m$. This proves (13). Using $t=1$ and only $`n/2\le k<n`$ proves $`\mathcal R_n(c)/n\to\infty`$, as required.

The same statistic has a matrix realization. On the $n$ coordinate vectors put $`We_t=(D_{t+1}/D_t)e_{t+1}`$ for $`t<n`$ and $`We_n=0`$. The maximum over translates is exactly the induced $\ell^1$ norm of $(I-zW)^{-1}$ at **any** $`|z|=e^{-c}`$, by summing the absolute entries in each column. The powers occupy disjoint diagonals. This is why (11) needs no cancellation estimate at a chosen angle.

## A path with two possible edge weights

There is a version using only the original binary cardinalities and an ordinary Euclidean singular value. It works separately for either of the two choices

~~~math
                       C_m=|Y_m(x)|\qquad\text{or}\qquad C_m=D_m .
~~~

Start at $`b_1=0`$. At each successive site increase $`b_m`$ by one if $`C_{m+1}/C_1`$ has reached $`2^{b_m+1}`$, and otherwise keep it unchanged. Equivalently,

~~~math
 b_{m+1}=\min\left(b_m+1,\left\lfloor\log_2(C_{m+1}/C_1)\right\rfloor\right).
~~~

For ordinary binary sums $`b_m=\lfloor\log_2(|Y_m(x)|/2)\rfloor`$ exactly because adding a bit at most doubles the support. Form the weighted shift $`Ve_t=2^{b_{t+1}-b_t}e_{t+1}`$ on the first $n$ sites, with $`Ve_n=0`$. Every edge weight is **one or two**.

For an integer $K\ge100$ set $\lambda=1+1/K$, $`c=\ln\lambda<b`$ and take the **maximum** over inputs of the least singular value,

~~~math
              s_n(K)=\max_{p,x}\ \sigma_{\min}(\lambda I-V).
~~~

Then

~~~math
 \boxed{\begin{aligned}
  h_*\lt c   &\quad\Longrightarrow\quad \liminf_{n\to\infty}s_n(K)>0,
  \\ h_*\ge c&\quad\Longrightarrow\quad s_n(K)\ll\frac{\ln(2n)}{n}.
 \end{aligned}}                                                     \tag{14}
~~~

Thus a liminf of zero for one fixed $K$ would prove the uniform gap. The same question uses just the least eigenvalue of the positive definite integer tridiagonal matrix $B^\mathsf{T}B$, with $B=(K+1)I-KV$, since this eigenvalue is $`K^2\sigma_{\min}(\lambda I-V)^2`$.

To verify (14), put $`u_t=2^{b_t}\lambda^{1-t}`$. The inverse has entries

~~~math
     ((\lambda I-V)^{-1})_{ij}
                  =\lambda^{-1}\mathbf1_{\{i\ge j\}}\,u_i/u_j .       \tag{15}
~~~

In the first case use a fixed unit with $`H<c`$ as in (5). For both counts $`\ln C_t=tH+\nu\ln t+O_\alpha(1)`$ through $n$ by the same proof. The rounding rule preserves this estimate,

~~~math
    b_t\ln2=tH+\nu\ln t+O_\alpha(1).
~~~

Indeed $`b_t`$ is the minimum over $1\le j\le t$ of $`\lfloor\log_2(C_j/C_1)\rfloor+t-j`$. Taking $j=t$ gives the upper bound. The loss for any earlier $j$ is at most $`\nu\ln(1+t-j)-(t-j)(\ln2-H)+O_\alpha(1)`$, bounded above. Hence the entries on the $`k`$th lower diagonal of (15) are $`O_\alpha((1+k)^\nu e^{-(c-H)k})`$. Summing the operator norms of these diagonals bounds the inverse uniformly in $n$.

In the second case $`\ln(C_t/C_1)\ge ct-O(1)`$ at every input by (3) and the all-prime bound. The same minimum formula gives $`b_t\ln2\ge ct-O(1)`$, so $`u_t\gg1`$ while $`u_1=1`$. If any $`u_t\ge n`$, the first column of (15) gives inverse norm at least $n/\lambda$. Otherwise some dyadic interval $[a,2a)$ contains at least $M\gg n/\ln(2n)$ of the $`u_t`$. Restrict (15) to those rows and columns in their original order. The entries on and below its diagonal are at least $1/(2\lambda)$. Testing on the vector of ones gives norm $\gg M$. Taking reciprocals proves (14).

The path criterion therefore asks whether a specific family of integer bidiagonal matrices always has a small singular value at some fixed $K$. The order of the maximum and minimum in (14) matters. A single path with a small singular value provides no lower bound on the worst binary growth rate.
