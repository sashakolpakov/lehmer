# A mean square covariance bound sufficient for exponential ordinary subset growth

We can drop the logarithmic cell weights and all marginal denominators in the [four-count test](a-tauberian-test-using-only-the-first-bit-of-a-minimizing-ordinary-word.md#a-test-on-four-integer-counts). A preliminary estimate handles arbitrarily slow decay of the minimizing entropy.

For large $j$ put $n=2^j$. Among $n^2$-bit primes and multipliers of order at least $n^2$, maximize $\prod_y k_y^{k_y}$ where $k_y$ counts the subsets of the first $n$ powers with sum $y$ and the product uses occupied sums. Break ties by the least prime and then least positive multiplier. This minimizes the entropy of the fair sum.

Keep this multiplier for all shorter words. With independent fair bits let $X_i=2B_i-1$ and $Y_r=\sum_{i<r}B_i x^i$. At $1\le k<n$ put $`c_k(y)=\mathop{\mathrm{Cov}}(X_0,X_k\mid Y_{k+1}=y)`$. In the table $A$ of word counts grouped by $(B_0,B_k)$ at that sum we have $c_k(y)=4\det A/M^2$, where $M$ is the table total. For $0\le a\le1/2$ let $G_k(a)$ be the event that each row and each column has at least $aM$ words in the table of the sampled sum. Define
~~~math
              T_n(a)=\sum_{k=1}^{n-1} k\,\mathbb E[c_k(Y_{k+1})^2
                                                    \mathbf1_{G_k(a)}].
~~~
Each retained table contributes $16k(\det A)^2/(2^{k+1}M^3)$. Zero cells are permitted.

**Theorem.** Take $a_j=1/\lceil j(\ln j)^3\rceil$. For uniform exponential growth it suffices that
~~~math
            \sum_{j=j_0}^J j^3\,\frac{T_{2^j}(a_j)}{2^j}
                          =o((\ln J)^4).                                \tag{1}
~~~
Here the conclusion means that for some absolute $\delta>0$ at every sufficiently large prime $p$ and every multiplier of order at least $m=\lceil\log_2p\rceil$, the first $m$ powers have at least $e^{\delta m}$ ordinary subset sums.

For example $T_{2^j}(a_j)\ll 2^j/j^4$ would suffice. The same assertions hold with $a_j=0$. We prove unweighted convergence $\sum_j T_{2^j}(0)/2^j<\infty$. The weighted estimate (1) remains open.

## Two upper bounds on the loss

Take any nonzero multiplier in any prime field and any width $n$. Write $s_r=\mathsf H(Y_r)$ in nats, $i_r=s_r-s_{r-1}$, $b=s_n/n$ and $C=s_n-ni_n$. Let $d_k(y)$ be the mutual information of the two bits in the table at $y$. The [first-bit chain rule (14)](a-tauberian-test-using-only-the-first-bit-of-a-minimizing-ordinary-word.md#why-the-determinants-measure-the-loss) gives
~~~math
         i_k-i_{k+1}=\mathbb E d_k(Y_{k+1}),\qquad
         C=\sum_{k=1}^{n-1} k\,\mathbb E d_k(Y_{k+1}),\qquad
         s_m\le m b+C\quad(m\le n).                                    \tag{2}
~~~
The last inequality follows by using $i_n$ as a lower bound for the increments after $m$.

For absolute constants $K,c>0$ and some absolute $0<a_0<1/16$ we prove
~~~math
   \tfrac12 T_n(0) \le C
       \le a^{-2}T_n(a)+K s_n a\ln(1/a) \qquad (0\lt a\le1/16),       \tag{3}
~~~
~~~math
       C \le K T_n(a_0)+K n\exp(-c/b).                                 \tag{4}
~~~
Covariance is the change in expectation of the sign product between the joint law and the product of its marginals. Pinsker gives $c_k^2\le2d_k$. Relative entropy is bounded above by the chi-squared divergence, equal in a two-by-two table with positive marginals to
~~~math
          \frac{c_k^2}{(1-u^2)(1-v^2)},\qquad
           u=\mathbb E[X_0\mid Y_{k+1}],\quad v=\mathbb E[X_k\mid Y_{k+1}].
~~~
On $G_k(a)$ each denominator factor is at least $4a(1-a)\ge2a$. This controls the retained part.

## A uniform estimate near the boundary of the probability interval

Fix $0<a\le1/16$ and write $e=8a$. Put $\Phi(t)=t\ln t$ on $[0,1]$ with $\Phi(0)=0$. Use the convex function
~~~math
       f(t)=
        \begin{cases}
           t\ln(t/e)-t+e,&0\le t\le e,
           \\ 0,&e\lt t\le1 .
        \end{cases}
~~~
Its range is $[0,e]$. Put $D_f(p,q)=f(p)-f(q)-f'(q)(p-q)$. For $0<q\le a$ and $0\le p\le1$, the Bernoulli relative entropy satisfies
~~~math
     D_{\rm Ber}(p\Vert q)=D_\Phi(p,q)+D_\Phi(1-p,1-q)
                   \le K\ln(1/a) D_f(p,q).                             \tag{5}
~~~
For $p\le e$ the first term is $D_f(p,q)\ge (p-q)^2/(2e)$, while the second is at most $(p-q)^2/(1-q)$ by $\ln t\le t-1$. For $p>e$ the first term is at most $p\ln(1/q)$, the second at most $2p$, and
~~~math
              D_f(p,q)=p\ln(e/q)-e+q\ge\tfrac12 p\ln(e/q)
~~~
since $\ln(e/q)\ge\ln8>2$. This proves (5).

In the filtration $\mathcal F_r=\sigma(Y_r,B_r,\ldots,B_{n-1})$ in decreasing order of $r$, let $q_r=\Pr(B_0=1\mid\mathcal F_r)$. This is a martingale, and each $q_r$ depends only on $Y_r$. Given $\mathcal F_{k+1}$ the expected divergence $D_{\rm Ber}(q_k\Vert q_{k+1})$ is $d_k(Y_{k+1})$, by conditioning on the newly revealed $B_k$. Likewise the expected $D_f$ is the conditional increment of $f(q_k)$. When $q_{k+1}=0$, both increments vanish, and we set the divergence to zero there.

By (5), nonnegative expected increments and telescoping, the total unweighted information on events $q_{k+1}\le a$ over all $k$ is at most $K e\ln(1/a)$. Complementing the bit handles the other row. To handle columns, use multiplier $x^{-1}$ and reverse each word. At width $k+1$ this transposes the table and relabels the sum by $x^{-k}$, preserving the expected information. Thus
~~~math
              \sum_{k=1}^{n-1}
          \mathbb E[d_k(Y_{k+1})\mathbf1_{G_k(a)^c}]
                        \ll a\ln(1/a).                                \tag{6}
~~~
For (3) we can retain the weights. When $a\le1/32$, the function $f$ vanishes above $1/4$ and satisfies $f(q)\ll a D_{\rm Ber}(q\Vert 1/2)$ everywhere, since the divergence is bounded below on $[0,1/4]$. Hence $\mathbb E f(q_r)\ll a i_r$. Weighted telescoping gives
~~~math
 \sum_{k=1}^{n-1} k \big(\mathbb E f(q_k)-\mathbb E f(q_{k+1})\big)
       \le\sum_{r=1}^n\mathbb E f(q_r)\ll a s_n .
~~~
Apply (5) and the same symmetries. For $1/32<a\le1/16$ the error term in (3) can already cover $C\le s_n$.

## Absorbing the short prefixes

We prove (4). For dyadic $m$ with $2m\le n$, consider $2m-1\le k\le\min(4m-2,n-1)$. These groups partition the indices. For any $a\le1/16$ the contribution of $G_k(a)^c$ in one group to $C$ is at most
~~~math
                         8m\exp(-m/(2048s_m)).                        \tag{7}
~~~
Indeed failure of the marginal condition forces $|u|$ or $|v|$ above $1/2$. Apply the [stopped information bound (2)](the-cost-of-unbalanced-first-and-last-bit-tables.md#bounds-for-a-group-of-widths) with parameter $m/(2048s_m)$ so that the squared bias cutoff is $1/4$. When that parameter is below one, use the trivial group bound $4m\ln2$ from (2) and $4\ln 2<8/\exp(1)$. Write $K_1=8$ and $c_1=1/2048$.

Fix a large absolute $A>1$. On groups with $m>AC$ use $s_m/m\le b+C/m$ in (7). For $C>0$ the resulting cost is at most
~~~math
             K_1\sum_{m>AC}m
             \left(\exp(-c_1/(2b))+\exp(-c_1 m/(2C))\right)
             \le K_2 n e^{-c_1/(2b)}+\tfrac14 C
~~~
for sufficiently large $A$, since the sum runs over powers of two at most $n/2$ and $\sum_{m>AC}(m/C)e^{-c_1m/(2C)}$ tends uniformly to zero as $A$ grows. The case $C=0$ is immediate in (4).

On the other groups $k\le4AC$. Apply (6) with weight bounded by $4AC$ and choose $a_0>0$ so small that the cost is at most $C/4$. At the retained tables use $d_k\le a_0^{-2}c_k^2$. Moving the two terms $C/4$ to the left proves (4). In particular this absorption does not require an estimate for the degree of an algebraic lift.

## From a rough tail bound to the required moment

Use $C_n,b_n$ at the chosen minimizers for every integer width, as in the [first-bit test](a-tauberian-test-using-only-the-first-bit-of-a-minimizing-ordinary-word.md#why-the-finite-minima-form-a-concave-sequence). There $C_n$ is eventually nondecreasing and $\sum C_n/n^2<\infty$. Thus $\sum_j C_{2^j}/2^j<\infty$ by summing from $2^j$ to $2^{j+1}-1$. This proves the claimed unconditional bound for $T$ by (3).

Suppose uniform exponential growth fails. Then $b_n\to0$. By the [exact difference formula (6)](a-tauberian-test-using-only-the-first-bit-of-a-minimizing-ordinary-word.md#the-exact-series-and-its-error) and monotonicity,
~~~math
        b_{2^J}\ll 2^{-J}+\sum_{j\ge J}\frac{C_{2^j}}{2^j}.              \tag{8}
~~~
Indeed the summable remainder in that formula contributes $O(2^{-J})$, and on each dyadic interval use the right endpoint for $C_n$.

Assume (1), initially even with $O$ in place of $o$. From (3),
~~~math
          \frac{C_{2^j}}{2^j}
            \ll \frac{(\ln j)^6}{j}\left(j^3\frac{T_{2^j}(a_j)}{2^j}\right)
                     +\frac{b_{2^j}}{j(\ln j)^2}.
~~~
Sum over $2^i J\le j<2^{i+1}J$ for $i\ge0$. The first term costs at most a constant times $(2^i J)^{-1}(\ln(2^{i+1}J))^{10}$ on that interval. Over the whole tail the second costs $O(b_{2^J}/\ln J)$ by monotonicity. Absorb this in (8) for large $J$ to get
~~~math
                       b_{2^J}\ll J^{-1}(\ln J)^{10} .                  \tag{9}
~~~
This step precludes a rate tending to zero so slowly that the exponential remainder in (4) would dominate the desired moment.

Now $\sum_j j^3 e^{-c/b_{2^j}}<\infty$ by (9). Since $a_j\le a_0$ eventually, (4) and the little-oh bound (1) give
~~~math
                      \sum_{j\le J} j^3 C_{2^j}/2^j=o((\ln J)^4).
~~~
By monotonicity, the sum of $(\ln n)^3 C_n/n^2$ for $2^{j-1}<n\le2^j$ is at most $(j\ln2)^3 C_{2^j}/2^j$. This contradicts the [positive lower bound (2) in the absence of a gap](a-tauberian-test-using-only-the-first-bit-of-a-minimizing-ordinary-word.md#the-third-logarithmic-moment).

In fact we used only a big-oh estimate in (1) for the preliminary step. After that, the little-oh estimate need only hold with the **fixed** cutoff $a_0$ in place of $a_j$. Thus the most sensitive estimate can ignore tables with arbitrarily small row or column proportions.
