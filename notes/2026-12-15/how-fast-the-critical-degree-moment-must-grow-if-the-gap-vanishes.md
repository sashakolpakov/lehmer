# How fast the critical degree moment must grow if the gap vanishes

For an integer $m\ge1$, let $D_m$ be the largest degree $d$ of a nontorsion algebraic unit of Mahler measure $M$ such that $d/m+\log_2 M<1$. Give the empty catalogue degree zero. Define

~~~math
 f_j=1-2^{-j}D_{2^j},\quad
 v_j=\frac{j^2}{\lceil\log_2(j+1)\rceil^4},\quad
 W_j=\sum_{i=2}^j v_i,\quad
 U_J=\sum_{j=2}^J W_j(f_j-f_{j+1}).
~~~

The $f_j$ decrease to $\delta=\inf_\alpha\log_2 M(\alpha)$ over nontorsion units. Each $U_J$ is a rational number computable from finite coefficient boxes. Logarithms without a base below are natural. [Catalogue, radical propagation, and finite enumeration](a-boundary-moment-for-the-increase-in-the-largest-admissible-degree.md)

**If $\delta=0$, then**

~~~math
                   \limsup_{J\to\infty}\frac{U_J}{\log\log J}
                         \ \ge\ \frac94 .                              \tag{1}
~~~

Consequently a proved bound $U_J\le A+B\log\log J$ at every $J\ge J_0$, for explicit $A,J_0$ and $0\le B<9/4$, would give a finite procedure to compute a positive lower bound on $\delta$. This allows an unbounded critical moment. The upper estimate for the actual unrestricted catalogue is open.

## The smoothing identity

Set $S_J=\sum_{i=2}^J v_i(f_i-\delta)$ and $U_1=0$. The positive drops $f_j-f_{j+1}$ are summable. Since $W_J\to\infty$, dominated convergence gives $U_J/W_J\to0$. Counting each drop in $S_J$ and then summing by parts gives

~~~math
 S_J=U_J+W_J(f_{J+1}-\delta)
    =W_J\sum_{k\ge J}U_k\left(\frac1{W_k}-\frac1{W_{k+1}}\right).
                                                                       \tag{2}
~~~

The weights in the last expression sum to one. Put $b_k=\log\log k$. If $U_k\le A+Bb_k$ for $k\ge J$, a second summation by parts bounds the weighted mean of the $b_k$ by $b_J+W_J\sum_{k>J}(b_k-b_{k-1})/W_k$. For $J\ge256$ this gives

~~~math
          S_J\le A+B\left(\log\log J+\log 2+\frac{128}{J}\right).
                                                                       \tag{3}
~~~

Indeed $W_J/W_k\le1$ up to $k=J^2$, and $b_{J^2}-b_J=\log 2$. For $k\ge2^{16}$ we have $\lceil\log_2(k+1)\rceil\le2k^{1/4}$, by differentiating the bound $\log_2 k+2\le2k^{1/4}$ on this interval. Summing over the final half of the indices gives $W_k\ge k^2/128$. Thus $W_J\le J^3$ and $b_k-b_{k-1}\le2/k$ bound the remaining sum by $256J^3\sum_{k>J^2}k^{-3}\le128/J$.

## A certificate at width 32 for an unbounded envelope

There is a concrete sufficient inequality already within the range of the computed coefficients. If

~~~math
       U_k-U_4\ \le\ \tfrac9{10}(\log\log k-\log\log4)
                           \qquad(k\ge5),
~~~

then $\delta>1/80$. Indeed $D_{32}=22$ gives $f_5=5/16$. Apply (2) at $J=5$. After subtracting $U_4$ and dividing by $W_5$, summation by parts bounds $f_5-\delta$ by $(9/10)K$, where

~~~math
          K=\sum_{k\ge5}\frac{\log\log k-\log\log(k-1)}{W_k}
               <\frac13 .
~~~

For $k>1024$, differentiation gives $\log_2 k+2\le3k^{1/4}$. Thus $W_k\ge k^2/648$ by summing its last half, and the tail of $K$ is at most $648/1024^2$. For the prefix write $k-1=2^a t$, $1\le t<2$, and $y=(t-1)/(t+1)$. Then $\log(k-1)\ge a(6931/10000)+2(y+y^3/3)$. The lower bound on $\log2$ follows by summing the first four terms of $`2\mathop{\mathrm{atanh}}(1/3)`$. The increasing function $L(x)=x-x^2/2+x^3/3$ bounds $\log(1+x)$ above for $x\ge0$. The following rational calculation rounds every upper summand upwards.

```python
from fractions import Fraction as F

def log_upper(x):
    return x - x*x/2 + x**3/3

weight = F(0)
scale = 10**10
prefix = 0
for k in range(2, 1025):
    weight += F(k*k, k.bit_length()**4)
    if k < 5:
        continue
    n = k - 1
    a = n.bit_length() - 1
    y = F(n - 2**a, n + 2**a)
    log_lower = a*F(6931, 10000) + 2*(y + y**3/3)
    increase = log_upper(log_upper(F(1, n))/log_lower)
    prefix -= (-scale*increase/weight) // 1

assert prefix == 3312490883
assert F(prefix, scale) + F(648, 1024**2) < F(1, 3)
```

## The arithmetic coefficient

The height estimate of Louboutin gives, for the actual catalogue,

~~~math
       \liminf_{i\to\infty}\frac{i^3 f_i}{(\log i)^3}
                           \ \ge\ \frac{9}{4(\log2)^4}.
~~~

When $D_{2^i}<2^{i-1}$ one has $f_i>1/2$. Otherwise use the degree $2^{i-1}\le d<2^i$ realizing the catalogue maximum, for which $\log_2 M<f_i$. In this range $\log\log d=\log i+O(1)$ and $\log d\le i\log 2$. The height bound applies to $\log M$ with its stated asymptotic coefficient since $\log(1+x)\sim x$ at zero. Also $v_i\sim(\log2)^4 i^2/(\log i)^4$. The integral comparison with $\sum 1/(i\log i)$ now gives [Louboutin's estimate as stated by Voutier, page 2](https://arxiv.org/pdf/1211.3110#page=2)

~~~math
     \liminf_{J\to\infty}
        \frac{\sum_{i=2}^J v_i f_i}{\log\log J}\ \ge\ \frac94 .       \tag{4}
~~~

If (1) fails, take $B$ strictly between its left side and $9/4$. Equation (3) applied under $\delta=0$ contradicts (4). More quantitatively, given a certified envelope as above, search $J\ge\max(256,J_0)$ for which

~~~math
  \frac{1}{W_J}\left[\sum_{i=2}^Jv_i f_i
       -A-B\left(\log\log J+\log2+128/J\right)\right]>0.              \tag{5}
~~~

Equation (4) guarantees termination, and (3) shows that this number bounds $\delta$ from below. Rational interval enclosures suffice for (5).

For $B<1/4$ there is also an a priori bound on the last catalogue, using the explicit height theorem rather than its asymptotic refinement. For $i\ge16$ the same degree split gives

~~~math
 v_i f_i\ \ge\ \frac1{4i\log i}
     \frac{(1-\log(2)/\log i)^3}{(1+\log(3)/\log i)^4}
 \ \ge\ \frac1{4i\log i}
       \left(1-\frac{3\log2+4\log3}{\log i}\right).
~~~

Indeed the explicit bound on $\log M$ has coefficient $1/4$, and $(i-1)\log2\ge i/2$, while $\lceil\log_2(i+1)\rceil\log2\le\log(3i)$. In the case $f_i>1/2$ the displayed lower bound follows from $\lceil\log_2(i+1)\rceil\le2\sqrt i$ and $1/32\ge1/(4i\log i)$ for $i\ge16$. The last inequality uses $1-(1-x)^3\le3x$ for $0\le x\le1$ and $1-(1+y)^{-4}\le4y$ for $y\ge0$. Integration of the two decreasing summands yields

~~~math
  \sum_{i=2}^Jv_i f_i
    \ \ge\ \tfrac14\log\log(J+1)
       -\tfrac14\left(\log\log16+
                    \frac{3\log2+4\log3}{\log15}\right)
    \ >\ \tfrac14\log\log(J+1)-1 .
~~~

Any integer $J\ge\max(256,J_0)$ with $(1/4-B)\log\log J>A+2+2B$ then certifies $\delta>1/W_J$ directly from the proposed all-scale envelope. This explicit case does not require running the catalogue search. [Voutier, theorem on page 3](https://arxiv.org/pdf/1211.3110#page=3)

It is enough to bound the budget on very sparse blocks. Put $J_n=2^{2^n}$. If $\delta=0$, then

~~~math
              \limsup_{n\to\infty}(U_{J_{n+1}}-U_{J_n})
                        \ \ge\ \tfrac94\log 2 .
~~~

In fact $U_J$ is increasing and $\log\log J_n=n\log2+\log\log2$, so restricting (1) to $J_n$ preserves the limsup. A strict upper bound $C<(9/4)\log2$ for every block after a specified starting index gives an all-scale envelope with $B=C/\log2$ by summation and monotonicity. Only the first block value is needed to determine $A$.

The coefficient in (1) is attained by an abstract decreasing dyadic sequence with the same height floor. For large $j$ take $F_j=2^{-j}\lceil 2^j C(\log j)^3/j^3\rceil$ with $C=9/(4(\log2)^4)$, and use $F_j=1$ on a sufficiently long initial segment. The ceiling and the monotonicity of $(\log j)^3/j^3$ give $F_{j+1}\le F_j$. Then $\sum_{i=2}^Jv_i F_i\sim(9/4)\log\log J$ and $W_J F_{J+1}=O(1/\log J)$ since $W_J\sim(\log2)^4J^3/(3(\log J)^4)$ by summation. Equation (2) gives $U_J/\log\log J\to9/4$ for this sequence. A further improvement for the arithmetic catalogue would require another property of its coefficients.
