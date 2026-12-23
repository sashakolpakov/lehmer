# Summing the loss on shortening a minimizing word

The [series of Abel averages](an-abel-mean-that-detects-the-number-of-neutral-roots.md#the-series-of-averages-at-consecutive-minima) bounds the logarithmic drops of the minimum binary rate up to absolute factors and a shift of index. Here a sum over **short changes of length** gives leading coefficient one. The errors are absolutely summable, even after taking a worst case over all minimizing inputs. One can also enlarge the alphabet at the shorter length. The whole cost of that enlargement is summable.

## The finite counts

At each integer length $n$ use primes $p$ of $n^3$ bits and elements $x$ of multiplicative order at least $n^3$. Write

~~~math
  S_j(a;p,x)=\ln\#\left\{\sum_{t=0}^{j-1}b_t x^t\bmod p:
                                b_t\in\{0,\ldots,a\}\right\},
    \qquad F(n)=\min_{p,x}S_n(1;p,x),\qquad r(n)=F(n)/n .
~~~

Call any input attaining this minimum a winner at $n$. Write $`s_i=r(2^i)`$ and $`d_i=\ln(s_i/s_{i+1})`$. The rates $`s_i`$ are eventually nonincreasing by [transfer to algebraic units](two-nearly-smallest-ordinary-readings-in-one-prime-cycle.md#the-minimum-over-units) and concatenation. In particular $`d_i\ge0`$ at large indices. We omit initial indices where the input sets might be empty.

At stage $i$ put $N=2^i$. Fix a small absolute $\beta>0$ as specified below and let $`L_i`$ be the smallest power of two at least $`s_i^{-\beta}`$, capped at $N$. Put $`h=N/L_i`$. Use the lengths

~~~math
        n=N+jh,\qquad 1\le j\le L_i .
~~~

At each such $n$ choose a winner. Suppress the input in the notation. Shorten the word by $h$ and compare the two rates at the **same** prime and multiplier,

~~~math
     U_{i,j}(a)=\frac{n S_{n-h}(a)}{(n-h)S_n(1)}-1,\qquad
     y_{i,j}=\ln\frac{r(n-h)}{r(n)}.                                  \tag{1}
~~~

Here $`y_{i,j}`$ compares two different optimization problems. Only $`U_{i,j}`$ is needed for the test.

**Theorem.** For all sufficiently large $I$ with $`s_I`$ sufficiently small,

~~~math
 \boxed{\displaystyle
   \sum_{i\ge I}\sum_{j=1}^{L_i}
    \max_{\substack{\text{winners at }n
                    \\ 1\le a\le\exp(s_i^{-\beta})}}
     |U_{i,j}(a)-y_{i,j}|\ll s_I^\beta .}                              \tag{2}
~~~

The same estimate holds with $`U_{i,j}(a)`$ replaced by its positive part. We may take any fixed $`0<\beta\le\delta/3`$, where $`0<\delta<1`$ is an exponent in the [supporting line theorem (1)](a-supporting-line-at-every-ordinary-minimum.md#one-slope-for-all-lengths-and-alphabets). Constants may depend on that choice.

Put $`W_i=\sum_j(U_{i,j}(a))_+`$ with any of the permitted choices, independently at each point. Since $`\sum_j y_{i,j}=d_i`$, for every $J\ge I$ we have

~~~math
       \boxed{\displaystyle
        \sum_{i=I}^J W_i=\ln\frac{s_I}{s_{J+1}}+O(s_I^\beta).}         \tag{3}
~~~

The coefficient error in this formula has a stronger property. For complex $`|z|\le1`$,

~~~math
       \left|\sum_{i\ge I}(W_i-d_i)z^{i-I}\right|\ll s_I^\beta         \tag{4}
~~~

by absolute convergence. In particular for $`0\le z<1`$,

~~~math
        \sum_{i\ge I}W_i z^{i-I}
        =(1-z)\sum_{i\ge I}z^{i-I}\ln\frac{s_I}{s_{i+1}}
                       +O(s_I^\beta).                                \tag{5}
~~~

The bound on the absolute error holds even if both nonnegative series become unbounded as $z$ tends to one.

## A concave upper bound for the minimum

The next construction uses a supporting line for each individual winner. The winner itself can change arbitrarily often. We work on the tail starting at $`N_0=2^I`$. For $N\le n\le2N$, monotonicity of $F$ and concatenation at a unit minimizing at $N$ give

~~~math
                   s_i/2\le r(n)\le2s_i .
~~~

Thus we can apply the supporting line theorem throughout the tail. Also $`s_i\gg(\ln i/i)^3`$ by the cited transfer result, so $`L_i\asymp s_i^{-\beta}`$ and the cap is inactive. Write $`\Delta_n=r(n)-r(2n)\ge0`$.

For each $`n\ge N_0`$ take a supporting line from that theorem with sufficiently large absolute error allowance,

~~~math
            \lambda_n(t)=F(n)+(t-n)b_n+C n r(n)^\delta\Delta_n .
~~~

The slope $`b_n`$ is nonnegative. By using an algebraic winner, $`\lambda_n(t)\ge F(t)`$ for every integer $`t\ge N_0`$ by transfer at $t$. Also $`\lambda_n(0)\ge0`$. For real $t\ge0$ take $`G(t)=\inf_{n\ge N_0}\lambda_n(t)`$. It is nonnegative, nondecreasing and concave, so $g(t)=G(t)/t$ is nonincreasing for $t>0$. At every integer $n$ on the tail,

~~~math
           0\le e(n):=\ln\frac{g(n)}{r(n)}
                        \le C r(n)^\delta\,\frac{\Delta_n}{r(n)} .
                                                                         \tag{6}
~~~

We need the cost of this replacement **uniformly within each doubling interval**. Define

~~~math
      B_i=\ln\frac{g(2^i)}{g(2^{i+1})},\qquad
      P_i=\sup_{2^i\le n\le 2^{i+2}}
                   r(n)^\delta\,\frac{\Delta_n}{r(n)} ,
~~~

taking integer $n$. For $`0\le\gamma<\delta`$,

~~~math
       \boxed{\displaystyle
         \sum_{i\ge I} s_i^{-\gamma} P_i\ll_\gamma s_I^{\delta-\gamma}.}
                                                                         \tag{7}
~~~

Indeed $1-u\le-\ln u$ gives

~~~math
 \frac{\Delta_n}{r(n)}
    \le \ln\frac{g(n)}{g(2n)}+e(2n).
~~~

Since $r(2n)\ge r(n)/2$ and $`r(n)\le2s_i`$ on the indicated interval, it follows that

~~~math
      P_i\le C_1s_i^\delta(B_i+B_{i+1}+B_{i+2})+\tfrac12 P_{i+1}
~~~

by choosing $`s_I`$ sufficiently small. Iteration is legitimate since $`P_i`$ is bounded. Multiply by $`s_i^{-\gamma}`$ and sum. For $k\ge0$ one has $`s_i^{-\gamma}\le s_{i+k}^{-\gamma}`$, so exchanging nonnegative sums bounds the result by a constant times $`\sum_{i\ge I}s_i^{\delta-\gamma}B_i`$. For any $a>0$,

~~~math
         \sum_{i\ge I}s_i^a B_i\ll_a s_I^a .                          \tag{8}
~~~

To see this, $`g(2^i)\asymp s_i`$ by (6), and its ratio to the next value is in $[1,2]$ by monotonicity of $g$ and $G$. Thus each term is at most a constant times $g(2^i)^a-g(2^{i+1})^a$. This proves (7).

## One interval of lengths

Suppress $i$, put $`L=L_i`$, and use the points $`t_j=N+jh`$ through $j=L+1$. Put

~~~math
          z_j=\ln\frac{g(t_{j-1})}{g(t_j)}\ge0 .
~~~

The first $L$ values sum to $`B_i`$. The last one satisfies

~~~math
                 z_{L+1}\ll B_{i+1}/L .                              \tag{9}
~~~

In fact, for $t=2N$ concavity on $[t,2t]$ gives $g(t+h)\ge g(t)-\frac{2h}{t+h}(g(t)-g(2t))$. Use $g(t+h)\ge g(t)/2$ to take logs.

For any choice at $`n=t_j`$ with $1\le j\le L$ we claim

~~~math
          z_j-O(P_i)\le U_{i,j}(a)
              \le(1+C/L)z_{j+1}+O(s_i^{-\beta}P_i).                 \tag{10}
~~~

For the lower bound, $`S_{n-h}(a)\ge F(n-h)`$ by lifting the binary partition through length $n$ and minimizing over units. Thus $`U_{i,j}(a)\ge\exp(y_{i,j})-1\ge y_{i,j}`$, and (6) gives $`|y_{i,j}-z_j|\ll P_i`$. For the upper bound, use (1) of the supporting line theorem at both $n-h$ with alphabet through $a$ and $n+h$ with binary digits. The slope cancels. Since $`S_{n+h}(1)\ge F(n+h)`$ by the same partition lift,

~~~math
      U_{i,j}(a)\le\frac{n+h}{n-h}
             \left(1-\frac{r(n+h)}{r(n)}\right)
                             +O(s_i^{-\beta}P_i).
~~~

The fraction outside parentheses is at most $1+2/L$. The term in parentheses is at most $`z_{j+1}+e(n+h)`$ by the inequality for the log used in (7). This proves (10).

In particular for either the original $`U_{i,j}(a)`$ or its positive part, denoted by $U$, the negative part of $`U-z_j`$ is $`O(P_i)`$. Adding twice that negative part to $`U-z_j`$ gives

~~~math
        |U-z_j|\le(1+C/L) z_{j+1}-z_j+O(s_i^{-\beta}P_i).
~~~

This upper bound is independent of the choice. Thus the sum of the maxima in (2) at stage $i$ is

~~~math
             \ll \frac{B_i+B_{i+1}}{L_i}+L_i s_i^{-\beta}P_i
                                                                         \tag{11}
~~~

by (9). Since $`s_i\le 2s_{i+1}`$, (8) at $a=\beta$ sums the first term. Apply (7) at $\gamma=2\beta$ to the other term. We have $\delta-2\beta\ge\beta$, which proves (2). Equations (3)–(5) follow by summation, using $`s_i\gg(\ln i/i)^3`$ for convergence at real $`z<1`$ in (5).

## What still has to be controlled

There are two distinct costs in (1). The cost of using a winner from the wrong length and of changing the digits satisfies

~~~math
 \boxed{\displaystyle
  \sum_{i\ge I}\sum_{j=1}^{L_i}
      \max_{\text{allowed choices}}
        \ln\frac{S_{n-h}(a)}{F(n-h)}
                \ll s_I^\beta .}                                     \tag{12}
~~~

Indeed the logarithm is nonnegative and equals $`\ln(1+U_{i,j}(a))-y_{i,j}\le U_{i,j}(a)-y_{i,j}`$. In (12) the numerator and denominator inside the logarithm are themselves log counts.

The outstanding cost is already present for **binary** inputs at one and the same winner. A finite test using no exponent from the supporting line theorem is obtained by replacing $`L_i`$ above by the smallest power of two at least

~~~math
                  (1+\ln(1/s_i))^2 ,
~~~

still capped at $N$, and using $a=1$. With this rule set

~~~math
     W_i^{\rm bin}=\sum_{j=1}^{L_i}
          \max_{\text{winners at }n}
                       \left(\frac{n S_{n-h}(1)}{(n-h)S_n(1)}-1\right)_+ .
~~~

Then

~~~math
   \sum_{i\ge I}|W_i^{\rm bin}-d_i|
                \ll \frac{1}{1+\ln(1/s_I)} .                         \tag{13}
~~~

In (11) the second term is now $`L_i P_i`$, summed by (7) with $\gamma=\delta/2$. To sum the first, put $`x_i=\ln(1/g(2^i))`$. Then $`B_i=x_{i+1}-x_i\le\ln2`$ and $`L_i\asymp(1+x_i)^2`$. Integrating $(1+x)^{-2}$ on these intervals proves (13).

Consequently uniform exponential growth is equivalent to the existence of an integer $q\ge1$ with

~~~math
              \boxed{\displaystyle
               \sum_{i:\ q s_i\le\ln2} W_i^{\rm bin}<\infty .}       \tag{14}
~~~

Under growth the rates are bounded below eventually by [the unit criterion](../2026-12-22/a-summable-comparison-on-a-single-prime-cycle.md#identifying-the-minima) and the transfer above, so a sufficiently large $q$ keeps only finitely many indices. Under failure $`s_i\to0`$. Every cutoff then includes a full tail and (13) gives divergence by telescoping the $`d_i`$. The maximum can be replaced throughout by a minimum, or by a choice of a single winner. The estimate (12) controls the cost of switching between winners. It leaves the series in (14) open.
