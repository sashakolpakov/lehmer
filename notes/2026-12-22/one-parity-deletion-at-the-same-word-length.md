# One parity deletion at the same word length

The [resampling approach](how-much-of-one-coordinate-can-zero-relations-capture.md#a-positive-lower-bound-for-the-same-experiment) leaves a large ratio between the proved and required lengths. We show that one can keep the length **exactly the same** and ask only what happens on deleting the odd powers.

## A single finite comparison

Let $p$ be an $n$-bit prime, $`y\in\mathbb F_p^\times`$ of order above $p^{1/4}$, and $m$ an even integer in $[n/\ln^4 n,n]$. For $k\ge1$ let

~~~math
       Y(m,y;k)=
        \left\{\sum_{i=0}^{m-1}c_i y^i: c_i\in\{0,\ldots,k\}\right\}.
~~~

Use natural logarithms. Let $R(m,y;j)$ be the following number.

1. Choose a uniform ordered word of length $j$ on $[0,m)$, with repetitions allowed. Observe its sum of powers of $y$.
2. Choose independently and uniformly from the ordered words of that length with this sum.
3. Cancel common indices with multiplicity. Take the expected fraction of the original word left over.

Compare two experiments with the **same** $j$. Write

~~~math
    R=R(m,y;j),\quad R'=R(m/2,y^2;j),\quad
    t=j/m,\quad b=\ln(1/t),\quad
    \sigma=\frac{\ln |Y(m,y;1)|}{m}.
~~~

Consider only inputs satisfying

~~~math
 \begin{aligned}
       \ln |Y(m,y;m)|-\ln|Y(m/2,y^2;1)|&\le(\ln m)^2,
            \\ tb/5\le\sigma&\le1/b,\qquad
                    R\ge \frac{tb}{16\sigma}.
 \end{aligned}                                                       \tag{1}
~~~

**Open sufficient inequality.** For an absolute $C$, at all sufficiently large $n$ and $b$,

~~~math
   \boxed{\displaystyle
         R'\ge \left(1-\frac{\ln2}{b}\right) R-Ctb .}               \tag{2}
~~~

Here $`b/\ln2=\log_2(m/j)`$ decreases by exactly one. Equivalently we ask how much the fraction changed, divided by this logarithm, can decrease. The additive term in the normalized comparison is $O(t)$.

We prove that (2) implies uniform exponential growth. More precisely, if growth fails there are inputs satisfying (1) with $n,b\to\infty$ and

~~~math
      \frac{(1-(\ln2)/b)R-R'}{tb}\longrightarrow+\infty.             \tag{3}
~~~

The proof includes a lower bound for the **total** decrease along successive halvings, so an averaged comparison suffices as well.

## Choosing powers with no degree loss

If uniform growth fails, we have [units of arbitrarily small positive log Mahler measure](a-two-radius-test-at-an-arbitrarily-slowly-growing-position.md#moving-the-test-towards-the-start). We can take a sequence of strict degree records $\alpha$ with $H=\ln M(\alpha)\to0$. Indeed at bounded degree there are only finitely many units with measure at most two, by bounding elementary symmetric functions. At a strict record [no quotient of distinct conjugates is torsion](the-prime-power-images-of-a-degree-record.md#strict-records-and-ordinary-binary-sums), so $\alpha^q$ has degree $d=\deg\alpha$ and log measure $qH$ for every positive integer $q$.

Write $L=\ln(1/H)$ and choose the largest power of two $Q\le 1/(H\ln L)$. Take [arbitrarily large reducing primes](../2026-12-21/the-degree-and-measure-forced-by-one-large-sampling-probability.md#reductions-with-growing-degree) with $x$ the reduction of $\alpha$ and order above $p^{1/3}$. We may require

~~~math
       Q\le(\ln n)^3,\qquad d\le\sqrt{\ln n},\qquad
       w=Q\lfloor n/Q\rfloor,\qquad j=\lceil 4wH/L\rceil .
~~~

Choose $n$ large enough for $wH/L\to\infty$. For $q=1,2,4,\ldots,Q$ take $`m_q=w/q`$ and $`y_q=x^q`$, and denote the quantities above by subscripts $q$. The order is at least $p^{1/3}/Q>p^{1/4}$ eventually and $`m_q\ge n/\ln^4 n`$. For $`q<Q`$ the width is even.

All equalities on these lists with digits from zero to $`m_q`$ agree exactly between $\alpha^q$ and $`y_q`$. Indeed a nonzero difference has log absolute norm at most $`wH+2d\ln n<\ln p`$. This also gives exact agreement of the resampling experiments, since $`j<m_Q`$ eventually.

## How little support can be lost

Uniformly over the chosen strides,

~~~math
         wH\ \le\ \ln |Y(m_q,y_q;1)|
           \ \le\ \ln |Y(m_q,y_q;m_q)|
           \ \le\ wH+O(d\ln n).                                      \tag{4}
~~~

The upper bound follows by counting embedding boxes. In each embedding taking $\alpha$ to $\gamma$, a value has magnitude at most $`n^2\max(1,|\gamma|)^w`$. Divide real coordinates and both components of one embedding of each complex pair into intervals of length $1/3$. Two distinct algebraic integers in the same box would have difference of absolute norm below one. The log number of boxes has the indicated bound.

In particular the binary log support per site is uniformly $o(1)$, since $QH\le 1/\ln L$. Apply the [binary support bound for the actual gcd](../2026-12-19/the-peak-pays-for-the-entire-excess-of-a-single-binary-reading.md#passing-to-support-for-the-actual-gcd) at the unit $\alpha^q$. It gives log support at least the width times the log Mahler measure of the common divisor of the minimizing rows. That divisor vanishes at $\alpha^q$ and has log measure at least $qH$. This proves the lower bound in (4).

Thus for every $`q<Q`$ the log loss in (1) is at most $`O(d\ln n)=o((\ln m_q)^2)`$. Also $`\sigma_q\sim qH`$ and $`t_q\sim 4qH/L`$ uniformly. We have

~~~math
    b_1=L+\ln L-\ln4+o(1),\qquad
    b_Q=\ln L+\ln\ln L+O(1),\qquad
    b_{2q}=b_q-\ln2 .
~~~

Consequently $`t_q b_q/5\le \sigma_q`$ eventually. Since $`q b_q`$ increases up to $Q$, for $q\le Q/2$ we have $`\sigma_q b_q\le 1/2+o(1)`$. This proves all the size conditions simultaneously.

## The two ends of the sequence

At the first list the [positive resampling bound (6)](how-much-of-one-coordinate-can-zero-relations-capture.md#a-positive-lower-bound-for-the-same-experiment) gives

~~~math
               R_1\ge 1-\frac{\sigma_1}{t_1 b_1}-o(1)
                          =3/4-o(1).
~~~

At the last list put $h=QH\asymp1/\ln L$. We have $`t_Q\sim 4h/L=o(h^{2-1/48})`$. The [proportional estimate (7)](amplifying-changes-at-one-position-by-averaging-subwords.md#a-proportional-bound-on-arbitrary-sets) for $\alpha^Q$, averaged over positions, gives

~~~math
 \begin{aligned}
       R_Q&\ll t_Q h^{-2+1/24}\ln^2(1/h)
          \\ &\ll\frac{(\ln L)^{23/24}(\ln\ln L)^2}{L}
             =o\left(\frac{b_Q}{L}\right).
 \end{aligned}                                                       \tag{5}
~~~

This is where the improvement in the exponent of $h$ matters. An exponent of $-2$ with the same logarithmic factor would not give (5) for this choice of $Q$.

Stop at the first $`q_*`$ for which $`R_{q_*}/b_{q_*}<1/(2L)`$. It exists by (5), and $`q_*>1`$. At every earlier stride,

~~~math
        \frac{R_q}{b_q}\ge\frac1{2L}>
             \frac{t_q}{16\sigma_q},
~~~

so all the tests through this first drop meet (1). We conclude that

~~~math
  \boxed{\displaystyle
     \sum_{\substack{q\lt q_*\\q\ {\rm dyadic}}}
          \left(\frac{R_q}{b_q}-\frac{R_{2q}}{b_{2q}}\right)
                  \ge (1/4-o(1))/L.}                               \tag{6}
~~~

In contrast, $`\sum_{q<q_*}t_q\le t_Q=O(1/(L\ln L))`$ over these same strides. Since $`b_{2q}/b_q\to1`$ uniformly, at some step the ratio on the left of (3) is $\gg\ln L$. This proves (3). In fact replacing $Ctb$ in (2) by $Ctb^{2-\epsilon}$ for any fixed $`0<\epsilon<1`$ still suffices. Indeed writing $q=Q/2^i$,

~~~math
      \sum_{q\lt Q} t_q b_q^{1-\epsilon}
        \le t_Q\sum_{i\ge1} 2^{-i}(b_Q+i\ln2)^{1-\epsilon}
        \ll t_Q b_Q^{1-\epsilon}=o(1/L)
~~~

for the dyadic sum. It is the control of multiplicities after the parity restriction in (2) that remains to be proved.

## Allowing an error of order the rate times the squared logarithm

In fact (2) can be weakened to

~~~math
       \boxed{\displaystyle
          R'\ge (1-(\ln 2)/b)R-Ctb^\beta,\qquad
                              1\le\beta<47/23}                       \tag{7}
~~~

for any one fixed exponent in that interval, in particular $\beta=2$. Choose a fixed $a$ with $`\max(1,\beta-1)<a<24/23`$ and take $Q$ the largest power of two at most $1/(H(\ln L)^a)$. Now

~~~math
    b_Q=\ln L+a\ln\ln L+O(1),\qquad
    R_Q\ll L^{-1}(\ln L)^{23a/24}(\ln\ln L)^2=o(b_Q/L).
~~~

Indeed $h=QH\asymp(\ln L)^{-a}$ still gives $`t_Q=o(h^{2-1/48})`$, and $`\sigma_q b_q=o(1)`$ uniformly. All the other hypotheses and the stopping argument are unchanged. The normalized error sum is now

~~~math
      \sum_{q\lt Q}t_q b_q^{\beta-1}
          \ll_\beta t_Q b_Q^{\beta-1}
          \ll L^{-1}(\ln L)^{\beta-1-a}
          =o(1/L),
~~~

again summing dyadically. This contradicts (6) if (7) holds. In the case $\beta=2$ the normalized error is of the order of the elementary entropy bound $t\ln(1/t)$ per site.
