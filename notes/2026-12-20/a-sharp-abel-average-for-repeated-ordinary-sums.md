# A sharp Abel average for repeated ordinary sums

For a prime $p$ of bit length $n$ let $A$ be the ordinary subset sums of the first $n$ powers of $x$, starting with $1$, where the order of $x$ is at least $n$. Write $mA$ for $m$ copies added together. Put

~~~math
   g_m=\ln\frac{|(m+1)A|}{|mA|},\qquad
   f_m=\min_{\varnothing\ne Y\subseteq mA}
                     \ln\frac{|Y+A|}{|Y|},\qquad m\ge1 .
~~~

In particular $0\le f_m\le g_m$, and $f_m$ is nonincreasing. The two generating functions

~~~math
                     G(z)=\sum_{m\ge1}g_m z^m,\qquad
                     F(z)=\sum_{m\ge1}f_m z^m
~~~

are polynomials, since $mA$ eventually fills the group. Only $G$ uses whole-set counts alone. For either polynomial use the Abel average

~~~math
    \mathcal A_b(G)=\frac{e^{-1/b}}b G'(e^{-1/b})
                   =\sum_{m\ge1}\frac mb e^{-m/b}g_m .
~~~

The normalization averages the scaled increments $m g_m$ with weights summing to $1+O(1/b)$.

## One value and a converse at the same prime

Let $b\to\infty$ be real, $L=\ln b$ and $L=o(n)$. Write $h$ for the infimum of log Mahler measures of nontorsion algebraic units. Then

~~~math
  \boxed{\displaystyle
    \lim_{n\to\infty}\max_{p,x}\frac{L}{n}\mathcal A_b(G)
      =\lim_{n\to\infty}\max_{p,x}\frac{L}{n}\mathcal A_b(F)
      =\ln2-h .}                                                       \tag{1}
~~~

Thus any absolute saving from $\ln2$ in the first maximum, even along a subsequence, would prove uniform exponential growth. It suffices to use $b=n$, so the polynomial and evaluation point involve only the finite input. The same limits hold after the [deletions permitted for the graph test](two-disjoint-choices-after-adding-one-copy.md#sharp-thresholds), including $O(n/L)$ exceptional multipliers at each retained prime.

The following pointwise comparison makes the Tauberian direction quantitative. Put

~~~math
          b_-=\lfloor b/L^{10}\rfloor,\qquad
          b_+=\lceil b L^{10}\rceil .
~~~

For every generating list of $n$ elements at a prime of bit length $n$, using its subset sums and all sufficiently large $b$,

~~~math
 \boxed{\displaystyle
   b_+ f_{b_+}-O(n/L^{3/2})
       \le\mathcal A_b(F)\le\mathcal A_b(G)
       \le b_- f_{b_-}+O(n/L^{3/2}).}                                  \tag{2}
~~~

The constants are absolute. In particular large growth on average for the full sets forces expansion of **every subset** at the smaller scale. Both scales have logarithm asymptotic to $L$.

There is a converse without any scale change for sequences approaching the maximum of the average of $F$. On eligible power lists,

~~~math
  \frac{L}n\mathcal A_b(F)\longrightarrow\ln2-h
    \quad\Longrightarrow\quad
  \frac{L}n\lfloor a b\rfloor f_{\lfloor a b\rfloor}
                   \longrightarrow\ln2-h\quad\text{for every }a>0.    \tag{3}
~~~

We prove (3) using monotonicity of $f_m$. For $G$ we get convergence of each interval sum on the original scale,

~~~math
   \frac{L}n\mathcal A_b(G)\longrightarrow\ln2-h
     \quad\Longrightarrow\quad
   \frac{L}n\ln\frac{|\lfloor t b\rfloor A|}{|\lfloor s b\rfloor A|}
               \longrightarrow (\ln2-h)\ln(t/s)
                                  \quad(0\lt s\lt t<\infty).               \tag{4}
~~~

No monotonicity of $g_m$ is used.

## An interval estimate and the Abel average

For the lattice of relations write $r(v)$ for the right derivative of the minimum $B_v$ in the [doubling proof](the-largest-doubling-of-repeated-ordinary-subset-sums.md#one-lattice-for-the-full-doubling). It is nonincreasing and $0\le r(v)\le\ln p/v$ for $v>0$. Work first on the integer interval

~~~math
                       I=[b/L^4,\,4b\ln L]\cap\mathbb Z .
~~~

For $[u,v)\cap\mathbb Z\subseteq I$ with $u<v$ positive integers, [(5)–(7) of that proof](the-largest-doubling-of-repeated-ordinary-subset-sums.md#a-small-exceptional-set-of-coordinates-in-each-fiber) give

~~~math
  \begin{aligned}
     \sum_{m=u}^{v-1} g_m
        &\le r(\ln u-2\ln\ln u)
                     \ln\frac{v+1}{u(1-1/\ln u)}+O(n/L^3)
        \\ &\le r(L-7\ln L)\sum_{m=u}^{v-1}\frac1m +O(n/L^2).
  \end{aligned}                                                       \tag{5}
~~~

Use $\ln u\ge L-4\ln L$ and $\ln(v/u)\le\sum_{m=u}^{v-1}1/m$. In the other direction the [minimum expansion estimate (5)](two-disjoint-choices-after-adding-one-copy.md#the-minimum-expansion-at-every-scale) gives throughout $I$

~~~math
                 m f_m\ge r(L+4\ln L)-O(n/L^{3/2}).                   \tag{6}
~~~

The weights $w_m=(m/b)e^{-m/b}$ are unimodal, so every upper level set inside $I$ is an interval. Integrate (5) over these levels from zero to $1/\mathrm e$. The additive error is paid only once. Outside $I$ the weights are $O((\ln L)/L^4)$, while $\sum g_m=\ln p-\ln|A|$. Also $\sum_{m\in I} w_m/m=1+O(L^{-4})$ by geometric summation. Using (6) we get

~~~math
    r(L+4\ln L)-O(n/L^{3/2})
     \le \mathcal A_b(F)\le\mathcal A_b(G)
     \le r(L-7\ln L)+O(n/L^2).
~~~

Apply the minimum expansion estimate once more at $b_+$ for the left side and $b_-$ for the right side. Indeed $\ln b_+-3\ln\ln b_+\ge L+4\ln L$ and $\ln b_-+2\ln\ln b_-\le L-7\ln L$ eventually. This proves (2). The [sharp limit for minimum expansion](two-disjoint-choices-after-adding-one-copy.md#sharp-thresholds) now proves (1), including its assertion about deletions.

## Recovering individual scales

Let $D=\ln2-h$. On the power lists we have $L r(L-7\ln L)/n\le D+o(1)$ by the [degree estimate (9)](the-largest-doubling-of-repeated-ordinary-subset-sums.md#comparing-the-two-caps-and-all-earlier-ones). Use $a_m=g_m$ or $a_m=f_m$. On any fixed interval $0<s<t<\infty$, (5) therefore gives

~~~math
             \frac Ln \sum_{sb\le m\lt tb} a_m
                          \le D\ln(t/s)+o(1).
~~~

If the corresponding normalized Abel average tends to $D$, this inequality must be asymptotically an equality. Indeed take out the interval in the weighted sum. On the remaining part of $I$ each upper level set is now at most two intervals, so the same upper bound by the weighted harmonic sum holds with $o(1)$ normalized error. On the removed interval first subtract a fixed positive lower bound for $w_m$, for example half the minimum of $y e^{-y}$ on $[s,t]$. The residual nonnegative weights there also have interval upper level sets. Thus any fixed deficit in the displayed unweighted inequality would give a fixed deficit in the normalized Abel average. This proves the assertion for either sequence. Moving either endpoint by one changes the normalized sum by $o(1)$ by (5) on a singleton. Telescoping for $g_m$ proves (4).

For $f_m$ put $j=\lfloor ab\rfloor$ and use the intervals from $j$ to $(1+\eta)j$ and from $(1-\eta)j$ to $j$, with $0<\eta<1$. Monotonicity bounds the lower and upper limits of $Lj f_j/n$ respectively from below and above by

~~~math
           D\,\frac{\ln(1+\eta)}{\eta},
           \qquad D\,\frac{-\ln(1-\eta)}{\eta}.
~~~

Send $\eta$ to zero to prove (3). The estimates determine the sharp constant in terms of $h$. Establishing that it is strictly smaller than $\ln2$ remains open.
