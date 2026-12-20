# Smoothing a boundary test and allowing exceptional mass

For a list $x_1,\ldots,x_n$ in a finite abelian group $G$ let $A$ be its set of ordinary subset sums. Use the notation

~~~math
 \begin{aligned}
 b_z(Y)&=|(Y+z)\setminus Y|/|Y|,\qquad
 \partial Y=\sum_i |(Y+x_i)\setminus Y|,
 \\ \rho(X)&=\min_{\varnothing\ne Y\subseteq X}\partial Y/|Y|,\qquad
 \rho_j=\rho(jA).
 \end{aligned}
~~~

We use the [comparison between edge and set expansion](a-sharp-edge-boundary-threshold-for-the-cayley-graph-of-the-powers.md#a-finite-comparison-with-a-shift-of-one).

## Varying all the step lengths

For every nonempty $Y\subseteq mA$ and all integers $1\le k_i\le k$,

~~~math
              \boxed{\displaystyle
          \sum_i\frac{b_{k_i x_i}(Y)}{k_i}\ge\rho_{m+k-1}.}           \tag{1}
~~~

In particular one may minimize each summand over a different length after seeing the set.

For a probability $\mu$ put

~~~math
      \mathcal V(\mu)=\frac12\sum_i\|\mu-\mu(\cdot-x_i)\|_1 .
~~~

Let $\mu$ be the law of a uniform point of $Y$ plus $\sum_i U_i x_i$ where the $U_i$ are independent uniform digits in $`\{0,\ldots,k_i-1\}`$, independent of the point. Telescoping in digit $i$ and using contraction under convolution in the other digits gives

~~~math
          \mathcal V(\mu)\le\sum_i b_{k_i x_i}(Y)/k_i.                 \tag{2}
~~~

For $`Y_t=\{y:\mu(y)>t\}`$, summing the integral of each edge indicator gives

~~~math
      \mathcal V(\mu)=\int_0^\infty\partial Y_t\,dt,\qquad
      1=\int_0^\infty |Y_t|\,dt .
~~~

Since $\mu$ is supported in $(m+k-1)A$, this proves (1).

For the power lists with maximal normalized Abel average $\ln2$ at scale $m$, assume $m\to\infty$ and $\ln m=o(n)$, and put $B=\ln p/(m\ln m)$. By the [edge threshold](a-sharp-edge-boundary-threshold-for-the-cayley-graph-of-the-powers.md#a-threshold-using-only-the-edges-of-the-powers), the right side of (1) is $(1+o(1))B$ whenever $k=o(m)$. The [upper bound on the whole set (1)](directional-boundaries-and-the-lengths-of-gaps-in-ordinary-sumsets.md#finite-comparison-at-one-cap) gives $\sum_i b_{x_i}(mA)\le(1+o(1))B$. Therefore

~~~math
        \sum_i\min_{1\le l\le k}\frac{b_{l x_i}(mA)}{l}
                   =(1+o(1))B \qquad(k=o(m)).                        \tag{3}
~~~

In particular the [gap and Fourier conclusions (5)–(8)](directional-boundaries-and-the-lengths-of-gaps-in-ordinary-sumsets.md#the-fourier-coefficients-count-short-gaps-exactly) extend to **every** $k=o(m)$, even if $B$ grows. Indeed in the notation there $H_m(2k)/(2k)\sim P_m\sim B$, whereas $H_m(2k)\le kP_m+kQ_m(k+1)$ by monotonicity. Thus $Q_m(k+1)\sim P_m$.

## A bound allowing mass outside the domain

Now let $\mu$ be any probability on $G$ with $\mu(X)\ge1-\epsilon$ for a nonempty $X\subseteq G$. For any $\lambda>0$ set

~~~math
       R=\min_{\varnothing\ne Y\subseteq G}
                 \frac{\partial Y+\lambda|Y\setminus X|}{|Y|}.
~~~

Then $R\le\mathcal V(\mu)+\lambda\epsilon$ by integration over the level sets. If $R<\lambda$, for every positive integer $j$ we have

~~~math
 \boxed{\displaystyle
     \min_{\varnothing\ne Z\subseteq X}\ln\frac{|Z+jA|}{|Z|}
                   \le j R+\ln\frac{1}{1-R/\lambda}.}                 \tag{4}
~~~

In fact a single $Z$ works for all $j$. Thus a small tail in probability can be allowed without paying the degree of the graph times the tail probability.

To prove this take a minimizing $Y$ and set $Z=Y\cap X$. We have $|Z|\ge(1-R/\lambda)|Y|$. For every $W\subseteq Y$ the minimum implies

~~~math
       \partial Y-\partial W
          \le R|Y\setminus W|-\lambda|(Y\setminus W)\setminus X|
          \le R|Y\setminus W| .                                      \tag{5}
~~~

We need the same estimate on a subdivided grid. Use the [grid of (4)–(5)](a-sharp-edge-boundary-threshold-for-the-cayley-graph-of-the-powers.md#subdividing-the-grid) with $N$ subdivisions, domain $X^{(N)}$ and penalty $\lambda/N$. Its minimum is $R/N$, attained on $Y^{(N)}$. Indeed count the exits along $Ne_i$ and the penalty on each slice at fixed remainders. Their sum is at least $R$ times the total size. The long exits cost at most $N$ times the unit exits, and the lift of $Y$ gives equality after division by $N$.

Thus (5) holds on the grid for $Y^{(N)}$ with $R/N$ in place of $R$. By submodularity every finite union of its translates has boundary at most $R/N$ times its size. When adding a translate apply (5) to its intersection with the previous union, after translating back. The [interpolation proof of (7)](a-sharp-edge-boundary-threshold-for-the-cayley-graph-of-the-powers.md#integrating-the-two-bounds) now gives $|Y+jA|\le e^{j R}|Y|$ at every $j$. Since $Z+jA\subseteq Y+jA$, this proves (4).
