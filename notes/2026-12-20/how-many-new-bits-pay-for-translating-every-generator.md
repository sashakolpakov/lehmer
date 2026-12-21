# How many new bits pay for translating every generator?

Let $p$ be an odd prime, $n=\lceil\log_2p\rceil$ and $x$ a multiplier of order at least $n$ in $\mathbb F_p^\times$. Use the ordinary binary sums

~~~math
          A_m=\sum_{0\le i\lt m}\{0,x^i\},
         \qquad T_m=\sum_{0\le i\lt m}\{0,x^i-1\}.
~~~

We compare translating **each generator** by the same amount with appending more independent bits. Write $s=|A_n|$, $K=|A_n+A_n|/s$ and

~~~math
            t(p,x)=\min\{t\ge0: |A_{n+t}|\ge |T_n|\}.
~~~

The minimum exists since copies of $1$ recur. For every list the translated support is contained in $`A_n-\{0,\ldots,n\}`$, so its size is at most $(n+1)s$. We prove a matching exponent for the following range.

## A uniform estimate at every prime

Take the inputs satisfying

~~~math
                    s^{68}\le 2^n,\qquad
                    \ln K\le \sqrt{\ln n}.                            \tag{1}
~~~

On these inputs, uniformly as $n\to\infty$,

~~~math
 \boxed{\begin{aligned}
         \ln\frac{|T_n|}{s}&=(1+o(1))\ln n,
         \\ t(p,x)&=(1+o(1))\frac{n\ln n}{\ln s}.
 \end{aligned}}                                                       \tag{2}
~~~

In (1) one may replace $\sqrt{\ln n}$ by any function tending to infinity and $o(\ln n/\ln\ln n)$. The first bound in (1) just sets aside inputs already giving an absolute exponential rate.

Write $h$ for the infimum of the positive log Mahler measures of algebraic units. Let $L_n$ be the largest $t(p,x)$ over (1) at bit length $n$, with empty maximum zero. Then

~~~math
   \boxed{\displaystyle
       \lim_{n\to\infty}\max\left(\frac{68}{\ln2},\frac{L_n}{\ln n}\right)
                   =\max\left(\frac{68}{\ln2},\frac1h\right),}          \tag{3}
~~~

using infinity when $h=0$. In particular the following purely additive inequality would suffice for uniform exponential growth of the original sums.

**Is there one constant $C$ such that at infinitely many bit lengths, at every prime of that length and every eligible multiplier satisfying (1),**

~~~math
                 \left|\sum_{i\lt n}\{0,x^i-1\}\right|
                    \le\left|\sum_{i\lt n+\lceil C\ln n\rceil}
                                                  \{0,x^i\}\right|\,?
~~~

A positive gap would give this inequality at all sufficiently large bit lengths. The existence of $C$ is open.

## Keeping the weight as an extra coordinate

Let $\beta$ be a nontorsion algebraic unit of degree $d$ with $H=\ln M(\beta)\le(\ln2)/68$. For each conjugate $\gamma$ put $r_\gamma=|\ln|\gamma||$, with $1/0=\infty$ in the expression

~~~math
                   V_m=e^{mH}\prod_\gamma \min(m,1/r_\gamma).
~~~

Write $U_m$ for binary sums at $\beta$, and set

~~~math
    W_m=\left\{\left(\sum_{i\lt m}a_i\beta^i,\sum_{i\lt m}a_i\right):
                                                  a_i\in\{0,1\}\right\}.
~~~

For $m\ge d+1$ we have, with absolute constants,

~~~math
       \ln|U_m|=\ln V_m+O(d\ln(2d)),\qquad
       \ln|W_m|=\ln V_m+\ln m+O(d\ln(2d)).                            \tag{4}
~~~

The first estimate is the [uniform binary count (6)](an-integer-decay-exponent-for-repeated-subset-sums-before-coverage.md#uniform-binary-counts-at-the-measure-cutoff). The second upper bound follows since there are $m+1$ weights. For the lower bound, append a single eigenvalue $1$ to the embedding list. Here are the details needed because this enlarged list is reducible.

Set $D=d+1$ and take one plane per complex pair. Let $v_i$ consist of the embedding vector of $\beta^i$ followed by $1$, and $Z_m=\sum_{i<m}[-1,1]v_i$. The first $D$ columns have determinant of absolute value at least $2^{-d/2}$ in these coordinates. Indeed the Vandermonde product for $\beta$ has absolute value at least one by the discriminant. Appending the root $1$ multiplies it by $|P(1)|\ge1$ for the minimal polynomial $P$, and changing a complex pair to real coordinates costs a factor two. Thus $`\mathop{\mathrm{vol}}Z_D\ge1`$.

Use $\lfloor m/D\rfloor$ consecutive blocks of $D$ columns. Each block is the preceding one acted on by the $D$-th power of the linear map of multiplication by $\beta$ with the identity on the last coordinate. The [volume argument for consecutive blocks](an-integer-decay-exponent-for-repeated-subset-sums-before-coverage.md#volume-of-the-real-set) gives

~~~math
   \mathop{\mathrm{vol}} Z_m
      \ge \mathop{\mathrm{vol}} Z_D\,
            \lfloor m/D\rfloor
             \prod_\gamma\sum_{j<\lfloor m/D\rfloor}|\gamma|^{jD}
      \ge (C D)^{-D}m V_m .
~~~

The extra factor $\lfloor m/D\rfloor$ comes from the fixed coordinate. For the other factors the product of the largest terms is at least $e^{(m-2D)H}$ and each remaining geometric sum after division by its largest term is at least a constant times $\min(m,1/r_\gamma)/D$.

For the [simultaneous rounding argument](an-integer-decay-exponent-for-repeated-subset-sums-before-coverage.md#rounding-simultaneously-at-contracting-and-expanding-conjugates), use $\rho=1-1/(10^4D)$ and multiply the product over the original conjugates by $(1-z)/(1-\rho z)$. Its squared coefficient tail is at most $e^{2H}\rho^{-D}-1<1/48$. After division by any one numerator factor, including $1-z$, the sum of the absolute coefficients is $O(D)$ by the same circle estimate at radius $\rho^{-1/2}$. Hence the triangular rounding theorem used there covers $Z_m/32$ by boxes of side $O(D)$ about the signed readings in all $D$ coordinates simultaneously. Those readings are a translate of twice $W_m$. Comparing volumes proves (4).

## Subtracting the weight loses few pairs

Map a pair $(u,l)$ to $u-l$. Choose a contracting conjugate $\gamma$ with $-\ln|\gamma|\ge H/d$, possible since the unit has total contraction $H$. If two pairs have the same image then

~~~math
                      |l-l'|\le \frac1{1-|\gamma|}\ll d/H .
~~~

One weight determines the pair in a fiber. By [Dobrowolski's theorem](https://arxiv.org/pdf/1211.3110#page=2) and finiteness in bounded degrees, $1/H\ll \ln^3(2d)$. The projection therefore loses at most $O(\ln(2d))$ in the logarithm. It follows that

~~~math
       \ln\left|\sum_{i\lt m}\{0,\beta^i-1\}\right|
                    =\ln V_m+\ln m+O(d\ln(2d)).                       \tag{5}
~~~

In particular, the factor $m$ persists when there are conjugates on the unit circle. The neutral factors in $V_m$ will cancel from the comparison.

## The profile for all translations by subset sums

In fact there is a two-sided estimate for every $y\in U_m$. Write $\sigma_\gamma$ for the embedding sending $\beta$ to $\gamma$. Put

~~~math
       R_\gamma=\sum_{j=0}^{m-1}|\gamma|^j,\qquad
       \lambda(y)=\max_\gamma\frac{|\sigma_\gamma(y)|}{R_\gamma},
       \qquad U_m(y)=\sum_{i\lt m}\{0,\beta^i-y\}.
~~~

Uniformly in the translating point,

~~~math
        \boxed{\displaystyle
           \ln\frac{|U_m(y)|}{|U_m|}=\ln(1+m\lambda(y))+O(d\ln(2d)).} \tag{6}
~~~

Indeed $0\le\lambda(y)\le1$. If it is positive, use the maximizing embedding in the fiber argument. The number of possible weights in a fiber of $(u,l)\mapsto u-ly$ is at most $\min(m+1,1+1/\lambda(y))$. This and (4) give the lower bound, also immediate for $y=0$.

In real embedding coordinates the image lies in a product of intervals and disks of radii $R_\gamma$ plus a segment from $0$ to $-my$. Since every entry of $y$ is bounded by $\lambda(y)R_\gamma$, at most $2+m\lambda(y)$ translates of twice the product body cover this sum. Distinct points differ by at least one in some embedding modulus by the integer norm. Packing boxes of fixed small side and using $R_\gamma\ge1$ gives at most $C^d\prod_\gamma R_\gamma\le C_1^d V_m$ points per translate. This proves (6).

In the special case of the original generators the parameters satisfy

~~~math
               \sum_{j\lt m}\lambda(\beta^j)\le d,
      \qquad \lambda(\beta^j)\le\frac1{\min(j+1,m-j)}.                 \tag{7}
~~~

For the sum, replace each maximum by the sum over embeddings and use the definition of $R_\gamma$. For the pointwise bound use the terms before or after $j$ in the geometric sum, whichever are at least $|\gamma|^j$. At $j=0$ the contracting conjugate used above gives $\lambda(1)\gg H/d$.

## Transferring the estimates without prime exceptions

Apply the [binary energy theorem (1)](additive-energy-decays-in-the-degree-of-the-binary-remainder.md#uniform-bound-at-a-single-prime) at (1). Since the normalized additive energy is at least $1/K$ by Cauchy–Schwarz, we have a nontorsion unit $\beta$ reducing to $x$ with

~~~math
              d\le16\ln K,\qquad nH+0.38 d\le\ln s.
~~~

Thus $H<(\ln2)/68$ and $d\ln(2d)=o(\ln n)$. Through every width $n\le m\le 2n$, all the equalities used in (4) and (6) transfer exactly. A nonzero difference of two readings, even after subtracting an integer multiple of $y\in U_m$ with multiplier of absolute value at most $m$, has absolute norm at most

~~~math
                     (m+m^2)^d e^{mH}\lt p .
~~~

Reduction to zero would force divisibility by $p$. In particular each $y\in A_m$ has a unique value upstairs, independent of which word represents it.

Write $`T_{n,j}=\sum_{i<n}\{0,x^i-x^j\}`$. The conclusions of (6) and (7) include

~~~math
       \frac1n\sum_{j\lt n}\frac{|T_{n,j}|}{s}\le e^{O(d\ln(2d))},
        \qquad
       \frac{|T_{n,j}|}{s}\le
            e^{O(d\ln(2d))}\frac{n}{\min(j+1,n-j)}.                  \tag{8}
~~~

Thus a central generator with $n/4\le j\le3n/4$ changes the count by a factor $n^{o(1)}$ in either direction. The first generator gives $T_n$ and (5) gives the first assertion of (2).

For $0\le t\le n$ the factors $\min(m,1/r_\gamma)$ change by ratios in $[1,2]$ between $n$ and $n+t$. Subtract (5) from (4) at these lengths to obtain

~~~math
             \ln\frac{|A_{n+t}|}{|T_n|}
                        =tH-\ln n+O(d\ln(2d)).                        \tag{9}
~~~

The sign is negative at $t=0$ and positive at $t=n$ by the bound on $1/H$. At the first nonnegative index and its predecessor, (9) gives

~~~math
                  t(p,x)H=\ln n+O(d\ln(2d)).
~~~

Finally $\ln s=nH+O(d\ln n)$ by (4), which is $(1+o(1))nH$. This proves (2). More generally, replacing $T_n$ in the definition of $t(p,x)$ by the translated set for any $y\in A_n$ replaces $\ln n$ by $\ln(1+n\lambda(y))$ in the last estimate, with the same error. If the first index is zero this follows from (6) directly.

## The maximum at each bit length

The upper bound in (3) follows from (9) and $H\ge h$. For a lower bound beyond the baseline take any fixed nontorsion unit of log measure $H<(\ln2)/68$. For every sufficiently large $n$ the [prime ideal theorem in its fixed field](a-bounded-number-of-decompositions-across-every-cut.md#counting-and-reducing-to-a-prime) supplies an $n$-bit prime with a reduction $x$ of order at least $n$. The norm argument again transfers the binary counts. By (4), $\ln s=nH+O_\beta(\ln n)$, so the first condition in (1) holds. Its doubling is bounded independently of $n$ by the [same volume estimates for one and two copies](an-integer-decay-exponent-for-repeated-subset-sums-before-coverage.md#uniform-binary-counts-at-the-measure-cutoff). Thus it passes the second condition as well. Equation (9) gives $t(p,x)/\ln n\to1/H$. Take the supremum over these fixed units to prove (3).

If the gap holds, the [all-prime inverse theorem](../2026-12-19/the-original-binary-count-at-the-one-in-sixty-eight-cutoff.md#a-bound-at-every-prime) gives $\ln s\ge n\min(h,(\ln2)/68)$ for **all** eligible inputs, including those omitted from (1). If the gap fails, the same fixed-unit construction gives arbitrarily small positive rates at every sufficiently large bit length. This is why the one comparison at infinitely many bit lengths suffices.

## Removing both filters by allowing a choice of prefix

There is a version of (3) with **no restrictions on the support size or its doubling**. For all $n$-bit primes and all multipliers of order at least $n$, let

~~~math
      q=\lceil n/(\ln n)^4\rceil,\qquad
      t_j=\min\{t\ge0: |A_{j+t}|\ge |T_j|\}\qquad(q\le j\le n).
~~~

Choose any $1\le u_n\le q$. Take the $u_n$-th smallest $t_j$, counting repetitions, and let $Q_n$ be its maximum over the primes and multipliers. Then

~~~math
          \boxed{\displaystyle
          \lim_{n\to\infty}\max\left(\frac{68}{\ln2},\frac{Q_n}{\ln n}\right)
                     =\max\left(\frac{68}{\ln2},\frac1h\right).}         \tag{10}
~~~

In particular it suffices to find **one** $j\in[q,n]$ per multiplier passing $|A_{j+\lceil C\ln n\rceil}|\ge|T_j|$, with the same $C$ for all inputs at infinitely many bit lengths. Conversely the gap gives at least $q$ successful choices at every sufficiently large bit length.

There is an unconditional estimate on each input. Write $a_j=\ln|A_j|$, $v=a_n/n$. At least $q$ indices $j\in[q,n]$ simultaneously satisfy

~~~math
        a_{j+t}-a_j\ge \left(v-\frac{4q\ln2}{n}\right)t
                             \qquad(0\le t\le n-j),                  \tag{11}
~~~

and have $t_j\le(1+o(1))\ln n/v$. In particular

~~~math
          Q_n\le \left(\frac49+o(1)\right)
                        \frac{(\ln n)^4}{(\ln\ln n)^3}.              \tag{12}
~~~

To see this, the all-prime inverse theorem and [Dobrowolski's theorem with Louboutin's asymptotic constant](https://arxiv.org/pdf/1211.3110#page=2) imply

~~~math
             v\ge \left(\frac94-o(1)\right)
                      \left(\frac{\ln\ln n}{\ln n}\right)^3.
~~~

Indeed below the fixed cutoff the degree is at most $n$, the asymptotic estimate is eventually decreasing in the degree, and bounded degrees have a positive minimum. Put $c=v-4q(\ln2)/n=(1-o(1))v>0$ and $a_0=0$. Consider the successive suffix minima

~~~math
                     M_j=\min_{j\le l\le n}(a_l-cl).
~~~

We have $M_n=4q\ln2$, $M_0\le0$ and $0\le M_{j+1}-M_j\le\ln2$. The last bound holds because a strict increase requires $M_j=a_j-cj$, and $a_{j+1}-a_j\le\ln2$. Thus at least $4q$ indices have a strict increase, and each satisfies (11). Deleting indices below $q$ and above $n-q$ leaves at least $q$ such indices.

Now $t=\lceil\ln(n+1)/c\rceil$ is less than $q$ for large $n$, proving (12) since

~~~math
             |A_{j+t}|\ge(n+1)|A_j|\ge |T_j|.
~~~

This upper bound works simultaneously for all translations of the generators by a common scalar. If $h>0$, use $v\ge\min(h,(\ln2)/68)$ to get the upper bound in (10).

For the other direction take the same fixed units as in the proof of (3). For **every** $q\le j\le n$ the transfer by norms is valid and the proof of (9) gives

~~~math
                          H t_j=\ln j+O_\beta(1).
~~~

Indeed (4) and (5) apply at $j$ and up to $2j$, and $jH$ eventually exceeds $\ln j$ by an arbitrarily large constant, uniformly on this interval. Since $\ln q\sim\ln n$, even the smallest $t_j$ is at least $(1-o(1))(\ln n)/H$. Taking the supremum over fixed units proves (10).

This argument proves no unfiltered upper bound of order $\ln n$ at the prescribed single width $j=n$. It uses the option of choosing where to append the bits.
