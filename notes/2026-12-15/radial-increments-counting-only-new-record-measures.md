# A finite stopping rule using only new record measures

Let $\tau$ be the root greater than one of Lehmer's degree-ten Salem polynomial and put $h_0=\ln\tau$. For $d\ge1$ let $h_d$ be the least of $h_0$ and the log Mahler measures of nontorsion algebraic units of degree at most $d$. Write $`H_*=\lim_{d\to\infty}h_d`$. At each degree the comparison is finite. A polynomial improving on $h_0$ has coefficient magnitudes bounded by $\tau\binom di$, and its measure is a real algebraic number. The proven census gives $h_d=h_0$ through degree 55. [Degree census and its scope](../2026-12-14/the-rational-degree-series-at-bounded-stable-degree.md#the-exact-series-at-stable-degree-55-and-threshold-65)

Use the ordinary generating function

~~~math
 F(z)=\sum_{d\ge1}(h_{d-1}-h_d)z^d .
~~~

Only a new strict record contributes. Its coefficient is the logarithm of the ratio of the old and new measures. The coefficients are nonnegative with sum $`h_0-H_*`$. For integers $k\ge1$ set $D_k=2^{2^k}$, $r_k=1-1/D_k$ and $g_k=k^3/8^k$. Define $E_k=F(r_{k+1})-F(r_k)$.

**If the measures can tend to one, then**

~~~math
                 \limsup_{k\to\infty}\frac{E_k}{g_k}\ge\frac{63}{32}.       \tag{1}
~~~

Consequently an upper bound $E_k\le Cg_k$ for every $k\ge k_0$, with explicit $k_0$ and $0\le C<63/32$, yields a finite computation of a strictly positive lower bound for $`H_*`$. This tests two real radii of the same series and requires no analytic continuation. The unrestricted upper bound remains open.

## The coefficient and the finite stopping rule

Write $Y_k=h_0-F(r_k)$. Abel summation identifies $Y_k$ with the expectation of $h_N$ for the geometric law $\Pr(N=d)=(1-r_k)r_k^d$ on nonnegative integers. In particular $`Y_k\downarrow H_*`$ and $E_k=Y_k-Y_{k+1}$. Louboutin's lower bound, in natural logarithms, gives

~~~math
        \liminf_{d\to\infty} h_d
          \left(\frac{\ln d}{\ln\ln d}\right)^3\ge\frac94 .
~~~

Indeed the same bound holds for log measure at exact degree. The function $(\ln\ln t/\ln t)^3$ is eventually decreasing, and every bounded set of degrees has a positive minimum. These observations give the running-minimum version. [Louboutin's estimate as stated by Voutier, page 2](https://arxiv.org/pdf/1211.3110#page=2)

For $D=D_k$, the probability that $N>D(\ln D)^4$ tends to zero. At the integer part of this cutoff the height floor is $(9/4-o(1))g_k$, because $\ln D=2^k\ln2$. Thus $\liminf Y_k/g_k\ge9/4$. The tail of the comparison sequence is explicit,

~~~math
 T_k=\sum_{j\ge k}g_j
 =8^{-k}\left(\frac87 k^3+\frac{24}{49}k^2+
              \frac{216}{343}k+\frac{776}{2401}\right).
~~~

In particular $T_k/g_k\to8/7$. If $`H_*=0`$ and $E_k\le Cg_k$ eventually, telescoping gives $Y_k\le CT_k$. This is impossible for $C<(9/4)(7/8)=63/32$ and proves (1).

For the effective assertion let $F_m$ be the truncation through degree $m$. Positivity gives the explicit enclosure

~~~math
  0\le F(r)-F_m(r)\le h_0 r^{m+1}\qquad(0\lt r<1).
~~~

At any $k\ge k_0$ use $m=D_k^2$. Under the proposed all-scale bound one has

~~~math
 H_*\ge h_0-F_m(r_k)-h_0r_k^{m+1}-CT_k .                               \tag{2}
~~~

The truncation error is at most $h_0e^{-D_k}$. Since $\liminf Y_k/g_k\ge9/4$ and $CT_k/g_k\to8C/7$, the right side of (2) is eventually strictly positive. Enumerate these finite coefficient boxes and use certified log enclosures, for example to absolute error $g_k/k$ in the final expression. This procedure terminates under the stated bound. It need not identify the last record or the exact infimum.

The constant in (1) cannot be increased from just monotonicity and the quoted height floor. In an abstract decreasing sequence use $h_d=(9/4)(\ln\ln d/\ln d)^3$ at sufficiently large $d$, retaining any specified positive decreasing finite prefix. For the above geometric law the interval $[D/(\ln D)^4,D(\ln D)^4]$ omits probability $O((\ln D)^{-4})=o(g_k)$. Uniformly on it $h_d\sim(9/4)g_k$. Thus $Y_k\sim(9/4)g_k$ and $E_k/g_k\to63/32$. This demonstrates the limitation of those two inputs. It makes no assertion that such a sequence is realized by units.

## An unconditional check and a numerical sufficient estimate

One increment can be bounded even though its definition uses every degree. For $k=2$ the two radii are $15/16$ and $255/256$. The kernel $K(d)=(255/256)^d-(15/16)^d$ decreases from $d=56$ onward since $16(16/17)^{56}<1$. One has $K(56)<39/50$ and $K(d)<1/50$ for $d>1024$, by taking integer powers. For $56\le d\le1024$ Voutier's explicit bound gives $h_d>1/200$. In fact $\ln\ln(1024)>48/25$ and $\ln(1024)<7$, so the minimum height floor on this range exceeds $(48/175)^3/4>1/200$. At the smaller degrees use the census. Also $4/25<h_0<163/1000$ by isolating $1.176<\tau<1.177$ in its degree-ten polynomial and bounding the logarithm. [Voutier, explicit theorem on page 3](https://arxiv.org/pdf/1211.3110#page=3)

The total record drop through degree 1024 is at most $h_0-1/200$, and the total over all degrees is at most $h_0$. Charging the later drops the smaller weight gives

~~~math
 E_2\le\frac{39}{50}\left(h_0-\frac1{200}\right)
          +\frac1{50\cdot200}<\frac18=g_2 .
~~~

The same finite inputs give a concrete target from the next scale. Since $\Pr(N>1024)=(255/256)^{1025}<1/50$ at $k=3$, one has $Y_3>49/10000$. Thus **if $E_k\le g_k/16$ for every $k\ge3$, then**

~~~math
        H_*\ge Y_3-\frac{T_3}{16}>
        \frac{49}{10000}-\frac{703}{16\cdot9604}>\frac1{3200}.
~~~

The calculation through 1024 uses the published degree bound. The remaining hypothesis concerns the unrestricted record series at larger radii.

## What can be discarded in the cyclic degree catalogue

For comparison let $f_j=1-D_{2^j}/2^j$ in the cyclic single-layer catalogue, and let $v_j=j^2/\lceil\log_2(j+1)\rceil^4$, $W_j=\sum_{i=2}^j v_i$ (zero for $j<2$). Its boundary moment equals $`U=\sum_{j\ge2}v_j(f_j-H_*/\ln2)`$. Write $a_d=(h_{d-1}-h_d)/\ln2$ for the record drops in base two. Then

~~~math
 \sum_{d\ge56} a_d W_{\lceil\log_2d\rceil-1}
 \ \le U\ \le U_{55}+\frac1{1000}
       +\sum_{d\ge56} a_d W_{\lceil3\log_2d\rceil-1}.                    \tag{3}
~~~

Here $U_{55}<13/24$ is the previously bounded moment for units of stable degree at most 55. In particular finiteness of $U$ is equivalent to finiteness of the sum on the left of (3), since $W_j\sim(\ln2)^4j^3/(3(\ln j)^4)$ and the two weights on each degree have ratio tending to 27. [Cyclic catalogue, propagation and restricted moment](a-boundary-moment-for-the-increase-in-the-largest-admissible-degree.md)

For the lower bound use $f_j\ge h_{2^j}/\ln2$ and sum the record drops still to come at that degree. For the upper bound activate a record degree $d$ as soon as $d^3\le2^j$. If none is active, the restricted catalogue bounds $f_j$ above by its restricted value. Otherwise take the last active record of measure $M$. Radical propagation supplies qualifying degrees at all multiples of its degree strictly below $2^j(1-\log_2 M)$. This gives $f_j\le\log_2 M+d/2^j\le\log_2 M+2^{-2j/3}$. In either case the difference between the best active log measure and $`H_*/\ln2`$, using the degree-ten measure as the initial value in base two, is exactly the sum of the as-yet inactive $a_d$. A new record can become active only at $j\ge18$ because $56^3>2^{17}$. The additional rounding cost over the full tail is bounded by

~~~math
 \sum_{j\ge18}v_j2^{-2j/3}
 \le\frac1{625\cdot4096}\sum_{i\ge0}(18+i)^2(2/3)^i
 =\frac{1218}{625\cdot4096}<\frac1{1000}.
~~~

This bounds the error in using just the new records even when the ordinary degrees of all other units are unbounded.
