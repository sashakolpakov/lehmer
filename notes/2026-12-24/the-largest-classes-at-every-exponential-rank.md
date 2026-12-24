# The largest classes at every exponential rank

## A bound with no restriction on the roots

Take powers $1,\beta,\ldots,\beta^{n-1}$ of a nontorsion algebraic unit of degree $D$ with $H=\ln M(\beta)\to0$. Set $L=\ln(1/H)$ and assume

~~~math
                r=nH^{2+o(1)},\qquad D\ln(20n)=o(r).
~~~

Group the $r$-subsets according to their sums of powers and list the sizes of the nonempty classes in decreasing order $`b_1\ge b_2\ge\cdots`$. If $\ln i/r\to c$ with $`0\le c<\infty`$, then rank $i$ exists eventually and

~~~math
 \boxed{\displaystyle
       \liminf\left(\frac{\ln b_i}r-L\right)\ge f(c),\qquad
       f(c)=\begin{cases}
             0& 0\le c\le1,
             \\ 1+\ln c-c &1\lt c\le2,
             \\ \ln2-c/2 & c>2 .
            \end{cases}}                                              \tag{1}
~~~

Under the following two conditions the limit exists and equals $f(c)$.

* For the largest expanding log modulus $g$, put $E=1+\ln(H/g)$. Assume $E=o(L)$.
* For every fixed $`0<\lambda<1`$, we have $E\ln^+(n(H^2+P(\lambda H))/r)=o(L)$, where $\ln^+x=\max(0,\ln x)$. With $\chi$ a uniform character on the dual of the additive group $\mathbb Z[\beta]$, define the pressure by

~~~math
 P(t)=\lim_{m\to\infty}\frac1m
       \ln\mathbb E_\chi \exp\left(t\sum_{j=0}^{m-1}\Re\chi(\beta^j)\right).                        \tag{2}
~~~

In particular both conditions hold under tightness, meaning that a bounded number of expanding roots suffice to capture any fixed fraction below one of $H$. Indeed $g\gg H$ and [the primitive count (11)](primitive-returns-at-several-expanding-conjugates.md#the-first-correction-to-the-gaussian-moments) gives $`P(\lambda H)=O_\lambda(H^2)`$ by splitting into primitive pieces. At activity $t/2$ the pairs contribute $m t^2/4$ to the exponential bound and the larger pieces contribute $`O_\lambda(mH^5)`$. The [exceptional coefficient estimate](deleting-exceptional-coefficients-before-the-contour-shift.md) also gives this pressure bound under its own hypotheses. When $r\asymp nH^2$, the bound and $E=o(L)$ suffice.

Under the two conditions we also obtain for every fixed **real** $p>2$,

~~~math
      \boxed{\displaystyle
          \frac1{pr}\ln\sum_i b_i^p
                  =L+\ln\frac p{p-1}+o(1).}                         \tag{3}
~~~

For $r\sim K nH^2$ the [integer estimates (12)–(13a)](several-subsets-with-the-same-sum-and-the-critical-rank.md#the-very-largest-classes) already gave isolated points on the curved part of (1). Interpolation between those integer orders has a fixed loss in the second term. We instead restrict the words to a random union of intervals and apply a Fourier estimate there. The lower bound in (1) uses neither of the extra hypotheses.

## Many distinct large classes in a short interval

Let $s\sim r$ and take $w=\lfloor u s/H\rfloor$ initial sites for fixed $u>1$. The number of $s$-sets in this interval has logarithm $s(L+1+\ln u)+o(r)$. There are at most $\exp(us+o(r))$ sums by [the box bound (3)](where-the-gaussian-moments-must-break-down.md#the-two-parts-of-the-list). Hence at least half the sets have log class size at least

~~~math
                       s(L+1+\ln u-u)-o(r).
~~~

They give $\exp(us+o(r))$ **distinct** sums. Indeed, if at most $\exp((u-\epsilon)s)$ were enough on a subsequence, the [target mass estimate (1)](../2026-12-20/the-largest-mass-of-a-set-of-targets-for-a-sum-of-powers.md#the-bound-at-every-prime) with sampling without replacement, $m=w$, $\sigma=H$, $\lambda=1/u$, $\tau=1-\epsilon/u$ would give an exponentially small fraction. Its exponent is strictly negative since $\lambda>0$ and $`\tau<1`$. We may always take $\epsilon$ small.

With $s=r$ let $u$ tend to $\max(1,c)$ from above. This proves (1) for $0\le c\le2$. For $c>2$, fix $a>0$, put $k=\lfloor ar/(2L)\rfloor$, $s=r-k$ and take $u=2$. The last $n-w$ sites give at least $\exp(ar-o(r))$ distinct sums of $k$-sets. Indeed their log count of sets is $ar+o(r)$. Write $`Z_J`$ for the signed return series on the last $n-w$ positions, with one factor of the activity per nonzero site. Put $`z=c_0H`$ for small absolute $`c_0`$. By [the signed count (2) and the pair bound (3)](the-ranked-sizes-of-equal-sum-classes.md#upper-bounds-at-the-critical-order), the mean class size of a uniform $k$-set there is bounded by

~~~math
          Z_J(z)\sum_{j=0}^k\left(\frac{k}{(n-w)z^2}\right)^j
                          \le\exp(o(r)).
~~~

Indeed $`\ln Z_J(z)=O(nH^3)=o(r)`$, the positive part of the log of the ratio in the sum is $o(L)$, and $k=O(r/L)$. Cauchy–Schwarz gives the claimed number of distinct sums.

Combining a prefix sum with a suffix sum costs only $\exp(o(r))$ in multiplicity **of the pairs of values**. Fix one representing pair for a total. Subtract its prefix from each other prefix with this total and divide by $\beta^w$. At an embedding taking $\beta$ to $z$ with $`|z|\ge1`$ the result has modulus at most $2n$ by the prefix description. At $`|z|\le1`$ it has the same bound from the suffix description. This is an algebraic integer since $\beta$ is a unit. The same norm boxes give at most $(20n)^D$ possibilities, each fixing both sums.

We have at least $\exp((2+a)r+o(r))$ distinct totals, each with log class size at least

~~~math
         (r-k)(L+\ln2-1)-o(r)
             =r(L+\ln2-1-a/2)-o(r).
~~~

Let $a$ decrease to $c-2$ from above. This proves (1) without any restriction on the roots.

## A short description for members of large classes

We now impose the first extra hypothesis. Write

~~~math
      E=1+\ln(H/g)=o(L),\qquad
      \Delta=\ln(nH^2/r)=o(L).
~~~

Fix $C>0$ and call a class large when its size is at least $\exp(rL-Cr)$. Split the $n$ sites into consecutive blocks of width $W=\lceil L/g\rceil$, allowing a shorter last block. We claim that in **each** large class, at least half the members meet at most $`O_C(rE/L)`$ blocks.

Take any such class of size $b$. For $`j=|A\setminus A'|`$ write $k=r-j$. By the prescribed-target bound [in (3)](the-ranked-sizes-of-equal-sum-classes.md#upper-bounds-at-the-critical-order) the number of alternatives $A'$ for fixed $A,j$ is at most

~~~math
                    \binom rj (c_0H)^{-j}\exp(O(nH^3))
                             \le\exp(jL+O(r)).
~~~

For large enough fixed $`C_1`$ the fraction of pairs with $`k>C_1r/L`$ is at most $\exp(-r)$. We may therefore consider just the remaining $k$. There are at most $`\exp(O_C(r))`$ choices of the common $k$ sites since $\ln(n/r)=2L+o(L)$ and $k\ln(r/k)=O(r)$.

For disjoint equal-sum $j$-sets $U,V$ let $D(U)$ be the [chain cost (7)](the-size-of-a-fiber-seen-from-a-collision.md#describing-one-side-of-a-signed-return) with start cost $L$. This local notation for cost is separate from the degree $D$. There is an absolute $`\lambda_0>0`$ such that

~~~math
       \sum_{U,V}\exp(\lambda_0 D(U))
             \le (C_2/g)^{2j}\exp(O(ng^{2+\nu}))
             \le \exp(2rL+O(rE))                                    \tag{4}
~~~

with fixed $\nu>0$. The first bound uses only the one-root estimate with $g\to0$ and $`\lambda_0 L\le\tfrac12\ln(1/g)`$, as in the [two bounds for the same weighted sum](from-returning-lists-to-the-size-of-a-subset-fiber.md#two-bounds-for-the-same-weighted-sum). The last inequality uses $g\le H$ and $nH^{2+\nu}=o(r)$.

Apply (4) to $U=A\setminus A'$, $V=A'\setminus A$, multiply by the number of common-site choices and sum in $j$. Division by $b^2$ shows that $`D(U)\le C_3 rE`$ except for at most an $\exp(-r)$ fraction of pairs with the stated $k$ restriction, for sufficiently large $`C_3`$ depending on $C$. A chain of span $s$ meets at most $2+s/W$ blocks and costs $`L+c_1gs`$ with a fixed $`c_1>0`$. Each special pattern costs $L$ and has bounded size. Thus $U$ meets $`O_C(rE/L)`$ blocks. Add the $k$ common sites. The first member of a uniform ordered pair from the class is uniform, proving the claim.

## Randomly keeping entire blocks

For fixed $p>2$ let $q=p/(p-1)$ and take $t=\lambda H/q$, with fixed $`0<\lambda<1`$. Put $U=1+n(H^2+P(\lambda H))/r$. By the second extra hypothesis $\ln U=o(L/E)$. Choose $a\to\infty$ such that $\ln U=o(a)$ and $a=o(L/E)$. Keep a uniform fraction approximately $\exp(-a)$ of the blocks, sampling without replacement. More precisely if there are $B$ blocks, choose $\lceil B\exp(-a)\rceil$ of them uniformly and write $I$ for their union.

Here $B/r\sim ng/(rL)=\exp(L+o(L))$ and $`|I|\le 2 n\exp(-a)`$. A prescribed collection of $`l=O_C(rE/L)`$ blocks is kept with probability at least $(\exp(-a)/2)^l=\exp(-o(r))$ by the falling factorial ratio. Thus if $`b_y`$ is the original size at target $y$ and $`b_y(I)`$ counts its members inside $I$, every large class satisfies

~~~math
                    \mathbb E_I b_y(I)\ge b_y\exp(-o(r)).             \tag{5}
~~~

This use of randomness avoids enumerating all locations of the blocks.

On the character torus let $`F_I=\prod_{j\in I}(1+t\chi(\beta^j))`$. The Fourier coefficient at $y$ is at least $`t^r b_y(I)`$ since all coefficients are nonnegative. Hausdorff–Young gives

~~~math
 \begin{aligned}
       t^r\left(\sum_y b_y(I)^p\right)^{1/p}
            &\le\|F_I\|_q
            \\ &\le \exp\left(|I|\left(t^2/2+P(qt)/q\right)\right)
             =\exp(o(r)).
 \end{aligned}                                                       \tag{6}
~~~

For the second inequality use $`\ln|1+t e^{\mathrm i u}|\le t\cos u+t^2/2`$. On any mask the log exponential integral with coupling $v$ is at most $`|I|P(v)`$. Indeed the [nonnegative covariances](../2026-12-19/all-orders-decay-of-the-sparse-return-pressure.md#controlling-every-regular-character) show that adding a site after a subset of its predecessors costs at most the increment after **all** predecessors in a finite interval. The full increments increase to $P(v)$ by translation invariance. Finally the error in (6) is $O(r U e^{-a})$.

Jensen in (5), followed by (6) and $\lambda\uparrow1$, gives the upper bound in (3) for the large classes. For the others take

~~~math
           \sigma=\max\left(2,\frac{\ln(n/r)}L\right)=2+o(1).
~~~

We have $`\ln\sum b_i^\sigma\le \sigma rL+C_4r`$. When $r\le nH^2$ this follows from [the rank moment (4)](the-ranked-sizes-of-equal-sum-classes.md#upper-bounds-at-the-critical-order). Otherwise the same disjoint difference estimate used for the suffix above gives

~~~math
       \sum_i b_i^2\le
           \binom nr \exp(O(nH^3))(r+1)
                          \max(1,r/(nc_0^2 H^2))^r
                  \le \exp(2rL+O(r)).
~~~

Multiplying the $\sigma$-moment bound by $\exp((p-\sigma)(rL-Cr))$ suffices for all smaller classes once $C$ is chosen large depending on $p$. The lower bound in (3) follows from (1) at $c=q$ using the first $\lfloor e^{qr}\rfloor$ ranks, since $f(q)+q/p=\ln q$.

For the rank upper bound use $`i b_i^p\le\sum b_j^p`$. Thus

~~~math
         \limsup\left(\frac{\ln b_i}r-L\right)
              \le\inf_{p>2}\left(\ln\frac p{p-1}-\frac cp\right)
              = f(c).
~~~

The infimum uses $p\to\infty$ for $c\le1$, $p=c/(c-1)$ for $`1<c<2`$, and $p\downarrow2$ for $c\ge2$. This completes the proof.

## A test at one explicit rank in the prime cycle

For an odd prime $p$ with $`n=\lceil\log_2 p\rceil`$, take $x$ of order at least $n$ and let $S$ be the log count of all binary sums of the first $n$ powers. Put $s=S/n$, $r=\lfloor ns^2\rfloor$ and $N=\binom nr$. Use $`b_i`$ for the corresponding $r$-subset class sizes modulo $p$ and set missing ranks to zero.

If uniform growth fails, [one sequence of long reductions](where-the-gaussian-moments-must-break-down.md#the-two-parts-of-the-list) with $s\to0$ and $r\to\infty$ satisfies (1) with $L=\ln(1/s)$. Indeed $s/H\to1$, so the change in $L$ is $o(1)$ and the reduction preserves the partition. At $i=\lceil e^{2r}\rceil$ this gives

~~~math
                     \frac{i b_i^2}N\ge (4/e-o(1))^r,                 \tag{7}
~~~

using $\ln N/r=2L+1+o(1)$. A uniform upper bound $(7/5)^r$ for this quantity at all sufficiently large eligible inputs with $s$ sufficiently small and $r\ge1$ would therefore suffice. This saving is open. The upper estimates under the extra root hypotheses show why the constant $4/e$ occurs. Along such a sequence the left side of (7) would have $r$-th root tending exactly to $4/e$.
