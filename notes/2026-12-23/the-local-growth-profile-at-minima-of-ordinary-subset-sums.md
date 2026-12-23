# The local growth profile at minima of ordinary subset sums

We use every integer bit length. The upper and lower estimates for doubling agree to leading order on a sequence of lengths if the smallest possible leading rate is approached, even just on a subsequence. At those lengths the entire leading correction to the log count between half and twice the length is the same for every near-minimizer. We also treat the case in which the minimum decays arbitrarily slowly.

## A finite choice of lengths and inputs

For each integer $n\ge16$ let $p$ run through the $n$-bit primes and $x$ through the elements of order at least $n$. Put

~~~math
 A_v(x)=\sum_{i=0}^{v-1}\{0,x^i\},\qquad
 C_n=\min_{p,x}|A_n(x)|,\qquad s_n=\frac{\ln C_n}{n}.
~~~

Here the subscript on $`C_n`$ is the bit length itself. Write

~~~math
 a=\lceil\log_2 n\rceil,\quad b=\lceil\log_2 a\rceil,\quad
 T_n=\sum_{i=1}^{n}1/i,\quad m=\lfloor n/\sqrt a\rfloor .
~~~

Retain $n$ when both comparisons hold,

~~~math
 \begin{aligned}
        T_v^3s_v &\ge T_n^3s_n &&(n\lt v\le n^2),
             \\ s_m &\ge (1+2/(ab))s_n .
 \end{aligned}                                                       \tag{1}
~~~

Only large $n$ with $m\ge16$ matter. At a retained length use the entire collection

~~~math
          \mathcal U_n=\{(p,x): |A_n(x)|^{ab}\le C_n^{ab+1}\}.
~~~

The comparisons in (1) use only integer powers of the counts after clearing denominators. For each input put

~~~math
      S_v=\ln |A_v(x)|,\qquad K=\ln\frac{|A_n(x)+A_n(x)|}{|A_n(x)|}.
~~~

Let $J=\ln n$, $\ell=\ln J$, $`L_n=\ell^3/J^3`$ and $`B_n=n\ell^3/J^5`$.

## The two bounds

Assume uniform exponential growth fails. Thus $`s_n\to0`$ and

~~~math
             c=\liminf_{n\to\infty}s_n/L_n\ \ge\ c_*:=9/4 .
~~~

These facts follow from [the unit criterion, prime realization and degree bound](doubling-near-the-smallest-ordinary-binary-count.md#lifting-a-choice-near-the-minimum), whose proofs of convergence and (4) there apply to all lengths.

**Theorem.** There are arbitrarily large retained lengths, and

~~~math
  \boxed{\displaystyle
       \limsup_{n\ \mathrm{retained}}
          \ \min_{(p,x)\in\mathcal U_n}\frac{K}{B_n}
                                \ \ge\ 6c\ln2 .}                      \tag{2}
~~~

This includes an infinite right hand side. On the other hand, uniformly over **every** input in $`\mathcal U_n`$ at retained lengths,

~~~math
 \boxed{\displaystyle
       \frac{K}{B_n}\ \le
        \ (6\ln2+o(1))\frac{s_n}{L_n}
                  \frac{J}{Z_n\ln Z_n},\qquad
                      Z_n=(9/(4s_n))^{1/3}.}                         \tag{3}
~~~

Consequently if $c$ is finite there are retained lengths tending to infinity with $`s_n/L_n\to c`$ at which all these inputs satisfy

~~~math
      6c\ln2-o(1)\ \le\ K/B_n
                   \ \le 6c\ln2\,(c/c_*)^{1/3}+o(1).                  \tag{4}
~~~

At these same lengths, uniformly for $n/2\le v\le2n$,

~~~math
        \boxed{\displaystyle
         S_v=v s_n+(3+o(1))(n-v)\frac{s_n}{J}
                                  +o(n s_n/J).}                     \tag{5}
~~~

In particular if $c=9/4$, along this sequence of lengths

~~~math
 \begin{aligned}
       K&\sim(27/2)\ln2\ B_n,
       \\ 2S_{\lfloor n/2\rfloor}-S_n
         &\sim 2S_n-S_{2n}\sim (27/4)n\ell^3/J^4 .
 \end{aligned}                                                       \tag{6}
~~~

Changing a length by one costs at most $\ln2$. If $`s_n/L_n\to9/4`$ along the entire sequence, (2) and (3) give equality in (2), even with the maximum over $`\mathcal U_n`$ in place of the minimum.

Thus an upper limit strictly below $(27/2)\ln2$ in (2) would prove growth. In the case $c=\infty$ **any finite upper limit** would exclude failure. The result does not prove either of these upper bounds. At $c=9/4$ the two sides in (4) meet, so this argument gives no strict saving there.

## Comparing one input at nearby lengths

All the estimates in this section use just the first comparison in (1). Since
$`T_v-T_n\le\ln(v/n)`$ and $`T_n\ge\ln n`$, this comparison implies the corresponding one with logarithms. Apply the [upper bound (1) at arbitrary bit lengths](an-upper-bound-on-doubling-at-the-retained-lengths.md#the-bounds) to every input in $`\mathcal U_n`$. At its lifted unit of degree $d$ and log measure $H$, put

~~~math
       s=S_n/n,\quad X=S_n-nH,\quad r=\ln(1/s),\quad W=Xs^{1/3}/r.
~~~

We have

~~~math
 \begin{gathered}
       0\lt X\ll ns_n/J,\qquad H\sim s\sim s_n,\qquad
       d\ll W=o(X),\qquad d\ln n=o(n),
                    \\ K=d\ln2+O(W/r).                                \tag{7}
 \end{gathered}
~~~

We may realize the same unit at any bit length $n/2\le v\le2n$ by [prime realization](doubling-near-the-smallest-ordinary-binary-count.md#lifting-a-choice-near-the-minimum). The norm inequality $2nH+d\ln(4n)=o(n)$ identifies all binary counts up to $2n$ with their values at the unit and at the original prime. In particular $`s_v\le S_v/v`$ on the indicated interval.

We claim

~~~math
                    S_v=vH+X+o(X)\qquad(n/2\le v\le2n).             \tag{8}
~~~

For this, use the gcd $`F_t`$ and [volume estimate (4)](a-common-orbit-in-the-two-block-overlap-at-every-prime.md#a-volume-estimate-in-the-original-prime-cycle) at the original prime. The log measure of $`F_n`$ is $H$ by [the lift and exclusion of extra nontorsion factors](an-upper-bound-on-doubling-at-the-retained-lengths.md#paying-for-the-initial-lift). For $n/2\le t\le n$ the gcd $`F_t`$ is divisible by $`F_n`$ by nesting. By the [preservation inequality (2)](../2026-12-19/an-additive-gain-over-the-full-measure-term-at-every-later-binary-width.md#preserving-the-earlier-support),

~~~math
            S_t\le tH+X+d\ln64,\qquad S_t/t\le(1+o(1))s_n .
~~~

Every nontorsion unit of degree at most $n$ has log measure at least $`(1-o(1))s_n`$ by the same lift argument. As the log measure of $`F_t`$ is at most $`S_t/t`$, it too must be $H$. Thus the excess in the volume estimate at $t$ is $`S_t-tH\le X+O(d)`$. For $v\ge n$ apply that estimate from $n$ to $v$, and preservation for the opposite direction. For $`v<n`$ apply the estimate from $v$ to $n$ and use the displayed preservation bound. The degree term of the volume estimate is negligible by its first line, proving (8).

Take $v=\lfloor tn\rfloor$ with $`1<t\le2`$ fixed. Using the first comparison in (1), (8) and $`s-s_n=O(s_n/(J\ell))`$ gives

~~~math
       s_n\left(1-\frac{3\ln t+o(1)}J\right)
            \le s_v\le s-\left(1-\frac1t\right)\frac Xn
                                                    +o(s_n/J).
~~~

Let $t$ decrease to one after the limit in $n$. We obtain the uniform bound

~~~math
                         X\le (3+o(1))n s_n/J.                       \tag{9}
~~~

The [fourth-root estimate (2)](../2026-12-21/the-second-term-in-the-fourth-root-bound.md) applies because $d H^{-1/3}\ln(1/H)\ll X=o(nH)$ by (7). It gives $`X\ge(1/2-o(1))d Z_n\ln Z_n`$. Also $`W\asymp X/(Z_n\ln Z_n)`$. Thus (7) gives

~~~math
               K\le(2\ln2+o(1))\frac{X}{Z_n\ln Z_n}.
~~~

Together with (9) this proves (3). We need the following opposite estimates as well,

~~~math
                K\ge(\ln2-o(1))d,\qquad X\le d(J+O(1)).             \tag{10}
~~~

The upper bound on $X$ is norm packing. For the first inequality split the positions into $\lfloor n/d\rfloor$ disjoint consecutive blocks of size $d$ and a possible remainder. For a uniform point of $`A_n`$ choose its lexicographically first representing word. As in [the block deletion estimate (3)](../2026-12-22/the-volume-gain-in-a-single-shifted-sum.md#deleting-one-block-of-digits), the losses in log support on deleting each of the disjoint blocks sum to at most $`S_n`$. Indeed outside each deletion the restricted words are still lexicographically first for their partial sums. Their entropy is bounded below by the sum of their bit entropies conditional on all preceding bits. Summing counts each term at least $\lfloor n/d\rfloor-1$ times.

Delete one block with loss at most $`S_n/\lfloor n/d\rfloor=o(d)`$. At the unit each remaining reading doubled by scalar multiplication can be added to any binary choice on the deleted block to give an element of the sumset. All these values are distinct since the deleted powers form an integral basis and thus distinguish the $2^d$ residues modulo two. This proves (10) by exact transfer. When $\ln d\sim J$, [the zonotope estimate (7)](doubling-near-the-smallest-ordinary-binary-count.md#comparing-consecutive-lengths) applied at width $n$ improves the second part of (10) to $X\le(1/2+o(1))dJ$.

## Lengths that control both directions

Put $`y_v=\ln T_v`$ and $`f_v=-\ln s_v`$. For large $v$, $`y_v=\ln\ln v+O(1/\ln v)`$. In particular

~~~math
             f_v-3y_v\le-3\ln y_v+O(1)\longrightarrow-\infty.       \tag{11}
~~~

We construct arbitrarily large $n$ where the comparison with the future holds and past rates have a lower bound as well.

First suppose $c$ is finite. Then

~~~math
           \limsup_{v\to\infty}(f_v-3y_v+3\ln y_v)=-\ln c .
~~~

Choose $N\to\infty$ approaching this upper limit, write $`Y=y_N`$, and choose $\eta\to0$ so slowly that $1/Y=o(\eta)$ and the errors in the equality at $N$ and in the upper bound throughout $`y_v\ge Y-1`$ are $o(\eta)$. Over that range maximize

~~~math
                f_v-3y_v-\eta(Y-y_v)_+ .                            \tag{12}
~~~

The maximum exists by (11). For a maximizing index $n$, comparison with $N$ gives

~~~math
          3\ln(y_n/Y)+\eta(Y-y_n)_+\le o(\eta).
~~~

Thus $`y_n\ge Y-o(1)`$, $`y_n/Y\to1`$ and $`s_n/L_n\to c`$. In particular the past comparisons below take place inside the allowed range. For every $v>n$ we have $`f_v-f_n\le3(y_v-y_n)`$, exactly the first comparison in (1). For $`v<n`$ with $`y_v\ge Y-1`$ we have

~~~math
               \ln(s_v/s_n)\ge(3-\eta)(y_n-y_v).                    \tag{13}
~~~

At $v=m$ the difference $`y_n-y_m`$ is asymptotic to $\ell/(2J)$, so the second comparison in (1) follows as well.

Now fix $`1/2<t<1`$ and let $v=\lfloor tn\rfloor$. Since $`y_n-y_v\sim\ln(1/t)/J`$, (13) and (8) imply

~~~math
        \big(3\ln(1/t)+o(1)\big)\frac{s_n}J
                \le \left(\frac1t-1\right)\frac Xn+o(s_n/J).
~~~

Letting $t$ increase to one gives the lower bound matching (9). Hence $`X\sim3ns_n/J`$. Formula (8) gives (5). The elementary bound in (10) now forces $\ln d\sim J$ since $`s_n\sim cL_n`$. Its improvement gives $`d\ge(6c-o(1))B_n`$. This proves the lower half of (4) by (10). The upper half follows from (3) since $`Z_n\ln Z_n\sim(c_*/c)^{1/3}J`$. The construction used only the minima, so all conclusions hold simultaneously throughout $`\mathcal U_n`$.

## Arbitrarily slow decay

Suppose $c=\infty$. First let $`\limsup f_v/y_v>0`$ and take a fixed $`0<\alpha<3`$ strictly below this upper limit. For $Y\to\infty$ maximize over all $v\ge16$

~~~math
               f_v-3y_v-(3-\alpha)(Y-y_v)_+ .
~~~

The maximizing indices $n$ tend to infinity. Indeed after adding $(3-\alpha)Y$, the objective up to $Y$ is $`f_v-\alpha y_v`$, whose supremum tends to infinity. The future comparison holds and (13) holds with $\alpha$ in place of $3-\eta$. This gives the second comparison at $m$ and $`X\gg ns_n/J`$ by taking $t=3/4$. By (10) we have $`K/B_n\gg s_n/L_n\to\infty`$.

Finally suppose $`f_v=o(y_v)`$. Fix $`y_0=y_{16}`$ and define $`g(y)=\int_{y_0}^y(1+u)^{-3/2}\,du`$. Maximize

~~~math
         f_v-g(y_v)\quad(y_v\le Y),\qquad
         f_v-g(Y)-3(y_v-Y)\quad(y_v>Y)
~~~

as one function over all $v\ge16$. Again $n\to\infty$ since $g$ is bounded and $`f_v\to\infty`$. The slope of the subtracted function is at most three, so the future comparison holds. Its slope up to $`y_n`$ is at least $`(1+y_n)^{-3/2}`$. Thus

~~~math
             \ln(s_m/s_n)\gg 1/(J\sqrt\ell)\gg 1/(ab),
~~~

where the ratio to $1/(ab)$ tends to infinity. In particular $n$ is retained and $`s_m-s\gg s_n/(J\sqrt\ell)`$.

To use the lifted unit at $m$ bits we check its degree. In fact (7) gives $`d\ln n/n\ll s_n^{4/3}/r`$, which alone need not be $o(1/\sqrt J)$. If $d\ln n$ exceeds $m/\ell$, then directly by (10)

~~~math
              K/B_n\gg\frac{J^{7/2}}{\ell^4}\to\infty .
~~~

In the other case $d\ln n=o(m)$ and prime realization applies. By preservation, $`s_m\le H+(X+d\ln64)/m`$. We deduce

~~~math
          X\gg\frac{ns_n}{J^{3/2}\sqrt\ell},\qquad
          K/B_n\gg\frac{s_n J^{5/2}}{\ell^{7/2}}\to\infty,
~~~

using $`s_n=J^{-o(1)}`$. This proves (2) also in the last case.
