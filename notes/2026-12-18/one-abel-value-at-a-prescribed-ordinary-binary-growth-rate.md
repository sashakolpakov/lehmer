# One Abel value at a prescribed ordinary binary growth rate

Take an odd prime $p$, put $n=\lceil\log_2p\rceil$, and take $x$ of multiplicative order $r\ge n$ modulo $p$. Write
~~~math
 S_m(y)=\left\{\sum_{j=0}^{m-1} b_j y^j\bmod p:b_j\in\{0,1\}\right\},
 \qquad Y_s=|S_n(x^s)|,\quad S=\ln Y_1,\quad a=S/n .
~~~
Here is a test with a fixed argument $1/2$. Use the single number
~~~math
 \epsilon=1-\sum_{s\ge1}\frac{\ln Y_s}{2^{s+1} S}
         =1-\frac{\sum_{s=1}^r 2^{r-s}\ln Y_s}{2(2^r-1)S}.           \tag{1}
~~~
In particular this Abel value is a finite calculation. As $Y_s\le\min(p,Y_1^s)$, we have $0<\epsilon<1$. The question is how small it can be at a **prescribed** value of the ordinary growth rate $a$.

## A thin interval of rates

Uniform exponential growth of $Y_1$ at all eligible pairs is equivalent to the following assertion.

> There exists **one integer** $B\ge64$ for which, at arbitrarily large bit lengths $n$, every eligible pair satisfies
> ~~~math
> \boxed{\displaystyle
>       1-e^{-B^2}\le B^2 a\le 1
>       \quad\Longrightarrow\quad
>          \epsilon\ge e^{-2B}.}                                      \tag{2}
> ~~~

In fact let $H_{\ast}$ denote the infimum of positive log measures of algebraic units. For any integer $B\ge64$ one may use an interval $1-\eta\le B^2a\le1$ with $e^{-B^2}\le\eta\le1/2$. A proof of the indicated lower bound there for unbounded $n$ would give
~~~math
                H_{\ast}\ge\frac{\eta-e^{-B^2}/2}{B^2}
                        \ge\frac{\eta}{2B^2}.
~~~
This includes the very thin interval (2). For example, at $B=64$ and $\eta=1/2$ the same test concerns $1/8192\le a\le1/4096$ and asks for $\epsilon\ge e^{-128}$.

If uniform growth holds, the interval is empty for large $B$. Conversely, below the displayed threshold for $H_{\ast}$ we construct examples **inside the interval at every sufficiently large bit length**, with
~~~math
 \epsilon\le (40B^2+10B)\exp\left(-\pi\sqrt{\frac{2\ln 2}{\mathrm e}}\,B\right)
                   +e^{-B^2}+(2B+1)2^{-4B}\lt e^{-2B}.                  \tag{3}
~~~
Thus (2) implies $H_{\ast}>0$, which gives uniform growth by the [finite-cycle equivalence](the-exact-stride-profile-and-its-abel-sum-in-a-prime-cycle.md#returning-to-ordinary-binary-sums). The threshold on $n$ for the construction can depend on the chosen unit and $B$.

At every pair the elementary lower bound is
~~~math
                  \epsilon\ge 2^{-\ln p/S}>e^{-(\ln2)^2/a}.            \tag{4}
~~~
In fact if $\ln p/S=j+\theta$ with integral $j$ and $0\le\theta<1$, sum $(s-j-\theta)_+/2^{s+1}$ to get $2^{-j}(1-\theta/2)$. Convexity gives (4). On the interval in (2) this has a quadratic exponent in $B$. The linear exponent in (2) remains open.

## A fixed number of counts

In (2) one can replace $\epsilon$ by the finite sum
~~~math
       E_B=\frac1S\sum_{s=1}^{4B}\frac{sS-\ln Y_s}{2^{s+1}},
         \qquad 0\le\epsilon-E_B\le(2B+1)2^{-4B}.
~~~
Indeed $E_B\le\epsilon$ so the construction in (3) also violates the truncated test. In the other direction uniform growth makes its hypothesis empty for large $B$. For a particular pair the two tests can have different outcomes within the indicated tail. The test with $E_B$ also gives the displayed lower bound for $H_{\ast}$, since $E_B\ge e^{-2B}$ implies $\epsilon\ge e^{-2B}$.

At $B=64$ this amounts to the first 256 ordinary counts regardless of the size of the prime. Here is a sufficient condition using **two integers** $Y_1,Y_{64}$ alone. Prove at every eligible pair for unbounded bit lengths that
~~~math
     \boxed{\displaystyle
       Y_1^{2048}\le 2^n\le Y_1^{8192}
            \quad\Longrightarrow\quad
       Y_{64}^{\,2^{119}}\le Y_1^{\,2^{125}-1}.}
~~~
This would imply $H_{\ast}\ge(1-e^{-4096})/8192$. Indeed the hypothesis includes $1/8192\le a\le1/4096$ since $1/2<\ln2<1$. The conclusion gives $1-(\ln Y_{64})/(64S)\ge 2^{-125}$. Its weighted contribution alone is at least $2^{-184}>e^{-128}$. The full test also allows smaller contributions to add up across strides. The two-integer inequality is unproved.

## Tuning the rate and summing the errors

Fix $B,\eta$ as above and set $\rho=e^{-B^2}$. Suppose there is a nontorsion unit with log measure $0<h<(\eta-\rho/2)/B^2$. We may require that ratios of distinct conjugates are nontorsion by the [product over equivalence classes](the-exact-stride-profile-and-its-abel-sum-in-a-prime-cycle.md#simultaneous-sharpness). Its positive integral powers have log measures exactly $h,2h,3h,\ldots$ and still have this property. A suitable positive power therefore gives a unit $\alpha$ of degree $d$ and log measure $H$ with
~~~math
                1-\eta+\rho/4\le B^2 H\le 1-\rho/4 .
~~~
For every sufficiently large $n$ choose an eligible reduction at an $n$-bit prime as in [simultaneous sharpness](the-exact-stride-profile-and-its-abel-sum-in-a-prime-cycle.md#simultaneous-sharpness). With $B$ fixed we may impose
~~~math
              1\le s\le 4B,\qquad nsH+d\ln n<\ln p
~~~
simultaneously for those strides. The inequality makes all binary equality tests at $x^s$ identical to the corresponding tests at $\alpha^s$. A nonzero difference in the number field would have nonzero norm of log magnitude at most $nsH+d\ln n$, whereas vanishing after reduction makes the norm divisible by $p$.

Put $c_{\ast}=\pi^2/(2\mathrm e)$. The [collision estimate (4)](a-sharp-linear-lower-bound-for-binary-hasse-readings.md#the-native-estimate-with-a-repeated-factor) at multiplicity one with $b=2$ gives
~~~math
                \ln Y_s\ge nsH(1-10e^{-c_{\ast}/(sH)})\qquad(1\le s\le 4B).
~~~
Here log support dominates minus the log collision probability by Cauchy–Schwarz. To check the constant, put $l=sH\le1/8$ and take $j$ nearest to $1/(2l)$. Write $\sigma^2=j/2$ and $D_z=\sum_{i\in\mathbb Z} e^{-i^2/(2z^2)}$. Dropping a nonnegative term in that estimate gives the lower bound $j^{-1}\ln(D_\sigma/D_{\sigma e^{-jl}})$ per site. By Poisson summation this is at least
~~~math
         l-\frac{3}{j}e^{-X},\qquad
          X=\pi^2j e^{-2jl}=\frac{c_{\ast}}l v e^{1-v},\qquad v=2jl .
~~~
Indeed $|v-1|\le l$, so $v e^{1-v}\ge1-l^2$ by Taylor's theorem on $[7/8,9/8]$. In particular $X\ge c_{\ast}/l-c_{\ast}l>2$, and $2\sum_{i\ge1}e^{-Xi^2}\le3e^{-X}$. Now $3e^{c_{\ast} l}/(jl)<10$.

The [embedding packing bound (6)](a-binary-stride-saving-from-two-adjacent-progressions.md#reading-a-field-degree-on-adjacent-progressions) gives $a\le H+d\ln(1+2n)/n$. Increase the threshold on $n$ to make the second term at most $\rho/(8B^2)$. Since $10e^{-c_{\ast}B^2}<\rho/4$, the two estimates put $a$ inside the required interval.

For $s\le4B$ the error $1-\ln Y_s/(sS)$ is at most $10e^{-c_{\ast} B^2/s}+\rho$, using $B^2H\ge1/2$. In (1) this error carries weight $s/2^{s+1}$. The inequality
~~~math
           s\ln2+c_{\ast} B^2/s\ge 2B\sqrt{c_{\ast}\ln2}
~~~
bounds the sum of the exponential terms by the first term in (3). The tail has weight $(2B+1)2^{-4B}$. Finally $2\sqrt{c_{\ast}\ln2}>2.24$. After dividing by $e^{-2B}$ each of the resulting three upper bounds decreases for $B\ge64$ and their sum is below $1/10$ already at $64$. This proves (3).

## Just the original multiplier and its square

One may test the **first nonzero coefficient of the deficit** on a different interval. Here is a purely integer version. Uniform binary growth is equivalent to the following statement.

> There exists one integer $K\ge64$ such that at arbitrarily large bit lengths $n$, every eligible pair satisfies
> ~~~math
> \boxed{\displaystyle
>        Y_1^K\le 2^n\le Y_1^{2K}
>         \quad\Longrightarrow\quad
>        Y_2^{\,2^{2K}}\le Y_1^{\,2^{2K+1}-1}.}                        \tag{5a}
> ~~~

If (5a) holds for a particular $K$, then $H_{\ast}\ge 1/(4K)$. For instance $K=64$ would give $H_{\ast}\ge1/256$. The strength required in the conclusion is a relative loss of just $2^{-2K-1}$ from the elementary inequality $\ln Y_2\le2\ln Y_1$.

To prove this, suppose $H_{\ast}<1/(4K)$. As above, take a unit of positive log measure below $1/(4K)$ without torsion quotients, then take a positive power with log measure $H$ satisfying
~~~math
                        7/20\le KH\le3/5.
~~~
The interval has length $1/4$. For every sufficiently large bit length use its eligible reduction, transferring the two binary partitions as above. Since $2H\le6/(5K)<1/8$, the explicit collision estimate and the packing estimate give
~~~math
       H(1-10e^{-c_{\ast}/H})\le a\le H(1+2^{-2K-3}),
       \qquad \frac{\ln Y_2}{2n}\ge H(1-10e^{-c_{\ast}/(2H)}).
~~~
Here the packing error is made small by increasing the bit length at fixed $K$ and unit. Since $c_{\ast}>9/5$, the larger of the two exponential errors is at most $10e^{-3K/2}<2^{-2K-3}$ for $K\ge64$. Hence
~~~math
    \frac{\ln2}{2}\lt Ka<\ln2,\qquad
    1-\frac{\ln Y_2}{2S}
          \le 10 e^{-3K/2}+2^{-2K-3}<2^{-2K-1}.
~~~
Thus (5a) fails at every sufficiently large bit length. This proves the claimed lower bound on $H_{\ast}$ if (5a) holds. Conversely, given uniform growth, take $K$ large enough to make its premise empty at all sufficiently large bit lengths.

The saving in (5a) is equivalent to
$\ln(Y_1^2/Y_2)\ge 2^{-2K}\ln Y_1$. Strict inequality $Y_2<Y_1^2$ at individual pairs does not give this proportional saving. The existence of a suitable $K$ remains open.

Every violation has an elementary consequence down to very small widths. Write $f(w)=\ln|S_w(x)|$. Then
~~~math
          |f(w)-aw|\le 5\cdot 2^{-2K} S\qquad(0\le w\le n).            \tag{5b}
~~~
Indeed a violation gives $\delta_2=S-(\ln Y_2)/2<2^{-2K-1}S$. Use the [two-block fiber bound (6a)](what-nearly-maximal-binary-growth-at-a-stride-forces-at-the-original-multiplier.md#a-bound-down-to-stride-two) to get $f(w)\le aw+10\delta_2$. The reverse bound follows by $f(n)\le f(w)+f(n-w)$. In particular $f(w)=aw(1+O(2^{-K}))$ on every width $w\ge 2^{-K}n$ up to $n$. If the first $w$ powers have distinct subset sums for all distinct binary words, then $w\le5\cdot2^{-2K}n/(K-1)$ by the upper end of the rate interval. Already $w=1$ rules out violations unless $n\ge(K-1)2^{2K}/5$.

## A Tauberian bound at every prime

We now work at any eligible pair, without hypotheses on its construction. Define $T=\ln(1/\epsilon)$ and $L=\ln(1/a)$. For every stride $s\ge1$ and $1\le sm\le n$,
~~~math
 \boxed{\displaystyle
    1-\frac{2^{s+2}+80}{s}\epsilon
          \le\frac{\ln |S_m(x^s)|}{asm}
          \le 1+40\epsilon\frac{n}{sm}.}                             \tag{5}
~~~
In particular, as $T\to\infty$, for $s\le T/(2\ln2)$ and $ne^{-T/2}\le sm\le n$, every one of these log counts is $asm(1+O(e^{-T/2}))$. The estimate controls widths much shorter than $n$ even though (1) contains only counts at width $n$.

To prove it, write $\delta_s=S-(\ln Y_s)/s$. Nonnegativity gives $s\delta_s\le 2^{s+1}\epsilon S$. Use the [two-block fiber bound (6a)](what-nearly-maximal-binary-growth-at-a-stride-forces-at-the-original-multiplier.md#a-bound-down-to-stride-two) at stride two. It gives
~~~math
                   \ln |S_w(x)|\le aw+10\delta_2
                                      \le aw+40\epsilon S
                                      \qquad(0\le w\le n).
~~~
This proves the upper bound in (5) by inclusion. Cut the word at $x^s$ into $b=\lfloor n/m\rfloor$ blocks of length $m$ and a final remainder of length $t<m$. By this same upper bound
~~~math
             sS-s\delta_s=\ln Y_s\le b\ln |S_m(x^s)|+ast+40\epsilon S .
~~~
Using $b\ge n/(2m)$ gives the lower bound.

Here is a consequence entirely in the prime field. Under the displayed restrictions on $s,m$ after (5), with $s\ge2$, put $A=S_m(x^s)$. Then for every $1\le j<s$,
~~~math
       \ln|(A-A)\cap x^j(A-A)|\ge (1-O(e^{-T/2}))asm.                  \tag{6}
~~~
Indeed $A+x^j A$ lies in $S_{sm}(x)$, and subtracting a fixed representation in a largest fiber gives at least $|A|^2/|S_{sm}(x)|$ distinct common differences. This proves (6) by (5).

## The degree cost of a small Abel deficit

For $T$ sufficiently large, there is a monic integer polynomial $Q$ with $Q(x)=0\bmod p$, $Q(0)=\pm1$, and
~~~math
 \boxed{\displaystyle
   D=\deg Q\ll\frac{\epsilon S}{L},\qquad
   1-O\left(\epsilon\left(\ln T+\frac{T}{L}\right)\right)
      \le\frac{\ln M(Q)}{a}\le1+O(\epsilon\ln T).}                    \tag{7}
~~~
In particular the degree is small in proportion to $S$ even when $T$ is much larger than $L$. There is a noncyclotomic irreducible factor vanishing at $x$. The measure estimate concerns the product.

Use the [lattice notation and padding properties](what-nearly-maximal-binary-growth-at-a-stride-forces-at-the-original-multiplier.md#a-bound-for-every-partition) at $u=\ln\sqrt2$. By (4), $a\le(\ln2)^2/T$. Also $40\epsilon S\ge\ln2-a$ by the one-site estimate preceding (6). Put $m=\lceil\epsilon n\rceil$. Then
~~~math
           \ln|S_m(x)|\le am+40\epsilon S\ll\epsilon S,\qquad
           B_u(m)\le48\ln|S_m(x)|\ll\epsilon S .
~~~
The second bound is the [binary comparison (1)](the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md). Thus $B_u(m)/m\ll a$. By the [codimension bound (4)](the-size-of-the-binary-support-and-derivatives-at-proportional-widths.md#an-asymptotic-for-log-support), $k_u(m)\ll\epsilon S/L$. The minimizing lattice is already nonzero there, so by padding
~~~math
                     k_u(w)\ll\epsilon S/L\qquad(w\ge m).              \tag{8}
~~~

We need better precision on $B_u(n)$ than on $B_u(m)$. Take $b=\lceil C_0 T\rceil$ for a sufficiently large absolute constant. For $U=S_n(x)$ let $\Phi$ be the absolute characteristic function of the ordinary fair sum, integrated with normalized counting measure. Fourier inversion for a sum of $b$ independent copies and the [Gaussian estimate (10)](sharp-peak-bounds-on-arbitrary-masks-and-the-width-before-saturation.md#keeping-the-codimension-term-in-the-gaussian-estimate) give
~~~math
        \ln |bU|\ge-\ln\int\Phi^b\ge (1-C e^{-cb})B_u(n).
~~~
By the [binary dilation argument (6)](what-nearly-maximal-binary-growth-at-a-stride-forces-at-the-original-multiplier.md#small-sums-of-copies-of-the-whole-support) at stride two, $\ln |bU|\le S+O(\delta_2\ln b)$. It follows that
~~~math
                     B_u(n)\le S+O(\epsilon S\ln T).                  \tag{9}
~~~

Choose $n\le w<n+k_u(n)$ at which the codimensions at $w,w+1$ agree. Such a width exists since the costs through $2n$ are below $\ln p$ by (9) and concavity. As in the [polynomial construction](what-nearly-maximal-binary-growth-at-a-stride-forces-at-the-original-multiplier.md#getting-a-polynomial-from-the-original-binary-count), at $w$ the minimizing lattice consists of the multiples of a primitive integral polynomial $Q$ with positive leading coefficient, nonzero constant coefficient and $Q(x)=0\bmod p$. Its degree satisfies (8). For $H=\ln M(Q)$ and $E(j)=\ln T_Q(j)-jH$, where $T_Q(j)$ is the Euclidean volume of its first $j$ shifts, we have
~~~math
     wH+(u-H)D+E(w-D)=B_u(w)\le\frac wn B_u(n).
~~~
Since $D=o(n)$ and $E$ is nonnegative, $H=O(a)<u$. Thus both end coefficients are units, and (9) proves the upper bound in (7). A cyclotomic factor vanishing at $x$ would have order at least $n$ and give $\ln T_Q(n-D)\ge(n-D)(\ln2)/3$ by the [cycle estimate (2)](the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#the-full-cycle), impossible here.

Write $R=S-nH$. The last display gives
$E(w-D)\le (w/n)(R+C\epsilon S\ln T)$. For a fixed sufficiently large integer $q$, use the [longer word argument (12)](what-nearly-maximal-binary-growth-at-a-stride-forces-at-the-original-multiplier.md#the-longer-word-forces-a-lower-bound-on-the-measure) with the actual deficit,
~~~math
 \begin{aligned}
  q(S-\delta_q)&=\ln Y_q
      \le qnH+C(1+\ln q)(E(w-D)+D)+O(D\ln(qn/D)),
  \\ D\ln(qn/D)&=D(\ln q+L+T)+D\ln(\epsilon S/D)
                  \ll_q \epsilon S(1+T/L).
 \end{aligned}
~~~
The Gram estimate in the first line has an absolute constant independent of $q$. In the second line use (8) and $D\ln(\epsilon S/D)\le\epsilon S/\mathrm e$. Choose $q$ once so large that $2C(1+\ln q)<q/2$. Then $q\delta_q\le2^{q+1}\epsilon S$ and moving the term in $R$ to the left proves the lower bound in (7).

## What would suffice

For example, take $B$ large and suppose there is a pair violating (2). Then $T>2B$ and $a\sim B^{-2}$. The same multiplier satisfies all of the following.

* For every $1\le s\le B$ and $ne^{-B}\le sm\le n$, the log count at width $m$ and stride $s$ is $asm(1+O(e^{-B}))$.
* For each $2\le s\le B$ in that range, (6) holds with error $O(e^{-B})$ simultaneously for all $1\le j<s$.
* The polynomial in (7) has degree $O(ne^{-2B}/(B^2\ln B))$ and log measure $B^{-2}(1+O(Be^{-2B}))$.

Thus proving (2) only for pairs satisfying these extra restrictions would suffice. The construction leading to (3) shows why a finite computation at one bit length alone would not suffice. The question is whether the small Abel deficit persists at unbounded bit lengths for each large $B$.
