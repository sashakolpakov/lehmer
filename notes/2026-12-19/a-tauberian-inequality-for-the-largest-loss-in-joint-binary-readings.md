# A Tauberian inequality for the largest loss in joint binary readings

At a single prime, a loss in one joint reading propagates to every integer dilation of the list of exponents. This gives a Tauberian converse with explicit errors. A single Abel mean bounds **every** individual loss at much smaller scales, even if initially only one exceptional list is known. A second mean at an earlier scale supplies the reverse bound.

## The coefficients at any multiplier

Take $y\ne0$ in a finite field, a positive width $n$, and let $S$ denote the log count of binary readings on $1,y,\ldots,y^{n-1}$. Write $Q$ for twice $S$ minus the log count at twice the width. Assume $Q>0$. For a finite nonempty set $I$ of positive integers put

~~~math
    W(I)=\sum_{v\in I}v,\qquad
    V(I)=\ln\#\left\{\left(\sum_{i=0}^{n-1}b_i y^{vi}\right)_{v\in I}:
                                       b_i\in\{0,1\}\right\}.
~~~

Define

~~~math
 \begin{aligned}
    D_k&=\max_{W(I)\le k}\{S W(I)-V(I)\},
    \\ g_k&=\exp(-D_k/(kQ)),
    \\ A(M)&=(1-e^{-1/M})\sum_{k\ge1}e^{-(k-1)/M}g_k
                                    \qquad(M>0).
 \end{aligned}                                                         \tag{1}
~~~

Each coefficient is in $[0,1]$. Indeed $V(I)\le S W(I)$ by inserting zeros at stride $v$ and splitting into $v$ words of length $n$ for each reading separately. Thus the series converges, with tail after $K$ bounded by $e^{-K/M}$ even if $S/Q$ is large. Taking the exponential before averaging keeps the same normalization at every prime.

**Theorem 1.** There is an absolute constant $C$ such that for all positive integers $k$ and all $0<L\le k\le M$,

~~~math
 \boxed{\displaystyle
          A(M)-C\frac{k}{M}\ln\left(\frac{eM}{k}\right)
            \ \le\ g_k\ \le\ A(L)+C\frac{L+1}k .}                    \tag{2}
~~~

In particular, for any one list $I$ of weight $w\le M$,

~~~math
    V(I)\ge w\left[S+Q\ln\left(
                    A(M)-C\frac wM\ln\frac{eM}w\right)\right]           \tag{3}
~~~

whenever the logarithm has positive argument. The estimates hold also when the allowed lists are restricted to singletons.

## Propagation of one loss

For integers $a\ge1$ put $`aI=\{av:v\in I\}`$. Then

~~~math
            V(aI)\le aV(I),\qquad
            D_b\ge \lfloor b/k\rfloor D_k\qquad(b\ge k).             \tag{4}
~~~

In fact evaluate the length-$`an`$ word obtained by inserting zeros at spacing $a$ in all coordinates of the tuple for $I$. Break it into $a$ words of length $n$. Within a block the bits for the whole tuple are still the same. The starting positions give only fixed diagonal multipliers. Hence the number of possible tuples is at most the $`a`$th power of the original number. Dilating a maximizing list at $k$ by $a=\lfloor b/k\rfloor$ proves the second inequality.

For $b\ge k$, (4) implies

~~~math
       g_b\le g_k^{k\lfloor b/k\rfloor/b}\le g_k+C k/b .
~~~

The exponent is at least $1/2$ and differs from one by at most $k/b$. Use the uniformly bounded derivative in $t$ of $x^t$ for $0\le x\le1$, $1/2\le t\le1$. Average this estimate for $b\ge k$ with the geometric weights of mean scale $M$. Earlier indices have total mass at most $k/M$. The error through $M$ costs at most $C(k/M)\sum_{k\le b\le M}1/b$, and the error beyond $M$ is $O(k/M)$. This proves the left side of (2).

For $b\le k$ use the same argument with indices exchanged, obtaining $g_k\le g_b+C b/k$. The latter inequality is also true for $b>k$ with $C\ge1$. Average at scale $L$, using the mean $1/(1-e^{-1/L})\le L+1$. This proves (2), and (3) follows by taking logarithms and using $SW(I)-V(I)\le D_w$.

## The forced Abel value

Consider a sequence of finite experiments with $\rho=S/n\to0$. The following assertions are equivalent.

1. $A(M)\to e^{-1}$ for every choice of scales with $M\to\infty$ and $\rho M\to0$.
2. $D_k/(kQ)\to1$ for every choice of integers with $k\to\infty$ and $\rho k\to0$.

Indeed for the first implication take $L=\sqrt k$ and $M=\sqrt{k/\rho}$ in (2). For the other, at any such scale $M$ the coefficients converge uniformly to $e^{-1}$ for $\sqrt M\le k\le\sqrt{M/\rho}$. Otherwise select an exceptional index from each failing interval. The geometric mass outside that interval tends to zero.

**Theorem 2.** If uniform exponential growth fails, both assertions hold on one sequence of original prime bit lengths $n=2^j$, at the [same near-minimal multipliers](all-short-strides-at-one-near-minimum-in-the-original-prime.md#the-finite-conclusion). They hold both for all lists and for singletons alone. In fact for some absolute $c>0$, uniformly in $1\le k\le c/\rho$,

~~~math
      1-O(1/k)-o(1)\le D_k/(kQ)\le 1+o(1).                           \tag{5}
~~~

Here $S,Q,\rho$ are computed at the near-minimizer itself. The change from the exact minimum costs $o(Q)$ in $S$ and $Q$ by (1) of the linked theorem. Decrease the absolute range constant there to account for the resulting $1+o(1)$ change in rate. The lower bound on every joint log count in (2) there gives the upper bound in (5). For the other direction use the single list $`\{k\}`$ and the upper bound on its log count.

For $1\le M\le c/\rho$, summing (5) gives

~~~math
 \left|A(M)-e^{-1}\right|
   \le o(1)+O\left(\frac{\ln(2M)}M\right)
                          +\exp\!\left(-\frac{c}{2\rho M}\right).
                                                                         \tag{6}
~~~

Indeed the expected reciprocal index is $O(\ln(2M)/M)$ and we use the full unit bound after $\lfloor c/\rho\rfloor$. No estimate on how fast $\rho$ tends to zero relative to $j$ is required.

## A sufficient estimate at just one argument

At each $n=2^j$ let $`S_*`$ be the minimum over $n$-bit primes and multipliers of order at least $n$. Consider all pairs in this range with

~~~math
       0\le S-S_*\le Q/10,\qquad
       \frac{S}{j(\ln j)^3}\le Q\le\frac{S\ln j}j .
~~~

For uniform growth it suffices to prove that for some absolute $\delta,\eta>0$, at every sufficiently large such width and every such pair with $\rho\le\eta$,

~~~math
                     \left| A(\rho^{-1/2})-e^{-1}\right|\ge\delta .     \tag{7}
~~~

Either choice of allowed lists suffices. Indeed the sequence given by Theorem 2 meets both conditions by the bounds on the original loss, so (7) contradicts (6). Equivalently one can test the sum in (1) just through $\lceil \rho^{-1/2}\ln(2/\delta)\rceil$ with a fixed separation $\delta$ there, because the missing weight is at most $\delta/2$.

There is a second way to use (2) without the reference value. Write $A_{\rm all},A_{\rm single}$ for the two Abel means. The existence of any list of weight $w\le M$ gives

~~~math
  A_{\rm single}(M)-A_{\rm all}(M)
       \ge A_{\rm single}(M)
           -\exp\!\left(\frac{V(I)-w S}{wQ}\right)
           -C\frac wM\ln\frac{eM}{w}.
~~~

Thus one unexpectedly small joint reading can separate the two means at a larger scale. Both means must converge to the same value at the selected pairs. No separation in (7) or between the means has been established.
