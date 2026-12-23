# The Abel sum from perturbing one slope by a binary word

## A moment on every translate

Choose an $n^3$-bit prime $p$ and an element $x$ of order at least $n^3$ minimizing the number of ordinary binary sums on $n$ sites over all such inputs. Keep this input fixed. Use

~~~math
 A_v=\sum_{j=0}^{v-1}\{0,x^j\},\quad A=A_n,\quad S_v=\ln|A_v|,\quad
 S=S_n,\quad s=r(n)=S/n,\quad Z=2S-S_{2n}.
~~~

Let $Y$ be uniform on the **distinct** elements of $A$. For $`u\in\mathbb F_p`$ put

~~~math
        B(u)=|A+uA|,\qquad L(u)=|A|^2/B(u),\qquad
        M(u)=\max_{a\in\mathbb F_p}\#\{(v,w)\in A^2:v+uw=a\}.
~~~

Use $n$ sufficiently large and $s$ sufficiently small. There are absolute $\rho,C>0$ such that for every $`z\in\mathbb F_p`$, $`w\in(A-A)\setminus\{0\}`$,

~~~math
        \boxed{\displaystyle
         1\le \mathbb E M(z+wY)^{1-s^\rho}
                          \le \exp(C s^{2\rho}Z).}                     \tag{1}
~~~

One can replace $M$ by $L$. In particular

~~~math
     \Pr\big(B(z+wY)\le |A|^2 e^{-t}\big)
         \le\exp\big(-(1-s^\rho)t+C s^{2\rho}Z\big)
                       \qquad(t\ge0).                                 \tag{2}
~~~

There is **no hypothesis on later minimum rates**. At the scale $t=Z/2$, for example, the exceptional fraction is at most $\exp(-(1/2-o(1))Z)$. This applies even at the center $z=x^n$ where $`B(z)=|A|^2 e^{-Z}`$. The comparison uses an additive translate of the set of slopes, with no averaging over translations.

Here is a positive quantity that measures how the support changes on adding a full word to a chosen slope,

~~~math
  R(z,w)=-2\ln\mathbb E\min\left(1,\sqrt{\frac{B(z)}{B(z+wY)}}\right).
~~~

In particular, $R$ is defined by two word counts in one prime cycle and a bounded average. For any $1\le h\le n$ take

~~~math
     z=x^h+\sum_{0\le j\le h/2} c_j x^j,\qquad
     c_j\in\mathbb Z,\qquad \ln(2+\sum_j |c_j|)\le s^{-\rho}.
~~~

Uniformly in all these choices and $w$ as above,

~~~math
       \boxed{\displaystyle
          R(z,w)=2S-S_{n+h}+O(s^{2\rho}Z).}                           \tag{3}
~~~

At $h=n$ one individual such experiment recovers $Z$ up to a power saving. At short delays the same experiments give a series with the [exact Abel comparison](#recovering-the-rate-drops). We first prove the moment bound.

## A height estimate using many summands

Let $K$ be a number field of degree $d$ and $U$ a nonempty finite subset such that every difference of two elements is an algebraic integer. Use all embeddings $\sigma:K\to\mathbb C$, with conjugate embeddings counted separately. Suppose $`\sum_\sigma\ln\max(1,|\sigma u|)\le H`$ for every $u\in U$. For any integer $m\ge2$, with $mU$ denoting the sum of $m$ copies, we claim

~~~math
         \boxed{\displaystyle
       m\ln|U|\le\ln|mU|+(m-1)H+O(md\ln(2m)).}                       \tag{4}
~~~

This extends the [two-summand bound (9)](the-extra-growth-for-two-coefficients-from-a-short-word.md#counting-algebraic-integers-by-their-sums). Pass to a largest class with the signs of all real and imaginary components fixed, assigning zeros consistently. This loses at most $4^d$ in size. For each sum $`a=\sum_i u_i`$ of $m$ elements of this class define

~~~math
       t_{i,\sigma}=\lceil\ln\max(1,|\sigma u_i|)\rceil,\qquad
       b_\sigma=\max_i t_{i,\sigma}.
~~~

Since all complex values at a given embedding belong to the same closed quadrant, $`\max_i|\sigma u_i|\le|\sigma a|\le m\max_i|\sigma u_i|`$. Thus $a$ allows at most $(2+\lceil\ln m\rceil)^d$ choices of $b$.

Fix $a$ and all the bins. At each archimedean place omit one coordinate $i$ attaining the maximum bin there, with the same choice at conjugate embeddings. In the remaining $(m-1)d$ real dimensions the points are separated in maximum norm by at least $1/m$, using complex modulus on a complex coordinate. Indeed two distinct tuples have a nonzero integral difference in at least one summand, so at some embedding that difference has modulus at least one by the product formula. If this is the omitted coordinate, its difference is the negative sum of the retained differences there.

Packing balls of radius $1/(2m)$ gives a log count of at most

~~~math
 \begin{aligned}
    \sum_{i,\sigma} t_{i,\sigma}-\sum_\sigma b_\sigma+O(md\ln(2m))
        &=(1-1/m)\sum_{i,\sigma}t_{i,\sigma}
                -\frac1m\sum_{i,\sigma}(b_\sigma-t_{i,\sigma})
                     +O(md\ln(2m))
        \\ &\le(m-1)H-\frac1m\sum_{i,\sigma}(b_\sigma-t_{i,\sigma})
                     +O(md\ln(2m)).
 \end{aligned}
~~~

For fixed $b$ the nonnegative deficits determine the bins. Summing in cardinalities costs at most $(1-e^{-1/m})^{-md}$, absorbed in the displayed error. Sum now over $b$ and $a$, and restore the sign classes to obtain (4).

## The high moment on the prime cycle

Put $g(u)=\ln B(u)-S$. We use the [height bound (7)](dividing-a-list-of-dilates-at-several-powers-of-the-multiplier.md#a-direction-estimate-at-every-intervening-width) at width $n$, the [ordinary alphabet estimate (5)](dividing-a-list-of-dilates-at-several-powers-of-the-multiplier.md#several-roots-and-their-common-cost) and the winning unit $\alpha$ of that argument. For some absolute $\eta>0$ write $e=s^\eta Z$. With exponents decreased if necessary, $d=[\mathbb Q(\alpha):\mathbb Q]\ll e$, $1\ll e$ and

~~~math
        \ln |j A_v|\le S_v+O(e\ln(2j))\qquad
                          (n\le v\le2n,\ j\ge1) .                     \tag{5}
~~~

The bound also holds at $\alpha$ for the binary set $\mathcal A$ of length $n$, by the [algebraic alphabet estimate](a-summable-doubling-bound-at-every-ordinary-minimum.md#the-finite-counts) and its proof with the excess bounded by $O(Z)$.

We have $L(u)\le M(u)\le e^{O(e)} L(u)$. The lower bound is averaging. For the upper bound add each pair in one largest fiber to one representative per output to inject into $(2A)^2$ and use (5).

Fix $`C_0e<t\le S`$ with $`C_0`$ a sufficiently large absolute constant. For each slope $u=z+wy$ with $y\in A$ and $g(u)\le S-t$, the height bound gives a lift $`\beta_u\in\mathbb Q(\alpha)`$, a ratio of two signed readings with nonzero denominator modulo $p$, of field height at most $S-t+O(e)$. Use the zero lift for zero. All these lifts belong to **a single translate** of $\tilde w\mathcal A$, where $\tilde w$ is a signed reading lifting $w$. Indeed for any two such slopes

~~~math
          \beta_u-\beta_{u'}=\tilde w(\tilde y-\tilde y')
~~~

with the corresponding binary lifts. After clearing the two denominators this holds modulo $p$ and the difference has degree below $4n$ and coefficient one-norm $O(n^4)$. A nonzero value at $\alpha$ has log absolute norm at most $`4n\ln M(P)+d\ln(C n^4)<\ln p`$ for large $n$, where $P$ is the minimal polynomial of $\alpha$ and $C$ is an absolute constant and $\ln M(P)\le s$. This proves the identity. In particular the differences are integral even for an arbitrary translation $z$.

Let $U$ be the set of these lifts. Distinct slopes give distinct lifts. If $U$ is nonempty, $`\ln|mU|\le S+O(e\ln(2m))`$ by (5). Apply (4) with $H=S-t+O(e)$ and divide by $m$. Since $w\ne0$ we obtain

~~~math
    \Pr(\ln L(z+wY)\ge t)
                \le\exp\big(-(1-1/m)t+O(e\ln(2m))\big).               \tag{6}
~~~

By increasing the implied constant this holds for every $t\ge0$, including the empty case. Take $`0<\rho<\min(\eta/5,1/4)`$ and $m=\lceil 2s^{-\rho}\rceil$. Integrate (6) against $`(1-s^\rho)e^{(1-s^\rho)t}\,dt`$ on the positive axis, adding one for the value at zero. The remaining exponential has decay parameter at least $s^\rho/2$. The total log cost $O(e\ln(2m)+\ln(1/s))$ is $O(s^{2\rho}Z)$. The comparison of $M$ and $L$ proves (1).

## A short perturbation and a full perturbation

For every center $z$ one has

~~~math
            0\le \ln L(z)-R(z,w)\ll s^{2\rho} Z.                     \tag{7}
~~~

In fact the integrand defining $R$ is between $1/\sqrt{L(z)}$ and $\sqrt{L(z+wY)/L(z)}$. Use (1) since $1-s^\rho\ge1/2$.

We prove $`\ln B(z)=S_{n+h}+O(s^{2\rho} Z)`$ for the centers in (3). Put $`f(T)=T^h+\sum_{j\le h/2}c_j T^j`$ and $`c=1+\sum_j |c_j|`$. The upper bound follows from (5), since the coefficients of $a(T)+f(T)b(T)$ for binary polynomials of length $n$ have modulus at most $1+c$ and length at most $n+h$.

Conversely let $u(T)$ be any binary polynomial of length $n+h$. We express it as $a(T)+f(T)b(T)$ with both lengths at most $n$ and integer coefficients of modulus at most $1+c^2$. Use only the top $h$ positions $[n-h,n)$ in $b$. In the top $h$ output positions $[n,n+h)$ the coefficient map of multiplication by $f$ is $I+N$, where every off-diagonal shift in $N$ lowers the index by at least $h/2$. Thus $N^2=0$. The inverse $I-N$ of $I+N$ gives $b$ with coefficients bounded by $c$. Now $a=u-f b$ has the claimed bound. Evaluating at $x$ shows that $`A_{n+h}`$ lies in a sum of $O(1+c^2)$ copies of $A+zA$ up to translation. By the [covering argument following (5)](dividing-a-list-of-dilates-at-several-powers-of-the-multiplier.md#several-roots-and-their-common-cost), this costs $O(e\ln(2c))=O(s^{2\rho}Z)$ in logarithms. This proves (3) via (7).

In particular, with $h=n$ each of these centers satisfies

~~~math
 \Pr\left(\frac{B(z+wY)}{B(z)}\le e^{Z/2}\right)
                  \le \exp\big(-(1/2-O(s^\rho))Z\big).                \tag{8}
~~~

Thus a sufficient finite inequality for uniform growth would be to find, at every sufficiently large small-rate minimum, even **one** allowed choice of input, $z,w$ for which the fraction in (8) is at least $e^{-Z/3}$. One can alternatively ask for a lower bound on the clipped average defining $R$. We have no such lower bound at this scale.

## Recovering the rate drops

At just the dyadic lengths $n=2^i$ set $`s_i=r(n)`$, take $h=n$ in (3), and write $`a_i=R(z,w)/S`$. At sufficiently large indices of small rate,

~~~math
           \tfrac12\ln(s_{i-1}/s_i)\le a_i\le 3\ln(s_i/s_{i+1}).
                                                                         \tag{9}
~~~

Indeed the [supporting line comparison used for (8)](a-greedy-code-and-the-zero-paths-at-one-cut.md#one-sparse-block-per-dyadic-length-suffices-for-boundedness) gives $`n(s_{i-1}-s_i)\le (1+o(1))Z`$, while $`Z\le 2n(s_i-s_{i+1})`$. Now apply (3). These dyadic rates are nonincreasing by concatenation at the lifted unit. Multiply by $t^{i-I}$ and sum for $`0<t<1`$. If $`s_I`$ is sufficiently small, the Abel series of $`a_i`$ is bounded along a sequence $t\uparrow1$ exactly when the rates stay positive in the limit. This follows by positivity and telescoping. It uses just one experiment per doubling.

There is also a comparison with coefficient one. Use the [left endpoint estimate (3)](sparse-intersections-that-recover-the-drop-in-the-minimum.md#a-count-at-one-multiplicative-shift) with $N=2^i$, $`L_i`$ the least power of two at least $`s_i^{-\beta}`$ capped at $N$, and $`h=N/L_i`$, with $\beta$ sufficiently small and $`\beta<\rho`$. For each $n=N+jh$, $`0\le j<L_i`$, choose the input, center and scale anew as in (3). Put

~~~math
        W_i=\sum_{j=0}^{L_i-1}
           \left(\frac{R(z,w)-S(1-h/n)}{S(1+h/n)}\right)_+ .
~~~

Then, for some $\gamma>0$ and all sufficiently large $I$ with $`s_I`$ sufficiently small,

~~~math
 \boxed{\displaystyle
       \sum_{i\ge I}\left|W_i-\ln(s_i/s_{i+1})\right|
                                   \ll s_I^\gamma.}                    \tag{10}
~~~

Indeed in the cited estimate use $A$ itself. The log largest fiber at $x^h$ equals $`2S-S_{n+h}+O(e)`$ by the fiber comparison above and $`A_{n+h}\subseteq A+x^h A\subseteq 2 A_{n+h}`$. Replacing it by (3) costs $O(s^{2\rho} Z/S)$ per endpoint. On the doubling interval $`s\asymp s_i`$ and $`s^{2\rho}Z/S\le 2s^{2\rho}(s-r(2n))/s\ll P_i`$ for the [majorant errors in (10)](a-poisson-integral-of-the-multiplicative-spectrum-and-the-abel-sum.md#the-poisson-kernel-and-the-short-interval). Choose the exponent $\delta$ there at most $2\rho$ and take $`\beta<\delta`$. Their stated tail bound absorbs the $`O(s_i^{-\beta})`$ endpoints at total cost $`O(s_I^{\delta-\beta})`$. This proves (10).

Consequently, for $`|t|<1`$,

~~~math
  \sum_{i\ge I}W_i t^{i-I}
      =(1-t)\sum_{i\ge I}\ln(s_I/s_{i+1})t^{i-I}+E_I(t),
                  \qquad \sum_{k\ge0}|[t^k]E_I|\ll s_I^\gamma .
~~~

This is the Abelian comparison. The Tauberian implication uses $`W_i\ge0`$. A uniform bound along real radii approaching one bounds each finite partial sum, so (10) bounds the total log drop. The [transfer to the original prime size](a-power-error-in-the-abel-mean-at-the-original-prime-size.md#the-reciprocal-rate) then gives uniform exponential growth. Conversely a positive limiting rate bounds both series of nonnegative coefficients on the left of the comparisons (9) and (10), when the small-rate tail is present. The moment estimate proves the comparisons and leaves the boundedness question open.
