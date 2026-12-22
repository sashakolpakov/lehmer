# The degree price of a first drop in ordinary binary sums

Write $H(\alpha)=\ln M(\alpha)$ for a nontorsion algebraic unit and put

~~~math
       A_m(\alpha)=\left\{\sum_{i=0}^{m-1}b_i\alpha^i:
                                         b_i\in\{0,1\}\right\}.
~~~

For a small positive $h$ let $m=m(h)$ be the first positive length at which **some** such unit has $`\ln|A_m(\alpha)|<mh`$. The first length in the [two prime indices test](two-prime-indices-force-exact-products-of-ordinary-binary-sums.md#locating-the-first-drop-exactly) uses $h=\ln(3/2)/L$ before interpolation.

Let $`H_j`$ be the least positive log measure through degree $j$. Define

~~~math
 \begin{aligned}
   D=D(h)&=\min\{j:H_j\lt h\},
   \\ T=T(h)&=\min_{j:\ H_j\lt h}\frac{j}{h-H_j},
                 & U&=\ln\frac{T}{\sqrt D}.
 \end{aligned}
~~~

Empty minima are infinite. The degree minima exist when the lists are nonempty, since at bounded degree and measure the coefficients are bounded. The minimum defining $T$ is attained when finite since its terms exceed $j/h$. The three quantities $m,D,T$ are finite together, as proved below. We give estimates as $h\to0$ through finite cases.

## The bounds at every threshold

Take **any** witness $\alpha$ at $m$ and put $d=\deg\alpha$. For **any** positive integer $q$ write

~~~math
          e=[\mathbb Q(\alpha):\mathbb Q(\alpha^q)],\qquad
          c_*=\frac{12^{-1/3}}2,\qquad L_h=\ln(1/h).
~~~

We have, uniformly,

~~~math
 \boxed{\displaystyle
    e c_* h^{-1/3}
       \left(L_h+\tfrac32\ln L_h-O(1)\right)
                      \le \frac{m}{T}\le U+\ln U+O(1).}              \tag{1}
~~~

The lower bound also holds with $e=d/\deg\gamma$ for **any** nontorsion unit $\gamma$ with $H(\gamma)\le H(\alpha)$. In particular a degree advantage at equal measure carries a cost even if it is achieved in a different field.

Two consequences are

~~~math
 \begin{aligned}
   m&\ge \frac{e c_*D}{h^{4/3}}
                    \left(L_h+\tfrac32\ln L_h-O(1)\right),
   \\ \ln m&\ge (e+1)c_*h^{-1/3}
                    \left(L_h+\tfrac32\ln L_h-O(1)\right).
 \end{aligned}                                                       \tag{2}
~~~

For a set of thresholds of relative measure tending to one on each $[u,2u]$ as $u\to0$ we get the stronger restriction

~~~math
           \boxed{\displaystyle
                \ln D\ge 2e c_* h^{-1/3}
                      \left(L_h+\tfrac32\ln L_h-O(1)\right).}       \tag{3}
~~~

For example, if $\ln D$ is less than $`(4c_*-\epsilon)h^{-1/3}L_h`$ for some fixed $\epsilon>0$ there, **every** first witness preserves its degree under **every** power. This rules out any quotient of distinct conjugates that is a root of unity. We give a separate count of exceptions on the discrete sequence of the two prime indices test below.

## Counting with the change of basis retained

If $\gamma$ has degree $b$, then for $n\ge b$,

~~~math
       \ln |A_n(\gamma)|\le
          nH(\gamma)+b\left(\ln n-\tfrac12\ln b+C\right)             \tag{4}
~~~

with an absolute $C$. Indeed use power basis coordinates in $\mathbb Z[\gamma]$. The half-open unit cubes at the distinct sums have disjoint interiors and are contained in the real zonotope of the power columns with the first $b$ columns doubled. This zonotope has volume the sum of the absolute maximal minors. Evaluating each column at all the conjugates multiplies each absolute minor by the square root of the absolute discriminant, at least one. The Euclidean norm of the evaluated minors is at most $(2\sqrt n)^b e^{nH(\gamma)}$, by Cauchy–Binet and Hadamard on the rows. Passing to the sum costs at most $\binom{n}{b}^{1/2}\le(\mathrm{e} n/b)^{b/2}$, as in the [power zonotope estimates](../2026-12-21/rigidity-for-the-two-sumsets-at-one-prime.md#filling-the-real-box-up-to-a-thin-boundary). This proves (4).

Given finite $T$, take a minimizing index $j$ and a unit $\gamma$ attaining $`H_j`$. Its degree is exactly $j$, since a smaller degree would improve the minimum. Put

~~~math
               n=\left\lceil T(U+\ln U+C+2)\right\rceil .
~~~

Here $U\ge \frac12\ln D+\ln(1/h)\to\infty$ and $n\ge j$. As $j\ge D$,

~~~math
    \ln n-\tfrac12\ln j+C \le U+\ln U+C+o(1)
                       <\frac nT=\frac{n(h-H_j)}j .
~~~

Consequently (4) gives a strict crossing by $n$, proving the upper bound of (1).

Conversely a witness at a finite $m$ satisfies $`H(\alpha)\le m^{-1}\ln|A_m(\alpha)|<h`$ for sufficiently small $h$. Indeed apply the [Gaussian and ordinary binary estimates](../2026-12-19/a-single-collision-or-bounded-expansion-at-one-fixed-stride.md#the-exact-cost-of-the-fixed-cutoff) first at cutoff $(\ln2)/68$ to place $H(\alpha)$ in the range of the binary estimate. This proves the finiteness claim.

## A uniform lower bound for the excess over the measure

Write $H=H(\alpha)$ and $R=m/d$. The first $d$ powers are independent, so $R\ge(\ln2)/h$ at a crossing. The [fourth root bound (1)](../2026-12-21/the-second-term-in-the-fourth-root-bound.md) gives

~~~math
       R\ge 24^{-1/3}h^{-4/3}
                          \left(\ln R+\ln\ln R-O(1)\right).
~~~

First insert $R\ge(\ln2)/h$ to get $`\ln R\ge \tfrac43 L_h+\ln L_h-O(1)`$. Reinserting this gives

~~~math
       R\ge \tfrac43\,24^{-1/3} h^{-4/3}
                    \left(L_h+\tfrac32\ln L_h-O(1)\right).           \tag{5}
~~~

If $`H<h/3`$, we have $m(h-H)>(2/3)mh$. The leading constant from (5) is then $`(8/9)24^{-1/3}>c_*`$. If $H\ge h/3$, then (5) ensures

~~~math
                 R\ge (c_*/3)H^{-4/3}\ln(1/H)
~~~

for all sufficiently small $h$, since $`(c_*/3)3^{4/3}<(4/3)24^{-1/3}`$. Now use the [excess estimate (2)](../2026-12-21/the-second-term-in-the-fourth-root-bound.md) at this $H$. With the strict crossing it gives, in either case,

~~~math
         m(h-H)\ge c_* d h^{-1/3}
                        \left(L_h+\tfrac32\ln L_h-O(1)\right).        \tag{6}
~~~

For any unit $\gamma$ as in the statement, $T\le(\deg\gamma)/(h-H)$. For the power index use the relative norm of $\alpha$ down to $\mathbb Q(\alpha^q)$. Its $`q`$th power is $\alpha^{eq}$, so this unit is nontorsion. It has degree at most $d/e$ and absolute logarithmic height $eH/d$, hence log measure at most $H$. These comparisons and (6) prove the lower bound in (1).

The first line of (2) uses $T\ge D/h$. For the second line, the [degree bound (3)](../2026-12-21/the-second-term-in-the-fourth-root-bound.md) applied at $`H_D<h`$ gives

~~~math
           \ln D\ge 2c_* h^{-1/3}
                        \left(L_h+\tfrac32\ln L_h-O(1)\right).        \tag{7}
~~~

Indeed with $Y=\ln D$ it first gives $Y\ge (9/4)^{1/3} h^{-1/3}(\ln Y-\tfrac12\ln\ln Y-O(1))$. Then $`Y\gg h^{-1/3}L_h`$, and inserting this lower bound back into the eventually increasing parenthesis proves (7). Apply (4) at length $m-1$ to a unit of degree $b\le d/e$ and measure at most $H$ as above. The length suffices for the power index or any degree advantage since $m>d$. For $`e<1`$ the desired inequality follows already by taking $e=1$. Minimality gives

~~~math
       (m-1)(h-H)\le b(\ln m-\tfrac12\ln b+C).
~~~

Combining with (6), $b\ge D$ and (7) proves the second line of (2).

## The distribution of the extra factor in the time bound

Define

~~~math
              V(h)=\frac{T(h)h}{D(h)}
                   =\left(\sup_{j\ge D(h)}\frac{D(h)}j
                                       (1-H_j/h)\right)^{-1}.
~~~

This factor records how fast a further increase of degree improves the measure. From (1),

~~~math
 \boxed{\displaystyle
   m\le\frac{D}{h}V(h)
       \left(\tfrac12\ln D+\ln(V(h)/h)+\ln U+O(1)\right).}           \tag{8}
~~~

Take the case of arbitrarily small positive log measures, so all thresholds are finite. Otherwise there are no finite cases for sufficiently small $h$. On $[u,2u]$ group the thresholds according to $`2^j\le D(h)<2^{j+1}`$. The corresponding interval $`I_j`$ is the intersection with

~~~math
               (H_{2^{j+1}-1}, H_{2^j-1}] .
~~~

Write $`\delta_j=\int_{I_j}dh/h`$. The monotonicity of the degree minima makes the total variation $`\sum_j\delta_j=\ln2`$. Each bin has the bound, for $`\lambda_j\ge4`$,

~~~math
         \int_{I_j}{\bf1}_{V(h)>\lambda_j}\frac{dh}h
                      \le \min\{\delta_j,4/\lambda_j\}.             \tag{9}
~~~

Indeed using the last degree of the bin gives $`V(h)\le2h/(h-H_{2^{j+1}-1})`$. The bad part is therefore confined to a log interval of length at most $`-\ln(1-2/\lambda_j)\le4/\lambda_j`$.

For a common $\lambda$ this bounds the exceptional measure by

~~~math
       \sum_j\min\{\delta_j,4/\lambda\}
          \ll \frac{1+\ln(D(u)/D(2u))}{\lambda}.
~~~

Thus on any interval with bounded ratio of these degrees, (8) gives $`m\ll_\epsilon (D/h)\ln D`$ outside relative measure $\epsilon$, since (7) implies $\ln(1/h)=o(\ln D)$. More generally one may use the actual bin lengths. For example, except on relative measure at most $\epsilon$, the factor $V(h)$ on each occupied bin of positive length is at most $`4/(\epsilon\delta_j)`$, by summing (9).

A bound independent of these lengths follows by taking $`\lambda_j=j\ln j(\ln\ln j)^2`$ for large $j$. The sum of $`1/\lambda_j`$ converges, and the first occupied bin tends to infinity by (7). Hence outside relative measure $o(1)$,

~~~math
    V(h)\ll(\ln D)(\ln\ln D)(\ln\ln\ln D)^2,
       \qquad
    m\ll\frac D h(\ln D)^2(\ln\ln D)(\ln\ln\ln D)^2 .                \tag{10}
~~~

These assertions hold for ordinary relative length as well, since $1/h$ varies by a factor of two on the interval. In particular $m\le D(\ln D)^5$ there for small $h$, because (7) implies $1/h\ll (\ln D/\ln\ln D)^3$.

Under (10) the upper estimate of (1) becomes $m/T\le\tfrac12\ln D+O(\ln\ln D)$. The lower estimate proves (3). To see the uniformity in $e\ge1$, if $`\ln D>4e c_*h^{-1/3}L_h`$ there is nothing to check. Otherwise $`\ln\ln D\ll\ln(2e)+L_h=O(eh^{-1/3})`$, which fits into the error in (3).

## Integer thresholds of the two prime indices test

Fix $a>0$, for example $a=\ln(3/2)$, and let $h=a/L$ at integers $K\le L\le2K$. For any $R>0$, among the indices with finite $D$ and $\ln D\le R$, estimate (3) holds except for at most $O(R+1)$ indices, uniformly in $R$ for large $K$.

Indeed there are $O(R+1)$ degree bins. In each bin take the exceptional condition $V(h)>K^2$. Its log interval has length at most $4/K^2$ by the proof of (9), whereas adjacent $\ln(a/L)$ have spacing at least $1/(2K)$. There is at most one exception per bin. On the remaining indices $U=\tfrac12\ln D+O(\ln K)$ and $\ln K=O(\ln\ln D)$ by (7). This is sufficient for the same proof of (3).

In particular for each fixed $\epsilon>0$, at all but $`O_a(K^{1/3}\ln K)`$ indices in $[K,2K]$, the following implication holds for **every** first witness,

~~~math
       \ln D\lt(4c_*-\epsilon)h^{-1/3}L_h
       \quad\Longrightarrow\quad
       \mathbb Q(\alpha^q)=\mathbb Q(\alpha)
                              \quad\text{for all }q\ge1 .
~~~

Use $`R=C_a K^{1/3}\ln K`$ to cover the displayed range and exclude $e\ge2$ by (3). The same exceptional count is a vanishing fraction even on any subinterval of length $K^{2/3}$.

## Why the change in degree matters

There is a limitation to using only monotonicity and the scale of (7). Consider the comparison sequence

~~~math
          B_j=C\left(\frac{\ln\ln j}{\ln j}\right)^3
~~~

for sufficiently large $j$, extended monotonically to earlier indices. Take a large constant $C$ so its degree function satisfies (7). For this calculation alone form $D,T,V$ from $`B_j`$ in place of $`H_j`$. Then $V(h)\asymp\ln D(h)$. Indeed the derivative of $`\ln B_j`$ with respect to $\ln j$ is $-3(1-1/\ln\ln j)/\ln j$. For $j\ge D$ this gives

~~~math
     1-\frac{B_j}h\le \ln\frac{B_{D-1}}{B_j}
                        \ll\frac{\ln(j/(D-1))}{\ln D}.
~~~

Multiplying by $D/j$ gives $O(1/\ln D)$, and taking $j=2D$ gives the matching lower bound using $`h>B_D`$. In this model $`h^{-1/3}L_h\asymp\ln D`$, so the two sides of (1) at $e=1$ would both have order $\ln D$. The resulting length scale would be $(D/h)(\ln D)^2$.

This comparison makes no assertion that the model is realizable by algebraic units. An improvement to $(D/h)(\ln D)^{1+o(1)}$ for all typical thresholds would require further information excluding this behavior. The bounds above constrain the first length and its possible witnesses. They leave the existence of arbitrarily small positive log measures open.
