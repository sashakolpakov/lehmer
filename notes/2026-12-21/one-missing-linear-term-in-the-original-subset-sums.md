# One missing linear term in the original subset sums

## The finite problem

For an $n$-bit prime $p$ and $`x\in\mathbb F_p^\times`$ of order at least $n$, form the sets

~~~math
   Y=\sum_{i=0}^{n-1}\{0,x^i\},\qquad D=Y-Y,\qquad
   D^\times=D\setminus\{0\},\qquad R=D^\times/D^\times .
~~~

If $`R\ne\mathbb F_p^\times`$, let $z$ be the **least positive integer** outside $R$ in $[1,p-1]$. In particular $z-1\in R$ since $1\in R$. Find an absolute integer $k\ge2$ such that

~~~math
 \boxed{\displaystyle
        D^\times\ \cap
             \ \left(z^2D+z^3D+\cdots+z^kD\right)\ne\varnothing .}       \tag{1}
~~~

The requirement is for every sufficiently large $n$ and every eligible pair with $R$ proper. There is no test to pass when $R$ is full. The entire experiment uses the one set $Y$. In words, some nonzero difference of subset sums must be obtainable using the same differences at powers of $z$ starting at the square.

**Theorem.** This problem is equivalent to uniform exponential growth, meaning $`\ln|Y|\ge\delta n`$ for an absolute $\delta>0$ and all sufficiently large eligible inputs. It is still equivalent if one asks for (1) only at arbitrarily large bit lengths, at all but a vanishing fraction of primes of those bit lengths, and only at primitive roots. One may further replace the least missing integer by **any one** choice from

~~~math
       E=\{z\in\mathbb F_p^\times\setminus R:z-1\in R\}.
~~~

Under uniform growth (1) actually holds for every nonzero $z$. Conversely, if growth fails then at the pairs minimizing $`|Y|`$ the first successful index is determined up to a relative error tending to zero, as specified below.

The missing linear term matters. For $z\in E$ there is always a two-digit relation for $z-1$, and there is none for $z$. Requiring a nonzero constant rules out an equality confined to the later digits.

## Direct addition until the first success

For any nonzero $z$ put $`Y_j(z)=Y+zY+\cdots+z^{j-1}Y`$, with $`Y_0(z)=\{0\}`$. If (1) fails at $k$, the addition map on $`Y\times z^2 Y_{k-1}(z)`$ is injective, by subtracting two pairs. It is then injective with any shorter second set as well. In particular for $2t\le k+1$,

~~~math
                      |Y|^t |Y_{k+1-2t}(z)|\le p.                  \tag{2}
~~~

Indeed take the digits at $0,2,\ldots,2t-2$ followed by an arbitrary value of the remaining interval starting at $2t$. Equality forces agreement at position zero. Subtract that digit and divide by $z^2$ to continue. This is an assertion of injectivity in the $t$ individual digit values and the **value** of the suffix.

Write $`S=\ln|Y|`$, $\lambda=\ln p$. Under uniform growth take $t>\ln(2)/\delta$ and $k=2t$. Then (2) is impossible. This proves the forward implication. It also shows that the first successful index $q(z)$ always exists, with $q(z)\le2\lfloor\lambda/S\rfloor+2$.

## Why the test suffices

Suppose growth fails and fix $k\ge2$. Use the [primitive root construction with a fixed unit](fractional-shifts-of-ordinary-windows-at-one-primitive-root.md#choosing-the-primitive-root) of sufficiently small positive log measure $H$, with $`(k+4)H<\ln2`$. It gives a fixed positive fraction of primes at every sufficiently large bit length, each with a primitive root $x$ reducing a unit $\beta$ from a fixed finite list. Write $F=\mathbb Q(\beta)$, $d=[F:\mathbb Q]$, and $A$ for the native set of sums of the first $n$ powers of $\beta$. Use a degree-one prime of reduction, available since the field and order are fixed for each unit. The [binary count bounds](../2026-12-20/primitive-root-readings-from-independent-units.md#exact-binary-partitions-through-width-kn) and the norm bound on differences give

~~~math
                  |A|=|Y|,\qquad nH\le S\le nH+O_\beta(\ln n).
~~~

In particular $R$ is proper since $`|R|\le |Y|^4<p-1`$. We show that (1) fails for every $z\in E$.

Lift $z$ to $u=1+a/b$ with $a,b\in A-A$ both nonzero. The numerator $a+b$ and denominator $b$ are local units. Write $(u)=\mathfrak a/\mathfrak b$ in coprime integral ideals of the full ring of integers. Put

~~~math
 h=\ln N\mathfrak b+\sum_\sigma \ln^+|\sigma u|,\qquad
 B_\sigma=n\max(1,|\sigma\beta|^{n-1}),
~~~

counting all complex embeddings separately. We give the degree dependence in both estimates that follow.

First the set $Y+zY$ has size $`|Y|^2`$ since $z\notin R$. Its lift $A+uA$ lies in $\mathfrak b^{-1}$ with radii $`2B_\sigma\max(1,|\sigma u|)`$. The [ideal box bound](the-height-and-distribution-of-all-projection-slopes.md#two-volume-bounds) gives

~~~math
                2S\le nH+h+O(d\ln n),\qquad
                      h\ge nH-O(d\ln n).                             \tag{3}
~~~

Second, if (1) holds lift its coefficients to $`f_i\in A-A`$, where $`f_0`$ is nonzero. After clearing denominators the algebraic integer

~~~math
             b^k f_0-\sum_{i=2}^k (a+b)^i b^{k-i}f_i
~~~

vanishes at the prime. If it is nonzero the log of its absolute norm is at most

~~~math
                   (k+1)nH+O(kd\ln n)<\lambda,                      \tag{4}
~~~

by multiplying the bounds $`(k+1)2^k B_\sigma^{k+1}`$ over the embeddings. This is impossible, so $`f_0=\sum_{i=2}^k u^i f_i`$ exactly. The starting exponent two gives **both** of the following restrictions,

~~~math
       f_0\in\mathfrak a^2,\qquad
       |\sigma f_0|\le kB_\sigma\min(1,|\sigma u|^2).
~~~

The first follows at every prime dividing $\mathfrak a$. The second uses the sum at contracting embeddings and the digit bound elsewhere. The product formula gives $`\sum_\sigma\ln\min(1,|\sigma u|)=\ln N\mathfrak a-h`$. Thus

~~~math
     0\le\ln\frac{|N_{F/\mathbb Q}(f_0)|}{N\mathfrak a^2}
                     \le nH-2h+O(d\ln(kn)).                         \tag{5}
~~~

This contradicts (3) for large $n$, proving the converse. With a linear term the corresponding bound would have $h$ in place of $2h$, allowing equality at the leading order.

## Locating the first success

Assume uniform growth fails. At $n=2^j$ choose any minimizing pair and set $s=S/n$. Outside a set of $j$ with finite sum of $1/j$, the set $R$ is proper and

~~~math
           \boxed{\displaystyle
              q(z)=(1+o(1))\frac{\ln p}{\ln |Y|}
                      \quad\text{uniformly for every }z\in E.}       \tag{6}
~~~

This sharpens the elementary factor two from (2). It uses every minimizing pair, without a further exclusion of primes.

Indeed the [degree estimates](products-of-consecutive-binary-sums-up-to-the-prime-size.md#degree-estimates-on-the-original-minimizing-pairs) provide the lift with $s\to0$, $H\sim s$, $H\le s$, $d\ln n=o(S)$ and $\lambda/S=O((\ln n)^3)$. Again $`|Y|^4<p-1`$. For fixed $`0<\epsilon<1`$ and $k\le(1-\epsilon)\lambda/S$, (4) is still strict and (3) contradicts (5). This proves the lower bound.

For the upper bound put $K=\lambda/S$ and $k=\lceil(1+\epsilon)K\rceil$. We have

~~~math
            \ln|Y_j(z)|=\min(jS,\lambda)+o(\lambda)
                        \qquad(1\le j\le k+1).                      \tag{7}
~~~

To verify this, (3) gives $h\ge S-o(S)$ and $\mathfrak b\mid(b)$ gives $`h\le\ln\prod_\sigma\max(|\sigma(a+b)|,|\sigma b|)\le S+o(S)`$. The [digit recovery proof of the affine formula](two-counts-and-the-abel-limit-of-the-affine-walk.md#recovering-one-digit-of-a-sum) applies to this $u$ since it only requires a local unit with $h\le S+o(S)$. Use independent uniform digits from $Y$. This proves (7).

If (1) still fails, take $t=\lfloor\epsilon K/3\rfloor$ in (2). The suffix has at least $K$ digits, so by (7) its log size is $\lambda-o(\lambda)$. The first $t$ digits would add $(\epsilon/3+o(1))\lambda$ to that logarithm, which contradicts (2). This proves (6).

## An Abel average that detects the gap

For independent uniform $`U_i`$ on the **distinct elements** of $Y$ put

~~~math
  b_j(z)=\frac1S H\left(U_0\ \middle|\ U_0+
                      \sum_{i=2}^{j+1} z^i U_i\right),\qquad
  A_z(r)=(1-r)\sum_{j\ge0} b_j(z)r^j,\qquad 0\lt r<1 .
~~~

Here $H$ inside the formula denotes Shannon entropy in nats. Each $`b_j`$ lies in $[0,1]$ and adding independent noise shows that the sequence is nondecreasing. It is exactly zero if and only if $`j+1<q(z)`$, since then and only then the observation determines $`U_0`$.

**A positive uniform lower bound on $`A_z(1/2)`$ for the least missing $z$ is equivalent to uniform exponential growth.** Assign value one if $R$ is full. Under failure, at the same minimizing pairs as in (6), uniformly over $z\in E$ we have the stronger estimate

~~~math
   \boxed{\displaystyle
     \frac{\ln A_z(r)}{\ln r}=(1+o(1))K
                     \quad(0\lt r<1),\qquad K=\lambda/S.}                 \tag{8}
~~~

The error here is uniform even when $r$ tends to zero or one at an arbitrary rate. In particular $`A_z(1/2)=2^{-(1+o(1))K}`$ and $`A_z(e^{-u/K})\to e^{-u}`$ for fixed $u>0$.

To prove it let $`F_j`$ be the entropy of the sum of $j$ independent uniform digits at consecutive powers of $z$, starting at power zero, with $`F_0=0`$. Its increments are nonnegative and nonincreasing. In fact $`F_{j+1}-F_j`$ is the mutual information between the first digit and the sum of $j+1$ digits. Adding an independent last digit cannot increase it. Consequently for $j\ge1$,

~~~math
     0\le S(1-b_j)
       \le F_{j+2}-F_j
       \le 2(F_j-F_l)/(j-l) \quad(0\le l\lt j).                        \tag{9}
~~~

The first upper bound follows by adding the missing independent digit at power one to the observation, which cannot decrease its entropy. Taking $l=0$ gives $`b_j\ge 1-2K/j`$ at **every** pair and nonzero $z$. Thus $`b_j\uparrow1`$. There is a positive integer random variable $T$ with $`\Pr(T\le j)=b_j`$, and summing a geometric series gives $`A_z(r)=\mathbb E r^T`$. For any integer $l\ge0$, summing the first upper bound in (9), also valid at $j=0$, gives

~~~math
       \mathbb E(T-l)_+=\sum_{j\ge l}(1-b_j)
              \le \frac{2\lambda-F_l-F_{l+1}}{S}.
~~~

In particular $\mathbb E T\le2K-1$. Jensen's inequality and the first possible value of $T$ give a bound valid at every pair,

~~~math
       q(z)-1\le \frac{\ln A_z(r)}{\ln r}\le\mathbb E T\le2K-1.
~~~

This proves the positive lower bound on $`A_z(1/2)`$ under uniform growth. Under failure, take $l=\lceil K\rceil$. The entropy version of (7) gives $`F_l=\lambda-o(\lambda)`$, whence $\mathbb E T\le l+o(K)$. Now (6) gives (8), hence the converse for the fixed argument $1/2$. It also gives $T/K\to1$ in mean absolute deviation, since $T\ge q(z)-1$. Thus the transition from perfect recovery of the first digit to loss of nearly all its entropy occurs in a relative window tending to zero.

There is also a one-value Tauberian implication. On any sequence with $K\to\infty$ and $`b_j=0`$ through $(1-\epsilon)K$ for every fixed $\epsilon>0$ eventually, the lower bound $`A_z(e^{-1/K})\ge e^{-1}-o(1)`$ alone forces $`b_{\lceil(1+\delta)K\rceil}\to1`$ for each fixed $\delta>0$. Indeed a deficit $\gamma>0$ there persists back to the end of the zero interval by monotonicity. It costs at least $\gamma(e^{-(1-\epsilon)}-e^{-(1+\delta)})+o(1)$ out of available mass at most $e^{-(1-\epsilon)}+o(1)$. Sending $\epsilon\downarrow0$ rules this out.

## What remains

It suffices to bound $q(z)$ for **one** $z\in E$ at one minimizing pair per index on a set of dyadic indices of divergent reciprocal sum, counting a full $R$ as automatic success. Equivalently one may use the primitive root criterion above without any minimization. We have not shown that the first successful index is absolutely bounded, or that $`A_z(1/2)`$ has a uniform positive lower bound.
