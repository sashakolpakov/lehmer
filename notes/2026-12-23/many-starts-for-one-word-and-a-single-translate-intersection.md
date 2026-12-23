# Many starts for one word and a single translate intersection

Take positive integers $m$ tending to infinity and use an $n$-bit prime $p$ with

~~~math
          n\ge m\lceil\log_2(2m)\rceil^4,\qquad
              \mathop{\mathrm{ord}}_p(x)>\sqrt p .
~~~

Let $C=-C$ contain zero in $`\mathbb F_p`$. Write

~~~math
  2^{m-1}\le k=|C|\le2^m,\qquad K=\frac{|C+C|}{k}\le 2m,\qquad
  r=\max(1,\ln(3K)\ln\ln(3K)).
~~~

How large can a set $Y$ be if $Y,xY,\ldots,x^mY$ **each fit in some translate of $C$**? The translates can be chosen independently. Define

~~~math
     Z_m(C)=\max_{a_0,\ldots,a_m\in\mathbb F_p}
          \left|\bigcap_{i=0}^m x^{-i}(C-a_i)\right|,\qquad
              L=\ln\frac{k}{Z_m(C)} .
~~~

Equivalently $`Z_m(C)`$ is the maximum number of starts in $C$ surviving one prescribed word of affine steps $`y\mapsto xy+\xi_i`$, even with arbitrary residues as instructions. Indeed the trajectory starting at $`y+a_0`$ has positions $`x^iy+a_i`$ when $`\xi_i=a_{i+1}-xa_i`$. Every word is obtained this way.

## The bound

Put $\tau=10^{-5}$. When $`L<\tau m`$ and $m$ is sufficiently large, there is a monic irreducible integer polynomial $F$ with unit constant term, vanishing at $x$ modulo $p$, of degree $d$ and positive log Mahler measure $H$. It satisfies

~~~math
 \boxed{\begin{aligned}
              &K\ge (1-e^{-\sqrt m})2^d,\qquad 0\lt H\le 1/1000,
              \\ &L\ge mH-O(r\ln(2m)+r^3).
 \end{aligned}}                                                       \tag{1}
~~~

In fact the second bound holds with $L$ replaced by the smaller quantity
$`\ln(k/\max_b|C\cap(b+x^m C)|)`$, provided the hypothesis on $L$ holds. We also have a lower bound with no additive error for the original orbit problem,

~~~math
             \ln\frac{|(m+3)C|}{|J_m(C)|}\ge mH,\qquad
             J_m(C)=\{y\ne0:y,xy,\ldots,x^m y\in C\}.                \tag{2}
~~~

The convention for an empty denominator is infinite cost.

For example with $K\le m$ this proves, uniformly without any hypothesis on $L$,

~~~math
  \boxed{\displaystyle
   L\ \ge\ m\min(\tau,H_{\lfloor\log_2 m\rfloor})-
                   O((\ln m\ln\ln m)^3),}                            \tag{3}
~~~

where $`H_D`$ is the least positive log measure of a nontorsion algebraic unit of degree at most $D$. Consequently

~~~math
              L\ge(9/4-o(1))\,m
                     \left(\frac{\ln\ln\ln m}{\ln\ln m}\right)^3
~~~

by [the degree estimate (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution) and finiteness at bounded degree and bounded measure. This controls even the most favorable word, with **no repeated sumset in the denominator**. The elementary inequality $`P\le Z_m(C)/k`$ gives the same upper bound on survival for any distribution of affine instructions independent of the starting point.

A uniform positive lower bound on $L/m$ for $K\le m$ would suffice for ordinary exponential growth. Conversely it would follow from that growth. The reverse construction and a more precise estimate at prescribed doubling are given below. A bound independent of the growing degree cutoff remains open.

## Reducing the cost of all the digits to a few marked times

We use a covering observation, first in a prime cycle and later in a number field. Work in the additive group of either field. Let $T$ denote multiplication by a nonzero root $x$ of a primitive integer polynomial $F$ of degree $d=O(r)$, log measure $H$, with leading coefficient $a$ nonzero in the field. Assume that at least $e^{m/2}$ starts follow the same word inside $C$. Write

~~~math
         A_m(x)=\sum_{j=0}^{m-1}\{0,x^j\}.
~~~

We claim that for some nonzero scalar $z$,

~~~math
        \boxed{\displaystyle
         \ln |z A_m(x)+3C|
                \le \ln k+O(r\ln(2m)+r^3(1+H)).}                     \tag{4}
~~~

Use a cover $C\subset X+B$ by translates of a convex progression $B$, with $`\ln |X|=O(r)`$, $`\ln |B|\le\ln k+O(r)`$, and dimension $O(r)$ as in the [short list argument](lifting-the-whole-set-and-every-affine-edge.md#a-short-list-of-generators). It applies in both groups. The finite subgroup in the progression is trivial in either case, and for any integer $h\ge1$ we have $`|h(B-B)|\le (4h+1)^{O(r)} |B|`$.

Take $w=\lceil A d r\rceil$ for a sufficiently large absolute $A$. Split positions $0,\ldots,m-1$ into consecutive intervals of $w$ positions, allowing a shorter last one. In each mark the first $d$ positions, or all positions of a shorter interval. Record one translate label for each marked state. The number of label sequences has log at most

~~~math
                      O\left((m/w+1)dr\right)\lt m/2
~~~

for large $m$. Hence two different starts agree in all these labels. Their nonzero difference $y$ satisfies $x^i y\in B-B$ at every marked position.

For each $`0\le j<w`$ there are integers $`c_{ju}`$ with

~~~math
             a^w x^j=\sum_{u=0}^{d-1} c_{ju}x^u,\qquad
          \sum_{u\lt d}|c_{ju}|\le
                \exp(O(wH+d\ln(2w))).                               \tag{5}
~~~

To see this, divide $X^j$ by $F$ over the rationals. At most $w$ factors $a$ in the denominator are needed by long division. The quotient coefficients, starting from the leading end, are the coefficients of

~~~math
                 a^{-1}\prod_{\beta:F(\beta)=0}(1-\beta t)^{-1}
~~~

through index $j-d$, counting roots with multiplicity. Their moduli are at most $(2w)^d e^{wH}$ by expansion, since $`|\beta|\le e^H`$. Form the remainder using $`\|F\|_1\le2^d e^H`$ and multiply by $a^w$, with $`|a|\le e^H`$. For $`j<d`$ use the monomial itself times $a^w$. The identity holds in both fields since after clearing denominators the quotient is integral.

Use (5) from the beginning of each interval, with the **same** scalar $z=a^w y$ throughout. Every word in $`z A_m(x)`$ is a sum of at most $h$ elements of $B-B$ with $\ln h=O(\ln(2m)+wH+d\ln(2w))$. Adding $3C$ uses at most $`|X|^3`$ translates and enlarges $h$ by three. Since $d=O(r)$, $w=O(r^2)$ and $\ln(2w)=O(\ln(2r))$, the progression bound gives (4).

## Iterating with a translated intersection

Suppose $I$ is an intersection of $C$ with a translate of $x^m C$, of size at least $Z>0$. Let $`V=zA_m(x)`$ as in (4), $U=V+2C$ and $R=x^m$. A maximal family of disjoint translates of $I$ centered in $RU$ has at most $`|U+C|/Z`$ members since $I$ lies in a translate of $RC$. With centers $E$ it gives

~~~math
                   RU\subseteq E+I-I\subseteq E+2C,\qquad
                   V+RU\subseteq E+U.
~~~

Exactly as in [the covering iteration](one-orbit-intersection-versus-one-repeated-sumset.md#iterating-a-covering), for every positive integer $q$ we have

~~~math
     \frac{\ln |A_{qm}(x)|}{qm}
       \le \frac{\ln(k/Z)}m+
          O\left(\frac{r\ln(2m)+r^3(1+H)}m\right)
                           +\frac{\ln k}{qm}.                         \tag{6}
~~~

Here the estimate for $U+C$ is (4). In the prime cycle one can take $`Z=Z_m(C)`$ by following the first and last positions of all the starts.

## Obtaining the unit before the lift

Suppose $`L<\tau m`$. A maximizing word admits $k e^{-L}\ge e^{m/2}$ starts eventually. The [common label and short relation argument](low-degree-from-many-affine-paths-in-a-set-of-small-doubling.md#a-common-sequence-of-translates) through the choice of the irreducible factor applies verbatim. It uses only the cancellation of the common instructions between two paths, independently of their values. Use $\epsilon=2$ there since $r=O(\ln m\ln\ln m)$. This gives a primitive irreducible $F$ with positive leading coefficient, $F(x)=0$, $d=O(r)$ and $H=O((\ln m)^3)$. Its leading coefficient is less than $p$. It is neither cyclotomic nor the variable $X$ by the order bound.

Apply (6) with $q=\lfloor\sqrt{\ln m}\rfloor$, $`Z=Z_m(C)`$ and write $N=qm$. We get

~~~math
                       \frac{\ln|A_N(x)|}{N}\le L/m+o(1).
~~~

For any ternary relation $g$ of degree below $N$ at $x$, its resultant with $F$ is divisible by $p$ and has modulus at most $`N^d e^{NH}<p`$. Thus $F$ divides every such relation. Since the log count is strictly below $N\ln 2$, there is a nonzero relation. Its first and last nonzero coefficients have modulus one. By Gauss's lemma, $F$ is monic with unit constant term. The binary partitions agree at $x$ and at any root $\alpha$ of $F$ through length $N$.

Let $`R_N`$ be the negative log probability of equality of two independent fair binary readings at $\alpha$. The comparison in the proof of [the collision and measure estimate (2)](one-graph-at-each-strict-degree-record.md#what-the-gcd-costs-in-the-original-graph) gives

~~~math
         \min(H,\ln\sqrt 2)\le 48R_N/N\le48\tau+o(1)<1/1000.
~~~

Indeed, put a basis of any rank $b$ sublattice of the integral relations in order of strictly increasing leading degree by integer row operations. Projection off the earlier rows preserves the nonzero integral leading coefficient and divisibility by $F$ over the reals. By Jensen and Parseval each orthogonal length is at least $e^H$. Thus the log covolume plus $(N-b)\ln\sqrt2$ is at least $N\min(H,\ln\sqrt2)$. The [binary atom comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) bounds its minimum by $`48R_N`$. Thus $`0<H\le 1/1000`$.

## Lifting the largest translated intersection

The [whole-set lift (1)](lifting-the-whole-set-and-every-affine-edge.md#simultaneous-preservation) now applies. It carries the differences between any pair of surviving paths to differences satisfying multiplication by $\alpha$ at every step. Thus even for arbitrary instructions there is a common word over the field on the lifted paths, obtained by taking successive affine offsets of one reference path. The [compression estimate (4)](lifting-the-whole-set-and-every-affine-edge.md#the-integer-cutoff-for-the-degree) proves the first bound of (1).

Let $`I=\max_b |C\cap(b+x^m C)|`$. Choose the maximizing translate and take all source points $y\in C$ for which $b+x^m y\in C$. At least $I e^{-O(r)}$ such sources belong to one translate of the covering progression. Use the [long power version (7) of the lift](lifting-the-whole-set-and-every-affine-edge.md#lifting-long-powers-on-one-translate) on that translate. Subtract one of the source-target pairs from every other pair therein. The differences after lifting obey exactly the relation with multiplier $\alpha^m$. Consequently

~~~math
             \max_b |f(C)\cap (b+\alpha^m f(C))|\ge I e^{-O(r)}.
~~~

At the same time the surviving paths used to obtain (4) are still available, whether or not they start in this translate. Use (6) on $f(C)$ in the number field with $Z=I e^{-O(r)}$. The [ordinary volume estimate (8)](../2026-12-19/a-dimension-independent-determinant-condition-for-binary-self-affine-sets.md#ordinary-subset-sums) gives $`\ln|A_{qm}(\alpha)|\ge qmH`$ for every $q$, since $H\le1/1000$. Let $q$ tend to infinity. This proves the second part of (1), with the stronger intersection count.

For (2), every trajectory with zero instructions remains such under the lift, and the count of $(m+3)C$ is unchanged. Use the [orbit covering iteration](one-orbit-intersection-versus-one-repeated-sumset.md#iterating-a-covering) directly in the field with arbitrarily many blocks. Again the support has log size at least $qmH$. Letting $q$ tend to infinity gives (2).

## Matching the bound at an exact integer degree

For $`2\le D\le\lfloor\log_2 m\rfloor`$ take the minimum of $L/m$ over the sets as above with $K\le 2^D+1/2$, all $n$-bit primes and all multipliers of order in $(\sqrt p,(p-1)/2]$. Denote this minimum clipped above at $\tau$ by $B(m,n,D)$, setting it equal to $\tau$ on an empty list. Then

~~~math
   \boxed{\displaystyle
       B(m,n,D)=\min(\tau,H_D)+O\left(
           \frac{D\ln(2D)\ln(2m)+(D\ln(2D))^3}m\right)}              \tag{7}
~~~

whenever $D\le(\ln n)/(8\ln\ln n)$. In particular this holds for the entire displayed degree range with the classical estimates if one chooses $n=\lceil m^{32\ln\ln m}\rceil$ for sufficiently large $m$. For the original smaller bit length $`n=m\lceil\log_2(2m)\rceil^4`$ the comparison at all these degrees follows as well if one uses the [additional zero-free input in the prime estimate](controlling-the-abel-derivative-ratios-by-two-nearby-degrees.md#degree-one-prime-ideals-and-orders). The lower bound in (7) has no such dependence at either bit length.

Indeed if $`B<\tau`$, (1) forces $d\le D$ since $2^{D+1}(1-e^{-\sqrt m})> 2^D+1/2$. This proves the lower bound. For the upper bound we need only handle $`H_D<\tau`$. Take a minimizing unit $\alpha$ of degree $d\le D$ and log measure $`H_D`$. The [degree-one prime ideal estimate, including its classical range](controlling-the-abel-derivative-ratios-by-two-nearby-degrees.md#degree-one-prime-ideals-and-orders) supplies an $n$-bit prime and a reduction in the order interval above.

Use the embedded order $\mathbb Z[\alpha]$, with one real line per real embedding and one plane per conjugate pair. Let $V$ be the product of the corresponding unit ball volumes and $`B_0`$ the covolume. Put $`a_\sigma=\max(1,|\sigma\alpha|)`$ and choose $R>0$ by

~~~math
                 (V/B_0) R^d e^{mH_D}=\tfrac34\,2^m .
~~~

We have $R\ge e^{c m/\ln m}$ for an absolute $c>0$, by $`B_0\ge2^{-d/2}`$ from the discriminant and $V\le 2^d$. Use the lattice points of the box with radii $`R a_\sigma^m`$ in these coordinates. Reduction is injective there since a nonzero difference has absolute norm at most $`(2R)^d e^{mH_D}<p`$. Here $`B_0\le d^{d/2}e^{d H_D}`$ by Hadamard on the power basis. The image gives a symmetric set $C$ containing zero.

In any coordinate the centered fundamental cell of the power basis has radius at most $`d e^{dH_D}`$. Counting lattice points by enclosing cells, the original box, its double, and the inner box with all radii $R$ each have cardinality equal to volume divided by $`B_0`$ times $1+O(e^{-2\sqrt m})$. Indeed each relative radius error is at most $`d e^{dH_D}/R`$ and $d=O(\ln m)$. Consequently $`2^{m-1}<k\le2^m`$, $K\le 2^d(1+O(e^{-2\sqrt m}))\le 2^D+1/2$, and the zero word alone has at least $`k e^{-mH_D}(1-O(e^{-2\sqrt m}))`$ starts by the inner box. This proves (7).

## Consequence for the uniform bound

If ordinary uniform exponential growth holds, the infimum of $`H_D`$ is positive by the [fixed-unit construction and its consequence for binary counts](../2026-12-15/ordinary-subset-sum-growth-through-orders-above-the-square-root.md#a-fixed-power-gain-for-each-algebraic-source). Thus (3) gives a uniform positive lower bound on $L/m$ for $K\le m$. Conversely if uniform growth fails, the [all-prime measure bound (1)](../2026-12-19/the-full-small-measure-constant-for-binary-sums-at-every-prime.md) implies $`H_D\to0`$. Take $D=\lfloor\ln m/(8\ln\ln m)\rfloor$ in (7). Then $2^D+1/2\le m$ eventually and the error tends to zero. At the original bit length the least $L/m$ for $K\le m$ therefore tends to zero through **all** sufficiently large widths. The same holds restricting the order to $(\sqrt p,(p-1)/2]$. The stronger comparison at larger degree cutoffs is not needed for this equivalence.

In fact one may replace $K\le m$ in this equivalence by $`K\le K_0(m)`$ for **any** prescribed $`K_0(m)\to\infty`$ with $`K_0(m)\le m`$. In the construction simply decrease $D$ to the smaller of its previous value and $`\lfloor\log_2(K_0(m)-1/2)\rfloor`$. This still tends to infinity.
