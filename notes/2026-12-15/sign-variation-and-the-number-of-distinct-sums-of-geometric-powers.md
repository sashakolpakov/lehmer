# Sign variation and the number of distinct sums of geometric powers

Let $\alpha$ be a nontorsion algebraic unit. Choose any integers $i_1<\cdots<i_s$ with $s\ge2$, and let $Y$ count the distinct sums of subsets of the $s$ powers. View the powers as rational vectors in the power basis and take the real span of those vectors. For a choice of signs $\sigma_1,\ldots,\sigma_s$ and a real linear functional $f$ nonzero on the chosen vectors, count sign changes in the ordered list $\sigma_j f(\alpha^{i_j})$. Write $V$ for the minimum over signings of the maximum over such functionals.

* Every list satisfies **$`\pi V+6\log Y\ge s-1`$**, independently of the degree and the gaps between sites. If the powers, in chronological order, can be signed so that their nonzero maximal minors all have the same sign, then **$`Y\ge2^{(s-1+\pi)/(6\log2+\pi)}`$**.
* For consecutive sites under the same minor condition, **$`Y\ge c^s`$**, where $c=\min(750^{1/17},2\cos(4\pi/17))=1.4761\ldots$.
* If $V<(s-1)/2$ at even one consecutive width, then $M(\alpha)\ge(3\sqrt3/2)^{d/10}$, where $d$ is the algebraic degree. In particular every unit of measure at most $\sqrt2$ has $V\ge(s-1)/2$ at every consecutive width.
* Along **any** sequence of lists, allowing both the units and the exponents to vary, $s\to\infty$ and $\log Y=o(s)$ imply $V/(s-1)\to1/2$. For every $\delta>0$, lists with $V\le(1/2-\delta)(s-1)$ satisfy the explicit bound $\log Y\ge (s-1)\delta^3/(2\cdot16000^3)$. A bound placing the unrestricted lists in this range remains open.

Maximal minors here are taken in any oriented basis of the span of the listed columns. The first result also applies to a subset of positions inside a longer word, and bounds the count on the retained positions themselves. A prime-cycle formulation using only observed binary collisions is given below.

## An inequality for any set of neighboring gaps

Write $d=[\mathbb Q(\alpha):\mathbb Q]$, $H=\log M(\alpha)$ and $h=H/d$. Fix a signing and let $v$ be its maximum sign variation. Put $g_j=i_{j+1}-i_j$ and $\epsilon_j=\sigma_j\sigma_{j+1}$. For every conjugate $\gamma$,

~~~math
 \sum_{j=1}^{s-1}|\arg(\epsilon_j\gamma^{g_j})|\le\pi v,               \tag{1}
~~~

where arguments lie in $[-\pi,\pi]$. Indeed, apply the functional from the embedding of $\alpha$ at $\gamma$ followed by $z\mapsto\Re(e^{i\phi}z)$, with $\phi$ uniform in $[0,2\pi]$. The probability of a sign change at edge $j$ is its folded angle divided by $\pi$. Almost every phase avoids all zero readings.

Choose any nonempty set $J$ of $m$ gaps and put $T=\sum_{j\in J}g_j$. The product of the $\alpha^{g_j}-\epsilon_j$ has nonzero integer norm. At each conjugate the angular and radial differences give

~~~math
 \frac{|\gamma^{g_j}-\epsilon_j|}{\max(1,|\gamma|^{g_j})}
 \le 1-e^{-g_j|\log|\gamma||}+|\arg(\epsilon_j\gamma^{g_j})|
 \le g_j|\log|\gamma||+|\arg(\epsilon_j\gamma^{g_j})|.
~~~

Take arithmetic means over the gaps to bound the geometric mean, then take the arithmetic mean over the $d$ conjugates. Use (1) and $\sum_\gamma |\log|\gamma||=2H$ for a unit. With $t=Th/m$, the norm bound gives $e^{-t}\le2t+\pi v/m$. Since $e^{-t}\ge1-t$,

~~~math
                    3Th\ge m-\pi v.                                    \tag{2}
~~~

Put $t_j=\min(1,g_j h/\log2)$ and $B=\log_2 Y$. Starting at the first site, add successive $t_j$ until their sum reaches one. Select that right endpoint, reset the sum to zero and continue. Every completed block has sum less than two and the final unfinished part has sum less than one. At the largest-modulus conjugate, the logarithmic modulus is at least $h$. The magnitudes of the selected powers therefore at least double at every completed block. Subset sums of these powers are all different, since the largest differing term strictly exceeds the sum of all preceding magnitudes in a finite geometric progression of ratio at least two. Counting the initial site, the number selected is at most $B$, hence $\sum_j t_j<2B$.

Let $b$ count the gaps with $t_j=1$. Apply (2) to the other $s-1-b$ gaps. Their total satisfies $Th=(\log2)(\sum_jt_j-b)$. Taking the best signing gives

~~~math
       \pi V+6\log Y\ \ge\ s-1+(3\log2-1)b.
~~~

If all gaps are counted by $b$, all $s$ powers are already dissociated and the same bound holds. Finally let $r$ denote the rank of the columns, so $Y\ge2^r$. When all nonzero maximal minors have the same sign after reorientation, the sign-variation theorem of Gantmakher and Krein gives $V\le r-1\le B-1$, even when some minors vanish. Substitution proves the first assertion. [Sign-variation theorem, Karp, Theorem 1.1](https://arxiv.org/pdf/1503.05622#page=2)

## Consecutive powers

If $s\le d$ all the columns are independent. Otherwise the rank is $d$. Let $m$ be the number of changes in the signing between consecutive sites and put $a=|\arg\gamma|/\pi$ for a conjugate. The expectation in (1) gives

~~~math
                 (s-1-m)a+m(1-a)\le d-1.                                \tag{3}
~~~

Suppose $d/s<4/17$ and put $u=(d-1)/(s-1)$. If $m<(s-1)/2$, equation (3) implies $a<1/2$ and then $a\le u$. If $m>(s-1)/2$, it gives $1-a\le u$. Equality of $m$ to the midpoint is impossible. Thus after one common sign change all conjugates lie in $|\arg z|\le\pi u$. The nonzero integer norm of that signed unit minus one forces $|z-1|\ge1$ for one conjugate in the sector, hence $|z|\ge2\cos(\pi u)>2\cos(4\pi/17)$.

For every conjugate of modulus $R>1$ the ordinary consecutive support is at least $\min(2,R)^s$. If any binary words collide, the first-level pieces of the binary attractor for the contraction $\gamma^{-1}$ meet and the attractor is connected. Projecting onto a diameter gives an interval covered by $Y$ projected cylinders, each of length at most $R^{-s}$ times the diameter. Without a collision the count is $2^s$. [Connected-attractor argument](../2026-12-09/when-a-source-with-two-expanding-conjugates-beats-the-twelfth-erasure-threshold.md)

When $d/s\ge4/17$, write $s=kd+b$ with $0\le b<d$. The independent-sublist count in the disjoint consecutive bases and their final $b$-element tail gives $Y\ge(k+1)^{d-b}(k+2)^b$. To evaluate it, interpolate $\log(1+j)$ linearly between nonnegative integer values of $j$, calling the result $f$. It is concave with $f(0)=0$, so $f(x)/x$ is nonincreasing. Therefore $s^{-1}\log Y\ge f(s/d)/(s/d)\ge f(17/4)/(17/4)=(\log 750)/17$. [Disjoint bases with the terminal partial basis](binary-subset-sum-minima-through-width-48.md#excluding-all-degrees-above-eight)

### A degree cutoff from one strict half-variation test

Without any condition on the minors, suppose $V<(s-1)/2$ at one consecutive width. For the minimizing signing, the left side of (3) is at most $V$. Subtract $(s-1)/2$ and factor the result as $(s-1-2m)(a-1/2)$. Its strict negativity at every conjugate places all conjugates of a common sign of $\alpha$ in the open right half-plane.

Set $q=2/(3\sqrt3)$ and $U(X)=(1+X^2)(1-X)^2(1-X+X^2)$. On the unit semicircle with $x=\cos\theta\ge0$ we have $|U(e^{i\theta})|=4x(1-x)|2x-1|\le q$, by maximizing $y(1-y^2)$ on $0\le y\le1$. On the straight diameter, writing $z=iy$ with $|y|\le1$ gives

~~~math
       |z^2U(z)|=y^2(1-y^4)\sqrt{1-y^2+y^4}\le y^2(1-y^4)\le q .
~~~

The maximum modulus principle bounds $|z^2U(z)|$ by $q$ throughout the right half unit disk. Reciprocity of $U$ then gives $|U(z)|\le q\max(1,|z|)^6\exp(2|\log|z||)$ on the whole punctured right half-plane. The norm at the signed unit is a nonzero integer, since every root of $U$ is torsion. Multiplying the estimate over the conjugates gives $1\le q^d M(\alpha)^{10}$. Thus at any target $M(\alpha)\le T$ with a strict half-variation test, only degrees $d\le10\log T/\log(3\sqrt3/2)$ occur.

For $T=\sqrt2$ the last bound gives $d\le3$. Change sign to put the conjugates in the open left half-plane. In degree two a nonreal pair has modulus one. A real pair has positive product one and integer trace at most $-3$ unless the unit is torsion, so its measure exceeds $\sqrt2$. In degree three the polynomial has the form $X^3+aX^2+bX+1$ with positive integers $a,b$, by multiplication of its real linear and quadratic factors. Equality $a=b$ gives the root $-1$. Otherwise reverse the polynomial if necessary to get $a\ge b+1$. Its value at $-\sqrt2$ is $(2-\sqrt2)b+2(a-b)+1-2\sqrt2>0$, so a real root lies below $-\sqrt2$. Degree-one units are torsion. This proves the assertion for every consecutive width.

## The limiting half of the edges

For a nontorsion algebraic number $\beta$, its fraction of conjugate arguments in an angular interval differs from the uniform fraction by at most $8000h(\beta)^{1/3}$. The folded angle $|\arg z|/\pi$ is the integral, for $u$ from zero to one, of the indicator of $|\arg z|>\pi u$. The latter set is a union of at most two angular intervals. Its boundary affects at most finitely many $u$ in the integral. Thus the conjugate mean of the folded angle differs from its Haar mean $1/2$ by at most $16000h(\beta)^{1/3}$. [Baker and Masser, Theorem 1.10](https://doi.org/10.1093/imrn/rnac197), [Carneiro and Das, Appendix A, angular discrepancy in dimension one](https://arxiv.org/pdf/2411.16294#page=17)

Use $\beta=\epsilon_j\alpha^{g_j}$, of height $g_jh$. Averaging over embeddings of $\mathbb Q(\alpha)$ gives equal weight to its distinct conjugates even when the power has smaller degree. For $t_j<1$ the folded-angle error is at most $16000(\log2)^{1/3}t_j^{1/3}$. For $t_j=1$ this same bound exceeds the trivial error $1/2$. Put $m=s-1$, sum over the gaps, and use (1), concavity of the cube root and $\sum_j t_j<2\log_2Y$. For every list this yields

~~~math
              \frac{V}{m}\ge\frac12-16000
                 \left(\frac{2\log Y}{m}\right)^{1/3}.
~~~

This proves the explicit lower bound on $Y$ for $V\le(1/2-\delta)m$, and gives $\liminf V/m\ge1/2$ whenever $s\to\infty$ and $\log Y=o(s)$.

For the opposite bound, $r\le(\log Y)/\log2=o(s)$. The $s$ coordinate hyperplanes cut the real space of functionals into at most $2\sum_{j=0}^{r-1}\binom{s-1}j=\exp(o(s))$ sign patterns. The bound follows by adding the hyperplanes in sequence and counting regions cut on the new hyperplane. Under independent fair signs on the columns, the variation against each fixed pattern is binomial with parameters $s-1$ and $1/2$, since successive flips of independent fair signs are themselves independent. The binomial tail bound and a union over the sign patterns give a signing for which every variation is at most $(1/2+\delta)(s-1)$ for all sufficiently large $s$. Letting $\delta\downarrow0$ proves the limit.

The half-variation limit can also occur with a large endpoint count. Fix $M\ge1$ and take consecutive powers of the positive roots of $X^2-X-1$ and $X^2-(1+M)X-1$. For each root $z$ the conjugate is $-1/z$. The two real embeddings give respectively constant and alternating signs, so every signing produces at least $(s-1)/2$ changes in one of these readings. The rank-two sign-pattern upper bound gives the same limiting half. For positions $i<j$ the oriented determinant in the power basis has sign $(-1)^i$, by the two embeddings and $z>1$. The two power matrices are also congruent modulo $M$ in their respective power bases at every width. Yet the second root exceeds two and yields all $2^s$ sums. The first root has a width-three collision and therefore at most $7^{\lfloor s/3\rfloor}2^{s\bmod3}$ sums by block concatenation.

## Testing the signs from a prime-cycle partition

Given the binary endpoint partition in a finite prime cycle, take the real quotient of $\mathbb R^s$ by the span of all differences of binary words with equal endpoint. Use the images of the ordered coordinate columns. Its rank $r'$ satisfies $2^{r'}\le Y$, since distinct subset sums of independent quotient columns cannot come from equal endpoints. When all endpoint equalities lift to powers of one nontorsion unit, the native evaluation factors through this quotient, so every native projection used in (1) is a functional on it. The proof of the sparse-sites bound therefore applies directly under the maximal-minor condition in the measured quotient, using $r'$ in place of $r$. The limiting half-variation theorem also holds in this quotient, by the same lower bound and sign-pattern upper bound. This includes the ordinary short-window transfer and its restrictions to prescribed sites, as well as all widths through the natural width at the selected primes. [Prime transfer and selection theorem](selecting-one-prime-multiplier-from-a-short-ordinary-subset-count.md)
