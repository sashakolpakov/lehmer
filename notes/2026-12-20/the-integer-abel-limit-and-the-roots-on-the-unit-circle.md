# The integer Abel limit and the roots on the unit circle

Use the same ordinary sums as in the [Abel and Tauberian estimates](a-sharp-abel-average-for-repeated-ordinary-sums.md#one-value-and-a-converse-at-the-same-prime). For an $n$-bit prime and a multiplier of order at least $n$, form $A$ from the first $n$ powers and put

~~~math
   g_m=\ln\frac{|(m+1)A|}{|mA|},\qquad
   f_m=\min_{\varnothing\ne Y\subseteq mA}
                      \ln\frac{|Y+A|}{|Y|},\qquad
   \mathcal A_b(G)=\sum_{m\ge1}\frac mb e^{-m/b}g_m
~~~

with the same definition for $\mathcal A_b(F)$ using $f_m$. Here $mA$ means $m$ copies added together.

## At positive exponential rates the maximum converges to an integer

Let $P$ range over the minimal polynomials of nontorsion algebraic units. Write $H_P=\ln M(P)$, $d_P=\deg P$ and let $s_P$ count its roots of modulus one, counting both members of a conjugate pair. For each fixed $u>0$ define the two integers

~~~math
  D_<(u)=\max\{d_P:H_P+u d_P<\ln2\},\qquad
  D_\le(u)=\max\{d_P:H_P+u d_P\le\ln2\},
~~~

using zero for an empty maximum. Only a finite list needs to be tested against $u$ because $d_P\le(\ln2)/u$ and every coefficient is bounded in modulus by twice the corresponding binomial coefficient.

**Theorem.** At each fixed $u>0$,

~~~math
  \boxed{\begin{aligned}
       \lim_{n\to\infty}\max_{p,x}\mathcal A_{n e^{un}}(G)
                                   &=D_<(u),
       \\ \lim_{n\to\infty}\max_{p,x}\mathcal A_{e^{un}/n}(G)
                                   &=D_\le(u).
  \end{aligned}}                                                       \tag{1}
~~~

Both statements hold for $F$ as well. Thus rounding the maximum gives the exact integer eventually at either scale.

More generally take $b=e^{un}n^v$ for fixed real $v$. Start with the strict list in (1). Include also the ties $H_P+u d_P=\ln2$ for which

~~~math
                             v<-s_P/d_P .
~~~

If no tie has $v=-s_P/d_P$, the maximum degree on this enlarged list, again with zero allowed, is the limit for both polynomials. At equality one can multiply $b$ by $\ln n$ to exclude the boundary ties, or divide by $\ln n$ to include them. In particular (1) follows since $0\le s_P<d_P$.

At a fixed reducing polynomial the Abel average has an additional interpretation. If $H_P<\ln2$ and $u_P=(\ln2-H_P)/d_P$, then along all sufficiently large primes with $P(x)=0\bmod p$,

~~~math
   \boxed{\displaystyle
        \mathcal A_{\exp(u_P n)}(F)
            \asymp_P \mathcal A_{\exp(u_P n)}(G)
            \asymp_P n^{-s_P/d_P}.}                                    \tag{2}
~~~

Thus the log decay exponent at the critical scale gives the fraction of roots on the unit circle. In particular it is $1-2/d_P$ for a Salem number.

## Saturation of a digit cube at a fixed unit

Fix $P$, let $\alpha$ be a root, and omit subscripts on $d,H,s$. Suppose $H<\ln2$. Put

~~~math
          R=\left(\frac{p}{e^{nH}n^s}\right)^{1/d}
                   \asymp_P e^{u_P n}n^{-s/d} .
~~~

This grows exponentially. We prove that there are constants $c_P,C_P>0$ with the following properties for all sufficiently large $n$ and every reducing root.

* Through cap $m\le c_P R$ all digit equalities with digits $0,\ldots,m$ are identical at $x$ and $\alpha$.
* At every cap $m\ge C_P R$ one has $mA=\mathbb F_p$.

For the first assertion take the difference of any two digit words. At an embedding with image $\alpha_i$ its modulus is at most $m\sum_{j<n}|\alpha_i|^j$. Multiplying over the embeddings gives the bound $O_P(m^d e^{nH}n^s)$ for the absolute norm. Choose $c_P$ so this is strictly below $p$. A nonzero algebraic value reducing to zero would have norm divisible by $p$, which proves the assertion.

For the second assertion work in $O=\mathbb Z[\alpha]$ and its real vector space with volume normalized by $O$. Let

~~~math
                     Z_n=\sum_{j\lt n}[-1,1]\alpha^j
~~~

be the image of the real cube. We have

~~~math
                     \mathop{\mathrm{vol}}_O Z_n\gg_P e^{nH}n^s .         \tag{3}
~~~

Indeed in the product of the real embeddings and one complex embedding for each nonreal pair, $Z_d$ contains a product of intervals and disks centered at zero with a fixed positive radius, since the first $d$ powers are a real basis. Take the sum over $\lfloor n/d\rfloor$ disjoint blocks of length $d$. Multiplication by $\alpha^{di}$ scales the radii by the corresponding moduli to power $di$ and preserves the product form. In every unit-circle coordinate the radii add to order $n$. At each other embedding their sum is bounded below by a constant times $\max(1,|\alpha_i|^n)$. Each disk contributes the square of its radius to volume up to a constant, proving (3).

Let $l=\lfloor m/2\rfloor$. Every point of $O$ in $`(l-\|P\|_1/2)Z_n`$ for $`l\ge\|P\|_1/2`$ has an integer word with digits in $[-l,l]$. Indeed the difference between an integer representative and the given real word is in the real span of the coefficient shifts of $P$ fitting the width. Rounding the coefficients in this expansion to nearest integers and subtracting the resulting combination from the integer representative costs at most $`\|P\|_1/2`$ in each coordinate. Here the norm uses the coefficients of $P$.

The centered power-basis cell lies in $Z_n/2$. Thus counting cells covering $`(l-\|P\|_1/2-1/2)Z_n`$ and translating the signed words by a fixed word gives at least

~~~math
                          \gg_P m^d e^{nH}n^s
~~~

distinct values with digits $0,\ldots,m$ at $\alpha$ once $m$ exceeds a fixed constant. At $m=\lfloor c_P R\rfloor$ this is a positive proportion of $p$, and all these values stay distinct at $x$. By Cauchy–Davenport a bounded number of sums of this set fill the group. This proves the second assertion.

## The Abel average across saturation

For every fixed $a>0$ and $b\ge e^{an}$, as $n\to\infty$ the two assertions imply

~~~math
 \begin{aligned}
  d(1-e^{-c_P R/(2b)})-O_{P,a}(n/b)
      &\le \mathcal A_b(F)\le\mathcal A_b(G)
      \\ &\le d(1-e^{-C_P R/b})+O_{P,a}(n/b).
 \end{aligned}                                                         \tag{4}
~~~

To prove the lower bound, use the [expansion of every subset under dilation](two-disjoint-choices-after-adding-one-copy.md#expansion-of-every-subset-under-dilation) and preservation of digit equalities. For $1\le m\le c_P R/2$ this gives

~~~math
              f_m\ge d\ln(1+1/(m+1))\ge d/m-O_P(1/m^2).
~~~

After weighting, the error costs $O_P((1+\ln R)/b)=O_P(n/b)$, and the main term follows by geometric summation.

For the upper bound let $M$ be the integer kernel of evaluation at $\alpha$ on the first $n$ powers. It is primitive in the modular kernel $\Lambda$, since it is already primitive in $\mathbb Z^n$. Its real span has codimension $d$. In this span every point is within sup norm $`\|P\|_1/2`$ of $M$ by the same rounding of shifts. Let $U(w)$ be the volume of the projection of the centered cube of side $w$ onto the orthogonal complement, modulo the projection of $\Lambda$. As in the [projected cube bounds (5)–(6)](the-largest-doubling-of-repeated-ordinary-subset-sums.md#one-lattice-for-the-full-doubling),

~~~math
       (\det M)U(j+1-\|P\|_1)\le |jA|
                         \le (\det M)U(j+1)
                         \qquad(j+1>\|P\|_1).
~~~

For the lower bound every fiber over the smaller projection is covered by the full cube by the sup norm estimate. Since $U(cw)\le c^d U(w)$ for $c\ge1$, we have for integers $`v>u\ge 2\|P\|_1`$

~~~math
      \sum_{m=u}^{v-1}g_m\le
            d\ln\frac{v+1}{u+1-\|P\|_1}
          \le d\sum_{m=u}^{v-1}\frac1m+O_P(1/u).                       \tag{5}
~~~

By saturation, we need only consider $m\le C_P R$. The finitely many terms below $`2\|P\|_1`$ cost $O_P(n/b)$ since $\sum g_m\le\ln p$. On the remaining interval integrate (5) over the upper level sets of the unimodal weights $w_m=(m/b)e^{-m/b}$. At level $z>0$ the first index $u$ satisfies $u\ge bz$ because $w_u\le u/b$. The integrated error is bounded by a constant times

~~~math
         \int_0^{\min(1,C_P R/b)}
                      \min(1,1/(bz))\,dz=O_P((1+\ln R)/b).
~~~

The main term is bounded by $(d/b)\sum_{m\le C_P R}e^{-m/b}$, giving (4). This proves (2). In particular, still assuming $b\ge e^{an}$, the averages tend to $d$ for $b/R\to0$ and to zero for $b/R\to\infty$.

## Why only finitely many polynomials enter

For $b=e^{un}n^v$, also allowing the logarithmic factors above, let $J$ be the first cap filling the prime group. If $J\le b/n^2$, then $\mathcal A_b(G)\le (J/b)\ln p=o(1)$. Otherwise the diameter $D$ of the signed powers graph satisfies $D\ge J/2>b/(2n^2)$, since translating the signed digits to $0,\ldots,2D$ covers the group.

The [polynomial forced by the diameter](the-degree-from-one-sphere-at-growing-rank.md#a-marked-polynomial-from-the-diameter) then gives a nontorsion unit polynomial $P$ vanishing at $x$ with

~~~math
                     n H_P+d_P\ln(D/(8n))<\ln p.
~~~

It follows that $d_P\le 2(\ln2)/u$ eventually, $H_P<\ln2$ and $H_P+u d_P\le\ln2+o(1)$. There are only finitely many possible polynomials, so eventually all satisfy the weak cutoff exactly. For each such polynomial the ratio $b/R$ tends to zero in the strict case. At equality it is comparable to $n^{v+s_P/d_P}$ times the chosen logarithmic factor. Thus (4) gives the upper bound by the stated maximum degree, uniformly over the finite list.

Conversely, each polynomial in the list has [eligible reductions at every sufficiently large bit length](the-degree-from-one-sphere-at-growing-rank.md#the-limiting-minimum). Evaluating at such reductions and using (4) proves the matching lower bounds and hence (1).

## What remains at zero

Put $h=\inf_P H_P$. Then

~~~math
           \lim_{u\downarrow0}uD_<(u)
             =\lim_{u\downarrow0}uD_\le(u)=\ln2-h .
~~~

The upper bound is immediate. For the lower bound fix a unit minimizing log measure up to some degree bound, with degree $d$ and log measure $H<\ln2$. The [radical degree argument](many-multipliers-attaining-the-doubling-bound.md#a-unit-with-all-radical-degrees) gives a unit of degree $qd$ and the same log measure for every positive integer $q$. Taking the greatest $q$ with $u qd<\ln2-H$ gives $uD_<(u)\ge\ln2-H-ud$ for small $u$. Let $u$ decrease to zero before enlarging the degree bound.

Consequently an absolute saving in $uD_<(u)$ from $\ln2$ even along one sequence decreasing to zero suffices. The integer limits at fixed positive rates leave this saving unproved.
