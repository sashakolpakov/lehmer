# An explicit degree cutoff for a binary table at a fixed unit

## A finite bound for a specified source

Let $\alpha$ be a nontorsion algebraic unit of degree $d$ and log Mahler measure $H$. Let $q\ge2$ be an integer and assume

~~~math
        \beta=\alpha^{2q},\qquad [\mathbb Q(\beta):\mathbb Q]=d,
         \qquad h=\ln M(\beta)=2qH\le10^{-6}.
~~~

Let $`d_0`$ count the conjugates on the unit circle, including both members of a conjugate pair, and put $L=\ln(2qd)$. There is a [binary table (1)](one-binary-table-for-all-blocks-of-a-prime-cycle.md#a-question-about-integer-polynomials) with common root $\alpha$ at some

~~~math
    \boxed{\displaystyle
      1\le k\le C^d d^{d/4}
      \left(q\min\{\sqrt{\max(1,d_0)},L\}\right)^{d_0/2} }           \tag{1}
~~~

for an absolute $C$. In particular $k\le d^{(1/4+o(1))d}$ uniformly in the stated range, since $q\ll\ln^3(2d)$ by the [degree bound (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution) and finiteness at bounded degree. With no neutral conjugates the bound is $C^d d^{d/4}$.

The logarithmic factor in (1) comes from choosing the lag adaptively. A functional with many large coefficients forces approximate additive relations among their angles. Refining the lag choices on a small set of angles then controls all those coefficients. Taking the two extreme remaining times at each step keeps all earlier approximations valid.

Here is a more precise test. Let $P$ be the minimal polynomial of $\beta$ with roots $`z_1,\ldots,z_d`$, and put

~~~math
 \begin{aligned}
     U&=\max_{|z|=1}|P(z)|,\qquad
     \Delta=|\mathop{\mathrm{disc}}P|^{1/2},\qquad
     A=d^{d/2}e^{(d-1)h}/\Delta,
     \\ D&=\max\{1,\max_{a\ne b}|z_a-z_b|^{-1}\},\qquad
     K=\left\lceil e^{100000} d(U^2+D)\ln(2dqUDA)\right\rceil.
 \end{aligned}                                                       \tag{2}
~~~

Write $E$ for the order of multiplication by $\beta$ on the additive group $O/O'$ where $O=\mathbb Z[\alpha]$, $O'=\mathbb Z[\beta]$, taking $E=1$ for the trivial group. Every $k$ satisfying

~~~math
       k\ge K,\qquad E\mid k,\qquad
       |z_a^k-1|\le \frac{10^{-4}}{q\sqrt{d_0}}
                           \quad(|z_a|=1)                             \tag{3}
~~~

gives a table. Omit the last condition when $`d_0=0`$. In particular one can take

~~~math
        k\le (K+E)
            \left\lceil 2\pi\cdot10^4 q\sqrt{\max(1,d_0)}\right\rceil^{d_0/2}.
                                                                         \tag{4}
~~~

Indeed take $l=E\lceil K/E\rceil$ and consider multiples of $l$. Divide each circle into the indicated number of equal arcs, using one circle per neutral conjugate pair. If there are $B$ boxes, two of $0,l,\ldots,Bl$ give points in the same box, giving (3) by subtraction. With no neutral roots take $l$ itself.

The bound concerns the least successful table size at a given unit. For the [uniform question](one-binary-table-for-all-blocks-of-a-prime-cycle.md#a-question-about-integer-polynomials), arbitrary degrees still have to be considered.

## A binary filling threshold for the output row

For $t=4k+1$ write $V$ for the integer matrix of $1,\beta,\ldots,\beta^{t-1}$ in the power basis of $O'$. We first show, for $k\ge K$, that some $y\in O'$ satisfies

~~~math
                 y+\big(O'\cap V[-0.01,0.01]^t\big)
                               \subseteq V\{0,1\}^t .                 \tag{5}
~~~

Here we identify $O'$ with its image in the real vector space of the field.

Set $\lambda=10^{-5}$ and $j=\lceil10^9 d U^2\ln(2dU)\rceil$. The [full lattice bound (2)](../2026-12-21/covering-the-whole-relation-lattice-at-every-fixed-algebraic-unit.md#when-all-fitting-shifts-belong-to-the-minimizer) applies at price $\lambda$ in logarithms. Indeed

~~~math
       (j-d)e^{2\lambda}(\lambda-h)
                   > U^2(dh+(d/2)\ln j)
~~~

by $U\ge1$, $\lambda-h\ge9\cdot10^{-6}$ and $\ln j\le 30\ln(2dU)$. Thus the entire kernel minimizes from width $J=2j$ onward. At $J$ all rank-$`a`$ dual sublattices have determinant at least $e^{-\lambda a}$ by testing their primal kernels. Each later log determinant increment is at most $\lambda$ by testing the padding of the preceding lattice.

These are the hypotheses of the [oblique cube comparison (2)–(3)](../2026-12-23/an-oblique-cube-on-the-rank-increases-of-a-relation-lattice.md#a-covering-estimate). To specify a numerical width, $t/J\ge e^{90000}$ by (2). In the notation of the [rank selection proof](../2026-12-23/an-oblique-cube-on-the-rank-increases-of-a-relation-lattice.md#selecting-directions-using-rank-increases), the score norm is less than ten. The fraction $u$ of initial directions, if positive, satisfies

~~~math
     -\lambda\le \ln(10\mathrm e/(2\cdot1.47))
                       +\tfrac u2\ln(2J/(tu)).
~~~

This forces $`u<10^{-4}`$, since the right side is decreasing above that value and is less than $-1$ there. Thus the final variation average is at most $1.073+10\cdot10^{-4}$, and multiplying by $e^{1+\lambda}/2$ gives less than $1.47$. This proves the required sup norm covering with radius $1.47$. The [integer center argument (7)](../2026-12-23/an-oblique-cube-on-the-rank-increases-of-a-relation-lattice.md#an-integer-center-and-the-passage-to-bits) now gives (5), since the column leverages are at most $2\lambda$ and $`1.47+0.015+0.01<1.5`$.

## Conjugate estimates and reciprocal pairs

The polynomial $P$ is reciprocal. Here is a direct argument for this range of $h$. Let $`P^*`$ be its reciprocal polynomial with sign chosen to agree at zero. Divide $P$ and $`P^*`$ by the respective finite Blaschke products $`B,B^*`$ of their interior roots, each normalized to be positive at zero. Both products have value $e^{-h}$ there. The two quotients agree, since their ratio is holomorphic and nonvanishing through the closed disk after cancelling common boundary zeros, has boundary modulus one and equals one at zero. If $`P/P^*`$ differs from one, the first nonconstant coefficient of this power series is a nonzero integer because $`P^*(0)=\pm1`$. Thus $`B-B^*`$ has a coefficient of modulus at least $e^{-h}$. But its boundary $L^2$ norm in probability measure is at most $2\sqrt{1-e^{-2h}}$, by subtracting the common constant terms. This is impossible here.

The same argument applies to the minimal polynomial of $\alpha$, since $H\le h$. Thus inversion on the generator $\alpha$ defines an automorphism of the field. Hadamard on the Vandermonde rows $W(z)=(1,z,\ldots,z^{d-1})$ gives $A\ge1$. We claim

~~~math
       D\le C^d\sqrt A,\qquad
       |\ln|z_a||\ge 1/(3D)\quad (|z_a|\ne1).                         \tag{6}
~~~

For distinct roots $z,w$ with $zw\ne1$, the four roots $z,w,z^{-1},w^{-1}$ are distinct because $P$ has no torsion roots. In each pair of Vandermonde rows replace the row for a root of larger modulus by the difference of the two rows, breaking ties arbitrarily. Since

~~~math
   \|W(z)-W(w)\|_2\le d\sqrt d\,|z-w|\max(1,|z|,|w|)^{d-1},
~~~

the two differences and the ordinary row bounds give $`\Delta\le d^{d/2}e^{(d-1)h} d^2 |z-w|^2/|zw|`$. Since $`|zw|\ge e^{-h}`$ this suffices. For a reciprocal pair use

~~~math
       1\le |P(1)P(-1)|\le |z-z^{-1}|^2 2^{d-2} e^{2h}.
~~~

This proves the first assertion. For a nonneutral root $z$, the distinct root $1/\bar z$ has distance $`2\sinh |\ln|z||\le3|\ln|z||`$, proving the second.

## A support function estimate for all inputs

Let $`z_a=\gamma_a^{2q}`$ with $`\gamma_a`$ the corresponding conjugate of $\alpha$. Set $m=qt$ and $\theta=\alpha^{qk}(\beta^k-1)$. We show

~~~math
              \theta\sum_{i=0}^{m-1}[0,\alpha^i]
                                   \subseteq V[-0.01,0.01]^t .       \tag{7}
~~~

Segments and multiplication here are taken in the real vector space of the field. For a nonzero real linear functional $f$ on that space, normalize $`\sum_{j=0}^{t-1}|f(\beta^j)|=1`$, possible since $t\ge d$. Write

~~~math
     f(\beta^j)=\sum_a c_a z_a^j,\qquad
     f(\theta\alpha^i)=\sum_a c_a\gamma_a^{qk}(z_a^k-1)\gamma_a^i .
~~~

By the first and last $d$ output coordinates,

~~~math
            |c_a|\max(1,|z_a|^{t-1})\le A .
~~~

Indeed replace the appropriate row of the Vandermonde by the first $d$ readings, of Euclidean norm at most one, and divide its determinant by $\Delta$. For the last $d$ readings in reverse order use the reciprocal list, which has the same Vandermonde modulus.

For $k\le j\le 3k$ the nonneutral terms in $f(\beta^j)$ have combined absolute value at most $dA e^{-k/(3D)}$ by (6). In $f(\theta\alpha^i)$ their combined absolute value is at most $2dA e^{-k/(9D)}$ for every $i$. Indeed in powers of $`|z_a|`$ the initial exponent is at least $k/2$, and the final exponent is at most $3k/2+(m-1)/(2q)\le4k-k/3$. By (2),

~~~math
      2qtdA e^{-k/(9D)}\le10^{-3}.
~~~

For example with $v=k/(9D)$ the left side is at most $`90qdDA\, v e^{-v}`$, and $v\ge100\ln(2dqUDA)$.

On the central $2k+1$ sites put $`g(j)=\sum_{|z_a|=1}c_a z_a^j`$. We have $`\sum_j |g(j)|\le1.001`$. When $`d_0>0`$, testing against $`\bar z_a^j`$ and summing geometric series gives

~~~math
      (2k+1)\max_{|z_a|=1}|c_a|
              \le 1.001 +2Dd_0\max_{|z_a|=1}|c_a|.
~~~

It follows that the neutral coefficient vector satisfies $`\|c\|_2\le4\sqrt{d_0}/t`$. Also $`|\gamma_a-\gamma_b|\ge1/(2qD)`$ for distinct neutral roots by factoring their $`2q`$th power difference. The geometric sums of cross terms for these input roots over $m$ sites have modulus at most $4qD$. Since $`m\ge4qDd_0`$, any coefficients on the neutral indices satisfy

~~~math
        \sum_{i=0}^{m-1}\left|\sum_{|z_a|=1} b_a\gamma_a^i\right|^2
                                    \le 2m\sum_a|b_a|^2 .
~~~

Now take $`b_a=c_a\gamma_a^{qk}(z_a^k-1)`$ on these indices. Cauchy–Schwarz and (3) give $`\sum_i |\sum_a b_a\gamma_a^i|\le \sqrt2 m\|b\|_2<0.001`$. With no neutral indices this contribution is zero. Thus $`\sum_{i<m}|f(\theta\alpha^i)|<0.01`$. Comparing support functions proves (7).

When $E\mid k$ we have $(\beta^k-1)O\subseteq O'$. Multiplication by $\alpha^{qk}$ preserves $O$, so $\theta O\subseteq O'$. By (5) and (7) the translated input sums all have binary output representatives in the prescribed powers of $\beta$. Choose a representative for every input, including the zero input, and subtract the latter reading. This is the table identity.

For the adaptive argument, keep $k\ge K$ and $E\mid k$. In place of the last condition of (3) it suffices that **every** normalized $f$ at this lag satisfy

~~~math
    \left(\sum_{|z_a|=1}|t c_a|^2|z_a^k-1|^2\right)^{1/2}
                      \le 10^{-3}/q .                               \tag{8}
~~~

Indeed the same Cauchy–Schwarz bound gives at most $\sqrt2\cdot10^{-3}$ for the neutral contribution, and the nonneutral terms still cost at most $10^{-3}$.

## Approximating the angles of large coefficients

Fix $k\ge d^2K$ and a normalized $f$. Write $`b_a=t c_a`$ on the neutral indices and $F(j)=t g(j)$. Take averages over the $w=2k+1$ integers from $k$ to $3k$. The function $F$ is real by conjugation symmetry. The preceding estimates give

~~~math
     \mathbb E|F|\le3,\quad |b_a|\le4,\quad |F|\le4d,\qquad
     \left|\mathbb E F(j)\bar z_a^j-b_a\right|
                   \le 8Dd/w\le1/(2d).
~~~

Write $`z_a=e^{2\pi i x_a}`$ with angles in $\mathbb R/\mathbb Z$, using distance to the nearest integer. Take any list of distinct neutral indices with $`|b_a|\ge1/d`$, in nonincreasing order of $`|b_a|`$. Put $\epsilon=10^{-8}/(qd^2w)$. Starting with $\Lambda$ empty, add each index in turn if the indexed subset sums of the angles in the enlarged $\Lambda$ are pairwise at distance at least $\epsilon$. For every prefix $B$ of the list, each $`x_a`$ for $a\in B$ lies within $\epsilon$ of a sum

~~~math
                 \sum_{u\in\Lambda\cap B} e_u x_u,\qquad e_u\in\{-1,0,1\}.
~~~

Indeed adding a rejected index can only violate separation between a sum using that index and one omitting it. All previously accepted indices are still present.

We claim $`R=\sum_{a\in\Lambda}|b_a|^2\le10^4L`$. Choose phases $`|\kappa_a|=1`$ so that $`\mathbb E F(j)\mathop{\mathrm{Re}}(\kappa_a z_a^j)\ge |b_a|/2`$. Put $`s_a=|b_a|/12`$ and $`S(j)=\sum_{a\in\Lambda}s_a\mathop{\mathrm{Re}}(\kappa_a z_a^j)`$. Then $`\mathbb E|F||S|\ge R/24`$. The probability density $`p=1+(|F|-\mathbb E|F|)/3`$ relative to our uniform average satisfies $`|F|/3\le p\le2d`$ and $`\mathbb E p|S|\ge R/72`$.

For $`0<s\le1/2`$ and $`|y|\le1`$ we have $e^{\pm s y}\le e^{s^2}(1\pm s y)$. Choose nonnegative $`u_a,v_a`$ with $`u_a^2+v_a^2=1`$, $`2u_av_a=s_a`$. Since $`s_a\le1/3`$, multiplying the inequalities gives

~~~math
          e^{\pm S(j)}\le e^{R/144}
                    \left|\prod_{a\in\Lambda}(u_a\pm v_a\kappa_a z_a^j)\right|^2 .
~~~

In the expansion inside the modulus the frequencies are the separated subset sums and the squared moduli of the coefficients sum to one. In the Gram matrix for these exponentials the off-diagonal entries have modulus at most $`1/(2w\|\xi-\xi'\|_{\mathbb R/\mathbb Z})`$ by geometric summation. On either side of a frequency the $`m`$th neighbor within a half circle is at distance at least $m\epsilon$. Thus the maximum absolute row sum is at most

~~~math
                 1+\frac{1+|\Lambda|\ln2}{w\epsilon}\le10^9 qd^3 ,
~~~

using $`|\Lambda|\le d`$. This bounds the mean square of the product. Jensen's inequality and summing both signs now give

~~~math
             e^{R/72}\le\mathbb E p e^{|S|}
                     \le4\cdot10^9 qd^4 e^{R/144}.
~~~

This yields $R\le144\ln(4\cdot10^9 qd^4)\le10^4L$, as claimed.

## Choosing the two extreme times

Define

~~~math
     Q_c=\lceil10^7 q L\rceil,\qquad Q_f=\lceil10^6 qd^2\rceil,
     \qquad N=Q_c^{d_0/2} Q_f^{\lfloor d_0/L\rfloor}.
~~~

We claim that a table exists at a lag

~~~math
                  d^2 K\le k\le (d^2K+E)N .                         \tag{9}
~~~

Start with the $N+1$ times $`0,l_0,\ldots,Nl_0`$ where $`l_0=E\lceil d^2K/E\rceil`$. Divide the circle into $`Q_c`$ equal arcs and classify each time $n$ by the arcs of $`z_a^n`$ for one index per neutral conjugate pair. Keep a largest class. For any positive difference $k'$ of the retained times we have

~~~math
                 |z_a^{k'}-1|\le 2\pi/Q_c
                       \le 10^{-6}/(q L)
~~~

on every neutral index, including the conjugates.

Initially all neutral indices are unmarked. At each stage let $k$ be the largest retained time minus the smallest. There will always be at least two times. In particular $`k\ge l_0`$ and $E\mid k$. For a normalized $f$ at this $k$ apply the preceding construction to the list of all unmarked indices with $`|b_a|\ge1/d`$. If some such $f$ gives a nonempty prefix $B$ with $`|B|\ge L|\Lambda\cap B|`$, choose it and make the following refinement.

Classify the retained times by the arcs of $`z_a^n`$ for $a\in\Lambda\cap B$, using $`Q_f`$ equal arcs per circle. Keep a largest class and permanently mark $B$. Every positive difference $k'$ within this new class satisfies $k'\le k$. Consequently, on all of $B$ the angle approximations give

~~~math
        |z_a^{k'}-1|\le 2\pi|\Lambda\cap B|/Q_f+2\pi k\epsilon
                          \le 10^{-4}/(q\sqrt d).
~~~

The marked indices retain this bound under all further restrictions of the times. The successive sets $B$ are disjoint, so the sum of all $`|\Lambda\cap B|`$ is at most $`\lfloor d_0/L\rfloor`$. Thus the product of all class counts, including the initial division, is at most $N$. At least $(N+1)/N>1$ times survive every stage.

After at most $`d_0`$ refinements there is no such $B$. For the resulting extreme difference $k$ and **every** normalized $f$, each prefix has length at most $L$ times its number of accepted indices. Weight this inequality by the drop in $`|b_a|^2`$ from the end of the prefix to the next entry, taking the next value to be zero for the full list. Summing and including the omitted coefficients below $1/d$ gives

~~~math
         \sum_{a\ \mathrm{unmarked}} |b_a|^2
              \le \frac1d+L\sum_{a\in\Lambda}|b_a|^2
              \le \frac1d+10^4 L^2 .
~~~

The marked coefficients have Euclidean norm at most $4\sqrt d$. Combining their finer phase bound with the initial bound on the unmarked indices gives at most $6\cdot10^{-4}/q$ in (8). This proves (9).

## The degree cost

By the [finite quotient order bound (2)](the-conductor-and-the-density-of-binary-table-lags.md#automorphism-orders-with-inversion-symmetry), $E\le4\mathrm e\sqrt{[O:O']}$. Also $[O:O']\le\Delta$ by the discriminant formula for suborders. Therefore

~~~math
      E\ll d^{d/4}e^{(d-1)h/2},
       \qquad K\le C^d d^{d/4}
~~~

by (6), $U\le2^de^h$, $A\le d^{d/2} e^{(d-1)h}$ and $q\ll\ln^3(2d)$. In (9) the factor $`Q_f^{\lfloor d_0/L\rfloor}`$ is at most $`\exp(O(d_0))`$ since $`\ln Q_f=O(L)`$. Taking the better of (4) and (9) proves (1).

## A smaller neutral error cost from fourth moments

One can replace the neutral tolerance in (3) by $10^{-4}/q$ at a further explicit width for Salem units. More generally suppose equality of two products of neutral conjugates of $\beta$ occurs only for the same unordered pair, or for two pairs both with product one. Let $`D_4`$ be the maximum of one and the reciprocal spacings of **distinct** such products. Impose also $`k\ge4d_0^2D_4`$.

On the central interval of length $w=2k+1$ let averages be uniform. The second moment of $g$ is at least $`\|c\|_2^2/2`$ by the same geometric estimate. Its fourth moment is at most

~~~math
         (3+2D_4d_0^2/w)\|c\|_2^4\le4\|c\|_2^4 .
~~~

Indeed the two matchings cost at most $`2\|c\|_2^4`$, and the pairs of product one cost at most $`(\sum_a |c_a c_{a^{-1}}|)^2\le\|c\|_2^4`$, indexing the reciprocal root by $a^{-1}$. For unequal products use the geometric sum and $`\|c\|_1^4\le d_0^2\|c\|_2^4`$. Interpolation puts the mean absolute value at least $`\|c\|_2/(4\sqrt2)`$. Hence $`\|c\|_2\le16/t`$ from $`\sum_j|g(j)|\le1.001`$. With the new tolerance the input bound on neutral terms becomes at most $16\sqrt2\cdot10^{-4}$, still sufficient for (7).

For a Salem unit, the only roots of $P$ off the unit circle are a reciprocal pair. Write any product equality with two neutral factors on each side as four factors of product one, inverting the factors on the right. A Galois automorphism can send the first factor to the expanding root. Equality of moduli forces the contracting root to occur among the other three. Thus the original first factor is paired with its reciprocal, and the remaining two must also form a reciprocal pair. This proves the stated product condition. The extra spacing $`D_4`$ is a parameter of the field and can be large. Formula (1) does not require controlling it.
