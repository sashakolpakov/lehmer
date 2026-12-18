# Simultaneous removal of roots of unity at prime strides

Let $\alpha$ be a nontorsion algebraic unit of degree $d$ and log Mahler measure $H$. For $N$ independent fair bits let $A_N$ be minus the natural logarithm of the largest atom of $\sum_{i<N} B_i\alpha^i$, with indices starting at zero. Write $R=N/d$.

**Theorem.** There are absolute $c_0,c_1>0$ such that for all sufficiently large $R$,
~~~math
          \ln\ln(3d)\le c_0(R/\ln R)^{2/5}
         \quad\Longrightarrow\quad
          A_N\ge c_1 d(R/\ln R)^{1/5}.                                  \tag{1}
~~~
If no quotient of two different conjugates is a root of unity, the conclusion holds for all sufficiently large $R$ without the hypothesis on $d$.

This replaces a condition on $\ln d$ by one on $\ln\ln(3d)$ in the [finite shift determinant bound](a-positive-power-of-the-width-per-degree-in-ordinary-binary-growth.md). The main consequence for ordinary sums holds at every sufficiently large prime.

**Prime-field consequence.** Take $n=\lceil\log_2p\rceil$, a multiplier $x$ of order at least $n$ and $g=n^{-1}\ln Y_n(x)$, where $Y_n(x)$ counts the distinct sums of subsets of $1,x,\ldots,x^{n-1}$. If $g\le c_2/\ln n$ for a sufficiently small absolute $c_2>0$, the labeled word partition is realized by a nontorsion unit of degree $d$ and log measure $H$ reducing to $x$, with
~~~math
                ng\ge nH+c_3 d\,(g\ln(1/g))^{-1/4} .                    \tag{2}
~~~
In particular $d\ll ng^{5/4}(\ln(1/g))^{1/4}$. Below we give a version with an exponentially small error on a larger range of $g$.

## Counting all prime degree losses at once

First suppose the monic minimal polynomial $P$ of $\alpha$ cannot be written as $P_0(T^a)$ with $a>1$. Put $K=\mathbb Q(\alpha)$. Take any finite set $S$ of primes with $[\mathbb Q(\alpha):\mathbb Q(\alpha^q)]>1$ and put
~~~math
    e_q=[K:\mathbb Q(\alpha^q)],\qquad
    L=\prod_{q\in S}q .
~~~
We claim there is a nontorsion unit $\beta$ with
~~~math
          \deg\beta=d/e,\quad \ln M(\beta)=H/e,\qquad
          e=[K:\mathbb Q(\alpha^L)]\ \ge\prod_{q\in S} e_q.              \tag{3}
~~~
Products over the empty set equal one.

Indeed $e_q\le q$. Equality would imply $P(T)$ is the minimal polynomial of $\alpha^q$ evaluated at $T^q$, excluded here. Taking the norm to $\mathbb Q(\alpha^q)$ gives an element with $`q`$th power $(\alpha^q)^{e_q}$. Since $(e_q,q)=1$, Bézout supplies an element there with $`q`$th power $\alpha^q$. For $q\in S$ the ratio of $\alpha$ to this element is a primitive $`q`$th root of unity in $K$. Thus $K$ contains every $`L`$th root of unity. It is the splitting field of $T^L-\alpha^L$ over $\mathbb Q(\alpha^L)$.

The Galois group of this extension acts faithfully by affine maps $j\mapsto aj+b$ on the labels of $\alpha\zeta_L^j$ for a primitive $`L`$th root $\zeta_L$. No nonidentity translation occurs. Indeed its powers would include the translations of order $q$ for some prime $q\mid L$, making all $q$ rotations of $\alpha$ conjugate over $\mathbb Q(\alpha^q)$. Thus the multiplier homomorphism is injective and the group is abelian.

For each $q\in S$, take a nonidentity automorphism fixing $\alpha^q$. It exists because $K$ is also Galois over $\mathbb Q(\alpha^q)$. Its ratio $\sigma(\alpha)/\alpha$ has exact order $q$, so the translation term of its affine map is nonzero modulo $q$ by squarefreeness of $L$. The order of the automorphism divides $e_q<q$. Thus modulo $q$ it cannot be a translation and has a unique fixed point. Every member of the group must preserve that point by commutativity. The Chinese remainder theorem gives a label $j$ fixed modulo $L$ by the whole group. Consequently $\beta=\alpha\zeta_L^j$ belongs to $\mathbb Q(\alpha^L)$ and has $\beta^L=\alpha^L$. It generates this field. It is $\alpha$ times a root of unity, so it is a unit with the same absolute logarithmic Weil height $H/d$. This gives the two equalities concerning $\beta$ in (3).

For the inequality, at each $q\in S$ choose one of $e_q$ automorphisms over $\mathbb Q(\alpha^q)$ with distinct images of $\alpha$. They exist since the extension is Galois, and each multiplier $\sigma(\alpha)/\alpha$ is a $`q`$th root of unity. Compose the choices in a fixed order, one per prime. Two different tuples give different images of $\alpha$. To see this, cancel their common initial composition on the left and consider the first place $q$ where the choices differ. Later factors contribute only roots of orders coprime to $q$, even after applying the automorphism at $q$. The $q$-components of the resulting ratios are distinct. This gives the product lower bound.

For $H\le1$, (3) yields
~~~math
             \sum_{q\in S}\ln e_q\le\ln e\le3\ln\ln(3d)+O(1).           \tag{4}
~~~
Indeed the [Dobrowolski lower bound](https://arxiv.org/pdf/1211.3110#page=2) at $\beta$ gives $\ln M(\beta)\gg 1/(\ln(3d))^3$, using finiteness at bounded degree and measure. In particular only $O(1+\ln\ln(3d))$ primes in total can lower the degree, since the bound holds for every finite subset.

## Applying the determinant bound

Continue first with $P$ free of the compositions above. We may assume $H\le1$. For larger $H$ the [one-site collision bound](a-width-independent-collision-ratio-for-a-fixed-number-of-binary-words.md) gives a collision probability at most
~~~math
             \left(\frac{1+\exp(-(e^{2H}-1)/2)}2\right)^N,
~~~
which bounds the square of the largest atom and suffices. If all conjugate quotients for distinct conjugates are nontorsion, every $e_q$ equals one directly.

Use the [prime-stride argument](a-positive-power-of-the-width-per-degree-in-ordinary-binary-growth.md#the-index-forced-by-the-selected-prime-strides) with
~~~math
 m=\lfloor(R/(100\ln R))^{1/5}\rfloor,\qquad Q=8m^2\ln m,\qquad W=4dm^3 .
~~~
Its only use of the degree restriction is to obtain $m^2$ primes in $[Q,4Q]$ with $e_q=1$. There are at least $2m^2$ primes there for large $R$, by the elementary binomial coefficient bounds in that argument. By (4) the total exceptional count is less than $m^2$ when $c_0$ is sufficiently small. The proof from (13) there through the index comparison now applies unchanged.

In general take $a$ maximal with $P(T)=P_0(T^a)$. The unit $\gamma=\alpha^a$ has minimal polynomial $P_0$ of degree $d/a$ and $1,\ldots,\alpha^{a-1}$ are independent over $\mathbb Q(\gamma)$. Splitting into residue classes modulo $a$ gives
~~~math
            A_N(\alpha)\ge a A_{\lfloor N/a\rfloor}(\gamma).
~~~
The ratio of width to degree on the right is in $[R-1,R]$. Reducing $c_0$ and $c_1$ by fixed factors handles the rounding and proves (1).

## The useful entropy range

Write $s_n(\alpha)$ for the Shannon entropy in nats of the fair sum and set
~~~math
  D=\ln\ln(3n),\qquad
  f(b)=(b\ln(1/b))^{-1/4},\qquad Z(b)=f(b)/b .
~~~
There are absolute constants $c_4,c_5>0$ such that, for all large $n$, if
~~~math
               s_n(\alpha)\le nb,\qquad 0\lt b\le c_4/(D^2\ln D),
~~~
then
~~~math
          j=\lfloor c_5dZ(b)\rfloor\le n,\qquad
          s_j(\alpha)-2jb\gg d f(b).                                    \tag{5}
~~~
The important width to test is $j$. The inequality $j\le n$ need not be assumed.

Indeed $d<n$ by independence of the first $\min(d,n)$ positions. Choose a sufficiently small fixed $c_5$ first. At the largest allowed $b$ we have
~~~math
           \frac{c_5 Z(b)}{\ln(c_5 Z(b))}
                 \asymp c_5 c_4^{-5/4} D^{5/2}
~~~
as $n\to\infty$, with absolute comparison constants. The left side only increases as $b$ decreases. Thus choosing $c_4$ sufficiently small after $c_5$ makes (1) applicable at $j$, including the rounding. Since $\ln(j/d)\sim(5/4)\ln(1/b)$, it gives
~~~math
                s_j(\alpha)\ge A_j(\alpha)\gg c_5^{1/5}d f(b).
~~~
This proves the second part of (5) for small fixed $c_5$. If $j>n$, decreasing entropy increments would give $s_j/j\le s_n/n\le b$, a contradiction. The increments decrease because each equals the information the sum gives about its first bit, and appending another independent digit can only decrease this information.

At the [minimizers of the first-bit test](a-tauberian-test-using-only-the-first-bit-of-a-minimizing-ordinary-word.md#how-much-early-injectivity-costs), put $b=b_n=S_n/n$. The last increment $I_n$ is at most $b_n$. Thus throughout this range
~~~math
                 C_n=S_n-nI_n\ge s_j-jI_n\gg d f(b_n).                 \tag{6}
~~~
Here $d$ is the degree of any minimizing unit realizing the chosen word partition. Combining with the [Gram bound (1) and the angular Abel estimate (7)](a-gram-determinant-upper-bound-on-the-first-bit-loss.md#an-abel-sum-of-the-conjugate-powers) gives, for the arguments $\theta_l$ of its conjugates,
~~~math
        \sum_{k\ge1}\frac{e^{-2k/n}}{k}
                 \left|\sum_{l=1}^d e^{ik\theta_l}\right|^2
                        \gg d f(b_n).                                  \tag{7}
~~~
Indeed the left side is at least $2C_n-O(d)$ since $H$ is bounded at the minimizers, and $f(b_n)\to\infty$.

## Back to ordinary sums in the prime field

The [measured inverse, (1) and (4)](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md#transfer-at-the-full-binary-width) gives a unit $\alpha$ reducing to $x$ with
~~~math
                  H\le g+O(e^{-c/g}),\qquad
                  s_n(\alpha)\le \ln Y_n(\alpha)\le n(g+O(e^{-c/g})).
~~~
For $g\le c_4/(2D^2\ln D)$ use (5) with $b=2g$. Each increment of $s_n$ is at least the limiting entropy per position. This limit is at least $H-CH e^{-c/H}$ by the [fair collision estimate (3)](../2026-12-15/the-degree-gain-in-ordinary-subset-counts-at-small-mahler-measure.md#bounding-collisions-uniformly-in-the-biases) at arbitrarily large widths, since Shannon entropy dominates collision entropy. As $H\le2g$, adding the increments after $j$ gives absolute positive constants with
~~~math
           ng+Cn e^{-c/g}\ge nH+c' d f(g),\qquad
           d\ll ng^{5/4}(\ln(1/g))^{1/4}.                               \tag{8}
~~~
The constants in the exponential errors may change. If $g\le c_2/\ln n$ for sufficiently small $c_2$, the additive error is $o(1)$ and the inverse theorem preserves every signed collision of weight at most $n$. Native equalities reduce to equalities at $x$ as well, proving (2).

In particular, for every fixed $\eta>0$, still in the range of (8), if $g\le H+H^{1+\eta}$ then
~~~math
              n\gg d\, H^{-5/4-\eta}(\ln(1/H))^{-1/4}.
~~~
This excludes an approach to the limiting exponent that is too fast relative to the degree. It permits arbitrarily small exponents at larger widths.
