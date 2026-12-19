# One alphabet of common returns for arbitrarily many blocks

Even when the number of positions grows faster than every fixed power of $1/\rho$, we can use a single alphabet to obtain exact decoding. The issue is that the difference tuple of a collision can have very low rational rank compared with its length. We remove the dependence on that length from the error per independent entry, except for a single contribution at the end of the word.

## Statement at the original prime

Under failure of uniform growth use the [selected prime, multiplier and two alphabets](exponentially-small-loss-for-separated-common-returns.md#the-two-alphabets). In particular $n=2^j$ is the bit length, $B_m$ is the ordinary subset support at $y$, $\rho=\ln|B_n|/n$, and

~~~math
 v=\max\{1\le m\le n/2:\ln|B_{2m}|\ge 3m\rho\},\qquad
 B=B_v,\qquad U=(B-B)\cap y^v\cdot(B-B).
~~~

Let $W$ consist of first coordinates of any largest fiber of $(x,z)\mapsto x+y^v z$ on $B^2$. Write $D=U$ or $W$. We have $\ln|D|\sim A=vH$, where $H\sim\rho$ is the log measure of the unit $\beta$ lifting $y$.

**Theorem.** There is a coloring of $D$ with $|D|^{o(1)}$ colors that gives exact recovery of $(x_1,\ldots,x_k)\in D^k$ from its colors and $\sum_i y^{t_i}x_i$ for every known list with

~~~math
  0=t_1<\cdots\lt t_k,\qquad t_{i+1}-t_i\ge v,\qquad
          t_k+v\le(1-j^{-1/2})\frac{\ln p}{\rho}.                     \tag{1}
~~~

In particular one can keep $|D|^{1-o(1)}$ letters and use **no** colors for recovery. The largest color class works. Moreover one can color $U$ first and restrict the coloring to a translate of any $W$ in $U$, so the same construction covers every choice of the fiber.

The consecutive list at spacing $v$ can have $(1-o(1))\ln p/\ln |D|$ terms. At that length the retained alphabet gives $p^{1-o(1)}$ distinct sums. This strengthens [the count of all differences](exponentially-small-loss-for-separated-common-returns.md#counting-the-differences) on a slightly shorter interval. A variant below reaches the exact endpoint at a choice of prime.

## A rational pattern in pivot coordinates

Use $K=\mathbb Q(\beta)$, $O=\mathbb Z[\beta]$, $d=[K:\mathbb Q]$, and $\mathfrak p$ the reduction ideal. For the metrics $M,N$ take $G_v,G_{v+d}$ in the [two-block construction](exponentially-small-loss-for-separated-common-returns.md#a-metric-that-uses-both-blocks), so that

~~~math
   a=-\ln\det_N O\le A+o(A),\quad
   \|\beta^s x\|_N\le\|x\|_M\ (0\le s\lt d),\qquad d=o(A).
~~~

It suffices to work with $U$. Use its lifts into $O$. Every difference of two lifts has $M$ norm at most $2\sqrt{2d}$. Consider a tuple of such differences of rational rank $r\ge1$. By the [pattern count (7)](a-single-alphabet-for-every-disjoint-placement-up-to-the-field-size.md#counting-rational-patterns) it lies in one of $\exp(j^{O(1)})$ rational patterns, even including every possible list. Indeed $k\le\ln p/(vH)=j^{O(1)}$, and $d$ exceeds every fixed power of $j$.

Represent the pattern by a $k$ by $r$ rational matrix. Pick $r$ rows forming a minor of maximum absolute value, and multiply the matrix on the right by their inverse. Write $F$ for the resulting matrix. It contains the identity as the pivot rows, and **every square minor has absolute value at most one**. For smaller minors adjoin identity rows on the missing columns to get a maximal minor up to sign, with zero if a row is repeated. The tuple has form $Fx$ for $x\in O^r$ and $`\|x\|_M\le 2\sqrt{2rd}`$ in the orthogonal sum metric. Its congruence is described by the lattice

~~~math
 \Lambda=\left\{x\in O^r:Fx\in O^k,\qquad
               \ell(x)=\sum_{i=1}^k\beta^{t_i}F_i x\in\mathfrak p\right\},
~~~

where $F_i$ denotes row $i$. We also allow the native equation by replacing $\mathfrak p$ by zero. Only the pivot coordinates enter the metric.


## A determinant error paid once at the endpoint

For a sublattice $L\subseteq\Lambda$ whose rational span is a $K$-subspace $V\subseteq K^r$ of dimension $m>0$, let $b=1$ if $\ell$ is nonzero on $V$, and $b=0$ otherwise. We claim

~~~math
 \boxed{\displaystyle
   -\ln\det_N L
    \le ma-(m-b)vH-b(\ln p-t_kH)+O(rd)+b d\ln k.}                     \tag{2}
~~~

For the native equation $b=0$. Compare the [exterior power argument (1)–(5)](an-exterior-power-bound-at-independent-cuts-of-a-subset-sum.md#the-determinant), where the length enters the error for each independent cut.

On $V$ take the total row if $b=1$. Then, scanning from the left, select $F_i$ each time it increases the span of the rows already taken. Write $J$ for the resulting $m-b$ indices. The last row cannot be needed, because the total is available or identically zero. Replace each selected row by the partial sum

~~~math
                      u_i=\sum_{s\le i}\beta^{t_s}F_s .
~~~

This is triangular with diagonal factors $\beta^{t_i}$ on the selected rows, since every skipped row belongs to the span already obtained. Thus these forms together with the total if present define an isomorphism $U_V:V\to K^m$. Its image on $L$ is integral, with the possible total coordinate in $\mathfrak p$. Hence $\ln\det_N U_V(L)\ge-ma+b\ln p$.

Let $B'$ be an $r$ by $m$ basis matrix for $V$. At embedding $\sigma$ put $z=\sigma\beta$ and let $B_\sigma$ be the image of $B'$. As in [the triangular comparison (3)](an-exterior-power-bound-at-independent-cuts-of-a-subset-sum.md#comparing-volumes-without-an-eigenbasis-loss), the real volume expansion of $U_V$ is at most the product over $\sigma$ of

~~~math
         \frac{|\det((U_V B')_\sigma)|}
                        {\sqrt{\det(B_\sigma^*B_\sigma)}} .
~~~

For any $m$ rows of $F$, the analogous ratio is at most $\binom rm^{1/2}$ by Cauchy–Binet, since all minors of $F$ have absolute value at most one. This bound applies term by term in multilinear expansions.

* If $|z|^v\ge e^{-1}$, use the triangular identity. Expand the possible total into its $k$ individual terms. The ratio is at most

~~~math
              \binom rm^{1/2}
              |z|^{\sum_{i\in J} t_i}\, k^b
                           \max(1,|z|)^{b t_k}.
~~~

* If $|z|^v<e^{-1}$, replace the selected partial sums by complementary tails. Their determinant is unchanged in absolute value, using the total if present. The sum of absolute coefficients of the tail after $i$ is at most $|z|^{t_i+v}/(1-e^{-1})$ by spacing. The total has coefficient sum at most $1/(1-e^{-1})$. The ratio is at most

~~~math
              \binom rm^{1/2}(1-e^{-1})^{-m}
                 |z|^{\sum_{i\in J} t_i+(m-b)v}.
~~~

On multiplying, the factors for $\sum_{i\in J}t_i$ cancel by the unit condition. The second group of embeddings satisfies

~~~math
       v\sum_{|z|^v\lt e^{-1}}\ln|z|\le -vH+d
~~~

since each omitted contracting embedding loses at most one. The binomial factors cost at most $O(rd)$ in logarithms. This proves (2).

## From the determinant to exact recovery

The lattice $\Lambda$ is closed under simultaneous multiplication by $\beta$, since $F$ is rational and the output condition uses an ideal. Apply the [invariant span argument](an-exterior-power-bound-at-independent-cuts-of-a-subset-sum.md#passing-to-every-sublattice-in-just-one-degree) in the $r$ pivot coordinates at threshold zero. It bounds the maximum negative log covolume over all sublattices in $M$ by the maximum of (2) over $m,b$ and zero. Thus the [ball estimate (2)](linear-equations-on-several-binary-words.md#counting-in-balls) gives a log count at most

~~~math
       r(a-A)_++O(rd)+\big(A+t_kH-\ln p+d\ln k\big)_+ .               \tag{3}
~~~

The last term is omitted for a native equation. The bound is uniform in the pattern, with no factor of $\ln k$ multiplying $rd$.

For (1), $H<\rho$ by the [scale estimates (5)](a-single-alphabet-for-every-disjoint-placement-up-to-the-field-size.md#bounds-for-a-word-before-reduction), so the reserve $\ln p-(t_k+v)H$ is at least $j^{-1/2}\ln p$. This absorbs $d\ln k$ since $d\ll n/j$ and $\ln k=O(\ln j)$. Summing over the patterns and lists still gives at most $`\exp(r\,o(A))`$ tuples of each rank by $d=o(A)$ and $j^{O(1)}=o(d)$.

Use [one random character](a-single-alphabet-for-every-disjoint-placement-up-to-the-field-size.md#one-random-character) of $O$. If the counts at rank $r$ are bounded by $\exp(rE)$ with $0\le E=o(A)$, take $\lceil 8e^E\rceil$ equal intervals for the colors. The probability of any missed collision is at most $\sum_{r\ge1}4^{-r}<1$. This proves the theorem.


## Reaching the last position by choosing the prime

Keep the unit and the bit length fixed at each stage. For **all but $\exp(o(n))$ primes** of that bit length admitting a reduction of the unit to the prime field, the conclusion holds with

~~~math
                   t_k+v\le
              \max\left(\frac{\ln p}{H},\frac{v\ln p}{\ln |W|}\right)  \tag{4}
~~~

in place of the last condition of (1). There are exponentially many admitting primes. The coloring may depend on the prime and the reduction. This argument makes no assertion that the original prime belongs to the good set.

Indeed the [prime ideal count](the-original-prime-width-at-almost-every-dyadic-scale.md#exact-comparison-and-the-exceptional-set) with $b=n$ applies since $d\ln n=o(n)$ and the absolute field discriminant has log at most $d\ln d+2dH=o(n)$. The lower bound there gives $\gg 2^{3n/4}/n$ prime ideals before discarding $O(d2^{n/2})$ of higher degree. Divide by at most $d$ to count distinct rational primes. At any such reduction the order is at least $n$ by the norm test on $\beta^i-1$ for $1\le i<n$. The same test for bounded digits at widths up to $2n$ identifies all the partitions used to define $v,U$ and the largest fibers. In particular $w=\ln|W|$ and the underlying lifted set $U$ are independent of this change of prime.

Set

~~~math
 \begin{gathered}
 R_0=n\ln 2\max(1/H,v/w),\qquad K_0=1+\lfloor R_0/v\rfloor,
 \\ E_0=d\ln(2K_0)+(R_0H-(n-1)\ln2)_+=o(n).
 \end{gathered}
~~~

Here $w\sim A$ and $K_0=j^{O(1)}$. At ranks $rA>\sqrt{nE_0}$ the final term of (3) for (4) is at most $E_0=o(rA)$ and the count follows as before.

At lower ranks list, **before choosing the prime**, all patterns, all lists ending by $R_0$ with gaps at least $v$, and all pivot entries drawn from $U-U$ in the order. The number of possibilities is at most

~~~math
       \exp\big(j^{O(1)}+O(\sqrt{nE_0})\big)=\exp(o(n))
~~~

since $\ln|U-U|\le2\ln|U|=O(A)$. Retain only tuples of actual lifted differences. For each nonzero native total the log absolute norm is at most

~~~math
              d\ln(2v K_0)+(R_0+v)H=O(n).
~~~

Thus it can vanish at only $O(1)$ rational primes of bit length $n$. Discard all these primes. Every remaining low-rank collision is now a native equation, so (3) without the endpoint term applies. This proves (4) by the same character argument.

## The resulting finite obstruction

At such a prime take $k=\lfloor\ln p/\ln|W|\rfloor$ and use $\tau=y^v$. There must be a subset $D_0\subseteq W$ of size $|W|^{1-o(1)}$ giving distinct ordinary sums

~~~math
                          \sum_{i=0}^{k-1}\tau^i x_i,
                       \qquad (x_i)\in D_0^k .
~~~

The number of factors here is the largest allowed by the size of the **original** $W$ for a full product injection. Yet $D_0-D_0\subseteq U$ has size $|D_0|^{1+o(1)}$. To exclude failure of growth it would suffice to force one coincidence on every such subset of size at least $|W|^{1-\epsilon}$ for some fixed $\epsilon>0$ at all sufficiently slow [finite near-minima with these block bounds](one-and-three-for-the-shifts-of-two-common-return-sets.md#one-remaining-inequality-involving-ordinary-sums-only). The ordinary counts, including the near-minimum conditions, were preserved when choosing the prime. Proving the forced coincidence remains open.
