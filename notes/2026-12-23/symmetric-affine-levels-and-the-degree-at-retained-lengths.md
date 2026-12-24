# Symmetric affine levels and the degree at retained lengths

For a prime $p$ and $x\ne0$ in the prime field let $`F_m`$ be the minimum size of a nonempty set $S$ with

~~~math
  |xS\setminus S|,\ |(xS+1)\setminus S|\le |S|/m .
~~~

Write $`A_l=\sum_{0\le i<l}\{0,x^i\}`$ and use $`qA_l`$ for repeated addition. We give a construction using two ordinary counts, with no disjointness requirement on any of the sets. Combined with a lower bound from short integer relations, it gives a test for exponential subset growth using the size of a single almost invariant set near each retained minimum.

## The finite construction

Let $l\ge m\ge2$ and $Q\ge1$ be integers. At **every** prime and multiplier,

~~~math
 \boxed{\displaystyle
 1+\frac1Q\ln\frac{|2Q A_l|}{|Q A_l|}\le\frac{l+1}{m}
       \quad\Longrightarrow\quad F_m\le(l+1)|2Q A_l| .}              \tag{1}
~~~

For $x=1$ take an interval of size $\min(p,m)$. Otherwise $p$ is odd. Change coordinates by $z=2y-1/(1-x)$. In these coordinates the maps are $z\mapsto xz\pm1$.

Put $`v_j=x^{-j}`$ for $1\le j\le l$. For nonnegative integers $`a_j`$ let

~~~math
       B(a)=\sum_{j=1}^l\big(\{0,\ldots,a_j\}-a_j/2\big)v_j,\qquad
       D_j(B)=|(B+v_j)\setminus B| .
~~~

Half-integers in the set mean division in the field. We claim that some $a$ in the integer box $[Q,2Q]^l$ satisfies

~~~math
     \frac{\sum_j D_j(B(a))}{|B(a)|}
              \le \frac1Q\ln\frac{|2Q A_l|}{|Q A_l|}.                \tag{2}
~~~

For real $u$ between $Q$ and $2Q$ round each coordinate independently to $\lfloor u\rfloor$ or $\lceil u\rceil$ with mean $u$. Let $V(u)$ be the expected cardinality of $B(a)$. It is continuous and polynomial on each unit interval. At a noninteger $u$, differentiation in the $`j`$th probability gives the expected change of cardinality from the lower to the upper choice, with other coordinates held fixed. Up to translation this replaces a set $B$ by $`B'=B\cup(B+v_j)`$. The change is $`D_j(B)`$ and $`D_j(B')\le D_j(B)`$, since every new point for $B'$ is in $`(B+2v_j)\setminus(B+v_j)`$. Thus

~~~math
         V'(u)\ge\mathbb E\sum_j D_j(B(a)).
~~~

Integrate $V'/V$. The endpoints have sizes $`|Q A_l|,|2Q A_l|`$ by scaling by $x^l$ and translating. The right side after division by $V$ is an average of the ratios in (2) with weights proportional to probability times cardinality. This proves (2).

With that $B=B(a)$ let $`f=\sum_{i=0}^l 1_{x^i B}`$. The one-sided loss $`\sum_z(f(x^{-1}(z-1))-f(z))_+`$ is at most

~~~math
                       |B|+\sum_{j=1}^l D_j(B).
~~~

Indeed compare the images of levels $0,\ldots,l-1$ with levels $1,\ldots,l$ and charge the last image in full. The loss equals the sum of the losses of the nonempty sets $`\{f\ge h\}`$ over positive integer $h$. Their sizes sum to $`(l+1)|B|`$, and each is centrally symmetric, so its two affine losses coincide. By (2) and the hypothesis in (1) one such set qualifies for both maps. It has size at most $`(l+1)|B|\le(l+1)|2Q A_l|`$. This argument also works when the levels coincide.

## A finite size test

At $n=2^j$, $`b=\lceil\log_2 j\rceil`$, let $`C_j`$ be the least size of $`A_n`$ among $n$-bit primes and multipliers of order at least $n$. Keep $j$ if

~~~math
                     C_i^{i^3}\ge C_j^{j^3 2^{i-j}}
                                   \quad(j\lt i\le2j).
~~~

Call an input eligible here if it is among the inputs of this minimum and $`|A_n|^{jb}\le C_j^{jb+1}`$. Write $J=\ln n$, $h=\ln J$, $`B_n=nh^3/J^5`$.

**Sufficient inequality.** At each sufficiently large retained $j$ find one eligible input and a qualifying set at $m=n$ with

~~~math
              \boxed{\displaystyle
                 |S|\le |A_n|\, n^{19nb^3/j^5}.}                    \tag{3}
~~~

This implies an absolute $c>0$ such that $`|A_n|\ge\exp(cn)`$ for every sufficiently large integer bit length $n$, every $n$-bit prime and every multiplier of order at least $n$. All conditions in the test use only finite sets and integer comparisons.

Here is the quantitative obstruction. If exponential growth fails, then at the records, meaning the indices passing the displayed retention comparisons for **all** $i>j$,

~~~math
 \boxed{\displaystyle
    \limsup_{\substack{j\to\infty\\ j\ \mathrm{a\ record}}}
       \ \min_{\mathrm{eligible}}
        \frac{\ln(F_n/|A_n|)}{B_n J}\ \ge\ \frac{27}{2}\ln 2 .}      \tag{4}
~~~

The constant in (3) would give at most $`19(\ln2)^2<(27/2)\ln2`$.

### Proof of the obstruction

Assume failure. By the [lower bound (4) and record argument](doubling-near-the-smallest-ordinary-binary-count.md#lifting-a-choice-near-the-minimum), $`s_j=n^{-1}\ln C_j`$ tends to zero, $`s_j\ge(9/4-o(1))h^3/J^3`$ and records occur arbitrarily far out. At any retained $j$ and eligible input write

~~~math
           s=n^{-1}\ln|A_n|,\quad r=\ln(1/s),\quad
           X=ns-nH,\qquad W=Xs^{1/3}/r ,
~~~

where $H$ is the log Mahler measure of the [lift at retained lengths](an-upper-bound-on-doubling-at-the-retained-lengths.md#the-bounds), a unit of degree $d$ with $X>0$, $X\ll ns/j$, $d\ll W$ and $dJ=o(n)$.

Apply the [short relation estimate (4)](the-extra-cost-of-almost-invariance-under-two-affine-maps.md#a-bound-using-only-short-relations) with $k=n-d$, $m=n$ and the power basis of that unit. The required relations lift since a nonzero reading of cost at most $n^2$ has absolute norm at most $`\exp(nH+2dJ)<p`$. Also $`\ln|A_k|\ge ns-d\ln2`$. Hence

~~~math
           \ln(F_n/|A_n|)\ge dJ-O(d\ln(\mathrm e n/d)+J).             \tag{5}
~~~

If (4) fails, there is a fixed $`M<(27/2)\ln2`$ and a choice at each sufficiently large record with $`\ln(F_n/|A_n|)\le M B_n J`$. This forces $`d\le(M+o(1)) B_n`$ for positive $M$. Indeed for $`d\ge B_n/J`$ the coefficient of $d$ in the error in (5) is $O(\ln J)$, and smaller degrees already suffice.

We give the rest of the comparison explicitly to account for the freedom in choosing an eligible input. Write $`\epsilon_j=1/(jb)`$. The [realization and consecutive length bounds (6)–(8)](doubling-near-the-smallest-ordinary-binary-count.md#comparing-consecutive-lengths) use only the lifted binary partition, $`H\le(1+\epsilon_j)s_j`$ and $`d=O(B_n)`$ once a lift is available. They give

~~~math
  s_{j-1}\le (1+\epsilon_j)s_j+
                       (M/2+o(1))h^3/J^4 .                          \tag{6}
~~~

Consequently $`s_{j-1}/s_j\le 1+(2M/(9\ln2)+o(1))/j<(j/(j-1))^3`$. Thus the preceding index is a record too. Starting arbitrarily far out gives (6) at all sufficiently large indices.

For $`i=j-\lfloor(\log_2 j)/2\rfloor`$ the same realization at $2^i$ and packing give $`s_i\le(1+\epsilon_j)s_j+O(h^3/J^{7/2})`$. The [iteration of (10)–(11)](doubling-near-the-smallest-ordinary-binary-count.md#handling-the-freedom-in-the-first-count) gives $`s_j\ll h^2/J^{5/2}`$. This first estimate permits iteration of (6) to infinity, since the product of the intervening $`1+\epsilon_i`$ through index $t$ is at most $(t/j)^{1/2}$ for large $j$. Summing the errors with that weight first gives $`s_j=O(h^3/J^3)`$. Now $`\epsilon_j s_j=o(h^3/J^4)`$ and ordinary summation gives $`s_j\le(M/(6\ln2)+o(1))h^3/J^3`$, contradicting the lower bound. This proves (4).

## The upper estimate at the original primes

For the same eligible inputs at retained indices along $`s_j\to0`$, we have

~~~math
 \boxed{\displaystyle
  dJ-O(d\ln(\mathrm e n/d)+J)\ \le\ \ln(F_n/|A_n|)
                       \ \le\ dJ+O(WJ/r+J).}                         \tag{7}
~~~

In particular, putting $U=ns^{4/3}/(jr)$,

~~~math
           \frac{\ln(F_n/|A_n|)}{\ln n}=d+O(U/r).
~~~

Indeed $W\ll U$, $U\gg n/J^5$ and $r=O(\ln J)$, so $d\ln(\mathrm e n/d)\ll U\ln J$ by monotonicity up to $n$. At the lower rate $s\asymp h^3/J^3$ the displayed error in the degree is $`o(B_n)`$. At that scale (7) resolves the coefficient appearing in the test.

For the upper bound take $l=n+\lceil W\rceil$ and $Q=\lceil nJ^2\rceil$. At the unit let $`A_l^*`$ denote the binary set. The [quotient volume comparison (7)–(8)](an-upper-bound-on-doubling-at-the-retained-lengths.md#the-final-block-and-projection) uses an auxiliary degree $D=d+O(W/r)=O(W)$, a zonotope $Z$ at width $l$ and its volume function $V$ after quotienting. For all integers $q\ge1$,

~~~math
          \ln|q A_l^*|\le\ln |A_l^*|+D\ln q+O(W/r).                  \tag{8}
~~~

Here only the lower estimate for **one** copy is used from that comparison. To see uniformity for the other side, its [fundamental cell bound](an-upper-bound-on-doubling-at-the-retained-lengths.md#volume-on-the-quotient) with $\eta=1/r$ gives

~~~math
   |qA_l^*|\le V((q+\eta)Z)\exp(2D^2/(l\eta))
         \le q^D V(Z)\exp(D\eta+2D^2/(l\eta)).
~~~

This works for real dilations of the body irrespective of the digit count. Both error terms are $O(W/r)$ since $W/n\ll s^{4/3}/(jr)$. This proves (8).

Binary equality at width $l$ lifts by $lH+d\ln l=o(n)$, and reduction can only shrink the other counts. Therefore $`\ln(|2Q A_l|/|Q A_l|)=O(WJ)`$. Its quotient by $Q$ is $O(W/(nJ))\le(l+1-n)/n$ eventually, as required by (1). Finally $`|A_l|\le 2^{l-n}|A_n|`$, $\ln(2Q)=J+O(\ln J)$ and $r\ln J=o(J)$. Applying (8) at $2Q$ proves the upper bound in (7).

In particular $`\ln F_n=(1+o(1))\ln|A_n|`$ at all these inputs. The estimate for the extra cost in (7) is more precise. Establishing (3), or any other uniform lower bound for the original exponential rate, remains open.

## Two independent minima suffice

There is a version with no eligibility test and no requirement to use the same prime. Let $`T_j`$ be the minimum of $`F_n`$ over **all** $n$-bit primes and multipliers of order at least $n$, independently of the minimum defining $`C_j`$. If exponential growth fails then

~~~math
 \boxed{\displaystyle
   \limsup_{\substack{j\to\infty\\j\ \mathrm{a\ record}}}
       \frac{\ln(T_j/C_j)}{B_n J}\ge \frac{27}{4}\ln2 .}              \tag{9}
~~~

Consequently it would suffice to prove, at every sufficiently large retained index,

~~~math
                 \boxed{\displaystyle T_j^{j^5}\le
                         C_j^{j^5} n^{9nb^3}.}                        \tag{10}
~~~

Indeed $`9(\ln2)^2<(27/4)\ln2`$. This test only needs an upper bound for $`T_j`$ when the binary minimum is small. For instance one can impose (10) only when $`C_j\le2^{n/1000}`$, since under failure $`s_j\to0`$.

To prove (9), suppose instead $`\ln(T_j/C_j)\le M B_nJ`$ with $`0<M<(27/4)\ln2`$ at every sufficiently large record. Take a winner for $`T_j`$ and write $`a=\ln(|A_n|/C_j)\ge0`$. Using words of length $n-1$, each endpoint translation keeps at least a fraction $1/n$ of starts in a qualifying set. Counting pairs as in the [path bound](the-extra-cost-of-almost-invariance-under-two-affine-maps.md#the-finite-bound) gives $`|A_n|\le2nT_j`$. Hence

~~~math
          a\le M B_n J+O(J),\qquad
          \ln|A_n|/n\le(1+O(1/j))s_j .
~~~

Here we used the lower bound on $`s_j`$. This is the wider tolerance explicitly allowed in the [retained lift](an-upper-bound-on-doubling-at-the-retained-lengths.md#the-bounds). Thus (5) still applies and gives $`d=O(B_n)`$ as before, then

~~~math
                 a+dJ\le (M+o(1))B_nJ .
~~~

Use the consecutive length comparison with the actual excess $a$ in place of its upper bound $`\epsilon_j n s_j`$. We get

~~~math
 n(s_{j-1}-s_j)\le a+\tfrac12dJ+o(B_nJ)
                          \le(M+o(1))B_nJ .
~~~

The corresponding ratio is at most $1+(4M/(9\ln2)+o(1))/j$, so the preceding index is again a record. The inequality therefore holds throughout a tail. Direct summation to infinity gives $`s_j\le(M/(3\ln2)+o(1))h^3/J^3`$, a contradiction. This proves (9). The advantage of two independent minima is that the expense of choosing a different input is included exactly in the size bound.
