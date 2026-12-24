# The affine minimum and three binary counts

## An earlier length with coefficient three

At integer bit length $n$ use all $n$-bit primes $p$ and multipliers $x$ of order at least $n$ modulo $p$. Write $`S_t(x)`$ for the natural logarithm of the number of subset sums of $1,x,\ldots,x^{t-1}$. Write $`F_n(p,x)`$ for the minimum cardinality of a nonempty set $A$ in that field satisfying

~~~math
          |xA\setminus A|,\quad |(xA+1)\setminus A|\ \le |A|/n .
~~~

Take the two minima independently,

~~~math
          M(n)=\min_{p,x}S_n(x),\qquad
          T(n)=\min_{p,x}F_n(p,x),\qquad s(n)=M(n)/n .
~~~

Thus at $n=2^j$ the notation of the [two independent minima](../2026-12-23/symmetric-affine-levels-and-the-degree-at-retained-lengths.md#two-independent-minima-suffice) is $`C_j=\exp M(n)`$ and $`T_j=T(n)`$.

Use either base $b=2,3$. Put $n=b^j$ and retain $j$ when $i^3s(b^i)\ge j^3s(n)$ for all $`j<i\le2j`$. Call it a record if the comparisons hold for all $i>j$. Use

~~~math
  J=\ln n,\qquad h=\ln J,\qquad L_n=h^3/J^3,\qquad B_n=nL_n/J^2,
  \qquad s=s(n),\qquad E=ns/J,\qquad v=\lceil n/3\rceil .
~~~

**Comparison.** Along retained lengths with $s\to0$, every winner at $v$ has a lift to a nontorsion unit $\alpha$ of degree $d$, log Mahler measure $H\sim s$ and excess $X=M(v)-vH$ with $`0<X\ll E`$. Uniformly in this choice,

~~~math
 \begin{aligned}
    3M(v)-O(Eh/J)
         &\le \ln T(n)
         \\ &\le 3M(v)+dJ-2X+o(E).
 \end{aligned}                                                        \tag{1}
~~~

In particular, at the leading lower rate,

~~~math
       \boxed{\displaystyle
         s\sim\frac94 L_n\quad\Longrightarrow\quad
                  \ln T(n)=3M(v)+o(B_nJ) .}                          \tag{2}
~~~

The lower bound in (1) also holds with $M(n/2)+2M(n/4)$ in place of $3M(v)$ at dyadic lengths. No leading-rate assumption is needed for that inequality.

**Sufficient finite comparison.** At $n=2^j$, $`u=\lceil\log_2 j\rceil`$, it suffices for uniform exponential binary growth to prove that at every sufficiently large retained index

~~~math
             \boxed{\displaystyle
                T_j^{j^5}\le C_j^{j^5}\,n^{14nu^3}.}                 \tag{3}
~~~

One may impose the further restriction $`C_j\le 2^{n/1000}`$ in this test. The [previous sufficient comparison (10)](../2026-12-23/symmetric-affine-levels-and-the-degree-at-retained-lengths.md#two-independent-minima-suffice) used 9 in place of 14.

In fact, under failure put $`c_b=\liminf_{j\to\infty}s(b^j)/L_{b^j}\ge9/4`$. We prove

~~~math
   \boxed{\displaystyle
     \limsup_{j\ \mathrm{a\ record},\ j\to\infty}
             \frac{\ln T(n)-M(n)}{B_n J}
         \ \ge\ 3 c_b\,\lambda_b\ln b,\qquad
                  \lambda_2=3/2,\quad\lambda_3=1 .}                   \tag{4}
~~~

This includes $`c_b=\infty`$. For $b=2$ the right side is at least $(81/8)\ln2>14(\ln2)^2$, the latter being the bound in (3) after normalization. For $b=3$ it is at least $(27/4)\ln3$. Failure implies $s(n)\to0$ and the lower bound $`s(n)\ge(9/4-o(1))L_n`$ at every length by [the unit criterion and (4)](../2026-12-23/doubling-near-the-smallest-ordinary-binary-count.md#lifting-a-choice-near-the-minimum). In particular $j^3s(b^j)\to\infty$, so records occur arbitrarily late.

## Transferring the shorter winner to the original length

Here and below we work along the retained lengths of (1). The entire argument applies for both bases. First, every nontorsion unit of degree at most $n$ has log measure at least $(1-o(1))s$. Indeed at $`N=nb^{\lceil6\log_b J\rceil}`$, [realization and norm packing](../2026-12-23/an-upper-bound-on-doubling-at-the-retained-lengths.md#paying-for-the-initial-lift) give $s(N)\le H'+O(J^{-5})$ for any such unit with log measure $H'\le s$. Retention gives $s(N)\ge(1-o(1))s$, and $J^{-5}=o(s)$. We use the same [prime realization argument](../2026-12-23/doubling-near-the-smallest-ordinary-binary-count.md#lifting-a-choice-near-the-minimum) whenever the degree $d$ at a target length $w$ satisfies $d\ln(2d)=o(w)$ and the log measure tends to zero.

Take $q=1$ or $3$, $k=\lceil n/q\rceil$, and any input at $k$ with $`S_k/k\le(1+O(1/J))s`$. We first show that this input lifts exactly and its unit realizes an input at $n$ within the same relative tolerance. The [initial full-width lift and two-block bound](../2026-12-23/an-upper-bound-on-doubling-at-the-retained-lengths.md#paying-for-the-initial-lift) through (2) there give a unit $\alpha$ reducing to this multiplier. The gcd in that lift has log measure at most $`S_k/k`$, so it has just the one nontorsion factor with multiplicity one by the preceding degree comparison. Hence its log measure is $H=\ln M(\alpha)\sim s$. Writing $`S'_w=S_w(\alpha)`$ for the log binary count at the unit and $`X_k=S_k-kH`$, we obtain

~~~math
   0\lt X_k\le S_k,\qquad d\ll X_k s^{1/3}/\ln(1/s),\qquad
   S'_k=S_k+o(X_k),\qquad 2S'_k-S'_{2k}\gg X_k .
~~~

Choose the least $t\ge1$ with $b^t\ge dJ/(n\sqrt s)$. Thus $t=O(\ln J)$ initially, and the unit can be realized at $b^t n$. Cover this length by $qb^t$ consecutive blocks of length $k$, padding with zeros. Using disjoint pairs gives

~~~math
       (j/(j+t))^3s\le s(b^t n)\le S'_{b^tn}/(b^tn)
                    \le q S_k/n-c X_k/n
~~~

for an absolute $c>0$. This gives $`X_k\ll(1+t)E`$, whence $b^t\ll1+(1+t)\sqrt s$. Therefore

~~~math
     X_k\ll E,\qquad dJ=o(n),\qquad
     S'_k=S_k,\qquad S'_n\le q S_k\le ns+O(E).                       \tag{5}
~~~

Indeed binary equality through $3n$ transfers in both directions since $3nH+d\ln(3n)=o(n)$. This proves (5), including the assertion of realization at $n$.

Starting with $q=1$ and an exact winner at $n$, realize its unit at $v$. The [preservation inequality (2)](../2026-12-19/an-additive-gain-over-the-full-measure-term-at-every-later-binary-width.md) gives $`M(v)\le vH+X_n+d\ln64`$. Thus $s(v)\le s+O(s/J)$, as required to apply (5) with $q=3$ to **every** winner at $v$.

For this latter lift the same preservation inequality and the [volume comparison (4)](../2026-12-23/a-common-orbit-in-the-two-block-overlap-at-every-prime.md#a-volume-estimate-in-the-original-prime-cycle) give

~~~math
             S'_n=nH+X+o(X)=3M(v)-2X+o(X)+O(1).                     \tag{6}
~~~

Indeed use the volume comparison at the original $v$-bit input from $v$ to $n\le3v$, with alphabet parameter one. The gcd is the one above and its degree is $O(X/\ln(1/s))=o(X)$. On the other side $d=o(X)$ in the preservation inequality.

Now apply [the uniform affine estimate](the-affine-minimum-at-logarithmic-precision.md#the-uniform-estimate) at the realization at $n$. To check its general hypotheses, the least binary log count over nontorsion units at width $n$ is at least $(1-o(1))ns$. Indeed a unit with count at most $2ns$ has degree below $n$ by independence and log count at least $n$ times its log measure by [the native gcd estimate (3)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept). Also $`2S'_n-S'_{2n}\le S'_n-nH+d\ln64=O(E)`$ by preservation. Hence both conditions in [the arbitrary-rate hypothesis (1)](../2026-12-23/retained-ordinary-minima-at-arbitrarily-slow-rates.md#a-test-at-one-length-and-its-double) hold. The estimate gives

~~~math
             \ln T(n)\le S'_n+dJ+o(E).
~~~

Indeed $J=o(E)$ and the error parameter $R$ of that estimate is $O(d+Xs^{2/3})=o(E)$ by (5) and (6). This and (6) prove the upper bound of (1).

## Paying for three copies of the excess

Use either $D=3M(v)$ or, for $b=2$, $D=M(n/2)+2M(n/4)$. The transfer of the winner at $n$ and preservation give $D\le M(n)+O(E)$ in both cases. Thus for the lower comparison it suffices to consider $\ln T(n)\le M(n)+O(E)$, taking the implied constant sufficiently large.

For a winner of $T(n)$ the [path bound](../2026-12-23/the-extra-cost-of-almost-invariance-under-two-affine-maps.md#the-finite-bound) gives $`S_n\le\ln T(n)+\ln(2n)`$ by using words of length $n-1$. Use (5) at $q=1$ for this input, writing $`d,H,X_n`$ for its own data. The [affine lower bound (5)](../2026-12-23/symmetric-affine-levels-and-the-degree-at-retained-lengths.md#proof-of-the-obstruction) gives

~~~math
              \ln T(n)\ge S_n+dJ-O(d\ln(\mathrm e n/d)+J).           \tag{7}
~~~

The short relations needed there lift since $nH+2dJ=o(n)$. Hence $d=O(E/J)$, since for $d\ge E/J$ the logarithm in the error is $O(h)$ by the lower bound on $s$. In particular $d\ln(\mathrm e n/d)+J=O(Eh/J)$ by monotonicity.

The [zonotope and Vandermonde estimate (7)](../2026-12-23/doubling-near-the-smallest-ordinary-binary-count.md#comparing-consecutive-lengths) at width $n$ gives $`2X_n\le dJ+O(d\ln(\mathrm e n/d))`$. Realize this unit at each of the three lengths in $D$, counted with repetitions. They add to $n+O(1)$. Preservation bounds each excess by $`X_n+O(d)`$, so

~~~math
      D\le nH+3X_n+O(d+1)
             \le S_n+dJ+O(d\ln(\mathrm e n/d)+1).
~~~

Together with (7) this proves the two lower comparisons. Moreover, if $`\ln T(n)\le M(n)+O(B_nJ)`$ the same argument gives $`d=O(B_n)`$ and

~~~math
                     D\le\ln T(n)+o(B_nJ).                            \tag{8}
~~~

Finally suppose $`s\sim cL_n`$ for a fixed finite $c\ge9/4$. Return to the winner at $v$. The degree bound preceding (5) gives $`d=O(B_n)`$ and $dH^{-1/3}\ln(1/H)\ll X=o(vH)$. Since $`H\sim cL_n`$, the [fourth-root estimate (2)](../2026-12-21/the-second-term-in-the-fourth-root-bound.md) gives $2X\ge((9/(4c))^{1/3}-o(1))dJ$. Thus (1) gives

~~~math
       -o(B_nJ)\le\ln T(n)-3M(v)
         \le \big(1-(9/(4c))^{1/3}\big)dJ+o(B_nJ).
~~~

This proves (2) at $c=9/4$.

## Skipping one index when necessary

Suppose the left side of (4) is strictly less than its right side. Choose constants $`0<c<c_b`$ and $`0<K<3c\lambda_b\ln b`$ so that $`\ln T(n)-M(n)\le K B_n J`$ at every sufficiently late record. Write $`s_i=s(b^i)`$ and $`a_j=h^3/J^4`$. For $b=3$, equation (8) gives $`s_{j-1}-s_j\le(K+o(1))a_j`$. For $b=2$ the weighted comparison in (8) gives

~~~math
           \tfrac12(s_{j-1}+s_{j-2})-s_j\le (K+o(1))a_j .
~~~

Choose $`K/\lambda_b<P<3c\ln b`$. In either case at least one allowed step $r$ satisfies

~~~math
                s_{j-r}-s_j\le P r a_j,\qquad
                r\in\{1\}\ (b=3),\quad r\in\{1,2\}\ (b=2).             \tag{9}
~~~

Such a step gives $`(j-r)^3 s_{j-r}<j^3 s_j`$, since $`s_j\ge c L_n`$ eventually. It reaches another record unless $r=2$ and $`(j-1)^3s_{j-1}<(j-2)^3s_{j-2}`$. In that case $j-1$ is a record and

~~~math
     s_{j-1}<
         \left(\frac{j-2}{j-1}\right)^3(s_j+2Pa_j)
          \le s_j+(2P-3c\ln b+o(1))a_j\lt s_j+Pa_j .
~~~

Thus we can always reach a record with (9).

Start at arbitrarily late records and descend until first reaching an index at most $`j_0`$ for a large fixed $`j_0`$. The final index is $`j_0`$ or $`j_0-1`$. Since $`a_j`$ decreases eventually, the sum of $`r a_j`$ along this chain is bounded by $`\sum_{i\ge j_0}a_i`$. As $`s_j\to0`$, one of those two final indices has rate at most

~~~math
           P\sum_{i\ge j_0}a_i
                  \sim \frac{P}{3\ln b}\,L_{b^{j_0}} .
~~~

This contradicts the lower bound with $c$ for all large $`j_0`$. This proves (4) and hence the sufficiency of (3). Neither (3) nor the requested uniform exponential growth follows from the comparisons proved here.

## An ordinary digit test at the same precision

One may choose between two constructions independently at every index. Let

~~~math
     U(n)=\min_{p,x}
         \left|\left\{\sum_{i=0}^{n-1}a_i x^i:
                       a_i\in\{0,\ldots,n\}\right\}\right|,
             \qquad V(n)=\min(U(n),T(n)).
~~~

In (3) it suffices to put $V(n)$ in place of $`T_j`$. Formula (4) still holds with $V(n)$ in place of $T(n)$. For $`s\sim c L_n`$ with $`9/4\le c<\infty`$ we have

~~~math
                \ln U(n)=\ln T(n)+o(B_nJ).
~~~

In particular (2) holds also for $U(n)$.

Here are the details. Whenever either minimum has logarithm at most $M(n)+O(E)$, any winner for that minimum has $`S_n\le M(n)+O(E)`$ by inclusion or the path bound. Apply (5) at $q=1$. The check after (6) applies to this winner as well, with $`S'_n-nH=O(E)`$. Thus, at this **same input**, the [digit count (4) and the affine estimate (2)](the-affine-minimum-at-logarithmic-precision.md#the-uniform-estimate) give

~~~math
 \begin{aligned}
    \ln |n A_n(x)|&=S_n(x)+dJ+O(R),
    \\ \ln F_n(p,x)&=S_n(x)+dJ+O(R+d\ln(\mathrm e n/d)+J),
 \end{aligned}
~~~

where $`n A_n(x)`$ means the sum of $n$ copies of the binary set. Indeed $nH+2dJ=o(n)$, and $`R\ll d+X_n s^{2/3}=o(E)`$ by (5). Either winning condition forces $d=O(E/J)$, as in (7), so the two logs differ by $o(E)$ at the winner. Using the winner of the smaller minimum gives $`|\ln U(n)-\ln T(n)|=o(E)`$. For $`s\sim cL_n`$, (1) and $`d=O(B_n)`$ there ensure the required hypothesis for $T(n)$ and $`E\asymp B_nJ`$.

For (4) we need a smaller error when $`E/(B_nJ)`$ grows. Suppose $`\ln V(n)\le M(n)+K B_nJ`$ at all sufficiently late records as in the proof by descent. If $T(n)$ wins, (8) applies directly. When $U(n)$ wins, use $`X_n\ll dJ`$ and $R=o(dJ)$ from the same uniform estimate. Then $`d=O(B_n)`$, so $`R=o(B_nJ)`$ and $`\ln T(n)\le \ln U(n)+o(B_nJ)`$ by testing the affine set at this input. Thus (8) holds with $V(n)$ at every such record, and the same descent gives (4) and the asserted test.
