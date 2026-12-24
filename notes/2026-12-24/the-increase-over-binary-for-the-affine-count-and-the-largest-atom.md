# The increase over binary for the affine count and the largest atom

## A uniform comparison

Let $p$ be any prime, $x\ne0$ in its prime field, and $n$ a large integer. Write $`A_v=\sum_{i=0}^{v-1}\{0,x^i\}`$, and $`qA_v`$ for addition of $q$ copies. Put

~~~math
  S=\ln|A_n|,\qquad U=\ln|nA_n|,\qquad
  R=-\ln\max_z\Pr\left(\sum_{i=0}^{n-1}a_i x^i=z\right)
~~~

for independent uniform $`a_i`$ in $`\{0,\ldots,n\}`$. Let $F$ be the log minimum size of a nonempty set $D$ with $`|xD\setminus D|, |(xD+1)\setminus D|\le |D|/n`$.

**Theorem.** For every fixed $C\ge1$, with $J=\ln n$ and $h=\ln J$,

~~~math
 \boxed{\displaystyle
   |F-U|+(U-R)\ll_C \frac hJ(U-S)+\frac n{J^C}.}                \tag{1}
~~~

There is no order or small growth hypothesis. When $U-S\ge n/J^B$ for fixed $B>0$, all three increases over $S$ agree to relative error $`O_B(h/J)`$ by taking $C=B+2$. In particular the [sufficient increase at a binary winner](the-affine-and-digit-counts-at-every-slow-multiplier.md#a-test-at-a-binary-winner) can be tested by bounding a single largest fiber of the larger alphabet. The needed positive lower bound on the increase remains open.

## Short independent blocks inside an almost invariant set

Set

~~~math
 \rho=J^{-C-2},\qquad k=\lfloor(1-\rho)n\rfloor,\qquad
 b=\lceil J^{C+2}\rceil,\qquad q=\lfloor n/J^{3C+9}\rfloor .
~~~

Split the first $k$ positions into consecutive blocks of length $b$, allowing a shorter last block. Let $`V_i`$ be the reading on block $i$ in its original positions, with arbitrary integer digits in $[-q,q]$. If the blocks are independent, their sum has entropy in nats satisfying

~~~math
             H\left(\sum_i V_i\right)\le F+O_C(n/J^C).            \tag{2}
~~~

Indeed take a minimizing $D$ and independently choose $W$ uniformly on $`\bigcap_{j=0}^k x^j D`$. This intersection has size at least $`\rho|D|`$ by summing losses between consecutive sets. Each step $y\mapsto xy+a$ loses at most $`(1+2q)|D|/n`$ starts from $D$, since the one-sided difference of $xD+1$ from $xD$ has size at most $`2|D|/n`$.

For a block on $[u,u+l)$ start from $x^{-u-l} W$ and apply its $l$ steps in descending order of the digits' positions. For every fixed word the probability of leaving $D$ is at most $\delta=(1+2q)b/(\rho n)$ by injectivity. Hence $`W+V_i`$ lies in $x^uD$ except with probability at most $\delta$. Its total support has size at most $`|D|(2q+1)^b`$. Splitting on membership in $x^uD$ gives

~~~math
  H(W+V_i)-H(W)\le\ln(2/\rho)+\delta b\ln(2q+1).
~~~

The entropy gain of adding $`V_i`$ to $W$ equals $`I(V_i;W+V_i)`$. Adding the previous independent blocks to the channel output can only decrease this mutual information. Thus the gains sum to an upper bound for $`H(W+\sum_i V_i)-H(W)`$. This proves (2) since there are $\lceil k/b\rceil$ blocks, $\delta b\ln(2q+1)=O(1)$, and independent addition of $W$ cannot decrease entropy.

## A common lower bound

For $v\ge1$ put $`\Lambda_v=\{z\in\mathbb Z^v:\sum_{i<v} z_i x^i=0\bmod p\}`$. Use Euclidean covolume in the span and $\det 0=1$. Set

~~~math
 \sigma=q/J,\qquad t=100(J+2),\qquad a=\ln(\sigma/t),\qquad
 B_v=\min_{M\subseteq\Lambda_v}
       \{\ln\det M+a(v-\mathop{\mathrm{rank}} M)\},\quad B_0=0.
~~~

Here $`a=J-O_C(h)`$ is positive. We show

~~~math
                  \min(F,R)\ge B_n-O_C(n/J^C).                    \tag{3}
~~~

Use independent integer digits of mass proportional to $\exp(-\pi j^2/\sigma^2)$, conditioned to $`|j|\le q`$. In $v\le n$ positions their largest reading probability is $`O(e^{-B_v})`$. To see this, write $`\rho_s(L)=\sum_{z\in L}\exp(-\pi\|z\|^2/s^2)`$. Unconditioned, any coset has probability at most $`\rho_\sigma(\Lambda_v)/\sigma^v`$ by Poisson summation. Truncation costs a factor $1+o(1)$ by a Gaussian tail bound and $q/\sigma=J$.

Take an optimizer $M$ with codimension $r$, primitive inside $`\Lambda_v`$ by optimality. Write $`\pi_M`$ for projection off its span. Both $e^a M^\vee$ and $`e^{-a}\pi_M\Lambda_v`$ have all sublattice determinants at least one, using the dual inside the span. Indeed a primitive rank-$`j`$ dual sublattice corresponds to an orthogonal quotient of $M$ of reciprocal covolume. Testing its kernel bounds the quotient covolume by $e^{aj}$. In the projection, lift any rank-$`j`$ sublattice and include $M$ to bound its projected covolume below by $e^{aj}$.

By [Regev and Stephens-Davidowitz, Theorem 1.3](https://arxiv.org/pdf/1611.05979#page=3), the Gaussian sums on these scaled lattices at parameters $1/t$ and $t$ are at most $2$ and $2t^r$ respectively, including trivial dimensions. Sum along translates of $M$, use the centered maximum, and apply Poisson summation in its span to get

~~~math
 \rho_\sigma(\Lambda_v)
 \le\frac{\sigma^{v-r}}{\det M}
       \rho_{1/t}(e^a M^\vee)\rho_t(e^{-a}\pi_M\Lambda_v)
 \le 4\sigma^v e^{-B_v}.
~~~

With $v=k$, (2) now gives $`F\ge B_k-O_C(n/J^C)`$. The costs are concave in the width. Indeed apply determinant submodularity to the two translates of an optimizer in one extra position. Their intersection fits on the middle positions since $x$ is invertible, their sum fits the larger width, and the changes in codimension cancel. Thus $`B_k\ge (k/n)B_n`$ and $`B_n\le na`$, proving the bound for $F$.

For $R$, take any fiber $E$ of the uniform box $`\{0,\ldots,n\}^n`$ and add the truncated random word $Z$ in coefficient space. At any fixed integer vector $w$, the event $w-Z\in E$ forces one specified reading for $Z$. Hence

~~~math
   |E|=\sum_{w\in[-q,n+q]^n\cap\mathbb Z^n}\Pr(w-Z\in E)
          \ll (n+1+2q)^n e^{-B_n}.
~~~

Divide by $(n+1)^n$ and use $n\ln(1+2q/(n+1))\le 2q$ to finish (3).

## Paying for the extra digits out of the increase

For any optimizer at $v$ with codimension $r$ and any positive integer $m$ one has

~~~math
  \ln|mA_v|
   \le B_v+r(\ln(m+1)-a)+\tfrac12\ln\binom vr.                       \tag{4}
~~~

In fact the log count is the log volume of the image of $[0,m+1)^v$ modulo $`\Lambda_v`$, measured in ordinary volume on a fundamental domain. The integer unit cells coincide or are disjoint there up to null sets. Projection off $M$ bounds this volume above by the projected box volume times $\det M$, by integrating over the fibers in the torus. The projected unit cube has volume at most $\sqrt{\binom vr}$ by the sum of absolute minors and Cauchy–Binet on an orthonormal row matrix. This gives (4), including $r=0$.

Take $l=\lceil(1+\rho)n\rceil$ and $Q=\lceil 2n/\rho\rceil$. For $v=n,l$ one has $`B_v\le B_n+O_C(n/J^C)`$ by concavity. Apply (4) at $m=1$. Since $`\ln |A_v|\ge S`$, for the codimension at either width,

~~~math
   rJ\ll_C U-S+n/J^C.                                                \tag{5}
~~~

Indeed for $`r<n/J^{C+2}`$ this is immediate. Otherwise $`\ln\binom vr\le r\ln(\mathrm e v/r)=O_C(rh)`$, so $`S\le B_v-rJ/2`$ for large $n$. Use (3) and $R\le U$.

Apply (4) with $(v,m)=(n,n)$ and $(l,2Q)$. The price difference in each case is $`O_C(h)`$. For the small ranks discarded in (5) even the bound $O(rJ)$ for the log binomial coefficient suffices. Hence

~~~math
  \max(U,\ln|2Q A_l|)
        \le B_n+O_C\left((U-S)h/J+n/J^C\right).
~~~

Finally $`\ln(|2Q A_l|/|Q A_l|)\le l\ln2`$ by splitting every digit into one through $Q$ and an element of $`\{0,Q\}`$. Thus $1+l(\ln2)/Q\le(l+1)/n$ for large $n$. The [symmetric affine level construction](../2026-12-23/symmetric-affine-levels-and-the-degree-at-retained-lengths.md#the-finite-construction) gives $`F\le\ln(l+1)+\ln|2Q A_l|`$. Combining this with (3) proves (1).

## A test using the largest fiber

For clarity take $n=2^j$ and let $`s_j`$ be the least $S/n$ over $n$-bit primes and multipliers of order at least $n$. Retain $j$ when $`i^3s_i\ge j^3s_j`$ for $`j<i\le2j`$. At a binary winner put $`s=s_j`$, $L=\ln(1/s)$. For uniform exponential growth it suffices that for some absolute $c>0$, at each sufficiently late retained index with sufficiently small $s$, **one** binary winner have every fiber $E$ of the larger box satisfy

~~~math
        |E|\le (n+1)^n\exp\left(-S-cS s^{1/3}/\sqrt L\right).        \tag{6}
~~~

Indeed (6) gives $U-S\ge cSs^{1/3}/\sqrt L$ because $U\ge R$. Under failure there would be arbitrarily late retained indices with $s\to0$ and $U-S\ll Ss^{1/3}/L$ at every winner, by the [bound at binary winners](the-affine-and-digit-counts-at-every-slow-multiplier.md#a-test-at-a-binary-winner). This contradicts (6) for every fixed positive $c$. Conversely at such winners a gain of that size for either $U$ or $F$ gives (6) with $c$ halved, by (1) with $C=6$. Here we used the [degree lower bound at ordinary minima](../2026-12-23/doubling-near-the-smallest-ordinary-binary-count.md#lifting-a-choice-near-the-minimum), which gives $s\gg (h/J)^3$ along sequences with $s\to0$, so $n/J^6=o(Ss^{1/3}/\sqrt L)$. Thus at this scale the largest atom detects the same increase. The comparison does not establish (6).
