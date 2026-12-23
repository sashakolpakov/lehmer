# Covering the prime cycle on a periodic set of positions

## Exact coverage after the entropy transition

Use the retained primes of the [Abel theorem](abel-means-and-one-step-gains-of-periodic-subset-sums.md#a-transition-at-the-size-of-the-prime-cycle) under failure of uniform exponential growth. In particular $N=m\lceil\ln m\rceil$, $p$ has $N$ bits, $x$ has order at least $N$, $`A_l`$ consists of the ordinary binary subset sums in the first $l$ positions, $`S_l=\ln|A_l|`$, and $`\eta=S_N/N\to0`$. Put $P=\ln p$. Fix $C\ge1$ and, with the absolute $\beta$ there, take

~~~math
    \eta^{\beta/2} m\le l\le m,\qquad l\le h\le Cm,\qquad
    R=\min(S_l,h\eta),\qquad T=P/R .
~~~

Use the positions $`I_k`$ and the resulting binary set $`B_k`$ given by

~~~math
     I_k=\{ih+j:0\le i\lt k,\ 0\le j\lt l\},\qquad
     B_k=\sum_{i=0}^{k-1} x^{ih} A_l .
~~~

As usual $`qB_k`$ is the sum of $q$ copies, equivalently all readings on $`I_k`$ with digits from $0$ through $q$. Write $`\|y/p\|`$ for the distance to an integer, using any representative of the residue $y$.

**Theorem.** For every fixed $\epsilon>0$, at all sufficiently large selected widths and **all** $k\ge(1+\epsilon)T$,

~~~math
                  \boxed{(4kl)B_k=\mathbb F_p.}                       \tag{1}
~~~

In fact the first $k$ for which $`(4kl)B_k`$ covers is at most $(1+o(1))T$, and the same holds with $\lceil ckl\rceil$ copies for **any fixed** $c>0$. In particular for the box of frequencies

~~~math
       \mathcal B_k(\rho)=\{\xi\in\mathbb F_p:
                     \|\xi x^i/p\|\le\rho\quad(i\in I_k)\}
~~~

we have

~~~math
       \boxed{\mathcal B_k(1/(16(kl)^2))=\{0\}
                      \qquad(k\ge(1+\epsilon)T).}                     \tag{2}
~~~

There is also a sharp converse in the range $`h\eta\le S_l`$. For $1\le k\le 2T$, uniformly for positive integer $q\le m^A$ and $m^{-A}\le\rho\le1/(16(kl)^2)$ with any fixed $A$,

~~~math
 \boxed{\begin{aligned}
        \ln|q B_k| &= \min(kh\eta,P)+o(P),
        \\ \ln|\mathcal B_k(\rho)|&=(P-kh\eta)_++o(P).
 \end{aligned}}                                                        \tag{3}
~~~

Thus both the first coverage with $\lceil ckl\rceil$ copies and the disappearance of the last nonzero frequency at the radius of (2) occur at $(1+o(1))T$ in this range. In fact [a smaller alphabet](#smaller-digits-from-fair-bits) of order at most $\sqrt{kl\ln(2kl)}$ suffices in (1). The [determinant bound (5)](a-determinant-bound-for-two-binary-sums-at-every-frequency.md#a-consequence-for-binary-coverage) gives binary coverage on a longer sequence of blocks. Exact coverage by the binary set at $(1+\epsilon)T$ remains open.

## A product of two sets of positions

Here is an elementary form of the [sum of products argument](../2026-12-15/the-product-degree-for-eight-sums-of-products-of-ordinary-endpoints.md). If $`U,V\subseteq\mathbb F_p`$ and $`|U||V|>p`$, then the whole field is contained in

~~~math
                (V-V)(U+U)+(U-U)(V+V),                                \tag{4}
~~~

where juxtaposition means all pairwise products. Indeed the average number of ordered collisions of $(u,v)\mapsto u+t v$ over $`t\in\mathbb F_p`$ is

~~~math
                |U||V|+|U|^2|V|(|V|-1)/p
                     < 2|U|^2|V|^2/p .
~~~

At some $t$ we have $`|U+tV|>p/2`$ by Cauchy–Schwarz. This set added to itself covers. At the same $t$ there is a collision with distinct $v$ coordinates by pigeonhole, so $t=(u-u')/(v'-v)$. Multiply the cover by $v'-v$ to get (4).

If $U,V$ are binary sums on sets of positions $J,K$ with $J+K\subseteq I$, write $D$ for the maximum number of pairs representing any one position in $J+K$. Both products in (4) use integer coefficients of absolute value at most $2D$ at every position. More precisely one product has at most $2D$ in each sign, and adding the two gives absolute value at most $4D$. A sharper bound follows by choosing fixed witnesses $u,u',v,v'$ for $t$. At an input pair of positions write $a,b$ for the differences of their two fixed bits and $s,t'$ for the respective sums of the two varying bits. The coefficient is $bs+at'$ with $`|a|,|b|\le1`$ and $0\le s,t'\le2$. Its range for fixed $a,b$ lies in an integer interval of length at most four, irrespective of signs. Thus at every position all coefficients used in the cover lie in some fixed integer interval of length at most $4D$. Translating each interval to start at zero proves that digits from zero through $4D$ on $I$ suffice.

## Splitting both the number and the length of the blocks

It suffices to prove (1) for $k=\lceil(1+\epsilon)T\rceil$ with $`0<\epsilon<1`$. The bound then persists by inclusion. Choose a constant $`0<\delta<\epsilon/8`$ and put

~~~math
 \begin{aligned}
      l_2&=\lfloor\delta l\rfloor, & l_1&=l-l_2,
      \\ k_1&=\lceil(1+\epsilon/2)T\rceil, & k_2&=k-k_1.
 \end{aligned}
~~~

Take $U,V$ on $`k_1,k_2`$ blocks of lengths $`l_1,l_2`$ respectively, with the **same spacing** $h$. The sums of their positions lie in $`I_k`$. There are at most $`k_2l_2`$ pairs giving any one position.

The entropy estimate at a single block gives, for $i=1,2$,

~~~math
                S_{l_i}\ge (l_i/l)(1-o(1))S_l.
~~~

Indeed use concavity of fair bit entropy in length, as in [the endpoint information identity (4)](a-strict-abel-inequality-for-the-information-between-two-bits.md#the-information-identity-and-the-elementary-bounds), and the fair collision comparison in [the short-block estimates (4)](periodic-subset-sums-of-short-blocks-at-every-spacing.md#parameters-and-short-lengths). Its error is $`o(S_l)`$ by the rate lower bound in [the Abel proof (4)](abel-means-and-one-step-gains-of-periodic-subset-sums.md#retaining-the-short-block-estimate-indefinitely-before-reduction). Consequently $`R_i=\min(S_{l_i},h\eta)\ge (l_i/l)(1-o(1))R`$.

Both $`l_i`$ are at least $\eta^\beta m$ eventually. Hence the uniform transition theorem applies, giving

~~~math
          \ln |U|=(1-o(1))P,\qquad
          \ln |V|\ge(\epsilon\delta/2-o(1))P ,
~~~

since $(1+\epsilon/2)(1-\delta)>1$. Therefore $`|U||V|>p`$. The product argument gives exact coverage with $`4k_2l_2`$ copies. Taking $\delta$ sufficiently small in terms of $c$ also proves the claim for $\lceil ckl\rceil$. For (2) a frequency in the box maps every element of $`(4kl)B_k`$ to a phase within $4(kl)^2\rho\le1/4$ turns of zero. A nonzero frequency cannot do that on the full field for $p>2$.

## The range in which the two thresholds coincide

Suppose $`h\eta\le S_l`$. The transition theorem already gives the lower bound for $`\ln|qB_k|`$ in (3). For the upper bound use the embedding estimate at the selected unit of degree $d$ and log measure $H$ before reduction. The digit set is contained in the full digit box over $kh$ positions, so

~~~math
           \ln|qB_k|\le khH+d\ln(6qkh)\le kh\eta+o(P).
~~~

Indeed $T=o(m)$, $H\le\eta$ and $d\ln m=o(P)$ by the [block selection](the-overlap-and-every-other-block-in-one-prime-cycle.md#selecting-a-degree-and-a-length). This proves the first line.

For the upper frequency bound sum the squared moduli of the Fourier sums of the **distinct** elements of $`B_k`$ over all frequencies. By orthogonality the result is $`p|B_k|`$. At every frequency in the box the real part of the sum is at least $`|B_k|/2`$ because $kl\rho\le1/16$. Thus $`|\mathcal B_k(\rho)|\le4p/|B_k|`$.

For the lower bound take $q=\lceil P/\rho^2\rceil$ independent copies of the fair binary sum on $`I_k`$. The collision probability of their sum is at least $`1/|qB_k|`$. Its expression by Fourier inversion is

~~~math
             \frac1p\sum_{\xi\in\mathbb F_p}
                \prod_{i\in I_k}\cos^{2q}(\pi\xi x^i/p).
~~~

Outside the box this product is at most $e^{-4q\rho^2}\le p^{-4}$, since $\sin(\pi t)\ge2t$ on $[0,1/2]$. It follows that $`|\mathcal B_k(\rho)|\ge p/|qB_k|-p^{-3}`$. The chosen $q$ is bounded by a fixed power of $m$, so the first line applies with an enlarged exponent. This proves (3). At the radius of (2) one may take $A=6$ since $k\le2T=o(m)$ and $l\le m$. The lower bounds before the transition prove the two asserted locations.

## Smaller digits from fair bits

We show that for $k\ge(1+\epsilon)T$ and all sufficiently large selected inputs,

~~~math
         \lceil 20\sqrt{kl\ln(2kl)}\rceil B_k=\mathbb F_p .             \tag{5}
~~~

As before we may take $k=\lceil(1+\epsilon)T\rceil$, $`0<\epsilon<1`$. Use the split above with $\delta=\epsilon/16$ and let $X,Y$ be independent fair binary sums on $J,K$, the positions used for $U,V$. For their negative log collision probabilities the transition theorem gives $D(X)=P-o(P)$, $D(Y)\ge cP$ for some $`0<c<1`$ depending on $\epsilon$. For a uniform scalar $`t\in\mathbb F_p`$ the average collision probability of $X+tY$ is at most

~~~math
                      1/p+\exp(-D(X)-D(Y)).
~~~

Indeed a pair with unequal $Y$ values collides at just one scalar. The collision probability at every scalar is at least $1/p$. Hence at most $p^{1-c/2+o(1)}$ scalars have collision probability exceeding $(1+p^{-c/2})/p$.

Take independent copies $`X_0,X_1,Y_0,Y_1`$. With probability $1-o(1)$ their ratio $`t=(X_0-X_1)/(Y_0-Y_1)`$ is defined and avoids every exceptional scalar. The denominator vanishes with probability $e^{-D(Y)}$. Given the nonzero denominator, the numerator has largest atom at most $e^{-D(X)}$ by Cauchy–Schwarz. Fix such a good choice including the witnessing bit strings. For fresh $X,Y$ the variable

~~~math
                     (Y_0-Y_1)X+(X_0-X_1)Y
~~~

has collision probability at most $(1+p^{-c/2})/p$.

Expand the two products on $`I_k`$. At any one position its integer coefficient is a sum of at most $2D$ independent variables, each a fixed signed bit or zero, where $D\le kl$ is the maximum number of pairs representing any one position. Indeed within the pairs giving this position each index from either list occurs only once. The product bound $\cosh t\le e^{t^2/2}$ gives probability at most $2\exp(-u^2/D)$ of a deviation by more than $u$ from its mean. With $u=2\sqrt{D\ln(2kl)}$ all coefficients are within this distance of their respective means with probability $1-o(1)$ by a union bound. Cauchy–Schwarz and the collision probability bound give more than $p/2$ distinct values on this event. Adding that set to itself covers the field, and each coefficient of a sum lies in a fixed interval of length at most $4u$. Translate the integer intervals to start at zero to obtain (5).
