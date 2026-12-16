# Which support exchanges and cyclic cuts can both return?

Let $p$ be prime and let $x\in\mathbb F_p^\times$ have order at least $n=\lceil\log_2p\rceil$. Write $Y_n$ for the number of distinct ordinary subset sums of $1,x,\ldots,x^{n-1}$ and $g=\ln(Y_n)/n$. Call a support $S\subset[0,n)$ admissible if some assignment of signs to its sites gives zero at $x$. All the conclusions also hold when admissibility requires exactly half of each sign. The two assignments witnessing a pair of admissible supports can be chosen independently.

An **exchange lag** is $|i-j|$ when moving a single site from $i$ to $j$ changes one admissible support into another. Take the gcd $G$ of all the exchange lags when at least one exists. Different exchanges may involve unrelated supports. A second test uses a dyadic length $m\le n$. Rotate a single mask on $[0,m)$ by one site at a time, sending $m-1$ to zero. Count a cut whenever the rotated support is admissible and its last site is occupied.

* At all but $X^{2/(55\ln2)+o(1)}$ primes in $[X,2X)$, **coprime exchange lags imply $Y_n>e^{n/55}$**. At these same primes an occupied cut followed immediately by another admissible rotation also implies $Y_n>e^{n/55}$. This holds simultaneously for every multiplier, support and dyadic length under the stated order condition. In particular the joint return probability conditional on an occupied wraparound site is exactly zero throughout $g\le1/55$ on these primes. [Earlier mean and conditional probability estimates](two-balanced-returns-on-a-support-and-its-cyclic-shift.md)
* At **every prime**, the coprime-lag certificate gives the same $e^{n/55}$ bound if each witnessing exchange admits two returning signings that disagree on at most $50{,}000$ of their common sites. There is no bound on the distance of the exchange or on either support's cardinality.
* With arbitrary sign disagreements, either of these two certificates at any sequence of eligible primes tending to infinity gives
~~~math
        \liminf_{p\to\infty} g\,\frac{\ln n}{\ln\ln n}\ \ge\ \ln2 .
                                                                    \tag{1}
~~~
* Among the same nonexceptional primes, if a mask has at least $\eta m$ counted cuts, or there are at least $\eta n$ distinct exchange lags, then $g$ has a positive lower bound depending only on $\eta>0$ for sufficiently large $p$. More precisely, as $g\to0$ any two counted cuts are at circular distance at least $(1-o(1))d$ in either direction, where $d\to\infty$ is the degree of the algebraic source below. All exchange lags are multiples of an integer at least $d\ln2/(2H)$, where $H\to0$ is the logarithmic Mahler measure of that same source.

These criteria concern the actual signable supports at the original prime. Establishing one of the criteria or a comparable growth bound at every remaining multiplier is open.

## Exact transfer for all supports at a slow multiplier

If $g\le1/55$, there is a monic irreducible polynomial $P$ of a nontorsion algebraic unit $\alpha$ with $P(x)=0\bmod p$, $d=\deg P\le(\ln p)/12$, and $H=\ln M(P)<0.019$. Along $g\to0$ the varying-scale inverse theorem provides such a source satisfying
~~~math
   H+\frac dn\big(\ln(1/g)-\ln\ln(1/g)-O(1)\big)\le g+O(g^3).       \tag{2}
~~~
Here $H\to0$ implies $d\to\infty$ because there are only finitely many bounded-degree monic polynomials of bounded measure. [Fixed-scale theorem](../2026-12-15/when-three-points-on-a-line-force-exponential-cyclic-subset-growth.md#how-far-a-sparse-modular-equality-lifts) · [Varying-scale theorem](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md#the-simultaneous-cost-of-the-degree-and-measure)

Fix $0<\delta<1/2$ and a constant $C\ge1$. Outside $X^{2\delta+o(1)}$ primes in $[X,2X)$, every marked source of degree $O(\ln X)$ and $H\le1$ has exactly the same binary equality partition as $x$ through width $n$ whenever $Y_n\le C(2X)^\delta$. Indeed, at each source stop at the first width through $\lceil\log_2(2X)\rceil$ at which the native support exceeds $C(2X)^\delta$, or take the full width if there is no crossing. Doubling at one step costs at most a factor two. Choose one word for each distinct endpoint at the stopped width, at most $2C(2X)^\delta$ representatives. Every pair difference has nonzero integer norm with logarithm at most $O(\ln X\ln\ln X)$ by the conjugate product bound. Removing its dyadic prime divisors costs $O(\ln\ln X)$ primes. There are $X^{o(1)}$ source polynomials by the bounded-measure census. Away from all the removed primes the representatives stay distinct, hence all binary partitions agree at this width and every earlier width by zero padding. A native crossing through $n$ would force the modular count above the threshold. This proves the assertion. In particular **every signed return of width $n$ vanishes at $\alpha$**, since its positive and negative sites give two binary words. For all $g\le1/55$ one can use $\delta=1/(55\ln2)$ and $C=e^{1/55}$. [Endpoint sieve](../2026-12-15/one-distant-power-in-the-original-binary-subset-sums.md#the-endpoint-sieve) · [Bounded-measure polynomial census](../2026-12-11/counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md)

There is an all-prime version along any sequence satisfying
~~~math
             g\le(\ln2-\epsilon)\frac{\ln\ln n}{\ln n}                  \tag{3}
~~~
for fixed $0<\epsilon<\ln2$. In (2) the parenthesis is at least $(1-o(1))\ln\ln n$ uniformly over (3). Hence $d\le(\ln2-\epsilon+o(1))n/\ln n$ and $H=o(1)$. For a signed word $W$ of degree below $n$ and coefficient one-norm at most $n$, its nonzero resultant with $P$ has logarithm at most $d\ln n+nH<\ln p$ for large $p$. Every modular signed return must therefore vanish at $\alpha$. This proves full transfer at these individual primes as well.

## Exchanges determine a common period

Write $\bar P$ for the polynomial over $\mathbb F_2$ obtained by reducing all coefficients of $P$. A word supported on $S$ has reduction $A_S(T)=\sum_{i\in S}T^i$ for every signing. Under exact transfer, $\bar P$ divides $A_S$ whenever $S$ is admissible. If $S'$ is obtained by exchanging two sites, $A_S+A_{S'}$ is a binomial. Since $\bar P(0)=1$, an admissible exchange of lag $h$ forces $\bar P\mid T^h-1$. Thus the multiplicative order of $T$ in $(\mathbb F_2[T]/\bar P)^\times$ divides every exchange lag. This includes the full multiplicities of any repeated factors. In particular $\bar P\mid T^G-1$. If $G=1$, then $d\le1$, impossible for a nontorsion algebraic unit whose complex minimal polynomial is monic linear.

For the integral companion matrix $A$ of $P$, the divisibility by $\bar P$ gives $A^G\equiv I\bmod2$, hence $A^{2G}\equiv I\bmod4$. Its nontorsion eigenvalues give
~~~math
          4^d\le |\det(A^{2G}-I)|\le2^d e^{2GH},
          \qquad G\ge \frac{d\ln2}{2H}.
~~~
The same inequality holds for the multiplicative order itself. At least $\eta n$ distinct exchange lags between $1$ and $n-1$ force $G<1/\eta$. Along $g\to0$ this contradicts the displayed estimate.

For the all-prime bounded-disagreement version, let $W,V$ be signings witnessing an exchange and set $F=W-V$. Its two single sites have coefficients of magnitude one, and only disagreements on common sites contribute further coefficients, of magnitude two. With $B\le50{,}000$ disagreements this gives $\|F\|_1\le2+2B$. If $g\le1/55$, use its fixed-scale source. A nonzero resultant at this modular return would have logarithm at most
~~~math
 d\ln(2+2B)+nH<\big(11.52/12+0.019/0.68\big)\ln p<\ln p.
~~~
We used $n\ge256$ and $\ln p>0.68n$ at a slow mark. Therefore $P\mid F$ for each witness, proving that the gcd of their lags cannot be one. This part needs neither full transfer nor a bound on the number of exchanges. For arbitrary disagreements, (3) restores full transfer at every sufficiently large prime, giving (1) for the coprime-lag certificate.

## What can cross between two admissible rotations

For dyadic $m\le n$, write $R$ for cyclic rotation and let $A_S$ again denote the unsigned mask polynomial. For $1\le j\le m$ define $B_j$ by reading the last $j$ sites in order as a binary polynomial of degree below $j$. The exact polynomial identity
~~~math
             T^j A_S-A_{R^j S}=(T^m-1)B_j
~~~
holds over the integers. Thus if both masks admit a return under full transfer, then over $\mathbb F_2$
~~~math
       D\mid B_j,\qquad
       D=\bar P/(T-1)^v,\qquad v=\operatorname{ord}_{T-1}(\bar P).
                                                                    \tag{4}
~~~
Indeed $T^m-1=(T-1)^m$, so cancellation gives (4), even if $m<v$. A nonempty crossed interval must have $j\ge d-v+1$. If $v=d$, take the least power of two $q\ge d$. Then $\bar P\mid T^q-1$ and the preceding matrix argument gives $H\ge d\ln2/(2q)>\ln2/4$, contradicting $H<0.019$. Thus a one-site occupied crossing is impossible. Together with (3) this proves (1) for the occupied-cut certificate.

Quantitatively, for a family of sources with $H\to0$,
~~~math
                     \frac vd=O\big(H\ln(2/H)\big).                     \tag{5}
~~~
For $v\ge1$ choose a power of two $v/2<q\le v$ and write $u=d/q\ge1$. The short-period Vandermonde estimate at this $q$ and any integer $J\ge2$ gives
~~~math
 q\frac{J(J^2-1)}6 H\ge
       q\frac{J(J-1)}2\ln2-\frac{dJ}2\ln J .
~~~
Take $J=\lceil64u\ln(2u)\rceil$, so $u\ln J\le(J-1)\ln2/2$. For instance $\ln(66u\ln(2u))\le 8\ln(2u)$ for $u\ge1$ by differentiation. Hence $H\ge3\ln2/[2(J+1)]\gg1/[u\ln(2u)]$. With $z=v/d$ this gives $z\ll H\ln(4/z)$. If $z\le H$ the assertion is immediate, and otherwise one may replace $z$ inside the logarithm by $H$. This proves (5), including $v=0$. [Short-period Vandermonde estimate](../2026-12-14/selection-from-the-boolean-degree-and-reflection-of-a-coefficient-mask.md#a-stride-chosen-from-the-multiplicity)

Start at a counted cut. Every positive number of forward steps crosses at least the starting mask's occupied last site. Hence every gap to the next counted cut, including the last gap around the circle, has length at least $d-v+1$ by (4). There are at most $\lfloor m/(d-v+1)\rfloor$ counted cuts on any one mask. As $g\to0$, (2) and (5) give $d-v\sim d\to\infty$. This rules out any fixed positive density of counted cuts and proves the stated sufficient condition.
