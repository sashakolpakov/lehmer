# A fixed degree cutoff for subset-sum minimizers of house at least Lehmer's number

Let $Y_n(x)$ count the distinct sums of subsets of $1,x,\ldots,x^{n-1}$ for a nontorsion algebraic unit $x$. The house of $x$ is the largest modulus of its conjugates. Let $\tau=1.176280818\ldots$ be the exterior root of the Salem polynomial $L=X^{10}+X^9-X^7-X^6-X^5-X^4-X^3+X+1$.

Minimize $Y_n$ among **all units of house at least $\tau$**, with arbitrary stable degree. Put $D=2^{24}$ and $N=2^{2^{22}}$.

* At every width $n\ge3$, every minimizing unit has ordinary degree strictly below $D$.
* At every width $n\ge N$, the unique minimizing class consists of $\tau$ up to sign, inversion and conjugacy.
* Consequently the minimum series on this class differs from $\sum_{n\ge0}Y_n(\tau)z^n$ by a polynomial of degree below $N$. In the unrestricted problem, at every $n\ge N$ every minimizing class other than the degree-ten one has **all its conjugates strictly inside $|z|<\tau$**.

The degree bound uses an exponential factor in the number of endpoints in the first $5d$ positions. The resultant with the degree-ten polynomial bounds how close a competing real conjugate can be to $\tau$. Both estimates are needed as a real conjugate approaches $\tau$ from above.

## Packing a long initial block on the real line

All the following comparison arguments apply whenever $Y_n(x)\le Y_n(\tau)$. For $n\ge262144$ the two-group Gaussian and independent-sublist comparisons then force $M(x)<1177/1000$ and $d=\deg(x)<n/18$. These particular comparisons only use $Y_n(\tau)$ as an upper bound. Smyth's nonreciprocal estimate therefore makes the minimal polynomial reciprocal. A nonreal conjugate of modulus at least $\tau$ and its complex conjugate would give $M(x)\ge\tau^2>1177/1000$. Thus a unit in our class in this range has a real conjugate of modulus $u$ with $\tau\le u<1177/1000$. Conjugacy and negation preserve the support counts, the latter by complementing the odd-position digits. Take the monic reciprocal minimal polynomial $P$ of the positive real number $u$. Equality $u=\tau$ gives the stated degree-ten class. [Width and measure comparisons](which-degrees-can-change-the-tail-of-the-minimum-subset-sum-series.md#comparing-exponential-growth-with-an-explicit-remainder) · [Smyth’s lower bound](https://doi.org/10.1112/blms/3.2.169)

For any $1<u<2$ let $A_j$ be its binary endpoints at width $j$. Consecutive endpoints have gaps at most one. Indeed the old set and its translate by $u^j$ make the next set, and $u^j\le1+(u^j-1)/(u-1)$. Each $A_j$ has diameter $(u^j-1)/(u-1)$. Write $n=l+s$ with $s\ge1$. Choose points in $A_s$ greedily starting at zero, taking each next point to exceed the previous one by more than $B=(1-u^{-l})/(u-1)$. Successive selections are at distance at most $B+1$ and the uncovered terminal length is at most $B$. Thus the number of selections exceeds $\mathrm{diam}(A_s)/(B+1)$. Their multiples by $u^l$ give disjoint translates of $A_l$. In particular

~~~math
 Y_n(u)\ge Y_l(u)\frac{u^s-1}{u-u^{-l}} .
~~~

At $l=5d$ the five consecutive power bases give $Y_l(u)\ge6^d$ by the independent-sublist bound. Since $u>7/6$ and $s\ge1$, the preceding fraction is greater than $u^s/10$ throughout our range. Hence

~~~math
                 Y_n(u)\ge\frac1{10}\left(\frac6{u^5}\right)^d u^n .       \tag{1}
~~~

[Real packing inequality at a fixed prefix](when-lehmer-subset-sums-become-fewer-than-plastic-subset-sums.md#every-minimizer-is-reciprocal-from-width-236) · [Counting independent sublists](binary-subset-sum-minima-through-width-48.md#excluding-all-degrees-above-eight)

For comparison, distinct real endpoints at $\tau$ differ by at least $1/(7n^8)$. Their difference is an algebraic integer of nonzero norm. Its conjugate at $1/\tau$ has magnitude at most $1/(1-1/\tau)<7$ and its eight unit-circle conjugates have magnitudes at most $n$. Since $\mathrm{diam}(A_n(\tau))<6\tau^n$, this gives the uniform upper bound $Y_n(\tau)\le43n^8\tau^n$. Keeping the exact exponential base in this estimate allows arbitrarily small positive values of $u-\tau$.

## Separation at the two reciprocal roots

Assume $u>\tau$, so $P$ and $L$ have nonzero integral resultant. Write $S=\max_{|z|=1}|P(z)|$. At $1/\tau$, reciprocity gives $P(1/\tau)=\tau^{-d}P(\tau)$, and at the other eight conjugates of $\tau$ the modulus is at most $S$. Therefore
~~~math
       |P(\tau)|\ge\tau^{d/2} S^{-4}.
~~~
On the unit circle $Q=P/(X-u)$ has maximum modulus at most $S/(u-1)$. Applying the maximum modulus principle inside the disk to $z^{d-1}Q(1/z)$ gives $|Q(\tau)|\le\tau^{d-1}S/(u-1)$. These inequalities imply
~~~math
        u-\tau\ge(u-1)\tau^{1-d/2}S^{-5},
        \qquad t=\log(u/\tau)\ge\frac{\tau^{-d/2}}{12 S^5}.              \tag{2}
~~~
The second bound uses $\log(u/\tau)\ge(u-\tau)/u$, $u>7/6$ and $u<2$.

Mignotte's irreducible-polynomial inequality bounds $\log S$ by
~~~math
        E_d=\sqrt d+(1+\sqrt d)\log\big((d+2\sqrt d+2)\,1177/1000\big).
~~~
For $d\ge D$ this is below $d/200$. Indeed $E_d\le\sqrt d+(1+\sqrt d)\log(3d)$ there. Dividing the latter by $d$ gives a decreasing function for $d\ge D$, and at $D$ use $\log(3D)<18$ and $\sqrt D=4096$. The expression $E_d$ itself increases with $d$. [Mignotte's explicit inequality as stated by Amoroso and Mignotte, p. 2](https://www.impan.pl/shop/en/publication/transaction/download/product/83613#page=2)

Now $e^{nt}\ge(nt)^8/8!$. Equations (1) and (2) and the upper bound at $\tau$ give
~~~math
 \frac{Y_n(u)}{Y_n(\tau)}
 \ge \frac{1}{430\cdot8!\cdot12^8}
           \left(\frac6{u^5\tau^4}\right)^d e^{-40E_d}.
~~~
The expression in parentheses exceeds $4/3$ since $6/(1177/1000)^9>4/3$. Its logarithm exceeds $1/4$, so at $d\ge D$ the ratio is greater than $\exp(d/20)/(430\cdot8!\cdot12^8)>1$. This excludes all those degrees from the late comparison. At $3\le n<262144$, degrees $d\ge D$ give all $2^n$ endpoints, while the golden ratio in our class already has a collision. This proves the all-width degree cutoff.

## Removing the finite remainder of the upper side

For $d<D$, $E_d\le E_D<D/200$ and $\log\tau<1/5$. Equation (2) gives
~~~math
           t>\tfrac1{12}e^{-D/8}>2^{-D/5}.
~~~
Here $\log2>2/3$ and $D/120>\log12$. At $n=N=2^{D/4}$ we have $n2^{-D/5}=2^{D/20}>8\log N+\log43$, and $(8\log n+\log43)/n$ decreases thereafter. For all $n\ge N$, the real gap estimate gives $Y_n(u)\ge1+(u^n-1)/(u-1)\ge u^n>43n^8\tau^n\ge Y_n(\tau)$. This proves the eventual uniqueness and the assertion about the two generating functions. Each coefficient in the remaining finite prefix is effective, since all candidate collisions factor signed polynomials of degree less than the width.

In particular, $\tau$ is the smallest Salem number if and only if it attains the minimum among all Salem numbers at every width $n\ge N$. The forward implication is the theorem. In the other direction a fixed smaller Salem number $v$ has $Y_n(v)\le C_v n^{\deg(v)-2}v^n$ by the same nonzero-norm bound. This is eventually below $Y_n(\tau)\ge\tau^n$. The unrestricted positive-gap problem still includes units of house below $\tau$ and unbounded stable degree.

## Products of up to four expanding conjugates

The same cutoffs $D,N$ hold on enlarging the house class as follows. Also admit any unit $x$ of degree $d$ with a complex-conjugation-invariant set of $r\le4$ distinct expanding conjugates whose product of moduli $m$ satisfies
~~~math
        m\ge\tau,\qquad
        [\mathbb Q(m+m^{-1}):\mathbb Q]\le d/2.                         \tag{3}
~~~
In particular this applies if the $r\ge2$ chosen conjugates form a block of imprimitivity for the splitting group. The conjugates of their signed product then come from at most $d/r$ blocks. It also applies in the small-measure comparison whenever $m$ itself is a Salem number. Indeed, among the conjugates of a Salem number of degree $e$, one representative of each inverse pair gives $e/2$ multiplicatively independent numbers. Conjugate a putative relation to send one representative to the exterior root: all the other representatives acquire modulus one, forcing the first exponent to vanish. Since every conjugate of $m$ is a signed product of conjugates of $x$, these representatives lie in a group of rank at most $d/2$ for reciprocal $x$. Thus $e\le d$ and the trace degree is $e/2$. Reciprocity is already forced at the widths and measure ceiling in the comparison.

For the proof take $n\ge262144$ and $Y_n(x)\le Y_n(\tau)$, so $m\le M(x)<1177/1000$ and $n>18d$. Since $m^4<2$, the mixed-volume bound on $r$ groups of power positions supplies at least $c m^s$ distinct words at each suffix length $s$, whose pairwise differences can never cancel a normalized earlier binary difference. Here $c=1/250000$ works for all four possible dimensions: in the cited formula the three constant factors are at least $1/2$, $1/16$ and $9^{-4}$. On the first $5d$ sites choose one word per distinct sum. A last-block difference cannot cancel an earlier difference, and equal suffixes leave the distinct prefixes. This gives $Y_n(x)\ge c(6/m^5)^d m^n$. The same bound on suffixes alone at widths $jn$, together with concatenation $Y_{jn}(x)\le Y_n(x)^j$, gives $Y_n(x)\ge m^n$ at every width. [Mixed-volume estimate (2) and compatibility with any earlier word](../../research/lehmer-mahler-measure/mixed-volumes-and-independent-blocks-of-binary-powers.md)

If $m=\tau$, the absolute logarithmic height of the signed product satisfies $h(\tau)\le r h(x)$. Hence $d\le 10r\log(1177/1000)/\log\tau<41$. The bounded-stable-degree comparison already gives uniqueness at these widths. Assume $m>\tau$. Let $R$ be the minimal polynomial of the unit $m$, of degree $e$. Use $Q=R$ if $R$ is reciprocal. Otherwise use $Q$ equal to the product of $R$ and its monic reciprocal. In both cases $Q$ is reciprocal of degree $2[\mathbb Q(m+m^{-1}):\mathbb Q]\le d$. Indeed inversion swaps the two preimages of the trace, and the extension over the trace field is quadratic exactly when $m^{-1}$ is conjugate to $m$. Also $Q$ is coprime to $L$, since the only positive real conjugates of $\tau$ are $\tau$ and $1/\tau$.

As $h(m)\le r h(x)$ and $e\le d$, we have $M(R)\le (1177/1000)^4<2$. Put $S_Q=\max_{|z|=1}|Q(z)|$. In the reciprocal case Mignotte bounds $\log S_Q$ by $E_d$ with 2 replacing $1177/1000$. In the other case $e\le d/2$, so the bound is twice that expression at $d/2$. The larger of these two increasing bounds is less than $d/150$ for $d\ge D$. For the first, use $\sqrt d+(1+\sqrt d)\log(4d)$. For the second use $2(\sqrt{d/2}+(1+\sqrt{d/2})\log(2d))$. After division by $d$ the upper bounds decrease from $D$ onward. At $D$ use $\log(4D)<19$, $\log(2D)<35/2$ and $\sqrt{D/2}<2900$. For $d<D$ the same increasing Mignotte bounds evaluated at $D$ give $\log S_Q<D/150$.

Apply the resultant argument (2) with $Q,m$ in place of $P,u$, using $\deg Q\le d$. The ratio lower bound for $d\ge D$ becomes
~~~math
      \frac{Y_n(x)}{Y_n(\tau)}
      \ge \frac{c}{43\cdot8!\cdot12^8}
              (4/3)^d e^{-40d/150}>1.
~~~
Indeed $\log(4/3)>2/7$ gives a net exponent above $d/60$. When $d<D$ we have $t=\log(m/\tau)>e^{-2D/15}/12>2^{-D/5}$, using $\log2>17/25$. The preceding large-width argument now excludes $m>\tau$ at all $n\ge N$. This proves the degree and width cutoffs on the enlarged class. In particular if a competing small-measure source has between two and four expanding conjugates and $M(x)\ge\tau$ at a width $n\ge N$, then the measure must have reciprocal trace degree greater than $d/2$, unless $x$ is in the degree-ten class.

At fixed width $n$ the same exclusion holds for the characteristic-zero lifts of global minimizing words in a prime cycle when $p>n^{n-1}$ and $\mathrm{ord}_p(x)>2n^2$. The finite minimum here runs jointly over eligible primes and multipliers. The lift has the complete binary collision partition of the original multiplier. Conversely every such characteristic-zero partition can be realized at infinitely many eligible primes. [Exact finite-cycle transfer](../../research/lehmer-mahler-measure/the-smallest-geometric-subset-sum-in-a-prime-cycle.md#transferring-all-equalities-at-one-multiplier)

The largest constants above require only small rational checks.

~~~python
from fractions import Fraction as F
from math import factorial

D = 2**24
u = F(1177,1000)
assert 6/u**9 > F(4,3)
assert sum(F(18**j,factorial(j)) for j in range(38)) > 3*D
assert F(4096+4097*18,D) < F(1,200)
assert (D//20)**4 > 24*430*factorial(8)*12**8
assert 2**(D.bit_length()+2) > 2*D+43
assert D//20 > D.bit_length()+2
assert 2*2900**2 > D
assert F(2*(2900+2901*F(35,2)), D) < F(1,150)
assert F(4096+4097*19,D) < F(1,150)
assert sum(F(35,2)**j/factorial(j) for j in range(39)) > 2*D
assert sum(F(19**j,factorial(j)) for j in range(40)) > 4*D
assert u**4 < 2 and u**40 < F(117628,100000)**41
assert (D//60)**4 > 24*43*250000*factorial(8)*12**8
~~~
