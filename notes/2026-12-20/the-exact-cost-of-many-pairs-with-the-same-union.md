# The exact cost of many pairs with the same union

Take $n=\lceil\log_2 p\rceil$ at an odd prime, and $x$ of order at least $n$ modulo $p$. A set of positions in $[0,n)$ is successful if one can split it into two equal parts whose sums of powers of $x$ agree modulo $p$. Write $g_j$ for the number of successful $j$-sets and $l$ for the least even $j$ minimizing

~~~math
                 \frac{1+g_j}{1+\binom nj},\qquad 2\le j\le n .
~~~

Put $K=2l$. For a $K$-set $V$ define

~~~math
              D(V)=\#\{A\subset V: |A|=l,\quad
                         A,\ V\setminus A\text{ successful}\}.
~~~

Count each choice of $A$ once, regardless of the number of witnesses. Thus $D(V)$ counts ordered disjoint successful pairs with union $V$. We ask when imposing many different splits of the same union costs an exponential fraction of the pairs.

## The threshold and the rate

If the number of distinct binary sums has no uniform exponential lower bound, take the [sequence of long prime reductions](the-rarest-even-size-and-the-value-of-the-return-polynomial.md#the-value-at-one-half) with $l\to\infty$, $l=o(n)$. The following results hold on this **same sequence** for every fixed parameter. Put

~~~math
     b=2\ln2-1,\qquad z=2\ln2-u,\qquad
     J(u)=
       \begin{cases}
          0,&0\le u\le b,
          \\ z-1-\ln z,& b\lt u\le\ln2.
       \end{cases}
~~~

For $0\le u<\ln2$,

~~~math
 \boxed{\begin{aligned}
   \frac1K\ln\frac{\sum_{V:D(V)\ge e^{uK}}D(V)}{g_l^2}
                  &\longrightarrow -J(u),
   \\ \frac1K\ln\frac{\#\{V:D(V)\ge e^{uK}\}}{g_l^2}
                  &\longrightarrow -u-J(u).
 \end{aligned}}                                                       \tag{1}
~~~

Both expressions count only $K$-sets. The first is the normalized log probability when drawing two independent uniform successful $l$-sets, requiring disjointness and the stated number of splits.

More precisely, throughout the **closed** interval $0\le u\le\ln2$ there are families of

~~~math
               g_l^2\exp\big(-(u+J(u))K+o(K)\big)                    \tag{2}
~~~

different unions with $\ln D(V)=uK+o(K)$ uniformly. At $u=\ln2$ one must allow the sublinear error since $\binom Kl<2^K$. In fact at this endpoint, for $m=\lfloor n(\ln2)/2\rfloor$, a fraction $e^{-o(K)}$ of all $K$-sets inside the **first $m$ positions** have $D(V)/\binom Kl=e^{-o(K)}$.

The rate is zero for pairs all the way through $b=0.386294\ldots$ and strictly positive beyond. This resolves the interval left between $b$ and $0.48474\ldots$ by the [two-signing and binary collision estimates](the-number-of-splits-of-a-union-at-the-rarest-even-size.md#a-whole-interval-of-multiplicities).

## Upper bound from the moments above two

Write $T(V)$ for the number of successful signings on all of $V$. The [splitting identity (4)](the-number-of-splits-of-a-union-at-the-rarest-even-size.md#a-finite-identity-and-the-upper-bounds) gives $4D(V)\le T(V)^2$. We can work at the lifting unit, since all binary equalities lift. Its log measure $H$ satisfies $M=nH\sim K$, $H\to0$ and $d\ln^2(6n)=o(M)$ for its degree $d$. We have $\ln g_l^2=K\ln(2/H)+o(K)$. The [real moment formula (2)](the-real-moments-between-one-and-three-signings.md#the-rates) gives, for every fixed $r\ge2$,

~~~math
       \frac1K\ln\frac{\sum_{|V|=K} T(V)^r}{g_l^2}
                   \longrightarrow (r-2)\ln2-\ln(r/2).
~~~

On the tail in (1), $D(V)\le (T(V)/2)^r e^{-(r-2)uK/2}$. The best saving for pairs is therefore

~~~math
       \sup_{r\ge2}\{\ln(r/2)-(r-2)z/2\}=J(u),
~~~

using $r=\max(2,2/z)$. Even the largest required order $2/\ln2$ is below three. Dividing the pair bound by $e^{uK}$ gives the union bound.

## Lower bound from the moments just above one

For $u\le b$ the [disjoint block construction (2)](the-number-of-splits-of-a-union-at-the-rarest-even-size.md#a-whole-interval-of-multiplicities) already gives (2). Now fix $b\le u\le\ln2$. Put

~~~math
          c=z/2,\qquad m=\lfloor cn\rfloor,\qquad
          \frac{\ln2}{2}\le c\le\frac12,\qquad
                  \frac{l}{mH}\longrightarrow\frac1{2c}.
~~~

Use the first $m$ sites for both sets. Let $Z$ be the count of signed returns of size $l$ there. By the first moment,

~~~math
                Z=\binom ml\,2^l e^{-mH+o(K)}.
~~~

The number of **disjoint** ordered pairs of these signed returns is $Z^2 e^{o(K)}$. Indeed the probability of disjointness for two unrestricted $l$-sets is $e^{-O(K^2/m)}=e^{-o(K)}$, and the [two-row formula at zero overlap](a-rank-formula-for-prescribed-overlaps-of-signed-returns.md#the-setting-and-the-formula-for-subsets) gives the same leading exponential probability of both returns as for two independent supports. Equivalently, the two singleton types each have limiting size at least one in units of $mH$.

For any fixed $\eta>0$ the fraction of the $Z$ signed returns on sets with $T(A)>e^{\eta K}$ is at most $e^{-c_\eta K}$ for some $c_\eta>0$. Indeed the bound by Markov is

~~~math
                  e^{-s\eta K}\frac{Z_{1+s}(m,l)}{Z_1(m,l)} .
~~~

The [right derivative (4)](the-real-moments-between-one-and-three-signings.md#the-rates) is zero since $1/(2c)\le1/\ln2$, including at equality. Take $s>0$ sufficiently small and fixed. Thus even among the disjoint pairs we may discard either exceptional half at negligible relative cost. Let $\eta$ tend to zero sufficiently slowly. Forgetting both signings now costs at most $e^{o(K)}$ in multiplicity. Consequently

~~~math
 \begin{aligned}
   \sum_{V\subset[0,m),\ |V|=K}D(V)
       &= Z^2 e^{o(K)}
        = \binom mK\exp(uK+o(K)),
   \\ \binom mK
       &=g_l^2\exp(-(u+J(u))K+o(K)).
 \end{aligned} \tag{3}
~~~

The upper bound in the first equality follows by counting all signed pairs. For the second equality use $\binom ml^2=\binom mK\binom Kl e^{o(K)}$ and $u=2\ln2-2c$. For the last line use Stirling and $u+J(u)=\ln(2/c)-1$.

For any $\eta>0$ the sets with $\ln D(V)<(u-\eta)K$ contribute negligibly to (3). The same holds for $\ln D(V)>(u+\eta)K$ by the upper bound for pairs and strict increase of $J$ above $b$, or by the trivial maximum. Hence there are at least $\binom mK e^{-o(K)}$ sets in a shrinking window about $u$, taking $\eta$ to zero slowly. This proves (2), including its prefix assertion. To obtain (1) from (2) use fixed levels just above $u$ and continuity of $J$.

## A test using only one prefix

Here is a sufficient inequality in the finite group. It is also necessary for some choice of the constants. Use $m=\lfloor n(\ln2)/2\rfloor$ at every prime, with $l$ still defined on the full list.

Choose a uniform $K$-set in $[0,m)$ and split it uniformly into ordered halves. Let $P$ be the probability that both halves are successful. Uniform exponential growth is equivalent to the following statement.

> There are absolute constants $\epsilon>0$ and $0<\rho<1/8$ such that for every sufficiently large prime and every multiplier of order at least $n$ with $l<\rho n$, we have $P\le e^{-\epsilon l}$.

Indeed if growth fails then (3) at $u=\ln2$ gives $P=e^{-o(l)}$ on the selected sequence. Conversely uniform growth gives $l\gg n$ by the [rarest-size criterion](the-rarest-even-size-and-the-value-of-the-return-polynomial.md#a-test-using-only-existence-of-signings), so some $\rho$ works. For sufficiency one may even replace the probability by the maximum fraction of successful splits on a single $K$-set in this prefix, since it dominates the average.

The threshold and rate in (1) concern the sequence forced by failure. They do not prove the last displayed probability bound on all eligible inputs.
