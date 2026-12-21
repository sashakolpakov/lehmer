# A finite lower bound for the shorter return by balancing many blocks

## A bound at the original prime

Take any prime $p$ and $x\ne0$ modulo $p$. Write $R_j(n)$ for the probability that two independent ordered lists of $j$ draws, uniform with replacement from $1,x,\ldots,x^{n-1}$, give equal sums. Fix positive integers $k,n$ with $q=4k/n$ sufficiently small. Assume only

~~~math
                       R_{4k}(n)\ge e^{-4k}.
~~~

This includes the [first crossing](one-return-probability-determines-the-scale-of-every-band-energy.md#the-two-counts). Each returning pair at length $4k$ has a signed multiplicity $c_i$ at position $i$, the number of visits in the first list less the number in the second. Let $K$ be the maximum over cuts $0\le b\le n$ of the number of possible values of the prefix

~~~math
                        \sum_{i\lt b} c_i x^i\bmod p .
~~~

Write $B(u)=\ln I_0(u)$, where $I_0(u)=\sum_{j\ge0}(u/2)^{2j}/(j!)^2$. Let $\tau$ solve $\tau-B(\tau)=q$. The solution is unique since $B'$ is the tilted mean of a cosine and is strictly less than one, and existence near zero follows from $B'(0)=0$. With absolute constants,

~~~math
 \boxed{\begin{aligned}
      \ln((2e)^{2k}R_k(n))
          &\ge n\left(B(\tau)+\frac q2\ln(q/\tau)\right)
                                    -C\ln(2nK)
          \\ &\ge 2\frac{k^2}{n}+5\frac{k^3}{n^2}
                         -C'\left(\frac{k^4}{n^3}+\ln(2nK)\right).
 \end{aligned}}                                                       \tag{1}
~~~

There is no limit or lift hypothesis. One can count the prefix values on any family carrying at least an $e^{-D}$ fraction of the ordered returning pairs and add $D$ to the error in the first line. This permits keeping only the prefixes of typical returns.

## A comparison at an arbitrary shorter width

For every $1\le m\le n$ and $1\le j\le 4km/n$ we claim

~~~math
    \boxed{\ln R_j(m)\ge\frac mn\ln R_{4k}(n)
                                 -C\ln(2nK)-\frac mn D .}             \tag{2}
~~~

Here $D=0$ when all pairs are used. We extend the [exchange of two prefixes](../2026-12-20/halving-a-cayley-return-by-exchanging-two-prefixes.md#exchanging-the-prefixes) by balancing many blocks in one pass.

An occupation table has two nonnegative counts $u_i^+,u_i^-$ at each position. Give it weight $\prod_{i,\pm}1/u_i^\pm!$. Start with $m$ independent width-$`n`$ tables from the retained family. If the family contains some orderings of a table, allow them all. This changes no prefix value. The total weight is at least

~~~math
        \left(\frac{n^{8k}}{((4k)!)^2}R_{4k}(n)e^{-D}\right)^m.         \tag{3}
~~~

Lay the $m$ tables end to end and cut into $n$ tables each of width $m$, renumbering sites within each from zero. There are $8km$ steps in total. We redistribute them until every table has at least $2j$ steps, keeping track of three facts.

* Total product weight never decreases.
* The transformation is injective given a record with at most $(2n)^{C n}$ possibilities.
* At a fixed record all $n$ output readings together have at most $(2nK)^{C n}$ possible vectors of values.

To balance the counts, take a table with excess above $2j$ and one with deficit. There is an excess whenever there is a deficit, by the total count. Move the lesser of the excess and deficit, say $b$, from the heavy to the light table. Scan sites up to the first at which the cumulative count difference reaches or exceeds $b$. Exchange the two prefixes strictly before that site. Transfer the remaining positive amount there, taking from either sign at most the positive part of the difference of counts in that sign. This is possible by the definition of the site. The factorial weight does not decrease since $(a-v)!(c+v)!\le a!c!$ for integers $a\ge c$ and $0\le v\le a-c$.

At least one more table now has exactly $2j$ steps. There are at most $n$ operations. Record both table indices, the exchange site and the two transfer amounts at each operation. All are bounded by $8kn+n$, and each operation can be reversed from its record. This proves the first two facts.

For the third, initially the new tables consist of at most $n+m$ contiguous pieces of the old ones. At a prefix exchange isolate the transfer site in each of the two tables, treating it afterwards as a separate single column. This increases the total number of pieces by at most four. Exchanging the strict prefixes preserves the pieces. Thus the final tables together consist of $O(n)$ pieces whose boundaries and origins follow from the record. Each unmodified piece from positions $[a,b)$ of an old table has reading given by a difference of two old prefixes times the known power of $x$ for the change of origin. This gives at most $K^2$ choices. Each isolated transfer column has at most $(8kn+1)^2$ possible pairs of counts. This proves the third fact. The bound on the **total** number of cuts avoids multiplying the error by the denominator of $m/n$.

For prescribed output length $l\ge2j$ and reading $y$, the total weight of width-$`m`$ tables is at most

~~~math
                    \frac{(2m)^l}{l!}R_j(m).
~~~

Indeed the weight times $l!/(2m)^l$ is the probability of $y$ for $l$ uniform independently signed steps. By Fourier inversion it is bounded by the mean of $|\Re Z|^l$, where $Z$ is the average of the first $m$ characters at uniform frequency. This is at most the mean of $|Z|^{2j}$, equal to $R_j(m)$.

Sum over all output lengths of total $8km$, and use the three facts to bound (3) above by

~~~math
           (2nK)^{C n} R_j(m)^n \frac{(2mn)^{8km}}{(8km)!}.
~~~

The ratio of the last factorial expression to $(n^{8k}/((4k)!)^2)^m$ is at most $\exp(O(n\ln(2n)))$ by Stirling. Take logarithms and divide by $n$ to prove (2).

## Filling the remaining positions

Set $u=\tau/2$, $v=q/(2\tau)$ and choose $m$ nearest to

~~~math
                    n\frac{v-B'(\tau)}{1-B'(\tau)}.
~~~

Thus $m/n=1/2+O(q+1/n)$ and $k\le 4km/n$ for small $q$. For a returning pair of length $k$, restrict its two lists to have equally many entries from the first $m$ positions, with equal readings there, and identical multiplicities at all remaining positions. Summing these choices gives

~~~math
 \frac{n^{2k}R_k(n) u^{2k}}{(k!)^2}
 \ \ge\sum_{j=0}^k
       \frac{(mu)^{2j}R_j(m)}{(j!)^2}
             [w^{k-j}]\left(\sum_{l\ge0}\frac{u^{2l}w^l}{(l!)^2}\right)^{n-m}.
~~~

For every $j$ in this sum we can use the lower bound $\exp(-qm-C\ln(2nK)-D)$ by (2), the crossing and $R_0(m)=1$.

To evaluate the remaining sum, take two independent Poisson variables $P,Q$ of mean $mu$, and let $S$ be an independent sum of $n-m$ independent variables with probabilities $u^{2l}/((l!)^2 I_0(\tau))$ at $l$. The sum with $R_j(m)$ replaced by one is exactly

~~~math
                  e^{m\tau+(n-m)B(\tau)}
                             \Pr(P=Q=k-S).
~~~

We have $\mathbb E S=(n-m)u B'(\tau)$ by differentiation and $`\mathop{\mathrm{Var}} S=O(nu^2)=O(k)`$ by the series. By the choice of $m$, $mu+\mathbb E S=k+O(u)$ and $mu\asymp k$. The probability in the display is $\gg 1/k$. Indeed with probability at least $1/2$ the required value $k-S$ is within $O(\sqrt k)$ of $mu$. For large $k$ each Poisson variable hits that integer with probability $\gg k^{-1/2}$ by Stirling. For bounded $k$ use $S=0$ and $P=Q=k$, since $(n-m)B(\tau)=O(k)$.

Since $m\tau+(n-m)B(\tau)-qm=nB(\tau)$, applying Stirling to $(k!)^2$ gives the first line of (1). The second follows from $\tau=q+q^2/4+q^3/8+O(q^4)$.

## Size of the error

Suppose $x$ is the reduction of an algebraic unit of degree $d$ and log measure $H$ with

~~~math
                        nH+d\ln(8k)<\ln p .
~~~

Every returning pair lifts, since otherwise the norm of its nonzero reading difference is at least $p$ and at most $(8k)^d e^{nH}$. At a cut $b$ shift the lifted prefix back by the power $-b$. Its absolute value in every embedding is at most $8k$, using the prefix at moduli at least one and the negative suffix elsewhere. Distinct such values have distance at least one at some embedding by the norm of their difference. Boxing the real coordinates and both parts of complex coordinates therefore gives $K\le(Ck)^d$. In this case the error in the first line of (1) is $O(d\ln(2k)+\ln(2n))$.

The finite argument recovers the quadratic and cubic lower bound without computing a limiting pressure. If $K$ is large its error can absorb the gain. Even when this error is negligible, a linear gain in $k$ at all sufficiently sparse first crossings remains open.
