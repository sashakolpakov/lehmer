# Revealing translates of a set of aligned positions

## All offsets at once

Let $p$ be an $n$-bit prime, $x$ have order at least $n$ modulo $p$, and write $e_p(y)=\exp(2\pi\mathrm i y/p)$, $z_i(u)=e_p(ux^i)$ for all integer $i$. Use the [prefix counts and the mean distance set](a-joint-mean-distance-test-at-a-shifted-difference.md#a-finite-inequality) $\mathcal C,V_1,V_2$. Suppose

~~~math
       n\to\infty,\qquad a=n^{-1}\ln(p/V_1)\to0,\qquad
       \ln(V_1/V_2)\le na/2 .
~~~

Take $u$ uniformly in $\mathcal C$. There is a deterministic list of $\exp(o(na))$ subsets of $[0,n)$ from which one can choose $A=A(u)$ such that in probability

~~~math
              |A|=n/4+o(n),\qquad
              \sum_{i\in A}|1-z_i(u)|=o(n).                          \tag{1}
~~~

Regard $A$ as empty off this interval. Fix positive integers $k,B$. Use **any** offsets $0\le h_1,\ldots,h_k\le n$, integer coefficients $|c_j|\le B$, subset $U$ of the labels $1,\ldots,k$ and interval $J\subseteq[0,n)$. Define

~~~math
 I=\{i\in J:\{j:i+h_j\notin A\}=U\},\qquad
 v=\sum_{j\in U}c_j x^{h_j}\pmod p .
~~~

Then

~~~math
 \boxed{\displaystyle
   \sum_{i\in I}\prod_{j=1}^k z_{i+h_j}(u)^{c_j}
       = |I|\,{\bf1}_{v=0}+o_{\Pr}(n) .}                             \tag{2}
~~~

The maximum of the absolute errors divided by $n$ tends to zero in probability. In particular one may choose the offsets after seeing the word. The error is absolute, so there is no relative assertion on patterns of vanishing density. The right side is exactly the sum predicted by putting the marked coordinates at one and using a fresh uniform prime residue for the unmarked coordinates at each site, with their original powers. A modular relation among the unmarked offsets survives.

For instance, simultaneously for $1\le h<n$, with $`\phi(y)=1-4\|y\|`$,

~~~math
       \sum_{i\lt n}\phi((1-x^h)ux^i/p)
                 = |A\cap(A-h)|+o_{\Pr}(n).                          \tag{3}
~~~

Indeed truncate the absolutely convergent odd cosine series at a fixed large cutoff. For every retained harmonic, each nonempty unmarked part has nonzero coefficient modulo $p$ since $x^h\ne1$. Apply (2) to the four patterns and let the cutoff grow. At $h\ge n/2$ the overlapping pairs are disjoint, so the right side is at most $n/8+o_{\Pr}(n)$. The [joint count](a-joint-mean-distance-test-at-a-shifted-difference.md#conditioning-on-the-differences) gives an exponential estimate at the half-length shift.

## The entropy bound

Use the [prefix parameters](a-joint-mean-distance-test-at-a-shifted-difference.md#parameters-and-independent-pieces), in particular $H\asymp a$, $d\ln(2n)=o(nH)$ and $\ln(p/|\mathcal C|)=(s+o(1))nH$ with $s=1/4$. Put $M=nH$. For any random residue $Y$, any finite observation $Z$, any nonzero residue $w$, and any set $E$ of sites in an interval of length at most $6n$, we have

~~~math
 \ln p-\mathsf H(Y\mid Z)
    \ \ge\ H\sum_{i\in E}\mathbb E
           \left|\mathbb E(z_i(wY)\mid Z)\right|-o(M).                \tag{4}
~~~

Here $\mathsf H$ is Shannon entropy in nats. The error is uniform. In fact, under the uniform residue law the log moment at $H$ of the sum of real parts with arbitrary rotations on $E$ is at most $o(M)$. Remove rotations by taking absolute values of the Fourier coefficients, then add all missing sites, using nonnegative coefficients and constant terms at least one. Absorb $w$ and the left endpoint of the interval by dilation. By the [grid estimate](a-single-prime-error-for-band-persistence-and-the-return-index.md#coupling-with-a-bounded-total-error) this full log moment is at most $6nP_{\cos}(H)+O(1)$, where [the critical pressure](the-exact-energy-exponent-of-a-fixed-band-from-two-pressures.md#bounds-as-the-measure-decreases) satisfies $P_{\cos}(H)=o(H)$. Indeed in rounding at length $6n$ the dual minimum is at least $(p e^{-6nH})^{1/d}$, still larger than every fixed power of $n$. For each value of $Z$ rotate the conditional means to the nonnegative axis and apply the relative entropy inequality against uniform, then average. This proves (4).

To obtain (1), first use the log moment bound and a union bound over $1\le j\le n$. On $\mathcal C$, except on a set of relative probability tending to zero,

~~~math
            \max_{1\le j\le n}\sum_{i\lt n}\Re z_i(ju)
                                     \le(s+o(1))n .
~~~

Here $\ln n=o(M)$ permits a sufficiently slow decrease of the tolerance. Membership in $\mathcal C$ requires the positive weighted average of the cosine sums over odd $j$ to be at least $sn$. Since the discarded weights beyond $n$ sum to $O(1/n)$ and the first weight is $8/\pi^2$, the first cosine sum is at least $(s-o(1))n$ on this same event.

Now use the [sampling proof of the aligned set estimate (6)](../2026-12-20/the-shifts-of-the-aligned-phases-at-the-factorial-crossing.md#a-common-set-of-aligned-sites) in direction one. Its inputs are the density bound $\exp(sM+o(M))$ relative to uniform and this lower bound on the real part. Both hold after conditioning on the event just obtained. In the notation of that proof $N=n$, $M=nH$, $d\ln(3n)=o(M)$ and $M=o(\ln p)$. The squared error there gives (1) by Cauchy–Schwarz. As usual a conclusion along a further subsequence of every subsequence suffices, by minimizing the common tolerance for the log list size divided by $M$, the errors divided by $n$ and the exceptional probability.

## What a translated observation costs

Fix an $A$ of size $sn+o(n)$ and any set $D$ of residues with

~~~math
       \ln(p/|D|)\le H|A|+o(M),\qquad
       \sup_{u\in D}\sum_{i\in A}|1-z_i(u)|=o(n).                    \tag{5}
~~~

Take independent uniform draws $Y,Y_1,\ldots,Y_q$ from $D$ where $q$ is bounded. For any integers $|r_j|\le2n$ observe successively

~~~math
             Z_j=Y+x^{-r_j}Y_j,\qquad
             T_j=A\cup\bigcup_{l=1}^j(A+r_l),\qquad T_0=A .
~~~

Write $Z_{\le j}$ for the observations so far. On $T_j$ the phases of $Y$ can be predicted from $Z_{\le j}$ with total expected absolute error $o(n)$ by unit complex numbers. Use one on $A$ and the phases of $Z_l$ on $A+r_l$, resolving overlaps by the first available prediction. This uses (5) on the independent copies. Moreover

~~~math
                  \ln p-\mathsf H(Y\mid Z_{\le j})
                                  \le H|T_j|+o(M).                   \tag{6}
~~~

Indeed this holds at $j=0$. The increment is

~~~math
          \mathsf H(Z_j\mid Z_{\lt j})-\ln |D|
~~~

by the chain rule and independence of the new copy. Given the preceding observations we can already predict the phases of $Z_j$ on $T_{j-1}\cap(A+r_j)$ to total error $o(n)$ by using the predictions for $Y$ there. Apply (4) to $Z_j$ with observation $Z_{<j}$. The increment is at most $H(|A|-|T_{j-1}\cap(A+r_j)|)+o(M)$, proving (6).

Write $T=T_q$ and $Z=Z_{\le q}$. If $w\ne0$ and the phases of $wY$ are predictable from $Z$ on $T$ with the same total error, then for every $E\subseteq[0,2n)\setminus T$,

~~~math
                \sum_{i\in E}\mathbb E
                  \left|\mathbb E(z_i(wY)\mid Z)\right|=o(n).        \tag{7}
~~~

Apply (4) on $T\cup E$ and use (6). The terms on $T$ alone contribute at least $H|T|-o(M)$ since the predictions have modulus one.

## Separating the offsets

Suppose (2) fails with probability bounded away from zero along a subsequence, at some fixed positive tolerance. Restrict to (1) with a tolerance tending slowly to zero. The marked factors can be deleted with total error $o(n)$ by (1) and the bounded coefficients. Thus $v\ne0$ is necessary for failure. Fix the list member $A$, offsets, coefficients, pattern, interval and one of four rotations making the real part of the remaining sum large. There are $\exp(o(M))$ choices in total. By pigeonholing we obtain a set $D$ satisfying (5) on which the same choices work. In particular for uniform $Y$ on $D$,

~~~math
                    \sum_{i\in I}|\mathbb E z_i(vY)|\gg n .          \tag{8}
~~~

Pass to a further subsequence where all normalized sizes $|A\triangle(A+h_j-h_l)|/n$ converge. Group the labels in $U$ by the equivalence relation that the limit is zero. Transitivity follows by the triangle inequality. Some group $F$ has $\sum_{j\in F}c_j x^{h_j}\ne0$ modulo $p$. Take its representative offset $`h_*`$ and put

~~~math
                       w=\sum_{j\in F}c_j x^{h_j-h_*}\ne0 .
~~~

For any bounded list of translates in (6) we have $`|T\triangle(T+h_j-h_*)|=o(n)`$ for each $j\in F$, by taking unions. Thus the predictions for $Y$ on $T$ give predictions for $wY$ on $T$ by shifting, taking bounded powers and multiplying. Formula (7) applies.

For each other group take a representative $h'$ and choose one independent uniform integer translate $r$ from $[-2n,2n]$. For each $i\in I$ the probability that $i+h'$ lies in $A+r$ and $`i+h_*`$ does not is

~~~math
                 \frac{|A\triangle(A+h'-h_*)|}{2(4n+1)} ,
~~~

bounded below by a positive constant. Indeed all candidate translates lie in the sampling interval, and the two sets of candidate translates have the same size. Also $`i+h_*\notin A`$ by the pattern. Independence and (8) give deterministic translates for which the sum in (8) restricted to indices with $`i+h_*\notin T`$ and all other representatives in $T$ is still $\gg n$. When there is only one group take no translates. Discard $o(n)$ indices so that all members of the other groups also lie in $T$, by the defining symmetric differences. Call the retained set $I'$.

For $i\in I'$ the product defining $z_i(vY)$ consists of $`z_{i+h_*}(wY)`$ times factors predictable from $Z$ to total error $o(n)$. Taking conditional expectations and using the triangle inequality yields

~~~math
       \sum_{i\in I'}|\mathbb E z_i(vY)|
           \le \sum_{i\in I'}\mathbb E
                     \left|\mathbb E(z_{i+h_*}(wY)\mid Z)\right|+o(n)
           =o(n)
~~~

by (7). This contradicts the choice of $I'$ and proves (2).

In particular, if a bounded relation on the offsets sums to zero modulo $p$ and no nonempty proper subrelation does, then at all but $o_{\Pr}(n)$ starting sites the offsets are either all marked or all unmarked. Indeed the full product is identically one and (2) forces every mixed pattern to have size $o_{\Pr}(n)$. This conclusion is simultaneous over the allowed relations.
