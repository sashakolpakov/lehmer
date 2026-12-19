# Matching one prescribed change across two empty intervals

A single test in a prime cycle uses a random signed sum on an **injective** middle block. After a small fraction of the signs are erased, can the same displacement be made by changing each of two independent ordinary binary words far away on opposite sides? We require both changes to preserve the scale of the representation counts.

There is a dichotomy. Uniform exponential growth makes success very rare. Failure gives a sequence on which **every prescribed support** of sufficient size succeeds with probability tending to one over the signs and the two outside words. Even a reversible matching of almost all the words is then possible. A constant probability of failure in the random support experiment would therefore suffice to prove growth.

## The finite test

For each integer $k\ge 2$ set

~~~math
       m=k^2,\qquad N=k\lceil\log_2 k\rceil^2,\qquad g=k .
~~~

Use any prime $2^{m-1}<p<2^m$ and $x\in\mathbb F_p^\times$ of order at least $m$ for which the $2^k$ ordinary sums on $[0,k)$ are distinct. The positions of the three blocks are

~~~math
       [-g-N,-g),\qquad [0,k),\qquad [k+g,k+g+N).
~~~

A site $i$ has value $x^i$. For the outside blocks take independent uniform binary words with readings $A,B$, respectively. Let $a(y),b(y)$ count words of length $N$ giving $y$ on these respective blocks. For a positive count $w$ record its label $\lfloor\log_2 w\rfloor$. A count of zero has no label.

In the middle, choose $I$ by independently retaining each position with probability $1/2$. Take independent fair signs $\epsilon_i$ on $I$. For $0<\rho<1/8$, let $r=\lfloor\rho k\rfloor$. **Success** means that for some $E\subset I$ of size at most $r$ the displacement

~~~math
             D=\sum_{i\in I\setminus E}\epsilon_i x^i\ne0
~~~

satisfies both tests

~~~math
      \lfloor\log_2 a(A+D)\rfloor=\lfloor\log_2 a(A)\rfloor,\qquad
      \lfloor\log_2 b(B+D)\rfloor=\lfloor\log_2 b(B)\rfloor .           \tag{1}
~~~

All four counts must be positive. One can check the event using just the two count tables and the middle signs. Even though we sample **words**, the same displacement is required at the two endpoints. Write $P_{k,p,x}(\rho)$ for the success probability.

**Theorem.** The following are equivalent.

1. Some $\delta>0$ gives at least $e^{\delta l}$ distinct ordinary binary sums of the first $l=\lceil\log_2 p\rceil$ powers at every sufficiently large prime and **every** multiplier of order at least $l$.
2. For some fixed $\rho\in(0,1/8)$ and $\eta>0$, every sufficiently large $k$ and every pair in the test satisfy $P_{k,p,x}(\rho)\le1-\eta$.
3. For some fixed $\rho\in(0,1/8)$ and $c>0$, all these probabilities for sufficiently large $k$ are at most $\exp(-ck/\ln^2 k)$.

In fact, if assertion 1 fails, there is one sequence of tested triples with $k\to\infty$ such that for every fixed $\rho\in(0,1/8)$, eventually

~~~math
   \boxed{\displaystyle
     \min_{I\subseteq[0,k),\ |I|>r}
          \Pr(\text{success}\mid I)
       \ \ge\ 1-\exp(-c_\rho k/\ln^2 k).}                              \tag{2}
~~~

The minimum includes the full middle interval. One can require a matching between two copies of the set of all triples of words on the left, retained middle and right sites. It covers at least the fraction in (2) of each copy. Each matched pair makes the changes in (1) on the outside and complements all but at most $r$ of the retained middle bits. Each of the two sums of the middle with one outside block is unchanged. Thus no outside replacement triple needs to be reused.

For the upper bound in assertion 3 one can drop the **entire left block**, allow $D=0$, and replace the right label test by $b(B+D)\ge b(B)/2$. The direct entropy proof uses the random support. The [Gaussian estimate (7)](the-overlap-of-two-translated-binary-count-tables.md#a-prescribed-support-without-any-averaging-over-masks) proves the stronger exponential bound even with every middle position prescribed in advance.

## Two finite entropy estimates

Let $h_j$ be the entropy in nats of the ordinary fair binary sum on $j$ consecutive powers at this particular multiplier, with $h_0=0$. Shifting an interval scales by a unit, preserving entropy. The increments of $h_j$ decrease since the increment equals the information in the sum about the first bit, which decreases when more independent bits are added at the other end. Put

~~~math
         J=h_{N+g+k}-h_{N+g},\qquad U=2(h_{N+k+g}-h_N),\qquad
         M=2N+k,\qquad Q=\sum_{i=0}^r 2^i\binom ki .
~~~

We use the following estimates at arbitrary $k,N\ge1$ and $g\ge0$, with $p$ odd. In the second estimate the middle block is injective. For $0<t\le k$ and an absolute $c_0>0$,

~~~math
 P_{k,p,x}(\rho)
       \le 2Q\exp(-J+2t)+4\exp(-c_0 t^2/M),                        \tag{3}
~~~

~~~math
    1-\Pr(\text{success}\mid I)
       \le 6\exp(-c_0 t^2/M)
               +(N+1)^2\exp(U+3t-r^2/(2k))\qquad(|I|>r).          \tag{4}
~~~

The bound (4) holds also for the unmatched fraction of a maximum matching. We use the [binary information tail estimate](../2026-12-17/shannon-scale-exponential-tails-for-a-fair-binary-sum.md). For any sum $Z$ of at most $M$ independent fair bits times fixed elements of an abelian group, put $j_Z(z)=-\ln\Pr(Z=z)$ on its support. The estimate gives

~~~math
     \Pr\big(|j_Z(Z)-\mathsf H(Z)|>t\big)\le2\exp(-c_0t^2/M).
~~~

Indeed $\mathsf H(Z)\le M\ln2$ and $t\le M$. This also applies when the group is a product of two prime cycles.

## Why one remote block can obstruct the change

Generate the middle support from the first of two independent fair binary words $u,v$ of length $k$. Keep $i$ when $u_i=1$ and give it sign $2v_i-1$. Before erasures the signed sum is the change made by flipping the indicated bits of $v$, with the old reading minus the new reading as sign convention. Condition on the entire word $v$. Then

~~~math
             Z=B+\sum_{i\lt k}u_i(2v_i-1)x^i
~~~

has, up to translation, the law of the right reading plus an independent ordinary middle reading. Indeed a negative bit can be complemented. Its entropy is at least $h_N+J$. To see this, its gain over $h_N$ is the information about the middle word. Adding independent fair bits on the $g$ intervening positions decreases that information to $h_{N+k+g}-h_{N+g}$.

Except with probability at most $4\exp(-c_0t^2/M)$ we have simultaneously

~~~math
         j_B(B)\le h_N+t,\qquad j_Z(Z)\ge h_N+J-t ,
~~~

where the law of $Z$ is at the fixed $v$. If the weakened right test succeeds, $B+D$ belongs to the fixed set of readings having probability at least $e^{-h_N-t}/2$. There are at most $2e^{h_N+t}$ such readings. Adding back the erased signed terms costs at most $Q$ translates, so at most $2Qe^{h_N+t}$ possibilities for $Z$ need be considered. Summing their probabilities under the second information bound proves (3), uniformly in $v$.

## Why both changes can be made at once

Now fix $I$ of size $s>r$. Write $V$ for the fair middle bits on $I$ and $C$ for their ordinary sum. The signs in the question are $2V_i-1$. Define two observations

~~~math
 T=(A+C,B+C),\qquad
 T'=(T,\lfloor\log_2 a(A)\rfloor,\lfloor\log_2 b(B)\rfloor).
~~~

Given $V$, the coordinates of $T$ are independent translates of the outside sums. Each marginal of $T$ has entropy at most $h_{N+k+g}$, by filling all missing sites with independent fair bits. Thus

~~~math
            \mathsf H(T)-2h_N\le U.
~~~

For a sampled triple, Bayes' formula gives

~~~math
      \ln\big(2^s\Pr(V=V_{\rm sampled}\mid T')\big)
             = j_{T'}(T')-j_A(A)-j_B(B).
~~~

Here the conditional probability is evaluated at the realized observation. Once $V$ and $T$ are given the labels are determined, which gives the identity. Call a triple good if $j_T(T)\le\mathsf H(T)+t$ and the two outside informations are each at least $h_N-t$. The bad fraction is at most $6\exp(-c_0 t^2/M)$. At every good triple in a class $T'=w$ with $T=z$,

~~~math
       \Pr(V=V_{\rm sampled}\mid T'=w)
          \le 2^{-s}e^{U+3t}\frac{\Pr(T=z)}{\Pr(T'=w)} .             \tag{5}
~~~

In each such class take two copies of the good triples. Join triples if the middle word in the second copy differs from the bitwise complement of the first in at most $r$ places. An edge gives (1) since the two totals agree. There is at least one flip and the middle block is injective, so $D\ne0$.

Take a maximal matching within the class. The two unmatched sets have the same size and no edge between them. Complement the middle projections of the first set and take the middle projections of the second unchanged. These two subsets of the $s$-cube have mutual Hamming distance greater than $r$. At least one has uniform measure at most $\exp(-r^2/(2s))$. Indeed the distance to the first set is 1-Lipschitz in each bit. If its mean is at least $r/2$, apply the lower bounded-differences tail to its zero set. Otherwise apply the upper tail to the second set. Empty sets give the conclusion directly.

Using (5) on the smaller projection bounds the unmatched good mass in this class, measured among **all** triples, by

~~~math
             \Pr(T=z)\exp(U+3t-r^2/(2s)).
~~~

The sampling law on triples is uniform, so the two unmatched masses agree even if their projections have different sizes. There are at most $(N+1)^2$ possible label pairs for each $z$. Sum over the classes and add back the bad mass to prove (4). The proof works with **any** prescribed permutation of the $s$-cube in place of complementing, if a zero displacement is then allowed.

## Passing to the fixed lengths

Suppose assertion 1 holds. Then $h_m\ge\delta m/96$ by the [support and peak bound (1)](the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md), since Shannon entropy dominates the negative log peak. Concavity gives

~~~math
          J/k\ge\frac{h_m-h_{N+g}}{m-N-g}
                     \ge\delta/96-o(1)
~~~

because $N+g=o(m)$ and $h_{N+g}\le(N+g)\ln2$. Take $t$ a sufficiently small fixed multiple of $k$ and then $\rho$ sufficiently small. We have $\ln Q\le k(\mathcal H(\rho)+\rho\ln2)$, where $\mathcal H$ is binary entropy in nats. Now (3) gives assertion 3, which implies assertion 2.

For the converse suppose assertion 1 fails. The [all-prime implication](a-tauberian-test-from-two-binary-collisions-at-the-same-multiplier.md) supplies nontorsion algebraic units $\alpha$ with $H=\ln M(\alpha)\to0$. Their degrees $k$ tend to infinity by finiteness at bounded degree and measure. Choose a reducing root $x$ at a prime of bit length $m=k^2$ with order at least $m$. The [uniform reducing-prime estimate (17)](a-tauberian-test-from-two-binary-collisions-at-the-same-multiplier.md#a-median-degree-in-the-finite-experiment) applies since $H<0.4$ eventually and $k\ln m=o(m)$. Its proof works for any degree cutoff with this last property.

A nonzero signed difference polynomial of degree below $k$ does not vanish at $\alpha$. Its absolute norm is at most $k^k e^{(k-1)H}<p$ eventually, so it cannot vanish at $x$. This gives precisely the injectivity required in the test. For the outside block the [embedding count](a-tauberian-test-from-two-binary-collisions-at-the-same-multiplier.md) and reduction give

~~~math
        \frac{h_N}N\le H+\frac{k\ln(1+2N)}N=o(1),
        \qquad U\le 2(k+g)h_N/N=o(k).
~~~

The second inequality uses decreasing increments. For fixed $\rho$ take $t=\rho^2 k/32$. Then $U+3t+2\ln(N+1)-r^2/(2k)$ is bounded above by a negative constant times $\rho^2 k$ eventually. By (4) this proves (2) at every prescribed support. A random support has size at most $r$ with probability exponentially small in $k$. Thus assertion 2 cannot hold. This proves the equivalences.

## What remains to bound

The same proof works for $g=Kk$ with any fixed positive integer $K$. In the failure case the same primes and multipliers work for each fixed $K$. For a successful trial the three signed differences have **one common nonzero value**. Their three supports are disjoint, the middle one uses prescribed signs, and the two outer moves start at independent fair binary words with the count restrictions (1).

It remains to rule out (2). It suffices, for example, to find fixed $\rho,\eta>0$ as above and, at each tested pair for all large $k$, **one** support of size greater than $r$ with failure probability at least $\eta$. This last condition is also necessary under assertion 1, by averaging (3) over supports and excluding the exponentially unlikely small sizes. The proof of the dichotomy gives no such uniform obstruction yet.
