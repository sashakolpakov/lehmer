# Approximating a growing integer box by common binary changes

Two ordinary binary words lie on opposite sides of an empty interval. Which changes to both readings can be made by replacing their bits? We show that failure of uniform exponential growth forces a large family of common changes. In the basis of the middle powers, **almost every vector of independently chosen integer digits can be realized after editing a vanishing proportion of the digits**. The alphabet can grow almost as fast as the reciprocal of the entropy per outside site. The two new outside words still use only zeros and ones.

The proof needs control of a sum of many different subsets of the binary cube. A coupling gives a dimension bound with no factor for the number of summands in the error. It also controls Hamming distance, where a change to a digit costs one regardless of its size.

## Finite experiment

Use the intervals

~~~math
      [-N-g,-g),\qquad [0,k),\qquad [k+g,k+g+N)
~~~

with $N,k\ge1$ and $g\ge0$. At position $i$ the value is $x^i$ in a prime cycle, with $x$ nonzero. Let $C(v)=\sum_{i=0}^{k-1}v_i x^i$ for an integer vector $v$. Write $h_N$ for the Shannon entropy in nats of a sum of independent fair bits on $N$ consecutive powers and $b=h_N/N$.

For $q\ge1$ color each outside position independently and uniformly with one of $L=2q$ colors. Start with independent fair binary words on the two outside intervals. Write $A_j,B_j$ for the sums in color $j$ on the left and right. Label each sum by the floor of the base-two logarithm of its representation count on that color and side. Use the actual color sets as masks, including any empty ones.

Call $z\in[-q,q]^k\cap\mathbb Z^k$ attainable if one can make changes on the two outside words such that

* in each color the two readings change by the same amount, preserving both local labels,
* the sum of those amounts is $C(z)$.

Both **whole** readings therefore increase by $C(z)$. The whole-word counts need not keep their labels. Write $S$ for the set of attainable vectors, determined by the colors and the starting words. The zero vector is always in $S$.

**Theorem.** Put $a=2q+1$ and

~~~math
       \epsilon=\min\left\{1,
         \ 2\sqrt{L(1+g/k)b+\frac{\ln(N+1)}k}\right\}.
~~~

For an independent uniform vector $Z$ in this integer box, with $d$ the number of differing coordinates,

~~~math
 \boxed{\displaystyle
     \frac{\mathbb E\,d(Z,S)}{k}\le\epsilon,\qquad
     \frac{\mathbb E\ln |S|}{k\ln a}\ge 1-\epsilon .}                  \tag{1}
~~~

Both averages include the coloring and the starting words. Below we arrange injectivity of $C$ on the whole box, so the second bound counts distinct displacements.

## A coupling for many subsets of the cube

Let $F_1,\ldots,F_L$ be nonempty subsets of $`\{0,1\}^k`$. Use ordinary integer addition and put

~~~math
    D_j=k\ln 2-\ln|F_j|,\qquad
    \delta=\sqrt{\frac{2\sum_j D_j}{kL}},\qquad
    F=F_1+\cdots+F_L .
~~~

There are random rows $W_j$ uniform on their respective $F_j$, coupled to a uniform $U$ on $`\{0,\ldots,L\}^k`$, for which

~~~math
    \mathbb E\,d\left(U,\sum_j W_j\right)\le k\delta,\qquad
    \mathsf H\left(\sum_j W_j\right)\ge(1-\delta)k\ln(L+1).           \tag{2}
~~~

In particular the second lower bound holds for $\ln|F|$. The rows will be dependent. Independent rows even on complete cubes would give binomial column sums.

Generate the columns in order. Given the full past, let $p_j$ be the conditional chance of a one in row $j$ for its own uniform law given its own prefix. Mark each row active with probability $2\min(p_j,1-p_j)$, independently given this past. Inactive rows take their more likely bit. Given the active set of size $s$, choose a uniform count from $0,\ldots,s$ and a uniform subset of active rows of that size to receive ones. Each active bit is fair, so the marginal conditional chance of a one in row $j$ is exactly $p_j$. This proves the uniform row laws by induction.

Given the past and the active set, the sum in this column is uniform on an interval of $s+1$ integers in $[0,L]$. Couple it with a fresh uniform digit on $[0,L]$ by keeping the digit when it lies in the interval and redrawing uniformly in the interval otherwise. The conditional error is $(L-s)/(L+1)$. The conditional entropy of the sum is

~~~math
                  \ln(s+1)\ge\frac{s}{L}\ln(L+1).
~~~

In the chain rule for the sums we can condition further on all previous row bits and this active set. Thus both estimates follow if the mean inactive fraction over all entries is at most $\delta$.

This fraction is the average of $\mathbb E|2p_j-1|$ over columns and rows. For binary entropy $\mathcal H$, we have $(2p-1)^2\le2(\ln2-\mathcal H(p))$ by taking two derivatives and checking equality at $1/2$. The chain rule in row $j$ sums the expected entropy deficits to $D_j$. Cauchy–Schwarz gives the claimed fraction, proving (2).

### A sharper estimate when the alphabet grows

Write $\bar D=\sum_j D_j/(kL)$. In a column put $u=(L-s)/L$. Without using the chord estimate, the entropy loss in that column is at most $2u$ for $u\le1/2$ and at most $4u^2\ln(L+1)$ otherwise. The first claim follows from $-\ln(1-u)\le 2u$ in that range. For the second it suffices to use the trivial bound $\ln(L+1)$.

Write $\mu=L^{-1}\sum_j|2p_j-1|$. Conditional on the past the inactive indicators are independent, so

~~~math
    \mathbb E u=\mu,\qquad
    \mathbb E u^2\le\mu^2+\frac{\mu}{L}
       \le \frac1L\sum_j(2p_j-1)^2+\frac{\mu}{L}.
~~~

Consequently, using $\ln(L+1)\le L$,

~~~math
 \frac1k\ln\frac{(L+1)^k}{|F|}
       \le 6\sqrt{2\bar D}+8\bar D\ln(L+1).
~~~

## Each color can use the entire middle

For each pair of colors take a fresh uniform binary middle word and its bitwise complement as the two starting rows $V_j$. In particular their total over all colors is the constant vector $q\mathbf 1$. They are independent of the outside data. For each $j$ form the observation

~~~math
   T_j=(A_j+C(V_j),\, B_j+C(V_j),\,
                   \text{left label},\,\text{right label}).
~~~

Let $F_j$ be all middle rows compatible with that observation at this coloring. Replacing $V_j$ by any $W_j\in F_j$ can be accompanied by changes of $C(V_j-W_j)$ on both sides in color $j$. Every combination works since the outside positions are disjoint. In particular

~~~math
              q\mathbf 1-(F_1+\cdots+F_L)\ \subseteq\ S.             \tag{3}
~~~

These extra middle rows only specify possible changes. They do not occupy any sites of the outside words.

Let $\mathcal C$ be the coloring. A posterior distribution supported on $F_j$ has entropy at most $\ln|F_j|$. Conditional independence of the outside readings given the coloring, followed by subadditivity for the two observations, gives

~~~math
 \begin{aligned}
 \mathbb E D_j
   &\le \mathsf I(V_j;T_j\mid\mathcal C)
   \\ &\le\mathsf H(A_j+C(V_j)\mid\mathcal C)-\mathsf H(A_j\mid\mathcal C)
   \\ &\quad+\mathsf H(B_j+C(V_j)\mid\mathcal C)-\mathsf H(B_j\mid\mathcal C)
       +2\ln(N+1).
 \end{aligned}                                                        \tag{4}
~~~

No independence between different middle rows is used in (4).

For completeness, write $h_r(u)$ for the expected entropy at a fixed mask of $r$ consecutive sites, each retained independently with probability $u=1/L$. This sequence has decreasing increments in $r$. In fact the gain from a new bit is the information the sum carries about this independent bit, which decreases when independent noise is added. Compare first-site gains while lengthening the interval on the right and average over the masks. Also $h_N(u)\le h_N$ by filling missing sites.

For a fixed outside mask, thin the full middle at rate $u$. Its expected gain is at least $u$ times the full gain. To see this, expose the additions in order. Conditional on inclusion, the gain at each site is at least its gain when all preceding sites were included, by the same information inequality. After thinning, fill the gap with another independent mask of rate $u$, which can only increase entropy. Averaging over the outside mask bounds either gain in (4) by

~~~math
    \frac{h_{N+k+g}(u)-h_N(u)}{u}
               \le L(k+g)\frac{h_N(u)}N\le L(k+g)b .
~~~

Combining (2) through (4) and using Jensen gives (1), since $q\mathbf 1-U$ is uniform on the centered box. When the displayed square root gives a bound above one, use the trivial bounds instead.

## A growing box with distinct readings

Uniform exponential growth means there is $\delta_0>0$ such that the first $m=\lceil\log_2p\rceil$ powers of every multiplier of order at least $m$ give at least $\exp(\delta_0m)$ distinct binary sums, for every sufficiently large prime.

If this fails, use the [reductions at the actual degree](matching-one-prescribed-change-across-two-empty-intervals.md#passing-to-the-fixed-lengths). On that sequence

~~~math
        m=k^2,\qquad g=k,\qquad N=k\lceil\log_2 k\rceil^2,\qquad
        b=o(1).
~~~

Here $x$ reduces a unit $\alpha$ of degree $k$ with $H=\ln M(\alpha)=o(1)$. The binary sums on the middle are distinct, so also $b\ge k\ln2/N$. For **any** positive integers $q$ with $qb\to0$ we have $q=O(\ln^2 k)$. The difference of two distinct digit vectors is a nonzero polynomial of degree below $k$ with coefficients bounded by $2q$. Its value at $\alpha$ has nonzero integer norm of absolute value at most

~~~math
                  (2qk)^k e^{(k-1)H}\lt p .
~~~

This follows by taking the product of the bounds at all conjugates. Vanishing at $x$ would make the norm divisible by $p$. Thus the box is injective. The same transfer holds for the equations of each individual color in (3), by [the wider binary comparison](the-overlap-of-two-translated-binary-count-tables.md#returning-to-one-prime-cycle).

By (1) and Markov, with probability tending to one over the colors and the initial words,

~~~math
       \ln\#\{C(z): z\in S\}\ge (1-o(1))k\ln(2q+1),
         \qquad \mathbb E_Z d(Z,S)=o(k).                             \tag{5}
~~~

For example, take $q=\lfloor 1/(b\ln(1/b))\rfloor$. The first lower bound is then $(1-o(1))k\ln(1/b)$. For the second statement, at any fixed tolerated error $\rho k$ with $\rho>0$, the exceptional fraction of digits on these instances is at most $\exp(-\rho^2 k/2)$ eventually. Indeed distance to $S$ changes by at most one in each independent digit. Apply the bounded differences inequality once the mean is at most $\rho k/2$.

For $q\to\infty$ with $qb\ln q\to0$, the sharper estimate after (2) and (4) give

~~~math
             \#\{C(z):z\in S\}\ge(2q+1)^k e^{-o(k)}
~~~

with probability tending to one. Indeed $\mathbb E\bar D\le2L(1+g/k)b+2\ln(N+1)/k$, so the expected log loss per position is $o(1)$. One can take $q=\lfloor 1/(b\ln^2(1/b))\rfloor$ and still have $\ln q\sim\ln(1/b)$.

There is a useful quantifier here. The coloring, the actual two starting words and even the row sets in (3) can be fixed before the digits are requested. For the row sets, apply (2) and Markov to their mean deficit in (4). Nothing about the count in (5) requires a choice of a different starting word for each displacement.

## Asking all colors for the same signs

The box test has a related version with a direct converse. Give **all** $L$ colors the same independent fair signs $\sigma_i$ on the middle. Ask each color to make a change of

~~~math
                 \sum_{i\notin E_j}\sigma_i x^i
~~~

on both sides preserving its local labels. The erasures $E_j$ may vary. The changes are required from the given initial words. Write $R$ for the least possible fraction $\sum_j|E_j|/(kL)$. Then

~~~math
       \boxed{\displaystyle
       \mathbb E R\le
                  2\sqrt{L(1+g/k)b+\ln(N+1)/k}.}                      \tag{6}
~~~

To prove this use the same initial row $V=(\mathbf1_{\sigma_i=1})_i$ in all observations (4). For a particular color and observation, take the **posterior law** of this row. Couple it with another copy of the same posterior as follows. First couple a posterior row to a uniform binary row, one bit at a time, using a fresh uniform bit and making the conditional mismatch probability $|p-1/2|$. This is possible by keeping as much of each Bernoulli law as the two have in common. By the chain rule and Cauchy–Schwarz as in (2), the expected distance is at most $\sqrt{kD/2}$ for posterior entropy deficit $D$.

Now use a uniform row and its complement as the two uniform inputs, sampling the posterior rows from their respective conditional laws given those inputs. The expected number of agreements of the two posterior rows is at most $\sqrt{2kD}$. The first has exactly the law of the original $V$ given this observation. Given that row, a choice minimizing agreements among compatible second rows does at least as well. The choice can be made separately in every color since only the first row is shared. Average over observations and apply (4) to the expected posterior deficits. This gives (6).

The sum of the changes now has coefficients $\sigma_i a_i$ with $0\le a_i\le L$ and $\sum_i(L-a_i)=kLR$. Every subcollection of colors works simultaneously. The error in this assertion counts individual missing signs across the rows. It need not be concentrated in a small set of columns as in (5).

Under uniform exponential growth, in the [finite test](matching-one-prescribed-change-across-two-empty-intervals.md#the-finite-test) there are constants $\rho,c>0$ such that for **every** coloring and every $L$,

~~~math
                          \Pr(R\le\rho)\le 2e^{-ck}.                 \tag{7}
~~~

Indeed if $R\le\rho$, at least half the colors succeed with at most $2\rho k$ erasures. For any one color apply the [prescribed support bound (7)](the-overlap-of-two-translated-binary-count-tables.md#a-prescribed-support-without-any-averaging-over-masks) on the left with all middle positions. Its proof still works for an arbitrary outside mask. Filling the rest of the outside block by convolution only increases each affinity, by Cauchy–Schwarz at every endpoint. Thus the success probability in a specified color is at most $e^{-ck}$ for sufficiently small fixed $\rho$. Take the expectation of the fraction of successful colors. No independence between their sign tests is needed.

Consequently uniform exponential growth is equivalent to a positive lower bound for $\mathbb E R$ for all large tested triples and **all sufficiently large even $L$**, with the random coloring. Indeed (7) proves necessity. If growth fails, (6) forces $\mathbb E R\to0$ on the same sequence as (5) for every even $L$ with $Lb\to0$, including diverging choices. In that direction we could also insist on (5) at the same time by a union bound on the exceptional fractions.

The outstanding step is to exclude this simultaneous behavior. The box size alone does not yet do so. In particular our bound on the probability in (7) uses the assumption of uniform exponential growth.

## Exact control on one fixed set of coordinates

One can also get a **common family of moves** for every color. Here the cost involves $L^2 b$ in place of $Lb$. Pair the $L=2q$ colors and now give every odd color the same uniform row $V$ and every even color its complement. Let $\mathcal F$ be the set of possible values of this **one** row given the coloring and all $T_j$ together. Then

~~~math
       \mathbb E\ln\frac{2^k}{|\mathcal F|}
                 \le 2L^2(k+g)b+2L\ln(N+1).                         \tag{8}
~~~

Indeed given $V$ and the coloring all observations are independent, so their joint information about $V$ is at most the sum of their individual informations. Apply (4) to each one. For each $w\in\mathcal F$, the shift $C(V-w)$ is available on every odd color and its negative on every even color. The choices of $w$ can then be made independently since they specify changes on disjoint sets of outside positions. In particular

~~~math
      \underbrace{(\mathcal F-\mathcal F)+\cdots+
                              (\mathcal F-\mathcal F)}_{q\text{ terms}}
                        \ \subseteq\ S .                             \tag{9}
~~~

Suppose $L^2 b\to0$ on the sequence above. With probability tending to one, $|\mathcal F|\ge2^k e^{-o(k)}$ by (8). There is then **one** set $I$ of at least $(1/2-o(1))k$ positions on which all binary patterns occur in $\mathcal F$. To see this, a family whose largest such set has size $d$ contains at most $\sum_{j\le d}\binom kj$ words. Split by the last bit and count the union and intersection of the prefix families. Their corresponding maxima are at most $d$ and $d-1$, respectively, giving the bound by induction with empty families counted as zero. The lower tail bound for a fair binomial now gives the claimed size.

Project (9) onto $I$. The result contains **every** vector of $[-q,q]^I\cap\mathbb Z^I$ exactly. In fact, for each of the $q$ pairs one can prescribe a separate vector in $`\{-1,0,1\}^I`$ and realize their sum, using the original two starting words. The coordinates outside $I$ can depend on those choices. This does not assert a box with those other coordinates fixed.

The size of the common family gives another direct converse. Under uniform growth, for some $c>0$ and every coloring,

~~~math
                       \mathbb E\,|\mathcal F|/2^k\le e^{-ck}
~~~

for large tested triples, regardless of $q$. Sample a uniform independent $w$. Compatibility requires the first left color to accept $C(V-w)$ while preserving its count label. For a fixed displacement this has probability at most $\sqrt 2$ times that color's affinity. Filling the other colors only increases it. Apply the [one-table estimate (2)](the-overlap-of-two-translated-binary-count-tables.md#a-scalar-in-one-prime-cycle) averaged over $V,w$. Thus it would suffice to show an exponential loss in this common family at any one fixed number of colors. We do not yet have that loss unconditionally.
