# A cover bound for primitive returns after prescriptions and erasures

Consider distinct powers $g_i=x^i$ in a prime cycle, partitioned into blocks of sites $J$. For a signed word $P$, with at most one sign at a site, record all its block sums

~~~math
                  Y(P)=\left(\sum_{i\in J}P_i g_i\right)_J .
~~~

A return has total sum zero. It is primitive if it is nonempty and no nonempty proper subset of its signed terms returns. For a signed prescription $B$ and any vector $y$ of block sums let

~~~math
 \mathcal A_k(B,y)=
 \left\{ P:\begin{array}{l}
     |P|=k,\quad B\subseteq P,\quad
     Y(P\setminus(B\cup D))=y
     \\ \text{for some }D\subseteq P\setminus B,\quad |D|\le\delta k
 \end{array}\right\}.                                                \tag{1}
~~~

Here $|P|$ is the number of terms. A test specifies the signed terms of $B$ and the exact vector $y$. The erased terms $D$ can be chosen **after** seeing $P$ and the test. For activity $z$ the cost of this test is $z^{|B|}$, even when $B$ is empty.

## The consequence of slow ordinary growth

At an odd prime put $n=\lceil\log_2 p\rceil$, suppose $x$ has order at least $n$ and set

~~~math
        a=\frac1n\ln\#\left\{\sum_{i\in A}x^i:
                               A\subseteq[0,n)\right\},\qquad M=an .
~~~

Use $a\to0$ with $a\le5H_n/4$ for the minimum positive log measure $H_n$ among nontorsion units of degree at most $n$. We can equally take the [exact reductions](a-single-weight-at-the-critical-value-or-more-primitive-returns.md#how-this-applies-without-a-degree-comparison) with $H/a\to1$ available if uniform exponential growth fails.

Fix any constants

~~~math
               \lambda>1,\qquad z=\lambda a/2,\qquad
                         0\lt c<1-1/\lambda .
~~~

**Theorem.** For some fixed $\delta>0$ and a choice of separated consecutive blocks specified below, at one size

~~~math
    \exp\!\left(c_0(a\ln(1/a))^{-1/3}\right)=T\lt k\le(1+o(1))\lambda M
~~~

the following assertions hold for primitive returns on the retained sites meeting at least two blocks. Each has a gap between successive terms of length at least $1/a$.

* Every fractional cover by the tests (1) has total cost at least $M e^{ck}$. This means that for arbitrary nonnegative weights $w_{B,y}$ giving each such return total covering weight at least one,

~~~math
                    \boxed{\displaystyle
                         \sum_{B,y}w_{B,y}z^{|B|}\ge M e^{ck}.}        \tag{2}
~~~

* At least $c_1 n/k^2$ different sites $i$ admit a **uniform** distribution on a family of such returns at this same $k$, each containing $(i,+)$. For each of these roots one distribution works simultaneously for every signed prescription $B$ avoiding $i$ and every vector $y$,

~~~math
      \boxed{\displaystyle
       \Pr\{ P\in\mathcal A_k(B\cup\{(i,+)\},y)\}
                       \le e^{-ck}z^{|B|}.}                           \tag{3}
~~~

* If the size may depend on the root, the conclusion holds at $c_1n$ sites. Here $c_0,c_1$ are positive constants. All the constants may depend on $c,\lambda$.

In particular a family at one root has at least $e^{ck}z^{1-k}$ members by prescribing all other terms. Distinct members have distinct supports, since flipping any proper nonempty subset of signs while preserving the sum would give a vanishing subsum. With no other prescriptions the probability of any one predicted vector after allowed erasures is at most $e^{-ck}$. The factor $z^{|B|}$ is a joint bound with the event of containing the prescription. Conditioning on a particular rare prescription may increase probabilities.

The [earlier rooted estimate](primitive-representations-through-a-prescribed-site.md) permits arbitrary signed prescriptions at variable weight. Here the extra factor in (3) is exponential in the whole weight, and one test can include many different primitive patterns at once. Neither a small critical moment nor a restriction on the angles of conjugates is needed.

## The blocks and the returning word

Write $Z_A(z)=\sum_V z^{|V|}$ over returns on $A$, including zero. Put $L=\ln(1/a)$. Fix a sufficiently small constant $\rho>0$. The [short interval and gap estimates](primitive-returns-beyond-an-exponential-weight-cutoff.md#locating-the-first-crossing) give blocks $J$ of union $I$ such that

~~~math
    |[0,n)\setminus I|\le\rho n,\qquad
    \sum_J\ln Z_J(z)\le\rho M,
~~~

and every primitive return on $I$ meeting at least two blocks has weight greater than $T$.

In detail, take $`w=\lfloor c' d\,a^{-4/3}L^{-1/3}\rfloor`$ with a sufficiently small fixed $c'$, where $d$ is the degree of the unit in the cited estimates. We have $w=o(n)$. For each interval of length $j\le w$ there are $K a j$ or more sites with distinct binary subset sums for any required fixed $K$, by decreasing $c'$. The translated dissociated set bound gives $\ln Z_j(z)\le4j^2z^2/(Kaj)$, so take $K\ge\lambda^2/\rho$. Split into $\lceil n/w\rceil$ intervals as equal as possible, deleting the last $g=\lfloor\rho w/4\rfloor$ sites of each. Then $g\ge1/a$ and $ga/d\gg_{\rho,\lambda}(aL)^{-1/3}$. For sufficiently small $c_0$ the norm argument across a gap excludes a primitive of weight $\le T$ crossing any deleted interval. Indeed the log measure satisfies $4a/5\le H\le(1+o(1))a$, a return of that weight lifts since $d\ln T+nH=o(n)$, and the split would give a nonzero algebraic integer with absolute norm at most $T^d e^{-gH}<1$.

Let $V$ be sampled among returns on $I$ proportionally to $z^{|V|}$. Then

~~~math
 \begin{aligned}
        \ln Z_I(z)&\ge(\lambda-1-\rho\lambda-o(1))M,
     \\ \Pr(B\subseteq V)&\le z^{|B|},\qquad
     \mathbb E e^{b|V|}\le\exp(\lambda M(e^b-1))\quad(b\ge0).
 \end{aligned}                                                       \tag{4}
~~~

For the first inequality $Z_I(z)/(1+2z)^{|I|}$ is a binary collision probability with bit bias $q$ satisfying $q(1-q)=z/(1+2z)$. Its support has size at most $e^M$, so use Cauchy–Schwarz. For the second, the partition at any specified target on the remaining sites is bounded by the zero partition by Fourier inversion with nonnegative factors $1+2z\cos\theta$. Padding gives the bound $Z_I(z)$ on the latter. Expand the occupancy moment by subsets, allowing both signs at each prescribed site.

Take $U=(1+M^{-1/4})\lambda M$. The probability of $|V|>U$ tends to zero by (4) and exponential Markov. We have $M\to\infty$ since the individual powers are distinct.

## A bound for any list of inexpensive tests

Choose constants $c<c_2<c_3<c_4<1-1/\lambda$. For each $T<k\le U$ consider any list of tests (1) with

~~~math
                  \sum_{(B,y)\ {\rm listed\ at}\ k} z^{|B|}
                                     \le M e^{c_3 k}.                 \tag{5}
~~~

Call a primitive part covered if it meets at least two blocks and belongs to a listed test of its weight. For small enough $\delta,\rho$, with probability tending to one, in **every decomposition** of $V$ into primitive parts, the parts meeting at least two blocks that are not covered have combined weight greater than $\delta M$. We prove this on $|V|\le U$ with exponentially small failure probability. The lists are fixed before drawing $V$.

If this fails, choose a witnessing decomposition and one listed test with a working erasure set for each covered part. Keep the unordered multiset of chosen tests, including their weight labels $k$. The sum of these labels is at most $U$. Their prescriptions fix signed terms on disjoint sites. Put into an exceptional word all the erased terms and all terms of uncovered parts meeting at least two blocks. Its weight is at most $\delta M+\delta U\le vM$ with $v=(1+2\lambda)\delta$.

After removing the prescriptions and this exceptional word, the remaining word has **one prescribed vector** of block sums, namely the sum of the recorded target vectors. Every part lying in just one block contributed zero to this vector. At any prescribed vector the remaining partition is bounded by $\prod_J Z_J(z)$, using the target argument of (4) within each block. In forming the bound one may allow all sites in every block again. The exceptional word can be counted without a sum constraint, at a cost of at most

~~~math
      \sum_{j\le vM}\binom nj(2z)^j
              \le \exp\!\left(vM\ln(\mathrm e\lambda/v)\right)
                                \qquad(0\lt v<\lambda).
~~~

Indeed insert the factor $(v/\lambda)^{j-vM}\ge1$.

It remains to count the multisets, including the weight of all prescribed terms. Dropping disjointness, their total cost is at most

~~~math
       e^{c_4 U}\prod_{k,B,y\ {\rm listed}}
             (1-z^{|B|}e^{-c_4 k})^{-1}
                       \le \exp(c_4 U+o(M)).                          \tag{6}
~~~

To see the last inequality take logarithms of the product and use (5) to bound them by $2M\sum_{k>T}e^{-(c_4-c_3)k}=o(M)$. Counting ordered lists here could lose a factor depending on the number of primitive parts. A multiset suffices because only the union of prescriptions and the sum of targets are needed. These data, the exceptional word and the remaining word reconstruct $V$.

Combining the bounds gives the log weight of all failures on $|V|\le U$ at most

~~~math
                 \left(c_4\lambda+\rho+
                         v\ln(\mathrm e\lambda/v)+o(1)\right)M.
~~~

This is less than the first lower bound of (4) by a fixed positive multiple of $M$ if $\rho,\delta$ are sufficiently small. This proves the assertion.


## Obtaining all prescriptions simultaneously

Fix a rule for decomposing each returning word, invariant under simultaneous reversal of signs. One may repeatedly remove the lexicographically first inclusion-minimal nonempty vanishing subset of its sites. Give each primitive $P$ meeting at least two blocks the mass

~~~math
          \mu(P)=\Pr\{|V|\le U,\ P\text{ occurs in the decomposition}\}.
~~~

For each $k>T$, the total mass at size $k$ is at most $\lambda M/k$ by (4). Process each size separately. While any test $(B,y)$ of this size has remaining mass greater than $e^{-c_3 k}z^{|B|}$, record the test and delete every part that it covers from the measure. Simultaneously record the sign-reversed test and delete its parts, preserving sign symmetry.

The recorded tests at size $k$ have total cost at most $2e^{c_3 k}\lambda M/k\le M e^{c_3 k}$ eventually. Indeed each choice pays from the mass then removed, and no mass is charged twice. This avoids a sum over all subprescriptions of each word. The process terminates since there are finitely many parts. Write $\nu$ for the remaining measure. It satisfies

~~~math
 \begin{aligned}
    \nu(\mathcal A_k(B,y))&\le e^{-c_3 k}z^{|B|}\quad\text{for all } k,B,y,
    \\ \sum_P |P|\nu(P)&\ge\delta M/2 .
 \end{aligned}                                                       \tag{7}
~~~

For the second line apply the result for (5) to the recorded lists, which are deterministic functions of the law. On $|V|\le U$ the remaining mass counts precisely the uncovered parts in our chosen decomposition.

For a site $i$, write $p_i$ for the mass of remaining parts containing $(i,+)$. At most one such part occurs in each decomposition, giving $p_i\le z$ by (4). By symmetry $\sum_i p_i\ge\delta M/4$. Thus $p_i\ge c_5 z$ for at least $c_5 n$ sites with a sufficiently small constant $c_5>0$. At each such site choose some $k$ for which the mass at that root and size is at least $c_5 z/(2k^2)$. Such a size exists since $\sum_{k\ge1} k^{-2}<2$. For at least one common size $k$ the number of sites choosing it is at least $c_5 n/(2k^2)$ by the same summation.

The total remaining mass at this common size is at least $c_5^2 nz/(4k^5)$ by counting incidences with these roots. Every fractional cover must cover that mass, and by (7) each unit of cost covers mass at most $e^{-c_3 k}$. Since $nz=\lambda M/2$ and $k>T\to\infty$, this proves (2).

## From weights to a uniform family

At any good site and chosen size, normalize the restricted measure to probability $\pi$. For $c_2<c'<c_3$, (7) gives

~~~math
             \pi(\mathcal A_k(B\cup\{(i,+)\},y))
                          \le e^{-c'k}z^{|B|}
~~~

for all sufficiently large $T$, absorbing $2k^2/c_5$ into the exponential. In particular each part has probability at most $e^{-c' k}z^{k-1}$.

Set $A=e^{c_2 k}z^{1-k}$. Independently select each distinct part $P$ with probability $A\pi(P)\le1$. The expected number selected is $A$ and with probability tending to one there are at least $A/2$ by the variance bound. For any test with $b=|B|\le k-1$, the selected count $X$ has mean $m_0\le A e^{-c'k}z^b$. The threshold $t_0=(A/2)e^{-ck}z^b$ is at least $e^{(c_2-c)k}/2$ and $m_0/t_0\to0$ uniformly. Thus

~~~math
       \Pr(X>t_0)\le e^{-2t_0}\mathbb E[X e^{2X}]
                \le e^2 m_0\exp(-2t_0+(e^2-1)m_0)
                \le e^2 m_0 e^{-t_0}
~~~

eventually. The first inequality uses $t_0\ge1$ and the second follows by expanding $X$ as a sum of independent indicators.

A single part meets at most $3^k$ tests, since each nonroot term is prescribed, erased or retained and the retained terms fix the vector. Hence the sum of the means of all test counts is at most $3^k A$. Summing gives failure probability at most $e^2 3^k A\exp(-e^{(c_2-c)k}/2)=o(1)$, since $\ln A=O(k\ln(1/a))$ and $k>T$. Choose a successful sample and take its uniform law. This proves (3).

## What would suffice for exponential growth

Fix one $\lambda>1$ and $0<c<1-1/\lambda$. On the separated blocks in the reduction, covers of cost below $M e^{ck}$ at **every** allowed size would contradict (2). A full signing can always be charged by itself, but (1) also allows one to charge a family via common signed terms and a common vector of readings after erasures. Finding covers of the required cost is open. The estimate from singletons alone has base $2e^c/(\lambda a)$, which is below $2/a$ since $c<1-1/\lambda<\ln\lambda$.
