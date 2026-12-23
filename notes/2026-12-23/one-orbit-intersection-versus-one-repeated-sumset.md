# One orbit intersection versus one repeated sumset

For a positive integer $m$ put

~~~math
      q=\lceil\log_2(2m)\rceil^4,\qquad n=mq .
~~~

Use any $n$-bit prime $p$ and $x$ of multiplicative order in $(\sqrt p,(p-1)/2]$. Take **any** symmetric subset $C=-C$ of the prime cycle with $0\in C$ and $`|C|\le2^m`$. Write $rC$ for the set of sums of $r$ elements, allowing repetitions. Count the nonzero starts which stay in $C$ for $m$ successive multiplications by $x$,

~~~math
             J_m(C)=\{z\ne0:z,xz,\ldots,x^m z\in C\}.
~~~

**Open inequality.** Is there an absolute $\eta>0$ such that, for every sufficiently large $m$ and every choice above,

~~~math
                 \boxed{|(m+3)C|\ge e^{\eta m}|J_m(C)|}          \tag{1}
~~~

Only the two cardinalities are needed. There is no assumption on doubling or on how $C$ was found. If $`J_m(C)`$ is nonempty, one can enlarge the right-hand count to $`|C\cap x^m C|`$ in this question without changing the answer.

## What is proved

Inequality (1) is **equivalent** to uniform exponential growth for the ordinary binary sums over all sufficiently large primes with multiplier order at least the bit length. A direct estimate, with $`A_t=\sum_{i=0}^{t-1}\{0,x^i\}`$ and $`s=(\ln|A_n|)/n`$, is

~~~math
              \ln\frac{|(m+3)C|}{|C\cap x^m C|}
                       \ge ms-\frac{\ln |C|}q
                        \qquad(J_m(C)\ne\varnothing).                 \tag{2}
~~~

In particular the unconditional lower bound for the left side is

~~~math
               \left(\frac94-o(1)\right)m
                    \left(\frac{\ln\ln m}{\ln m}\right)^3 .           \tag{3}
~~~

In the other direction let $`L_m`$ be the least log ratio $`\ln(|(m+3)C|/|J_m(C)|)`$ over the finite test with a nonempty numerator and denominator. The finite test is nonempty for all large $m$ by the construction below. If ordinary uniform growth fails, **$`L_m/m\to0`$ through all integers $m$**. Thus even a positive limsup would suffice.

## Iterating a covering

Choose $`z\in J_m(C)`$. With $R=x^m$ acting by multiplication, put

~~~math
                V=z A_m\subseteq m C,\qquad U=(m+2)C,
                     \qquad I=C\cap RC.
~~~

Choose a maximal family of pairwise disjoint translates of $I$ with centers in $RU$, and write $E$ for the centers. They are contained in $R(U+C)$, so

~~~math
            |E|\le \frac{|(m+3)C|}{|I|},\qquad
               RU\subseteq E+I-I\subseteq E+2C .
~~~

It follows that $V+RU\subseteq E+U$. Start from zero and iterate $Y\mapsto V+RY$ exactly $q$ times. The resulting set is $`z A_n`$. After the first step it is in $U$, and at each later step every translate of $U$ costs at most $`|E|`$ translates. Consequently

~~~math
        |A_n|\le |U||E|^{q-1}
              \le |I|\left(\frac{|(m+3)C|}{|I|}\right)^q .
~~~

This proves (2) since $`|I|\le|C|`$. Also $`x^mJ_m(C)\subseteq I`$. This argument uses the [iteration of a translated overlap](../2026-12-20/iteration-of-one-binary-overlap-at-every-prime.md#the-covering-step), with the entire digit block supplied by one orbit.

For (3) apply the [all-prime estimate (1)](../2026-12-19/the-full-small-measure-constant-for-binary-sums-at-every-prime.md) and [degree bound (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution). They give $s\ge(9/4-o(1))(\ln\ln n/\ln n)^3$ since the lifted degree is below $n$ and bounded degrees have a positive minimum. Now $\ln n\sim\ln m$ and $`(\ln |C|)/q=O(m/(\ln m)^4)`$. If $s$ is bounded below by a positive constant, (2) gives (1) even with the larger count for nonempty $`J_m(C)`$.

## A box that works at every sufficiently large width

Fix a nontorsion algebraic unit $\alpha$ of degree $d$ and log measure $`0<H<\ln 2`$. The [fixed-source order estimate](../2026-12-15/ordinary-subset-sum-growth-through-orders-above-the-square-root.md#a-fixed-power-gain-for-each-algebraic-source) gives at each sufficiently large $n$ an $n$-bit prime $p$ with a scalar reduction $x$ in the required order interval. We construct at that reduction a set with

~~~math
      \ln |C|=m\ln2+O_\alpha(1),\qquad
      \ln\frac{|(m+3)C|}{|J_m(C)|}\le mH+O_\alpha(\ln(2m)).            \tag{4}
~~~

Embed $\mathbb Z[\alpha]$ into real coordinates at the real embeddings and one complex plane for each conjugate pair. For an embedding $\sigma$ write $`a_\sigma=\max(1,|\sigma\alpha|)`$. Use absolute value on lines and Euclidean modulus on planes. For a constant $\gamma>0$ depending only on the unit put

~~~math
      R=\gamma\exp(m(\ln2-H)/d),\qquad
      C_0=\{y\in\mathbb Z[\alpha]:|\sigma y|\le R a_\sigma^m
                                          \text{ for every }\sigma\}.
~~~

The region has volume $`c_d R^d e^{mH}`$ with $`c_d`$ the product of the unit ball volumes in these coordinates. The embedded order is a full lattice by the power basis. The ratio of the number of points to the volume tends to the reciprocal covolume. Indeed summing the fundamental cells gives upper and lower volume bounds by increasing and decreasing every radius by the fixed cell diameter, and the least radius tends to infinity. Choose $\gamma$ to make $`|C_0|\sim 2^{m-1}`$. Hence $`|C_0|\le2^m`$ eventually. Enlarging all radii by $m+3$ bounds $`|(m+3)C_0|`$ above by $`O_\alpha((m+3)^d2^m)`$.

The reduction is injective on $`C_0`$ since the absolute norm of any nonzero difference is at most $`(2R)^d e^{mH}=O_\alpha(2^m)<p`$. Its image $C$ has the required size and symmetry. Every nonzero lattice point with all moduli at most $R/2$ gives a distinct member of $`J_m(C)`$, since multiplication by $\alpha^i$ for $0\le i\le m$ stays in $`C_0`$. There are $`\gg_\alpha R^d`$ such points. This proves (4).

In fact every one of these initial points works simultaneously for **every sequence** of affine steps $y\mapsto xy+\xi$ with $`\xi\in\{-1,0,1\}`$ through time $m$. The accumulated perturbation in coordinate $\sigma$ is at most $`m a_\sigma^m\le(R/2)a_\sigma^m`$ eventually. Thus requiring this stronger property in the definition of $`J_m(C)`$ also preserves the equivalence.

For nonemptiness one can take the golden ratio. If uniform exponential growth fails, the all-prime bound supplies fixed units with $H$ arbitrarily close to zero. Apply (4) at each fixed unit before taking the infimum. Since $`L_m\ge0`$ this yields $`L_m/m\to0`$, as claimed.

## A single length using just doubling and random paths

Here is a second equivalent inequality in the same prime range. Restrict to $`2^{m-1}<k=|C|\le2^m`$, so $`m=\lceil\log_2 k\rceil`$. Put $`K=|C+C|/k`$. Start uniformly in $C$ and apply $m$ steps

~~~math
                       y\longmapsto xy+\xi ,
~~~

where each $\xi$ is the difference of two independent fair bits, independently at each step. Write $P$ for the probability that the whole path stays in $C$. **It suffices and is necessary** that for some absolute $\epsilon>0$, at every sufficiently large $m$ and every input in this range, at least one of the following holds.

~~~math
                   K\ge k^\epsilon\qquad\text{or}\qquad
                   P\le k^{-\epsilon}.                               \tag{5}
~~~

In fact the following estimate holds without either hypothesis,

~~~math
                \boxed{10\ln K-\ln P\ \ge\ ms/96-(\ln k)/q.}          \tag{6}
~~~

To check this, the path matrix is the transpose of the matrix in the [positive definite majorant bound (5)](joining-paths-and-recovering-the-abel-limit-at-any-decay-speed.md#an-upper-bound-on-short-survival-from-one-longer-collision-count), since the digit law is symmetric. Transposition keeps the sum of entries. That finite inequality only uses symmetry of the set and inclusion of zero. Applying it to $C$ with length $m$ and $q$ blocks gives

~~~math
             (kP)^q\le |8C|^{q-1}|4C|^2 K^{2q}e^{-R_n},
~~~

where $`R_n`$ is the ordinary binary collision entropy. For $a\ge1$ we have $`|aC|\le k K^a`$. Indeed choose nonempty $Y\subseteq C$ minimizing $`|Y+C|/|Y|\le K`$. For any finite $V$ one has $`|Y+V+C|\le K|Y+V|`$ by [adding translates in order](../2026-12-20/iteration-of-one-binary-overlap-at-every-prime.md#transferring-a-translated-overlap). Iterate and use a single translate inside $Y+aC$. Thus the right side is at most $`k^{q+1}K^{10q}e^{-R_n}`$. Apply $`R_n\ge S_n/96`$ by the [binary atom bound](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) to obtain (6). In particular uniform growth implies (5).

Conversely in the construction for (4) adjust $\gamma$ to obtain $`|C_0|\sim(3/4)2^m`$. Doubling all radii gives $`K=O_\alpha(1)`$, and the simultaneous affine paths give $`P\gg_\alpha e^{-mH}`$. Under failure of growth take $`H<\epsilon\ln2`$ and then $m$ sufficiently large. Both alternatives in (5) fail.

In particular the same open question results if one only asks for $P\le k^{-\epsilon}$ on the narrower class $K\le m$. The difficult range in this formulation consists of sets with small additive doubling even though their size is exponential in the number of steps.

## Abel derivatives and a finite test of the same alternative

Let $`a_m`$ be the largest value of $`|J_m(C)|/|(m+3)C|`$ in the finite problem above, taking zero on an empty list. Use $`a_0=1`$. For $`0\le z<1`$ consider

~~~math
             G(z)=\sum_{m\ge0}a_m z^m,\qquad
             D_j=\lim_{z\uparrow1}\frac{G^{(j)}(z)}{j!}
                         =\sum_{m\ge j}\binom mj a_m .
~~~

**Every** $`D_j`$ is finite by (3) and the inclusion $`x^m J_m(C)\subseteq C\cap x^m C`$. The following dichotomy holds.

* With uniform exponential growth, $`D_{j+1}/D_j`$ is bounded for large $j$.
* Under its failure, $`D_{j+1}/D_j\to\infty`$.

Both statements remain valid for the ratio of the two sums **cut off at the same $`M_j`$**, where $`M_j/j\to\infty`$ arbitrarily slowly. Thus in the finite version even a bounded subsequence of ratios would suffice. The finite cutoff here depends on the order of differentiation.

To see this, put weights $`\binom mj a_m`$ on $`j\le m\le M_j`$, including the infinite choice. The ratio is the weighted mean of $(m-j)/(j+1)$. In the positive case (1) gives $`a_m\le e^{-\eta m}`$ eventually, and (4) with the golden ratio gives $`a_j\ge e^{-j}`$ eventually. Since $\binom mj\le(em/j)^j$, at $m\ge Aj$ with a sufficiently large fixed $A$ the weights are at most $e^{-\eta m/2}$. Increase $A$ so that the first moment of this tail is $o(e^{-j})$. The ratio is bounded.

In the failure case (4) gives $`a_m=e^{-o(m)}`$ for all large $m$. For each fixed integer $A\ge2$, the total weight through $Aj$ is at most $Aj(eA)^j$. The single term at $m=4Aj$ has weight at least $(4A)^j e^{-o(j)}$ by the product formula for the binomial coefficient. This term is included eventually. Hence the normalized mass through $Aj$ tends to zero. Let $A$ increase to prove divergence of the ratios. The argument uses the lower bound at every large width, since a radius of convergence of one alone need not give this conclusion.
