# Products in the overlap of two binary blocks

## The product of the actual overlaps

Minimize the number of distinct binary readings on the first $N$ powers over all primes $p$ of $N^3$ bits and all $x$ of order at least $N^3$ modulo $p$. Take any minimizing pair. Put

~~~math
     A=\sum_{j=0}^{N-1}\{0,x^j\},\quad S=\ln|A|,\quad s=S/N,\qquad
     Z=2S-\ln|A+x^N A|.
~~~

For every integer $N\le q\le N^2$ put

~~~math
       D_q=(A-A)\cap x^{-q}(A-A),\qquad b_q=\ln|D_q|.
~~~

In particular $`D_N`$ consists of the possible normalized middle states of two binary words with equal sum on the two consecutive blocks. For a set $D$, write $kD$ for its $k$-fold sumset and $D^{\times k}$ for its set of products of $k$ elements.

**Theorem.** There are absolute $\rho>0$ and $C$ such that for sufficiently large $N$ and sufficiently small $s$, the following bounds hold. For $2\le k\le N$ let

~~~math
                  R_k=(s^\rho Z+\sqrt N)\ln(2k).
~~~

For any list $`q_1,\ldots,q_k`$ in the indicated range, allowing repetitions, with every $`D_{q_j}\ne\{0\}`$,

~~~math
      0\le\sum_{j=1}^k b_{q_j}-\ln|D_{q_1}\cdots D_{q_k}|
                        \le C kR_k.                                    \tag{1}
~~~

There is a single choice of nonempty $`C_q\subseteq D_q\setminus\{0\}`$ for each such $q$ with $`\ln |C_q|\ge b_q-C s^\rho Z`$, so that every value of the product on $`C_{q_1}\times\cdots\times C_{q_k}`$ occurs at most $`\exp(C kR_k)`$ times. In particular at the original shift,

~~~math
 \boxed{\begin{aligned}
       \ln|kD_N|&= Z+O(s^\rho Z\ln(2k)),
       \\ \frac1k\ln|D_N^{\times k}|&= Z+O(R_k).
 \end{aligned}}                                                        \tag{2}
~~~

For **independent uniform draws from all of** $`D_N\setminus\{0\}`$, [the largest-atom bound (7)](#all-nonzero-factors-without-choosing-a-subset) below gives the second line of (2) with any Rényi entropy of their product of order at least one in place of the log cardinality, replacing $\rho$ by $\rho/2$ in the error.

The errors in (2) divided by $S$ are **absolutely summable on dyadic lengths**, uniformly over the choices of winners and $2\le k\le\min(N,\exp(s^{-\eta}))$ for a small absolute $\eta>0$. This remains true after multiplying them by $s^{-\eta}$. In particular, an upper bound making the second line summable after division by $S$ would give the same for $Z/S$. The estimates do not establish that upper bound.

## A distance estimate for a difference

Here is an elementary device for controlling many sizes of a difference simultaneously. Let $B$ be a finite nonempty subset of an abelian group. Suppose $m$ translation-invariant metrics are given on the group, or on a subgroup containing $B$. For each metric $`\delta_i`$ record

~~~math
    M_i=\lfloor\log_2\delta_i(Y,W)\rfloor,\qquad M=(M_1,\ldots,M_m),
~~~

using a separate symbol for zero distance. Take $Y,W$ independent uniform on $B$. Then, in nats,

~~~math
              H(M)\le 2\ln\frac{|B-B|}{|B|}+O(m).                    \tag{3}
~~~

The logarithms of distances can range over arbitrarily many bins.

Fix a coordinate and a pair $y,w$ at distance $a>0$. For an independent uniform $U$ on $B$ put $`F_y(a)=\Pr(\delta_i(y,U)\le a)`$. At one of the two endpoints, the annulus of distances $[a/3,2a]$ has probability at least $`F_y(a)/2`$. Indeed either the annulus about $y$ suffices or the ball of radius $a/3$ about $y$ already has that much mass, and is contained in the annulus about $w$. Assign this coordinate to an endpoint that works. Assign the zero-distance case to $y$.

Given just an endpoint, predict the bin by taking its distance to $U$ and adding a uniform offset in $`\{-2,-1,0,1,2\}`$ to the bin, leaving the zero symbol unchanged. At the assigned endpoint the probability of the correct bin is at least $`F_y(a)/10`$, including at zero. Conditional on $Y=y$, the variable $`F_y(\delta_i(y,W))`$ is stochastically at least uniform on $[0,1]$ by the distribution function inequality. Thus its expected negative logarithm is at most one.

Let $I$ record the coordinates assigned to $Y$, using deterministic tie choices. The product of the preceding predictors on the assigned coordinates gives

~~~math
        H(M_I\mid Y,I)+H(M_{I^c}\mid W,I)\le m(1+\ln10)
~~~

by the cross-entropy bound, averaging the two costs together. This does not require conditional independence. Hence

~~~math
 \begin{aligned}
      H(M\mid Y)+H(M\mid W)
        &\le 2 H(I)+O(m)+H(M_{I^c}\mid M_I,I)+H(M_I\mid M_{I^c},I)
        \\ &\le H(M)+O(m).
 \end{aligned}
~~~

In the first line, disclose $I$, then the assigned coordinates, then drop the endpoint conditioning on the others. Since $M$ is a function of $Y-W$, data processing gives

~~~math
     H(M)\le I(M;Y)+I(M;W)+O(m)
            \le 2H(Y-W)-2\ln|B|+O(m).
~~~

Here $`I(\cdot\,;\cdot)`$ denotes mutual information. This proves (3).

## Applying the estimate to a large fiber

By [transfer and the ordinary rank estimate (4)](a-summable-doubling-bound-at-every-ordinary-minimum.md#from-an-ordinary-minimizer-to-a-polynomial) there is a winning nontorsion algebraic unit $\alpha$ reducing to $x$. Its degree $d$ and log Mahler measure $h$ satisfy, decreasing $\rho$ if needed,

~~~math
       h\le s,\qquad d\le C s^\rho Z,\qquad
       \ln|j A|\le S+C s^\rho Z\ln(2j)\quad(j\ge1).                  \tag{4}
~~~

Indeed the native excess $X$ there has $`0<X\ll Z`$ by the two-block bound and equality of the binary partitions through $2N$. The degree is at most the codimension of the minimizing lattice. For the last inequality use the [single projected cube estimate (2)](one-volume-formula-for-all-images-of-an-ordinary-binary-word.md#a-single-projected-cube) with this codimension and $X$, then pass to the additive image. We keep $Z$ in these estimates even when the minimum at $2N$ uses a different unit. In particular $Z\gg s^{-\rho}$.

We may compute the overlaps at $\alpha$ in $K=\mathbb Q(\alpha)$, and equality of products there agrees with equality after reduction. Indeed an identity defining $`D_q`$ uses an integer polynomial of degree at most $N^2+N$ and coefficient sum in absolute values at most $2N$. The log of a nonzero absolute norm is at most $`d\ln(2N)+(N^2+N)h<\ln p`$, by evaluating at the conjugates. Thus every identity lifts, and distinct signed readings stay distinct. Each lifted $`z\in D_q`$ satisfies

~~~math
                        |\sigma z|\le N                               \tag{5}
~~~

at every embedding $\sigma$. Use its signed representation in $[0,N)$ for $`|\sigma\alpha|\le1`$ and the one in $[-q,N-q)$ otherwise. The negative powers are integral. A difference of two products from $k$ overlaps has absolute norm at most $`(2N^k)^d<p`$, using $k,d\le N$, so the product tests lift as well.

Write $`Z_q=2S-\ln|A+x^q A|`$. For every $j\ge1$,

~~~math
             Z_q\le b_q\le\ln|jD_q|\le Z_q+O(s^\rho Z\ln(2j)).        \tag{6}
~~~

Indeed a largest fiber of $(a,b)\mapsto a+x^q b$ on $A^2$ has second-coordinate set $B$ of size at least $`e^{Z_q}`$, with $`B-B\subseteq D_q`$. To see the upper bound choose a fixed decomposition $a+x^q b$ for each output. The pair $(a+x^q z,b-z)$ determines this output and then $`z\in jD_q`$. Both coordinates are in translates of $(2j+1)A$ by central symmetry of $A$. Now use (4).

Set $B$ equal to this fiber's second-coordinate set in the field before reduction. By (6),

~~~math
                    \ln(|B-B|/|B|)\ll s^\rho Z .
~~~

Use the absolute values at all archimedean embeddings as distances on differences and add the metrics $`2^{-v_{\mathfrak p}(z-w)}`$ for prime ideals of norm at most $\sqrt d$ in the maximal order, using the integral valuation and zero distance at equality. There are $O(d)$ metrics by the [Vandermonde bound (2)](../2026-12-16/products-after-arbitrary-translations-of-ordinary-binary-sums.md#small-prime-ideals-in-the-field-generated-by-a-unit). By (3) and (4) the resulting vector has entropy $O(s^\rho Z)$. Therefore one value has probability at least $`\exp(-C_1 s^\rho Z)`$. Each difference has probability at most $`1/|B|`$. Consequently, if $`\ln|B|>C_1s^\rho Z`$, a single bin vector contains at least $`|B|\exp(-C_1s^\rho Z)`$ different nonzero elements of $`D_q`$. Take these for $`C_q`$. Otherwise take any nonzero member of $`D_q`$ as a singleton. In both cases

~~~math
                    \ln|C_q|\ge b_q-O(s^\rho Z).
~~~

All members of $`C_q`$ have identical valuations at the small prime ideals and their absolute values at each embedding vary by at most a factor of two.

## Counting factorizations

A fixed product of $k$ elements in the selected sets is an algebraic integer of log absolute norm at most $kd\ln N$ by (5). Its prime ideal factors of norm above $\sqrt d$ have total multiplicity at most

~~~math
             2kd\ln N/\ln d\ll k(d+\sqrt N).
~~~

For the last estimate separate $d\ge N^{1/4}$ and $`2\le d<N^{1/4}`$. There are at most $k$ choices per occurrence to distribute these factors to the $k$ places. Small-prime valuations are already fixed. For a prescribed principal ideal at one place, divide all its possible generators in $`C_q`$ by one of them. The ratios are units with all absolute values at most two. There are at most $5^d$ of them by packing balls for the maximum of the embedding absolute values in the real space of dimension $d$. Distinct points have distance at least one by the nonzero integral norm of their difference. This proves the stated multiplicity bound. Using the cardinalities of the $`C_q`$ proves (1). Equation (6) at $q=N$ gives $`D_N\ne\{0\}`$ and the first line of (2). Equation (1) gives the second.

## The summable error

At $N=2^i$ write $`s_i`$ for the minimizing rate. By [transfer to algebraic units](two-nearly-smallest-ordinary-readings-in-one-prime-cycle.md#the-minimum-over-units), $`0< Z\le2N(s_i-s_{i+1})`$. These rates are eventually nonincreasing and $`s_i\gg i^{-3}`$ by the [degree bound (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution), since $d\le N$ and $`h\le s_i`$. Thus for $`0<\eta<\rho/2`$ and $k$ in the stated range,

~~~math
       \frac{s_i^{-\eta}R_k}{S}
         \ll s_i^{\rho-2\eta-1}(s_i-s_{i+1})
                          +2^{-i/2}s_i^{-1-2\eta}.
~~~

Take $`\rho<1`$. The first term sums by comparison with the integral of $t^{\rho-2\eta-1}$ on the disjoint intervals $`[s_{i+1},s_i]`$. The second sums by the polynomial lower bound. This proves the error assertion.

## All nonzero factors, without choosing a subset

The preceding multiplicity estimate on selected sets can be extended to **every nonzero element** at a slightly smaller power saving. Keep $\rho$ from (4). Choose $`Y_j`$ independently and uniformly on $`D_{q_j}\setminus\{0\}`$ for $1\le j\le k$, with the same hypotheses as in (1). Then

~~~math
  \boxed{\displaystyle
  -\ln\max_z\Pr(Y_1\cdots Y_k=z)
       \ge (1-C s^{\rho/2})\sum_j b_{q_j}
            -C k(s^{\rho/2} Z+\sqrt N)\ln(2k).}                         \tag{7}
~~~

At $`q_1=\cdots=q_k=N`$, **every** product value therefore has multiplicity at most

~~~math
               \exp\!\big(Ck(s^{\rho/2}Z+\sqrt N)\ln(2k)\big).
~~~

For any Rényi order from one through infinity the entropy of the product divided by $k$ is $Z+O((s^{\rho/2}Z+\sqrt N)\ln(2k))$. These normalized errors divided by $S$ still satisfy the weighted summability assertion for $`0<\eta<\rho/4`$. Zero factors must be deleted for a claim about largest atoms.

We prove (7) by counting **all** vectors of bins on $`D_q\setminus\{0\}`$, using exactly the places used after (6). In this proof write $`D=D_q`$, $`b=b_q`$, and let $M(y)$ be the vector at a nonzero element $y$. Write $B$ for the logarithm of the number of distinct such vectors. For each integer $J\ge1$ we show

~~~math
               B\ll \frac{\ln|2^J D|}{J}+dJ .                          \tag{8}
~~~

Here $2^J D$ denotes an iterated sumset **in the number field**. Bound (6) holds there as well. Indeed the chosen readings and both-block outputs have exactly the same binary partitions by the norm test, and (4) and the injection proving (6) apply before reduction. Taking $J=\lceil s^{-\rho/2}\rceil$ in (8) gives

~~~math
                  B\ll s^{\rho/2}(b+Z).                                \tag{9}
~~~

After specifying one vector per factor the earlier count of factorizations applies without change. Equation (9) pays for these specifications, and replacing $`\ln |D|`$ by $`\ln (|D|-1)`$ costs at most $\ln2$ per nontrivial overlap. This proves (7).

### Finding one set with predictable information costs

Choose one representative of each vector, and give the representatives the uniform probability law $\mu$. Order the $m=O(d)$ coordinates once and for all. Write $`\mu_i(u\mid v)`$ for the conditional probability of $`M_i=u`$ given $`M_{<i}=v`$. To each representative assign the tuple of integers

~~~math
                 t_i=\left\lfloor-\tfrac18
                          \ln\mu_i(M_i\mid M_{\lt i})\right\rfloor .
~~~

The chain rule for probabilities gives $`B/8-m\le\sum_i t_i\le B/8`$ pointwise. There are at most $\binom{\lfloor B/8\rfloor+m}{m}$ tuples. Fix a most probable tuple $t$ and its event $E$, so

~~~math
                    A_0=-\ln\mu(E)\ll m\ln(2+B/m).
~~~

At coordinate $i$ allow a list of at most $`e^{2t_i}`$ values of $`M_i`$ depending on the previous coordinates. Among subsets $I$ of coordinates and such lists choose a maximum of

~~~math
           \mu(E\ \text{and all lists in }I\text{ hit})
                         \exp\left(3\sum_{i\in I} t_i\right).
~~~

The maximum exists on finite supports and is at least $`e^{-A_0}`$ by taking $I$ empty. It is at most $`\exp(-3\sum_{i\in I}t_i)`$. Indeed at each listed step require a hit with original conditional probability for the hit value at most $`e^{-8t_i}`$, and drop every other condition of $E$. Given any prefix the chance of such a hit is at most $`e^{-6t_i}`$, so multiplication in order proves the bound. Consequently $`\sum_{i\in I}t_i\le A_0/3`$.

Let $\nu$ be $\mu$ conditioned on the maximizing event. For every $i\notin I$ any list as above hits with probability at most $`e^{-3t_i}`$ under $\nu$, by adjoining that list to the maximum. In particular, using the list of values of conditional probability greater than $`e^{-2t_i}`$ under $\nu$,

~~~math
      \Pr_\nu\left(-\ln\nu_i(M_i\mid M_{\lt i})<2t_i\right)
                        \le e^{-3t_i}\qquad(i\notin I).                 \tag{10}
~~~

This simultaneous choice allows us to use a coordinate of a sample selected after seeing many samples.

### Paying for the same coordinates at successive doublings

For $r=1,2,4,\ldots,2^J$ take independent $`W_1,\ldots,W_r`$ of law $\nu$. Independently take a vector $\varepsilon$ of independent fair signs. Write

~~~math
        V_r=\sum_{j=1}^r\varepsilon_j W_j,\qquad F_r=H(V_r\mid\varepsilon).
~~~

For $r\ge2$, split the samples into two equal halves. For either half $L$,

~~~math
     \mathsf I\big((M(W_j))_{j\in L};V_r\mid\varepsilon\big)=F_r-F_{r/2}.       \tag{11}
~~~

Indeed the vectors determine the representatives, and the other half adds independent noise for each fixed sign vector.

At each $i\notin I$ with $`t_i\ge J+1`$, select a sample with largest absolute value at that place, breaking ties by index. By (10), with probability at least $`1-r e^{-3t_i}\ge1/2`$ all samples have conditional negative log probability at this coordinate at least $`2t_i`$. Given the samples and the other signs, with probability at least $1/2$ the sum $`V_r`$ has absolute value at least that of the selected sample at an archimedean place, or at least that of **twice** the selected sample at a finite place. This follows by subtracting the two possible sums and applying the ordinary or ultrametric triangle inequality. The upper factors are $r$ at an archimedean place and one at a finite place.

When both events occur assign the coordinate to the selected sample. Given $`V_r`$ the assigned entries can be recovered by specifying for each coordinate the selected index, or that it is unassigned, and a bin offset. At an archimedean place the offset has at most $`2+\lceil\log_2 r\rceil`$ possibilities. At a finite place there are at most $`1+v_{\mathfrak p}(2)`$ possibilities. The total log cost is $O(d\ln(2r))$, since $`\sum_{\mathfrak p} v_{\mathfrak p}(2)\le d`$. If $`V_r=0`$ no entry is assigned.

For each half in (11) first disclose this information. For each sample in the half predict its unassigned entries in order with the original $`\nu_i`$ conditional probabilities using the entries already read in that sample. The resulting conditional entropy is bounded above by the disclosure cost plus the expected sum of the negative log probabilities on the unassigned entries, by the cross-entropy inequality. The unconditional entropy of that half given just the signs equals the expected sum on **all** its entries by independence. Thus the two mutual informations in (11) together pay for the expected sum on the assigned entries up to the disclosure costs. We get

~~~math
   2(F_r-F_{r/2})
       \ge \tfrac12\sum_{i\notin I,\ t_i\ge J+1} t_i - O(d\ln(2r))
       \ge B/16-O(A_0+dJ).
~~~

Sum over the $J$ doublings. The symmetry of $D$ gives $`F_{2^J}\le\ln|2^J D|`$, and $`F_1\ge0`$. Finally $`A_0\ll m\ln(2+B/m)\le \epsilon B+O_\epsilon(d)`$ with arbitrarily small fixed $\epsilon$ after adjusting constants. Absorbing this term proves (8).
