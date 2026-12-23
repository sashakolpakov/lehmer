# Many primitive partitions of one random signing

## A finite obstruction using forests

Take $n\ge1$ weights $`z_i`$ in an abelian group with injective doubling, and independent uniform signs $`\epsilon_i`$ on the index set $V$. Put

~~~math
        S=\ln\#\left\{\sum_{i\in U}z_i:U\subseteq V\right\},
        \qquad Y=\sum_{i\in V}\epsilon_i z_i .
~~~

Append one extra site $`*`$ of value $-Y$ to the signed terms $`\epsilon_i z_i`$. A primitive block is a nonempty zero sum with no proper nonempty zero subsum. The augmented list admits a partition into primitive blocks, by successively taking minimal nonempty zero subsums. If $Y=0$ the extra site forms its own block.

For a **fixed signing** ask for a probability law on its primitive partitions such that for every forest $F$ of $r\ge1$ edges on $`V\cup\{*\}`$,

~~~math
    \boxed{\displaystyle
      \Pr\{\text{both ends of each edge of }F
                        \text{ lie in the same block}\}
                    \le (B/r)^r .}                                      \tag{1}
~~~

The same law has to work for every forest. An arbitrary graph can be tested by a spanning forest, counting only the edges of that forest. Write $`B_*`$ for the least $B\ge1$ for which at least half of all signings admit such a law. This is a finite test with linear constraints on the probabilities at any prescribed $B$.

**Theorem.** For each $R>0$, outside a set of signings of probability at most $2e^{S-R}$ there is a law satisfying (1) with $B=4\mathrm e R$. Together with a converse using just stars, this gives

~~~math
             \boxed{\displaystyle c S^2/n\le B_*\le C(1+S).}            \tag{2}
~~~

The lower bound uses only forests that are stars centered at $`*`$. Thus for the powers of a multiplier of order at least $n$ in an odd $n$-bit prime cycle, a positive absolute lower bound on $`B_*/n`$ at all sufficiently large inputs is equivalent to uniform exponential growth. Finding such a lower bound is open.

The upper bound has a counting consequence. Suppose all signed zero relations on $V$ have size at least $g\ge2$, with $g=n+1$ allowed in their absence. For $S+\ln 4\le R\le n$, outside the same exceptional set there is a **single** $A\subseteq V$ with

~~~math
 \boxed{\begin{aligned}
       |V\setminus A|&\le C\sqrt{nR},
       \\ \ln\#\{\text{primitive partitions of }
                         (\epsilon_i z_i)_{i\in A}\}
          &\ge (1-1/g)n\ln(n/R)-Cn .
 \end{aligned}}                                                         \tag{3}
~~~

Thus the signs and the covered sites can both be fixed before counting partitions. The proof constructs the probability law by repeatedly splitting a signed sum. It also applies when the sites of the sum are selected after seeing the signs from a list of possible matching supports.

## A binary splitting process

First fix a target $y$ attained by at least one signing. For any site set $I$ and any attainable $v$ write

~~~math
       M(I,v)=\#\left\{\delta\in\{\pm1\}^I:
                                  \sum_{i\in I}\delta_i z_i=v\right\},
       \qquad L(I,v)=|I|\ln2-\ln M(I,v).
~~~

Allow the empty set with target zero. Start with one cell $V$ of target $y$ and a uniform signing $\epsilon$ conditional on $Y=y$. At each step split each current cell $I$ of target $v$ as follows.

* Draw an independent uniform signing $\delta$ giving $v$ on $I$.
* Put sites where $`\delta_i=\epsilon_i`$ into the first child, and the remaining sites into the second.

The first child has target $v$ and the second zero, since the difference of the two sums is twice the signed sum on the second child.

Conditional on the history of ordered cells, the restrictions of $\epsilon$ to the current cells are independent uniform signings with their given targets. Indeed for a proposed split of $I$ into $`I_0,I_1`$, each valid pair of restrictions of $\epsilon$ on the two children gives exactly one pair $\epsilon,\delta$ on the parent. Conversely every pair on the parent giving this split arises this way. Hence the split has probability

~~~math
                 \frac{M(I_0,v)M(I_1,0)}{M(I,v)^2}.                    \tag{4}
~~~

This proves the assertion by induction. Let $`S_j`$ be the sum of the deficits $L$ of all $2^j$ cells after $j$ steps, with $`S_0=L(V,y)`$. For a possible split the right hand side of (4) equals

~~~math
                 2^{-|I|}\exp(2L(I,v)-L(I_0,v)-L(I_1,0)).
~~~

There are at most $`2^{|I|}`$ possible splits. Multiplying over the cells gives

~~~math
      \mathbb E\big[e^{S_{j+1}}\mid\text{ordered cells through step }j\big]
                                     \le e^{2S_j}.
~~~

By concavity $`e^{S_j/2^j}`$ is a nonnegative supermartingale. Stopping at its first crossing of $e^R$, or at a fixed terminal level if earlier, gives

~~~math
               \Pr\{\text{some } S_j>2^j R\mid Y=y\}
                                  \le e^{L(V,y)-R}.                    \tag{5}
~~~

Now condition on the full signing. Outside a subset of conditional mass at most $2e^{L(V,y)-R}$ the probability of staying below these bounds is at least $1/2$. In the original unconditioned cube, the mass of signings giving this $y$ that fail that property is at most $2e^{-R}$, since $\Pr(Y=y)=e^{-L(V,y)}$. The number of possible $y$ is at most $e^S$.

## All forest tests under one law

Fix a signing for which the event $`S_j\le2^jR`$ at every level has probability at least $1/2$. Run the process conditional on this event. The extra site always belongs to the first child of its cell. Every cell with this convention sums to zero. Eventually the partitions of the finite augmented list stabilize, since splitting can only refine them. In each final cell choose any deterministic primitive partition. This specifies a law independent of the forest to be tested.

At level $j$ put $t=2^j$ and view the ordered cells as $t$ colors. The extra site has a fixed color. Given the full signing before conditioning the process, any particular possible coloring has probability

~~~math
             t^{-n}\exp\left(\sum_{a=0}^{j-1}S_a\right).
~~~

Indeed the coloring specifies all earlier splits, and in each cell of each split one particular choice of the new signing is needed, with probability $1/M(I,v)$. After conditioning on the good event the probability of any coloring is therefore at most $2t^{-n}e^{(t-1)R}$. In particular for this fixed signing there are at least $\tfrac12 t^n e^{-(t-1)R}$ such colorings at every dyadic $t$.

If a forest of $r$ edges passes the test in (1), its endpoints must have agreed at every preceding level. There are at most $t^{n-r}$ colorings respecting the forest, since the component of $`*`$ has fixed color. Thus its probability under this one law is bounded simultaneously by

~~~math
                      2e^{(t-1)R}t^{-r}\qquad(t=1,2,4,\ldots).
~~~

When $r\ge R$ take the largest dyadic $t\le r/R$. The result is at most $(4\mathrm e R/r)^r$. When $`r<R`$ this bound is trivial. This proves (1) with the asserted exceptional probability and gives the upper bound of (2) with $R=S+\ln4$.

## The converse using only stars

Write $T$ for the other sites in the block of $`*`$, and $\alpha$ for the largest atom of the full binary sum. The full signed sum has the same largest atom by injective doubling. If $T=U$ with $`|U|=k`$, then the signed sum outside $U$ vanishes. Over the original independent uniform signs this has probability at most $2^k\alpha$, by fixing any one pattern of the $k$ remaining signs. For a fixed signing admitting the law, the conditional probability of $T=U$ is at most $(B/k)^k$ by the star with center $`*`$ and leaves $U$. Use the bound one at $k=0$.

Take a law for each signing on the qualifying half of the cube. Averaging and summing over all possible $U$ gives

~~~math
 \begin{aligned}
           1/2&\le \alpha\sum_{k=0}^n\binom nk 2^k (B/k)^k
              \\ &\le \alpha\sum_{k=0}^\infty\frac{(2nB)^k}{(k!)^2}
                \le\alpha\exp(2\sqrt{2nB}).
 \end{aligned}
~~~

We used $k!\le k^k$ and bounded the last series by the square of the exponential series. By the [comparison of the binary support and its largest atom (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md), $S\le96\ln(1/\alpha)$. This proves (2).

## Counting partitions after removing the extra block

In a law satisfying (1), the same star bound gives

~~~math
                   \Pr(|T|\ge k)\le
                   \binom nk(B/k)^k\le(\mathrm e nB/k^2)^k .          \tag{6}
~~~

Taking $B=4\mathrm e R$, at least half the mass has $`|T|\le C\sqrt{nR}`$ for an absolute $C$. A specific full partition with $a$ blocks outside the block of $`*`$ has a spanning forest of $r=n-a$ edges, and $a\le n/g$. For $R\le n$ its probability is at most

~~~math
           (4\mathrm e R/r)^r
              \le\exp\big(-(1-1/g)n\ln(n/R)+O(n)\big)
~~~

by $r\ln(n/r)\le n$. At most $2^n$ choices of $T$ are possible, and for fixed $T$ the remaining partition determines the full one. Take a most frequent such $T$ in the indicated range and use $A=V\setminus T$. This proves (3).

## Choosing the changed sites and targets after seeing the signs

On any given sample of sites let $\mathcal L$ be a family of allowed nonempty supports and $\mathcal Y$ a set of possible target values. Fix these before drawing a uniform source word $u$. For each choice $A\in\mathcal L$, $y\in\mathcal Y$ with

~~~math
                     \sum_{i\in A}(2u_i-1)z_i=y ,
~~~

consider the signed list on $A$ with one extra term $-y$. Except for a fraction at most

~~~math
                        2|\mathcal L|\,|\mathcal Y| e^{-R}              \tag{7}
~~~

of all source words, **every** such choice admits a law (1) with $B=4\mathrm e R$. Indeed for each support and prescribed target we saw after (5) that the exceptional probability, including attainment of the target, is at most $2e^{-R}$. Only the signs on that support are needed. An empty support at target zero automatically has its singleton partition.

This applies to any injective pairings on a common domain, since the signs on the changed sites are exactly the source signs. One can impose simultaneous readings by using a direct product of groups with injective doubling. For example, fix the sample, space, chosen outside sites and cosets in the [simultaneous matching test](every-coset-and-many-targets-with-simultaneous-hasse-readings.md#one-test-with-a-common-domain). If the space has dimension $h$ and there are at most $3^t$ targets each with its own coset, the exception in (7) can be taken as $2\cdot3^t 2^h e^{-R}$ by counting only the prescribed support and target combinations. This is a fraction of the entire source cube. Delete these words from the common domain. The conclusion holds for the actual differences in every requested pairing on what remains.

If a target is the signed sum on several outside sites, replace the term $-y$ by these terms with reversed signs. Refine only the block containing $`*`$ into primitive blocks for this expanded list. Every inside site meeting an outside site in its new block must have been in $T$. Thus the bound (6) still controls the total number of inside sites in all such blocks, and (1) still holds for every forest on the inside sites. The same derivation permits retaining just the ordinary reading, so primitivity can instead be required for that reading.

## How often a prescribed family of blocks can occur

Suppose a law satisfies (1) with $B\ge1$, and every primitive block off $`*`$ has size at least $g\ge2$. Mark a family of possible blocks off $`*`$ with at most $D^{k-1}$ marked blocks of size $k$ through any one site. Assume $D\ge1$. There is an absolute $C$ such that

~~~math
 \boxed{\displaystyle
    \Pr\{\text{at least }m_0\text{ sites in marked blocks}\}
                  \le 2^{1-m_0}
       \quad\text{if}\quad m_0\ge C D B,\qquad
                             \ln(\mathrm e g n/m_0)\le g .}           \tag{8}
~~~

Here $`m_0`$ is a positive integer, and the assertion is immediate above $n$. For $`m\ge m_0`$ count collections of $a\le m/g$ disjoint marked blocks covering $m$ sites. Order the sites once, choose the first site of each block and list the block sizes in the resulting order. There are at most

~~~math
                       \binom na 2^m D^{m-a}
~~~

choices. For a specified collection take a spanning tree in each of its blocks. Occurrence of this collection has probability at most $(B/(m-a))^{m-a}$ by (1). Also

~~~math
       \ln\binom na\le a\ln(\mathrm e n/a)
             \le (m/g)\ln(\mathrm e g n/m)\le m.
~~~

Thus after summing over $a$ the probability for this $m$ is at most $m(2\mathrm e\sqrt{2/C})^m\le 2^{-m}$ for large enough $C$, using $m-a\ge m/2$. Summing over $m$ proves (8).

## A simultaneous profile for expansion and angular weight

Assume failure of uniform exponential growth. Use the [long prime reductions of powered degree records](expansion-of-the-exponents-in-every-primitive-part-of-a-matching.md#expansion-on-the-low-growth-samples) with $N$ positions and rate $s$ equal to their log binary count divided by $N$. Along this sequence $s\to0$, $Ns\to\infty$, all signed relations lift to the designated algebraic unit, and every primitive block has size greater than $g=\lfloor s^{-3/2}\rfloor$. Write $I$ for any prescribed set of $n$ positions with $n/(Ns)\to\infty$, including the entire list as one choice. The following bounds are uniform in that choice. Write $`V_0=n/(Ns)`$.

For a signed primitive block $P$ of size $k$ and exponent set $`A_P`$ define

~~~math
 \begin{aligned}
     d(P)&=\inf_{A',J}
                    \frac{|A'+J|^2}{k|J|},
     \\ w(P)&=\max_{\text{anchors}}\mathcal W(P)^{1/(k-1)},
     \\ b(P)&=\min\{d(P),1/w(P)\}.
 \end{aligned}
~~~

Here $`A'\subseteq A_P`$ with $`|A'|\ge k-k/\ln(2k)`$, and $J$ is any finite nonempty set of integer exponents. For $\mathcal W$ translate the anchor to zero and give it sign $+1$ as in the [angular tree weight](a-fourth-moment-for-angular-merges-of-primitive-returns.md#an-exponential-bound-with-a-weight-on-each-split). Use $1/0=+\infty$.

**Corollary.** Except on a set of probability at most $2e^{-Ns}$ over independent fair signs on $I$, there is one set $A\subseteq I$ missing at most $C\sqrt{nNs}$ sites such that the actual signs on $A$ admit at least

~~~math
                            \exp(n\ln V_0-Cn)                          \tag{9}
~~~

different primitive partitions. Every counted partition satisfies, simultaneously at every real $D\ge1$,

~~~math
       \boxed{\displaystyle
                 \sum_{P:\ b(P)\le D}|A_P|\le C D Ns .}                \tag{10}
~~~

Thus through an arbitrary fixed fraction of the sites, one cannot use blocks in a family much rarer than the scale $`V_0^{k-1}`$ per anchor. In particular the expansion and angular estimates apply to one signing at once, across a large number of decompositions.

Indeed apply (1) to the signs on $I$ with $R=2Ns$, since the log support on the sublist is at most $Ns$. Fix a qualifying signing. For $`1\le D\le 2 V_0`$, the number of possible primitive blocks with $b(P)\le D$ through any specified site is at most

~~~math
                           (C_1 D)^{k-1}.
~~~

For $d(P)$ use [the affine count (1)](expansion-of-the-exponents-in-every-primitive-part-of-a-matching.md#counting-returns-by-the-additive-structure-of-their-positions) with parameter $\sqrt{2D}$ to allow for the infimum. Its extra exponential is absorbed since $\sqrt{2D}\ln(2k)/\sqrt k=o(1)$ uniformly for $k>g$ and $D\le2/s$. For $w(P)$ use [the weighted count (1)](a-fourth-moment-for-angular-merges-of-primitive-returns.md#an-exponential-bound-with-a-weight-on-each-split) at the anchor attaining the maximum, allowing at most $k$ translations to contain the specified site and both global signs. The fixed signing can only reduce these counts.

Apply (8) with this marked family and $`m_0=\lceil C_2 D Ns\rceil`$ for a sufficiently large absolute $`C_2`$. The logarithmic condition holds since $\ln(\mathrm e g/s)=o(g)$. Summing the exceptional probabilities for dyadic $D$ from one to $`2V_0`$ costs $o(1)$, since $Ns\to\infty$. Rounding $D$ upwards to a power of two proves (10) on that event after enlarging the constant, with $`D>V_0`$ trivial. Also impose (6) to remove at most $C\sqrt{nNs}$ sites, keeping at least half the probability mass in total. The counting argument for (3) now gives (9), since $`\ln V_0/g=o(1)`$.

For instance let $P(i)$ denote the block through $i$ in any counted partition. Equation (10) implies

~~~math
          \frac1{|A|}\sum_{i\in A}
                    \left(\ln\frac{V_0}{\max(1,b(P(i)))}\right)_+
                     \ll 1.                                           \tag{11}
~~~

Indeed integrate the tail probability at $`D=V_0e^{-t}`$ over $`0\le t\le\ln V_0`$, using $`|A|\sim n`$. This loses only a bounded additive amount on the logarithmic scale. For the full list $`V_0=1/s`$.

The obstruction still to prove is that the powers in the original cycle cannot sustain the probability laws (1) with $B=o(n)$ for half the signings. The counts (9) and profile (10) are necessary consequences on the indicated reductions if growth fails.
