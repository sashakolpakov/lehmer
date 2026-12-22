# Counting connected sets in the subset loss expansion

Let $`0<H=\ln M(\beta)\le 1/10`$ for a nontorsion algebraic unit $\beta$. On $n$ distinct integer powers with exponent set $J$, write $\Sigma(I)$ for the set of binary subset sums on $I\subseteq J$. We study the two losses

~~~math
      D(I)=|I|-\log_2|\Sigma(I)|,\qquad
      L(I)=\min_{\substack{T\subseteq I\\|\Sigma(T)|=2^{|T|}}}
                        |I\setminus T|.
~~~

Choose $F=D$ or $F=L$ and form the coefficients

~~~math
            c_F(S)=\sum_{T\subseteq S}(-1)^{|S|-|T|}F(T).
~~~

Sample $I$ by independent retention with probability $q$ or uniformly at size $b=nq$. Let $`\pi_j`$ be the inclusion probability of any given $j$ sites, so $`\pi_j=q^j`$ or $`\pi_j=\binom bj/\binom nj`$ for $j\le n$. Set $`\pi_j=0`$ for $j>n$.

## A bound with explicit dependence on the order

We give a quantitative version of the [expansion through every fixed order](the-fraction-of-a-random-set-lost-to-subset-collisions.md#a-uniform-expansion-through-every-fixed-order). There is an absolute $C$ such that, for integers $s\ge2$, writing

~~~math
                   R_s=\frac{C s^4}{H}\ln^3(2s/H),
~~~

we have

~~~math
        \boxed{\displaystyle
           \sum_{\substack{S\subseteq J\\|S|=s}} |c_F(S)|
                               \le n R_s^{s-1}.}                     \tag{1}
~~~

Whenever $`qR_{2s}\le1/2`$,

~~~math
        \boxed{\displaystyle
           \left|\mathbb E F(I)-
                   \sum_{1\le j\lt s}\pi_j
                      \sum_{\substack{S\subseteq J\\|S|=j}}c_F(S)\right|
                \le n q\,(q R_{2s})^{s-1}.}                         \tag{2}
~~~

In particular, for $`0<q<1`$ and $H/(q\ln^3(2/q))$ sufficiently large, one can truncate with error at most

~~~math
                n q\exp\left[-c
                    \left(\frac{H}{q\ln^3(2/q)}\right)^{1/4}\right]
~~~

for an absolute $c>0$. Take $s$ the integer part of a small absolute constant times the fourth root in the display. Then $`q R_{2s}\le1/2`$ since $\ln(4s/H)\ll\ln(2/q)$. The estimate is uniform in the degree, including the number of conjugates on the unit circle. It does not imply convergence of the infinite series.

The main issue is counting site sets connected by relations. If a relation uses many sites that are already known, listing all the ways it could intersect them would be expensive. Instead we bound the number of choices for the **new sites alone**. The known sites enter only through the number of possible sums of several signed words on them.

## Ingredients from the contour estimate

A signed binary relation is a nonzero vector of entries $0,1,-1$ whose reading at $\beta$ vanishes. It is primitive if no nonempty proper subset of its occupied sites has zero reading with the inherited signs.

We recall the following consequences of the [two-sided contour argument](a-two-sided-contour-bound-for-integer-relations.md#conflicts-and-the-shift), at an integer cutoff $K\ge2$. Use the vertex set $V$ there on $J$, translating all exponents together if needed. Each vertex is a placement of a good shape, with a label $`\xi_v`$ and a positive integer cost $`s_v<K`$. It has one fixed orientation. A signed vertex is a vertex with either sign, multiplying its label by that sign. The conflicts ignore signs.

* Single sites of coefficient one are vertices. Placements with overlapping supports conflict. Among disjoint placements a conflict is a strong pair in the contour argument. Two such conflicting placements with specified signs can be merged into one signed vertex if the combined cost is below $K$ and the combined label is nonzero. The support is their union, and the label and cost add.
* For $`B=C_0 K^2/H`$ with an absolute $`C_0\ge1`$, a fixed vertex has at most $B^j$ conflicting vertices of cost $j$.
* For any $W\subseteq V$, let $`Z_W(u)`$ count all conflict-free families of signed vertices in $W$ whose signed labels sum to zero, with weight $`u^{s_v}`$ per vertex. Each underlying vertex can occur at most once. For $`0<Bu\le c_0`$ one has

~~~math
                       \ln Z_W(u)\le C_3 |W|u(Bu)^K                 \tag{3}
~~~

with absolute $`C_3,c_0>0`$. Indeed in the deletion proof of (6) of that argument, each step costs at most $`C_3 u^{s_v}(Bu)^K`$ in the logarithm. Start the deletion with $W$ and bound $`\sum_{v\in W}u^{s_v}\le |W|u`$.

Select each vertex in $W$ independently with probability $`u^{s_v}`$. The expected number of nonempty, conflict-free signed returns among the selected vertices is $`Z_W(u)-1`$. We will keep this number small even after allowing a large choice of vertices.

## Extending a known set by one relation

Fix $s\ge2$, a nonempty set $A\subseteq J$ of at most $s$ known sites and an integer $1\le b\le s$. In this section $b$ denotes the number of new sites. Count the $b$-sets $E\subseteq J\setminus A$ for which some primitive relation has support contained in $A\cup E$, meets $A$ and uses **all** of $E$.

**Extension bound.** There are at most $R^b$ such sets, for

~~~math
 \begin{aligned}
    K&=\lceil C_2 s\ln(2s/H)\rceil,\qquad B=C_0 K^2/H,
    \\ u&=\delta/B,\qquad R=C_1 B s^2\ln(2s).
 \end{aligned}                                                       \tag{4}
~~~

Here $\delta$ is a fixed small positive number below $`\min(c_0,1/2)`$, then $`C_1`$ is sufficiently large depending on $\delta$, and finally $`C_2`$ is sufficiently large. In particular $K>2s$ and $R\ll s^4\ln^3(2s/H)/H$ with an absolute constant.

For each $E$ choose one witnessing signed relation. Start on $E$ alone and merge conflicting placements, keeping their signs, until no conflicts remain. No nonempty subset of $E$ can return with the inherited signs since the chosen relation is primitive and uses a site of $A$. Thus all mergers are permitted. The resulting signed family $P$ is conflict-free and has cost $b$. Its reading satisfies

~~~math
        \sigma(P):=\sum_{(v,\epsilon)\in P}\epsilon\xi_v
                   \in \left\{\sum_{i\in A}a_i\beta^i:
                                        a_i\in\{-1,0,1\}\right\}.
~~~

The union of the supports of its vertices recovers $E$, so these families are distinct.

Suppose there are more than $R^b$ families and keep $\lfloor R^b\rfloor+1$ of them. Let $W$ be the set of their underlying vertices. Then $`|W|\le2sR^s`$. In particular the probability of sampling a nonempty conflict-free signed return using the independent vertex probabilities above is at most

~~~math
                 Z_W(u)-1\le\exp(2C_3 s R^s u\delta^K)-1<1/4 .       \tag{5}
~~~

For this last inequality, $`\ln R\le C_4\ln(2s/H)+2\ln(C_2+1)`$ with $`C_4`$ independent of $`C_2`$. The negative term $K\ln\delta$ therefore dominates after choosing $`C_2`$ large. We derive a contradiction by finding many mutually compatible sampled families.

### Removing a common part

For a set $T$ of signed vertices put $`w(T)=\sum_{v\in T}s_v`$, ignoring signs in the cost. Choose $T$ maximizing

~~~math
                  R^{w(T)}\#\{P:T\subseteq P\},
~~~

where signs must agree. The maximum is larger than $R^b$ by the empty choice, and a full family has score $R^b$. Remove $T$ from every family containing it and call the resulting family of remainders $\mathcal P$. These are distinct nonempty signed sets of a common cost $b'=b-w(T)$. With $`M=|\mathcal P|`$ we have $M>R^{b'}$. Their readings lie in the same ternary box on $A$ translated by $-\sigma(T)$.

For a uniform $P\in\mathcal P$ and any set $U$ of underlying vertices, write $\bar P$ for its underlying set. Maximality and summation over signs give

~~~math
          \Pr(U\subseteq\bar P)\le 2^{|U|}R^{-w(U)} .                 \tag{6}
~~~

Indeed any prescribed signs extending $T$ yield the bound $R^{-w(U)}$ by comparing scores. If an underlying vertex of $U$ was removed with $T$, the event is empty.

### Sampling and compatibility

Let $Y$ count remainders all of whose underlying vertices are sampled in $W$. It has mean $\mu=M u^{b'}>(Ru)^{b'}$. For independent uniform $P,Q\in\mathcal P$, including the possibility $P=Q$, we have

~~~math
       \frac{\mathbb E Y^2}{\mu^2}
            =\mathbb E u^{-w(\bar P\cap\bar Q)}
            \le (1+2/(Ru))^s.
~~~

To see the inequality, fix $P$ and expand the product of $`1+(u^{-s_v}-1)\mathbf1_{\{v\in\bar Q\}}`$ over $v\in\bar P$. Apply (6) to each term and use $Ru\ge1$. Thus $`\mathop{\mathrm{Var}}Y\ll \mu^2 s/(Ru)`$.

Two sampled remainders are incompatible if they share an underlying vertex or if their union has a conflict. Let $Z$ count incompatible ordered pairs of **distinct** sampled remainders. The contribution of overlapping pairs to $\mathbb E Z/\mu^2$ is $O(s/(Ru))$ by the same second moment calculation, since $u^{-j}\le(1-u)^{-1}(u^{-j}-1)$ for $j\ge1$. For disjoint pairs sampling the two remainders has probability $u^{2b'}$. Given $P$, the probability that $Q$ uses a vertex conflicting with some vertex in $\bar P$ is at most

~~~math
                 2s\sum_{j\ge1}B^j R^{-j}\ll sB/R
~~~

by the conflict bound and (6). Consequently

~~~math
            \mathop{\mathrm{Var}}Y+\mathbb E Z
                       \ll \mu^2\left(\frac{s}{Ru}+\frac{sB}R\right).
~~~

Set $l=\lceil100s\ln(2s)\rceil$. From (4) we can arrange $\mu\ge8l$ and the last display at most $\mu^2/(100l)$ by taking $`C_1`$ sufficiently large. Chebyshev and Markov then give probability at least $1/2$ to

~~~math
                     Y\ge\mu/2,\qquad Z\le\mu^2/(16l).
~~~

On this event at least $l$ sampled remainders are mutually compatible. Indeed the graph of incompatibility has independent set size at least $Y^2/(Y+Z)$, by taking vertices that precede all their neighbors in a uniform ordering and applying Cauchy–Schwarz.

But their $2^l$ subset sums of readings take at most $(l+1)(2l+1)^s$ values. One specifies the number of remainders used to account for the common translation, then at most $s$ coefficients between $-l$ and $l$. This is strictly less than $2^l$ since $2l+1\le(2s)^8$ and $`8(s+1)\ln(2s)<l\ln2`$. Cancelling the common remainders of two coincident sums gives a nonempty conflict-free signed return on the sampled vertices, because the underlying sets are pairwise disjoint and compatible. This contradicts (5) and proves the extension bound.

## Connected sets and the remainder

For any subset of sites use the hypergraph of supports of primitive signed binary relations **contained in that subset**. A connected set of $s$ sites can be grown by starting from one of the $n$ sites and repeatedly adjoining the new part of an edge meeting the previous set. At each step the extension bound with parameter $s$ allows at most $R^b$ choices for $b$ new sites. Summing over compositions of $s-1$, the number of connected sets is at most

~~~math
             n\,2^{s-2}R^{s-1}
                \le n\left(\frac{C_5 s^4}{H}\ln^3(2s/H)\right)^{s-1}.
                                                                         \tag{7}
~~~

Both $D$ and $L$ are additive across disconnected components. Every signed difference reading zero splits into disjoint primitive relations by extracting nonempty minimal subrelations. Thus equal sums agree in each component and the binary support sizes multiply. For $L$ the necessary and sufficient deletion constraints are to meet every primitive support. The same argument applies to all subsets of a disconnected set using its original partition into components. Hence $`c_F(S)`$ vanishes for disconnected $S$ by inclusion-exclusion. The trivial bound $`|c_F(S)|\le s2^s`$ on $s$ sites and (7) prove (1).

For the error estimate write $`F_{<s}`$ for the truncated loss from the [packing and representative bounds](the-fraction-of-a-random-set-lost-to-subset-collisions.md#an-exponential-moment-by-packing-relations). For deletions hit only relations of size below $s$. For the loss in bits use the number of components of the word graph with equal-sum moves changing fewer than $s$ sites in place of the number of readings. By (3) there at $a=1$ and [the representative estimate (5)](the-fraction-of-a-random-set-lost-to-subset-collisions.md#representatives-for-the-short-moves),

~~~math
            0\le\mathbb E(F(I)-F_{\lt s}(I))
                       \ll n q(C_6 s^2 q/H)^{s-1}                    \tag{8}
~~~

if $`qR_{2s}\le1/2`$, upon increasing the absolute constant in $`R_{2s}`$.

Use now the hypergraph on $I$ restricted to primitive supports of size below $s$. The truncated loss is additive on its components. Indeed each permitted move splits into primitive moves on disjoint sites that are all permitted. On a component of fewer than $s$ sites the truncated loss agrees with the original one, as it does on every subset of fewer than $s$ sites. Möbius inversion therefore accounts for each such component exactly in the sum

~~~math
                       \sum_{\substack{T\subseteq I\\|T|\lt s}} c_F(T).
~~~

Every nonzero term of this sum lies within one component, since the primitive supports in $T$ all have size below $s$.

Consider a component with at least $s$ sites. Every single site and every connected subset of fewer than $s$ sites in this component can be extended to a connected set $U\subseteq I$ of size between $s$ and $2s-1$. Grow by touching edges of size below $s$ and stop at the first crossing. Charge the component loss, bounded by its size, one unit per site, and the absolute value of every term on this component in the last display to such extensions. A fixed $U$ receives at most

~~~math
          |U|+\sum_{T\subseteq U}|T|2^{|T|}\le C_7^s
~~~

in total. Each extension is connected also for the full primitive hypergraph on $U$. Thus by (7) and $`\pi_j\le q^j`$ the expected error before (8) is at most

~~~math
             C_7^s n q \sum_{j=s}^{2s-1}
              \left(\frac{C_5(2s)^4}{H}\ln^3(4s/H)\,q\right)^{j-1}.
~~~

Choosing $C$ in $`R_s`$ large enough absorbs the exponential factor, the geometric sum and (8), proving (2).

The proof controls the entire expansion through a growing order even when many short relations are present. Under [independent exclusion of short relations in a fixed band](a-single-power-removes-all-short-signed-relations.md#prescribing-the-support-rate-and-the-cost-independently), all coefficients through an arbitrarily prescribed order may vanish. In that case the direct contour estimate at the first excluded order is sharper. A positive lower bound in that regime remains open.
