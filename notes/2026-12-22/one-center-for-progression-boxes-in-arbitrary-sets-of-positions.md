# One center for progression boxes in arbitrary sets of positions

The [common differences result (7)](how-many-corrections-are-needed-for-simultaneous-multiples.md#exponentially-many-common-differences) produces many long progressions in the ordinary binary sums. We give a version with independently prescribed sets of positions for the directions. The center, output masks and initial word can all be fixed **before** those sets are specified. Even when the sets are chosen in response to the masks, one obtains a proper box, with many choices of its directions. On positions with distinct subset sums the directions can also be made sparse.

## The statement

Let $p$ be an $n$-bit prime and let $x$ have order at least $n$ modulo $p$. Use $`y_i=x^i`$ for $`0\le i<n`$, and write $\Sigma(J)$ for the binary sums on a set of positions $J$. Write $\Sigma$ for the full set and $`S=\ln|\Sigma|`$.

For $j$ independent uniform positions sampled with replacement let $`H_j`$ be the mean entropy in bits of the fair binary sum given the positions. As in the [full count estimate](from-the-variance-of-the-transition-to-the-full-count-of-sums.md#the-bound), put

~~~math
 A_n(t)=1-(1-t)\sum_{j=0}^{n-1}(H_{j+1}-H_j)t^j,\qquad
 A_n(s)=1/2,\quad 0\lt s<1,\quad b=1/\ln(1/s),\quad W=A_n(s^2)-1/4.
~~~

Take $n$ sufficiently large and $W$ sufficiently small. Let $`a_1=a_2=1`$, $`a_{i+2}=a_{i+1}+a_i`$ and

~~~math
          2\le k\le c\frac{S}{bW},\qquad M=\sum_{i=1}^k a_i=a_{k+2}-1
~~~

for a sufficiently small absolute constant $c$. There are $k$ disjoint masks $`B_i`$, an initial word with sum $z$ and a set $V$ of log size $\gg S$ with the following properties.

* From the initial word, changing just $`B_i`$ can add $`a_i w`$ for **every** $w\in V-V$. In particular

~~~math
                    z+\sum_{i=1}^k a_i(V-V)\subseteq\Sigma .          \tag{1}
~~~

* The remaining positions $R$ have $`|R|\ge n/3`$ and $`\ln|\Sigma(R)|\ge S/2`$. They also contain a set with distinct binary sums of size at least a third of the maximum possible on all positions.
* Prescribe any nonempty sets of positions $`J_1,\ldots,J_d`$ and let $r$ be their maximum overlap, the largest number of the sets containing a common position. Put $`S_j=\ln|\Sigma(J_j)|`$. If

~~~math
             \min_j S_j \ \ge\ C\big(2^d(k+r)bW+dk\big),              \tag{2}
~~~

  there are at least $`\exp(c'\sum_j S_j)`$ ordered tuples of directions $`w_j\in\Sigma(J_j)-\Sigma(J_j)`$ such that

~~~math
   \sum_{j=1}^d \{-1,0,1\}w_j\subseteq V-V,\qquad
   \boxed{\displaystyle z+\sum_{j=1}^d[-M,M]_{\mathbb Z}w_j
                    \ \subseteq\ \Sigma .}                           \tag{3}
~~~

  All $(2M+1)^d$ terms in the box are distinct. For each list of sets the directions can be taken from differences against one fixed choice of a binary word on each $`J_j`$.

Here $C,c'>0$ are absolute. In particular one can prescribe $d$ disjoint consecutive blocks of length $\lfloor n/d\rfloor$ whenever

~~~math
                           d2^dk\le c'' S/(bW)                       \tag{4}
~~~

for sufficiently small absolute $c''$. Indeed $b/n\gg(\ln\ln n/\ln n)^3$, $W\gg b/n$, and $S\ll nW$ by the [full count and transition estimates](from-the-variance-of-the-transition-to-the-full-count-of-sums.md#the-entropy-immediately-after-the-transition). Thus $bW\to\infty$, $k=o(n)$ and in (4) we have $d=O(\ln n)$. At most $d+1$ translates of any such interval cover the original interval, allowing sites beyond its ends. Translation multiplies the sums by a nonzero scalar, so $`S_j\ge S/(d+1)`$ by subadditivity. This proves (2). Every fixed dimension therefore permits $`k\gg_d S/(bW)`$. For $`0<\alpha<1`$ fixed and $W\to0$, taking $k=\lfloor W^{-\alpha}\rfloor$ allows dimension $`(1-\alpha-o(1))\log_2(1/W)`$ since $S\gg b$.

## A single law with small entropy cost

Write $\mathcal H$ for entropy in bits. Let $F(t)$ be the mean entropy of the fair binary sum on a Bernoulli mask of density $t$, given the mask. Write $Y$ for an independent full fair binary sum. We use [estimate (8) for the masks](how-many-corrections-are-needed-for-simultaneous-multiples.md#exponentially-many-common-differences),

~~~math
                    t F'(t)\ll bW\qquad(64 b/n\le t\le1).           \tag{5}
~~~

Independently leave each site in the reserve $R$ with probability $1/2$, otherwise giving it a uniform color among $2k$ colors indexed by $i=1,\ldots,k$ and a sign. Use independent fair bits and let $`X_i^+,X_i^-`$ be the sums on the color classes. Write $\mathcal C$ for the coloring. Record the vector $D$ with entries

~~~math
    X_i^++X_i^-\quad(1\le i\le k),\qquad X_2^+-X_1^+,\qquad
    X_i^+-X_{i-1}^+-X_{i-2}^+\quad(3\le i\le k).
~~~

Given $\mathcal C$ the mean joint entropy of the color sums is $2k F(t)$ with $t=1/(4k)$. Each entry of $D$ has conditional entropy at most $F(3t)$, since complementing bits absorbs minus signs up to translation, and each union of $j$ colors is a Bernoulli mask of density $jt$. The color sums are determined by $D$ and $`X_1^+`$. Since $S\ll nW$, the choice of $c$ ensures $t\ge64b/n$. Integrating (5) gives

~~~math
 \begin{aligned}
  \mathcal H(X_1^+\mid\mathcal C,D)
      &\ge F(t)-(2k-1)(F(3t)-F(t))
      \\ &\ge F(1)-O(kbW).
 \end{aligned}
~~~

Adding independent fair bits on any fixed subset of positions to $Y$ costs at most $F'(1)$ bits of entropy. Indeed the increment for position $i$ is the information on the added bit. Removing all noise except the other $n-1$ original bits increases that information by data processing. Summing these upper bounds over all sites gives $F'(1)$ by differentiation at $1$. Thus

~~~math
   \mathcal H(X_1^++Y\mid\mathcal C,D)
     \le\mathcal H(X_1^++Y\mid\mathcal C)
     \le F(1)+F'(1).
~~~

The event $`\ln|\Sigma(R)|\ge S/2`$ has probability at least $1/2$ by symmetry and $\Sigma=\Sigma(R)+\Sigma(R^c)$. A maximum set with distinct binary sums has size tending to infinity. Indeed by maximality every $`y_i`$ is a signed sum on that set, and there are $n$ distinct $`y_i`$. With probability tending to one the reserve takes at least a third of that fixed maximum set and at least a third of all sites. Thus the joint reserve conditions have probability bounded below. The entropy gain on adding $Y$ is nonnegative for every coloring and record. By averaging there is a fixed coloring and record satisfying the reserve conditions on which the conditional law of $`X_1^+`$, now denoted by the law of $X$, satisfies

~~~math
                   \mathcal H(X+Y)-\mathcal H(X)\ll kbW .            \tag{6}
~~~

Take $V$ to be its support. Independence gives $\mathcal H(X+Y)\ge F(1)$, so $`\ln|V|\ge(\ln2)F(1)-O(kbW)\gg S`$ by the [binary atom bound](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md), which gives $(\ln2)F(1)\ge S/96$.

Fix any realization of this record as the initial word, with arbitrary bits on the reserve. The two color sums in row $i$ are affine functions of $`X_1^+`$ on this record, with slopes $`a_i,-a_i`$. Replace the plus class by its bits in a realization for $v\in V$ and the minus class by its bits in a realization for $v'\in V$. The change on their union $`B_i`$ is $`a_i(v-v')`$. These replacements are independent across rows. This proves (1) and fixes the promised data.

## Independent choices of local directions

Let $`U_1,\ldots,U_d`$ be independent fair binary sums on $`J_1,\ldots,J_d`$, independent of $X$. The bits on distinct lists are independent even when positions coincide. We may also use auxiliary data $L$, independent of $X$ jointly with $`U=(U_j)_j`$, such that the $`U_j`$ are conditionally independent given $L$. In the first application $L$ is constant. Put $`T=X+\sum_j U_j`$.

Adding independent missing bits until every position occurs $r$ times can only increase the entropy of $T$. Compared to $X+Y$, the extra $r-1$ copies each cost at most $F'(1)$ by the same information argument. In nats, by (5) and (6),

~~~math
    I(U;T\mid L)=(\ln2)\big(\mathcal H(T\mid L)-\mathcal H(X)\big)
                      \le C_0(k+r)bW=:E .                            \tag{7}
~~~

Some values $L=l$, $`T=t_*`$ have conditional law of $U$ of relative entropy at most $E$ from its product law given just $L=l$. This follows by averaging the relative entropies. The conditional law is supported on

~~~math
                    A=\{u:t_*-\textstyle\sum_j u_j\in V\} .
~~~

Consequently the product law gives $A$ mass at least $e^{-E}$, since conditioning the reference law on $A$ subtracts the negative logarithm of this mass from the relative entropy.

Draw two independent copies $`U_j^0,U_j^1`$ from each of the product marginals. The probability that all $2^d$ choices of a corner belong to $A$ is at least $\exp(-2^d E)$. Indeed start with a single draw per coordinate and duplicate the coordinates one at a time. Conditional on the other coordinates, the probability of the event for the enlarged box is the square of the previous conditional probability. Averaging and Jensen give the claim.

On this event set $`w_j=U_j^0-U_j^1`$. Then $V$ contains

~~~math
                  t_*-\sum_j U_j^0+\sum_j\{0,1\}w_j .
~~~

Differences give the first inclusion in (3). The subset sums of $`a_1,\ldots,a_k`$ fill $`[0,M]_{\mathbb Z}`$ by induction, since each new coefficient is at most one plus the sum of its predecessors. Taking differences fills $`[-M,M]_{\mathbb Z}`$. In each row choose the signed digits independently for all axes and apply (1), proving the second inclusion.

Suppose each marginal given $L=l$ has maximum atom at most $`e^{-P_j}`$, with these bounds uniform in $l$. A failure of properness gives a nonzero integer relation $`\sum_j c_jw_j=0`$ with $`|c_j|\le2M`$. Since $k=o(n)$, $`2M<p`$. Fixing the other draws, the relation specifies $`U_j^1`$ for any one nonzero $`c_j`$. Therefore the probability of failure is at most

~~~math
                      (4M+1)^d \exp(-\min_j P_j).
~~~

For $`\min_j P_j\ge C_1(2^d E+dk)`$ this is less than half the corner probability, with room to spare. Fixing all $`U_j^0`$ by averaging leaves probability at least $\tfrac12\exp(-2^d E)$ of good second draws. They give distinct direction tuples for distinct value tuples and each has mass at most $`\exp(-\sum_j P_j)`$. Thus at least $`\exp(\tfrac12\sum_j P_j)`$ direction tuples work, increasing $`C_1`$ if necessary. With no auxiliary data, the [binary atom bound](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) permits $`P_j=S_j/96`$. This proves the statement.

## Short directions and primitive changes

Suppose the positions in each $`J_j`$ are dissociated, meaning that all their binary sums are distinct. Let $`m_j=|J_j|`$ and choose integers $`1\le h_j\le m_j/2`$. The same conclusions (3) hold with at least $`\prod_j\binom{m_j}{h_j}^{1/2}`$ tuples and each $`w_j`$ a signed sum of at most $`2h_j`$ positions in $`J_j`$ if

~~~math
             \min_j\ln\binom{m_j}{h_j}
                       \ge C_2\big(2^d(k+r)bW+dk\big).               \tag{8}
~~~

Indeed let $L$ consist of independent fair base words on the lists and produce $`U_j`$ by flipping exactly $`h_j`$ uniformly chosen bits of the corresponding base word. Unconditionally these words are independent and fair. Given $L$ their sums are independent with $`P_j=\ln\binom{m_j}{h_j}`$ by dissociation. The two draws in each coordinate differ on at most $`2h_j`$ positions. This proves (8).

For example let $`D_*=2^d(k+r)bW+dk`$. If every $`m_j\ge C_3 D_*`$, one can take

~~~math
               h_j=\left\lceil\frac{C_4 D_*}{\ln(m_j/D_*)}\right\rceil
~~~

with $`C_4`$ large and then $`C_3`$ sufficiently large. In fact $`\ln\binom{m_j}{h_j}\ge h_j\ln(m_j/h_j)`$, and $`\ln(m_j/h_j)\ge \tfrac12\ln(m_j/D_*)`$ in this range, using $`D_*\ge1`$.

There is a consequence even for changes required to be primitive in the product of the $k$ row groups. Fix the above masks and word. For **any** dissociated $J$ of size $`m_0\ge C_3(2(k+1)bW+k)`$ there is a nonempty signed sum $w$ on $J$ with

~~~math
            |\mathop{\mathrm{supp}}w|
                 \ll 1+\frac{kbW}{\ln(m_0/(kbW))}
~~~

such that the changes $`a_i w`$ on the $`B_i`$ can be made simultaneously and primitively. The input positions of $J$ are labels for the direction. Taking $J\subseteq R$ makes them disjoint from all the output masks. Primitivity means the individual output bit changes together with the negatives of the input terms multiplied by the vector $`(a_1,\ldots,a_k)`$ sum to zero in $`\mathbb F_p^k`$, with no nonempty proper zero subsum.

To see this, use (8) in dimension one, realizing the first inclusion of (3) by changes from the fixed word in every row. Partition this zero sum into minimal nonempty zero subsums. Take any part containing an input term. Its input terms sum to a nonzero scalar before multiplication by the coefficient vector, by dissociation. The output flips in this part give the required primitive changes with the same support bound.

## The support of all exceptional targets

Fix the same masks and initial word, and take **any** list $J$ of distinct positions. Call $i\in J$ exceptional at budget $L$ if for at least one prescribed sign there is no primitive move with that signed input at $i$ and at most $L$ further signed inputs, all at distinct other positions in $J$. The signs on these other positions can be chosen freely. Denote the exceptional set by $`E_L(J)`$.

With no limit on the corrections one has

~~~math
                   \ln|\Sigma(E_\infty(J))|\ll kbW .                \tag{9}
~~~

Indeed otherwise apply (2) and (3) in dimension one to the exceptional set. The resulting nonzero $w$ can be represented by signed inputs there with no nonempty zero subsum, by discarding zero subsums. Both $w$ and $-w$ are in $V-V$. Realize both moves separately from the same fixed output word, reversing every input sign for the second. In each move partition the zero sum into minimal zero subsums as before. For any one input position, its part gives a primitive move with its assigned sign, hence both signs are possible. This contradicts exceptionality.

In fact $`|E_\infty(J)|\ll n k bW/S`$. To see this write $`E'=E_\infty(J)`$ and let $h(A)$ denote the entropy in nats of the fair sum on $A$. It is submodular by data processing, since adding independent bits can only decrease the gain from one more bit. The sum of $h$ over all $n$ cyclic rotations of $E'$ is therefore at least $`|E'| h([0,n)_{\mathbb Z})`$, by charging each position the increment against all its predecessors. Each rotation splits into at most two ordinary translates of subsets of $E'$, hence has entropy at most $`2\ln|\Sigma(E')|`$. Now use (9) and $`h([0,n)_{\mathbb Z})\ge S/96`$. In particular, on the entire reserve the exceptional fraction is $O(k bW/S)$.

There is a quantitative version for short corrections. The maximum size of a dissociated subset of $`E_{2h-1}(J)`$ is less than $`m_0`$ whenever

~~~math
              1\le h\le m_0/2,\qquad
                    \ln\binom{m_0}{h}\ge C_5 kbW .                  \tag{10}
~~~

Otherwise use (8) in dimension one on such a subset of $`m_0`$ positions and repeat the two decompositions. This time every part containing the tested input has at most $2h-1$ others. In particular if $J$ itself is dissociated then (10) bounds the number of exceptional positions. The labels for these tests can all be drawn from the reserve. Their signs are allowed to depend on the move, with no common initial input word required.

The estimate (9) controls the sums of all exceptional powers, even if there are many more positions than the maximum size of a dissociated subset. The argument does not force a given individual power as a direction without corrections. A uniform positive lower bound on $W$ remains open.
