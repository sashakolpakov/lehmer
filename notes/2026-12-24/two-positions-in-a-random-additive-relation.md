# Two positions in a random additive relation

## The larger square root range

Use $L=\ln q$, $k=\lceil\ln L\rceil$, $Z=L/\ln L$ and the [specialized column problem](sampling-additive-relations-between-labels.md#a-bound-above-logarithmic-rank). In particular $W$ has dimension $d$ on $t$ labels, contains the powers of a nontorsion algebraic unit $\alpha$ upon specializing $T=\alpha^q$, and $`b_q=\ln M(\alpha^q)`$. Set

~~~math
                      E(k)=k^{2/3}(\ln k)^{1/3}.
~~~

**Theorem.** For each fixed $B\ge1$ and sufficiently large $q$,

~~~math
  \boxed{\begin{gathered}
       b_q/q\ge L^{-B},\quad Z\le D\le Z^2\exp(-C_B E(k)),
          \\ d\le D,\quad h(W)\le Dk^B
           \qquad\Longrightarrow\qquad t\ll_B D^2 ,
  \end{gathered}}                                                      \tag{1}
~~~

where $`C_B`$ is a sufficiently large constant. In particular $D\le Z^{2-\epsilon}$ works for every fixed $\epsilon>0$ eventually. The [binary conclusion](#binary-counts-in-the-prime-cycle) reaches the square root of the number of selected labels for all $m\le(\ln n)^{4-\epsilon}$ at large strides.

The main point is a probability estimate for a sum of independent draws conditioned to be zero. With high probability there are two positions such that revealing one and a few other positions, omitting its partner, never gives too large a likelihood ratio. The positions are selected after seeing the relation. This lets us keep one position free in the sampling argument.

## Likelihoods on subsets of a relation

Let $\mu$ be a probability law on a finite abelian group. Take $2l$ independent draws $`Y_i`$ and use $l$ plus signs and $l$ minus signs, in any order. Write $\mathcal R$ for the event of signed sum zero and

~~~math
       p=\Pr(\mathcal R)=\int|\widehat\mu|^{2l},\qquad
       \Lambda=p^{-1/l}.
~~~

The integral denotes the uniform average over characters. For a set of positions $A$ let

~~~math
       r_A=\Pr(\mathcal R\mid Y_A)/p,\qquad
       f(A)=\tfrac12|A|\ln\Lambda-\ln r_A .
~~~

The conditional law given $\mathcal R$ has density $`r_A`$ on the indicated coordinates with respect to the original product law. In particular $`r_\varnothing=1`$, and on a successful sample all these densities are positive. Fourier inversion and the power mean inequality give $`r_A\le\Lambda^{|A|/2}`$ by bounding the largest atom of the remaining signed sum.

We use integer parameters

~~~math
       l=k^3,\qquad h=\left\lfloor(k/\ln k)^{1/3}\right\rfloor,\qquad
                      \ln\Lambda\le 3k,
~~~

with $k\to\infty$. Suppose also that $`r_{\{i\}}\le k^3`$ on the support of each draw. Then conditional on $\mathcal R$, with probability $1-o(1)$ there are distinct positions $a,b$ with

~~~math
       \boxed{\displaystyle
          r_A\le \Lambda^{(|A|-1)/2}\exp(C E(k))
        \quad\text{whenever }a\in A,\ b\notin A,\quad |A|\le h.}       \tag{2}
~~~

The same pair works with the two roles reversed. The constant is absolute.

### An inequality for two differences of sets

We prove that, with conditional probability $1-o(1)$, for all $A,B$ of size at most $h$,

~~~math
      f(A\setminus B)+f(B\setminus A)
                   \le f(A)+f(B)+C_0 h\ln k.                         \tag{3}
~~~

This is an approximate form of posimodularity. Write $I=A\cap B$, $U=A\setminus B$, $V=B\setminus A$ and $i,u,v$ for their respective sizes.

Fix the values on $I$ with $`r_I>0`$. On the original product law on $U$ define the nonnegative weight

~~~math
        w_U={\bf1}_{r_U\ge e^{-k}}\sqrt{r_A/r_U},
~~~

taking it to be zero off the indicated event. Write $`\nu_U`$ for the measure of the signed sum on $U$ weighted by $`w_U`$, with no normalization. We claim

~~~math
     \int |\widehat\nu_U|^2 |\widehat\mu|^{2l-2u}
                    \le p r_I,\qquad
     \int |\widehat\nu_U|^2\le e^k r_I.                              \tag{4}
~~~

For the first integral take two independent copies of $U$ with opposite signs between the copies and $l-u$ further draws of each sign. The integral is the expectation of the two weights multiplied together on the event that this new signed sum vanishes, with zero contribution elsewhere. Bound their product by the mean of their squares. If only the first copy is fixed, the other draws have exactly the signs needed to complete the original $2l$-term relation at $U$, since the two copies together have $u$ signs of each kind. The conditional probability is $`p r_U`$. The same holds for the other copy after reversing all signs. Thus the bound is

~~~math
               p\,\mathbb E_U[w_U^2 r_U]\le p\,\mathbb E_U r_A=p r_I .
~~~

Here the fixed values on $I$ occur only in the weight. For the second bound in (4) use the squared total mass, at most $`\mathbb E_U w_U^2\le e^k r_I`$.

Interpolate (4) by Hölder with $\theta=i/(2l-2u)$. Then

~~~math
  \int |\widehat\nu_U|^2|\widehat\mu|^{2l-2u-i}
     \le p r_I (e^k/p)^\theta
     \le C p r_I \Lambda^{i/2}.
~~~

Indeed the extra log factor beyond $\Lambda^{i/2}$ is $i(k+u\ln\Lambda)/(2l-2u)=O(1)$. Use the same estimate for $V$ with $B$ in place of $A$. Fourier inversion on the unexposed slots and Cauchy–Schwarz now give

~~~math
 \begin{aligned}
  \mathbb E[w_Uw_V\mid Y_I,\mathcal R]
    &\le \frac1{p r_I}
       \int|\widehat\nu_U\widehat\nu_V||\widehat\mu|^{2l-i-u-v}
       \le C\Lambda^{i/2}.
 \end{aligned}
~~~

The fixed signed sum on $I$ contributes only a phase. The proof includes empty $U$ or $V$.

For every set of at most $h$ positions the conditional probability of $`r_U<e^{-k}`$ is at most $e^{-k}$ by the density formula. There are at most $(2l+1)^{2h}$ ordered pairs of sets in (3). Thus the truncations are immaterial with probability $1-o(1)$. Markov's inequality and a union bound give simultaneously

~~~math
              \frac{r_A r_B}{r_U r_V}
                          \le \Lambda^i\exp(C_0 h\ln k)
~~~

with conditional probability $1-o(1)$. This is (3).

### Selecting the pair

On the event of (3), a singleton has $f\ge\tfrac12\ln\Lambda-3\ln k$. Put $`\xi=C_0 h\ln k`$. Suppose every pair can be separated, in either orientation, by some set of size at most $h$ with

~~~math
            f<\tfrac12\ln\Lambda-3\ln k-h\xi .
~~~

Choose a nonempty $A$ minimizing $f$ among sets of size at most $h$. Its size is at least two. For each pair inside $A$ take such a separator $B$. If contained in $A$ it is already a proper subset. Otherwise $B\setminus A$ is nonempty and $f(B\setminus A)\ge f(A)$. Thus $A\setminus B$ separates the same pair and has $f(A\setminus B)\le f(B)+\xi$ by (3).

Now minimize over the nonempty proper subsets of $A$ and repeat. All pairs in the new set have separators in that smaller family at a cost increase of at most $\xi$ per step. Each difference used for comparison belongs to the family being minimized over. In fewer than $h$ reductions this forces a singleton below its lower bound. This contradiction proves (2), since $h\xi=O(E(k))$.

## Applying the estimate to the labels

Suppose (1) fails along a sequence with $t/D^2\to\infty$. By the [rank and sumset argument (2)–(3)](sampling-additive-relations-between-labels.md#rank-bounds-the-size-of-a-sumset), the label set $A$ satisfies

~~~math
                t\le L^{B+4},\qquad |lA|^{1/l}\ll_B D/l              \tag{5}
~~~

in $\mathbb Z/q$. Indeed use $l=k^3$ in place of $k$ in that symmetric power. Its rank is at most $\binom{d+l-1}l$ and the multiplier from the height bound is still polynomial in $L$, since $l\ll(\ln L)^3$. Also $l=o(D)$. Both bounds in (5) apply to every subset.

### Choosing the law

Work on any remaining set of $t'\ge t/2$ labels. Minimize

~~~math
                 \frac{\ln p}{2l}+k t'\sum_x\mu(x)^2
~~~

over probability measures on that set, using the $2l$-term experiment above. By Cauchy–Schwarz $`p\ge1/|lA|`$, so $`\Lambda\ll_B D/l`$ and $\ln\Lambda\le3k$ eventually. Comparison with the uniform law gives $t'\sum\mu^2=O(1)$. At every positive coordinate the derivative equals

~~~math
       r_{\{a\}}(x)+2k t'\mu(x)
                  =1+2k t'\sum_y\mu(y)^2.
~~~

Indeed fixing one draw at $x$ gives the same completion probability for any position $a$ by symmetry of the two signs. The derivatives of the objective are equal on the support by mass transfers, and averaging gives the right side. Thus $\mu(x)\ll1/t$ and $`r_{\{a\}}(x)\ll k`$. In particular (2) applies.

Conditional on $\mathcal R$, with probability $1-o(1)$ every single position has density at least $k^{-6}$ by a union bound. Choose an ordered pair $a,b$ such that this property and (2) for that pair hold with conditional probability at least $1/(8k^6)$, possible by averaging over the pairs. Write $`x=Y_a`$. For a set of at least $c t/k^7$ different $x$ of positive probability we have

~~~math
    P_x:=\Pr(\mathcal R\mid Y_a=x)\ge k^{-6}p,\qquad
    a_x:=\Pr(\text{both properties}\mid Y_a=x,\mathcal R)
                           \ge k^{-7}.                               \tag{6}
~~~

Indeed labels below the latter threshold contribute at most $k^{-7}$ in total and each label has conditional mass at most $O(k/t)$. Call the two properties together the filter.

### Independent lists

Fix $\delta>0$ sufficiently small in terms of $B$ as in [the compression of the free centers](sampling-additive-relations-between-labels.md#compressing-the-shifts-and-the-free-centers). Independently at each position except $a,b$ sample a list of

~~~math
                      R=\lfloor\delta Z/k^{14}\rfloor
~~~

independent draws from $\mu$. Given the lists and a label $x$ in (6), set $`Y_a=x`$, choose a uniform entry at each sampled position independently, and take a fresh independent $`y=Y_b`$ from $\mu$. Let $`N_x`$ be the probability given the lists that $\mathcal R$ and the filter hold. Let $`M_x`$ be the probability of two such successes with independent list indices but the **same** $y$. We claim

~~~math
  \mathbb E N_x=a_xP_x,\qquad
  \mathbb E N_x^2\le (1+o(1))a_x^2P_x^2,\qquad
  \mathbb E M_x\ll k^6 a_x P_x^2\Lambda.                             \tag{7}
~~~

For the second moment use two independent choices, including independent free draws. With no shared list indices the two tests are independent after averaging the lists. A specified pattern of $j$ shared indices has probability at most $R^{-j}$. Given the first success, for $`1\le j<h`$ the second test ignoring the filter succeeds with probability at most

~~~math
                  p\Lambda^{j/2}\exp(C E(k))
~~~

by (2) on $a$ and the shared positions. For $j\ge h$ the elementary bound is $p\Lambda^{(j+1)/2}$, at most $p(\sqrt\Lambda\exp(C' E(k)))^j$ since $\ln\Lambda\le3k$ and $k/h=O(E(k))$. Enlarge $C'$ to cover both. Thus the contribution of positive overlaps to $`\mathbb E N_x^2`$ divided by $`a_x^2P_x^2`$ is at most

~~~math
          k^{13}\left[
             \left(1+\frac{\sqrt\Lambda\exp(C'E(k))}{R}\right)^{2l}-1
                 \right]=o(1).
~~~

Here $`C_B`$ in (1) is sufficiently large that $`\sqrt D/Z\le\exp(-C_B E(k)/2)`$ dominates the losses, including all fixed powers of $k$. For $`M_x`$, also share $b$ and use $p\Lambda^{(j+2)/2}$ for every $j\ge0$. This gives at most $`a_xP_x p\Lambda(1+\sqrt\Lambda/R)^{2l}`$, proving (7).

Write $`A_x`$ for the possible values of $y$ on a successful test with the given lists. On $`|A_x|<D/k^{18}`$ we have

~~~math
                 N_x^2\ll \frac D{t k^{18}} M_x
~~~

by Cauchy–Schwarz over $y$ and the mass bound on $\mu$. Since $`\Lambda\ll_B D`$ and $`a_x\ge k^{-7}`$, (7) shows that the expected contribution to $`N_x`$ on this event is $`o(a_xP_x)`$. Cauchy–Schwarz on the complementary event with (7) gives $`\Pr(|A_x|\ge D/k^{18})=1-o(1)`$. Fix lists achieving this for at least $c' t/k^7$ of the labels in (6).

Take a maximal disjoint family of those neighborhoods and use the corresponding labels as centers. There are at most $t k^{18}/D$ centers. Assign each successful label to a center with an intersecting neighborhood, each center to itself. Sharing a value of $y$ gives the difference of the two labels as a sum of at most $4l$ signed list elements by subtracting the two relations. Discard groups of size less than $D/k^{27}$, losing at most $t/k^9$ labels.

Remove the surviving groups and repeat on the remainder until at least half the labels are covered. This takes at most $k^8$ rounds for large $k$. The combined lists use at most $2lR k^8\le2\delta Z$ entries. We have covered at least $t/2$ labels by disjoint groups of size at least $D/k^{27}$ with each within-group difference from its center a signed word of length at most $4l$ in this one set of shifts.

## Completing the rank argument

We spell out why these group parameters suffice for the [free-center argument](sampling-additive-relations-between-labels.md#how-many-centers-remain-free). Let $I$ denote the covered set, $`|I|/D^2\to\infty`$. Project $W$ to $I$. In a basis of the annihilator, replace each group of columns by their sum with weights $\alpha^{i-c}$ at specialization, where $c$ is its center. If the new kernel has dimension at least $\delta Z$, the projection and kernel estimate (8) there gives a free group with a space of admissible relations of codimension $`d_c\le3D/(\delta Z)`$ and height at most $3Dk^B/(\delta Z)$. Here

~~~math
       d_c=o(Z),\qquad d_c^2=o(D/k^{27}),\qquad
       \frac{3Dk^B/(\delta Z)}{D/k^{27}}=O_{B,\delta}(k^{B+27}/Z).
~~~

The first two assertions follow from $`D/Z^2\le\exp(-C_B E(k))`$. Thus the same [integer stride lift (3)–(5)](arbitrary-rows-at-every-large-integer-stride.md#lifting-the-labels-without-a-primality-assumption) contradicts this, since (5) bounds the group size by a fixed power of $Z/k^{B+27}$. There are fewer than $\delta Z$ free centers.

Use the [simultaneous compression and elimination (9)–(12)](sampling-additive-relations-between-labels.md#compressing-the-shifts-and-the-free-centers) with word length $4l$ replacing $4k$, in particular $`J_0=4l(2t+1)`$ there. The number of shifts and free centers is still at most $3\delta Z$. The wider words multiply the exponent bounds by at most $k^2$ and leave the inequalities (11) valid with the same exponent $10(B+10)$, since $t\le L^{B+4}$ and $l\le L$ eventually. The final contradiction there uses $`|I|/D^2\to\infty`$ and $h(W)\le Dk^B$, both unchanged. This proves (1).

## Binary counts in the prime cycle

Let $p$ be an $n$-bit prime and $x$ of order at least $n$ minimizing the [lattice cost at price one eighth](arbitrary-rows-at-every-large-integer-stride.md#all-strides-on-a-minimizing-multiplier) at that prime. Fix $`0<\eta<1`$, $`0<\epsilon<1`$. For every integer $n^\eta\le q\le n$, any $1\le m\le q$, and any set $J$ of positions in $[0,n)$ lying in $m$ classes modulo $q$, independent fair bits satisfy

~~~math
 \boxed{\displaystyle
     -\ln\max_y\Pr\left(\sum_{i\in J} B_i x^i=y\bmod p\right)
       \gg_{\eta,\epsilon}
       |J|\frac{\ln(2m)}m
                      \min\big(\sqrt m,(\ln n)^{2-\epsilon}\big).}     \tag{8}
~~~

The bound holds also for the negative log absolute Fourier average as defined in [the earlier estimate (13)](sampling-additive-relations-between-labels.md#the-bound-for-binary-sums), with the same block formulation for an arbitrary multiplier. For a square root throughout $m\le(\ln n)^{4-\epsilon}$, use (8) with $\epsilon/2$.

Indeed follow the proof of (13) with $`G_n(m)=\min(\sqrt m,(\ln n)^{2-\epsilon})`$. The price times $m$ is $O((\ln n)^3)$, $`G_n(m)/m`$ decreases, and a violating sequence again gives $`d=o(G_n(t))`$ and $`h(W)=o(G_n(t)\ln\ln n)`$. When $`G_n(t)=O(Z)`$ the same direct lift applies. Otherwise take $B=4$ and $D=\max(Z,d,h(W)/k^4)$ after passing to a subsequence with $`G_n(t)/Z\to\infty`$. We have $`D=o(G_n(t))`$, and $`(\ln n)^{2-\epsilon}\le Z^2\exp(-C_4 E(k))`$ eventually since $`\ln q\asymp_\eta\ln n`$. Thus (1) would give $t\ll D^2=o(t)$. This proves (8). The rate at $m=q$ still tends to zero.
