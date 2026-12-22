# How many corrections are needed for simultaneous multiples

We bound the number of positions actually changed in the correction set of the [simultaneous representation problem](simultaneous-primitive-changes-with-one-small-correction-set.md#a-finite-estimate). The proof counts ways of flipping hard positions. The same argument forces many short corrections even when some lists of bits have very uneven probabilities conditional on the sum.

## The result for powers

Take the first $n$ powers $`y_j=x^j`$ at an $n$-bit prime with $`\mathop{\mathrm{ord}}_p(x)\ge n`$. Use the [ordinary generating polynomial](from-the-variance-of-the-transition-to-the-full-count-of-sums.md#the-bound). Explicitly $`H_k`$ is the mean entropy in bits of a fair binary sum on $k$ independent uniform positions with replacement, given the positions, and

~~~math
    A_n(s)=1-(1-s)\sum_{k=0}^{n-1}(H_{k+1}-H_k)s^k=\tfrac12,\quad
    b=1/\ln(1/s),\quad W=A_n(s^2)-\tfrac14 .
~~~

Let $`a_1=1,a_2,\ldots,a_r`$ be integers. Assume that the first coordinate row and $r-1$ rows perpendicular to $a$ with entries in $`\{0,1,-1\}`$ form a matrix of determinant $\pm1$. Let $L$ be the maximum number of entries used in any of the latter rows, with $L=1$ for $r=1$. Choose

~~~math
  \sqrt W\le\eta\le1,\qquad q=(\ln2+\eta)b/n,\qquad
  \delta=rW(\eta^{-1}+\ln(2L)),\qquad \rho=\sqrt\delta\, b/n .
~~~

Assume $W$ and $\delta$ sufficiently small and $n$ sufficiently large. Independently at every site assign one of $r$ colors with probability $q$ each, color zero with probability $\rho$, and otherwise leave the site unused. These probabilities fit since $b/n\ll W$. Write $`M_i`$ for the masks of the first $r$ colors, and $R$ for the mask of color zero. Choose independent fair bits on all colored sites. Write $`X_i`$ for the sum on $`M_i`$ and $Z$ for the sum on $R$.

For an unused site $j$ ask for changes on those masks with

~~~math
                w=\pm y_j+Z-Z'\ne0,\qquad
                    X_i'-X_i=a_i w\quad (1\le i\le r).               \tag{1}
~~~

The sign can be prescribed. The move must be primitive in the product group as in the linked problem. In each row with $`a_i w\ne0`$ the changed bits then give a signed representation of $`a_i w`$ with no nonempty zero subsum. We bound the number of changed bits of $R$ alone.

The expected fraction of all $n$ positions that are unused and fail for either sign is $O(\delta^{1/4})$ when we allow at most

~~~math
                 \boxed{\displaystyle
                  C\frac{b\delta}{\ln(1/\delta)}}           \tag{2}
~~~

changes on $R$. Here $C$ is absolute. The bound uses a single common coloring and initial word. The choice of changes can depend on the target and the sign.

If $\delta\to0$, the same bound (2) gives success at all but $o(n)$ positions with probability tending to one. Indeed the colored fraction tends to zero as well. All $`M_i`$ then have size $(1+o(1))nq$ and $`|R|=(1+o(1))b\sqrt\delta`$ with high probability by binomial concentration. Here $b/n\gg(\ln\ln n/\ln n)^3$ and $W\gg b/n$, so $b\delta\to\infty$ and $\ln(2r)=o(b)$.

Two choices of coefficients are useful.

* Fibonacci coefficients $`a_1=a_2=1`$, $`a_i=a_{i-1}+a_{i-2}`$ use $L\le3$. We can take **any** $r$ with $rW\to0$, and even choose $\eta\to0$ slowly enough to keep $\delta\to0$. For each successful target the full ordinary support then contains the progression $`\sum_i X_i+t w`$ for $`0\le t<a_{r+2}`$. All such progressions have the same starting point.
* For $r=2h+1$ and $h$ a power of two, the [sign matrix construction](simultaneous-primitive-changes-with-one-small-correction-set.md#large-coefficients-and-long-progressions) gives $L=h+1$ and includes all $1,h,\ldots,h^h$ among the coefficients. This works whenever $rW\ln(2r)\to0$.

The progressions at nonzero steps have distinct terms and the indicated powers of $h$ do not vanish modulo $p$, since $r\ln(2r)=o(n)$ in these regimes.

## Two entropy estimates for the masks

Let $F(t)$ be the mean entropy in bits of the fair binary sum on a Bernoulli mask of density $t$, with the mask known. We need

~~~math
 \begin{aligned}
   n\rho-F(\rho)&\ll bW,
   \\ F(q+\rho)-F(q)+(r-1)(F(Lq)-F(q))&\ll b\delta .
 \end{aligned} \tag{3}
~~~

For $m=\lceil nt\rceil\le n$,

~~~math
             F(t)\ge H_m-\binom m2/n-\sqrt m-1 .
~~~

Indeed deleting all but one occurrence of each position in the independent draws costs at most the expected number of equal pairs. Given its size the remaining set is uniform. Extend it to a uniform $m$-set, which only increases entropy. Replacing that size by a binomial count of mean $nt$ costs at most $\sqrt m+1$ by a nested coupling. For $t=\rho,q$ the combined error is $O(bW)$ since $W\gg b/n\gg(\ln\ln n/\ln n)^3$.

Write $Y$ for the variable with generating polynomial $`A_n`$. For $m=\lceil n\rho\rceil$ the event $`Y<m`$ has probability $O(W)$ since $m/b$ stays strictly below $\ln2$. Hence $`H_m=\mathbb E\min(Y,m)\ge m-O(bW)`$. For $m=\lceil nq\rceil$ we have

~~~math
                         H_m\ge b\ln2-C bW/\eta .
~~~

Indeed $`H_{\lceil16b\rceil}=b\ln2+O(bW)`$ by [centering at the half level](from-the-variance-of-the-transition-to-the-full-count-of-sums.md#the-entropy-immediately-after-the-transition). For $\ln2+\eta\le t\le17$, the event $Y>bt$ has probability at most $CW/(t-\ln2)^2$ by the variance of $e^{-Y/b}$. Integrate over this interval to bound the difference of the two truncated means.

For the upper estimate at $t=q+\rho$ or $Lq$, both at most $1/2$, take a Poisson count of mean $\lambda=\max(32b,2nt)$ of independent uniform positions. The occupied positions form a Bernoulli mask of density $1-e^{-\lambda/n}\ge t$. Disclosing extra bits at repeated positions and using concavity of $`H_k`$ gives $`F(t)\le H_{\lceil\lambda\rceil}`$. Therefore the [entropy tail bound (6)](from-the-variance-of-the-transition-to-the-full-count-of-sums.md#every-position-has-a-long-side) yields

~~~math
                  F(t)\le b\ln2+C bW\ln(2L).
~~~

Together the estimates give (3).

## Counting flips that no primitive move can make

Fix the coloring $\mathcal C$. Write $U$ for the word on $R$, $`N=|R|`$, and

~~~math
                      V=(X_i+a_i Z)_{1\le i\le r}.
~~~

A change preserving $V$ is a signed zero sum of the changed vector weights $`e_i y_j`$ on $`M_i`$ and $`a y_j`$ on $R$. Call a nonempty such change primitive if no nonempty proper subcollection of its changed terms sums to zero. Every change preserving $V$ is a disjoint union of primitive ones, by repeatedly extracting a minimal zero subsum.

Fix an integer $l\ge1$. For each complete sampled word mark a position $j\in R$ if there is **no** primitive change through $j$ preserving $V$, changing at most $2l$ bits on $R$, and changing the scalar sum $Z$. Write $T$ for this set of marked positions. It can depend on the entire initial word.

From the marked positions choose any subset $B$ of size at most $l$ and flip its bits in $U$, obtaining an auxiliary word $`U^*`$. We claim that

~~~math
               (\mathcal C,V,U^*)\quad\text{determines }Z .          \tag{4}
~~~

To prove this, suppose two choices of initial words and subsets give the same data. Their difference is a change preserving $V$, touching at most $2l$ correction sites. Every differing correction site was marked in at least one of the two initial words. Decompose the difference into primitive changes. If some constituent changes the scalar sum on $R$, then any correction site it touches admits exactly the prohibited primitive change, in either direction from the corresponding initial word. This is impossible. All constituents therefore preserve $Z$, proving (4).

Now choose $B$ uniformly from the allowed subsets at each initial word. Since $`U^*`$ takes at most $2^N$ values given the coloring, (4) and the entropy chain rule give

~~~math
 \begin{aligned}
   \mathbb E\log_2\sum_{j=0}^l\binom{|T|}{j}
       &\le \mathsf H(U^*\mid Z,V,\mathcal C)
       \\ &\le n\rho-\mathsf H(Z\mid V,\mathcal C)
       \\ &=n\rho-F(\rho)+\mathsf I(Z;V\mid\mathcal C).
 \end{aligned}                                                       \tag{5}
~~~

For the first line condition further on the initial word. Distinct choices of $B$ give different $`U^*`$. The mutual information in the last line equals $\mathsf H(V\mid\mathcal C)-rF(q)$ since the other masks are conditionally independent of $Z$. The [integer row argument](simultaneous-primitive-changes-with-one-small-correction-set.md#inserting-a-direction-of-the-product-group) bounds it by the second left side in (3). Thus the expected logarithm in (5) is $O(b\delta)$.

## Concentration at a sampled sum

To retain the logarithm in (2) with an absolute constant we use the information in a sampled word as well as its mean. Define

~~~math
        \mathcal L=N+\log_2\Pr(Z\mid V,\mathcal C)
                    =N-C_Z-C_X+C_V ,
~~~

where the conditional mass is evaluated at the actual $Z$, and $`C_Z,C_X,C_V`$ are the negative binary log masses of the sampled sums $`Z,(X_i)_{i=1}^r,V`$ given the coloring. Indeed $Z$ and the tuple $`(X_i)`$ are independent given the coloring, and $Z,V$ together determine this tuple. By the calculation in (5), $\mathbb E\mathcal L\ll b\delta$.

We have $`\mathop{\mathrm{Var}}\mathcal L\ll n`$ uniformly in the number of rows. Regard each site as one independent variable consisting of a color and a bit. For each of the three sums, resampling one site changes its negative log mass by the difference of two increments on the list with that site omitted. Each increment is either zero or one plus the binary logarithm of the posterior probability of the actual fair bit. Conditional on the observation the probability of selecting a bit of posterior mass below $u$ is at most $2u$, so the increments have bounded second moment uniformly in the fixed labels. This is the [independent replacement argument](matching-ordinary-entropy-with-one-bit-on-several-random-weights.md#a-one-sided-estimate-at-ordinary-counts), now applied to vector sums. The term $N$ changes by at most one as well. Thus for a sufficiently large absolute $`C_0`$,

~~~math
            \Pr(\mathcal L>C_0 b\delta)\ll n/(b\delta)^2.
~~~

Take $l=\lceil A b\delta/\ln(1/\delta)\rceil$ with $A$ a large absolute constant, and $t=\lceil b\delta^{3/4}\rceil$. At fixed $\mathcal C,V$, each value of $Z$ with at least one realization having $`|T|\ge t`$ has at least $\binom tl$ different encodings $`U^*`$. The sets of encodings are disjoint across such values of $Z$ by (4). Hence there are at most $2^N/\binom tl$ such values. Those also satisfying $`\mathcal L\le C_0 b\delta`$ have individual conditional probability at most $`2^{C_0 b\delta-N}`$. Since $\ln(t/l)\ge\tfrac18\ln(1/\delta)$ for sufficiently small $\delta$ and $\binom tl\ge(t/l)^l$, choosing $A$ sufficiently large gives

~~~math
       \Pr(|T|\ge t)\ll n/(b\delta)^2+2^{-c b\delta}.
~~~

## Returning to an unused target

Using $`|T|\le N`$ and $`\mathbb E|N-n\rho|\le\sqrt{n\rho}`$ yields

~~~math
  \frac{\mathbb E|T|}{n\rho}
     \ll \delta^{1/4}+n/(b\delta)^2+2^{-c b\delta}+(n\rho)^{-1/2}
     \ll \delta^{1/4}.                                               \tag{6}
~~~

The last bound follows from $b/n\gg(\ln\ln n/\ln n)^3$ and $\delta\ge W\gg b/n$.

The left side is the probability of marking a uniform site conditional on its receiving color zero. The rest of the coloring and bits have the same law as when this site is left unused. Insert it temporarily in $R$ with an initial fair bit. Whenever it is unmarked we can change this bit in a primitive move with nonzero change of the total on the augmented $R$. Removing this site from the two words gives (1) on the original masks. Its initial bit specifies the sign, since an initial one contributes $`+y_j`$ to the old sum minus the new sum, and an initial zero contributes $`-y_j`$. The other changes on $R$ use at most $2l-1$ positions. The probability of failure for at least one sign is at most twice the marking probability, averaged over sites. Multiplying by the probability of being unused only lowers the resulting estimate for the expected fraction.

We have $2l-1\le C b\delta/\ln(1/\delta)$, proving (2). For the high probability conclusion apply Markov's inequality. The same masks and initial bits work for all successful sites, although their primitive moves need not be disjoint from one another.

The logarithmic saving in (2) comes from the number of subsets of the marked positions. It would suffice for the original growth problem to rule out the resulting simultaneous moves at a fixed small relative cost for all sufficiently many rows. The present bound still permits corrections of unbounded size in absolute terms.

## Exponentially many common differences

A second application controls the size of an entire set of progression steps. Let $\Sigma$ be the set of ordinary binary sums and $`S=\ln|\Sigma|`$. There are absolute $c,c'>0$ such that for sufficiently small $W$ and sufficiently large $n$ we can take

~~~math
                  k=\left\lfloor\frac{cS}{bW}\right\rfloor
                         \gg\frac1W
~~~

and find a set $`V_0\subset\mathbb F_p`$ and a residue $z$ with

~~~math
          \boxed{\displaystyle
             z+\sum_{i=1}^k a_i V_0\subseteq\Sigma,\qquad
                          \ln|V_0|\ge c'S,}                         \tag{7}
~~~

where the $`a_i`$ are the Fibonacci coefficients. The choices from $`V_0`$ in the different summands are independent. Thus $\Sigma$ contains progressions of length $`a_{k+2}`$ with every step $v-w$ for $`v,w\in V_0`$. Indeed use $v$ on a subset of rows with prescribed coefficient sum and $w$ on the other rows. The terms are distinct at each nonzero step since $k=o(n)$ by the lower bounds on $b,W$. This estimate is useful when the transition has small variance, including the range $W=O(S/n)$ where $k\asymp n/b$ as $W\to0$ by [the full count estimate](from-the-variance-of-the-transition-to-the-full-count-of-sums.md#the-full-digit-range).

Here is the proof. First, with $`t_0=64 b/n`$ we have

~~~math
                  t F'(t)\ll bW\qquad(t_0\le t\le1).                \tag{8}
~~~

The interval is nonempty for small $W$. The comparison with independent draws in (3) gives $`F(t_0)\le b\ln2+O(bW)`$ and $`F(t_0/2)\ge b\ln2-O(bW)`$ by (4) and (6) of [the entropy estimate](from-the-variance-of-the-transition-to-the-full-count-of-sums.md#every-position-has-a-long-side). For the lower bound, extending from $16 b$ to $32 b$ can only raise $`H_m`$. Deleting repeats and replacing the count by a binomial still cost $O(bW)$. Thus concavity gives $`t_0 F'(t_0)\ll bW`$.

For a fixed position $i$ test a fresh bit there against the random mask on all **other** sites. Write $`I_i^*(t)`$ for its mean information and $`R_i^*(t)`$ for the mean squared posterior sign. The sum of the $`I_i^*(t)`$ is $F'(t)$ by differentiating the mask probabilities. Sorting the sites in either order as in [the long side bound](from-the-variance-of-the-transition-to-the-full-count-of-sums.md#every-position-has-a-long-side) gives $`I_i^*(t_0)\le2F(t_0)/(n t_0)`$. In fact each site $j\le i$ in increasing order contributes at least $`t_0 I_i^*(t_0)`$ by translating the preceding interval to end just before $i$ and restoring the remaining noise. Decreasing order treats $j\ge i$. Thus $`R_i^*(t_0)\le 2\ln(2)I_i^*(t_0)\le1/2`$. The [two-density prediction inequality (5)](../2026-12-19/a-discrete-stam-inequality-for-one-bit-prediction.md#two-retention-levels) yields

~~~math
               R_i^*(t)\le 2(t_0/t)R_i^*(t_0)
                            \qquad(t\ge t_0).
~~~

Sum and use the comparison with information to get (8).

By the [full count bound (2)](from-the-variance-of-the-transition-to-the-full-count-of-sums.md#the-bound), $S\ll b(1+W\ln(2n/b))$ and $S\gg b$. Hence $`1/k\ge t_0`$ if $c$ is sufficiently small, since $b/n\ll W$. Also $k\ge3$ at small $W$. Integrating (8) gives

~~~math
      F(1)-F(1/k)\ll bW\ln k,\qquad F(3/k)-F(1/k)\ll bW .
~~~

The [disjoint mask recurrence (3)](long-progressions-in-the-binary-sums-from-disjoint-masks.md#the-recurrence-on-disjoint-sets-of-positions) now gives the inclusion in (7) with $`\ln|V_0|\ge(\ln2)F(1)-CkbW`$. Finally $(\ln2)F(1)\ge S/96$ by the [binary atom and support inequality](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md). Taking $c$ sufficiently small proves (7).

There is a stronger size conclusion when $b/n\to0$ and $W\ln(n/b)\to0$. In that case $S\sim b(\ln2)^2$ and $(\ln2) F(1)\ge b(\ln2)^2-O(bW)$ by the bound for $`F(t_0)`$. Hence for any fixed $`0<\epsilon<1`$ one can take $`k=\lfloor c_\epsilon/W\rfloor`$ in (7) with $`\ln|V_0|\ge(1-\epsilon)S`$. The set of steps then has log size at least $(1-\epsilon)S$ since it contains a translate of $`V_0`$. Holding $w$ fixed gives a common starting point for the steps $v-w$ as $v$ varies over $`V_0`$. Only $v=w$ gives a zero step.

Thus a uniform upper bound on the number of rows in (7) for one sufficiently small absolute $c'$ would force uniform exponential growth. The available lower bounds on that number still permit it to diverge.
