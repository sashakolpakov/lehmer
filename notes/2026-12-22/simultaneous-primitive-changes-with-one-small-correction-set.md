# Simultaneous primitive changes with one small correction set

At a sparse half-overlap transition, a small loss of ordinary entropy has a consequence for signed representations. One set of extra positions, much smaller than an ordinary sample, suffices to correct almost every individual target. After correction, many prescribed multiples of the same nonzero value can be realized simultaneously on disjoint random sets. All changes start from the same sampled word. The largest integer coefficient can reach $\exp(c r\ln r)$ using $r$ sets.

The starting point is the [recurrence on disjoint masks](long-progressions-in-the-binary-sums-from-disjoint-masks.md#the-recurrence-on-disjoint-sets-of-positions). Instead of finding a large set of unspecified directions, we insert bits with a common direction in a product group and differentiate in their sampling probability. This also gives a quantitative obstruction to having few signed representations at a prescribed power.

## A finite estimate

Let $`y_0,\ldots,y_{n-1}`$ be any list in an abelian group with injective doubling. Write $F(t)$ for the mean entropy in bits of the ordinary binary sum on a Bernoulli mask of density $t$, with the mask given.

Fix integers $`a_1=1,a_2,\ldots,a_r`$ for which there are $r-1$ linearly independent rows over $\mathbb Q$, with entries in $`\{0,1,-1\}`$, annihilating $`a=(a_i)_{i=1}^r`$. Here we require that adjoining the first coordinate row gives a matrix of determinant $\pm1$. Let $L$ be the maximum support size of the annihilating rows, taking $L=1$ if $r=1$. Suppose

~~~math
          0\lt rq<1,\qquad 0<\rho\lt q,\qquad rq+\rho<1.
~~~

Independently at every position assign one of the colors $1,\ldots,r$ with probability $q$ each, assign color $0$ with probability $\rho$, or leave the position unused. Call the masks $`M_1,\ldots,M_r`$ and $`R=M_0`$. Give each colored position an independent fair bit. Use $`X_i`$ for the sum on $`M_i`$ and $Z$ for the sum on $R$.

For an unused target $j$, ask for a new word on these same positions such that

~~~math
           w=y_j+Z-Z'\ne0,\qquad
           X_i'-X_i=a_iw\quad(1\le i\le r).                        \tag{1}
~~~

We require one primitive change in the product group, meaning that the vector of changes with the target term $`-a y_j`$ included is a signed zero sum with no nonempty proper zero subsum. The vector weights are $`e_i y_s`$ at sites $`s\in M_i`$ and $`a y_s`$ at sites $s\in R$, with $`e_i`$ the $i$-th coordinate vector. In particular in every row the changed terms have no nonempty zero subsum. If $`a_iw\ne0`$ this is a primitive representation of that value and its support determines the signs uniquely. When $`a_iw=0`$ the row stays unchanged.

Put

~~~math
 \begin{aligned}
      E&=F(q+\rho)-F(q)+(r-1)(F(Lq)-F(q)),
      \\ D&=nq-F(q).
 \end{aligned}
~~~

Average over a uniform target $j$ and the experiment conditional on leaving $j$ unused. Then

~~~math
      \boxed{\displaystyle
        \Pr(\text{no change satisfying (1) with primitivity})
          \le \sqrt{2\ln(2)\,E/(n\rho)}+\frac D{n(q-\rho)} .}        \tag{2}
~~~

In fact, conditional on the coloring one can choose a matching between two copies of the binary words for each target, with the right side of (2) bounding the **mean unmatched fraction**. The analogous assertion holds for $`-y_j`$. By the union bound one may require both changes from the same initial word at twice the cost. No slot is repeated, and a changed site can only take the sign allowed by its initial bit.

## Inserting a direction of the product group

First choose the masks $`M_i`$ with all other sites blank. On the blank sites independently assign color zero with conditional probability $t/(1-rq)$, for $0\le t\le1-rq$. Let $G(t)$ be the mean entropy, given all masks, of

~~~math
                   V=(X_i+a_i Z)_{i=1}^r .
~~~

We have $G(0)=rF(q)$. Record the first component and the $r-1$ prescribed linear combinations of $V$. These recover $V$ by the determinant condition. The first record has entropy $F(q+t)$ after averaging. Each combination eliminates $Z$ and has mean entropy at most $F(Lq)$, since complementing bits on the negative terms only translates the law and the participating masks are disjoint. Hence

~~~math
                   G(\rho)-G(0)\le E.                               \tag{3}
~~~

For any fixed list of weights the entropy of the sum is submodular in the sampled slots, since adding independent noise decreases the information obtained from any further bit. In particular $G$ is concave, by conditioning first on the $`M_i`$ and varying the independent inclusion probabilities on their complement. Differentiation in $t$ gives

~~~math
                    G'(\rho)=\sum_{j\lt n}\mathbb E I_j ,
~~~

where $`I_j`$ is the information in bits from a fresh fair bit on $`a y_j`$ added to $V$, conditional on the lists with $j$ unused. Indeed the factor $1/(1-rq)$ in the derivative cancels the probability that $j$ is initially blank. The remaining sites have their original law. By (3), $G'(\rho)\le E/\rho$. The mean variation distance between the law of $V$ at the given masks and its translate by $`a y_j`$ is therefore at most $`\sqrt{2\ln(2)\,E/(n\rho)}`$, by Pinsker applied to each conditional law against their equal mixture and then Jensen.

Use the [primitive transport between two fibers](../2026-12-13/primitive-switches-preserve-the-binary-fiber-marginals.md#transport-between-two-endpoint-fibers) in the product group. For each pair of sums differing by $`a y_j\ne0`$, it couples the uniform fibers with a primitive representation of their difference. By the matching theorem, edges of this type match the smaller fiber into the larger. Combining all such matchings gives unmatched fraction exactly equal to the variation distance. The nonzero difference condition is automatic for nonzero $`y_j`$ since $`a_1=1`$.

Discard the matches on which $w=0$. These have $`Z'-Z=y_j`$. Their mass is at most the overlap of the law of $Z$ with its translate by $`y_j`$, by projecting both word copies to $R$ and bounding the mass between each pair of values by the smaller marginal. For a zero target we can discard everything and use the same overlap bound of one. By the binary entropy chord the mean overlap is at most $1-F'(\rho)/n$. Here the sites other than $j$ in $R$ have independent inclusion probability $\rho$. Concavity and the bit count give

~~~math
      1-F'(\rho)/n
         \le 1-\frac{F(q)-F(\rho)}{n(q-\rho)}
         \le \frac{D}{n(q-\rho)} .
~~~

This proves (2).

## Large coefficients and long progressions

One choice is $`a_1=a_2=1`$, $`a_j=a_{j-1}+a_{j-2}`$ thereafter. The equations are triangular after the first coordinate is known, and $L\le3$. Given (1), one may independently switch any subset of the $r$ ordinary rows and keep the correction set fixed. Thus the subset sums on their union contain

~~~math
              \sum_{i=1}^r X_i + t w
                     \qquad (0\le t\le a_{r+2}-1,\ t\in\mathbb Z).
~~~

Indeed the subset sums of the Fibonacci coefficients fill that interval by induction. This works simultaneously for all successful targets with the **same starting point**.

For a larger individual coefficient use a power of two $h\ge2$ and $r=2h+1$. Take an $h$ by $h$ sign matrix $B$ with $B^{\mathsf T}B=hI$, obtained by tensoring the two by two matrix with rows $(1,1),(1,-1)$. Label the coefficients $`u_0,\ldots,u_h,v_1,\ldots,v_h`$ with $`u_0`$ the first. Impose the equations

~~~math
       u_0=1,\qquad
       v=B(u_0,\ldots,u_{h-1})^{\mathsf T},\qquad
       (u_1,\ldots,u_h)^{\mathsf T}=B^{\mathsf T}v .
~~~

Substituting for $v$ by integer row operations leaves $`u_j=h u_{j-1}`$, so the determinant is $\pm1$. Each annihilating row has $h+1$ terms. We get all of

~~~math
                       1,h,\ldots,h^h
~~~

as multipliers of the same $w$ on separate random masks. None of the $`v_i`$ vanish as integers since each is a signed sum of distinct powers of $h$ including $h^{h-1}$. This uses a growing radix as in the [many-dilate argument](many-integer-dilates-from-one-residue-class-loss.md#the-additive-input), with one common direction throughout.

## The corrected directions cannot all coincide

Fix any one of the matchings just constructed at each unused target. For a sampled initial word let $`m_w`$ count successful targets giving corrected direction $w$. Whenever $\rho\le q/4$,

~~~math
           \boxed{\displaystyle
             \mathbb E\sum_w (m_w/n)^2
                      \ll \frac1n+\frac D{nq}+e^{-c nq}.}            \tag{4}
~~~

For $n=1$ the bound is immediate. Otherwise consider two distinct targets $j,l$ conditioned to be unused. Whenever $`w_j=w_l`$ we have $`Z'_j-Z'_l=y_j-y_l`$. Each map from the initial word to its new word is injective on its domain. Thus the mass of coincidence is at most the overlap on $R$ at $`y_j-y_l`$, exactly as for the discarded matches in (2).

Take $j,l$ uniformly distinct. Add two fresh test bits $`B_j,B_l`$ on their respective weights to $Z$. The mean **joint** conditional entropy of the two test bits given the new sum and the masks is at most

~~~math
                       C D/(nq)+C e^{-c nq}.                        \tag{5}
~~~

To see this, by subadditivity and symmetry consider just $`B_j`$. The noise contains the bit at $l$, so its list outside $j$ is a uniform subset of size $1+\mathrm{Bin}(n-2,\rho)$. Compare with an ordinary Bernoulli mask of density $q/2$ outside $j$. Couple by using the same uniform ordering for the two masks. Except with probability at most $C e^{-c nq}$, the first count is no larger than the second by the binomial tail bounds, for instance by splitting at $3nq/8$ when $nq$ is large. Thus by data processing the mean conditional entropy is at most $1-F'(q/2)/n+C e^{-c nq}$. The earlier secant argument gives (5). In this comparison knowing which of the noise positions is $l$ does not change its sum law, as all noise bits are fair and independent.

Revealing the parity of the two test bits decreases their mean joint conditional entropy. On the unequal outcome, of prior probability $1/2$, one fair bit remains on the difference direction up to translation. By the binary entropy chord the mean overlap on that direction is at most twice (5). Including the diagonal $j=l$ proves (4).

## Application at an ordinary transition

Write

~~~math
            \epsilon=\frac{nq-F(q)+F(1)-F(q)}{nq}.
~~~

Suppose $nq\to\infty$, $\epsilon\to0$, and choose $r$ with $rq=o(1)$, $r\epsilon=o(1)$ and $\ln(2r)=o(nq)$. Take $\rho=q(r\epsilon)^{1/3}$ when $\epsilon>0$ and $\rho=q/(nq)$ otherwise. The unused fraction tends to one in probability. Since $E\le r(F(1)-F(q))$, (2) bounds the expected number of unsuccessful unused targets divided by $n$ by $O((r\epsilon)^{1/3}+\epsilon)$ in the positive case.

Consequently with probability tending to one the following hold for one coloring and one starting word.

* The masks $`M_i`$ all have size $(1+o(1))nq$ by binomial concentration, and $`|R|=o(nq)`$ by Markov's inequality.
* All but $o(n)$ targets admit (1), for either sign of the target. No restriction on $j$ has to be chosen before sampling. In particular this holds for all but a vanishing fraction of the sites in the middle half.
* The number of distinct corrected directions tends to infinity by (4) and Cauchy–Schwarz.

For powers there is also a uniform statement at a **prescribed** middle position. Suppose the same entropy hypotheses hold at widths $\lfloor n/4\rfloor$ and $2n$ with the same $q,r,\rho$, in the sense that $r(F(1)-F(q))=o(n\rho)$ at the shorter width and $D=o(nq)$ at the longer one. For each $`n/4\le j<3n/4`$ the failure probability conditional on leaving $j$ unused is $o(1)$ uniformly in $j$. To bound the information of the vector test, restrict to an interval of length $\lfloor n/4\rfloor$ containing $j$, at each possible offset of $j$. Restriction only increases the information by data processing, and translation of the interval scales every component by the same invertible power. Averaging the offsets gives the bound from (3) at the shorter width. For the discarded matches, the overlap on $R$ can only increase on extending the interval to length $2n$. Use the $n+1$ possible amounts of extension on the left. Their target offsets are all different, so their mean overlap is at most twice the average over the longer interval. The secant estimate for the discarded matches tends to zero there.

If uniform exponential growth fails, apply this with the [long reductions at ordinary half overlap](localization-of-the-posterior-for-ordinary-powers.md#at-the-crossings-under-failure-of-uniform-growth), using Bernoulli masks. Here $H$ is the log Mahler measure of the unit, $H\to0$, $q\sim H/\ln2$ and $nH\to\infty$. At each of the three widths $N$ just used,

~~~math
                       F_N(q)\sim F_N(1)\sim Nq .
~~~

Indeed apply the [ordinary sampling law](the-rank-of-translated-polynomial-spaces-and-entropy-of-paired-bits.md#the-sampling-theorem) at the unit with the single alphabet $`\{0,1\}`$. Given its count the mask is a uniform subset. The count divided by $Nq$ converges to one in mean square, so the entropy bound by the count permits averaging. The upper bound for $`F_N(1)`$ is the [embedding count](two-adjacent-powers-at-the-critical-sample-size.md#how-the-finite-experiment-recovers-the-limit). These equalities transfer to the prime, since we may take $n$ large enough for $`d\ln(40n)+2nH<\ln p`$ with $d$ the degree. A nonzero binary difference of width at most $2n$ has absolute norm below $p$ and cannot vanish on reduction. Use the maximum of the three $\epsilon$ values in choosing $\rho$, and take $r\to\infty$ sufficiently slowly that $r\ln(2r)=o(n)$ as well. This ensures the displayed multipliers are nonzero modulo $p$ and the Fibonacci progressions have distinct terms. In particular a prescribed central power then requires simultaneous representations on growing numbers of disjoint random masks after a correction using only a vanishing fraction of the positions in one mask.

The correction can depend on the target and on the word. Eliminating it, or showing that the resulting simultaneous primitive representations are too rare at such a density, remains open.
