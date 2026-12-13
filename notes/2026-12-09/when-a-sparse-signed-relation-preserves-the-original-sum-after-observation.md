# How much of the original sum survives when a sparse relation preserves every observation

Let the same independent fair bits be read at a target scalar $x$ and at a finite tuple of scalars $v=(v_1,\ldots,v_t)$. Write $Y=W(x)$, $V=(W(v_j))_j$ for $W(T)=\sum_{i=0}^{n-1}B_iT^i$. The observations can belong to different fields. Suppose a signed polynomial $F$ of degree $d<n$ has constant coefficient $\pm1$, has $w$ nonzero coefficients, and satisfies $F(v_j)=0$ for every $j$ and $F(x)\ne0$.

The ordinary bound below depends on the weight of one such relation and its distance from the end of the window. It is uniform in the number of observations. Let $m\ge1$ have the following property at the target. For every set $I\subseteq\{0,\ldots,n-d-1\}$ whose successive indices differ by at least $m$, all binary sums of $x^i$ for $i\in I$ are distinct. For a complex target with $|x|>1$, one can take $m=\lceil\ln2/\ln|x|\rceil$. At the largest index of a signed difference the sum of the moduli of all earlier terms is strictly smaller, including when $|x|^m=2$. A conjugate of an algebraic target can play the same role.

Let $D$ be the support of $F$. Put $\Delta=|(D-D)\setminus\{0\}|$ and $K=\min(d+1,8\max(1,\Delta))$. For any integer $s\ge K$ set
```math
 N=\left\lfloor\frac{n-d}{m+s-1}\right\rfloor,\qquad
 k=\lfloor s/K\rfloor,\qquad P=1-(1-2^{1-w})^k.
```
Then the optimal probability of guessing the original reading from all the observations satisfies
```math
 g=\sum_v\max_u\Pr(Y=u,V=v)\ \le\ (1-P/2)^N.                         \tag{1}
```
For every $0<\epsilon<1$, outside observations of total fair probability at most $\epsilon$, the conditional min-entropy is at least
```math
 -\ln\max_u\Pr(Y=u\mid V=v)\ \ge\ N\ln(1/(1-P/2))-\ln(1/\epsilon).
```
The same right side in (1), multiplied by $L$, bounds the success of any list of $L$ guesses chosen separately for each observation. When $m\ge d+1$, one can alternatively take $s=k=1$ and $P=2^{1-w}$.

## Packing disjoint changes at many possible positions

Divide the first $N(m+s-1)$ possible starting positions into intervals of length $m+s-1$, using the first $s$ positions in each interval as candidates. Selecting at most one position from each interval leaves successive selected positions at distance at least $m$.

We first reserve $k$ candidates per interval whose translated supports $i+D$ are disjoint across all reserved candidates. If $K=d+1$, the global grid of multiples of $K$ contains at least $k$ candidates per interval and their translated supports are disjoint. If $K=8\max(1,\Delta)$, split each candidate interval into $k$ parts of size $K$ and discard the remainder. Join two candidate positions if their support translates meet. Each position has at most $\Delta$ neighbors. Choose a random representative independently in each part. A conflict across two parts has probability $1/K^2$ for each given edge. It depends on at most $2K\Delta$ other edge events. The inequality $e(2K\Delta+1)\le K^2$ gives a conflict-free choice by the symmetric Lovász local lemma. Fix such a choice before drawing the word. For the alternative $s=k=1$ the grid of spacing $m$ directly gives disjoint translates. [Independent transversals and the local lemma, Proposition 2.4](https://www.ias.edu/sites/default/files/math/csdm/05-06/ploh_independent_transversals_in_locally_sparse_graphs.pdf)

On a reserved support, exactly two of its $2^w$ bit patterns can be exchanged to add or subtract $T^iF$. These are its positive and negative coefficient indicators. Their union is called active. All activity indicators are independent. In each interval containing an active candidate, keep the first active candidate. Reveal the activity indicators and all bits outside these kept supports. The information determines the choice of supports and all the observations, since the two possible orientations have equal readings at every $v_j$. Conditional on what was revealed, the orientations are independent fair bits. Every successful interval gives one such bit, and all the resulting ordinary readings are different by $F(x)\ne0$ and the property of $m$.

The number $Z$ of successful intervals is binomial with parameters $N,P$. Even with the revealed information the best guess succeeds with probability $\mathbb E[2^{-Z}]=(1-P/2)^N$. This proves (1). The conditional bound follows by Markov's inequality on the maximum posterior probability, whose mean is $g$.

## Limit at a target close to the unit circle

Suppose $h=\ln|x|\downarrow0$, $nh\to\infty$, $d=o(n)$ and
```math
                       K 2^{w-1} h\longrightarrow0 .
```
Choose $m=\lceil\ln2/h\rceil$ and $s=\lceil\sqrt{m K2^{w-1}}\rceil$. Then $s/m\to0$ and $k2^{1-w}\to\infty$. Thus $P\to1$, $N\sim n/m$ and (1) gives $-\ln g\ge(1-o(1))nh$. The very same lower bound holds on all observations outside fair mass $\exp(-\sqrt{nh})$, with the vanishing error enlarged. Since $K\le8\max(1,w(w-1))$, the condition $w^2 2^w h\to0$ suffices regardless of the gaps in the polynomial. The number of pinned readings can grow. For a Salem target in a regime where its ordinary support has size $\exp(nh+o(nh))$ this rate is sharp.

The argument works directly in a prime field whenever the stated separated-position property holds there. For a specific algebraic integer $\alpha$ reducing to $y$ at a degree-one prime over $p$, a sufficient condition to transfer all ordinary word comparisons is
```math
          n^{[\mathbb Q(\alpha):\mathbb Q]}M(\alpha)^{n-1}<p .
```
Indeed a nonzero signed difference has absolute norm at most the left side and cannot vanish under reduction. This also preserves $F(y)\ne0$. The observed relations may be checked directly in the finite field. For any fixed Salem number $1<\alpha<2$, this transfer condition holds at every sufficiently large reducing prime at $n=\lfloor\log_2p\rfloor$. The bound still depends on $h$. Uniform exponential growth at an arbitrary high-order prime multiplier requires additional information.

For the converse criterion for positivity of the prediction exponent with an arbitrary finite relation, see [prediction from powered readings](how-well-the-other-power-readings-can-predict-the-original-fair-sum.md).

## Removing the overlap factor at arbitrary spans

In the limit above, the weaker hypothesis $2^w h\to0$ already gives the same lower bound $(1-o(1))nh$ for the optimal prediction exponent $-\ln g$ and for the min-entropy at typical observations. The support can have arbitrary gaps subject to $d=o(n)$. More generally, suppose the separated-position property holds in any field, $m\to\infty$, $n/m\to\infty$, $d=o(n)$ and $m q\to\infty$ for $q=2^{1-w}$. Then
```math
                 -\ln g\ \ge\ (1-o(1))\frac{n}{m}\ln 2.                \tag{2}
```

First we bound the lower tail of the number $X_A$ of active starts in any fixed set $A$. Its mean is $\mu=q|A|$. For each positive shift $l$ let $r_l=|D\cap(D+l)|$. The sum of the $j$ largest $r_l$ is at most $\sum_{i=1}^w\min(j,w-i)$, since the $i$th smallest element of $D$ has at most that many larger neighbors at the specified $j$ distances. Thus the decreasing list of overlap sizes is majorized by $(w-1,w-2,\ldots,1,0,\ldots)$, with equal total sums. Applying convexity to $2^r-1$ gives
```math
            \sum_{l>0}(2^{r_l}-1)\le 2^w-w-1.
```
If $r_l>0$, fixing one active orientation allows at most one orientation at the second start, which requires $w-r_l$ fresh bits. The joint activation probability is at most $q2^{r_l-w}$. Summing over unordered overlapping pairs in $A$ gives at most $2\mu$ by the preceding bound and $2^r\le2(2^r-1)$ for $r\ge1$. The maximum sum of marginal activation probabilities over a dependency neighborhood is at most $q w(w-1)\le2$.

Independently keep each start with probability $\theta$. On this thinned family the mean is $\theta\mu$, the joint-probability sum over edges is at most $2\theta^2\mu$ and the maximum neighborhood sum is at most $2\theta$. The Janson–Suen inequality for the probability of zero occurrences yields
```math
       \mathbb E(1-\theta)^{X_A}\le \exp(-\theta\mu+2\theta^2\mu e^{4\theta}).
```
For $0<\eta<1$ take $\theta=\eta/16$ and apply Markov's inequality, using $-\ln(1-\theta)\le\theta+\theta^2$. This gives $\Pr(X_A\le(1-\eta)\mu)\le\exp(-c\eta^2\mu)$ with an absolute $c>0$. [Janson–Suen inequality, Theorem 8](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v23i1p51/pdf/#page=13)

Use the same $N$ candidate intervals as above with $s=\lceil\sqrt{m/q}\rceil$ and write $\lambda=sq$, $\delta=\lambda^{-1/6}$ and $a=(1-\delta)\lambda$. Scan the intervals in order. In each, choose uniformly among active candidates disjoint from all previously chosen supports when their count is at least $a$. Skip the interval otherwise. This randomized assignment can depend on the entire word.

Fix a proposed output of the assignment with $b$ skips and $k=N-b$ specified starts. Its probability conditional on any fixed word is at most $a^{-k}$. A realizable output has disjoint supports at its $k$ starts. All must be active, an event of probability $q^k$. In the skipped intervals take the deterministic set $A$ of candidates disjoint from *all* these specified supports. It has at least $bs-k|D-D|$ starts. Its activity count is independent of the event that the specified starts are active. Every candidate in $A$ avoided the earlier chosen supports when its interval was processed. Therefore this proposed output requires $X_A\le ba$.

For $b\ge\delta N$, we have $|A|\ge(1-\delta/2)bs$ for all sufficiently large $\lambda$, since $q|D-D|\le3$. Consequently $ba\le(1-\delta/2)q|A|$. The lower tail bound, the conditional $a^{-k}$ bound and independence show that the probability of this particular assignment is at most $a^{-k}q^k\exp(-c'\delta^2 b\lambda)$. There are at most $\binom Nb s^k$ assignments of its size. Summing for $b\ge\delta N$ gives $\exp(-\omega(N))$, since $sq/a=1/(1-\delta)$ and $\delta^3\lambda\to\infty$.

Finally fix any predictor and an assignment with $b<\delta N$. There are at most $2^{n-wk}$ assignments to the bits outside the selected supports. For each, all $2^k$ possible active orientations agree on the observations and have distinct target readings. At most one can be guessed correctly. The joint probability of correct guessing and this assignment of starts is at most $2^{-wk}a^{-k}$. This counting step allows the randomized selection rule itself to depend on the orientations. Summing over starts bounds the success contribution by
```math
          \sum_{b<\delta N}\binom Nb [2(1-\delta)]^{-(N-b)}
                    \le \exp[-(\ln2-o(1))N].
```
Combining the two ranges proves (2), since $s=o(m)$ and $N\sim n/m$. Markov's inequality gives the corresponding estimate on every observation outside mass $\exp(-\sqrt{n/m})$. The condition $mq\to\infty$ means that the expected number of available changes in a target spacing tends to infinity. When $mq\to0$, the expected number in the entire window is at most $nq=o(n/m)$, bounding how many bits this single-pattern selection can supply.

## A finite exponent and a matching obstruction from one powered reading

There are absolute constants $c,C>0$ such that at every width and for every weight the same argument yields
```math
        -\ln g\ \ge\ c\left\lfloor\frac{n-d}{m+C2^w}\right\rfloor-C .
```
Indeed take $s=\lceil\lambda_0/q\rceil$ with an absolute sufficiently large $\lambda_0$, and use fixed small relative threshold and skip fractions in the preceding proof. For example take $\delta=1/100$ for both. The small-skip binomial sum decays exponentially in $N$ since the binary entropy of $\delta$ is smaller than $(1-\delta)\ln(2(1-\delta))$. The large-skip sum does too upon taking $\lambda_0$ sufficiently large. This bounds $g$ by twice an exponential and proves the claim.

The weight term can already be necessary for one powered observation of an algebraic unit. For $r=w-1\ge2$, let $\beta\in(1,2)$ be the positive root of $F(T)=T^r-T^{r-1}-\cdots-1$. Observe at $v=\beta$ and take $x=\beta^{1/j}$ for any integer $j>1$. Then $v=x^j$, and $F(v)=0$ while $F(x)\ne0$ since $F$ has only one positive root. The binary sums at $v$ have at least $\beta^n$ distinct endpoints. Indeed the two maps with contractions $1/\beta$ and digits $0,1$ cover the full interval between their fixed points. At depth $n$ the number of distinct equal-length intervals required to cover it is at least $\beta^n$. Word reversal identifies the number of prefixes with the number of readings at $\beta$. Assigning a single represented target to each distinct observation guesses at least one input word per observation, so
```math
              -\frac{\ln g}{n}\le\ln(2/\beta)=(1+o(1))2^{-w}.
```
The identity $2-\beta=\beta^{-r}$ proves the asymptotic: $\beta$ is at least the golden ratio, so $r(2-\beta)\to0$ and $\beta^{-r}\sim 2^{-r}$. Choosing $j\sim2^{w-2}$ gives $\ln x\sim4(\ln2)2^{-w}$. Thus bounded $2^w\ln x$ permits a fixed loss from the full real expansion rate. This family consists of radicals of multinacci numbers.

The example also works at each sufficiently large reducing prime for a fixed pair $r,j$ at the original width. For $1<R<\beta$, $R^r(2-R)>1$ by the derivative and the two endpoint values. On $|T|=R$, Rouché's theorem applied to $(T-1)F(T)=T^r(T-2)+1$ puts all roots other than $\beta$ in $|T|\le1$ after taking $R\downarrow1$. Thus $M(\beta)=\beta<2$. The observed endpoint partition transfers by the norm estimate, and one successful guess per represented observation gives the same upper bound. This tests sharpness for the general conditional prediction question. A uniform lower bound on the ordinary support at every eligible multiplier remains open.

## A direct comparison with the ordinary entropy in the prime group

There is a different conclusion which needs only $F(x)\ne0$ at the target and $F(v_j)=0$ at the observations. It applies in particular to arbitrary $x\in\mathbb F_p^\times$, without any separation assumption or algebraic lift. For Shannon entropy,
```math
    H(W(x)\mid V)\ \ge\ \frac{2^{1-w}}{\min(d+1,|D-D|)}
                  H\!\left(\sum_{i=0}^{n-d-1}B_i x^i\right).           \tag{3}
```
Thus a single return of bounded weight and span at most $(1-\eta)n$ leaves a fixed fraction of the actual ordinary entropy after all observations, uniformly in $p$. Indeed subadditivity across at most $\lceil n/(n-d)\rceil$ blocks bounds the full ordinary entropy by that many times the entropy on the right.

To prove (3), color the starts with at most $\min(d+1,|D-D|)$ colors so overlapping translates receive different colors. Either residue classes modulo $d+1$ or greedy coloring of the overlap graph achieves the bound. For a class $C$ write $f(C)=H(\sum_{i\in C}B_i x^i)$. At least one color has $f(C)$ at least the full entropy of the starting positions divided by the number of colors, by subadditivity. Fix that color and expose all bits outside its translates, the activity indicators, and the full patterns at inactive translates. This determines $V$. The remaining target uncertainty conditional on this information is exactly $f(R)$ for the set $R$ of active starts in the color. The signs at active translates are independent fair choices, and the common nonzero scalar $F(x)$ preserves entropy.

For independent group-valued summands, $f$ is submodular. The increment from adding a summand $Z$ to a partial sum $S$ is $I(Z;Z+S)$. Adding further independent summands to $S$ decreases this by data processing. Order the positions in $C$ arbitrarily and telescope $f(R)$ in that order. Whenever a position is retained its increment is at least its increment after the full preceding set. Each position is retained with probability $2^{1-w}$. Taking expectations gives $\mathbb E f(R)\ge2^{1-w}f(C)$, as required.
