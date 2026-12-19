# Many separated orientations on one sparse support

The [primitive-return count](primitive-returns-beyond-an-exponential-weight-cutoff.md) forces many different supports. Here we obtain exponentially many orientations on **one** support. They differ across a common set of large gaps and in their readings along many power strides. The orientations themselves are signed returns. Each pair gives two disjoint returns containing primitive parts that cross the gaps.

## The two widths and the common gaps

Take an odd prime $p$, $n=\lceil\log_2 p\rceil$ and $x$ of multiplicative order at least $n$ modulo $p$. Put $F=[0,n)\cap\mathbb Z$. All intervals of sites below consist of integer positions. For $A\subseteq F$ let $Y_A$ be the number of distinct subset sums of the $x^i$ with $i\in A$. Put

~~~math
       S=\ln Y_F,\qquad a=S/n,\qquad L=\ln(1/a),\qquad
       \Delta=\min_{q\ge2}\left(S-\frac1q
              \ln\left|\left\{\sum_{i=0}^{n-1} b_i x^{qi}:b_i\in\{0,1\}\right\}\right|\right).
~~~

Write $H_n$ for the least positive log Mahler measure of a nontorsion unit of degree at most $n$. Assume $a\le5H_n/4$ and fix $0\lt\epsilon\lt1/10$. Take $a$ sufficiently small depending on $\epsilon$. Constants denoted by $c,C$ may depend on $\epsilon$ and may change between statements.

A signed return on $A$ is a vector $`v\in\{-1,0,1\}^A`$ with $\sum_i v_i x^i=0$. Its weight $|v|$ is the size of its support. A nonzero return is primitive if no nonempty proper subsum with the given signs vanishes. Write $Z_A(y)=\sum_v y^{|v|}$ over all signed returns on $A$, including zero. Use the original parameters

~~~math
 \begin{aligned}
     \tau&=\epsilon/8,\qquad z=(1+\tau)a/2,
     \\ W&=\min\{1\le j\le n:\ln Z_{[0,j)}(z)>\tau aj/8\}-1,
     \\ N&=\min\{1\le j\le n:\ln Z_{[0,j)}(z)\ge7\tau aj/8\},
     \\ D&=\tau W/16,\qquad U=(1+\epsilon)aN,
     \\ T&=\exp\!\left(c_1\max\left\{(aL)^{-1/3},
                       \frac{LW}{na^{1/3}},\frac{LWa^{2/3}}{\Delta}\right\}\right)
 \end{aligned}
~~~

with $c_1>0$ sufficiently small as in [the gap bound and the improved cutoff (10)](primitive-returns-beyond-an-exponential-weight-cutoff.md#the-least-loss-at-any-power-bounds-the-upper-cutoff). Our second width uses only ordinary support,

~~~math
             M=\min\{1\le j\le n:\ln Y_{[0,j)}\le(1+\tau/16)aj\}.
~~~

We have $W\lt N\le M\le n$.

For either choice $b=N$ or $b=M$, split $[0,b)$ into $k=\lceil b/W\rceil$ consecutive intervals as equal as possible in length. Remove the final $V=\lfloor\tau W/8\rfloor$ sites of every interval. Call the surviving blocks $J_1,\ldots,J_k$ and their union $I$. Each internal cut after $J_j$ has at least $V\ge D$ unused sites. For an orientation $v$ on a support $E\subseteq I$, extended by zero elsewhere, use the readings

~~~math
     C_j(v)=\sum_{\ell\le j}\sum_{i\in J_\ell}v_i x^i
                                  \quad(1\le j\lt k),\qquad
     B_q(v)=\left(\sum_{i\equiv r\bmod q}v_i x^i\right)_{0\le r\lt q}.
~~~

Two readings are separated if neither is equal to the other or its negative. For $B_q$ the sign applies to the entire vector.

Use the [period determined by the ordinary counts](finding-the-period-of-a-slow-word-from-its-residue-classes.md),

~~~math
 m=\max\left\{1\le q\le n:
        \sum_{r=0}^{q-1}\ln Y_{\{i\in F:i\equiv r\bmod q\}}\le5S/4\right\}.
~~~

**Theorem.** For each choice of width there is a single support $E\subseteq I$ of size between $cab$ and $20ab$, with the following properties.

* There are at least $\exp(cab)$ signed returns on precisely $E$, pairwise separated by **every** reading $B_q$ in the indicated range,

~~~math
 \begin{array}{c|c}
  b=M & q\ge2,\quad q\nmid m
  \\ b=N & q\ge2,\quad q/\gcd(q,m)\ge C .
 \end{array}                                                          \tag{1}
~~~
  At width $N$, we can also include every $q\ge C$ for which the individual deficit in the definition of $\Delta$ is at most $aS$.
* A subfamily of at least $\exp(caW)$ of these returns is separated by $C_j$ at **every** cut in a common set of at least $ck$ internal cuts. All these partial sums are nonzero.
* For any two different members $v,w$ of this subfamily, both $(v+w)/2$ and $(v-w)/2$ have weight at least $cab$. At every selected cut, each contains a primitive part crossing the cut, of weight greater than $T$. These two primitive parts are disjoint. At $b=N$ both half sums have weight at most $U$ and $|E|\le2U$.

A part crossing several cuts may serve at all of them. The two constructions may give different supports even if $N=M$.

## Bounds on the widths

Write $H(\alpha)=\ln M(\alpha)$ for the log Mahler measure of an algebraic unit, with $M(\alpha)$ denoting Mahler measure. The [common unit for all masks](finding-the-period-of-a-slow-word-from-its-residue-classes.md#passing-from-every-mask-to-one-unit) supplies a nontorsion $\alpha$ of degree $d\lt n$ reducing to $x$, with

~~~math
                4a/5\le H_n\le H(\alpha)\le(1+o(1))a .
~~~

On any mask $A\subseteq F$, a modular binary endpoint lifts to at most $\exp(o(a)|A|)$ native endpoints at $\alpha$, uniformly. The period $m$ is the exponent gcd of its minimal polynomial.

From the [first crossing estimate (5)](primitive-returns-beyond-an-exponential-weight-cutoff.md#locating-the-first-crossing),

~~~math
       W\gg d a^{-4/3}L^{-1/3}.
~~~

The width $M$ exists since $j=n$ qualifies. Cauchy–Schwarz applied to a biased binary collision gives $\ln Z_{[0,M)}(z)\ge M\ln(1+2z)-\ln Y_{[0,M)}\ge7\tau aM/8$, proving $N\le M$. We also have

~~~math
                aM\ll\min\{\Delta,d\ln(2d/a)\}.                         \tag{2}
~~~

Indeed the [two prefix upper bounds in the proof of (9)](primitive-returns-beyond-an-exponential-weight-cutoff.md#the-least-loss-at-any-power-bounds-the-upper-cutoff) give $\ln Y_{[0,j)}\le aj+11\Delta$ and $\ln Y_{[0,j)}\le j H(\alpha)+d\ln(Cj)$. Test them respectively at the ceilings of $C_\epsilon\Delta/a$ and $C_\epsilon d\ln(2d/a)/a$ with a sufficiently large constant. If either width exceeds $n$ the corresponding bound already holds since $M\le n$ and $\Delta\gg1$. Consequently at both widths

~~~math
             aW\longrightarrow\infty,\qquad
             k+\ln b=o(aW).                                            \tag{3}
~~~

Indeed $k\ll 1+(aL)^{1/3}\ln(2d/a)$ and $\ln b\ll L+\ln(2d)$.

Every primitive return in $F$ with a gap at least $D$ has weight greater than $T$ by the [norm argument across a gap](primitive-returns-beyond-an-exponential-weight-cutoff.md#keeping-almost-all-sites-and-requiring-a-large-gap). This argument applies at both widths since it uses only the ambient length $n$ to lift a return of weight at most $T$.

## The cost of forcing returns inside the blocks

Use weight $y=z$ in the construction at $N$ and $y=4a$ in the construction at $M$. Take the partition into the $J_j$ and every partition by the indicated residue classes on $I$. For each such partition $\Pi$ put

~~~math
            Z=Z_I(y),\qquad Z_\Pi=\prod_{A\in\Pi} Z_A(y).
~~~

We claim uniformly that

~~~math
                         Z_\Pi/Z\le e^{-c ab}.                          \tag{4}
~~~

For a set $A$ let $\ell_A(y)=|A|\ln(1+2y)-\ln Z_A(y)$. This is minus the log collision probability for a pair of independent binary sums with bit bias $v$ satisfying $v(1-v)=y/(1+2y)$. In Fourier inversion the normalized factors are

~~~math
                    1-u\sin^2(\pi \xi x^i/p),\qquad u=4y/(1+2y).
~~~

They are nonnegative for $0\le y\le1/2$, so $\ell_A$ is increasing in $y$. Removing $s$ sites can decrease this cost by at most $s\ln(1+2y)$, by extending every remaining return by zeros. It decreases $\ln Z_A$ by at most the same amount since the collision cost is increasing under adding sites.

At $b=N$ we therefore have $\ln Z\ge(7/8-(1+\tau)/4)\tau ab$ since $b-|I|\le\tau b/4$. For the block partition $\ln Z_\Pi\le\tau ab/8$ by the definition of $W$. This proves (4) for those blocks.

At $b=M$ use $\ell_I(y)\le\ln Y_I\le(1+\tau/16)ab$ by Cauchy–Schwarz. The same definition of $W$ gives

~~~math
 \sum_j\ell_{J_j}(y)\ge\sum_j\ell_{J_j}(z)
      \ge(1-\tau/4)(1+7\tau/8-O(a))ab\ge(1+\tau/2)ab .
~~~

Subtract $\ell_I(y)$ to obtain (4).

## The cost on residue classes

For any mask the modular collision cost is at least the native one minus $o(a)$ per site, at every weight under consideration. Indeed the modular probabilities group at most $\exp(o(a)|A|)$ native probabilities at a time. Apply Cauchy–Schwarz within each group. On a full class of positions modulo $q$ in $[0,b)$ the native problem is an ordinary word at $\beta=\alpha^q$, up to a nonzero factor.

First consider $b=M$ and $q\nmid m$. By the [integer ratio at a near minimum](finding-the-period-of-a-slow-word-from-its-residue-classes.md#determining-the-divisors), $H(\beta)\ge2H(\alpha)\ge8a/5$. We use the [native erasure estimate and its explicit theta calculation](what-survives-independent-hints-about-every-binary-position.md#the-algebraic-estimate-with-a-prescribed-lower-measure). The collision law at weight $y$ is precisely the average of the fair collision laws when each site is retained independently with probability $u=4y/(1+2y)$, by the Fourier factors above. A collision probability on a mask is at most the largest probability there. Thus for any $0\lt h\le H(\beta)$ and integer $r\ge1$, the native cost per site is at least

~~~math
               h+\frac1r\ln\frac{\Theta(4ur)}{\Theta(4ur e^{-2rh})},
                \qquad \Theta(v)=\sum_{j\in\mathbb Z}e^{-vj^2}.         \tag{5}
~~~

Take $h=3a/2$ and $r$ nearest to $1/(3a)$. With $y=4a$, the denominator argument tends to $64/(3\mathrm e)>7$. Since $\ln\Theta(v)\le 2/(e^v-1)$, (5) exceeds $1.45a$ for sufficiently small $a$. The modular costs therefore sum to at least $1.4ab$ on the full classes. Deleting the omitted sites costs at most $(\tau b/4)\ln(1+8a)\le2\tau ab$. The remaining total exceeds the required margin over $\ell_I(y)$, proving (4) at this width.

For $b=N$ we use a bound at small $y$ instead. For every nontorsion unit $\beta$ and length $l$, its native partition satisfies

~~~math
              \ln Z_{[0,l)}^{\beta}(z)
                        \ll \frac{l z^2}{\min(H(\beta),1)}              \tag{6}
~~~

with an absolute constant. To verify this put $h=\min(H(\beta),1/(2K))$ with $K$ a sufficiently large absolute constant. The [native erasure bound (7)](what-survives-independent-hints-about-every-binary-position.md#the-algebraic-estimate-with-a-prescribed-lower-measure) at retention $Kh$ shows that the expected negative log peak on the random mask is at least $lh/2$ by Jensen. If $s$ is the largest size of a dissociated subset of the $l$ powers, meaning all its binary subset sums are distinct, the expected log support on that mask is at most $C_0s\ln(1+Khl/s)$ by the [Sauer bound and Jensen](what-survives-independent-hints-about-every-binary-position.md#sparse-samples-and-all-signed-relations). Hence $s\gg hl$. The translated dissociated set bound (8) there gives $\ln Z^\beta_{[0,l)}(z)\le4l^2z^2/s$. Its proof applies to the character group of the native additive order since orthogonality detects signed relations and shifts preserve dissociation. This proves (6).

By the [divisor bound (2)](a-divisor-list-for-all-powers-of-small-log-measure.md),

~~~math
             H(\alpha^q)\ge H_d\sqrt{q/(2\gcd(q,m))}
                       \ge (4a/5)\sqrt{q/(2\gcd(q,m))}.
~~~

When $q/\gcd(q,m)$ is larger than a sufficiently large constant depending on $\epsilon$, (6) and the transfer of collision costs give $\ln Z_\Pi\le\tau ab/8$, first on full residue classes and hence on $I$ by inclusion. This proves (4).

To include the additional strides at width $N$, write $\delta_q$ for the individual deficit. If $\delta_q\le aS$, then $q\le1/a$ and the [divisor estimate after (6a)](what-nearly-maximal-binary-growth-at-a-stride-forces-at-the-original-multiplier.md#a-bound-down-to-stride-two) shows that each of the first two residue classes in $F$ has log support at least

~~~math
                 aq\lfloor n/q\rfloor-13\delta_q\ge (1-o(1))S.
~~~

Native supports are at least as large. If $\alpha\notin\mathbb Q(\alpha^q)$ these two native supports add directly, contradicting $\ln Y_F(\alpha)\le S+o(S)$ from the mask transfer. Thus $H(\alpha^q)=qH(\alpha)$ and (6) applies as soon as $q\ge C$. This verifies (4) for all the required partitions.

## Two orientations of the same support

For $E\subseteq I$ let $\mathcal R(E)$ be the returns on precisely $E$, and write $r(E)=|\mathcal R(E)|$. Consider the weighted count of ordered pairs of orientations,

~~~math
                     P=\sum_{E\subseteq I}y^{|E|}r(E)^2 .
~~~

The transformation

~~~math
         (v,w)\longmapsto (s,t)=\big((v+w)/2,(v-w)/2\big)              \tag{7}
~~~

is a bijection onto pairs of signed returns with disjoint supports. Its inverse is $(s+t,s-t)$ and $|s|+|t|=|E|$. The assumption that $p$ is odd ensures that the two halves are returns.

We have

~~~math
                    P\ge Z^2\exp(-O(a^2 b)).                           \tag{8}
~~~

Indeed draw one return $s$ with probability $y^{|s|}/Z$. At any site the probability of a specified nonzero sign is at most $y$. The partition at a prescribed target on the remaining sites is at most its value at zero by nonnegativity of the Fourier factors, and zero extension bounds the latter by $Z$. Thus $\mathbb E|s|\le2yb$. For the disjoint second return the available partition is at least $Z(1+2y)^{-|s|}$ by the deletion estimate. Jensen gives (8).

For a partition $\Pi$, write $B_\Pi(v)$ for the vector of the signed sums on its parts. If $B_\Pi(v)=B_\Pi(w)$, then $t$ in (7) returns separately on every part. Discarding disjointness gives

~~~math
     \sum_E y^{|E|}
       \#\{(v,w)\in\mathcal R(E)^2:B_\Pi(v)=B_\Pi(w)\}\le Z Z_\Pi .      \tag{9}
~~~

The same bound holds for opposite vectors by using $s$. By (4) and (8) either event has probability at most $\exp(-cab)$ under the law of pairs normalized by $P$. Even after taking the union over every partition this is at most $\exp(-c' ab)$ by (3), since for $q\ge b$ the partitions are all the singleton partition.

We also require small supports. Under the law of the disjoint pair $(s,t)$, the probability that $h$ specified sites are occupied in the union is at most $(4y)^h$. At a single site the joint Fourier factor has the form

~~~math
             1+2y\cos\theta+2y\cos\phi\ge0
~~~

for small $a$. The same prescribed-target argument as for (8) works on the product group, with four sign and component choices per site. Requiring occupation by $s$ alone gives the bound $(2y)^h$, and likewise for $t$. Expanding the exponential moment over subsets gives, on any set $A$ and for $u\ge0$,

~~~math
      \mathbb E \exp(u |E\cap A|)
          \le\exp(4y|A|(e^u-1)).
~~~

The factor four becomes two for either component. Exponential Markov bounds now give the following estimates.

* The chance of $|E|>20ab$ is at most $\exp(-cab)$ since $4y\le16a$. Likewise the chance of $|E\cap J_j|>20aW$ is at most $\exp(-caW)$ per block.
* For $b=N$ the chance of either component having weight above $U$ is at most $\exp(-cab)$ since $2z=(1+\tau)a$ and $\tau\lt\epsilon$.

By (3), supports satisfying all the total and per-block restrictions, including $|E|\le2U$ at $N$, carry at least half the pair mass. Among them choose one nonempty family $\mathcal R(E)$ in which at most an $\exp(-cab)$ fraction of ordered pairs fail any of the separation conditions or the component bounds at $N$. This follows by averaging, since the conditional pair law given $E$ is uniform. The diagonal pairs all fail separation, so $r(E)\ge\exp(cab)$ and $|E|\gg ab$.

Join two distinct orientations by an edge when the pair fails one of the conditions. There is an independent family of size at least $\exp(cab)$, with a possible decrease of $c$. Indeed take a uniformly random ordering and keep each vertex preceding all its neighbors. By Cauchy–Schwarz the expected number kept is $\sum_v 1/(1+\deg v)\ge r(E)^2/B$, where $B$ counts the bad ordered pairs including the diagonal. We may also insist that both halves in (7) have weight at least $c' ab$. Greedily keep a member and delete the Hamming balls of radius $\lfloor c'ab\rfloor$ about it and its negative. Each ball has size at most $\exp(c'ab\ln(20\mathrm e/c'))$ since $|E|\le20ab$. Choosing $c'$ sufficiently small leaves a family $\mathcal V$ of size at least $\exp(c_2 ab)$ with $c_2>0$. This proves the first assertion of the theorem.

## Separating the same cuts for every pair

For $v\in\mathcal V$ use $C_0(v)=C_k(v)=0$. The list of $k-1$ internal partial sums distinguishes the members since consecutive differences recover the block readings. Once $C_{j-1}$ is given there are at most $2^{20aW}$ choices for $C_j$, by the bound on $|E\cap J_j|$.

Partition possible values at each cut into classes up to sign. Under the uniform law on $\mathcal V$ call such a class rare at that cut if it has probability at most $\exp(-\eta aW)$, where $\eta>0$ is a small constant. There are at most $\exp(\eta aW)$ other classes at any cut. For a second small constant $\gamma>0$, the number of words belonging to rare classes at fewer than $\gamma k$ cuts is at most

~~~math
            2^k (2e^{\eta aW})^k (2^{20aW})^{\gamma k}.
~~~

Indeed specify the rare positions and read the partial sums from left to right, using the preceding transition bound at the rare positions. Since $kW\le2b$ and $aW\to\infty$, choose $\eta,\gamma$ so that this number is less than $|\mathcal V|/2$. After fixing a common set of at least $\gamma k$ rare positions we still have a subfamily of size at least $2^{-k-1}|\mathcal V|$, by pigeonholing.

In this subfamily every class at each selected cut has relative frequency at most $2^{k+1}e^{-\eta aW}$. First discard all words having a zero at any selected cut. Then greedily keep a word and discard all words that agree with it up to sign at any selected cut. Each step discards at most a fraction $k2^{k+1}e^{-\eta aW}$ of the initial subfamily, and (3) makes this at most $e^{-\eta aW/2}$. We retain at least $\exp(caW)$ orientations.

For every pair retained, both halves in (7) have nonzero partial sum at each selected cut. Decompose each half into primitive returns on disjoint supports by removing minimal vanishing subsums. At each selected cut some part of each half must meet both sides. It has a gap of at least $V$ and thus weight greater than $T$. The parts from the two halves are disjoint by (7). This proves the theorem.

## Every stride from two onwards

The [fixed-unit construction at every sufficiently large bit length](primitive-returns-beyond-an-exponential-weight-cutoff.md#one-coefficient-on-an-arbitrarily-slowly-growing-interval) only uses units with no torsion quotients of distinct conjugates. The proof here applies to those examples without $a\le5H_n/4$. Indeed the construction gives the same mask transfer, $4a/5\le H(\alpha)\le(1+o(1))a$ and $H(\alpha^q)=qH(\alpha)$ for every $q$. These are all the uses of the minimum and the period in the proof, including in the inherited bounds on $W,T$. By (2) the width $M$ can be kept below any prescribed integer function tending to infinity by increasing the threshold for each fixed unit.

Consequently if uniform ordinary exponential growth fails, at every sufficiently large bit length there are examples with $a\to0$ and $\Delta/S\le e^{-1/(4a)}$ for which the larger-width conclusion holds with **all** $q\ge2$. In particular, for every pair in the subfamily, each of the two disjoint returns in (7) has a nonzero sum in some residue class modulo $q$, simultaneously for every $q\ge2$. The remaining question is whether one can rule out so many orientations on a single sparse support. The argument gives no such upper bound.
