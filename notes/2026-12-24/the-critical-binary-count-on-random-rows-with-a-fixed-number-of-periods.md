# The critical binary count on random rows through arbitrarily many periods

## A statement in the original prime cycle

Suppose uniform exponential growth fails. Use any minimizing pair $(p,x)$ in the [retained dyadic bands](linear-masks-throughout-almost-every-dyadic-band.md#choosing-the-exceptional-bands). Thus $p$ has $n$ bits, $x$ has order at least $n$ and

~~~math
 S=\ln\left|\sum_{i=0}^{n-1}\{0,x^i\}\right|,\qquad
 s=S/n\to0,\qquad Q=2S-\ln\left|\sum_{i=0}^{2n-1}\{0,x^i\}\right|.
~~~

Take any positive integer stride $q\le n$ and sample a uniform set $A$ of $m$ out of its $q$ residue classes, with

~~~math
                 qs\to\infty,\qquad qs/m\longrightarrow\rho
                                \in(0,\infty).
~~~

Fix integers $B\ge1$ and $K\ge0$. At each starting site $i$ choose any polynomial

~~~math
 g_i(T)=\sum_{a=0}^K c_{ia}T^a,\qquad
 c_{ia}\in\mathbb Z,\qquad |c_{ia}|\le B,\qquad c_{i0}\ne0.
~~~

Let $`b_i=g_i(x^q)`$. The choice can be different at every site. For example, one may replace any selection of powers $x^i$ by $x^i-x^{i+q}$ when $K\ge1$, even if $i+q$ is also a starting site. Write $`E_x(J;b)`$ for the negative log largest atom of the sum of $`b_i x^i`$ with independent fair bits as coefficients, $i\in J$. The log number of distinct sums and the Shannon entropy in nats both dominate $`E_x(J;b)`$. Put $w=\min(\rho,\ln2)$.

**Fixed number of periods.** For any fixed positive integer $L$, with probability tending to one we can erase $o(m)$ whole rows from $A$, leaving $A'$, so that

~~~math
   \boxed{\displaystyle
       E_x(J;b)\ge (w-o(1))|J|
       \quad\text{for every } J\subseteq
           (A'+q[0,L))\cap[0,n)\text{ and every }b.}                 \tag{1}
~~~

Here all intervals of exponents are integral. There is no primality condition on $q$ and no lower bound on $q$ in terms of the degree of a lifted unit.

**All periods.** If also $Q=O(qs)$, with probability tending to one we can erase $o(m)$ whole rows so that

~~~math
   \boxed{\displaystyle
       E_x(J;b)\ge (w-o(1))|J|
       \quad\text{for every } J\subseteq
           (A'+q\mathbb Z)\cap[0,n)\text{ and every }b.}              \tag{2}
~~~

The condition on $Q$ holds for $q\ge n s^{33/100}$ by [bound (5)](linear-masks-throughout-almost-every-dyadic-band.md#choosing-the-exceptional-bands).

In both assertions the sets $J$ specify the **starting sites**. There is no truncation of a polynomial at the end of the permitted interval. Even the last starting site may contribute up to exponent $n-1+Kq$. More generally, with the same deletion, take independent digits $`X_i`$ of arbitrary laws $`\mu_i`$ on $`\{0,\ldots,B\}`$. Then

~~~math
 -\ln\max_y\Pr\!\left(\sum_{i\in J}X_i b_i x^i=y\right)
 \ \ge\ \sum_{i\in J}\min\big(\rho,-\ln\|\mu_i\|_\infty\big)-o(1)|J|.
~~~

The probability here is over the digits with the rows and the laws fixed. For fixed $B,K$ and, in (1), fixed $L$, the errors are uniform over all permitted sets, polynomials and laws chosen after seeing the surviving rows. The binary case uses uniform laws on $`\{0,1\}`$.

For example take $m$ nearest to $qs/\ln2$ with $q\ge n s^{33/100}$ and $q/n\to0$. Then the retained rows supply $(1+o(1))S/\ln2$ sites. Every nonempty subset of these sites has $`2^{(1-o(1))|J|}`$ different sums. For general $\rho$ in this stride range the rate in (2) for ordinary bits is sharp by using all retained sites and bounding their log count above by both $S$ and their number times $\ln2$. The sample itself occupies a vanishing fraction of the original sites. Uniform growth on all $n$ sites remains open.

**Longer intervals at the same prime.** In (1) we can omit the intersection with $[0,n)$. In (2) we can replace $[0,n)$ by any interval of $T$ consecutive integers, simultaneously for all such intervals, where the [explicit choice below](#returning-to-the-prime) satisfies

~~~math
                       T\sim\frac{\ln p}{s}.
~~~

In particular choose $\rho=\ln2$ in (2). The retained sites in each such interval carry $(1+o(1))\ln p/\ln2$ independent fair bits. For every permitted polynomial assignment the largest atom of their sum is $p^{-1+o(1)}$ and the number of distinct sums is $p^{1-o(1)}$. This controls the exponent of the largest atom. It gives no bound tending to zero for the total variation distance to uniform.

## A rank estimate with a varying stride

Work first at nontorsion algebraic units $\alpha$ with $H=\ln M(\alpha)\to0$ and $M=qH\to\infty$. Here $M(\alpha)$ is Mahler measure. At each $`0\le i<q`$ use a sublist of a fixed finite list of integer polynomial vectors $v(T)$ in a fixed output dimension, of degrees below $L$. Give each listed entry the value $\alpha^i v(\alpha^q)$, and let $`d_i`$ be the rational dimension of the span of the polynomial vectors used at $i$, **before evaluation**. Independently offer a Poisson number of copies of each entry with mean $`\delta H/p_0`$ and accept each copy independently with probability $`p_0`$. Let $Z$ be the sum of accepted entries and $N$ the list of offer counts.

For each $\epsilon>0$, on a further subsequence of every subsequence, there is a fixed $C>0$ such that for every sufficiently small fixed $\delta>0$ and $`p_0=e^{-C/\delta}`$, eventually

~~~math
                \mathsf H(Z\mid N)\ge H\sum_i d_i-\epsilon M         \tag{3}
~~~

uniformly in the assignments. Three details are needed to apply the [polynomial direction proof](../2026-12-20/the-entropy-of-arbitrary-local-polynomial-directions.md#the-rank-bound) to this varying stride.

First, for every fixed nonzero rational polynomial $P$, $P(\alpha^q)\ne0$ eventually. Otherwise set $\beta=\alpha^q$ in the finite list of roots of $P$. The relative norm of $\alpha$ down to $\mathbb Q(\beta)$ is a unit $u$ with $u^q=\beta^{[\mathbb Q(\alpha):\mathbb Q(\beta)]}$, so it is nontorsion. Its log measure is at most $H$ by taking the products over embeddings above each embedding of the smaller field. Its degree is bounded, impossible by finiteness of monic polynomials of bounded degree and measure.

Second, repeat the list independently on $R$ consecutive intervals of length $qL$, multiplying the values on interval $j$ by $\alpha^{jqL}$. Choose $R\to\infty$ so large that $d\ln(6D)=o(DH)$ for $D=qLR$ and $d=\deg\alpha$. The repeated conditional entropy is at most $R$ times the original by independence and the chain rule. The rank is $`R\sum_i d_i`$ since the separate packets on $i+q[0,L)$ and their repeats have disjoint coordinates. Thus it suffices to apply the rank proof to this list at error $\epsilon DH/L$.

Third, in that proof partition $[0,D)$ into $q$ chains starting at $0,\ldots,q-1$ with step $q$ and length $LR$. Use the variable $T$ for a single step **along a chain**. We spell out why the proof gives the same bound.

* In the [contradiction choice of intensities](../2026-12-20/the-entropy-of-arbitrary-local-polynomial-directions.md#choosing-the-scales-in-a-possible-counterexample) take the scalar tolerance below $\epsilon/(4L)$ for scalar output. Choose the violating indices after fixing their intensities as there, requiring the offer means at most one. The [scalar estimate](../2026-12-20/sparse-entropy-after-revealing-the-available-positions.md#the-entropy-bound) is available for all subsets of the actual integer positions at once. Repeating after the choice of index does not affect it.
* Take direct sums of fixed finite types of spaces on consecutive blocks of fixed length along each chain. Discarding the last partial blocks costs $O(q)$ dimensions at any fixed block length, negligible compared with $D$. The original lists already have block length $L$. For the [normalized limits and submodularity (3)–(5)](../2026-12-20/the-entropy-of-arbitrary-local-polynomial-directions.md#entropy-of-a-block-subspace), the full width in the embedding count is $D$ and the total number of entries is $O(D)$. All basis comparisons are within fixed finite types, so the bounds on integer combinations and the numbers of uses are independent of $q$. The normalizations for dimension and entropy are $D$ and $DH$.
* For the [near maximizer and its translates (6)–(8)](../2026-12-20/the-entropy-of-arbitrary-local-polynomial-directions.md#a-space-of-nearly-largest-shortfall), group blocks separately in each chain. Shifting by $a$ steps multiplies values by $\alpha^{qa}$. The normalized loss in trimming groups of length $b$ for a shift of $a$ or a multiplier of degree $a$ is at most $`(w_0+a)/b+o(1)`$ when the basic blocks have length $`w_0`$. Multiplication by $P(T)$ preserves dimension and preserves entropy of its image by the first observation. Thus the pivot difference bound (7) there holds for shifts by $qa$ in ordinary positions, uniformly in the sense that the same limiting bound applies to every fixed $a$. The sums and intersections used for the maximal shortfall are still direct sums of finite types on the grouped blocks.
* The [72 polynomial multipliers (9)](../2026-12-20/the-entropy-of-arbitrary-local-polynomial-directions.md#a-finite-polynomial-spanning-lemma) depend only on the finite types and block lengths. Use exactly the same multipliers on every chain. In the [last pivot count (10)](../2026-12-20/the-entropy-of-arbitrary-local-polynomial-directions.md#closing-the-rank-bound) each pair counted is in one chain at a distance $qa$ for $`1\le a<b`$. Sum the counts over all chains before normalizing. The final scalar probes are on one subset of the actual powers with one common nonzero multiplier $`\alpha^{qb}P_*(\alpha^q)`$, where $`P_*`$ denotes the common polynomial in (9) there. Hence the same scalar lower bound contradicts the maximal shortfall. For vector output, [eliminate within each block in order of output coordinates](../2026-12-20/the-entropy-of-arbitrary-local-polynomial-directions.md#several-output-coordinates), taking the scalar tolerance smaller by the output dimension. These operations use only the same finite types.

This gives (3). In particular the width used to justify the embedding bound can be arbitrarily large even for a test with just two periods.

## The largest atom with weights supplied after sampling

Now let $`\rho_q=M/m\to\rho\in(0,\infty)`$ and fix $L,B,K$. At the sites of $A+q[0,L)$ take independent digits $`X_{it}`$ on $`\{0,\ldots,B\}`$ with arbitrary probability laws $`\mu_{it}`$, $i\in A$, $`0\le t<L`$. For every fixed $\epsilon>0$, except on an $`e^{-\Omega_\epsilon(m)}`$ fraction of the samples, simultaneously for all the laws and all allowed polynomials the negative log largest atom of

~~~math
              \sum_{i\in A,\,0\le t\lt L}
                X_{it}\alpha^{i+qt}g_{i+qt}(\alpha^q)
~~~

is at least

~~~math
     \sum_{i\in A,\,0\le t\lt L}
       \min\big(\rho_q,-\ln\|\mu_{it}\|_\infty\big)-\epsilon m.       \tag{4}
~~~

All fixed parameters and the sequence are allowed in the probability constant. We include the entropy calculation to account for the common sampled row index of the $L$ digits.

Following the [normalization of digit weights](../2026-12-20/the-largest-atom-after-choosing-local-polynomial-multipliers.md#normalizing-the-digit-weights), let $W(A)$ be the maximum weight of one fiber, also maximizing over the polynomial assignments. Write $G$ for the number of allowed polynomials at one site. A word has weight equal to the product over its sites, using arbitrary digit weights in $[0,1]$ at each site summing to at most $`e^{\rho_q}`$ there. Each weight vector can be chosen at a vertex of this polytope, by optimizing one at a time. There are at most $`C_B`$ choices per site since at most one entry is fractional and it must then saturate the sum constraint. We have $W(A)\ge1$. Scaling each probability vector by $`\exp(\min(\rho_q,-\ln\|\mu_{it}\|_\infty))`$ shows it suffices to rule out $\ln W(A)>\epsilon m$.

Suppose that event has probability $e^{-o(m)}$ on a subsequence. Choose $A$ uniformly conditional on it. Fix maximizing polynomials, vertex weights and target deterministically given $A$. Draw $h\ge2$ independent words from the chosen fiber given $A$, with probabilities proportional to their weights. Give the rows a uniform random order. Denote the resulting sequence of letters by $Y$, its ordered positions alone by $`Y_0`$, and the sum of log weights over all $h$ words by $\ell$. Each letter consists of $i$, the $L$ polynomials for this label, and a matrix of $h$ rows of $L$ digits. The polynomials given $A$ and the ordering are deterministic. Then

~~~math
 \mathsf H(Y)+\mathbb E\ell
     =\mathsf H(Y_0)+h\mathbb E\ln W(A)
     \ge m\ln q+h\epsilon m-o(m),                                   \tag{5}
~~~

since $m=o(q)$. For each letter map each of its matrix rows to a polynomial of degree below $L+K$ by

~~~math
             (u_t)_{t=0}^{L-1}\longmapsto
                        \sum_{t=0}^{L-1} u_t T^t g_{i+qt}(T).
~~~

This linear map is injective for each fixed polynomial assignment. The lowest possible coefficient from the first nonzero $`u_t`$ is $`u_t g_{i+qt}(0)\ne0`$, even when the contributions overlap. Subtract the polynomial of the first row from each of the other $h-1$ polynomials to obtain a polynomial vector $v$. The values $\alpha^i v(\alpha^q)$ sum to zero.

Take a prefix $P$ of length $b$, followed by a block of length $r$, with $b+r\le m/2$. Given $P$ let $\pi$ be the next-letter distribution and $\nu$ its position marginal. Mark each letter with mass at least $\eta/q$ in $\pi$ for small fixed $\eta>0$ and take $`d_i`$ to be the formal rank of the marked vectors at $i$. For the sum $`T_0`$ of the block values, the [exchangeable block and probe comparison (6)–(7)](../2026-12-20/the-largest-fiber-after-choosing-the-digits-on-a-random-set.md#many-words-in-one-fiber) gives, for any $\xi>0$,

~~~math
 \mathsf H(Y)\le m\mathbb E\mathsf H(\pi)-\mathsf H(T_0\mid P)+O_{h,L,B,K,\rho}(b),
 \qquad
 \mathsf H(T_0\mid P)\ge H\mathbb E\sum_i d_i-\xi m.                  \tag{6}
~~~

Indeed the letter sequence is exchangeable, the list of possible letters per position is bounded at fixed $h,L,B,K$, and $\mathsf H(Y)\ge m\ln q-o(m)$ by (5) and $\ell\le0$. Hence the next-letter entropy has bounded total drop through half the list, and the block and suffix determine the same sum given the prefix. The block sum has conditional entropy $`O_{h,L,B,K}(m)`$ by the first inequality. Choose the probe parameter $C$ from (3) first at the required accuracy, then take the allowed entropy drop $\kappa$ sufficiently small at fixed $\eta,C$. Use the geometrically growing intervals in the cited comparison, giving $b\le\kappa r$ and $r/M$ bounded below at fixed $\kappa$. Only then choose $\delta$ sufficiently small compared with that lower bound. This makes the comparison error arbitrarily small in units of $m$, after passing to the subsequence in (3). In particular $b/m$ can be taken arbitrarily small. There is one type of probe per distinct marked vector at each position, using (3) in dimension $h-1$ with its length parameter set to $L+K$.

By exchangeability and the chain rule for positions,

~~~math
 m\ln q-o(m)\le\mathsf H(Y_0)\le
      b(\ln q+L\ln G+hL\ln(B+1))+(m-b)\mathbb E\mathsf H(\nu).
~~~

Thus $`\mathbb E\|\nu-\mathrm{Unif}\|_1=O_{h,L,B,K}(\sqrt{b/m})+o(1)`$ by Pinsker. At a given $i$, fix any one assignment of the $L$ polynomials. The linear map from the digit matrix to the vector of differences has kernel the diagonal of dimension $L$ by injectivity on each row. The inverse image of the span of **all** marked vectors at $i$ therefore has dimension at most $`L+d_i`$ and contains every marked matrix for that assignment. Project injectively onto at most $`L+d_i`$ digit coordinates. For each possible choice of the $L$ weight vectors the sum of products of the weights of marked matrices is at most $`e^{\rho_q(L+d_i)}`$, since all omitted factors are at most one. Sum over the at most $`(G C_B)^L`$ polynomial and weight choices to dominate the actual weight of each marked letter even when $A$ is unknown.

Use the entropy inequality against these dominating weights at each position given $P$. The expected fraction of unmarked letters is at most $G^L(B+1)^{hL}\eta$. Their flags, polynomials and digits cost $`O_{h,L,B,K}(\eta\ln(1/\eta))`$ per letter and their log weights are nonpositive. With $`\ell_1`$ the log weight of the next letter, this gives

~~~math
 \mathbb E[\mathsf H(\pi)+\ell_1]
  \le \ln q+L(\ln(G C_B)+\rho_q)
       +\frac{\rho_q}{q}\mathbb E\sum_i d_i
       +O_{h,L,B,K,\rho}\big(\eta\ln(1/\eta)+\sqrt{b/m}\big)+o(1).
~~~

Every letter has the same expected log weight. Multiply by $m$ and use (6). The rank terms cancel since $`m\rho_q/q=H`$. In (5) this forces $`h\epsilon\le L(\ln(G C_B)+\rho)`$ after taking all fixed errors arbitrarily small and taking limits. Choosing $h$ larger from the outset gives the contradiction. This proves (4).

## Passing to arbitrarily many periods

Work still at the unit. Put $C=2(K+1)B^2$. At any exponent at most $K+1$ starting sites can contribute, so the resulting signed integer coefficient lies in $[-C/2,C/2]$. For integer $v\ge1$ let $D(v)$ denote the log of the largest number of pairs of block values giving the same output $a+\alpha^v b$, where $a,b$ range over readings of $v$ digits in $`\{0,\ldots,C\}`$. In other words, the inputs form a Cartesian square of sets of values, with each pair counted once. A sufficient condition for the infinite-period assertion below is that either

~~~math
 \begin{aligned}
    &d\ln(4q)=O(qH),\qquad\text{or}
    \\ &\text{some }n\ge q\text{ satisfies }\quad
          D(n)=O(qH),\qquad d\ln(4n)=o(nH).
 \end{aligned}                                                       \tag{7}
~~~

For every $v$,

~~~math
                         D(v)\le d\ln(1+4Cv).                         \tag{8}
~~~

Indeed in one fiber subtract a fixed pair from every pair. For the right differences $z$ both $z$ and $\alpha^v z$ have signed representations with coefficients bounded by $C$. At a conjugate $a$ with $`|a|\le1`$ use the first representation and at $`|a|>1`$ the second. Thus all conjugate coordinates of $z$ have modulus at most $Cv$. Distinct differences have sup distance at least one by the integral norm. In real coordinates using real and imaginary parts for one member of each conjugate pair, open cubes of side $1/2$ centered at these points are disjoint. This proves (8) by comparing volumes. Also $D(v)\le D(n)$ for $v\le n$ by padding the first block at its beginning and the second at its end.

For any finite set $J$ of integer sites let $F(J)$ be the log of the maximum weight of a fiber at $\alpha$, again maximizing over both the permitted polynomials and the digit weights under the same per-site budget $`e^{\rho_q}`$. A site here and below is a starting site. Even when polynomial contributions from distinct starts overlap, their input digits are separate. In particular, putting $`I_N=A+q[0,N)`$, we have $`F(I_L)=\ln W(A)`$. The function $F$ is translation invariant since a shift just multiplies the output by a nonzero power of $\alpha$. It is nonnegative by using only zero digits, and superadditive on disjoint sets by combining maximizing polynomial and weight choices and adding the two target values. For $I\subseteq J$,

~~~math
                  0\le F(J)-F(I)\le \rho_q|J\setminus I|.
~~~

For the upper bound, fix the digits on the extra sites, bound the weight over the remaining sites by $\exp(F(I))$ and sum over the extra digits.

Define

~~~math
              f(A)=\lim_{N\to\infty}\frac{F(I_N)}N
                  =\sup_{N\ge1}\frac{F(I_N)}N .
~~~

This follows from superadditivity and $`F(I_N)\le Nm\rho_q`$. Fix $L$ and put $P=Lq$. At a join of two consecutive blocks of ambient length $v$ divisible by $q$, first fix all input digits starting in the last $\min(K,v/q)$ periods of **each** child. This removes at most $2Km$ starting sites. Subtract their entire contribution from the target, including any terms that cross a boundary. Each remaining child reading now involves only exponents in its own interval. After translation and adding $C/2$ to every coefficient, each is a reading with digits in $`\{0,\ldots,C\}`$. These deterministic shifts preserve the number of pairs over a target, which is thus at most $e^{D(v)}$.

For each pair the weight factors into the two remaining fiber weights. Their log maxima are bounded by $F$ on the respective full children by monotonicity. Summing the weights over the fixed input digits costs at most $`\exp(2Km\rho_q)`$. Hence the log loss at this join is at most $`D(v)+2Km\rho_q`$. Join $2^k$ copies of the length $P$ block in a binary tree. Divide by $2^k$ and let $k\to\infty$ to get

~~~math
                 L f(A)\le F(I_L)+2KqH
                    +\sum_{j\ge0}2^{-j-1}D(2^jP).                  \tag{9}
~~~

Under the first condition in (7) the sum is $`O(d\ln(4q))+O_C(d\ln(2L))`$ by (8). Under the second, terms with $2^jP\le n$ cost at most $D(n)$ in all. The remaining terms cost $`O_C((P/n)d\ln(4n))`$ for $P\le n$, and $`O_C(d\ln(4P))`$ for $P>n$. In both cases the total including $2KqH$ is bounded by $`C_* qH+o_L(LqH)`$ with $`C_*`$ independent of $L$, the little-oh taken along the sequence at fixed $L$.

Given a fixed $\xi>0$, first choose $L$ large enough that $`C_* qH/(Lm)<\xi/3`$ eventually. For this fixed $L$ the proof of (4) gives $`F(I_L)\le\xi Lm/3`$ except with probability $`e^{-\Omega_\xi(m)}`$. The little-oh term in (9) costs at most $\xi Lm/3$ eventually. Hence

~~~math
                     \Pr\{f(A)>\xi m\}\le e^{-\Omega_\xi(m)}.        \tag{10}
~~~

## Removing rows once

We prove a deterministic bound for each fixed sample $A$. Given $\lambda>0$, call a finite nonempty set $J\subseteq A+q\mathbb Z$ bad if $`F(J)>\lambda |J|`$. Let $k$ be the minimum number of labels in $A$ meeting every bad set, where a label meets a set if one of its sites belongs to it. Then

~~~math
                  k\le\frac{4\rho_q}{\lambda^2}f(A).                \tag{11}
~~~

Assume $k>0$, so $`\lambda<\rho_q`$. There are only finitely many different sets $T\subseteq A$ of labels arising as the support of a bad set. For each such $T$ choose one bad set $`J_T`$ with exactly this support and let $`r_i(T)`$ count its sites on label $i$. These representatives have the same minimum $k$ as the entire family.

We need nonnegative weights $`a_T`$ with

~~~math
              \sum_T a_T r_i(T)\le1\quad(i\in A),\qquad
              \sum_T a_T|J_T|=k.                                  \tag{12}
~~~

Here is a finite convexity proof. The convex hull of the vectors $`r(T)/|J_T|`$ contains a point with all coordinates at most $1/k$. Otherwise minimize $`\sum_i (y_i-1/k)_+^2`$ on the compact hull and set $`p_i=(y_i-1/k)_+`$ at a minimizer $y$. This gives a nonzero nonnegative vector. The derivative along the segment from $y$ to any point $z$ of the hull gives

~~~math
                  p\cdot z\ge p\cdot y
                        =\frac{\sum_i p_i}{k}+\sum_i p_i^2.
~~~

Fewer than $k$ labels have $`p_i>(\sum_j p_j)/k`$. By minimality of $k$, some support $T$ avoids them all. Its normalized vector contradicts this inequality. Thus the desired point exists. For any convex coefficients $`c_T`$ giving that point, take $`a_T=kc_T/|J_T|`$ to get (12). In particular $`a_T\le1`$ since at least one $`r_i(T)`$ is positive.

Translate each representative by a multiple of $q$ so that all lie in $`I_U`$ for one finite $U$. For $N\ge U$, select each indexed copy

~~~math
             J_T+qj,\qquad 0\le j\le N-U,
~~~

independently with probability $`\theta a_T`$, where $`\theta=\lambda/(2\rho_q)`$. The expected number of selected site incidences, counted with multiplicity, is $(N-U+1)\theta k$. At any site of label $i$, at most $`r_i(T)`$ copies from a given $T$ can occur. Conditional on a particular copy being selected, the probability that another selected copy covers any given site of it is therefore at most $\theta$ by independence, the union bound and (12).

Delete every multiply covered site from every selected copy containing it. In expectation the number of erased incidences is at most $\theta$ times the expected original number. Each original copy contributes more than $\lambda$ per site on average to its own $F$, and deleting a site costs at most $`\rho_q`$. The remaining sets are disjoint subsets of $`I_N`$. Superadditivity and monotonicity, followed by expectation, give

~~~math
              F(I_N)\ge (N-U+1)\theta k(\lambda-\rho_q\theta).
~~~

With the representatives fixed, divide by $N$ and let $N\to\infty$. This proves (11) without a bound on their spans.

By (10) choose $\xi\to0$ sufficiently slowly that $f(A)\le\xi m$ with probability tending to one. With $\lambda=\xi^{1/4}$, (11) allows deletion of at most $`4\rho_q\sqrt{\xi}\,m=o(m)`$ labels. This removes starting sites throughout their rows. All powers in each surviving polynomial stay in its own residue class. For all finite $J$ on the remaining rows we have $`F(J)\le\lambda |J|`$.

For (1) there is no need for (7). Use the proof of (4) at fixed $L$ to obtain $`F(I_L)\le\xi m`$ with probability tending to one for some $\xi\to0$. Take a maximal disjoint family of bad sets inside $`I_L`$ at $\lambda=\sqrt{\xi}$. Disjointness refers to the input sites and imposes no restriction on overlaps of their polynomials. By superadditivity their union has at most $`\sqrt{\xi}\,m`$ sites. Erase all labels meeting that union. There are no bad sets left in the stated periods.

In both cases use digit weights $`\mu_i(a)\exp(\min(\rho_q,-\ln\|\mu_i\|_\infty))`$ for each digit $a$. They satisfy both weight constraints. The log of the largest probability of a sum plus the sum of the scaling exponents is at most $F(J)$. The total error in the claimed bound at the unit is thus at most $`(\lambda+|\rho_q-\rho|)|J|`$ simultaneously for all permitted $J$, all polynomial assignments and all digit laws.

## Returning to the prime

The [retained band estimates (4)–(5)](linear-masks-throughout-almost-every-dyadic-band.md#choosing-the-exceptional-bands) give a unit $\alpha$ minimizing the binary count at $n$, reducing to $x$, with $H\sim s$ and $d\ln(4n)=o(ns)$. The binary partitions agree through $2n$. To see the full range of transfer, consider any interval of $\ell$ consecutive starts. Subtract the left endpoint from the exponents just for the comparison of readings. This multiplies the sums at the unit and at the prime by nonzero scalars. All resulting exponents are in $[0,\ell+Kq)$, and every difference of readings has integer coefficients of magnitude at most $C=2(K+1)B^2$. A nonzero difference at $\alpha$ reducing to zero would have absolute norm divisible by $p$. The bound on each conjugate thus gives exact agreement of fibers whenever

~~~math
             d\ln(C(\ell+Kq))+(\ell+Kq)H\lt\ln p.                   \tag{13}
~~~

Indeed a nonzero norm has logarithm bounded above by the left side. This criterion holds simultaneously for all $\ell\le T$, where

~~~math
          T=\left\lceil\frac{\ln p-d\ln(C\ln p/H)}{H}\right\rceil
                          -1-Kq.
~~~

Here $T+Kq\lt(\ln p)/H$ eventually, and the subtraction of one keeps (13) strict. Since $s\ge (\ln n)/n$ by the distinct single powers, $H\sim s$ gives $`d\ln(C\ln p/H)=O_{B,K}(d\ln n)=o(n)`$. Also $KqH=o(n)$. Thus $T\sim(\ln p)/s$ and $T/n\to\infty$. This includes the whole $Lq$ interval in (1) for every fixed $L$.

For (2), let $U$ be the set of ordinary binary readings of length $n$ at $\alpha$. By the [ordinary rank and excess bounds](../2026-12-23/a-summable-doubling-bound-at-every-ordinary-minimum.md#from-an-ordinary-minimizer-to-a-polynomial) and [alphabet comparison (2)](../2026-12-23/one-volume-formula-for-all-images-of-an-ordinary-binary-word.md#a-single-projected-cube),

~~~math
                     \ln|(C+1)U|-\ln|U|=O_C(Q)
~~~

with repeated addition. Indeed the fitted excess is $O(Q)$ and the fitted codimension is at most a constant times that excess. Add a pair in a largest fiber on $(CU)^2$ to one representative of each distinct output on $U^2$. The resulting pair in $((C+1)U)^2$ recovers the ordinary output by subtracting the fixed fiber target from its reading. Thus it recovers the chosen representative and the original fiber pair. This [injection](../2026-12-23/keeping-the-ordinary-count-on-a-sparse-binary-subset.md#consequences-for-the-loss) gives

~~~math
              D(n)\le Q+2(\ln|(C+1)U|-\ln|U|)=O_C(Q).
~~~

Hence the second hypothesis of (7) holds if $Q=O(qs)$. The infinite-period conclusion applies to every finite set of surviving starts at the unit. Using (13) on each interval separately gives the simultaneous assertion at $p$ with the same deletion. In every interval of length $T$ the number of surviving starts is $`|A'|(T/q+O(1))\sim(\ln p)/\rho`$ since $q\le n=o(T)$. At $\rho=\ln2$ this gives a negative log largest atom at least $(1-o(1))\ln p$, proving the claim about the longer intervals.
