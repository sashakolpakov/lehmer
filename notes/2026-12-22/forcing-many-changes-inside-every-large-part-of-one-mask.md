# Forcing many changes inside every large part of one mask

The [two-sided cost of moving a bit](the-cost-of-moving-a-single-bit-in-both-directions.md) controls a target fixed before sampling. Here the sampled set is fixed **first**. One can then choose any part of it, delete sites adaptively, change the order, and even allow a family of errors in the equality of sums. A single entropy bound controls all these choices. The consequence for primitive signed relations concerns their restrictions to the chosen part, with the other sites available for free.

## A bound on a fixed list

Let $M$ be any finite set of positions with weights $`y_i`$ in an abelian group. Write $X$ for independent fair bits on $M$, $`[X]=\sum_{i\in M}X_i y_i`$ and $D(M)=\mathsf H(X\mid [X])$, in bits. For a site $i$ match words $b$ with $`b_i=1`$ to words $c$ with $`c_i=0`$. A matching uses each word at most once, with mass $`2^{1-|M|}`$ per edge. Permit

~~~math
                              [c]-[b]\in E
~~~

for a set $E$ containing zero. The error may depend on the edge. Take an auxiliary random variable $Z$ of finite support, independent of $X$, with law $\mu$, and write

~~~math
    \beta=\inf_{v\in E}\sum_z\min(\mu(z),\mu(z-v)),\qquad
    D_Z=\mathsf H(X\mid [X]+Z)\le D(M)+\mathsf H(Z).
~~~

The last inequality follows by also giving $Z$. Use $Z=0$, $\beta=1$ for exact equality.

Choose **any** ordering of $M$. For the matching at $i$ let $`L_i(b,c)`$ count the earlier sites where the two words differ. Different targets can use different matchings. For $`0<\lambda\le1`$, with $0^0=1$,

~~~math
 \boxed{\displaystyle
 \lambda\beta\sum_{i\in M}2^{1-|M|}
           \sum_{(b,c)\text{ matched at }i}(1-\lambda)^{L_i(b,c)}
                         \le D_Z .}                                 \tag{1}
~~~

To prove this, choose a random set $R\subseteq M$ with independent inclusion probability $\lambda$. For $i\in R$ reveal the bits at the earlier sites of $R$. The conditional entropy of the bit at $i$, given this information and $[X]+Z$, is at least twice the least probability of error, by the chord bound for binary entropy.

Each matched pair agreeing at those earlier sites contributes at least $`2^{1-|M|}\beta`$ to this lower bound. In fact for each observation value add the smaller of the two masses coming from $b$ and $c$. The sum of such minima over disjoint pairs is at most the smaller total mass of the two labels at that observation. Summing over observations gives the overlap bound by the definition of $\beta$. The agreement condition and selection of $i$ have joint probability $`\lambda(1-\lambda)^{L_i(b,c)}`$. Sum over $i$ by the chain rule. For each $R$ the left side before averaging these lower bounds is controlled by $`\mathsf H(X_R\mid [X]+Z)\le D_Z`$. This proves (1).

For instance let $`z_1,\ldots,z_s`$ be **any** group elements. Errors of the form $`\pm z_h`$ can all be allowed at once with $\beta\ge1/2$, $\mathsf H(Z)\le s$, by using their fair binary sum. More generally allow all $`\sum_h b_h z_h`$ with integer $`|b_h|\le B`$, where $B,s\ge1$ are integers. Use independent uniform coefficients on $[0,2Bs)$ for $Z$. Translating the coefficient box loses at most half its mass by a union bound, and mapping to the group can only increase overlap. Thus $\beta\ge1/2$ and $`\mathsf H(Z)\le s\log_2(2Bs)`$.

## Removing targets in any order

Fix $k\ge0$ integral and $`0<\eta<1`$. Start with an arbitrary $I\subseteq M$. While possible remove a site $i$ admitting a matching of mass at least $\eta$ in which **every** edge changes at most $k$ other positions still in the current set. The words are always on the full $M$, including removed sites. When $\beta>0$, every run of this procedure removes at most

~~~math
               \boxed{\displaystyle
                    \frac{\exp(1)(k+1)D_Z}{\eta\beta}}               \tag{2}
~~~

sites. Indeed order the survivors first, followed by the removed positions in reverse removal order, and then the sites outside $I$. For each removed target use its witnessing matching in (1), taking $\lambda=1/(k+1)$. For $k\ge1$, $(1-\lambda)^k\ge\exp(-1)$, and the case $k=0$ follows directly.

In the surviving set $C$, at **every** site $i\in C$ any matching gives mass less than $\eta$ to edges changing at most $k$ other sites of $C$, even with the permitted errors. Equivalently for each such $i$ one can discard fewer than $`\eta 2^{|M|-1}`$ words from both sides combined so that every remaining allowed pair changes more than $k$ other sites in $C$, by the bipartite vertex cover theorem. The discarded words can depend on $i$.

For a prescribed total order on $I$ one can also demand changes **on both sides** within the original $I$. Except at most twice (2) sites, less than $2\eta$ of any matching can change at most $k$ sites of $I$ on either side. Indeed apply (1) to the order of $I$ followed by $M\setminus I$, and repeat with $I$ reversed. This assertion concerns the original sides. The removal procedure in (2) gives a bound inside the surviving set when counting all changes there together.

## Primitive signed changes projected onto the survivors

Assume doubling is injective. Write $`d_i(M)`$ for the variation distance between the fair sum on $`M\setminus\{i\}`$ and its translate by $`y_i`$. In the exact equality problem, the maximum matched mass is $`1-d_i(M)`$. It can be achieved using only changes whose signed support is primitive, meaning it sums to zero but no nonempty proper subsum vanishes in those signs. This follows from [primitive transport on the two fibers](the-cost-of-moving-a-single-bit-in-both-directions.md#primitive-supports-on-a-typical-mask) for $`y_i\ne0`$, which we now assume.

In (2) one may start from any $I$ and first discard all sites with $`d_i(M)>\epsilon`$, with $`0<\epsilon<1-\eta`$. At every remaining survivor $i\in C$, let $`\mathcal V_i(C)`$ be the **distinct restrictions to $`C\setminus\{i\}`$** of primitive signed changes on $M$ having coefficient $-1$ at $i$. For $`v\in\mathcal V_i(C)`$ write $`|v|_0`$ for its number of nonzero entries. Then

~~~math
    \boxed{\displaystyle
       \sum_{\substack{v\in\mathcal V_i(C)\\ |v|_0>k}}
                       2^{-|v|_0}\ge 1-\epsilon-\eta.}               \tag{3}
~~~

Indeed take a maximal-mass primitive matching. Its exact edges are still allowed if errors are permitted, since $0\in E$. Its short edges have mass less than $\eta$. All edges giving any one restriction $v$ prescribe the same starting bits at its nonzero sites, so have combined mass at most $`2^{-|v|_0}`$. In particular each surviving site needs at least $(1-\epsilon-\eta)2^{k+1}$ signed patterns **on the other survivors alone**. The count allows different sign patterns on a common unsigned support.

## A harmonic bound without discarding sites

For every nonempty $I\subseteq M$ of size $a$, fix a matching at each $i\in I$. Let $`s_i(b,c)`$ be the number of changed sites in $I$, **including** $i$. Order $I$ uniformly at random before the other sites and use $\lambda=1$ in (1). The first changed site of $I$ is uniform on the $`s_i(b,c)`$ choices. Thus

~~~math
         \beta\sum_{i\in I}2^{1-|M|}
           \sum_{(b,c)\text{ matched at }i}\frac1{s_i(b,c)}
                   \le D_Z .                                         \tag{4}
~~~

This gives a sharper average count for the exact primitive matchings. Put $`\alpha=a^{-1}\sum_{i\in I}(1-d_i(M))`$, and assume $\alpha>0$. Choose a uniform site in $I$ and a uniform starting word with bit one there. At each target fix a maximum primitive matching. Count the signed projection onto $I$ on success, including its target coordinate. The number $`N_I`$ of possible pairs of target and projected pattern satisfies

~~~math
             \boxed{\displaystyle
                 N_I\ \ge\ a\alpha\, 2^{a\alpha/D(M)-1}.}           \tag{5}
~~~

Indeed by (4) for exact equality the conditional expectation of $`1/s_i`$ given success is at most $D(M)/(a\alpha)$. Hence $D(M)>0$ and the mean of $`s_i`$ is at least $a\alpha/D(M)$. Conditional on success any particular target and pattern have probability at most $`2^{1-s_i}/(a\alpha)`$ since the changed starting bits are prescribed. Taking negative binary logarithms and averaging lower bounds the entropy, which is at most $`\log_2 N_I`$.

## A common sample in a prime cycle

We spell out the scales available if uniform exponential growth fails. There are $n$-bit primes with multipliers of order greater than $p^{1/3}$, and independent masks $M$ of the first $n$ powers of density $q\to0$, such that with $`m=|M|`$ and some $\delta\to0$ we have, with probability tending to one,

~~~math
 m\sim nq,\quad m\delta\to\infty,\quad
 D(M)=(1+o(1))\delta m,\qquad
 \#\{i\in M:d_i(M)>\delta\}=o(\delta m).                            \tag{6}
~~~

The statements with $o(1)$ and $\sim$ here may use deterministic errors tending to zero. To see this take the [units and reducing primes](a-two-radius-test-at-an-arbitrarily-slowly-growing-position.md#moving-the-test-towards-the-start) of log measure $H\to0$ and degree $d$ with $d\ln(6n)=o(nH)$. For fixed $`0<\delta<1`$ let $q=H/((1-\delta)\ln 2)$. Conditional on the mask size, use the [random-mask largest atom bound (2)](../2026-12-20/the-largest-fiber-after-choosing-the-digits-on-a-random-set.md#the-largest-mass). Together with the full support upper bound $`\log_2|Y_n|\le nH/\ln2+O(d\ln(6n))`$ from the [embedding count](two-adjacent-powers-at-the-critical-sample-size.md#how-the-finite-experiment-recovers-the-limit), this gives entropy of the sum on the fixed mask equal to $nH/\ln2+o(nH)$ in probability. Hence $D(M)=\delta m+o(m)$ in probability. All binary partitions agree on reduction.

For the distance assertion let $G(r)$ be the mean entropy of the sum on the rate-$`r`$ mask, given the sites. Differentiating in $r$ gives the sum of the informations in bits for each forced site when all other sites are independently retained at $r$. They decrease with $r$ by independent addition. At $q$ and $q'=(1-\delta/2)q$ the same entropy bounds give $G=nH/\ln2+o(nH)$ in mean, since $m/(nq)$ has bounded second moment and both rates exceed $H/\ln2$ by a fixed factor. Thus $G'(q)\le(G(q)-G(q'))/(q-q')=o(n)$. Pinsker applied to the two possible output laws and their equal mixture gives

~~~math
        \mathbb E\sum_{i\in M} d_i(M)^2
                          \le 2\ln(2)qG'(q)=o(nq).
~~~

This proves (6) for $\delta$ decreasing to zero sufficiently slowly by a diagonal choice. In the same limits the forced endpoint entropy is asymptotic to $\delta$ by [the endpoint specialization of (6)](the-information-at-a-change-of-sampling-rate.md#the-limit-for-two-prescribed-counts).

On each sample in (6) the following conclusions hold simultaneously, without any union bound over choices.

* For any $I\subseteq M$, any $k\ge0$ and any $`0<\eta<1-\delta`$, a set $C\subseteq I$ of size at least
  $`|I|-o(\delta m)-O((k+1)\delta m/\eta)`$ satisfies (3) at every site, with $\epsilon=\delta$.
* The same set can enforce the matching restriction inside $C$ even for an error set specified after seeing $M$, provided $\mathsf H(Z)\le\delta m$ and $\beta\ge1/2$. The set $C$ may depend on the permitted errors.
* For example for every part of size $a$ with $a/(\delta m)\to\infty$, one may keep at least $a/2$ sites and require at least $2^{c a/(\delta m)}$ projected signed patterns at each of them. Take $\eta=1/4$ and $k=\lfloor c' a/(\delta m)\rfloor$ for sufficiently small absolute $c'>0$. This applies at once to all parts of a partition with these sizes, including residue classes selected after sampling.

In the same range $a/(\delta m)\to\infty$, (5) gives at least $2^{(1-o(1))a/(\delta m)}$ distinct signed projections onto $I$, even forgetting the target, since each projection has at most $a$ possible targets and (6) gives $\alpha=1-o(1)$ uniformly.

The conclusion requires large families of changes even after ignoring every site outside a chosen part. It does not prove an upper bound for those families. In particular the estimates allow a vanishing sampling density $q$ and leave the fixed exponential growth rate open.
