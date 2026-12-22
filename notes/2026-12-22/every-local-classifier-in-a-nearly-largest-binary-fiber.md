# Every local classifier in a nearly largest binary fiber

The [count of disagreement sets](counting-distinct-disagreement-sets-inside-one-random-sample.md#a-coefficient-formula) pools pairs at all readings. Here a random set of positions is fixed first. We may then choose **any** nearly largest fiber of the binary sum. Sample a fixed number of independent uniform words in that fiber. Any Boolean function of their bits at one site defines a new mask when applied at all the sites. We determine the largest sum multiplicity on each such mask, even with adaptive alphabets. For two words there are two different thresholds, one for the number of possible disagreement sets and one for the number of possible sums on those sets.

## The experiment

Use either of the following settings.

* In the [last whole block experiment](the-critical-sample-size-after-the-last-whole-block.md#the-largest-atom-on-every-initial-sample), take an $n$-bit prime $p$ and $x$ of order at least $n$. Put $S$ equal to the log number of binary sums on the first $n$ powers, $s=S/n$, $J=\lfloor(\ln p)/S\rfloor$, and assume that the log number of sums on the first $Jn$ powers is $S+(1-o(1))\ln p$. For any $cn\le m\le Jn$, with $c>0$ fixed, take $`y_i=x^i`$ and $M=ms$. In particular at the original width $m=n$ we have $M=S$.
* Alternatively take $`y_i=\beta^i`$ for a nontorsion algebraic unit of degree $d$ and log Mahler measure $H\to0$, with $M=mH\to\infty$ and $d\ln(6m)=o(M)$.

Take a uniform $k$-set $`V\subseteq\{0,\ldots,m-1\}`$, with $M/k\to\rho$ and $`0<\rho<\ln2`$. Write

~~~math
 \mathcal F_u=\bigg\{X\in\{0,1\}^V:\ \sum_{i\in V}X_i y_i=u\bigg\}.
~~~

Here $k$ tends to infinity. A largest fiber has log size $k\ln2-M+o(k)$ with high probability by the cited estimate or its [native version (2)](../2026-12-20/the-largest-fiber-after-choosing-the-digits-on-a-random-set.md#the-largest-mass). A nearly largest fiber means $`\ln|\mathcal F_u|\ge k\ln2-M-o(k)`$. We give precise tolerances below.

Fix integers $R,B\ge1$. Draw $X^1,\ldots,X^R$ independently and uniformly in $`\mathcal F_u`$. At each $i\in V$ let $`c_i=(X_i^1,\ldots,X_i^R)`$. Assign to each pattern $`c\in\{0,1\}^R`$ an integer $`1\le a_c\le B+1`$. At site $i$ choose **any** set of $`a_{c_i}`$ digits from $`\{0,\ldots,B\}`$. Let $N$ count the words of chosen digits with a specified reading $`\sum_i b_i y_i`$, maximized over readings for these alphabets. Write

~~~math
                       A=2^{-R}\sum_c\ln a_c.
~~~

**Theorem.** For every $\epsilon>0$ there is $\delta>0$ such that except for a fraction $`\exp(-\Omega_\epsilon(k))`$ of masks $V$, the following holds for every $u$ with $`\ln|\mathcal F_u|\ge k\ln2-M-\delta k`$. Except with conditional probability $`\exp(-\Omega_\epsilon(k))`$ over the $R$ words, simultaneously for all patterns, all assignments of sizes and all choices of digits,

~~~math
 \boxed{\displaystyle
   \left|\#\{i:c_i=c\}-2^{-R}k\right|\le\epsilon k,
       \qquad
   \big|\ln N-(kA-M)_+\big|\le\epsilon k .}                            \tag{1}
~~~

Constants may depend on the fixed parameters and limiting ratio. Thus for independent uniform digits the negative log peak, Shannon entropy and log support are all $\min(kA,M)+o(k)$ with the same tolerance convention. Indeed the log number of inputs is $kA+o(k)$, and all bounded-digit readings on the whole interval have log support at most $M+o(M)$.

For any classifier $`f:\{0,1\}^R\to\{0,1\}`$ take $`a_c=b`$ if $f(c)=1$ and $`a_c=1`$ otherwise. On the selected sites the negative log peak is $\min(k\Pr(f(U)=1)\ln b,M)+o(k)$ for uniform $U$ in the pattern cube. The result also permits several different alphabet sizes on the same mask.

## Disagreement sets and their sums

Let $X,Y$ be independent uniform words of one nearly largest fiber. Identify words with sets, take $D=X\mathbin{\triangle}Y$ and write $`[U]=\sum_{i\in U}y_i`$. For a finite random variable $Z$ let $`\mathsf H_2(Z)=-\ln\sum_z\Pr(Z=z)^2`$. The entropies below are for the law in the chosen fiber, with the mask fixed. With probability tending to one over $V$, simultaneously for all nearly largest fibers,

~~~math
 \mathsf H(D),\ \ln|\mathop{\mathrm{supp}}D|
      =\min\{2(k\ln2-M),\,k\ln2\}+o(k),                              \tag{2}
~~~

~~~math
 \mathsf H_2([D]),\ \mathsf H([D]),\ \ln|\mathop{\mathrm{supp}}[D]|
      =\min\{2(k\ln2-M),\,M\}+o(k).                                  \tag{3}
~~~

Here and below the uniform $o(k)$ assertions can be taken with any prescribed $o(k)$ tolerance in the definition of nearly largest, by diagonal selection. For (2) the two terms meet at $k=2M/\ln2$. For (3) they meet earlier at $k=3M/(2\ln2)$. The second formula also holds for $[X\cap Y]$ or the reading of any nonaffine Boolean function of the two bits. On this fiber the affine part has fixed reading, and the remaining term is a nonzero integer of magnitude at most two times $[X\cap Y]$.

To prove (2), once $D$ is known,

~~~math
       2[X\cap D]=[D],\qquad [X\setminus D]=u-[X\cap D].
~~~

The coefficient two is injective in both settings. Use (1) on the disagreement and agreement masks with binary digits. For all but an exponentially small conditional probability, at the chosen tolerance the number of pairs giving the observed $D$ is at most

~~~math
             \exp\big(2(k(\ln2)/2-M)_++2\epsilon k\big).
~~~

Indeed both readings of $X$ are fixed and $Y$ is then determined. Subtract the mean log multiplicity from $`2\ln|\mathcal F_u|`$, using $2k\ln2$ on the exceptional part. This gives the entropy lower bound in (2) by first choosing the tolerance, then letting it tend to zero. Counting all pairs and all binary sets gives the two upper bounds. We prove (3) separately at the end.

## Entropy bounds for two projections

We record the part of the [exchangeable prefix proof (5)–(7)](../2026-12-20/the-largest-fiber-after-choosing-the-digits-on-a-random-set.md#many-words-in-one-fiber) used below. We have $k=o(m)$. Use a random ordering of the $k$ positions, with one letter from a fixed finite alphabet attached at each. The law of the letters may depend arbitrarily on the unordered set before ordering. Assume the entropy of the ordered positions alone is at least $k\ln m-O(k)$. We allow a fixed finite list of projections of the letters, each including the position. Each projected letter at $i$ has a value $`v y_i`$ for a bounded integral vector $v$ depending on the projection. Suppose the total value for each projection is zero. The positions alone are a projection with no value coordinates.

Write $W'$ for one such ordered projection. For any fixed tolerance $\xi>0$, use a common short prefix $`P_0`$ of the **full** letters, and let $\pi$ be the conditional law given $`P_0`$ of the next full letter including its site. Mark full letters of probability at least $\alpha/m$ for a small fixed $\alpha>0$. At site $i$ let $`d'_i`$ be the rational rank of the coefficient vectors $v$ for the marked letters in this projection. The bounds we use are

~~~math
 \mathsf H(W')\le k\,\mathbb E\mathsf H(\pi')
             -\frac M m\,\mathbb E\sum_{i=0}^{m-1} d'_i
             +\xi k+o(k),                                             \tag{4}
~~~

where $\pi'$ is the projection of $\pi$. They hold simultaneously, on a further subsequence of every subsequence, with $\alpha$ as small as needed at fixed alphabet and tolerance.

Here are details of the common prefix and the change of reading. For the prime experiment use the additive group of $\mathbb Z[T]/(G)$ and $T^i$ for the values before reduction, as in the [full polynomial proof](the-critical-sample-size-after-the-last-whole-block.md#the-random-alphabet-estimate-for-the-whole-polynomial). The measure parameter there is $\ln M(G)\sim s$. By [the bounded fibers (5)](the-critical-sample-size-after-the-last-whole-block.md#how-many-integral-readings-can-meet-one-residue) every total which is zero in the prime has entropy $o(M)$ before reduction, also for any fixed number of coordinates. In the native case totals are zero already. The whole-interval bound $M+o(M)$ per scalar reading used above follows from the same comparison, or the [embedding count](../2026-12-19/sparse-poisson-digits-carry-the-full-entropy.md#the-entropy-budget) in the native case.

Choose the prefix and following block by the small drop in next-letter entropy for the full letters as in the cited proof. The prefix has length at most $\kappa$ times the block length, with the latter comparable to $k$ for fixed $\kappa$. To bound $\mathsf H(W')$, reveal the full prefix first. Each later projected letter costs at most its entropy given that prefix. The mutual information of projected block and projected suffix given that prefix is at least the conditional entropy of the projected block sum minus $o(M)$, since the suffix and prefix recover the sum given the total. The prefix overhead is $O(\kappa k)$ by the same conditional entropy bounds as there, using the lower bound for the ordered positions. The block sum has entropy $O(k)$ by the whole-interval bound.

For each projection apply [the probe comparison in (7)](../2026-12-20/the-largest-fiber-after-choosing-the-digits-on-a-random-set.md#many-words-in-one-fiber) to the **full letters** with the projected values, selecting one representative per direction among the marked full letters. The entropy drop and marking probabilities are therefore those of exactly the same law in each application. The [direction estimate (3)](../2026-12-20/the-largest-fiber-after-choosing-the-digits-on-a-random-set.md#changing-directions-of-independent-probes) lower bounds the block sum entropy by the rank term in (4) up to any fixed tolerance times $M$ and $o(M)$. Its validity for the ring above is given by the full polynomial argument. One may pad the values by zeros to take a single finite direction alphabet and the same probe parameters for all projections. Choosing parameters as in (7) there proves (4).

## Tilting the tuples in a single fiber

Fix a function $`\phi:\{0,1\}^R\to\mathbb R`$ and let $\bar\phi$ be its uniform average. Write $`N_*(\mathbf X)`$ for the maximum of $N$ over all allowed alphabets given the tuple of words. For $`0<\theta<1`$ define

~~~math
 \begin{aligned}
 \Psi(\mathbf X)&=\ln N_*(\mathbf X)+\sum_{i\in V}\phi(c_i),
 \\ Z(V)&=\max_u \sum_{\mathbf X\in\mathcal F_u^R}\exp(\theta\Psi(\mathbf X)).
 \end{aligned}
~~~

Use $`\rho_k=M/k`$. For every sufficiently small $\theta$ and every $\epsilon'>0$, except with probability $`\exp(-\Omega_{\theta,\epsilon'}(k))`$,

~~~math
  \frac{\ln Z(V)}k\le
     R(\ln2-\rho_k)+\theta\big(\bar\phi+(A-\rho_k)_+\big)
                         +O(\theta^2)+\epsilon'.                      \tag{5}
~~~

To prove this take integers $q,t\ge2$ and $`0<\lambda<1`$. Choose $V$ with probability proportional to $Z(V)^\lambda$. Given $V$ fix a maximizing $u$ and take $q$ independent groups of $R$ words from the corresponding tilted law. Given each group, choose maximizing alphabets and target deterministically, and sample $t$ independent uniform witnesses in that digit fiber. Order the positions uniformly. Let $`W_0`$ consist of positions, $`W_1`$ of positions and all the bits, and $`W_2`$ of the full letters including the witnesses. Directly by the conditional entropy formula,

~~~math
 \begin{aligned}
 \ln\left(k!\sum_V Z(V)^\lambda\right)
   ={}&(1-\lambda/q)\mathsf H(W_0)
       +(\lambda/q)(1-\theta/t)\mathsf H(W_1)
       +\frac{\lambda\theta}{qt}\mathsf H(W_2)
     \\ &+\frac{\lambda\theta}{q}\,
             \mathbb E\sum_{i\in V}\sum_{a=1}^q\phi(c_{i,a}),
 \end{aligned}                                                         \tag{6}
~~~

where $`c_{i,a}`$ is the pattern in group $a$. Since $`|\ln Z(V)|=O(k)`$ for every mask, the hypothesis on position entropy holds. Use as values at $`W_1`$ all $Rq-1$ differences of bits from the first bit at that site. At $`W_2`$ append the $t-1$ digit differences from the first witness in each group. Their totals vanish by choice of the common fiber and of the witness fibers.

Let $`d_i,D_i`$ be the two marked ranks. At a fixed site, the preimage of the marked span in the raw $Rq$ bits has dimension $`d_i+1`$. Choose $`d_i+1`$ pivot coordinates determining the bit tuple. At most $`u_i=Rq-d_i-1`$ groups are missing any of their $R$ bit pivots. For fixed bits the auxiliary differences belong to a translate of the kernel of the projection from the full marked span to the first one. Choose $`D_i-d_i`$ pivots determining these differences, with $`f_a`$ in group $a$, so $`0\le f_a\le t-1`$ and $`\sum_a f_a=D_i-d_i`$. Thus given the pattern tuple, the number of marked witness tuples at this site is at most

~~~math
                       C_B^q\prod_{a=1}^q a_{c_a}^{f_a}.
~~~

One may first record the chosen alphabet and the first digit in each group, then the digits at the pivots.

We bound the conditional digit entropy at site $i$, with bit entropy having coefficient one and witness entropy given bits having coefficient $\theta/t$. Include the score $`\theta\sum_a\phi(c_a)`$, whose mean over the next letter times $k$ gives the total score before its coefficient in (6), by exchangeability. For marked letters the Gibbs inequality bounds this expression by

~~~math
 K_i=\frac{q\theta}t\ln C_B+(d_i+1)\ln2
       +\sum_{a=1}^q\ln\mathbb E_c
                    \exp\left(\theta\left(\phi(c)+\frac{f_a}t\ln a_c\right)\right)
       +O_{R,B,\phi}(\theta u_i),                                     \tag{7}
~~~

where $c$ is uniform on the pattern cube. In fact sum the exponential weights over unrestricted choices of the bit pivots. Fully present groups then have independent uniform patterns. For the groups missing a pivot replace the exponent by its maximum, paying the indicated error. Use a sufficiently large nonnegative error constant in the definition of $`K_i`$. Unmarked letters have total mass $`O_{q,t,R,B}(\alpha)`$ across all sites. Splitting by the marking indicator costs $`o_{\alpha\to0}(1)`$ in the averaged next-letter entropy and score at fixed parameters, since the non-position alphabets are bounded.

Apply (4) to (6). The position entropy has coefficient one in total, so the Gibbs bound for it and the contribution from (7) is

~~~math
     \ln\sum_{i=0}^{m-1}\exp((\lambda/q)K_i)
       \le \ln m+\frac{\lambda}{qm}\sum_i K_i+O_{R,B,\phi}(\lambda^2).
~~~

Here $`|K_i|=O_{R,B,\phi}(q)`$, and the inequality follows by the bounded exponential moment expansion. After subtracting the rank costs the relevant expression at each site satisfies

~~~math
 \begin{aligned}
 K_i-\rho_k\left(d_i+\frac\theta t(D_i-d_i)\right)
   &\le Rq(\ln2-\rho_k)+\rho_k
           -(\ln2-\rho_k-O(\theta))u_i
   \\ &\quad+q\theta\big(\bar\phi+(A-\rho_k)_+\big)
                             +O(q\theta^2+q\theta/t).
 \end{aligned}
~~~

Indeed each logarithmic moment in (7) is at most $`\theta(\bar\phi+f_a A/t)+O(\theta^2)`$. The coefficient of $`u_i`$ is nonpositive for sufficiently small $\theta$, since $`\rho<\ln2`$.

Subtract $\ln(k!\binom mk)=k\ln m+o(k)$, then divide by $\lambda k$. Sending the tolerances in (4) and the unmarked error to zero for fixed $q,t,\lambda$ gives

~~~math
 \frac{\ln\mathbb E_V Z(V)^\lambda}{\lambda k}
 \le R(\ln2-\rho_k)+\theta\big(\bar\phi+(A-\rho_k)_+\big)
                  +O(1/q+\theta/t+\theta^2+\lambda)+o(1),
~~~

now for the original uniform mask. The subsequence statement in (4) suffices since the argument works on every putative violating subsequence. Choose $q,t$ large, then $\lambda$ small, and apply Markov to obtain (5).

For each fixed test choose $\theta$ small compared with the desired tolerance, then $\epsilon'$ and $\delta$ small compared with $\theta$ times that tolerance. Dividing (5) in exponential form by $`|\mathcal F_u|^R`$ proves the conditional upper tail for $\Psi/k$ above $`\bar\phi+(A-\rho_k)_+`$. Take $`a_c=1`$ throughout and $\phi$ both signs of each pattern indicator to get the frequency estimates. Taking $\phi=0$ gives the peak upper bound. The matching lower bound for every alphabet follows by dividing the number of inputs by the whole-interval support bound and using $N\ge1$. This proves (1) by a finite union bound.

## A flat bound for vector alphabets

We give the estimate used for the reading in (3). Let $\mathcal A$ be a fixed finite subset of $\mathbb Z^\ell$ with positive weights $w(a)$, using the same alphabet at each chosen site. Let $`N_w(V)`$ be the maximum over vector readings of the sum of product weights of words attaining the reading. Write $`w(F)=\sum_{a\in F\cap\mathcal A}w(a)`$ and take rational affine flats $F$ meeting the alphabet. Then except with probability $`\exp(-\Omega_\epsilon(k))`$,

~~~math
   \left|\frac{\ln N_w(V)}k-
        \max_F\{\ln w(F)-\rho_k\dim F\}\right|\le\epsilon .             \tag{8}
~~~

In fact this bound only needs $`0<\rho<\infty`$.

For the upper bound use $V$ tilted by $`N_w(V)^\lambda`$, take $q$ independent words with probabilities proportional to their product weights in a common maximizing fiber, and use differences from the first word. In place of (6) we have coefficients $1-\lambda/q,\lambda/q$ on the position and full entropies, with the added score $(\lambda/q)$ times the expected sum of log weights on the $q$ words. Write $`d_i`$ for the marked rank. The marked tuples at $i$ lie in a linear subspace of dimension at most $`d_i+\ell`$. Set $`G=\max_F(\ln w(F)-\rho_k\dim F)`$. The sum of product weights on those tuples is at most

~~~math
                          \exp(qG+\rho_k(d_i+\ell)).
~~~

Indeed reveal the $q$ coordinates in order, each coordinate here a vector in $\mathbb Z^\ell$. For fixed earlier vectors the next lies in an affine flat of dimension the increase in rank of the projected subspace. These increases sum to at most $`d_i+\ell`$. Apply the definition of $G$ at each step and sum from the last vector back to the first.

Using (4) and the position entropy bound as in (7), the term $`\rho_k d_i`$ cancels the rank cost. Thus $`\ln\mathbb E N_w^\lambda/(\lambda k)\le G+O(1/q+\lambda)+o(1)`$ and Markov proves the upper bound. For the lower bound restrict every digit to an optimizing flat. On its affine span one can choose $\dim F$ coordinates that determine the rest by rational affine functions. This holds for the readings as well, after adding fixed translations and clearing fixed denominators, which act injectively for large $p$ or at the native unit. It suffices to use the finitely many affine spans of subsets of the alphabet. There are at most $\exp(M\dim F+o(M))$ such readings by the scalar support bound in each of the chosen coordinates, so pigeonholing proves (8).

## The reading of the intersection

Apply (8) with unit weights on the sixteen letters

~~~math
                  (a,b,c,d,ab-cd),\qquad a,b,c,d\in\{0,1\}.
~~~

The maximum numbers of letters in affine dimensions $0,1,2,3,4,5$ are at most

~~~math
                            1,\ 2,\ 4,\ 6,\ 10,\ 16.
~~~

For dimensions up to two project onto the four bit coordinates and choose determining coordinates there. For dimension four a hyperplane ignoring the last coordinate contains at most eight letters. Otherwise membership equates $ab$ minus an affine function of $a,b$ to $cd$ minus an affine function of $c,d$. Each of these two functions has level sizes at most three by its nonzero mixed difference. Its squared level sizes sum to at most ten, so Cauchy–Schwarz gives the bound.

For dimension three the bit projection has dimension at most three. If it contains at least seven vertices, it must be a three-dimensional cube obtained by fixing a coordinate or identifying two coordinates up to complementation. Indeed a defining hyperplane using at least three bits contains at most six vertices. Complement bits to make nonzero coefficients positive, then use the antichain bound on those bits, allowing the others freely. A hyperplane using one or two bits gives the asserted alternatives. On such a cube $ab-cd$ cannot be affine. A fixed bit leaves the opposite quadratic term, and identification either leaves that opposite term or gives two distinct quadratic terms, with nonzero coefficients. Any nonzero multilinear polynomial of degree at most two on three bits is nonzero on at least two vertices, as is seen by fixing the variables outside a highest-degree monomial. Thus the fifth coordinate agrees with any affine function on at most six vertices. It must be an affine function on the proposed flat since the bit projection has full dimension three there. This proves the counts.

For $`0<\rho_k<\ln2`$ these six bounds give

~~~math
                  G\le\max\{\ln4-2\rho_k,\ \ln16-5\rho_k\}.
~~~

For example the lines of ranks three and four both lie below this envelope at its corner $`\rho_k=2\ln2/3`$, and their slopes lie between those of the two pieces. Use the target $(u,u,u,u,0)$ in (8). It counts quadruples from $`\mathcal F_u`$ with equal readings of the two intersections. Dividing by $`|\mathcal F_u|^4`$ shows that the negative log of the collision probability of $[X\cap Y]$ is at least

~~~math
                 \min\{2(k\ln2-M),M\}-o(k).
~~~

The number of pairs and the scalar support bound give the reverse bound on log support. Collision entropy is at most Shannon entropy, which is at most log support. Finally $[D]=2u-2[X\cap Y]$, proving (3).

These are necessary conditions in the vanishing last-block regime. They determine how the two thresholds differ, but do not rule out that regime.
