# Near-zero phase patterns and binary masks with bounded amplitudes

Let $p\to\infty$ through primes and take **any** list $g_i\in\mathbb F_p$, $1\le i\le N$. For $\xi$ uniform in $\mathbb F_p$ write $\theta_i(\xi)=\xi g_i/p$ in $\mathbb T=\mathbb R/\mathbb Z$ and write $`\|x\|`$ for distance to zero in $\mathbb T$. Let $a\to0$, $M=aN\to\infty$. Use two hypotheses.

* The critical moment is small,

~~~math
       \ln\mathbb E_\xi\exp\left(a\sum_{i=1}^N
                             \cos(2\pi\theta_i(\xi))\right)=o(M).
                                                                    \tag{1}
~~~

* At every fixed $B\ge1$ and uniformly on every mask $J$ of at most $2M$ positions,

~~~math
     \ln\#\left\{\sum_{i\in J}c_i g_i:c_i\in\mathbb Z,\quad
                                   |c_i|\le B\right\}\le M+o(M).
                                                                    \tag{2}
~~~

For powers $g_i=x^{i-1}$ these follow under the hypotheses of the [critical sparse mask theorem](all-bounded-sums-on-every-sparse-mask-at-the-critical-width.md). In particular (1) is equivalent to $\ln Z_N(a/2)=o(M)$ there by the uniform Taylor error $O(Na^2)$. There is no angular or size restriction on conjugates here.

## The optimal size with public amplitudes

Let $L=\ln2$. Choose a uniform random ordering of the sites with initial sets $I_s$. Independently at each site draw a uniform integer $`b_i\in\{1,\ldots,B\}`$. These amplitudes are fixed and known before testing binary subset sums on the sites. Write $q(I_s,b)$ for the probability of agreement of two independent fair sums using steps $b_i g_i$, and $Y(I_s,b)$ for the number of different sums.

For every fixed $\epsilon>0$ there is a fixed integer $B_0$ such that for every fixed $B\ge B_0$, with probability tending to one in the ordering and amplitudes, simultaneously for $0\le s\le 2M$,

~~~math
 \boxed{\displaystyle
      \min(sL,M)-\epsilon M\le -\ln q(I_s,b)
                         \le\ln Y(I_s,b)\le\min(sL,M)+o(M).}         \tag{3}
~~~

In particular the optimal size $M/L$ can be reached to arbitrarily small fixed tolerance with an alphabet bound independent of $N$. Each position has exactly two possible digits, zero and $b_i$. Equivalently on a typical uniform mask at this size, all but a vanishing fraction of the bounded amplitude assignments work. The case $b_i=1$ at every site remains open in this generality.

The main step controls all near-zero phase sets on one sample. It avoids any factor depending on $p$, even when the sampling scale $M$ is much smaller than $\ln p$.

## A packing lemma for near-zero tests

We will use the following geometric statement. Let $\Gamma_n\subseteq\mathbb T^{k_n}$ be subgroups with $k_n\to\infty$. Assume multiplication by each fixed positive integer is bijective on $\Gamma_n$ for all sufficiently large $n$. Write $P_\sigma(E)$ for the maximum number of elements of $E$ at pairwise sup distance at least $\sigma$, using circle distance in each coordinate. Suppose there is a finite $C$ such that **for every fixed** $\sigma>0$,

~~~math
                \limsup_n k_n^{-1}\ln P_\sigma(\Gamma_n)\le C .      \tag{4}
~~~

Then for any $\lambda_n\to0$ and fixed $\delta>0$, the following is impossible on any subsequence. For **each** binary vector $y$ of length $k_n$ there is $X(y)\in\Gamma_n$ with

~~~math
             \|X_i(y)\|\le\lambda_n\ \text{if } y_i=0,\qquad
             \|X_i(y)\|\ge\delta\ \text{if } y_i=1 .                 \tag{5}
~~~

Two properties matter. Having a bound at every fixed scale allows sums of arbitrarily many independent witnesses. Divisibility prevents the witnesses from simply encoding independent torsion coordinates.

### Localizing the entropy bound

Suppose (5) holds, passing to the offending subsequence. Below we abbreviate $k=k_n$. For $A\subseteq[1,k]$ set

~~~math
     G(A,\eta)=\{x\in\Gamma_n:\|x_i\|\le\eta\ (i\notin A)\}.
~~~

Consider all choices of an infinite subsequence and sets $A$ with $|A|\gg k$ on which the limits in the following formula exist for every pair of positive dyadic scales. Such choices are available for any sequence of sets of this relative size, by (4) and diagonal extraction. Define

~~~math
    c(A)=\sup_{\sigma>0}\inf_{\eta>0}
           \lim_n\frac{\ln P_\sigma(\pi_A G(A,\eta))}{|A|},
~~~

where $\pi_A$ is coordinate projection and the scales in the extremizations are dyadic. Take $`c_*`$ to be the infimum of $c(A)$ over **all** the choices above. By (5) with labels zero outside $A$ we have $`c_*\ge L`$, and by (4) taking all coordinates gives $`c_*\le C`$.

Fix $\gamma>0$ small to be chosen below. Choose a subsequence and sets $A$ with $`c(A)\le c_*+\gamma`$. Put $m=|A|$ and $`E=\{X(y):y_i=0\ (i\notin A)\}`$. For a fixed positive integer $b$ write $bE$ for sums of $b$ members. For every fixed $u\in(0,1)$ and $\sigma>0$, uniformly over $J\subset A$ with $|J|=\lfloor um\rfloor$,

~~~math
      \ln P_\sigma(\pi_J(bE))\le (c_* u+\gamma+o(1))m.               \tag{6}
~~~

Indeed pass to a subsequence attaining the upper limit for any choice of $J$, and refine so the limits defining $c(A\setminus J)$ exist. Fix $\tau>0$ and take dyadic $s>0$ such that the limiting packing rate for $A\setminus J$ at separation $s$ is at least $`c_*-\tau`$ at every fixed dyadic leakage. For each small fixed dyadic $\eta<\sigma/4$, add a maximizing set for that packing at leakage $\eta/2$ to a lifted maximizing set from the left of (6). The sums lie in $G(A,\eta)$ since $b\lambda_n\to0$. On $J$ two different choices from the second set remain separated by $\sigma/2$, and for the same choice the first set separates on $A\setminus J$ by $s$. Taking logs, dividing by $m$ and passing to limits, the left rate plus $`(1-u)(c_*-\tau)`$ is at most $c(A)$, by taking the infimum over $\eta$ at a fixed dyadic separation below $\min(s,\sigma/2)$. Send $\tau$ to zero. The same simpler inclusion in $G(A,\eta)$ gives

~~~math
             \ln P_\sigma(\pi_A(bE))\le(c_*+\gamma+o(1))m.           \tag{7}
~~~

The localization in (6) is needed. An entropy bound on a full vector does not in general scale with the number of coordinates inspected.

### Many coordinates must escape finite subgroups

Give $X=X(y)$ uniform independent labels on $A$, the others zero. Set $\alpha=10^{-3}$. For every fixed positive integer $R$, there is a $\zeta>0$ such that eventually at least $\alpha m$ indices $i$ in $A$ satisfy

~~~math
     \Pr\left\{\min_{1\le l\le R}\|l X_i\|\ge\zeta\right\}
                                                  \ge\alpha.         \tag{8}
~~~

Suppose this fails and pass to a subsequence with $\zeta\downarrow0$ violating it. Put $q=\mathrm{lcm}(1,\ldots,R)$. Then on average at most $2\alpha m$ coordinates fail $`\|qX_i\|\le q\zeta`$. At least half the label vectors have at most $4\alpha m$ failures. Fix one failure set by pigeonholing, leaving $J$ its complement in $A$. The number of distinct label patterns on $J$ is at least

~~~math
       2^{m-1-4\alpha m}
             \left(\sum_{j\le4\alpha m}\binom mj\right)^{-1}
                                                   \ge e^{m/2}
~~~

for large $m$ by the binomial bound. Take a representative for each. Their projections on $J$ have separation at least $\delta/2$ and all their $q$-multiples are within $q\zeta$ of zero there.

Choose a fixed integer $D$ and form sums

~~~math
                 X^{(0)}+q^{-1}X^{(1)}+\cdots+q^{1-D}X^{(D-1)}
                       \quad\text{in }\Gamma_n
~~~

from independently chosen representatives, using bijectivity. For any two different lists multiply their difference by $q^j$ where $j$ is the last index of disagreement. Earlier terms on $J$ then have combined sup norm $O_{q,D}(\zeta)$, while the term at $j$ has norm at least $\delta/2$. Hence the sums before multiplication are separated by $\delta/(4q^D)$. Their number is at least $e^{Dm/2}$. Since $m\gg k$, choosing $D$ sufficiently large contradicts (4), proving (8).

### Independent additions force too much entropy

For a torus vector $V$ let $[V]_Q$ be its vector of interval indices in a uniform grid of $Q$ bins on the circle, using half-open intervals. If $V$ on $J$ coordinates is supported on $\pi_J(bE)$, then

~~~math
          \mathsf H([V]_Q)\le\ln P_{1/(4Q)}(\pi_J(bE))+|J|\ln 2
~~~

by a maximal separated set, since a ball has at most two bin choices per coordinate.

Choose $u,\gamma>0$ sufficiently small in terms of $C,\alpha$ that $u<\alpha/2$ and

~~~math
           (C+\ln2)u+\gamma< \alpha^2/1000 .
~~~

Fix a large integer $R$ for (8), to be specified later. Among those good indices sample $\lfloor um\rfloor$ distinct coordinates in uniform order. At each step let $\mathcal F$ record $[X]_Q$ on the earlier coordinates for some fixed integer $Q$ to be chosen. Its entropy is at most $\alpha^2 m/500$ by (6) and the bin bound, extending any prefix of coordinates to length $\lfloor um\rfloor$.

For each fixed prefix of indices, independence of the labels before observation gives

~~~math
       \sum_{i\in A} I(y_i;\mathcal F)\le\mathsf H(\mathcal F).
~~~

By the binary relative entropy bound $D(p\Vert 1/2)\ge2(p-1/2)^2$, the average over the next index and $\mathcal F$ of the indicator of $\Pr(y_i=0\mid\mathcal F)<1/4$ is at most $8(\alpha^2 m/500)/(\alpha m/2)<\alpha/4$. Thus we can choose the order successively so that this probability is at most $\alpha/4$ at each chosen site, with the randomness now only that of $X$.


For each chosen site and each $1\le l\le R$, it follows that

~~~math
     \mathbb E\left|\mathbb E\left(e^{2\pi\mathrm i l X_i}
                                   \mid\mathcal F\right)\right|^2
                         \le 1-c(\alpha,\zeta).                       \tag{9}
~~~

Indeed use two conditionally independent copies. On histories where the zero label has conditional probability at least $1/4$, ask for that label in the first copy and the event of (8) in the second. The total probability is at least $(\alpha-\alpha/4)/4$. The difference after multiplication by $l$ has distance at least $\zeta/2$ from zero for large $n$ since $R\lambda_n\to0$. This gives (9) by taking real parts.

Take $b$ independent witnesses and write $V$ for their sum on $A$. At each step let $\mathcal G$ record all $b$ earlier bin histories. By independence and (9),

~~~math
       \mathbb E\left|\mathbb E(e^{2\pi\mathrm i l V_i}\mid\mathcal G)\right|
               \le(1-c(\alpha,\zeta))^{b/2}\le R^{-2}
                  \quad (1\le l\le R)
~~~

for a sufficiently large fixed $b$, chosen before $Q$. The constants in (9) are independent of $Q$.

Use the Fejér kernel

~~~math
          F_R(v)=\frac1R\left|\sum_{j=0}^{R-1}
                                     e^{2\pi\mathrm i jv}\right|^2.
~~~

It is at least $4R/\pi^2$ on $`\|v\|\le1/(2R)`$ by the geometric sum. Its Fourier coefficients are at most one and vanish at $|l|\ge R$. Thus the expected maximum conditional mass of an arc of length $1/R$ for $V_i$ is $O(1/R)$, by translating the kernel and summing the conditional Fourier bounds.

Take $Q\ge bR$ fixed. Let $\widetilde V$ be the sum after rounding each witness down to its own $Q$-grid point in each coordinate. Since $`\|\widetilde V_i-V_i\|\le1/R`$, its maximum conditional $R$-bin probability also has expectation $O(1/R)$. It follows by Jensen that $\mathsf H([\widetilde V_i]_R\mid\mathcal G)\ge\ln R-O(1)$. The earlier bins of this rounded sum are determined by $\mathcal G$. Summing by the entropy chain rule on the chosen coordinates and comparing the two sums gives

~~~math
    \lfloor um\rfloor(\ln R-O(1))
        \le \mathsf H([\widetilde V]_R)
        \le \mathsf H([V]_R)+m\ln3
        \le (C+\gamma+\ln6+o(1))m
~~~

by (7). The constant in $O(1)$ is absolute. Choose $R$ large enough to contradict this inequality. This proves the packing lemma.


## From sparse sum counts to uniform sampling of phase neighborhoods

For a set $J$ of $k$ sites with $k\asymp M$ and $k\le 2M$, let $\Gamma$ be the group of restrictions $(\theta_i(\xi))_{i\in J}$. Multiplication by a fixed positive integer on this group is bijective eventually since $p\to\infty$. We check (4) from (2).

Take a maximal $\sigma$-separated family in sup distance for fixed $0<\sigma<1/2$. Greedily keep a subfamily in which each pair differs by at least $\sigma/4$ on at least $\nu k$ coordinates. At each choice the number removed, including the chosen point, is at most

~~~math
           \sum_{j\le\nu k}\binom kj\lceil 2/\sigma\rceil^j .
~~~

Indeed fix the exceptional coordinates and partition their possible values into bins of diameter below $\sigma$. On the rest all removed points are within $\sigma/4$ of the chosen one. Take $\nu>0$ sufficiently small in terms of $\sigma$ that the loss is at most $e^k$ for large $k$.

For each retained vector $z$ form the unit vector of values $e^{2\pi\mathrm i c\cdot z}$ over all $`c\in\{0,\ldots,B-1\}^J`$, normalized in Euclidean norm. By (2) their span has dimension at most $e^{M+o(M)}$, since columns with the same sum in $\mathbb F_p$ are identical. Distinct vectors have inner product of modulus at most $(2/(B\sigma))^{\nu k}$ by the geometric sum in each coordinate. Choose fixed $B$ large enough to make this at most $e^{-2M}$. If there are $s$ vectors the Gram matrix has rank at least $s^2/(s+s^2e^{-4M})$ by Cauchy–Schwarz for its eigenvalues. Thus $s\le 2e^{M+o(M)}$, giving (4) with any fixed upper bound for $M/k+2$ as $C$.

For thresholds $0<\lambda<\delta$ call a set of sites shattered if all its binary labels occur for some frequency per labeling as in (5). We have proved that for every fixed $\delta>0$ and $\tau>0$, there is a fixed $\lambda\in(0,\delta)$ such that no set of at least $\tau M$ sites is shattered eventually. Otherwise select a sequence of counterexamples with $\lambda\downarrow0$ and restrict the shattered sets to a size comparable to $M$ below $2M$, contradicting the lemma.

For every fixed $0<\delta<1/2$ and $\eta>0$ there is a fixed $\lambda>0$ such that for $I$ uniform of size $s=\lfloor M/L\rfloor$ we have, with probability tending to one, simultaneously for all $\xi$,

~~~math
        \frac1s\#\{i\in I:\|\theta_i(\xi)\|\le\lambda\}
          \le \frac1N\#\{i:\|\theta_i(\xi)\|\le\delta\}+\eta.         \tag{10}
~~~

For a proof choose a large fixed integer $D$ and small fixed $\tau$. Starting with $\delta_0=\delta$ choose successively smaller fixed $\delta_j$ for $1\le j\le D$ so the preceding shattering bound applies with thresholds $\delta_j,\delta_{j-1}$. Use $\lambda=\delta_D$. If (10) fails, fix a violating frequency and take a disjoint second uniform sample of $s$ sites from the remainder. Since $s/N=o(1)$, by the sampling variance bound with conditional probability at least $1/2$ the first sample has a larger proportion of $\lambda$-small sites than the second has of $\delta$-small sites by at least $\eta/2$.


Condition instead on the pooled $2s$ sites and randomly split. For each frequency some $j$ leaves at most $2s/D$ sites with distances in $(\delta_j,\delta_{j-1})$. Remove these sites, and on the rest label distances at most $\delta_j$ by zero and those at least $\delta_{j-1}$ by one. For a fixed $j$ and removal set the number of full labelings on the rest is at most $\sum_{i\le\tau M}\binom{2s}i$ by the binary Sauer–Shelah inequality and our shattering bound. Thus the number of labelings with removals is at most

~~~math
        D\left(\sum_{i\le2s/D}\binom{2s}i\right)
          \left(\sum_{i\le\tau M}\binom{2s}i\right).
~~~

All $\lambda$-small sites receive zero and all zeros are $\delta$-small. For any labeling the probability the first sample has at least $\eta s/2$ more zeros than the second is at most $\exp(-\eta^2s/8)$, by pairing the pooled sites uniformly and orienting each pair independently. Taking $D$ large and $\tau$ small makes the displayed count at most $\exp(\eta^2s/16)$ for large $s$, proving (10).

## Using the critical moment

Fix a small $\eta>0$. Choose an integer $R>1/\eta$ and use $f=F_R/R$. It has constant coefficient $1/R$, nonnegative Fourier coefficients summing to one and $f(0)=1$. Choose $\delta>0$ so $f\ge1-\eta$ on $`\|v\|\le\delta`$. By (1), convexity and invariance of the uniform frequency law under multiplication by $1,\ldots,R-1$,

~~~math
      \ln\mathbb E_\xi\exp\left(a\sum_i f(\theta_i(\xi))\right)
                                             \le\eta M+o(M).
~~~

Indeed separate the constant term and apply convexity to the remaining cosine combination, adding a zero function to make the weights sum to one. Writing $u_\delta(\xi)$ for the proportion on the right of (10) before adding $\eta$, this gives

~~~math
                \ln\mathbb E_\xi e^{M u_\delta(\xi)}
                                          \le2\eta M+o(M).           \tag{11}
~~~

Choose $\lambda$ from (10), then a fixed $B$ sufficiently large that

~~~math
       B^{-1}\left|\sum_{b=1}^B e^{2\pi\mathrm i bv}\right|
                                \le\eta\qquad(\|v\|>\lambda).
~~~

For any mask passing (10), Fourier inversion and independence of the amplitudes give

~~~math
 \begin{aligned}
   \mathbb E_b q(I,b)
    &=\mathbb E_\xi\prod_{i\in I}
            \frac{1+B^{-1}\sum_{b=1}^B\cos(2\pi b\theta_i(\xi))}{2}
    \\ &\le \exp(-sL+s\eta+sL\eta)\mathbb E_\xi e^{M u_\delta(\xi)}
       \le \exp(-M+5\eta M+o(M)).
 \end{aligned}
~~~

Indeed each factor is at most one and at most $(1+\eta)/2$ outside the $\lambda$-neighborhood. Apply Markov and take $\eta$ sufficiently small compared with $\epsilon$. Adding one independent bit increases collision entropy by between zero and $L$, by expanding the squared norm of the average of a mass function and its translate. Therefore the lower bound at $s=\lfloor M/L\rfloor$ gives all sizes in (3), taking a smaller tolerance there. The upper bound is (2) and the elementary bound $2^s$. This proves (3).

The amplitude average is used only at the last step. It makes the factor outside a small neighborhood at most $1/2+o_\eta(1)$, which is false for a single ordinary bit. The argument leaves the full ordinary exponential growth problem open.

## Three exact tests by doubling the ordinary sum

Keep (1) and (2) and set $s=\lfloor M/L\rfloor$. Given the random mask $I=I_s$, let $X=\sum_{i\in I} E_i g_i$ with independent fair bits, and let $X'$ be an independent copy **on the same mask**. Write $\mathsf H_0$ for log support size, $\mathsf H_1=\mathsf H$ for Shannon entropy and $\mathsf H_2$ for negative log collision probability. Evaluate each entropy with the mask fixed. For $j=0,1,2$ put

~~~math
             d_j=\mathsf H_j(X+X')-\mathsf H_j(X).
~~~

For each $j$ separately, in probability over the mask,

~~~math
        \boxed{\displaystyle
        \mathsf H_j(X)=M+o(M)\quad\Longleftrightarrow\quad d_j=o(M).}
                                                                    \tag{12}
~~~

The implication to the right uses just (2) at coefficient bound two and monotonicity under independent addition. The converse uses (3) with an arbitrarily small **fixed** tolerance, followed by the transfer bounds below. For every typical mask some choice of the amplitudes achieves all three lower bounds $M-\epsilon M$ since $\mathsf H_0\ge\mathsf H_1\ge\mathsf H_2$. In each case the estimate at this size gives the entire profile $\min(tL,M)+o(M)$ through $t\le2M$ along a random permutation. Adding a bit costs at most $L$ for each entropy, the entropies are nondecreasing, and (2) supplies the upper bound.

To prove the transfers fix the mask and amplitudes $1\le b_i\le B$, and let $V=\sum_{i\in I} b_i E_i g_i$.

### Log support

Set $A=\mathrm{supp}(X)$ and $K=|A+A|/|A|$. The support of $V$ is contained in the $B$-fold sumset $BA$. Thus

~~~math
       \mathsf H_0(V)\le\ln|BA|\le\mathsf H_0(X)+B d_0 .
~~~

Here is the short sumset argument. Choose a nonempty $D\subseteq A$ minimizing $r=|D+A|/|D|\le K$. For any nonempty finite $C$, enumerate its elements $c_i$, and put $`D_i=\{d\in D:c_i+d\notin\bigcup_{h<i}(c_h+D)\}`$. The new contribution of $c_i+D+A$ to $C+D+A$ is at most $|D+A|-|(D\setminus D_i)+A|\le r|D_i|$, since every translate from $D\setminus D_i$ has already appeared. Summing gives $|C+D+A|\le r|C+D|$. Iterating from a singleton gives $|BA|\le|D+BA|\le K^B|A|$.

### Shannon entropy

There is a direct estimate for the original fair sum law,

~~~math
             \mathsf H(V)\le\mathsf H(X)+2(B-1)d_1 .                  \tag{13}
~~~

Put $T_j=\sum_{i\in I:b_i\ge j}E_i g_i$, so $T_1=X$ and $V=\sum_{j=1}^B T_j$. Take fresh independent copies $W_2,\ldots,W_B$ of $X$, independent of the bits. The tuple

~~~math
        \left(T_1+\sum_{j=2}^B W_j,\,
                         T_2-W_2,\ldots,T_B-W_B\right)
~~~

determines $V$ by addition. Given $V$ it still has entropy at least $(B-1)\mathsf H(X)$, as is seen by conditioning further on all the bits.

The first entry has entropy at most $\mathsf H(X)+(B-1)d_1$. Indeed, for independent $U,W,Z$ the gain $\mathsf H(U+W)-\mathsf H(U)=I(W;U+W)$ cannot increase on adding $Z$ to $U$, by data processing. Each later entry has entropy at most $\mathsf H(X)+d_1$, by completing $T_j$ to a full copy with the omitted independent bits and using that $-W_j$ is a translate in law of $W_j$ by bit complementation. Subadditivity for the tuple and subtraction of its conditional entropy give (13).

### Collision entropy

For $0<\rho\le e^{-1}$ we have

~~~math
       \mathsf H_2(V)\le\mathsf H_2(X)
                    +B^2\ln(1/\rho)d_2+s\ln(1+\rho).                 \tag{14}
~~~

To see this write $q(U)=\exp(-\mathsf H_2(U))$. Let
$P(\xi)=\prod_{i\in I}\cos^2(\pi\theta_i(\xi))$.
By Fourier inversion $q(X)=\mathbb E_\xi P$ and $q(X+X')=\mathbb E_\xi P^2$. Delete sites of $V$ independently with probability $\rho$ to obtain $V_J$ on the retained mask $J$. Since deletion of a bit at most doubles the collision probability,

~~~math
    (1+\rho)^s q(V)\ge\mathbb E_J q(V_J)
         =\mathbb E_\xi\prod_{i\in I}
            \left(1-(1-\rho)\sin^2(\pi b_i\theta_i(\xi))\right).
~~~

For $0\le z\le1$, $1-(1-\rho)z\ge\rho^z$ by concavity of the logarithm. Using $|\sin(bu)|\le b|\sin u|$ and $1-u\le e^{-u}$ for $0\le u\le1$, each factor is therefore at least $(\cos^2(\pi\theta_i(\xi)))^C$, where $C=1+B^2\ln(1/\rho)$. Here $C\ge2$, so Jensen under the frequency law with density $P/\mathbb E P$ gives

~~~math
        \mathbb E P^C\ge q(X)
             \left(\frac{\mathbb E P^2}{\mathbb E P}\right)^{C-1}
           =q(X)e^{-(C-1)d_2}.
~~~

Taking logs proves (14).

For (12) first take $\epsilon$ small in (3), then fix $B$ accordingly. In (14) take $\rho$ small enough that $s\ln(1+\rho)$ is below the desired tolerance. All coefficients of the $d_j$ are now fixed. This proves the converse for each entropy and completes (12).

The remaining estimate in each test is the sublinear gain from one extra independent ordinary sum on the same mask. The coefficient cap alone bounds the doubled entropy by $M+o(M)$ and does not supply that gain estimate. Even a sharp threshold here concerns the scale $M=aN=o(N)$. An absolute positive exponent in $N$ would require another argument.
