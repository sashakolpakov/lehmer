# Sparse entropy from matching counts of large and near-one coefficients

## A test at two thresholds

Let $\alpha$ be a nontorsion algebraic unit of degree $D$ and log Mahler measure $H\to0$. Put $L=\ln(1/H)$. On a conjugation-invariant subset of the contracting roots of total log mass $`h_0=H\exp(-o(L))`$, take the [normalized projection column](../2026-12-19/a-grid-piece-from-a-large-fourth-moment.md#statement)

~~~math
      v=\Pi e_0/(1-e^{-2h_0}).
~~~

Thus $`v_0=1`$, $`\sum_{i\ge0}v_i^2=(1-e^{-2h_0})^{-1}`$, and $`v_i`$ is an additive reading of $\alpha^i$. Suppose that for some fixed $`0<\theta\le1`$,

~~~math
 \boxed{\begin{aligned}
      a&=\exp(-\sqrt L),\qquad E=\{i\ge1: |v_i|>a\},\qquad
                            \ln |E|=\theta L+o(L),
      \\ &\ln\#\{i\ge1:v_i\ge 1-\exp(-L/\ln L)\}=\theta L+o(L).
 \end{aligned}}                                                        \tag{1}
~~~

Take integer sites $[0,n)$ and a size $r$ with

~~~math
      D\le nH,\qquad d=\ln(nH/r),\qquad d/L\to b\in(0,1/2].
~~~

**Theorem.** For any law on the $r$-subsets $A$, with $`Z=\sum_{i\in A}\alpha^i`$ and $\mathcal D=\ln\binom{n}{r}-\mathsf H(A)$, we have

~~~math
 \boxed{\displaystyle
    \mathsf H(A\mid Z)\le
      \frac1b\mathcal D+o(rL).}         \tag{2}
~~~

The error is uniform over the source. With $`c_y`$ for the sizes of all classes of $r$-subsets with sum $y$, this implies

~~~math
           \ln\left(\binom{n}{r}^{-1}\sum_y c_y^{1+b}\right)=o(rL).
~~~

Indeed take the source with probability proportional to $`c_y^b`$ per set at sum $y$ and use the identity $b\mathsf H(A\mid Z)-\mathcal D$ for the logarithm. When the two logs in (1), with one added inside each logarithm, are $o(L)$, the [single endpoint argument](charging-one-endpoint-in-sparse-entropy-recovery.md#an-estimate-from-the-large-coefficients) gives the same moment bound for all $`0<b\le1`$. Its proof also permits the square sum bound $H^{-1}\exp(o(L))$ here, by absorbing the subexponential factor in the comparison probabilities in (3) and (6) there.

For $`0<\theta<1`$ the number of possible starts for an occurrence has to be estimated more precisely than in the [full-length box argument](separating-the-entropy-costs-of-starts-and-offsets.md). We use two measurements. One has a bounded nonlinear response to a prediction error and locates most starts using $\theta L+o(L)$ nats per occurrence. The other uses the earlier vector measurements only to improve the description of missed starts.

## A box of the actual size

Write $`\ell=\ln(1/h_0)\sim L`$. Let $F$ be the squared distance to one of the normalized Blaschke product on the chosen roots and take $`d\nu=F\,dx/\int F`$ on the circle in turns. The [Fourier identity](../2026-12-19/a-grid-piece-from-a-large-fourth-moment.md#from-the-projection-to-additive-energy) gives

~~~math
       \widehat\nu(i)=\tfrac12(1+e^{h_0})v_i\quad(i\ge1),\qquad
                     \int F=2(1-e^{-h_0}).
~~~

For $`X(t)=\{j\in\mathbb Z:\|e^{2\pi\mathrm i j x}-1\|_{L^2(\nu)}\le t\}`$ and $R=L/\ln L$, (1) gives

~~~math
            \ln|X(t)|=\theta L+o(L)
                   \qquad (e^{-R/3}\le t\le e^{-R/4}).
~~~

Indeed the squared norm equals $2(1-\widehat\nu(j))$. Since $X(t)+X(t)\subseteq X(2t)$, one of the $\gg R$ successive doublings has log ratio $O(\ln L)$. Apply the [progression argument using Sanders's theorem](a-large-progression-of-angular-shifts-from-additive-energy.md#many-simultaneous-approximate-periods) there. We get a proper box $\mathcal B$ of nonnegative offsets of size $B=\exp(\theta L+o(L))$ with $O((\ln L)^6)$ generators. Every offset is in $X(8t)$. In particular

~~~math
                 |v_{i+p}-v_i|\le a\quad(i\ge0,\ p\in\mathcal B)      \tag{3}
~~~

for large $L$, by the same Fourier identity and Cauchy–Schwarz, treating $i=0$ with the $`O(h_0)`$ normalizing error.

Use the [multiples and grid construction](a-large-progression-of-angular-shifts-from-additive-energy.md#from-multiples-to-narrow-arcs) with $S=\ell^{3/5}$, using $\nu$ itself as the probability in that proof. Its input norm bound holds since $`8t<e^{-6S}`$. The simultaneous set in (4) there has $\nu$-measure $1-o(1)$. Thus the retained grid arcs $I$ have $`\int_I F=(2-o(1))h_0`$ because the loss from the discarded cells is $`o(h_0)`$. The selected roots have mass $`(1-o(1))h_0`$. Indeed the squared distance from one of the far product integrates to $`o(h_0)`$ on $I$, so the triangle inequality in $L^2(I)$ gives the lower bound $`(2-o(1))h_0`$ on the corresponding integral for the near product. The latter is at most twice the selected mass.

The [additional deletions for the shift operators](a-power-saving-from-several-angular-shifts.md#controlling-linear-combinations-of-the-shifts) retain mass $`h\sim h_0`$. Use $`h_0,\ell`$ as the log measure and its log reciprocal throughout the geometry and selection through (10) of that note. The box size hypotheses hold with any fixed $`0<c<\theta`$. We do not use the subsequent comparison of pressures. Use the distinguished shift $m$, the vectors $`U_i`$ and the projection $`V_i=P U_i`$ of the [small-ball argument](separating-the-entropy-costs-of-starts-and-offsets.md#a-vector-reading-with-small-balls). Its estimates through the first line of (4) continue to apply, with $`h_0`$ in place of $H$. In particular

~~~math
     \max_{p\in\mathcal B}\|V_p-U_p\|\le e^{-2\ell},\qquad
              \sum_{i\ge0}\max_{p\in\mathcal B}\|V_{i+p}\|^2
                                   \le H^{-1}\exp(o(L)).
~~~

We need the sharper second line

~~~math
      \sup_y\#\{p\in\mathcal B:\|V_p-y\|\le z\}
                        \ll 1+z|E|\qquad(e^{-L}\le z\le1).           \tag{4}
~~~

First $`f_i=\langle U_i,U_0/2\rangle`$ agrees uniformly with $`v_i`$ up to $o(1)$ for nonnegative indices. In the [integral and derivative calculation](recovering-sparse-subsets-from-many-angular-shifts.md#one-reading-which-detects-a-whole-box), bound the squared value at a sample point by its integral over the containing unit interval plus the integral of the absolute derivative of the square. Sum over all intervals and residues. Cauchy–Schwarz and the grid operator bound $`\|T\|=o(1)`$ give

~~~math
             \sum_{i\ge0}f_i^2\le (1+o(1))/(2h)
                       =(1+o(1))/(2h_0).
~~~

The sequence $f$ belongs to the original projection space, since it is a linear combination of the selected geometric sequences. As $`f_0=1`$, $f-v$ is orthogonal to $v$, giving $`\|f-v\|_2=o(h_0^{-1/2})`$. The left shift preserves this space and is a contraction. Evaluation at the initial index has norm $`\sqrt{1-e^{-2h_0}}`$ there. This proves the uniform assertion.

Now repeat the integer sumset argument of the cited small-ball proof. For $z\le1/8$ subtract the first offset $`p_0`$ in any nonempty ball from its offsets to obtain a set $J$ containing zero. For $k=\lfloor1/(8z)\rfloor$ every $q\in kJ$ satisfies $`\|U_{p_0+q}-U_{p_0}\|\le4kz\le1/2`$. Since $`U_{p_0}=U_0+o(1)`$ and $`\|U_0\|=\sqrt2`$, this implies $`p_0+q\in E\cup\{0\}`$ by the uniform estimate for $f$. Thus $`1+k(|J|-1)\le |kJ|\le1+|E|`$. Larger radii use $`\mathcal B\subseteq E\cup\{0\}`$.

## Removing large sums of squared weak coefficients

Independently give each occurrence $i$ a uniform offset $p\in\mathcal B$ and start $j=i-p$. Use $N$ consecutive starts as in the [random start construction](recovering-sparse-subsets-from-many-angular-shifts.md#giving-each-occurrence-a-random-start), beginning at $-\max\mathcal B$. Thus $m\mid N$ and $n\le N\le n\exp(o(L))$ since $D\le nH$ and $h=H\exp(-o(L))$. The unordered table $W$ of pairs $(j,p)$ has distinct entries. Under a reference law let every pair have independent Poisson count of mean $t/B$, $t=r/N$. Then

~~~math
    \mathsf H(W\mid Z)=\mathsf H(A\mid Z)+r\ln B,\qquad
          \mathcal D(W)=\mathcal D+o(rL),                              \tag{5}
~~~

where $\mathcal D(W)$ denotes relative entropy against this reference. Indeed each actual table has reference mass $e^{-r}(t/B)^r$.

Set

~~~math
        W_j=\sum_{(k,p)\in W:\ k>j,\ k-j\notin E} v_{k+p-j}^2.
~~~

Each weak coefficient here has magnitude at most $2a$ by (3). Erase all pairs at starts where $`W_j\ge a`$, giving an erased table $M$ and a remaining table $W'$. Let $`u=|M|`$. Then

~~~math
       \mathsf H(M)\le (L+\ln B)\mathbb E u+o(rL),
       \qquad
       \mathcal D(W')\le\mathcal D-d\,\mathbb E u+o(rL).                \tag{6}
~~~

For the first inequality use the [sampling proof for the second marks](charging-one-endpoint-in-sparse-entropy-recovery.md#disclosing-the-marks). Sample the pairs independently with probability $\eta=L^{-2}$ and scale the resulting $`W_j`$ by $1/\eta$. The sample has entropy $O(r/L)$ by the sum of marginal entropies, since $\ln(NB/r)=O(L)$. The sum of all $`W_j`$ is at most $`O(r/h_0)`$, so the expected number of starts with estimate at least $a/2$ is $`O(r/(ah_0))`$. At an erased start the chance of missing this threshold is at most $2\exp(-c\eta/a)$ by Bernstein's inequality. Specify the erased pairs at the listed starts by comparison to independent bits of mean $`ah_0/B`$ and the expected $o(r)$ missed pairs separately at cost $o(rL)$. This proves the first inequality.

For the second inequality compare the two table entropies to the same Poisson reference, using reference mass $e^{-r}(t/B)^{r-u}$ at each possible remaining table. Since $W'$ is determined by $W$, the difference $\mathsf H(W)-\mathsf H(W')$ is at most $\mathsf H(M)$. Now $\ln(1/t)=L+d+o(L)$ gives (6).

## The two costs on the remaining table

Write $K$ for the remaining start counts and $Z'$ for the remaining sum. Randomly order offsets within each remaining start to obtain $W''$. Against the reference of independent Poisson counts of mean $t$ with independent ordered uniform offsets, write $`\mathcal D_K`$ for the count deficit and $`\mathcal D_p`$ for the mean conditional offset deficit given the counts. As ordering uses the same conditional law under both distributions,

~~~math
                   \mathcal D_K+\mathcal D_p=\mathcal D(W').           \tag{7}
~~~

Apply the [moving covariance selection](a-power-saving-from-several-angular-shifts.md#processing-the-starts) in decreasing order. Let $`D_j`$ indicate failure at a first occurrence and put $`U=\sum_j(K_j-\mathbf1_{\{K_j>0,D_j=0\}})`$. The [count and list bounds (7)](separating-the-entropy-costs-of-starts-and-offsets.md#two-parts-of-the-relative-entropy) give

~~~math
  \sum_jD_j\le rH^{-1}\exp(o(L)),\qquad
     d\,\mathbb E U\le\mathcal D_K+o(rL),\qquad
     \mathsf H(W''\mid K,Z')\le(\ln B)\mathbb E U+O(r).                \tag{8}
~~~

They use only that there are at most $r$ occurrences, $\ln(1/t)=L+d+o(L)$ and $h=H\exp(-o(L))$.

When $\theta>1-b$, use also the [graded scores (8)–(11)](separating-the-entropy-costs-of-starts-and-offsets.md#graded-scores) on $W''$. They give observations $`O_1`$, scores $`S_j`$ known from $`Z',O_1`$, and quantities $`\sigma_j`$ determined by the later counts with

~~~math
 \begin{aligned}
  I(W'';O_1\mid Z')&=o(rL),
  \\ \mathbb E\sum_j\big(\min(1,\|S_j\|^2)+\sigma_j^2\big)
                  &\le rH^{-1}\exp(o(L)).
 \end{aligned}                                                       \tag{9}
~~~

At each occupied start with $`D_j=0`$ put $`z_j=\min\{d/2,\ln^+(1/\|S_j\|),\ln^+(1/\sigma_j)\}`$, and put $`z_j=0`$ elsewhere. Then

~~~math
                    \mathbb E\sum_j z_j\le\mathcal D_p+o(rL).         \tag{10}
~~~

Indeed the proof uses (4) here, giving the same upper probability $\exp(o(L)-x)$ for a ball of radius $e^{-x}$ for $`0<x\le d/2`$, since $`\ln |E|=\ln B+o(L)`$ and $\ln B>d/2$ eventually in this case. When $\theta\le1-b$ take $`O_1`$ empty and $`z_j=0`$ everywhere, omitting (9) and (10). All sample and probe bounds use $\mathsf H(W'')=O(rL)$ and at most $r$ pairs. We use $\ln^+(1/0)=\infty$.

## A measurement at the smaller scale

Use fresh randomness independent of $`O_1`$ conditional on $W''$. Disclose an independent sample of the remaining pairs with probability $\eta=L^{-2}$ per pair. Write $`R_0`$ for this sample. At start $j$, using $v$ on the shifted sum, write

~~~math
             v[\alpha^{-j} Z']=P_j+C_j+F_j^+ +F_j^- .
~~~

Here $`P_j`$ uses strictly earlier starts, $`C_j`$ this start, $`F_j^+`$ later starts $k$ with $k-j\in E$, and $`F_j^-`$ all other later starts. The notation $v[\cdot]$ means the additive functional. We have $`C_j\ge(1-o(1))K_j`$ by (3). Use the sample to estimate $`F_j^-`$ and the corresponding sum of squared weak coefficients $`W_j'`$ on $W'$, obtaining $`\widetilde F_j^-`$ and $`\widetilde W_j'`$ after scaling by $1/\eta$. Call $j$ active if $`\widetilde W_j'<2a`$.

Except for a random set of sites with expected size $o(r)$, all occupied starts are active and every active site satisfies

~~~math
                    |F_j^- -\widetilde F_j^-|\le a^{1/4}.            \tag{11}
~~~

In fact $`W_j'<a`$ at occupied starts by erasure. The [two-threshold estimates (5) and (7)](charging-one-endpoint-in-sparse-entropy-recovery.md#reading-the-remaining-subset-in-increasing-order) apply with weak coefficients at most $2a$, changing absolute constants. At any site with $`W_j'\ge4a`$ the chance of activity is at most $2\exp(-c\eta/a)$, and for $`W_j'<4a`$ the chance of violation of (11) is at most $2\exp(-c\eta/\sqrt a)$. Both are $\exp(-\omega(L))$ and $N/r=\exp(O(L))$.

Set $k=\lceil L\rceil$, $`V=B+|E|`$ and

~~~math
        g(x)=\mathrm{sgn}(x)\min(1,|8x|^k).
~~~

In increasing order form probes $`Y_j`$. On inactive sites take a fixed zero. On active sites, given $`R_0,Y_{<j}`$, choose $`c_j`$ with $`\mathbb E(g(P_j-c_j)\mid R_0,Y_{<j})=0`$. Such a choice exists by continuity and can use the first zero of this monotone function. Observe

~~~math
                 Y_j=g(P_j-c_j)+G_j
~~~

with independent centered Gaussian noises $`G_j`$ of variance $V$. Put $`J=I(W'';Y\mid R_0)\le\mathsf H(W'')\ll rL`$. Comparison of each pair of conditional Gaussian translates through their mixture as in [the scalar probe argument](recovering-sparse-subsets-from-many-angular-shifts.md#detecting-likely-starts-with-a-noisy-measurement-of-the-past) gives

~~~math
     \mathbb E\sum_{j\ \mathrm{active}} g(P_j-c_j)^2\ll VJ.             \tag{12}
~~~

Indeed the squared total variation distance of two such laws with means in $[-1,1]$ is at least a constant times their squared mean difference divided by $V\ge1$. Pinsker and the triangle inequality bound its average by a constant times the mutual information at this step. The centered choice of $`c_j`$ makes the average squared mean difference twice the conditional second moment.

These probes have small additional cost given the sum. Put

~~~math
                 T_j=v[\alpha^{-j}Z']-c_j-\widetilde F_j^- .
~~~

Compare the conditional probe law at an active site to the same Gaussian with mean $`g(T_j)`$, known given $`Z',R_0,Y_{<j}`$. Except at occupied sites, sites with a later start at a gap in $E$, and violations of (11), we have $`|T_j-(P_j-c_j)|\le a^{1/4}`$. For such a perturbation,

~~~math
       |g(x+h)-g(x)|^2\le o(1)g(x)^2+\exp(-\omega(L))
                                    \qquad(|h|\le a^{1/4}).          \tag{13}
~~~

For $`|x|\ge a^{1/8}`$ the relative change before clipping is at most $(1+a^{1/8})^k-1=o(1)$, and clipping only helps. Otherwise both values are bounded by $(16a^{1/8})^k$. Use the trivial squared bound four on the exceptional sites, of expected number at most $`r(1+|E|)+o(r)`$. This costs $O(r)$ after division by $V$ and $\ln V=\theta L+o(L)$. Divide by $2V$ for the relative entropy of the two Gaussians, sum in causal order, and use (12). We obtain

~~~math
                  I(W'';Y\mid Z',R_0)\le o(1)J+O(r)=o(rL).
~~~

Write $`O_2=(R_0,Y)`$. The sample costs $O(r/L)$. Since $`O_1,O_2`$ use independent randomness given $W''$ and $Z'$ is determined by $W''$, their joint conditional information given $Z'$ is at most the sum of the two individual costs.

## How many occupied starts can be missed

List a site if it is active and $`T_j>1/2`$, or if it has a later occupied start at a gap in $E$. When the counts are read in decreasing order this test is known from $`Z',O_2`$ and the counts already read. The expected list size is at most $r\exp(\theta L+o(L))$. Indeed the exceptional sites of (13) already meet the bound, and otherwise $`T_j>1/2`$ implies $`|P_j-c_j|>1/8`$, so (12) applies.

Let $`M_0`$ be the number of occupied starts absent from this list. We claim

~~~math
            (1+b-\theta)L\,\mathbb E M_0+\mathbb E\sum_j z_j
                        \le \mathcal D_K+\mathcal D_p+o(rL).          \tag{14}
~~~

By (11) and $`C_j\ge(1-o(1))K_j`$, each such start apart from $o(r)$ in expectation is active with $`|P_j-c_j|>1/8`$. The set of sites satisfying this last test is predictable before reading a start in increasing order, given $`R_0`$, the independent noises and the actual earlier ordered offsets. Its expected size is at most $O(VrL)$ by (12).

Take as reference the actual marginal law of $`R_0`$ independent of a fresh Poisson table with ordered uniform offsets, with the same independent Gaussian noises. Include the independent noises and prediction seeds for the vector scores as well. Keep the functions for the centers fixed, defined arbitrarily off the original support. The relative entropy cost is at most $`\mathcal D_K+\mathcal D_p+\mathsf H(R_0)`$ by the chain rule. Under this reference each new count is independent Poisson of mean $t$.

We need to include the offset charge in the **same** forward comparison. When $\theta>1-b$, use the price $`q_j`$ on the last offset from the [proof of (11) for the graded scores](separating-the-entropy-costs-of-starts-and-offsets.md#a-weak-signal-costs-offset-entropy), taking zero at empty sites. To recall its dependence, write $`P_j^{(1)},C_j^{(1)}`$ for the vector contributions from earlier starts and the present start and $`\widehat P_j^{(1)}`$ for the vector predictor. The price is

~~~math
   q_j=\min\{d/2,\ln^+(1/\|P_j^{(1)}+C_j^{(1)}-\widehat P_j^{(1)}\|)\}
                            \qquad(K_j>0).
~~~

The vector predictor uses only earlier vector probes and independent seeds. The sample used to estimate the later vector contribution enters only the comparison between $`q_j`$ and $`z_j`$. In particular after the count and all but the last offset at this start have been read, $`q_j`$ tests the last offset against a known center. No later counts are needed. By (4), uniformly in the earlier data, the expectation of $`e^{q_j}`$ under a fresh uniform offset is at most $`e^{\lambda_H}`$ for some $`\lambda_H=o(L)`$. Under the true law $`\mathbb E\sum_j z_j\le\mathbb E\sum_j q_j+o(rL)`$ by the same conditional Chebyshev estimate used for (10). When $\theta\le1-b$ take both prices and $`\lambda_H`$ to be zero.

Write $`B_j`$ for the indicator of the predictable test of activity and $`|P_j-c_j|>1/8`$. Choose $\omega=(1+b-\theta)L-o(L)$ with $te^\omega VL\le1$. The reference expectation of

~~~math
         \exp\sum_j\left(\omega B_j K_j-te^\omega B_j
                           +q_j-\lambda_H\mathbf1_{\{K_j>0\}}\right)
~~~

is at most one. Indeed at a given step condition first on the count and average the compensated offset price, then use the Poisson moment for the count. Iterate in increasing order of starts. Under the true law the mean sum of the count compensations is $O(r)$ by (12) and the offset compensations cost $o(rL)$. The expected sum of $`B_j K_j`$ is at least $`\mathbb E M_0-o(r)`$. Relative entropy now gives (14).

## Combining the two measurements

Given $`Z',O_1,O_2`$, read counts in decreasing order. First use odds of positivity

~~~math
          c_H\max\{e^{-\theta L}\mathbf1_{\{j\ \mathrm{listed}\}},He^{-d}\}.
~~~

Choose $`0<c_H\le1`$ with $`\ln(1/c_H)=o(L)`$ making the expected sum of the odds at most $r$, possible by the list estimate and $NHe^{-d}=r\exp(o(L))$. At each occupied site use a geometric law of mean $e^{-\theta L}$ on the nonnegative integers for the excess above one. The normalizing terms cost $O(r)$ in expectation. The first occurrence at a listed start and each repeat cost $\theta L+o(L)$ apiece. At an unlisted start the first occurrence costs at most $L+d+o(L)$. By (8), (14) and the joint observation bound,

~~~math
 \begin{aligned}
   \mathsf H(W'\mid Z')-(r-\mathbb E u)\ln B
         &\le (1+b-\theta)L\,\mathbb E M_0+\theta L\,\mathbb E U+o(rL)
         \\ &\le (1+\theta/b)\mathcal D_K+\mathcal D_p+o(rL).
 \end{aligned}                                                        \tag{15}
~~~

When $\theta\le1-b$, this is at most $`(\mathcal D_K+\mathcal D_p)/b+o(rL)`$.

Now take $\theta>1-b$. We have another code, taking odds of positivity

~~~math
   c_H\max\left\{e^{-\theta L}\mathbf1_{\{j\ \mathrm{listed}\}},
     H\max\{e^{-d},D_j,\min(1,\|S_j\|^2),\min(1,\sigma_j^2)\}\right\}
~~~

with $`c_H`$ chosen as before using (8) and (9) as well. Keep the same geometric law for repeats. As in [the graded code (10)](separating-the-entropy-costs-of-starts-and-offsets.md#graded-scores), the cost at an unlisted occupied start is at most $`L+2z_j+o(L)`$ for the first occurrence. Thus by (8)–(10), (14) and the joint observation cost,

~~~math
 \begin{aligned}
    \mathsf H(W'\mid Z')-(r-\mathbb E u)\ln B
        &\le (1-\theta)L\,\mathbb E M_0+2\mathbb E\sum_j z_j
                      +\theta L\,\mathbb E U+o(rL)
        \\ &\le (\theta/b+q)\mathcal D_K+2\mathcal D_p+o(rL),
        \qquad q=\frac{1-\theta}{1+b-\theta}.
 \end{aligned}                                                        \tag{16}
~~~

Indeed apply (14) to $q$ times the joint price there, then apply (10) to the remaining $`(2-q)\mathbb E\sum_j z_j`$. Since $q\le(1-\theta)/b$ and $2\le 1/b$, this is again at most $`(\mathcal D_K+\mathcal D_p)/b+o(rL)`$.

Finally $\mathsf H(W\mid Z)\le\mathsf H(M)+\mathsf H(W'\mid Z')$ since $M,Z$ determine $Z'$. Using (5)–(7) gives

~~~math
   \mathsf H(A\mid Z)\le L\,\mathbb E u+
      (\mathcal D-d\,\mathbb E u)/b+o(rL).
~~~

This proves (2). It leaves open the case where the number of near-one visits has a smaller logarithmic growth rate than the number of coefficients above the first threshold.
