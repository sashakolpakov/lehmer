# The hidden sign at one fifth noise and twice the crossing

Hide one sign of a uniformly chosen valid signing and report the others with independent errors. Failure of uniform growth would force a sharp change in how well the missing sign can be predicted. At one list length the limiting error jumps from zero to one half. At shorter lengths the subset counts identify which slots undergo this change.

## A finite test with integer counts

Let $p$ be an odd $n$-bit prime, $x$ of order at least $n$, and $g_i=(x^i,1)$ in $\mathbb F_p\times\mathbb Z$ for $0\le i<n$. Write $q$ for the first positive $h$ at which the probability that disjoint uniform $h$-sets of positions have equal sums of powers is at least $(2h)!/(2h)^{2h}$. Assume this crossing exists. Take $1<\lambda\le2$ and $k=2\lfloor\lambda q\rfloor$.

For ordered lists $w$ of $k$ positions with repetitions allowed put

~~~math
   \mathcal C_w=\{z\in\{-1,1\}^k:\sum_j z_j g_{w_j}=0\},\qquad
   B=|\mathcal C_w|,\qquad \Pr(W=w)=\frac{B^2}{\sum_v|\mathcal C_v|^2}.
~~~

Take any member of $\mathcal C_w$ and let $A_i$ count subsets of its signed slots summing to $g_i$. This count is independent of the member by the [sign-reversal identity](a-fixed-list-and-the-subsets-that-represent-a-single-power.md#extracting-a-single-coefficient). Separately choose a **uniform** member $X$ given $w$. Hide slot $j$ and flip each other reported sign independently with probability $0<t<1/2$. Write $e_j(w,t)$ for the minimum error probability in predicting $X_j$ given $w,j$ and the reports.

For $t=1/5$ the comparison uses only integers. For a report $y$ on the other $k-1$ slots set

~~~math
     C_\pm(y)=\sum_{\substack{z\in\mathcal C_w\\z_j=\pm1}}
                         4^{\#\{l\ne j:z_l=y_l\}},\qquad
     e_j(w,1/5)=\frac{\sum_y\min(C_+(y),C_-(y))}
                             {B\,5^{k-1}} .
~~~

Indeed the summands divided by $5^{k-1}$ are the likelihoods of the report. At $t=1/6$ replace the pair $(4,5)$ by $(5,6)$.

**Theorem.** If uniform exponential growth fails, there are inputs with $q\to\infty$ and $q/n\to0$ such that, at $k=4q$, for every fixed $0<t<1/2$ away from $`t_*`$,

~~~math
    \boxed{\displaystyle
     \mathbb E_{W,j} e_j(W,t)\longrightarrow
       \begin{cases}
           0 & t\lt t_*,
           \\ 1/2 & t>t_* ,
       \end{cases}
       \qquad -t_*\ln t_*-(1-t_*)\ln(1-t_*)=1/2 .}                   \tag{1}
~~~

Here $j$ is uniform on the slots and $`t_*`$ is the root in $(0,1/2)$, approximately $0.19971$. Below it, for any fixed $\epsilon>0$, with probability tending to one over lists there is one collection of predictors, each ignoring its own slot, which makes at most $\epsilon k$ mistakes except with probability $e^{-\Omega_\epsilon(k)}$ over the independent flips, **for every valid input signing**. The constant may depend on $t$.

In particular **any fixed advantage over guessing at one fifth noise** in the integer test, uniformly for sufficiently large $q$ with $q/n$ sufficiently small, would prove the gap. So would a fixed lower bound on error at one sixth noise in that range. Both estimates are open. The two probabilities straddle the transition since $h(1/6)<1/2<h(1/5)$ for $h(t)=-t\ln t-(1-t)\ln(1-t)$. For instance the second strict inequality is $5^{10}>4^8 e^5$, which follows from $e<2.719$ by the exponential series.

For every fixed $1<\lambda\le2$ and $0<t<1/2$ with $`t\ne t_*`$ the more precise assertion is

~~~math
 \boxed{\displaystyle
     \mathbb E_{W,j}\left|2e_j(W,t)-
          {\bf1}_{t>t_*}{\bf1}_{4A_{W_j}>3B}\right|\longrightarrow0.} \tag{2}
~~~

Thus the count used in (2) is evaluated at a position actually visited. This changes its two possible limiting ratios from zero and one at a uniform position to **one half and one** at a uniform slot.

## How a visit changes the counts

Work on the [fixed-list sequence](a-fixed-list-and-the-subsets-that-represent-a-single-power.md#extracting-a-single-coefficient) at units of log measure $H\to0$ with $M=nH\sim2q$ and $L=k/M\to\lambda$. We use the two copies of the phases from that proof, including the law $\nu$, cosines $c_{li}$, alignment indicators $I_{li}$, $J_i=I_{1i}+I_{2i}$ and offsets $D$ with $b=H|D|\to\infty$.

For two independent uniform members of $\mathcal C_W$ given $W$, color a slot $+$ for agreement and $-$ for disagreement. For a position $i$ put

~~~math
       Y_{i,\pm}=b^{-1}\#\{j:W_j\in i+D,\ \text{color at }j=\pm\},
            \qquad X_i^0=Y_{i,+}+Y_{i,-}.
~~~

Use cyclic translates of positions. Let $U_i$ be $X_i^0$ rounded to the nearest of $0,1,2$ with a fixed tie rule. Call a slot double if $U_{W_j}=2$ and write $T=T(W)$ for all double slots and $S$ for the rest. Put $`\alpha=n^{-1}\#\{i:2A_i>B\}`$. Then

~~~math
    \mathbb E|T|/M=2\mathbb E\alpha+o(1),\qquad
    \mathbb E_{W,j}\left|\frac{A_{W_j}}B-
                \frac{1+{\bf1}_{j\in T}}2\right|=o(1).                \tag{3}
~~~

With a uniform slot $j$ and $i=W_j$, any fixed polynomial of the two local counts has its expectation, restricted to color $+$ at $j$, given by

~~~math
 \mathbb E\big[{\bf1}_{j\text{ has color }+} f(Y_{i,+},Y_{i,-})\big]
    =L^{-1}\mathbb E_{\nu,u} I_{1u}f(I_{1u},I_{2u})+o(1),             \tag{4}
~~~

where $u$ is an independent uniform position. For color $-$ use $I_{2u}$ in front of $f$. Indeed in the [marked-slot formula (8)](a-fixed-list-and-the-subsets-that-represent-a-single-power.md#marking-visits-without-changing-the-length) fix one slot to be at $u$ with the specified color. This inserts $c_{1u}/F$ or $c_{2u}/F$ summed over $u$, where $F=\sum_i(c_{1i}+c_{2i})$. Use $k-1$ remaining slots and the corresponding colors in the local marks. The fixed slot cannot belong to its own translate as $0\notin D$. The same small-$`F`$ bound absorbs the extra denominator. On the remaining range $F/n\to\lambda$, the local averages approach their respective indicators in mean, and the [cancellation rule (5)](a-fixed-list-and-the-subsets-that-represent-a-single-power.md#two-sets-of-aligned-phases) replaces $c_{lu}$ by $I_{lu}$ after averaging. This proves (4).

Thus at the visited position both local counts approach bits, their sum approaches one or two, and the local count of the slot's own color approaches one in probability. These statements follow by testing squared polynomials vanishing at the indicated values. At uniform positions the [unmarked moment formula (7) and rounding argument](a-fixed-list-and-the-subsets-that-represent-a-single-power.md#recovering-a-division-of-the-positions-from-the-counts) give $\mathbb E\alpha=\mathbb E_{\nu,u}I_{1u}I_{2u}+o(1)$. Adding both colors in (4) weights the double case by $2/L$, proving the first assertion of (3).

For the second assertion put $R=A_{W_j}/B$. In the uncolored version of (4), weighting by $R$ inserts the extra factor $c_{1u}c_{2u}$. Weighting by $R^2$ inserts $\cos(2y_{1u})$, where $y_{1u}$ is the phase of $c_{1u}$, giving an upper bound on nonnegative tests because the full sum includes lists with $B=0$. These are the same target insertions as in the fixed-list proof. For polynomial tests of $X_i^0$ the respective factors after averaging, including the anchor but omitting $1/L$, are

~~~math
 \begin{array}{c|c}
       \text{weight}&\text{factor}\\ \hline
      1 & J_u
      \\ R & I_{1u}I_{2u}+J_u/2
      \\ R^2 & I_{1u}+I_{1u}I_{2u}.
 \end{array}                                                         \tag{5}
~~~

Indeed multiply the extra factor by $c_{1u}+c_{2u}$. A squared cosine contributes $(1+I_{lu})/2$ by the double-angle identity, and each positive harmonic contributes $I_{lu}$ by the cancellation rule.

The last row bounds $\mathbb E R^2$. Use all three rows with $f(z)=z^2(z-1)^2/4$ to get $\mathbb E f(X_i^0)(R-1)^2=o(1)$, since all three factors agree on doubles. On every visited slot $R\ge1/2$ by flipping the negative sign there in each valid signing having that sign negative. Use the first two rows with $f(z)=z^2(z-2)^2$ to get $\mathbb E f(X_i^0)(R-1/2)=o(1)$. The first polynomial is bounded below for $X_i^0\ge3/2$, the second on $[1/2,3/2]$. The remaining case has probability tending to zero by (4). This proves (3).

## Where the sign entropy lies

Write $\mathsf H$ for entropy in nats. The [log-count identity (1)](the-zero-count-and-the-fraction-of-represented-powers-on-the-same-list.md#one-numerical-prediction) and (3) give the first formula below. We claim both

~~~math
      \mathsf H(X\mid W)=(\ln2-1/2)\mathbb E|T|+o(k),\qquad
      \mathsf H(X_S\mid W)=o(k).                                     \tag{6}
~~~

To see the second, give an independent valid signing conditional on $W$ as side information. It leaves the conditional entropy of $X_S$ unchanged. Reveal also $X$ on a uniform sample of $\lfloor\delta k\rfloor$ slots for fixed $\delta>0$. We can then estimate $Y_{i,+}$ for $i=W_j$ by taking the count of sampled agreements on the translate and dividing by $b$ times the sampling fraction. Its mean square error is $O(\mathbb E X_i^0/(\delta b))=o(1)$ by hypergeometric variance and (4). At a uniform slot in the sense of unconditioned averaging, (4) shows that the probability of belonging to $S$ and having its color predicted incorrectly by thresholding the estimate at $1/2$ tends to zero. Knowing the other signing recovers the corresponding sign. By subadditivity and concavity of binary entropy, specifying the errors on $S$ costs $o(k)$ in entropy, with the error indicators set to zero on $T$. Add the revealed cost of at most $\delta k\ln2$ and send $\delta$ to zero. This gives (6).

## Conditional entropy under noise

Let $Y(t)$ report **all** signs with independent error probability $t$, and write $F(t)=\mathsf H(X\mid W,Y(t))$. We prove

~~~math
       F(t)=(h(t)-1/2)_+\,\mathbb E|T|+o(k).                         \tag{7}
~~~

For the lower bound, observations on $S$ give at most $\mathsf H(X_S\mid W)$ information. The entropy of the observations on $T$ is at most $\mathbb E|T|\ln2$ given the list, and their conditional entropy given the input is $\mathbb E|T|h(t)$. Apply (6).

At $\lambda=2$ the upper bound follows directly from the [arbitrary-input estimate (3)](recovering-signs-in-every-fiber-after-independent-errors.md#conditional-entropy-for-arbitrary-input-probabilities). In fact $\mathbb E|T|\sim k$ by (3) and the fraction theorem. Also

~~~math
     \mathsf H(W)=k\ln(2nL)-k-2\mathbb E\ln B+o(k)=k\ln n-o(k)
                       \qquad(\lambda=2),                            \tag{8}
~~~

by the [pair word count (2)](the-zero-count-and-the-fraction-of-represented-powers-on-the-same-list.md#entropy-after-conditioning-on-an-event-of-lists) and (6). Thus (2) of that arbitrary-input estimate holds with $m=n$ and $s=H$, taking the first coordinate of the reading. We may use the native sums since all these equalities lift.

Here is the upper bound for the full range of $\lambda$. Given $W$ take two extra independent uniform valid signings, independent of $X$ and the noise. Given $W,Y(t)$ draw $r$ independent samples of the conditional input law, independently of the extra pair. Record the full word $V$ of positions, the extra pair, the report and the $r$ samples. This word is exchangeable. If $V_2$ retains only the positions and extra pair, then

~~~math
     \mathsf H(V)\ge\mathsf H(V_2)+r F(t),\qquad
     \mathsf H(V_2)=k\ln(2nL)-k+o(k).
~~~

Use a common short prefix $A$ of $V$ and the conditional next-letter law $\pi$ as in the [rank argument (4)–(7)](recovering-signs-in-every-fiber-after-independent-errors.md#conditional-entropy-for-arbitrary-input-probabilities). Let $\mu$ be the position marginal. The rank charge applies both to the extra pair alone and to the $r$ sampled signs alone. Both sums vanish. For the pair mark projected letters at probability $a/n$, using a full representative of probability at least $a/(2^{r+1}n)$ in the probes. For the $r$ samples mark full letters at probability $a/n$ and let $d_i$ be the rank of the sampled sign vectors at position $i$. All prefix and block choices can be made simultaneously for fixed $r$ as in (3) of the pair entropy proof. The projected upper bound uses only an $O_r(|A|)$ extra cost for the full prefix.

For the extra pair the [equality argument (4)–(5)](the-zero-count-and-the-fraction-of-represented-powers-on-the-same-list.md#equality-forces-a-conditional-distribution) gives numbers $`s_i\in\{0,1,2\}`$, the counts of active pair directions, with

~~~math
     \mathbb E\sum_i|\mu(i)-s_i/(nL)|=o(1),\qquad
     \mathbb E\,n^{-1}\#\{i:s_i=2\}=\mathbb E\alpha+o(1).              \tag{9}
~~~

That argument uses only the tight pair entropy, exchangeability and prediction of the two local counts by the prefix. It remains valid with this larger prefix since the extra pair has the original law and the remaining letters are still conditionally exchangeable.

For each sampled sign its error bits relative to the report are independent Bernoulli bits of parameter $t$ given the positions, before exposing the prefix. The mean conditional divergences of the next error bit given its position and the prefix are $o(1)$ in the same successive limits. Indeed condition first on the entire position list. The other information in the prefix costs $O_r(|A|)$ bits, so subadditivity bounds the sum of divergences for all remaining errors of this sample by $O_r(|A|)$ in expectation. Drop the positions other than the next one by convexity and use exchangeability. This step needs no uniform position marginal.

At a marked position $d_i$ coordinates suffice to read the sampled sign vector, now using its full span. As in the [coordinate estimate (7)](recovering-signs-in-every-fiber-after-independent-errors.md#the-number-of-signs-one-needs-to-specify), send the extra pair and report for at most $3\ln2$ nats per slot, then the errors on the selected coordinates. Unmarked letters have vanishing entropy cost for fixed $r$ after the position is given. From (9) and the rank charge,

~~~math
 \begin{aligned}
    \mathsf H(V)&\le k\ln n+3k\ln2
        +\frac{M}{n}\mathbb E\sum_i d_i(s_i h(t)-1)+o_r(k)
      \\ &\le k\ln n+3k\ln2+
             r M(2h(t)-1)_+\mathbb E\alpha+o_r(k).
 \end{aligned}                                                       \tag{10}
~~~

Here $h(t)<1$, so only $s_i=2$ can give a positive term. Subtract the pair entropy, divide by $r$, take limits first at fixed $r$ and then let $r$ tend to infinity. Equations (3) and (10) give the upper bound in (7).

## From entropy to prediction

For fixed $w$ put $m_j(t)=\mathbb E[X_j\mid W=w,Y(t)_{-j}]$. Then $2e_j(w,t)=1-\mathbb E[|m_j(t)|\mid W=w]$. The error is nondecreasing in $t$ since additional independent flips give the noisier reports from the cleaner ones.

For a subset $R=R(W)$ let $F_R(t)$ be the entropy of $X_R$ given $W$ and the noisy reports on $R$ alone. Write $v_j(t)$ for the conditional mean using only the other reports in $R$. On $0<t<1/2$,

~~~math
    F_R'(t)=\mathbb E\sum_{j\in R}
       \left[h'(t)-2v_j(t)\mathop{\mathrm{atanh}}((1-2t)v_j(t))\right].
                                                                        \tag{11}
~~~

Indeed $F_R(t)=\mathsf H(X_R\mid W)+h(t)\mathbb E|R|-\mathsf H(Y(t)_R\mid W)$. Differentiate one noise probability at a time. The other reports stay fixed in law and the conditional probability of a positive report is $(1+(1-2t)v_j(t))/2$. This gives (11) by differentiating binary entropy.

Each summand is at least $h'(t)(1-|v_j(t)|)$ since $`2\mathop{\mathrm{atanh}}(1-2t)=h'(t)`$. Below $`t_*`$ apply (11) to all slots and integrate from $t$ to a larger fixed parameter still below $`t_*`$. By (7) the increase is $o(k)$, so monotonicity of the errors gives $\mathbb E\sum_j e_j(W,t)=o(k)$. At every fixed $t<1/2$ the same proof for $R=S$ uses $F_S\le\mathsf H(X_S\mid W)=o(k)$ by (6). Revealing the other reports only decreases the error, hence

~~~math
              \mathbb E\sum_{j\in S}e_j(W,t)=o(k).                    \tag{12}
~~~

For $`t>t_*`$ choose $`t_*<u<t`$. Apply (11) to all slots. By (7) the integral of the subtracted terms on $[u,t]$ is $(h(t)-h(u))\mathbb E|S|+o(k)$. The slots in $S$ alone account for this up to $o(k)$. Indeed (12) and monotonicity imply their absolute conditional means are close to one in total mean error $o(k)$ uniformly on that interval. The subtracted function is uniformly Lipschitz in the mean there and equals $h'$ at absolute mean one. Therefore

~~~math
    \int_u^t \mathbb E\sum_{j\in T} m_j(v)^2\,dv=o(k)
~~~

by $`z\mathop{\mathrm{atanh}}((1-2v)z)\ge(1-2t)z^2`$. Conditional mean squares are nonincreasing in noise by conditional Jensen and degradation. At $t$ the sum of expected squares is therefore $o(k)$, and Cauchy–Schwarz gives the same bound for the sum of expected absolute values. This proves (2) by (3) and (12). For $\lambda=2$ the fraction of double slots tends to one in mean, proving (1).

For the worst input assertion below $`t_*`$ at $\lambda=2$ use (8). Relative entropy from uniform independent positions is $o(k)$, so an event of uniform probability at most $e^{-ck}$ has probability $o(1)$ under the list law by the binary divergence bound. Apply the [simultaneous recovery theorem (1)](recovering-signs-in-every-fiber-after-independent-errors.md#a-bound-on-the-whole-sample) with its predictors before projection, restricting the zero fiber to balanced inputs.
