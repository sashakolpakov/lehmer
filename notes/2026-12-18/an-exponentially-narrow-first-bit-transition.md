# An exponentially narrow first-bit transition

Let $p$ be prime and $n=\lceil\log_2p\rceil$. Test $x\in\mathbb F_p^\times$ of order at least $n$ for which two distinct subsets of the first $\lceil\log_2 n\rceil$ powers have the same sum. Powers start at $x^0$. Sort the words of $k+1$ bits by their sum at $x$. At each sum form the two-by-two table $A$ of counts by first and last bit, with positive total $\ell$. Define
~~~math
             D_k=\frac{16}{2^{k+1}}\sum_A\frac{(\det A)^2}{\ell^3},
~~~
keeping the tables with every row and column total at least $\ell/16$. One may also keep all tables.

**Theorem.** Suppose that for one fixed integer $L\ge1024$, on a density-one set of primes, at every sufficiently large prime in the set and every tested multiplier,
~~~math
                 \max_{Ln\le k\le 2Ln}D_k\le\frac{13^L}{\sqrt n}.        \tag{1}
~~~
Then every nontorsion algebraic unit satisfies
~~~math
                    \ln M(\alpha)\ge\frac{\ln2}{500L}.                 \tag{2}
~~~
In particular the number of distinct subset sums of the first $n$ powers is at least $e^{\delta n}$ for some $\delta>0$ at every sufficiently large prime and **every** multiplier of order at least $n$. Conversely, this uniform growth implies (1) at all sufficiently large fixed $L$.

More generally, if uniform growth fails, then for each
~~~math
                     c<\frac{\pi^2}{2\mathrm e\ln2}=2.61908\ldots
~~~
and every sufficiently large fixed $L$, a positive proportion of primes have a tested multiplier with $\max_{Ln\le k\le2Ln}D_k>e^{cL}/\sqrt n$. The statements also hold for the decrease $J_k$ of the squared first-bit predictor defined below. The uniform upper bound (1) remains open.

The gain over the [earlier lower bound](a-square-root-window-for-the-first-bit-at-reducing-primes.md#forcing-a-large-individual-coefficient) of order $L^{-2}/\sqrt n$ comes from the variance of the information in a word before reduction. Erasing one group of residue classes at a time shows this variance per site is exponentially small in the reciprocal log measure.

## Variance after erasing one group

Fix a nontorsion algebraic unit $\alpha$ and put $H=\ln M(\alpha)$. For independent fair bits let
~~~math
 \begin{gathered}
     Y_m^\alpha=\sum_{j=0}^{m-1}B_j\alpha^j,\qquad
     Z_m=-\ln\mu_m(Y_m^\alpha),\qquad
     \mu_m=\mathop{\mathrm{law}}(Y_m^\alpha),
     \\ h=\lim_{m\to\infty}\frac{\mathsf H(Y_m^\alpha)}m,\qquad
     v=\lim_{m\to\infty}\frac{\mathop{\mathrm{Var}}Z_m}m .
 \end{gathered}
~~~
The [native word limit theorem](a-square-root-window-for-the-first-bit-at-reducing-primes.md#a-central-limit-theorem-for-the-native-word) gives existence and $0<h\le H$. For every integer $t\ge2$ put $A=\pi^2(t-1)e^{-2tH}$. We claim
~~~math
             0\le H-h\le\frac{2}{t(e^A-1)},\qquad
             0\le v\le\frac{4}{e^A-1}.                                 \tag{3}
~~~

Choose $q=te$ with $e=[\mathbb Q(\alpha):\mathbb Q(\alpha^q)]$. Indeed starting at $q_0=t$, iterate $q_{i+1}=t[\mathbb Q(\alpha):\mathbb Q(\alpha^{q_i})]$. Each term divides the next by nesting of the fields, and the terms are bounded by $t\deg\alpha$. For $\beta=\alpha^q$ the log measure is $tH$, by counting embeddings with multiplicity.

Take $m$ a multiple of $q$. For $0\le b<t$, put in $G_b$ the positions with residues $be,\ldots,be+e-1$ modulo $q$. Fix $G=G_b$. Conditioning on $B_G$ leaves the sum on the other $t-1$ groups up to translation. With
~~~math
          D(s)=\sum_{j\in\mathbb Z} e^{-j^2/(2s^2)},\qquad
          \sigma^2=(t-1)/2,
~~~
the collision probability of that remaining sum is at most
~~~math
                      \left(\frac{D(\sigma e^{-tH})}
                                       {D(\sigma)}\right)^{m/t}.        \tag{4}
~~~

Here the number of Hölder factors is **one less** than the ratio of the two log measures. To verify (4), integrate the product of squared cosines on the character torus of $\mathbb Z[\alpha]$ and use Hölder on the $t-1$ remaining groups. In each remaining $G_a$ the $e$ progressions give independent Haar characters of $\mathbb Z[\beta]$, since $\alpha^{ae+j}$ for $0\le j<e$ are linearly independent over $\mathbb Q(\beta)$. Each progression now has $m/q$ sites and exponent $2(t-1)$ on the absolute cosine. The [reflected Gaussian calculation](../../research/lehmer-mahler-measure/what-one-slow-binary-endpoint-costs-on-every-subset-of-its-sites.md#a-finite-bound-retaining-the-rank-in-each-arithmetic-progression) bounds its integral by $(D(\sigma/M(\beta))/D(\sigma))^{m/q}$ after dropping the rank gain. Multiplying within each group gives exponent $em/q=m/t$, unchanged after taking the geometric mean of the group bounds.

By Poisson summation,
~~~math
 \ln\frac{D(\sigma)}{D(\sigma e^{-tH})}
   \ge tH-\ln\left(1+2\sum_{j\ge1}e^{-Aj^2}\right)
   \ge tH-\frac{2}{e^A-1}.
~~~
Shannon entropy dominates negative log collision probability. Thus for every group
~~~math
               \mathsf H(Y_m^\alpha\mid B_G)
                         \ge mH-\frac{2m}{t(e^A-1)}.                    \tag{5}
~~~
Dropping the conditioning and passing to the limit gives the entropy bound in (3).

The [binary variance inequality](../2026-12-17/varentropy-and-support-size-for-sums-of-independent-binary-choices.md#variance-of-the-information) and independence before observation give
~~~math
 \begin{aligned}
     \mathop{\mathrm{Var}}Z_m
       &\le 2\sum_{j\lt m} I(B_j;Y_m^\alpha)
        \le 2\sum_{b=0}^{t-1}I(B_{G_b};Y_m^\alpha)
       \\ &\le 2t\big(\mathsf H(Y_m^\alpha)-mH\big)+\frac{4m}{e^A-1}.
 \end{aligned}
~~~
The second inequality follows by conditional entropy subadditivity in each group. Divide by $m$ and take the limit along multiples of $q$. Since $h\le H$, this proves (3).

For $0<H<1/2$ take $t=1+\lfloor1/(2H)\rfloor$. Then
~~~math
 A\ge\frac{\pi^2}{2\mathrm e H}(1-2H)e^{-2H}
   \ge\frac{\pi^2}{2\mathrm e H}-8,\qquad
 v\ll\exp\left(-\frac{\pi^2}{2\mathrm e H}\right)                       \tag{6}
~~~
as $H\downarrow0$, uniformly in degree and signature.

## The size of a coefficient in the transition

Return to prime reductions of this fixed unit. Write $Q=\ln p$, $Y_j=\sum_{i<j} B_i x^i$ and
~~~math
       i_j=\mathsf H(Y_j)-\mathsf H(Y_{j-1}),\qquad
       R_j=\mathbb E\big[\mathbb E(2B_0-1\mid Y_j)^2\big],
       \qquad J_k=R_k-R_{k+1}.
~~~
For either $C_k=D_k$ or $C_k=J_k$ one has
~~~math
                  i_j/64\le\sum_{k\ge j} C_k\le2i_j.                    \tag{7}
~~~
For $D_k$ this is the [retained table comparison](an-exact-tauberian-test-at-one-original-prime-and-one-multiplier.md#the-mass-and-its-location). For $J_k$ the tail is $R_j$, between $i_j$ and $2i_j$ by the [first-bit comparison](a-square-root-window-for-the-first-bit-at-reducing-primes.md#information-and-first-bit-predictors).

Take any $V>0$ with $v\le V$. Define
~~~math
            w=10\sqrt{V/h},\qquad
            j_\pm=\left\lfloor\frac{Q\pm w\sqrt Q}{h}\right\rfloor .
~~~
On a density-one set of primes at every reduction, the [transition theorem (10)](a-square-root-window-for-the-first-bit-at-reducing-primes.md#the-transition-of-the-first-bit) gives $i_{j_\pm}/h\to\Pr(\pm w+G<0)$ for $G\sim\mathcal N(0,v/h)$. Both offsets are continuity points even for $v=0$. The two limiting probabilities at $-w,+w$ are at least $1-e^{-50}$ and at most $e^{-50}$, respectively. By (7), for all sufficiently large such primes,
~~~math
        \sum_{j_-\le k\lt j_+} C_k\ge h/100,\qquad
        \max_{j_-\le k\lt j_+} C_k
                 \ge \frac{h^{5/2}}{3000\sqrt V\sqrt Q}.                \tag{8}
~~~
Indeed $j_+-j_-\le 3w\sqrt Q/h$ eventually. Here the unit and $V$ are fixed before taking the prime limit, however small $w$ is.

If
~~~math
                    \frac{\ln2}{2L}\lt h<\frac{\ln2}{L},\qquad H<\ln2,     \tag{9}
~~~
then this interval lies in $[Ln,2Ln]$ eventually. The second inequality on $H$ guarantees a collision at some fixed binary length by the embedding count. Its reductions therefore pass the short test at every sufficiently large prime where they exist. The [split-prime and order argument](a-square-root-window-for-the-first-bit-at-reducing-primes.md#forcing-a-large-individual-coefficient) supplies reductions of order at least $n$ on a positive proportion of primes, also after the density-zero exceptions.

## One explicit integer test

Suppose (1) holds and a unit violates (2). By [taking relative norms](the-fourth-moment-law-at-arbitrary-slow-prime-multipliers.md#choosing-the-log-measure-under-failure-of-uniform-growth) we obtain a nontorsion unit whose powers retain the degree and whose log measure $H_0$ is still below $(\ln2)/(500L)$. Its positive powers have log measures $jH_0$. Taking the first such power with log measure at least $0.501(\ln2)/L$ gives
~~~math
                 0.501\,\frac{\ln2}L\le H<0.503\,\frac{\ln2}L.
~~~
For $L\ge1024$, (6) gives $A>5.20L-8$ since $\pi^2/(4\mathrm e\cdot0.503\ln2)>2.60$. Now (3) gives $H-h\le4e^{-A}<0.001(\ln2)/L$, proving (9) and $h>1/(3L)$. Use $V=8e^{-A}$ in (8). Since $Q<n$, we obtain
~~~math
              \max_{Ln\le k\le2Ln} C_k
                 \ge \frac{10^{-7}e^{2.60L}}{L^{5/2}\sqrt n}
                 >\frac{13^L}{\sqrt n}.
~~~
Indeed $3^{-5/2}e^{-4}/(3000\sqrt8)>10^{-7}$, $\ln13<2.565$, and $0.035L-\tfrac52\ln L-7\ln10$ is positive at $1024$ and increasing thereafter. The positive proportion in (9) contradicts the density-one hypothesis. This proves (2) using either statistic. The [inverse estimate (4)](counting-slow-ordinary-multipliers-with-a-power-saving-at-every-prime.md#transferring-the-largest-probability) gives uniform growth, and its [consequence for individual coefficients](a-square-root-window-for-the-first-bit-at-reducing-primes.md#when-exponential-growth-holds) gives the converse.

Finally if uniform growth fails, that inverse estimate and the relative norm argument give log measures in every open interval of positive numbers. Choose $1/2<a<b<1$ with $\pi^2/(4\mathrm e b\ln2)>c$. At each sufficiently large fixed $L$ choose $a(\ln2)/L<H<b(\ln2)/L$. Estimates (3) and (6) imply (9). In (8) with $V=8e^{-A}$ the logarithm of the lower bound multiplied by $\sqrt n$ is at least
~~~math
                      \frac{\pi^2 L}{4\mathrm e b\ln2}-O(\ln L).
~~~
This proves the general assertion. For Salem sources the [scalar posterior estimate](the-full-salem-posterior-and-a-superexponential-entropy-bound.md#variance-and-the-prime-transition) gives an even narrower transition.
