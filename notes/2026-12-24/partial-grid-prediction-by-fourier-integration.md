# Partial grid prediction by Fourier integration

## A positive fraction of the cells

Let $\beta$ be a nontorsion algebraic unit with $H=\ln M(\beta)\to0$. Fix positive constants $\eta,\rho,\gamma,C$. Choose an arbitrary positive integer $q$, a set $F\subseteq\mathbb Z/q\mathbb Z$ with $`\sigma=|F|/q\ge\rho`$, and a complex number $u$ such that $a=u^q$ satisfies

~~~math
                 h=-\ln|a|\in[\eta H,H/\eta].
~~~

Write $\omega=\exp(2\pi\mathrm i/q)$. Suppose there is a complex additive map $f:\mathbb Z[\beta]\to\mathbb C^F$ such that

~~~math
 \frac Hq\sum_{j\ge0}
    \left\| f(\beta^j)-q^{-1/2}\big((u\omega^b)^j\big)_{b\in F}
                                \right\|^2\le C H^{2\gamma}.           \tag{1}
~~~

For example, it suffices that the cells $b\in F$ have conjugates

~~~math
       z_b=u\omega^b\exp(\Delta_b/q),\qquad |\Delta_b|\le C H^{1+\gamma}.
                                                                         \tag{2}
~~~

Take the corresponding embeddings divided by $\sqrt q$. In fact
$`|z_b^j-(u\omega^b)^j|\ll (j/q)H^{1+\gamma}\exp(-\eta H j/(2q))`$, proving (1) with an adjusted constant. The same hypotheses at $\beta^{-1}$ suffice by reversal. The missing cells can be arbitrary.

For a finite set $I$ of integer sites put
$`F_I(t)=\mathbb E_\chi\exp(t\sum_{j\in I}\Re\chi(\beta^j))`$ with $\chi$ a Haar character of the additive group $\mathbb Z[\beta]$. Let $`Z_I(z)`$ count words with entries $0,\pm1$ and $`\sum_{j\in I} e_j\beta^j=0`$, weighted by $z$ per nonzero site.

**Theorem.** For every fixed $`0<\lambda<1`$ there is $\delta>0$, depending only on $\lambda$ and the fixed constants above, with

~~~math
             \boxed{\ln Z_I(\lambda H/2)\le\ln F_I(\lambda H)
                                   \ll |I| H^{1+\delta}.}            \tag{3}
~~~

This extends the [scalar prediction argument](predicting-returns-on-nearly-complete-angular-grids.md) to positive density in (2). Instead of trying to isolate the contribution of a single residue, we use the whole partial Fourier transform. The loss in the exponent of a concentration bound will be a factor of at most $1/\min(\sigma,1/2)$.

## A Gaussian bound for partial Fourier measurements

Regard complex spaces as real Euclidean spaces with scalar product $`\Re(x^*y)`$. Write $`v_r=q^{-1/2}(\omega^{br})_{b\in F}`$ for $`0\le r<q`$. Given finite positive measures $`\mu_r`$ of finite support on $\mathbb C$ and $\tau>0$, put

~~~math
 A_r=\mu_r(\mathbb C),\qquad
 D_r=\sup_{z\in\mathbb C}\int
       \exp\left(-\frac{\sigma|x-z|^2}{2\tau^2}\right)d\mu_r(x).
~~~

Uniformly in $y\in\mathbb C^F$, with $\alpha=\min(\sigma,1/2)$,

~~~math
 \int\exp\left(-\frac{\|\sum_r v_r x_r-y\|^2}{2\tau^2}\right)
                \prod_r d\mu_r(x_r)
              \le\prod_r A_r^{1-\alpha}D_r^\alpha .                   \tag{4}
~~~

In particular a unit mass at zero costs exactly one on the right.

To prove this set $`B_r z=v_r^* z/\sqrt\sigma`$. These maps to the real plane satisfy $`B_rB_r^*=I`$ and $`\sum_r\sigma B_r^*B_r=I`$ by Fourier orthogonality. For standard real Gaussian vectors $G$ in $\mathbb C^F$ and $g$ in $\mathbb C$, we use the geometric Brascamp–Lieb inequality

~~~math
          \mathbb E\prod_r b_r(B_rG)^\sigma
                              \le\prod_r(\mathbb E b_r(g))^\sigma .
~~~

Here is a proof for bounded continuous nonnegative $`b_r`$. First add a positive constant. Smooth each function by $`P_s b(x)=\mathbb E b(e^{-s}x+\sqrt{1-e^{-2s}}g)`$ and let $`W_s`$ be the product on the left with these smoothed functions. For $s>0$, differentiation of the Gaussian kernel gives $`\partial_s P_s=(\Delta-x\cdot\nabla)P_s`$. The generator commutes with composition by $`B_r`$ since $`B_rB_r^*=I`$. Gaussian integration by parts gives

~~~math
 \frac d{ds}\mathbb E W_s
   =\mathbb E W_s\left(
       \sum_r\sigma\|p_r\|^2-
       \left\|\sum_r\sigma B_r^*p_r\right\|^2\right)\ge0,\qquad
               p_r=(\nabla\ln P_s b_r)(B_rG).
~~~

Indeed $`x\mapsto(\sqrt\sigma B_r x)_r`$ is an isometry, so its adjoint is contractive. Differentiation and integration by parts are justified on compact positive time intervals by the Gaussian kernel, boundedness and the positive lower bound. Take the limits at zero and infinity by dominated convergence and remove the added constant.

Now express the left side of (4) using the characteristic function of $G$ and take absolute values. With
$`\phi_r(z)=\int e^{\mathrm i\Re(\bar z x)}d\mu_r(x)`$ use the preceding inequality at
$`b_r(g)=|\phi_r(\sqrt\sigma g/\tau)|^{1/\sigma}`$.
The modulus of $`\phi_r`$ is at most $`A_r`$, and

~~~math
      \mathbb E|\phi_r(\sqrt\sigma g/\tau)|^2\le A_r D_r
~~~

by the Gaussian characteristic function on the difference of two inputs. For $1/\sigma\le2$ use the second moment bound, and for $1/\sigma>2$ use the supremum bound on the extra power. This proves (4).

## Predicting a packet from the past

Let $L=\ln(1/H)$, $1\ll R\le L$ and $B=\lceil R/H\rceil$. Partition the integer line into consecutive intervals of length $qB$, called packets, with uniform random offset modulo $qB$. Each packet starting at $i$ has $q$ blocks consisting of sites $i+r+qj$ for $`0\le j<B`$ in residue $`0\le r<q`$. Use the packets meeting $[0,n)$, and extend words by zero outside that interval.

Use $t=\lambda H$ and take the law on returning tables of nonnegative integer multiplicities $`m_j^\pm`$ with differences $`e_j=m_j^+-m_j^-`$ and counts $`k_j=m_j^++m_j^-`$. Its weights are $`\prod_j(t/2)^{k_j}/(m_j^+!m_j^-!)`$, restricted to $`\sum e_j\beta^j=0`$. Their sum is $`F_{[0,n)}(t)`$ by Fourier expansion. Put $`k=\sum k_j`$ and include the offsets in $\mathbb E$.

At packet start $i$ set

~~~math
       Y_i=-\sum_{j\lt i} e_j f(\beta^{j-i}),\qquad
       X_{i,r}=u^r\sum_{l=0}^{B-1} e_{i+r+ql}a^l .
~~~

The predictor $`Y_i`$ is known from earlier packets and equals $`\sum_{j\ge i}e_j f(\beta^{j-i})`$ since $\beta$ is a unit. For any deterministic vectors $`w_j`$ we have
$`\mathbb E\|\sum e_j w_j\|^2\le\sum\|w_j\|^2\mathbb E k_j`$ by [the characteristic function bound (4)](predicting-returns-on-nearly-complete-angular-grids.md#a-prediction-for-each-block), summed over coordinates. Thus

~~~math
 \mathbb E\sum_{\text{starts }i}\left\|Y_i-\sum_r v_r X_{i,r}\right\|^2
    \ll\frac{\mathbb E k}{R}(H^{2\gamma}+e^{-2hB})
    \ll\frac{\mathbb E k}{R}e^{-2a_0R},\qquad a_0=\min(1,\eta,\gamma).
                                                                         \tag{5}
~~~

Indeed the probability of any start is $1/(qB)$. For each fixed $j$ sum the squared coefficient errors over offsets $j-i\ge0$. Condition (1) and the geometric tail from $qB$ onwards give $O((q/H)(H^{2\gamma}+e^{-2hB}))$.

## Entropy of occupied blocks

Write $N$ for the number of occupied blocks, counting multiplicities of opposite signs before cancellation to determine occupancy. We claim

~~~math
       R\mathbb E N\ll \mathbb E k+(n/B+2q)e^{-cR}                     \tag{6}
~~~

for some $c>0$. Constants are uniform in $`0<\lambda<1`$.

Fix $\theta>0$ small with $`\theta/\eta<a_0/16`$. A block is early if it has an occurrence in its first $\lfloor\theta B\rfloor$ sites. In any given residue the offset of the partition into blocks is uniform modulo $B$, since the packet offset is uniform modulo $qB$. Hence the expected number of early blocks is at least $(\theta/2)\mathbb E N$. Indeed across the offsets each occupied site with preceding gap $d$ in its residue is first in its block for $\min(B,d)$ offsets, and early and first for $\min(\lfloor\theta B\rfloor,d)$ offsets, taking the first gap infinite.

Use four types of block.

* Empty.
* Dense, with more than $\zeta R$ occurrences.
* Early sparse, with at most $\zeta R$ occurrences and early.
* Remaining occupied sparse.

Here $\zeta>0$ is a sufficiently small constant. Write $`N_D,N_E`$ for the dense and early sparse counts. Then $`N_D\le k/(\zeta R)`$ and $`\mathbb E N_E\ge(\theta/2)\mathbb E N-\mathbb E N_D`$.

Fix a packet, its past and the vector of types. In (4) take $`\mu_r`$ to be the sum of the local factorial weights at their values $`X_{i,r}`$, over all configurations of the specified type in that block. Use $`\tau=e^{-a_0 R/2}`$. We have $`D_r\le A_r`$. In empty blocks $`A_r=1`$. In dense blocks $`A_r\le e^{tB}\le e^{2R}`$. In both sparse types $`A_r\le e^{b_\zeta R}`$ where $`b_\zeta\to0`$, by summing $(2R)^s/s!$ up to $\zeta R$ with the extra factor $(\zeta/2)^{s-\zeta R}\ge1$.

In early sparse blocks there is also a fixed $`c_1>0`$ independent of $\zeta$ such that

~~~math
                          D_r\le e^{(b_\zeta-c_1)R}.                  \tag{7}
~~~

Indeed, outside a disk of radius $`e^{-a_0 R/3}`$ about the specified center, the Gaussian factor is at most $`\exp(-\rho e^{a_0 R/3}/2)`$. To count inside the disk, distinguish one early occurrence. Given the remaining terms and its sign, its value up to sign is $u^r a^l$ with modulus at least $`e^{-a_0 R/8}`$ by the choice of $\theta$. Comparing log moduli in a disk of radius $`e^{-a_0 R/3}`$ permits at most $`1+O_\eta(e^{-a_0 R/6}/H)`$ choices for $l$, since the log spacing is $h$. Removing the distinguished occurrence costs at most its activity $t/2$ for each position and sign by the factorials. Counting all the choices for the other terms as above gives at most $`e^{b_\zeta R}t(1+O_\eta(e^{-a_0R/6}/H))`$. Since $R\le L$ this proves (7) for all large $R$.

For fixed offsets expand the table entropy chronologically by packets. Adding the expected log weight gives $`\ln F_{[0,n)}(t)\ge0`$. For each packet first encode the types conditional on the past. Their entropy is bounded by cross entropy with independent comparison probabilities $e^{-bR}$ for each of the three occupied types and the remaining probability for empty, with $b>0$ small. Summing gives at most
$bR\mathbb E N+O((n/B+2q)e^{-bR})$ after averaging.

Given the past and types, the conditional entropy plus expected log packet weight **minus** the conditional mean of $`\|Y_i-\sum_r v_r X_{i,r}\|^2/(2\tau^2)`$ is at most the log integral in (4), by comparison with the normalized penalized weights. The actual conditional law may have further constraints, which only decrease this upper bound. All entropies are finite by the factorial tails. The same integral bound applies to the countably supported dense measures by truncation and monotone convergence. Combining (4), (5) and (7) gives

~~~math
 0\le (b+b_\zeta)R\mathbb E N
      -\alpha c_1R\mathbb E N_E + 2R\mathbb E N_D
      +O\left((n/B+2q)e^{-bR}+e^{-a_0 R}\mathbb E k/R\right).
~~~

Taking $`b+b_\zeta<\min(\rho,1/2)c_1\theta/4`$ proves (6). In this comparison the cost of empty blocks is exponentially small even when the probability of occupancy is very low.

## Pressure

Write $`P(t)=\lim_{n\to\infty}n^{-1}\ln F_{[0,n)}(t)`$ and $x(z)=P(zH)/H$. Fix $`\lambda_*=(1+\lambda)/2`$. Uniformly on $`[\lambda,\lambda_*]`$ take $t=zH$ and $R=\min(L,1/(2x(z)))$. This tends to infinity by the [full pressure limit](../2026-12-19/the-full-limiting-pressure-for-arbitrary-contracting-conjugates.md) and satisfies $BP(t)\le1$ eventually. Keep each **block** independently with probability $1/2$, including blocks in the same packet. For the retained mask $I$, expansion and Jensen give

~~~math
 \ln F_{[0,n)}(t)-(\ln2)\mathbb E N
       \le\ln\mathbb E_I F_I(t)\le 3nP(t)/4 .
~~~

The upper bound follows by [single-site insertion](a-power-saving-below-the-transition-from-random-blocks.md#the-cost-of-omitting-a-random-half-of-the-blocks), giving $`\ln F_I(t)\le|I|P(t)`$, and $\ln((1+e^y)/2)\le3y/4$ for $0\le y\le1$, conditional on the offset.

Divide by $nH$ and pass to the limit at each fixed unit, so the term from $q$ in (6) disappears. At differentiability points of $x$, convexity gives $\mathbb E k/(nH)\to z x'(z)$. Thus

~~~math
       x(z)\ll (L^{-1}+x(z))z x'(z)+e^{-cR}.
~~~

Where $`R<L`$ the last term is uniformly $o(x(z))$. Else it is $H^c$. If $x(\lambda)$ exceeds a sufficiently large constant times $H^c$, absorb this error throughout $`[\lambda,\lambda_*]`$ by monotonicity. Divide by $x(z)$ and integrate in $dz/z$, using absolute continuity, to get

~~~math
   \ln(\lambda_*/\lambda)\ll
              L^{-1}\ln(x(\lambda_*)/x(\lambda))+x(\lambda_*).
~~~

Since $`x(\lambda_*)=o(1)`$, this proves $x(\lambda)\ll H^\delta$ for some fixed $\delta>0$. Insertion and $1+t\cos y\le e^{t\cos y}$ give (3). The proof allows a fixed positive fraction of occupied cells. It still requires the common progression in (1) and gives no uniform positive lower bound for $H$.
