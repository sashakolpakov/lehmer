# A singular law for neutral traces of spaced Salem relations

The [range obtained by conditional Shannon entropy](shannon-entropy-in-the-comparison-of-opposite-binary-words.md#a-larger-fraction-of-the-sample) reaches the point

~~~math
       \varphi=(1+\sqrt5)/2,\qquad r=\log_2\varphi.
~~~

At this sampling density we get an arithmetic restriction at a Salem number. Almost all cuts of a typical successful signing give pairs of traces of the unit-circle conjugates in an explicit small subset of the two-dimensional torus. The subset has arbitrarily small area. Violating this restriction at a fixed fraction of the cuts costs an exponential factor in the count of successful supports, even if the signs can be chosen after seeing the support.

The argument has two parts. First the block information estimate forces a local product law for **any** choice of the successful signs on a sufficiently large collection of masks, at every unit under the hypotheses below. Then a choice of the sample spacing gives a singular limiting distribution for the traces in the Salem case.

## The sampling convention

Take nontorsion algebraic units $\beta$ of degree $d$, with

~~~math
       H=\ln M(\beta)\to0,\qquad M=nH\to\infty,\qquad d\ln(6n)=o(M).
~~~

Let $0<r<1$ be fixed for now. Choose $k$ with $M/k\to r\ln2$. Use $k$-sets $K$ on the circle of the $n$ integer positions, with every gap greater than $h$, where $hk/n\le1-\delta$ for some fixed $\delta>0$. Write $L_k$ for the number of these sets. List the positions as $a_1<\cdots<a_k$ using their ordinary representatives. A mask $D\subseteq K$ is successful if there are digits $`e_j\in\{0,1,-1\}`$ nonzero exactly on $D$ such that

~~~math
                 \sum_{j=1}^k e_j=0,\qquad
                 \sum_{j=1}^k e_j\beta^{a_j}=0 .
~~~

Let $\mathcal H(r)=-r\ln r-(1-r)\ln(1-r)$. By a **full count** we mean a family of distinct pairs $(K,D)$ with $|D|=rk+o(k)$ uniformly, with at least

~~~math
                   L_k\exp(k\mathcal H(r)-o(k))                       \tag{1}
~~~

members. No signing multiplicity is included. The [spaced sample theorem](how-many-subsets-of-a-nearly-equally-spaced-sample-admit-equal-sums.md#the-two-generating-functions) and its [extension](shannon-entropy-in-the-comparison-of-opposite-binary-words.md#a-larger-fraction-of-the-sample) supply full counts of successful masks for $`0<r\le r_*`$ by letting the window shrink sufficiently slowly. The endpoint $`r_*`$ is defined there. In particular $`\log_2\varphi<r_*`$ as checked below.

## Local signs despite the exact equation

Put $\pi_r(0)=1-r$ and $\pi_r(1)=\pi_r(-1)=r/2$. Fix any bounded test $f$ of a fixed number $l$ of consecutive digits in the ordered sample. For any $\epsilon>0$ there are $\eta,c>0$ such that at most

~~~math
                     L_k\exp(k(\mathcal H(r)-c))                      \tag{2}
~~~

pairs with $\big||D|-rk\big|\le\eta k$ admit even one successful signing with

~~~math
  \left|\frac1k\sum_{j=1}^k f(e_j,\ldots,e_{j+l-1})
                  -\mathbb E_{\pi_r^{\otimes l}}f\right|\ge\epsilon .
                                                                         \tag{3}
~~~

Indices in this average wrap around the circle. Constants may depend on the test, $r,\epsilon,\delta$. This concerns signs under spacing and occupancy constraints. The [earlier local independence estimate](../2026-12-19/local-independence-of-signed-returns-at-the-critical-weight.md) concerned independent sites before conditioning at the critical weight.

### Recovering entropy after deleting a few letters

If (2) fails we can pass to a subsequence with a full count and choose one offending signing per pair. Use the uniform law on these pairs and order the $k$ positions by an additional independent uniform permutation for this entropy argument. Write $\mathcal I$ for the resulting position word, $B$ for its binary occupancy word and $W$ for the positions with their signed digits. Since the signing is a deterministic choice,

~~~math
     \mathsf H(W)=\mathsf H(\mathcal I,B)
            \ge\ln(k!L_k)+k\mathcal H(r)-o(k).
~~~

In particular the expected divergence of the conditional law of $B$ given $\mathcal I$ from independent Bernoulli bits of parameter $r$ is $o(k)$. Indeed the cross entropy is $k\mathcal H(r)+o(k)$ by the weight condition, and $\mathsf H(\mathcal I)\le\ln(k!L_k)$. Also $\mathsf H(\mathcal I)\ge\ln(k!L_k)-o(k)$.

Use the [block estimate (7)](how-many-subsets-of-a-nearly-equally-spaced-sample-admit-equal-sums.md#tilting-and-the-block) on the scalar full letters $(i,e)$ with value $e\beta^i$. Their alphabet over each site is fixed, their order exchangeable, their total zero, and $\mathsf H(W)\ge k\ln n-O_\delta(k)$. Use a short prefix $P$, followed by a short block and a suffix of length $j$. Given $P$, let $U$ be the set of sites with at least one nonzero next-letter probability at least $\alpha/n$, meaning one of the two signed letters there. Then the mutual information of block and suffix given $P$ is at least

~~~math
                    H\,\mathbb E |U|-\xi k .                         \tag{4}
~~~

Here $\xi,\alpha>0$ can be fixed arbitrarily small and then $(k-j)/k$ taken as small as desired on further subsequences. These are exactly the sites of rank one in that estimate.

We check that the rank cost in (4) is arbitrarily close to $M$. Let $a$ be the prefix length, $I_s$ the site in slot $s$, and put $p_s=\Pr(B_s=1\mid P,\mathcal I)$. By the previous divergence bound and the entropy cost at most $a\ln3$ of adding the prefix symbols given $\mathcal I$,

~~~math
      \sum_{s\ {\rm in\ suffix}}\mathbb E
          D(\mathop{\rm Bern}(p_s)\Vert\mathop{\rm Bern}(r))
                        \le a\ln3+o(k).
~~~

Indeed the sum of marginal divergences is at most the divergence of the joint law from the product reference. By exchangeability given $P$, the probability in each suffix slot of an occupied letter outside $U$ is at most $2\alpha$. Hence Pinsker and Cauchy–Schwarz give

~~~math
          r\,\mathbb E\sum_{s\ {\rm in\ suffix}}\mathbf1_{I_s\notin U}
                       \le 2\alpha j+O(\sqrt{ka})+o(k).
~~~

The position entropy of the suffix given $P$ is at least $\ln(j!L_j)-O_\delta(k-j+1)-o(k)$. This follows by charging the missing positions and prefix symbols at most $(k-j)\ln(3n)$ and using the [ratio of allowed position counts](how-many-subsets-of-a-nearly-equally-spaced-sample-admit-equal-sums.md#charging-the-suffix). Thus the [weighted position bound (4)](how-many-subsets-of-a-nearly-equally-spaced-sample-admit-equal-sums.md#concentration-of-the-positions) with weights $-\mathbf1_{i\notin U}$ gives for $0<\theta<1$,

~~~math
        \frac jn\mathbb E|U^c|
             \le\mathbb E\sum_{s\ {\rm in\ suffix}}\mathbf1_{I_s\notin U}
                +O_\delta(\theta k+(k-j+\ln k)/\theta)+o(k)/\theta .
~~~

This is the entropy bound against the tilted position weights, conditional on $P$. Taking $\theta$ small, then $\alpha,\xi$ small and $k-j$ small relative to $\theta k$, proves the asserted rank cost.

Charge the prefix and block at most $(k-j)\ln(3n)$ and the suffix positions at most $\ln(j!L_j)$. Subtract (4) from this sum of costs when bounding $\mathsf H(W)$, since the suffix and block were charged separately given $P$. It follows that for any $\tau>0$ we can arrange

~~~math
       \mathsf H(\text{suffix digits}\mid P,\text{suffix positions})
            \ge k\mathcal H(r)+M-\tau k .
~~~

Their cross entropy against independent $\pi_r$ is at most $k(\mathcal H(r)+r\ln2)+o(k)$ by the full word weight. Thus their mean conditional divergence from that product is at most $\tau k+o(k)$.

Restore the original circular ordering on the suffix. Removing $k-j$ letters changes the average in (3) by $O_f(l(k-j)/k)$ since each deletion alters at most $l$ windows and the normalization. Therefore the deviation on the suffix is at least $\epsilon/2$ with certainty under this conditional law. Under independent $\pi_r$ the probability of that deviation is at most $e^{-c_f k}$ for some $c_f>0$ by bounded differences, uniformly in the retained positions. This forces divergence at least $c_f k$, by conditioning the reference on the deviation. Taking $\tau$ smaller is a contradiction. This proves (2).

## A pair of traces in a Salem field

Now take $\beta>1$ Salem, and put

~~~math
       r=\log_2\varphi,\qquad h=\lfloor(1-\delta)n/k\rfloor,
                 \qquad s=\lfloor2\ln\varphi/H\rfloor.
~~~

Here the sampling law uses $M/k\to\ln\varphi$ since $H=\ln\beta$. To see that this lies in the full count range, $2/3<r<0.6944$, so $v_r=(1-\sqrt{2r-1})/2>0.188$ and

~~~math
       \mathcal H(v_r)>\mathcal H(0.188)
            >0.188(1.67)+0.812(0.208)>\ln\varphi .
~~~

For instance the bounds $\ln2>0.69314$, $\ln\varphi<0.48122$, $\ln(250/47)>1.67$, $\ln(250/203)>0.208$ follow from $1.618<\varphi<1.61804$ and the first twenty terms for $\ln x=2\sum_{a\ge0}y^{2a+1}/(2a+1)$ with $y=(x-1)/(x+1)$, bounding the remainder by $2y^{41}/(41(1-y^2))$. The lower bound $r>2/3$ also follows from $\varphi^3>4$.

For a successful signing define the algebraic integer at the cut before $a_j$ and the sum of its neutral embeddings by

~~~math
     Y_j=\sum_{\ell\lt j}e_\ell\beta^{a_\ell-a_j},\qquad
     Z(y)=\sum_{\sigma:\,|\sigma\beta|=1}\sigma y .
~~~

The sum is real by conjugation. Read the pair

~~~math
            z_j=(Z(Y_j),Z(\beta^sY_j))\bmod1\in\mathbb T^2 .
~~~

Let $E_g$, $g\in\mathbb Z$, be independent with law $\pi_r$. Define a probability $\nu$ on this torus as the law of

~~~math
      -\sum_{g<0} E_g(\varphi^g,\varphi^{g+2})
         +\sum_{g\ge0} E_g(\varphi^{-g},\varphi^{-g-2})\pmod1 .
                                                                         \tag{5}
~~~

**Trace law.** For every continuous real test $f$ on the torus and tolerance $\epsilon>0$, choose $\delta>0$ sufficiently small and fixed. Except for a count as in (2), all successful signings in the indicated window satisfy

~~~math
           \left|\frac1k\sum_j f(z_j)-\int f\,d\nu\right|<\epsilon .
                                                                         \tag{6}
~~~

The law $\nu$ is mixing for the integer matrix

~~~math
                        A=\begin{pmatrix}0&1\\-1&3\end{pmatrix}
~~~

and singular to torus area. Below we give explicit sets witnessing the singularity.

### From the reciprocal embeddings to the traces

Write $Y_j^+,Y_j^-$ for the two real embeddings at $\beta,\beta^{-1}$. The exact return gives

~~~math
        Y_j^+=\sum_{g=1}^{j-1} e_{j-g}\beta^{a_{j-g}-a_j},\qquad
        Y_j^-=-\sum_{g=0}^{k-j} e_{j+g}\beta^{a_j-a_{j+g}}.
~~~

Since $\beta$ is a unit the full traces are integers. Hence

~~~math
            z_j=-(Y_j^++Y_j^-,\beta^sY_j^++\beta^{-s}Y_j^-)
                               \pmod1 .
~~~

The two real sums have uniformly geometric tails as soon as $\delta<1/2$ and $n$ is large, since the log ratio of consecutive powers is at least $(1-\delta)nH/k$. For the circular spacings $b_j$ of the $a_j$, the deterministic bound

~~~math
       \frac1k\sum_j |H b_j-\ln\varphi|
                    \le 2\delta nH/k+|nH/k-\ln\varphi|
~~~

follows by bounding the negative deviations from the mean. Thus after truncating both sums at any fixed distance $l$, replacing each gap in log scale by $\ln\varphi$ costs $O_l(\delta)+o(1)$ in average absolute error. This uses the Lipschitz property of $e^{-x}$ for $x\ge0$, and $\beta^s\to\varphi^2$. Boundary cuts cost $O(l/k)$ for a bounded test. Take $l$ large, then $\delta$ small, and use uniform continuity together with (2) on the resulting finite window of signed digits. This proves (6).

### Mixing and singularity

The two real vectors $(1,\varphi^{\pm2})$ are eigenvectors of $A$ with eigenvalues $\varphi^{\pm2}$. For $g\ge0$ the vector $(\varphi^g,\varphi^{g+2})$ equals $-(-1)^g(\varphi^{-g},\varphi^{-g-2})$ modulo one, by the integer trace of powers of $\varphi$. By symmetry of the independent signs, (5) is thus also the law of

~~~math
             -\sum_{g\in\mathbb Z} E_g(\varphi^g,\varphi^{g+2})
                               \pmod1 .
~~~

This series converges absolutely in torus distance by the same identity. Applying $A$ shifts its indices by two. Thus $\nu$ is invariant and mixing, since cylinder events for the independent sequence are independent after a sufficiently large shift, and such events approximate measurable events in probability.

The first cosine has mean

~~~math
   \boxed{\displaystyle
     c_\varphi=\int\cos(2\pi z_1)\,d\nu(z)
        =\prod_{l\ge1}(1-r+r\cos(2\pi\varphi^{-l}))^2>0.}              \tag{7}
~~~

Indeed the factor for $g=0$ is one, and opposite indices have the same cosine. The first two factors before squaring are negative since $\varphi^{-1}=1-\varphi^{-2}$, $3/8<\varphi^{-2}<1/2$ and $r>2/3$. The later factors are positive since $\varphi^{-3}<1/4$, and their deficits are summable.

For each positive integer $T$ form the closed set

~~~math
      B_T=\left\{z\in\mathbb T^2:
        \frac1T\sum_{t=0}^{T-1}\cos(2\pi(A^t z)_1)
                                      \ge c_\varphi/2\right\}.
~~~

Mixing gives $\nu(B_T)\to1$ by taking the variance of the average. But for normalized torus area,

~~~math
               \boxed{\displaystyle
              \mathop{\rm area}(B_T)\le e^{-c_\varphi^2 T/16}.}       \tag{8}
~~~

In fact the first rows of $A^t$ are dissociated. A nonzero relation with coefficients in $`\{0,\pm1\}`$ would give such a polynomial vanishing at $\varphi^2$ by testing on the expanding eigenvector, impossible by leading term dominance since $\varphi^2>2$. Thus the product of the factors $1+\lambda\cos(2\pi\langle A^t z,(1,0)\rangle)$ over these times integrates to one for area. On $B_T$ its log is at least $T(\lambda c_\varphi/2-\lambda^2)$ by $\ln(1+y)\ge y-y^2$ for $|y|\le1/2$. Take $\lambda=c_\varphi/4$. In particular the limsup of the $B_T$ has full $\nu$ mass and zero area.

## A simultaneous restriction at the cuts

Given $\epsilon>0$, for **every sufficiently large fixed** $T$ and then every sufficiently small fixed $\delta>0$, the count in (2) bounds the pairs admitting a successful signing in the window with fewer than $(1-\epsilon)k$ cuts in $B_T$. Indeed in (6) take a continuous function of the orbit average equal to zero below $c_\varphi/2$, linear up to $3c_\varphi/4$, and one thereafter. Its $\nu$ mean tends to one, so it gives the claim.

Thus at least a full count of masks can be required to exhibit these small-area restrictions on their neutral traces if Salem numbers tend to one, using fixed tolerances and then shrinking the weight window slowly. The trace criterion is simultaneous over every successful choice of signs on each retained mask. Its limitations are the order of the limits and the distribution of algebraic integers. The area estimate concerns Haar measure. Establishing an incompatible arithmetic bound for the actual cuts is open.
