# A finite Gram lower bound for entropy gained at every stride

We bound the entropy **increase** between two finite widths by the log volume increase, with coefficient one and an explicit error. The estimate applies to arbitrary real columns. At algebraic powers it includes any growth of the Gram determinant in excess of the Mahler measure term during the specified interval. The starting width need only have small leverage, which can be checked from one shorter reading.

## The finite comparison

Let $v_1,\ldots,v_n\in\mathbb R^d$ be fixed, $d\ge1$, and for independent fair signs $\epsilon_i$ put

~~~math
     Y_j=\sum_{i\le j}v_i\epsilon_i,\qquad h_j=\mathsf H(Y_j),
       \qquad G_j=\sum_{i\le j}v_i v_i^{\mathsf T},\qquad
                     D_j=\tfrac12\ln\det G_j .
~~~

All entropies are in nats. The discrete entropy $h_j$ is unchanged if the signs are replaced by bits. Assume $G_m$ is positive definite for some $m\le n$. Define the maximum leverage over the relevant prefixes by

~~~math
              \delta=\max_{m\le j\le n}\max_{i\le j}
                           v_i^{\mathsf T}G_j^{-1}v_i .
~~~

**Theorem.** There are absolute $c_0,c,C>0$ such that for any positive integer $t$ with $t\delta\le c_0$,

~~~math
      \boxed{\displaystyle
           h_n-h_m\ \ge\ D_n-D_m
                    -C\left(dt\delta+\frac nt e^{-ct}\right).}         \tag{1}
~~~

The proof adds one Gaussian at width $m$. Its covariance uses only that prefix. The normalizations in the Fourier estimate matter, since a fixed loss per dimension could exceed the stated error.

## A partition for all prefixes

It suffices to prove (1) for dyadic $t$. Replacing an arbitrary $t$ by the largest power of two at most $t$ only changes absolute constants, including the one in the exponent. Partition the indices into $t$ colors and write $G_{j,a}$ for the part of $G_j$ with color $a$. Our goal is to arrange

~~~math
 \begin{aligned}
    \tfrac12 G_j&\preceq tG_{j,a}\preceq \tfrac32 G_j
                             &&(m\le j\le n,\ 1\le a\le t),
    \\ \|G_n^{-1/2}(tG_{n,a}-G_n)G_n^{-1/2}\|_{\mathrm{op}}
                &\le C\sqrt{t\delta} &&(1\le a\le t).
 \end{aligned}                                                        \tag{2}
~~~

This partition uses a single signing at each split for all prefixes, with no restriction involving $\ln n$ or $\ln d$.

### A signing for the rows of a bounded operator

We use [Marcus, Spielman and Srivastava, Theorem 1.4](https://arxiv.org/pdf/1306.3969#page=3). For independent finitely supported random vectors whose expected outer products sum to the identity and whose individual expected squared norms are at most $\epsilon$, there is a realization for which the sum of the outer products has operator norm at most $(1+\sqrt\epsilon)^2$.

In particular if $L$ is a real matrix of operator norm at most two with rows of squared norm at most $\delta\le1$, we can sign its rows by $`\sigma_i\in\{\pm1\}`$ so that for **every** input $b$,

~~~math
               \left|\sum_i \sigma_i (Lb)_i^2\right|
                              \le C\sqrt\delta\,\|b\|_2^2 .
~~~

If $\delta=0$ every row vanishes. Otherwise let $u_i$ be the transposed rows divided by two and put $S=\sum_i u_i u_i^{\mathsf T}\preceq I$. In two copies of the input space place $\sqrt 2 u_i$ in either the first or the second summand, independently with equal probabilities. In each summand add deterministic vectors with outer products summing to $I-S$ and squared norms at most $\delta$, by splitting an eigenvector expansion into small pieces. The theorem applies with $\epsilon=\delta$. In each summand twice the selected sum of outer products of the $u_i$ is bounded above by $S+(2\sqrt\delta+\delta)I$. Giving opposite signs to the two selections and multiplying back by four proves the claim.

### Fitting a linear signal up to any cut

For $z\in\mathbb R^n$ put

~~~math
        x_j(z)=G_j^{-1}\sum_{k\le j}v_k z_k\quad(j\ge m),\qquad
        (Lz)_i=v_i^{\mathsf T}x_{\max(i,m)}(z).
~~~

Thus the first $m$ sites are fitted jointly, and each subsequent site uses all data up to and including itself. The squared norm of row $i$ equals $v_i^{\mathsf T}G_{\max(i,m)}^{-1}v_i\le\delta$. Also $R=I-L$ is a contraction. Indeed put

~~~math
                    A_j=\min_x\sum_{k\le j}(z_k-v_k^{\mathsf T}x)^2 .
~~~

The first $m$ squared residuals sum to $A_m$, and for $i>m$ the individual squared residual $`(Rz)_i^2`$ is at most $`A_i-A_{i-1}`$ by evaluating the first $i-1$ errors at $x_i(z)$. Thus $`\|Rz\|_2^2\le A_n\le\|z\|_2^2`$ and $`\|L\|_{\mathrm{op}}\le2`$.

Take the signing for $L$ above. Fix any $j\ge m$ and any vector $x$ with $x^{\mathsf T}G_j x=1$. Let $a_i=v_i^{\mathsf T}x$ for $i\le j$ and $a_i=0$ afterward. Then $`\|a\|_2=1`$ and $Ra$ is supported strictly after $j$. This latter support property is preserved by $R$. Consequently for $S_k=a+Ra+\cdots+R^{k-1}a$,

~~~math
          \|S_k\|_2^2=1+\|R S_{k-1}\|_2^2\le k
~~~

by induction, with $S_0=0$. For $k\ge2$ set $b=k^{-1}\sum_{i=0}^{k-1}S_i$. We have $`\|b\|_2\le\sqrt k`$ and

~~~math
                     Lb=a-S_k/k .
~~~

On the first $j$ sites this is exactly $(1-1/k)a$, and beyond the cut its squared norm is at most $1/k$. The signed sum of squares therefore gives

~~~math
          (1-1/k)^2\left|\sum_{i\le j}\sigma_i a_i^2\right|
                         \le C k\sqrt\delta+1/k .
~~~

Take $k=1+\lceil\delta^{-1/4}\rceil$. The two parts of the signing each approximate half the original covariance at **every** prefix from $m$ onward, with relative error $O(\delta^{1/4})$ in positive semidefinite order. At $j=n$ we have $La=a$ already, so the relative error is $O(\sqrt\delta)$ there.

### Successive splits

Repeat the signing within each part, retaining the original order and using the sites up to the original $m$ as the initial joint fit. At a stage with $s$ parts, as long as each prefix covariance in each part is at least $G_j/(2s)$, these fits exist and the maximum leverage in that part is at most $2s\delta$. This follows by inverse order at each corresponding prefix, including the initial one.

A split then introduces relative errors at most $C(s\delta)^{1/4}$ on all prefixes and $C\sqrt{s\delta}$ on the final one. Summing these errors for $s=1,2,4,\ldots,t/2$ gives respectively $O((t\delta)^{1/4})$ and $O(\sqrt{t\delta})$. In particular for sufficiently small $c_0$ all partial products of the lower factors are at least $1/2$ and those of the upper factors at most $3/2$, verifying the induction hypothesis. At the last prefix the final relative error is $O(\sqrt{t\delta})$, proving (2).

## A Gaussian comparison for the smoothed sum

Fix such a coloring. Put $\tau=t\delta$, take $N$ an independent centered Gaussian of covariance $\tau G_m$ and set

~~~math
           Q=G_n+\tau G_m,\qquad Z=Y_n+N .
~~~

Write $f$ for the density of $Z$ and $\phi_Q$ for the centered Gaussian density of covariance $Q$. We will prove

~~~math
           \mathbb E\ln\frac{f(Z)}{\phi_Q(Z)}
                  \le C\left(dt\delta+\frac nt e^{-ct}\right).         \tag{3}
~~~

This implies (1) immediately. Indeed write $\mathsf h$ for differential entropy. Since $Z$ has covariance $Q$, the left side of (3) is $\frac12\ln\det(2\pi\mathrm e Q)-\mathsf h(Z)$. By data processing with the independent tail $W=Y_n-Y_m$,

~~~math
 \begin{aligned}
         h_n-h_m&=\mathsf I(W;Y_n)\ge\mathsf I(W;Z)
                           =\mathsf h(Z)-\mathsf h(Y_m+N),
         \\ \mathsf h(Y_m+N)&\le\tfrac12\ln\det(2\pi\mathrm e(1+\tau)G_m).
 \end{aligned}
~~~

Now $Q\succeq G_n$ and $d\ln(1+\tau)\le dt\delta$.

### The tilted factors

For real $a,b$, let $`z=\mathop{\mathrm{dist}}(a,\pi\mathbb Z)`$. There exists a function $\kappa$ with $c_2\le\kappa(b)\le1$ and $1-\kappa(b)\le C_2 b^2$ such that

~~~math
                 e^{-b^2/2}|\cos(a-\mathrm i b)|
                                \le e^{-\kappa(b)z^2/2}.               \tag{4}
~~~

Indeed the square on the left is $e^{-b^2}(\cosh^2 b-\sin^2 z)\le\cos^2 z+(1-e^{-b^2})\sin^2 z$. This is at most $e^{-z^2}+b^2 z^2\le \exp(-(1-e^{\pi^2/4}b^2)z^2)$ since $z\le\pi/2$. For $|b|\le1$ it is also at most $1-e^{-1}\sin^2 z\le\exp(-4z^2/(\mathrm e\pi^2))$. For $|b|\ge1$ it is bounded by $e^{-1}\cosh^2(1)<1$ by monotonicity of $e^{-b^2}\cosh^2 b$ on the positive ray. Taking $\kappa(b)=\max(c_2,1-e^{\pi^2/4}b^2)$ for small enough absolute $c_2$ works.

At any $y\in\mathbb R^d$ put $s=Q^{-1}y$, $b_i=s^{\mathsf T}v_i$, $\kappa_i=\kappa(b_i)$. Fourier inversion of the integrable function $e^{s^{\mathsf T}y'} f(y')$ at $y'=y$ gives

~~~math
 \frac{f(y)}{\phi_Q(y)}
   \le \frac{\sqrt{\det Q}}{(2\pi)^{d/2}}
     \int_{\mathbb R^d} e^{-\tau x^{\mathsf T}G_m x/2}
         \prod_{i=1}^n \exp\left(
              -\frac{\kappa_i}2\mathop{\mathrm{dist}}(v_i^{\mathsf T}x,\pi\mathbb Z)^2
                           \right)\,dx .                              \tag{5}
~~~

In fact the Gaussian factor of the tilted Fourier transform contributes $e^{\tau s^{\mathsf T}G_m s/2}$ in addition to the damping in (5). This factor and all the $e^{b_i^2/2}$ from (4) give $e^{s^{\mathsf T}Qs/2}$, exactly canceled after dividing by the Gaussian at $y$. The Gaussian damping makes the Fourier transform integrable.

### Estimating the integral on one color

By Hölder, the integral in (5) is at most the geometric mean over colors of the integrals with the same Gaussian damping and with the product restricted to that color and raised to the power $t$. At one color $a$, set

~~~math
        Q_a=\tau G_m+t G_{n,a},\qquad
        \widetilde Q_a=\tau G_m+\sum_{i\text{ of color }a} t\kappa_i v_i v_i^{\mathsf T}.
~~~

Replace each exponential of the squared distance in this integral by the sum of the corresponding Gaussians over all integer translates. The integral is at most

~~~math
     \frac{(2\pi)^{d/2}}{\sqrt{\det\widetilde Q_a}}\,
             \exp\left(C\,\#\{i\text{ of color }a\}\,e^{-ct}\right).   \tag{6}
~~~

To check this, fix integers $k_i$ on this color. Completing the square gives the Gaussian prefactor in (6) times the exponential of minus one half the minimum over $x$ of

~~~math
                  \tau x^{\mathsf T}G_m x+
                 \sum_{i\text{ of color }a} t\kappa_i(v_i^{\mathsf T}x-\pi k_i)^2 .
~~~

Insert the terms in increasing order. If the preceding quadratic is its minimum plus $`(x-x_*)^{\mathsf T}R(x-x_*)`$, the next term increases the minimum by

~~~math
           \frac{t\kappa_i}{1+t\kappa_i v_i^{\mathsf T}R^{-1}v_i}
                             (v_i^{\mathsf T}x_*-\pi k_i)^2 .
~~~

This follows by minimizing the rank-one update. For $i\le m$, $R\succeq \tau G_m$ and $t v_i^{\mathsf T}R^{-1}v_i\le t\delta/\tau=1$. For $i>m$, (2) gives $R\succeq c_2 G_{i-1}/2$. Also

~~~math
    v_i^{\mathsf T}G_{i-1}^{-1}v_i
        =\frac{v_i^{\mathsf T}G_i^{-1}v_i}{1-v_i^{\mathsf T}G_i^{-1}v_i}
        \le 2\delta .
~~~

Consequently the coefficient of the squared difference in every update is at least an absolute constant times $t$. Given the earlier integers, sum the exponential of minus half this increment over $k_i$. The nearest integer contributes at most one and the others together at most $C e^{-ct}$ by summing over distances at least $\pi(j-1/2)$ for integers $j\ge1$, at most twice per $j$. Sum in reverse order to obtain (6).

### Summing the determinant costs

Taking logs in (5) and using (6) bounds the log density ratio by

~~~math
       \tfrac12\left(\ln\det Q-\frac1t\sum_a\ln\det\widetilde Q_a\right)
                            +C(n/t)e^{-ct}.                           \tag{7}
~~~

For the untilted matrices $Q_a$ we have

~~~math
          \ln\det Q-\frac1t\sum_a\ln\det Q_a\ll dt\delta .
~~~

Indeed $E_a=Q^{-1/2}(Q_a-Q)Q^{-1/2}$ has operator norm at most $1/2$ by (2). Its squared Frobenius norm is $O(td\delta)$ by the second part of (2) and $Q\succeq G_n$. Apply $\ln(1+x)\ge x-2x^2$ for $|x|\le1/2$ to its eigenvalues and use $\sum_a E_a=0$.

Finally $\widetilde Q_a\succeq c_2 Q_a\succeq c_2 G_n/2$. Write $\ell_i=v_i^{\mathsf T}G_n^{-1}v_i$. The inequality $\ln(1+x)\le x$ on the relative positive semidefinite increment gives

~~~math
 \begin{aligned}
        \ln\det Q_a-\ln\det\widetilde Q_a
         &\le \mathop{\mathrm{tr}}\left(\widetilde Q_a^{-1}
                                               (Q_a-\widetilde Q_a)\right)
            \ll t\sum_{i\text{ of color }a} b_i^2\ell_i .
 \end{aligned}
~~~

When $y=Z$, $\mathbb E b_i^2=v_i^{\mathsf T}Q^{-1}v_i\le\ell_i$. The mean over colors of this last cost therefore has expectation $O(\sum_i\ell_i^2)=O(d\delta)$. This proves (3).

## Application at a stride

Take powers $1,\beta,\ldots,\beta^{w-1}$ of an algebraic unit of degree $d$ as the columns in their power basis. Write $P$ for its minimal polynomial, $H=\ln M(P)$, and $E_P(k)$ for the log volume of the first $k$ coefficient shifts of $P$ minus $kH$. Thus $D_j=(j-d)H+E_P(j-d)$ for $j\ge d$ by the [Gram identity](../2026-12-18/a-gram-determinant-upper-bound-on-the-first-bit-loss.md#the-two-gram-matrices).

Take $m\le w$ and put $l=\lfloor m/2\rfloor\ge d$. In (1) with $n=w$ one can use

~~~math
                           \delta\le 2h_l/l .                          \tag{8}
~~~

Indeed the squared length of the linear projection of an endpoint sign onto the coordinates of the sum on $l$ consecutive sites is the endpoint leverage. Either endpoint has the same leverage by the determinant lemma, since deleting either endpoint leaves the same shorter determinant by unimodularity. The explained variance is bounded by the mean square of the exact posterior sign mean. For a fair sign the information in this posterior is at least half that mean square, by the binary entropy inequality. The information equals $h_l-h_{l-1}\le h_l/l$ by decreasing increments. Every site in a prefix of length at least $m$ is an endpoint of some $l$ consecutive sites in the prefix. Adding the other sites only decreases its leverage by matrix inversion, proving (8).

### At the dyadic minimizers

Use the [selected pair and partition lift](almost-all-subset-sums-on-every-short-progression-at-the-same-multiplier.md#how-close-the-unit-is-to-a-measure-minimum) at length $2n$, $n=2^j$, with entropy $2nb$ and unit $\alpha$. Here we only need a lift preserving the partition at the full width, and use no conditions on the next entropy decrease. For any fixed $B>0$ take **every** positive integer stride $q$ and widths $m,w$ satisfying

~~~math
        C_B\, n b\ln j\le m\le w,\qquad q(w-1)<2n .
~~~

Write $h_{q,v}$ for the entropy of the length-$`v`$ ordinary binary word at $x^q$ in the prime cycle. Put $\beta=\alpha^q$, $P_q$ its minimal polynomial, $d_q=\deg P_q$ and $H_q=\ln M(P_q)$. Then, for all sufficiently large $j$ and $C_B$ sufficiently large,

~~~math
 \boxed{\begin{aligned}
    h_{q,w}-h_{q,m}
         &\ge (w-m)H_q+E_{P_q}(w-d_q)-E_{P_q}(m-d_q)
         \\ &\hspace{12mm} -O_B\left(d_q\,\frac{nb}{m}\ln j+w j^{-B}\right).
 \end{aligned}}                                                       \tag{9}
~~~

Indeed all partitions on the progression lift by padding. Its entropy at every such length is at most $2nb$ by adding independent bits on the unused sites. This forces $d_q\le\lfloor m/2\rfloor$ by injectivity through the degree. By (8), $\delta\ll nb/m$. Apply (1) with $t=\lceil A_B\ln j\rceil$ and first choose $A_B$ large enough for the exponential error, then $C_B$ for the leverage hypothesis.

In particular if $b=O((\ln j/j)^3)$ then for $w=\lfloor 2n/q\rfloor$, $m=\lfloor w/2\rfloor$, (9) holds through $q\le c_B j^3/(\ln j)^4$ with $c_B$ small enough depending also on the rate constant. The error is $O_B(d_q q b\ln j+w j^{-B})$. Thus whenever $q b\ln j=o(1)$ and $w/d_q$ is bounded by a fixed power of $j$, choosing $B$ larger gives an error $o(d_q)$, even for the finite change of the excess term.

There is also a lower bound for $h_{q,w}$ itself. The finite [reflected Gaussian estimate (3)](../../research/lehmer-mahler-measure/how-many-multipliers-can-have-binary-support-below-the-lehmer-number-threshold.md#finding-one-label-before-preserving-every-endpoint) and the comparison of Shannon and collision entropies give $h_{q,m}\ge mH_q-O(mH_q e^{-c/H_q})$ at small $H_q$. Here $H_q\ll nb/m$ by (8) and the endpoint bound $1-e^{-2H_q}$ from the Gram identity. Hence in (9) one may replace the left side by $h_{q,w}$ and the first term on the right by $wH_q$ with the same error.

The bound retains growth of the excess between the two widths. It does not bound how much of the excess has already accumulated before the starting width. The needed uniform growth bound remains open.
