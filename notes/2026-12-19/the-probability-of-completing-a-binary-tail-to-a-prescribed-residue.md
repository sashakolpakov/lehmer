# The probability of completing a binary tail to a prescribed residue

For powers of $y$ in a field let $S_m(y)$ be the set of all ordinary subset sums of $1,y,\ldots,y^{m-1}$, with $`S_0(y)=\{0\}`$. Use independent bits with arbitrary probabilities in $[1/4,3/4]$. Write

~~~math
   X_{m,n}(y)=\sum_{m\le i\lt n} b_i y^i,\qquad
   A_n(y)=-\ln\max_z\Pr(X_{0,n}(y)=z).
~~~

All constants below are absolute unless otherwise indicated. Write $H=\ln M(\alpha)$ for a nontorsion algebraic unit $\alpha$ of degree $d$. For $R>1$ and $0<H<1$ put

~~~math
         F(R,H)=\min\left\{R^{1/4}(\ln R)^{3/4},
                                \ H^{-1/3}\ln(1/H)\right\}.
~~~

**Theorem 1.** If $H$ is sufficiently small, for every $0\le m\le n$ and every $z$,

~~~math
 \boxed{\displaystyle
  \Pr\big(z-X_{m,n}(\alpha)\in S_m(\alpha)\big)
     \le\exp\left(-(n-m)H(1-Ce^{-c/H})+Cd\ln(2+m/d)\right).}           \tag{1}
~~~

The first $m$ bits can be chosen after the other bits have been seen. In particular

~~~math
     A_n(\alpha)\ge A_m(\alpha)+(n-m)H(1-Ce^{-c/H})
                                                 -Cd\ln(2+m/d).
~~~

Indeed condition on the tail and use the earlier peak probability whenever completion is possible. For $R=n/d$ sufficiently large,

~~~math
              A_n(\alpha)\ge nH(1-Ce^{-c/H})+c d F(R,H).               \tag{2}
~~~

**Theorem 2.** At an odd prime $p$ take $n=\lceil\log_2 p\rceil$ and a multiplier $x$ of order at least $n$. Put $s=(\ln |S_n(x)|)/n$. If $s$ is sufficiently small, there is one nontorsion unit $\alpha$ reducing to $x$, with $H\le C s$ and $d\le D\le Cns$ for the codimension $D$ specified below. It works for all choices of bit probabilities. Inequality (1) holds with $x$ in place of $\alpha$ on the left and an extra term $D\exp(-n/(16D))$ in the exponent on the right. In addition

~~~math
 \boxed{\begin{aligned}
     A_n(x)&\ge nH+\tfrac12D\ln(1/s)-CD-Cn e^{-c/s},
     \\ A_n(x)&\ge nH(1-Ce^{-c/H})+
                  cD\ln(1/s)+c d F(n/d,H).
 \end{aligned}}                                                       \tag{3}
~~~

The first inequality controls the most likely residue using the missing dimensions in the minimizing lattice of relations. The second also includes a degree contribution from many prime strides. The estimates leave open the uniform positive lower bound for $H$.

## Smoothing from a positive initial covariance

Take real columns $v_1,\ldots,v_l$ in dimension $a$, with positive definite $S$ and

~~~math
       G_i=S+\sum_{h=1}^i v_hv_h^*,\qquad
       v_i^*G_i^{-1}v_i\le\delta
~~~

for small $\delta>0$. Here $`*`$ denotes transpose. Let $Z=\sum_{i=1}^l b_i v_i$ and use an independent centered Gaussian $N_Q$ of covariance $Q$. If $f$ is the density of $Z+N_S$, then

~~~math
          \|f\|_\infty
              \le \frac{C^a \exp(C l\delta e^{-c/\delta})}
                          {\sqrt{\det G_l}}.                           \tag{4}
~~~

There is a second version for modular identifications. Suppose $`\sum_i v_i v_i^*=I_a`$, $S\preceq 2I_a$, and $J$ is a full lattice in $\mathbb R^a$ with every sublattice of covolume at least one in its span. Then

~~~math
       \max_z\Pr(Z\in z+J)
           \le C^a \exp(C l\delta e^{-c/\delta})
                          \delta^{a/2}\sqrt{\det S}.                   \tag{5}
~~~

For (5) we smooth by $N_{\delta S}$. Saving the factor $\delta^{a/2}$ requires controlling the early Fourier terms where this smaller smoothing covariance gives less damping.

### Partition and Fourier estimate

Take a power of two $t\asymp1/\delta$, with $t\delta$ sufficiently small. Apply the [simultaneous prefix partition (2)](a-finite-gram-lower-bound-for-entropy-gained-at-every-stride.md#a-partition-for-all-prefixes) after prepending a block of columns with total covariance $S$. Use many equal copies of a scaled eigenbasis so that the leverage in the initial block relative to $S$ is at most $\delta$. The proof by successive splits there gives relative error $O((t\delta)^{1/4})$ at every prefix including the initial block. Take this error below $1/32$.

Let $S_b$ be the initial covariance assigned to color $b$ and $U_{i,b}$ the sum of $`v_hv_h^*`$ in that color through index $i$. Thus

~~~math
    \tfrac{31}{32}G_i\preceq t(S_b+U_{i,b})\preceq\tfrac{33}{32}G_i
                              \qquad(0\le i\le l).
~~~

In particular $G_i/2\preceq S+tU_{i,b}\preceq 2G_i$. Under the extra hypotheses of (5), subtraction at $i=l,0$ gives $\tfrac12 I_a\preceq tU_{l,b}\preceq2I_a$.

For a bit with success probability $w\in[1/4,3/4]$,

~~~math
       |1-w+w e^{iu}|^2=1-4w(1-w)\sin^2(u/2)
                    \le e^{-\kappa\,\mathrm{dist}(u,2\pi\mathbb Z)^2}
~~~

with fixed $0<\kappa<1$. For (4) use Fourier inversion on $\mathbb R^a$ with measure $d\xi/(2\pi)^a$. For (5) use inversion for the periodized density on $\mathbb R^a/J$, with measure $(\det J)^{-1}$ times counting measure on $2\pi J^\vee$ where $J^\vee$ is the dual. Both inversions are absolutely convergent because of the Gaussian. Write $\rho=1$ for (4), $\rho=\delta$ for (5).

Hölder bounds the supremum of the appropriate density by the geometric mean over colors of the integrals of

~~~math
    \exp\left(-\tfrac12\rho\,\xi^*S\xi
             -\tfrac12\kappa t\sum_{i\text{ in color }b}
                 \mathrm{dist}(v_i^*\xi,2\pi\mathbb Z)^2\right).
~~~

Upper bound each nearest Gaussian by the sum over all its translates. For fixed integers $k_i$ complete the square in

~~~math
        \rho\,\xi^*S\xi+\kappa t\sum_{i\text{ in color }b}
                                      (v_i^*\xi-2\pi k_i)^2 .
~~~

The final quadratic matrix is $M=\rho S+\kappa t U_{l,b}$. In (4) its Gaussian integral, after taking out the exponential of minus half the minimum, is at most $C^a/\sqrt{\det G_l}$ since $M\succeq\kappa G_l/2$. In (5) we have $cI_a\preceq M\preceq4I_a$. Poisson summation bounds the translated frequency sum by the centered sum, which with the indicated normalization equals

~~~math
         (2\pi)^{-a/2}(\det M)^{-1/2}
             \sum_{y\in J} e^{-y^*M^{-1}y/2}\le C^a .
~~~

The last inequality uses the [stable Gaussian bound (4)](a-logarithmic-digit-alphabet-for-the-exact-finite-support-bound.md#the-volume-bound) at an absolute parameter.

### Accounting for the smaller initial Gaussian

Insert the terms of one color in increasing order. At an index $i$ of this color put

~~~math
    M_i(\rho)=\rho S+\kappa t U_{i-1,b},\qquad
    h_i(\rho)=\kappa t\,v_i^*M_i(\rho)^{-1}v_i .
~~~

The increment in the minimum of the quadratic is

~~~math
                  \frac{\kappa t}{1+h_i(\rho)}
                          (v_i^*\xi_0-2\pi k_i)^2 ,
~~~

where $\xi_0$ minimizes the preceding quadratic. This follows by the rank-one inverse formula. Since $`v_i^*G_{i-1}^{-1}v_i\le\delta/(1-\delta)`$, the partition gives $h_i(1)\le C t\delta\le1$ for our choice of $t$. Also $h_i(\delta)\le h_i(1)/\delta\le C t$.

For $\rho=\delta$ a second bound comes from the determinant lemma. Summing only in this color gives

~~~math
      0\le\sum_i \ln\frac{1+h_i(\delta)}{1+h_i(1)}
               \le a\ln(1/\delta).
~~~

Indeed the rank-one determinant ratios telescope, and the final matrix for $\delta$ is bounded above by that for one. Each summand is nonnegative. Thus $h_i(\delta)>\sqrt t$ occurs at most $O(a)$ times. There are at most $O(a\ln(1/\delta))$ terms with $2<h_i(\delta)\le\sqrt t$.

Now sum the exponentials of minus half the increments over the integers in reverse order. At a coefficient $q\ge c>0$, the one-dimensional Gaussian sum at spacing $2\pi$ is at most $1+C e^{-c' q}$ uniformly in the center, by keeping the nearest term and summing the tail. The three ranges $h_i\le2$, $2<h_i\le\sqrt t$ and $h_i>\sqrt t$ therefore cost in total, on the logarithmic scale,

~~~math
       O\left(l_b e^{-ct}+a\ln(1/\delta)e^{-c\sqrt t}+a\right)
                          =O(l_b e^{-ct}+a),
~~~

where $l_b$ counts the original columns of this color. For $\rho=1$ only the first range occurs. Averaging over colors and using $\sum_b l_b=l$ proves (4) and bounds the periodized density for (5) by $C^a \exp(C l\delta e^{-c/\delta})$. At a residue with mass $p_0$ the latter density is at least $p_0(2\pi\delta)^{-a/2}(\det S)^{-1/2}$. This proves (5).

## A tail that can still be completed

Take real coordinates for the expanding conjugates of $\alpha$, using one plane per complex pair. Write $T$ for multiplication by these conjugates and $v$ for the vector representing one. The dimension $a$ lies between one and $d$, the vector is cyclic by Vandermonde, and $|\det T|=e^H$. Use

~~~math
        S=\sum_{j\ge0} T^{-j}v v^* (T^{-j})^*,\qquad
             v_i=T^i v\quad(1\le i\le l=n-m).
~~~

The series converges and $S$ is positive definite. Then $`G_i=T^i S(T^i)^*`$, so by the determinant lemma $`v_i^*G_i^{-1}v_i=1-e^{-2H}`$. The square root of the determinant grows by exactly $e^H$ per step.

If completion is possible then $z\in\mathbb Z[\alpha]$. Apply the embeddings and multiply by $T^{1-m}$. The tail is now distributed as $Z$ in (4) with the corresponding bit probabilities. Every earlier reading belongs to the ellipsoid $`\|S^{-1/2}y\|\le\sqrt m`$ because the first $m$ columns in the defining series of $S$, after applying $S^{-1/2}$, have operator norm at most one. Thus $Z$ has to lie in a specified translate of this ellipsoid.

With probability at least $1/2$ the independent $N_S$ has whitened norm at most $\sqrt{2a}$ by the second moment. Consequently the desired probability is at most twice the mass of $Z+N_S$ on the translated ellipsoid of radius $\sqrt m+\sqrt{2a}$. Its volume is bounded by $(C\sqrt{1+m/a})^a\sqrt{\det S}$ by the Euclidean ball volume formula. Use (4) and $a\ln(2+m/a)\le d\ln(2+m/d)$ to get (1).

## The contribution of the earlier bits

For any list of elements in an abelian group, write $B(I)$ for the minimum of

~~~math
           (|I|-\mathop{\mathrm{rank}}M)\ln\sqrt2+\ln\det M
~~~

over integer lattices of relations on sites $I$. The [binary atom comparison](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) bounds the log reciprocal fair peak between $B(I)/48$ and $2B(I)$. We give the extension to biases that we need.

The function $B$ is increasing and submodular. For monotonicity, intersect a minimizer with a coordinate hyperplane. A dropped rank costs an orthogonal quotient of length at least one since the deleted coordinate is integral. If rank does not drop, the dimension term decreases. For submodularity, extend minimizers on two sets by zeros to their union. Their lattice sum and intersection are admissible there and on the intersection of the sets respectively. Their ranks add to the previous total and the determinant product cannot increase by orthogonal projection off the common span.

Write $w_i=B([i])-B([i-1])$ in any fixed ordering, with $[i]$ the first $i$ sites. Then $0\le w_i\le\ln\sqrt2$ and $B(I)\ge\sum_{i\in I}w_i$ by decreasing marginal increments. Each biased bit can be sampled by using a fair bit half the time and independently sampling another bit with adjusted bias otherwise. Condition on the fair sites $I$ and on the values elsewhere. The unconditional peak is at most

~~~math
         \mathbb E e^{-B(I)/48}
           \le \prod_i\frac{1+e^{-w_i/48}}2
           \le e^{-c\sum_i w_i}.
~~~

Thus the biased negative log peak is at least an absolute multiple of the fair one.

In particular the [degree-uniform fourth-root bound (1)](../2026-12-18/a-degree-uniform-fourth-root-bound-by-sorting-the-rotated-shifts.md) gives $A_m(\alpha)\gg d W^{1/4}(\ln W)^{3/4}$ for $W=m/d$ sufficiently large. In (1) use

~~~math
         m=\min(n,\lfloor\epsilon d H^{-4/3}\ln(1/H)\rfloor).
~~~

For a sufficiently small fixed $\epsilon>0$, the ratio of $mH$ to $d W^{1/4}(\ln W)^{3/4}$ is $H(W/\ln W)^{3/4}\le\epsilon^{3/4}$ when $H$ is small and $R$ is large. Also $\ln(2+W)=o(W^{1/4}(\ln W)^{3/4})$. Absorbing both costs into the earlier bound gives (2).

## Returning to every prime

Use the [choice of lift and count of merged readings (5)](an-additive-gain-over-the-full-measure-term-at-every-later-binary-width.md#an-additive-gain-at-every-eligible-prime) at $\sigma=768s$. The small-support branch applies since every fixed-cardinality support is bounded by $|S_n(x)|$. Thus $D$ is the codimension of the greatest-rank minimizer at threshold $\sigma$ on the whole word, and $d\le D\le2\sigma n$. Every row of that minimizer vanishes at the unit $\alpha$ supplied there. Put

~~~math
                 L_0=D e^{-n/(16D)}\le C n e^{-c/s}.
~~~

Each full modular residue contains at most $e^{L_0}$ native readings. Whenever a modular tail can be completed to that residue, its native tail can be completed to one of these readings. A union bound proves the assertion following (2) for the modular completion probability. Grouping the probabilities in (2) also gives

~~~math
       A_n(x)\ge nH(1-Ce^{-c/H})+c d F(n/d,H)-L_0 .                    \tag{6}
~~~

### The projected modular estimate

Let $P$ be the matrix of orthogonal projection off the minimizing span in orthonormal coordinates and let $J=P\Lambda$ for the full integer modular kernel $\Lambda$. Every sublattice of $J$ has covolume at least one by the minimizing property and lifting. Every coordinate is active since the shorter minimizer from the choice of lift and its translates use every site. Alternatively, a zero minimizer at width $\lfloor n/2\rfloor$ at this threshold would force $ns\ge\sigma\lfloor n/2\rfloor/48$ by the fair comparison, which is impossible.

Use the [finite triangular construction (3)–(4)](the-full-small-measure-constant-for-binary-sums-at-every-prime.md#the-finite-triangular-matrix-and-its-projected-determinant) at threshold $\sigma$ with the minimal polynomial of $\alpha$. It gives a lower triangular $C_0$ of diagonal one and

~~~math
     S=PC_0 C_0^*P^*,\qquad U=S^{-1/2}PC_0,\qquad
     \sqrt{\det S}=e^{-(n-D)H},\qquad S\preceq e^{2H} I_D .
~~~

Here $`\|(C_0-I)e_i\|^2\le3\sigma`$ and $`\|Ue_i\|^2\le25\sigma`$. Write $v_i=P e_i$ in the original order. The leverage hypothesis of (5) holds **in reverse order**, with $\delta=28\sigma$. Indeed

~~~math
  v_i^*\left(S+\sum_{h>i}v_hv_h^*\right)^{-1} v_i
    =\min_c\left(\left\|S^{-1/2}\left(v_i+\sum_{h>i}c_h v_h\right)\right\|^2
                              +\sum_{h>i} c_h^2\right)
    \le28\sigma .
~~~

The identity follows by least squares and the inequality by choosing the entries below the diagonal of column $i$ of $C_0$. Including the current column only decreases the left side. Since $`\sum v_i v_i^*=I_D`$, (5) now applies. Equal modular readings give equal readings after projection modulo $J$. Hence

~~~math
        A_n(x)\ge(n-D)H+\tfrac12D\ln(1/(28\sigma))
                           -CD-Cn\sigma e^{-c/\sigma}.
~~~

This proves the first line of (3). Average it with (6). Since $H\le768s$, this gives

~~~math
       A_n(x)\ge nH+cD\ln(1/s)+cdF(n/d,H)-Cn e^{-c/s}.                \tag{7}
~~~

For the last step the biased comparison and $ns\le 2B([n])$ give $A_n(x)\ge c_0ns$ with an absolute $c_0>0$. If $H\ge c_0s/2$, the error in (7) is at most $CnH e^{-c'/H}$ for suitably adjusted constants. Otherwise average (7) with $A_n(x)\ge c_0 ns$. The margin over $nH$ from the latter bound absorbs the error. This proves the second line of (3).

## A contribution from each conjugate near the circle

For a uniform subset of exactly $k$ positions write $A_{n,k}(y)$ for minus the log of the largest probability of a subset sum. Write

~~~math
   R_n(\alpha)=\sum_{\gamma\sim\alpha}
          \ln^+\left(\frac{\min(n,1/|\ln|\gamma||)}{d}\right),
               \qquad 1/0=\infty ,
~~~

counting every conjugate. This is the radial sum in the [uniform progression covering theorem](a-uniform-cover-by-one-binary-progression-in-every-ideal-quotient.md#preserving-volume-and-earlier-counts-together).

**Theorem 3.** Under the hypotheses of (2) for $y=\alpha$, or of Theorem 2 for $y=x$ with the same lift as there, for every $n/4\le k\le3n/4$,

~~~math
  \boxed{\displaystyle
   \min\{A_n(y),A_{n,k}(y)\}\ge
       nH(1-Ce^{-c/H})+\tfrac12 R_n(\alpha)+c d F(n/d,H) .}           \tag{8}
~~~

The unrestricted term still allows arbitrary independent biases in $[1/4,3/4]$. The count term is for sampling uniformly without replacement. In particular every conjugate on the unit circle adds $\tfrac12\ln(n/d)$ to the lower bound on either negative log peak.

### Adding the count as a coordinate

Work first before reduction. Use the real power basis for $\alpha$ and adjoin one real coordinate if the count is to be recorded. In either case use columns $u_i=T^i v$ for $0\le i<n$, where $T$ is multiplication by $\alpha$ in the power basis, extended by the identity on the extra coordinate, and $v$ represents one with the extra entry one if present. Write $\eta=0$ or $1$ for the number of extra coordinates and $b=d+\eta$. The first $b$ columns are independent since the minimal polynomial of $\alpha$ has no root one. Let

~~~math
        Q_j=\sum_{0\le i\lt j}u_i u_i^*,\qquad
        A_j^\#=-\ln\max_w\Pr\left(\sum_{0\le i\lt j} b_i u_i=w\right)
~~~

for our chosen biases. Clearly $`A_j^\#\ge A_j(\alpha)`$. We claim

~~~math
      A_n^\#\ge nH(1-Ce^{-c/H})+\tfrac12 R_n(\alpha)
                          +\tfrac{\eta}2\ln n+c d F(n/d,H).            \tag{9}
~~~

Use $m_0=\min(n,\lfloor\epsilon d H^{-4/3}\ln(1/H)\rfloor)$ as in the proof of (2). We can choose $\epsilon$ so that $A_{m_0}(\alpha)\ge 8m_0 H$. Let $m$ be the first width at least $m_0$ and at most $n$ where

~~~math
                         \ln|S_m(\alpha)|\le K mH                       \tag{10}
~~~

for a sufficiently large absolute $K$, taking $m=n$ if none exists. Put $W=m/d$. We have

~~~math
     A_m^\#\ge 4mH+c d W^{1/4}(\ln W)^{3/4} .
~~~

In fact at $m>m_0$ apply failure of (10) at $m-1$ and the biased comparison with log support proved above. Increasing $K$ ensures $A_{m-1}(\alpha)\ge8mH$ and appending independent bits only decreases the peak. At every $m$ use half the fourth-root bound as well.

If $m<n$, the leverage at the last column in every prefix of length at least $m$ is $O(KH)$. Indeed for fair bits the Shannon entropy of the width-$`m`$ vector is at most $\ln|S_m(\alpha)|+\ln(m+1)\le2K mH$ by (10). Here $|S_m(\alpha)|\ge m+1$ since adding a nonzero step in a torsion-free group strictly increases a finite support. The entropy increments are nonincreasing by data processing, since $T$ is invertible and any consecutive block of a given length has the same entropy. The last increment equals the information about the last bit. For fair signs, half the squared norm of the linear prediction of the last sign from the centered sum is at most this information by the binary entropy inequality. This squared norm is its leverage, as in the [endpoint bound (8)](a-finite-gram-lower-bound-for-entropy-gained-at-every-stride.md#application-at-a-stride). This proves the claim.

Use (4) with $S=Q_m$ and the remaining columns. The ellipsoid proof of (1) bounds the probability of completion to any prescribed vector. Multiplying by the prefix peak gives

~~~math
        A_n^\#\ge A_m^\#+\tfrac12\ln\frac{\det Q_n}{\det Q_m}
                     -C d\ln(2+W)-CnH e^{-c/H}.                       \tag{11}
~~~

For $m=n$ this is automatic, even if (10) never holds.

### Keeping the radial contribution

For $h=\lfloor n/m\rfloor$, take $h$ complete blocks. Then

~~~math
  \frac{\det Q_n}{\det Q_m}
     \ge \det\left(\sum_{j=0}^{h-1} L^j (L^j)^*\right)
     \ge \prod_{\xi\in\mathrm{spec}(T)}
                        \sum_{j=0}^{h-1} |\xi|^{2mj},
        \qquad L=Q_m^{-1/2}T^m Q_m^{1/2},
~~~

with multiplicities. For the second inequality put $L$ in complex upper triangular Schur form. In the horizontal concatenation of its powers retain the minors using each column number exactly once, independently choosing which block supplies each column. Their squared absolute determinants sum to the stated product by triangularity and Cauchy–Binet.

Factor the largest terms out of the geometric sums. In the half logarithm they contribute $(h-1)mH\ge(n-2m)H$. At each conjugate the sum left is at least

~~~math
            c\max(1,\min(n,1/|\ln|\xi||)/m),
~~~

by summing the terms with exponent no larger than a fixed constant and using $h\ge n/(2m)$. At the extra count coordinate the sum is $h$. Replacing $m$ by $d$ in each conjugate contribution costs at most $\ln W$ per root. Thus

~~~math
    \tfrac12\ln\frac{\det Q_n}{\det Q_m}
       \ge (n-2m)H+\tfrac12 R_n(\alpha)+\tfrac{\eta}2\ln n
                                             -Cd\ln(2+W).
~~~

Here $\ln m=\ln d+\ln W$ was absorbed in the error. Use (11), the earlier bound on $`A_m^\#`$ and $W\ge m_0/d$. The term $W^{1/4}(\ln W)^{3/4}$ dominates $\ln(2+W)$ and is at least a constant times $F(n/d,H)$. This proves (9).

For a fixed count $k$, take identical biases $k/n$ and include the count coordinate. The conditioning event has probability at least $c/\sqrt n$ by Stirling's formula and leaves the uniform layer. Its cost cancels the count term of (9) up to an absolute constant. This gives (8) at the unit.

### Keeping the coefficient one half after reduction

The loss $L_0$ applies equally on every layer. If $H\ge c_1 s$ for any fixed $c_1>0$, it is absorbed into the exponential error as in (7). For the other case, both log reciprocal peaks at $x$ are at least $c_2ns$ for an absolute $c_2>0$ when $s$ is small. Indeed the unrestricted biased comparison gives this directly. Conditioning at bias $k/n$ loses at most $O(\ln n)$. To see that this is negligible, use the native fourth-root bound for the fair peak, reduction with loss $L_0=o(ns)$, and $A_n(x)\le ns$. They imply

~~~math
               ns\gg d R^{1/4}(\ln R)^{3/4},\qquad R=n/d.
~~~

This dominates $\ln n$ and $R_n(\alpha)\le d\ln R$ uniformly since $R\ge1/(1536s)$. Also $dF(R,H)\ll ns$. Taking $c_1<c_2/4$, the direct lower bound $c_2ns$ therefore covers all of (8) when $H<c_1s$, after decreasing the constant on $dF$. This proves (8) in both cases.
