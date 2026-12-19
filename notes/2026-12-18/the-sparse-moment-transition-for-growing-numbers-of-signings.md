# The sparse moment transition for growing numbers of signings

Let $\alpha$ be a nontorsion algebraic unit of log Mahler measure $H>0$. For $`U\subseteq\{0,\ldots,n-1\}`$ write

~~~math
 r_U=\#\left\{\eta\in\{-1,1\}^U:
                \sum_{i\in U}\eta_i\alpha^i=0\right\},\qquad
 P(U)=2^{-|U|}r_U,\qquad
 Z_{q,n}(\tau)=\sum_U\tau^{|U|}P(U)^q .
~~~

Here $q$ is a positive integer. The $q$ signings are independent on a **shared support**. We include the empty support with weight one. In the [earlier convention using counts](../2026-12-13/which-sparse-supports-carry-many-zero-signings-at-a-near-one-unit.md) the argument would be $\tau/2^q$.

**Theorem.** Uniformly for $q\to\infty$, $qH\le\ln2$, every positive width $n$ and $0\le\tau\le1$,

~~~math
 \boxed{\displaystyle
   \frac{\ln Z_{q,n}(\tau)}{n}
       \le \big(\ln(1+\tau)-qH\big)_+
               +(2\ln2+o(1))\,\frac{H}{\ln q}.}                       \tag{1}
~~~

For fixed $\alpha,q,\tau$ the limiting log per site as $n\to\infty$ exists and is at least $`(\ln(1+\tau)-qH)_+`$. Thus if $qH\to0$ and $\tau=\lambda qH$ for fixed $\lambda\ge0$, the limiting log per site divided by $qH$ tends to $(\lambda-1)_+$. There is no restriction on the number, sizes or angles of the expanding conjugates.

With $`\tau_*=e^{qH}-1`$ the following stronger bound holds below half the transition value, for an absolute $c>0$ and all sufficiently large $q$,

~~~math
      0\le\tau\le \tau_*/2
       \quad\Longrightarrow\quad
      \frac{\ln Z_{q,n}(\tau)}n\ll H e^{-cq}.                         \tag{2}
~~~

This gives a restriction on any failure of the sharp pressure estimate for **one** signing. In that problem the desired bound is $\ln Z_{1,n}(\lambda H)\le ((\lambda-1)_++o(1))nH$ as $H\to0$. It holds on [families with expansion concentrated on a bounded number of conjugates](../2026-12-13/what-the-largest-expanding-conjugates-force-in-one-cosine-tail.md). Here we treat the part of the sum where the proportion of successful signings is at least $e^{-\eta |U|}$ for $\eta\to0$, without that concentration assumption.

## An estimate for one residue class at a time

Write $D_z=\sum_{j\in\mathbb Z}e^{-j^2/(2z^2)}$ for $z>0$. Given any positive integer $k$, set

~~~math
       l=kH,\qquad A(0)=1,\qquad
       A(r)=\frac{D_{\sqrt r\,e^{-l}/2}}{D_{\sqrt r/2}}
                       \quad(r\ge1).
~~~

We claim

~~~math
       Z_{q,n}(\tau)\le
          \left(\sum_{r=0}^k\binom{k}{r}\tau^r A(r)^q\right)^{n/k}.
                                                                         \tag{3}
~~~

To handle possible losses of degree, [choose an integer](controlling-the-public-sign-deficit-by-ordinary-counts.md#repeating-one-reading) $b=ke$ where $e=[\mathbb Q(\alpha):\mathbb Q(\alpha^b)]$. Starting at $b=k$, repeatedly replace $b$ by $k[\mathbb Q(\alpha):\mathbb Q(\alpha^b)]$. Each term divides the next, by nesting of the fields, and the terms are bounded by $k\deg\alpha$. The eventual value has the required property. Thus $\beta=\alpha^b$ has log measure $bH/e=l$, by counting embeddings with multiplicity.

Use $q$ independent Haar characters of the additive group $\mathbb Z[\alpha]$. Write $y_{ij}$ for the phase in turns at $\alpha^i$ of character $j$. By Fourier inversion,

~~~math
        Z_{q,n}(\tau)=
        \int\prod_{i=0}^{n-1}
          \left(1+\tau\prod_{j=1}^q\cos(2\pi y_{ij})\right).
~~~

Group the residues modulo $b$ into $k$ groups of $e$ consecutive residues. Apply Hölder with exponent $k$ to the products over groups. In one resulting integral take absolute values of the cosines and expand the power $k$ of the site factor. The choices $r_i$ give coefficients $\binom{k}{r_i}\tau^{r_i}$ independent of the characters. At each character, discard sites with $r_i=0$ and apply the [periodic Gaussian majorant](a-sharp-linear-lower-bound-for-binary-hasse-readings.md#the-native-estimate-with-a-repeated-factor) to $|\cos(2\pi y_{ij})|^{r_i}$ with phase $2y_{ij}$ and parameter $\sqrt{r_i}/2$.

Integration now gives the probability of an integer Gaussian relation. For a group starting at residue $a$, cancel the common factor $2\alpha^a$. Since $1,\ldots,\alpha^{e-1}$ are linearly independent over $\mathbb Q(\beta)$, the relation must vanish separately in each of the $e$ classes, where the powers are those of $\beta$. The digits in distinct classes are independent. The [Gaussian estimate for arbitrary variances](the-exact-cap-at-a-fixed-abel-value-with-public-signs.md#a-gaussian-estimate-at-arbitrary-variances) therefore bounds the probability by the product of $A(r_i)$ over the group. Multiplying over characters raises the factors to power $q$. The sum over the $r_i$ now factors by site. Taking the Hölder roots gives (3), including at incomplete groups.

## The three ranges of multiplicities

Choose

~~~math
       k=\left\lfloor\frac{\tfrac12\ln q-5}{H}\right\rfloor,\qquad
       \tfrac12\ln q-5-H \le l\le\tfrac12\ln q-5 .
~~~

Throughout $`0\le\tau\le\tau_*`$ we have $k\tau\le q\ln q$, since $e^v-1\le2v$ on $[0,\ln2]$. Write $\theta(v)=\sum_{j\in\mathbb Z}e^{-v j^2}$ and $B=\pi^2/2$. Poisson summation gives for $r\ge1$

~~~math
             A(r)\le e^{-l}\theta(B r e^{-2l}).
~~~

For $1\le r\lt\sqrt q$ the right hand side is at most

~~~math
       e^{-l}\theta(B e^{-2l})
         =\sqrt{2/\pi}\,\theta(2e^{2l})\le e^{-1/5}
~~~

for large $q$. Use $\binom{k}{r}\tau^r\le (q\ln q)^r/r!$. The sum of the terms in this first range in (3) is at most $\exp(-q/5+O(\sqrt q\ln q))$.

For $\sqrt q\le r\lt q\ln q/100$, comparison of the Gaussian sum with its integral gives

~~~math
       A(r)\le e^{-l}+\sqrt{2/(\pi r)}\ll q^{-1/4}.
~~~

The sum of the remaining weights $\binom{k}{r}\tau^r$ in this range is at most $\exp(0.06 q\ln q)$. Indeed with $X=q\ln q$ we have $\sum_{r\le X/100} X^r/r!\le100^{X/100}\exp(X/100)$. Thus the second range contributes at most $\exp(-0.19q\ln q+O(q))$.

Finally for $r\ge q\ln q/100$ we have $B r e^{-2l}\ge (Be^{10}/100)\ln q>110\ln q$. It follows that $\ln A(r)\le-l+q^{-100}$. Extending the binomial sum in this last estimate to all indices, and adding the term at zero and the two earlier estimates, gives

~~~math
 \frac{\ln Z_{q,n}(\tau)}n
       \le\frac1k\ln\left(
             1+e^{-q/10}
               +\exp\big(k(\ln(1+\tau)-qH)+q^{-99}\big)\right)
                    \qquad(0\le\tau\le\tau_*).                         \tag{4}
~~~

At $`\tau=\tau_*`$ this is $(\ln2+o(1))/k$. Use monotonicity below $`\tau_*`$ and, above it, the fact that $Z_{q,n}(\tau)/(1+\tau)^n$ decreases on $[0,1]$. Indeed every normalized factor in the Fourier integral is nonnegative and decreasing. This proves (1). For $`\tau\le\tau_*/2`$, the difference $`\ln(1+\tau_*)-\ln(1+\tau)`$ is at least $`\tau_*/4\ge qH/4`$. Substitution in (4) proves (2).

## The lower bound at large widths

Concatenating two separately returning supports and signings gives supermultiplicativity in width. Hence the limiting log per site exists, since $Z_{q,n}(\tau)\le(1+\tau)^n$. The empty support gives the lower bound zero on that limit.

For the other lower bound choose a table of independent uniform signs $\epsilon_{ij}$ and partition the binary words $b$ of width $n$ into fibers $C$ of the vector

~~~math
             \left(\sum_i \epsilon_{ij}b_i\alpha^i\right)_{j=1}^q .
~~~

By the [embedding count](when-the-abel-limit-commutes-with-growing-prime-size.md), each coordinate takes at most $\exp(nH+O_\alpha(\ln(n+1)))$ values, since its support is a translate of the ordinary binary support. As in the [Hamming distance estimate](the-exact-cap-at-a-fixed-abel-value-with-public-signs.md#a-polynomial-counting-disagreements), the matrix $K$ with entries $\tau$ to the power of the Hamming distance is positive semidefinite, with constant eigenvector of eigenvalue $(1+\tau)^n$. This follows by taking tensor powers of the two-by-two matrix with diagonal one and off-diagonal $\tau$. Therefore

~~~math
    2^{-n}\sum_C\mathbf 1_C^{\mathsf T}K\mathbf 1_C
       \ge (1+\tau)^n 2^{-2n}\sum_C |C|^2
       \ge (1+\tau)^n/\#\{C\}.
~~~

The sign average of the left side is $Z_{q,n}(\tau)$, by grouping word pairs by their disagreement set. Use the product bound on the number of fibers and pass to the limit at fixed $\alpha,q$. This gives $\ln(1+\tau)-qH$ as claimed.

## What this removes from the single-signing problem

Fix $\lambda>0$. For $0\lt\eta\lt1$ define

~~~math
 R=\min\left\{\frac1H,\frac{\ln(1/\eta)}{\eta}\right\},\qquad
 \mathcal A=\{U:P(U)\ge e^{-\eta|U|}\}.
~~~

For sufficiently small $H,\eta$ in terms of $\lambda$, uniformly at every width,

~~~math
 \boxed{\displaystyle
      0\le \frac1n\ln\sum_{U\in\mathcal A}
             (\lambda H/2)^{|U|} r_U
                     \ll H\exp(-c' R)}                               \tag{5}
~~~

for an absolute $c'>0$. Indeed choose $q=\lfloor R/4\rfloor$. As $H,\eta$ both tend to zero, $q\to\infty$, $qH\le1/4$ and $(q-1)\eta\le\ln(q/(2\lambda))$ eventually. To see the last inequality, $\ln x/x$ decreases for $x>e$, so $\eta q/\ln q$ is at most its value at $q=\ln(1/\eta)/(4\eta)$, tending to $1/4$. On $\mathcal A$ we have

~~~math
     (\lambda H/2)^{|U|}r_U
      =(\lambda H)^{|U|}P(U)
      \le \big(\lambda H e^{(q-1)\eta}\big)^{|U|}P(U)^q
      \le (\tau_*/2)^{|U|}P(U)^q .
~~~

Apply (2) and use the empty support for the lower bound. This proves (5).

In particular, along any sequence with $H\to0$, $N=nH\to\infty$ and $\ln Z_{1,n}(\lambda H)\ge\delta N$ for fixed $\delta>0$, all but an exponentially small **fraction of the weight** lies on supports satisfying

~~~math
       c_{\lambda,\delta}N\le |U|\le C_\lambda N,\qquad
       P(U)\lt e^{-\eta_{\lambda,\delta}|U|}
~~~

for some fixed positive constants. Choose $\eta_{\lambda,\delta}$ sufficiently small in (5) to bound its sum by $e^{\delta N/2}$ for all sufficiently small $H$. For the two size tails ignore $P(U)$ and bound the weight at size $u$ by $(\lambda N)^u/u!$. The sum through $bN$ for $0\lt b\lt\lambda$ is at most $(\lambda/b)^{bN}e^{bN}$, and the sum from $BN$ onward is at most $2^{-BN}e^{2\lambda N}$. Take $b$ sufficiently small and $B$ sufficiently large.

The remaining problem is to bound the combined weight of these supports with exponentially few successful signings relative to $2^{|U|}$.
