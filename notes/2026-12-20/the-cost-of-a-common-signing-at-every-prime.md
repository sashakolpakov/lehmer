# The cost of a common signing at every prime

Take any list of $n$ elements $g_i$ in an odd prime cycle or a torsion-free abelian group. Let $A$ be an $h$ by $n$ matrix of independent fair bits. Write

~~~math
 \begin{aligned}
       Y(x)&=\sum_i g_i x_i,\qquad
       Y_A(x)=\left(\sum_i A_{ji}g_i x_i\right)_{1\le j\le h},
     \\ R_h&=\Pr_A\big(\exists\,\sigma\in\{-1,1\}^n:
                                              Y_A(\sigma)=0\big).
 \end{aligned}
~~~

Every position must have a sign. For independent fair bits $X_i$ let $p_y=\Pr(Y(X)=y)$, and define the ordinary Rényi entropy and relation cost

~~~math
 \begin{aligned}
       H_{h+1}&=-\frac1h\ln\sum_y p_y^{h+1},\qquad s=\frac{\ln2}h,
   \\ B_s&=\min_{M\subseteq\Lambda}
            \big(\ln\det M+s(n-\mathop{\mathrm{rank}} M)\big),
             \qquad \Lambda=\{z\in\mathbb Z^n:Y(z)=0\}.
 \end{aligned}
~~~

Determinants are covolumes in the real span, including $\det 0=1$. Set $\eta_h=(\ln\ln h)/\ln h$ for $h$ sufficiently large.

## A probability from two entropies

Uniformly over all lists, for $h$ sufficiently large,

~~~math
    \boxed{\displaystyle
      h(H_{h+1}-B_s)-C n\eta_h
                \le -\ln R_h \le h(H_{h+1}-B_s)
                         +C\left(n\eta_h+\frac{hH_{h+1}}{\ln h}\right).}      \tag{1}
~~~

One can replace $h B_s$ here by the expected Shannon entropy of the joint readings $Y_A(X)$ for a given matrix, averaged over $A$. This follows from the [largest fiber theorem](random-binary-masks-recover-the-lattice-cost-for-every-list.md#the-largest-fiber) and its moment bound below. Thus, on the scale $h H_{h+1}=O(n)$, the cost of finding a common signing is the difference between $h$ times the Rényi entropy of the unmasked binary sum and the entropy in the combined observations, to within $o(n)$ as $h\to\infty$.

For a uniform $k$-set with $k/n$ bounded away from zero we give a [formula on the full list](#a-typical-prescribed-support) requiring no determinant computation on the random subset.

## Counting all successful signings

Let $N$ be the number of successful signings. Introduce $h+1$ independent rows of uniform signs $E_{ji}$, $0\le j\le h$, and put $A_{ji}=(1-E_{0i}E_{ji})/2$ for $j\ge1$. This gives exactly the required matrix distribution. Changing $\sigma_i$ to $\sigma_i E_{0i}$ bijects its solutions with signings for which

~~~math
             \sum_i E_{ji}\sigma_i g_i
                     \quad\text{has the same value for all }0\le j\le h .
~~~

For a fixed signing these readings are independent with the ordinary binary probabilities up to translation and doubling. Doubling is injective. In particular

~~~math
            \mathbb E N=2^n C_F,\qquad C_F=\sum_y p_y^{h+1}=e^{-hH_{h+1}}.
                                                                          \tag{2}
~~~

Use $F$ for the full list and $C_I$ for the same sum of powers of the binary probabilities on a subset $I$.

Write $D=n\ln2-h B_s$ and $r=\lceil\ln h\rceil$. For any fixed matrix $N$ is bounded by the largest binary fiber, by writing $\sigma=2x-1$ and using injectivity of doubling. The [anchor moment estimate](random-binary-masks-recover-the-lattice-cost-for-every-list.md#charging-each-branching-level) bounds the $`r`$th moment of this largest fiber by $\exp(rD+O(rn\eta_h))$, since summing over the $2^n$ anchors adds only $n\ln2$ to the logarithm. This estimate and Jensen also bound the expectation of the log largest fiber by $D+O(n\eta_h)$, as needed for the Shannon assertion.

By Hölder,

~~~math
             \mathbb E N\le R_h^{1-1/r}(\mathbb E N^r)^{1/r}.
~~~

Substituting (2) proves the upper bound on $-\ln R_h$ in (1). It also gives the coarse bound $-\ln R_h\le hH_{h+1}$ directly from $N\le 2^n$ and (2).

## Counting the possible differences on the active sites

Take a minimizer $M$ of largest rank in $B_s$ and write $U$ for its active sites, $V=F\setminus U$ and $k=|U|-\mathop{\mathrm{rank}}M$. Regard $M$ as a lattice in $\mathbb Z^U$. Let $M_0$ be its saturation in these coordinates, $D_0=\det M_0$, and let $\pi$ be projection onto the orthogonal complement of its span. By [the active estimate and the entropy bound](random-binary-masks-recover-the-lattice-cost-for-every-list.md#the-deterministic-side),

~~~math
          hk\ll n/\ln h,\qquad
          -\ln C_U\le h(\ln\det M+O(k))\le C_1 n .                    \tag{3}
~~~

The second inequality uses monotonicity of Rényi entropy and the Shannon bound on the active positions. In particular $C_F\ge C_U C_V$ since agreement separately on the two parts suffices for full agreement.

Consider any $h+1$ integer vectors $z_0,\ldots,z_h$ on $U$ such that

~~~math
                     \sum_{j=0}^h\|\pi z_j\|^2\le C_2 n
~~~

for a fixed constant $C_2$. Let $\mathcal D(C_2)$ be the set of all vectors of reading differences $(Y(z_j)-Y(z_0))_{1\le j\le h}$ so obtained, padding by zero on $V$. We claim

~~~math
                 \ln|\mathcal D(C_2)|\le h\ln\det M+O_{C_2}(n\eta_h).  \tag{4}
~~~

Indeed $\pi\mathbb Z^U$ is a lattice of rank $k$ and determinant $1/D_0$. Project $h+1$ copies off the common diagonal subspace by subtracting the row average. This gives a lattice of dimension $hk$ with determinant

~~~math
                          D_0^{-h}(h+1)^{-k/2}.
~~~

To see this, subtract the zeroth row first, which leaves the same projection. On the last $h$ rows with the first fixed to zero, the Gram matrix of the projection in each direction is $I_h-\mathbf1\mathbf1^{\mathsf T}/(h+1)$ of determinant $1/(h+1)$.

For $k>0$, a fundamental cell for this lattice is the image of $h$ copies of the centered Voronoi cell of $\pi\mathbb Z^U$, adjoining a zero row first. Under uniform measure on this cell the second moment is at most $hk/12$ by the projected cube argument used in (3). At least half its volume is within radius $\sqrt{hk}$ of zero. Translate this part by all lattice points in the ball of radius $\sqrt{C_2 n}$. The translates have disjoint interiors, and are contained in a ball of radius $O_{C_2}(\sqrt n)$. The standard ball volume bound gives at most

~~~math
              2D_0^h(h+1)^{k/2}
                           \left(\frac{C_3 n}{hk}\right)^{hk/2}
~~~

points, with $C_3$ depending on $C_2$. The log of the extra factors beyond $D_0^h$ is $O_{C_2}(n\eta_h)$ by (3). For a fixed point all $h$ projected differences are fixed, so the original differences give at most $[M_0:M]^h$ reading vectors. This proves (4), also for $k=0$ using just the index.

## Using the differences without conditioning the fresh rows

For each fixed signing on $U$, write $z_j=(E_{ji}\sigma_i)_{i\in U}$. The probability of

~~~math
                     \sum_{j=0}^h\|\pi z_j\|^2>L n                    \tag{5}
~~~

is at most $\exp(-Ln/4)2^{(h+1)k/2}$. Indeed for a standard Gaussian $G$ on the range of $\pi$,

~~~math
    \mathbb E_z e^{\|\pi z\|^2/4}
      =\mathbb E_{G,z} e^{\langle G,z\rangle/\sqrt2}
      \le\mathbb E_G e^{\|G\|^2/4}=2^{k/2}
~~~

by the bound on the hyperbolic cosine. Multiply over rows and apply Markov's inequality.

For independent copies of any discrete reading law with masses $w_y$, the probability of any specified vector of differences from row zero is at most $\sum_y w_y^{h+1}$, by Hölder on $h+1$ translates. For each fixed full signing, condition on the rows on $U$. The chance that the readings on $V$ make it successful is therefore at most $C_V$. A union bound over all signings shows that the probability of any successful signing satisfying (5) is at most

~~~math
       2^n e^{-Ln/4}2^{(h+1)k/2} C_V\le C_F
~~~

for a sufficiently large absolute $L$, by (3). This treatment of the exceptional event works even if $C_F$ is much smaller than $e^{-n}$.

For a successful signing outside (5), its readings on $V$ have differences in $-\mathcal D(L)$. Fix just the signs on $V$ and impose this last event on the outside rows. Add **fresh independent** uniform sign rows on $U$. With probability at least one half their total squared projected norm is at most $Ln$, by the same estimate. On this event the combined differences belong to $\mathcal D(4L)$, by subtracting an integer witness for the outside differences and using the triangle inequality. Unconditionally these combined readings are independent full sign readings. Thus the outside event has probability at most $2|\mathcal D(4L)|C_F$ by the translate bound above.

Only the $2^{|V|}$ choices of outside signs need to be counted. This gives

~~~math
   R_h\le C_F\left(1+2^{|V|+1}|\mathcal D(4L)|\right)
                 \le C_F\exp\big(hB_s+O(n\eta_h)\big)
~~~

because $|V|\ln2+h\ln\det M\le hB_s$. The additive constant from the sum can be absorbed when $n\eta_h\ge1$. When $n\eta_h<1$, the rank $k$ vanishes for sufficiently large $h$ by (3), and $\ln\det M\le n(\ln2)/h<\ln\sqrt2$ forces $\det M=1$. Thus $M$ is the coordinate lattice on $U$ by Cauchy–Binet, all active readings are zero and the direct union bound $R_h\le2^{|V|} C_F$ suffices. This finishes (1).

## A typical prescribed support

For $I\subseteq F$ put $B_t(I)$ for the same variational cost on that sublist. Let $K$ be a uniform $l$-subset with $q=l/n$ and let $h,n\to\infty$. We claim, in probability over $K$,

~~~math
                      h B_s(K)=h B_{qs}(F)+o(n).                     \tag{6}
~~~

This holds on **every** list in our setting. For the upper bound use a minimizer on $F$ at $qs$ with active set $U$ and active codimension $k$. We may assume $q$ is bounded below, since both sides are at most $qn\ln2$ otherwise along any subsequence with $q\to0$. The case $q=1$ is immediate. Intersect the minimizing lattice with the coordinate subspace on $K$. This reduces the rank by at most $|U\setminus K|$ and does not increase the covolume, since the lost orthogonal quotient projects onto an integer lattice by a contraction. Hence

~~~math
            h B_s(K)\le h\ln\det M+(\ln2)(k+|K\setminus U|)
                        \le h B_{qs}(F)+o(n)
~~~

in probability, using (3) at $qs$ and concentration on the fixed set $U$.

For the reverse inequality use the [moment proof for binary masks](random-binary-masks-recover-the-lattice-cost-for-every-list.md#recording-the-columns-that-restrict-the-other-choices). Take $r=\lceil\ln h\rceil$. Extend every difference array on $K$ by zeros on $F\setminus K$, with cutoff $W_F\le e^{-rn\ln2/h}$ as in that proof. All records use $O(n/(\ln h)^3)$ sites. Even allowing every column from $`\{-1,0,1\}^r`$ there gives only $\exp(o(n))$ records, by the binomial estimate. At every unrecorded site use the full list of ternary columns of defect at most $\tau$ to define the branching sets $U_j$, independently of the anchor and of $K$. There are at most $r$ sets per record.

When $\ln r=o(n)$, a uniform $K$ satisfies $|K\cap U_j|=q|U_j|+o(n)$ simultaneously on all these sets in probability by the [balance argument](the-number-of-random-equations-needed-to-separate-the-powers.md#supports-balanced-on-the-recorded-sets). When the record size bound is below one only the empty record occurs. For that record, at every level the branching set consists exactly of the sites with $g_i=0$, since any nonzero coefficient $\pm1$ at a nonzero site gives defect one under Haar measure. Thus the same conclusion holds without any comparison of the growth of $h$ and $n$.

At each fixed anchor there are at most $2^{\sum_j |K\cap U_j|}$ arrays per record, since the actual digit options on $K$ are binary and the other positions are forced. The entropy charge in the moment proof uses $D=2$ for the enlarged ternary lists and the full sets $U_j$ at threshold $qs$, giving a contribution per array bounded by

~~~math
            \exp\left(-h\sum_j B_{qs}(U_j)+O(rn\eta_h)\right).
~~~

As $B_{qs}(F)\le B_{qs}(U_j)+qs(n-|U_j|)$, the log moment is at most $r(l\ln2-hB_{qs}(F))+o(rn)$ even after summing over all anchors. Thus for each balanced $K$ some matrix has negative log peak at least $hB_{qs}(F)-o(n)$. The deterministic entropy upper bound for the sublist $K$ is $hB_s(K)+O(n/\ln h)$. This proves (6).

## The prime cycle without selecting a special input

Let $F$ consist of $1,x,\ldots,x^{n-1}$ at any odd prime, with $x\ne0$. Put $B=B_u(F)$ with $u=\ln\sqrt2$. Suppose $h,n\to\infty$ and $hB=O(n)$. For a uniform $l$-set $K$ with $q=l/n$ bounded away from zero, let $R_h(K)$ be the probability over the masks of a common signing supported **exactly** on $K$. Then in probability over $K$,

~~~math
            \boxed{\displaystyle
               -\ln R_h(K)=h\big(B-B_{q\ln2/h}(F)\big)+o(n).}         \tag{7}
~~~

For $K=F$ this is deterministic. No degree, spacing or lift hypothesis is needed.

Indeed $B/n\to0$, so the [entropy and retention bounds (1)–(2)](../2026-12-18/retaining-the-lattice-cost-on-a-random-mask-of-the-ordinary-powers.md) give $H_{h+1}(K)=B+o(B)$ in probability. To see this explicitly, first take an independent thinning of density half a fixed lower bound on $q$. Its negative log peak is at least $B-o(B)$ in expectation, and is bounded above by the full negative log peak $B+o(B)$ by convolution. Thus the bound holds in probability. Couple the thinning and $K$ by taking initial segments of one random ordering. With probability tending to one the thinning lies inside $K$. Both negative log peak and Shannon entropy increase under addition of independent digits, so the two bounds on the full list and the thinned list squeeze the claimed entropy. Apply (1) to $K$ and then (6).

Two ranges of (7) take a particularly simple form. Write $a=hB/n$. Uniformly for fixed positive lower bounds on $q$ and fixed upper bounds on $a$,

~~~math
   -\frac1n\ln R_h(K)=
     \begin{cases}
           o(1),& a\le q\ln2/4,
        \\ a-q\ln2+o(1),& a\ge 2q\ln2.
     \end{cases}                                                      \tag{8}
~~~

In the first range the [full-interval estimate (7)](../2026-12-18/retaining-the-lattice-cost-on-a-random-mask-of-the-ordinary-powers.md#integrating-the-deletion-estimate) gives $B_{4B/n}(F)=B-o(B)$, and the tested threshold is at least $4B/n$. In the second range the [first slope estimate (10)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-first-change-of-slope-at-the-original-multiplier) gives minimum log covolume per rank at least $(1-o(1))B/(2n)$. Thus the cost at $q\ln2/h$ is $nq\ln2/h-o(n/h)$ by testing zero for the upper bound and using the minimum slope on each nonzero lattice for the lower bound. The estimates at both endpoints follow as well.

### A fixed number of rows

For the original question impose $n=\lceil\log_2 p\rceil$ and $\mathop{\mathrm{ord}}_p(x)\ge n$. It suffices to prove that for some fixed $h$ and $\epsilon>0$, $R_h(F)\le e^{-\epsilon n}$ at every sufficiently large input. Conversely this assertion follows from uniform exponential growth. Indeed writing $A_0=-\ln\max_y p_y$ and $S$ for the log number of ordinary binary sums, the [peak and support comparison](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) gives $A_0\le S\le96 A_0$. Moreover

~~~math
               e^{-hA_0}\le R_h(F)\le 2^n e^{-hA_0}.
~~~

For a fixed signing the one-row probability is the binary probability of the sum of the sites with negative sign, by complementing the bits there. Choose a most probable sum for the lower bound and sum over signings for the upper bound. These elementary inequalities alone leave a gap of $n\ln2$ in the exponent. Formula (7) identifies the actual correction throughout the range where the two terms can compete. The uniform fixed-row bound remains open.
