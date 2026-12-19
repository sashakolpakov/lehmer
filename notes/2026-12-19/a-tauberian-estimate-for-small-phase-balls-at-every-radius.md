# A Tauberian estimate for small phase balls at every radius

Take a finite list of steps $z_1,\ldots,z_N$ in an abelian group. Put Haar probability $m$ on the character group of the discrete subgroup they generate. Write $\chi(z_i)=e^{2\pi i\theta_i}$ and set

~~~math
    f_i=\sin^2(\pi\theta_i),\qquad F=\sum_i f_i,\qquad
    A(t)=-\ln\int e^{-tF}\,dm.
~~~

Let $r>0$ be the maximum number of sites on which all binary subset sums are distinct. For the integer relation lattice $\Lambda$ put

~~~math
   B_v=\min_{D\subseteq\Lambda}
              ((N-\mathop{\mathrm{rank}}D)v+\ln\det D),\qquad
   u=\ln\sqrt2,\qquad L(t)=u+\tfrac12\ln t .
~~~

We use Euclidean covolume on the real span of each sublattice, with $\det 0=1$. The constants are absolute.

**Theorem.** At every $t\ge1$,

~~~math
  \boxed{\begin{aligned}
            A(t)&=B_{L(t)}+O(r),
     \\ -\ln m\{F\le r/t\}&=B_{L(t)}+O(r).
  \end{aligned}}                                                       \tag{1}
~~~

The same additive error works even at radii tending to zero. No regular variation is required. The first line controls a Laplace transform. In the second line we recover the mass below a sharp cutoff, including a lower bound that needs control of the discarded tail.

## The original absolute exponential sum

For a prime $p$, take $z_i=x^{i-1}$ in the additive group of $\mathbb F_p$ with $x\ne0,1$. Here Haar measure is uniform on the $p$ frequencies $\xi$. Put

~~~math
      C(E)=\#\left\{\xi:
          \left|\sum_{i=0}^{N-1}\exp(2\pi i \xi x^i/p)\right|
                                                    \ge N-E\right\}.
~~~

For $1\le E\le r$ we obtain

~~~math
                \boxed{\displaystyle
              \ln\frac p{C(E)}=B_{L(r/E)}+O(r).}                      \tag{2}
~~~

In particular $E=1$ includes the [near-maximal count](../2026-12-14/one-order-interval-for-near-maximal-exponential-sums.md) at $N=\lfloor\log_2\lceil\log_2p\rceil\rfloor$. The determinant is on the powers at the given multiplier, with no choice of a polynomial lift. If $k_v$ is the codimension of the largest-rank minimizer at threshold $v$ and $h$ is the binary Shannon entropy, then

~~~math
      \ln\frac p{C(1)}
           = h+\int_u^{u+(\ln r)/2} k_v\,dv+O(r).                    \tag{3}
~~~

Thus above the ordinary entropy one pays for all the additional dimensions that persist as the threshold increases.

There is also a comparison without an additive loss in the exponent. For some absolute $c,C>0$,

~~~math
           c B_{L(r)}-C\le \ln\frac p{C(1)}
                              \le C B_{L(r)} .                       \tag{4}
~~~

Consequently the uniform positive exponent asks precisely for $B_{L(r)}\gg N$ in the same range. The proof does not establish this lower bound.

## Slopes and the upper bound on the transform

The function $v\mapsto B_v$ is a minimum of affine functions, one for each attainable rank. Its right derivative is $k_v$. At $v\ge u$ this is at most $k_u\ll r$ by the [codimension argument following (4)](the-entropy-of-a-short-block-of-larger-digits.md#a-lower-bound-on-the-negative-log-peak). In particular

~~~math
                0\le B_{L(at)}-B_{L(t)}\ll r\ln a
                                  \qquad(a,t\ge1).                    \tag{5}
~~~

Let $Z_i$ be independent differences of two independent Poisson variables of mean $t/4$. Fourier inversion gives $\Pr(\sum_i Z_i z_i=0)=e^{-A(t)}$. The characteristic function $e^{-tF}$ is nonnegative, so the largest probability is at zero. Hence $A(t)$ is at most the Shannon entropy of the sum.

For a largest-rank optimizer $D$ at $L(t)$ of codimension $k$, the [projection and Voronoi argument](../2026-12-18/retaining-the-lattice-cost-on-a-random-mask-of-the-ordinary-powers.md#upper-entropy-estimate) bounds this entropy by $\ln\det D+\tfrac k2\ln(Ct)$ for $t\ge1$. Indeed the projected vector has covariance $(t/2)I_k$, and adding independent uniform noise in its lattice Voronoi cell costs at most $k/12$ in second moment. The Gaussian entropy bound and the index of $D$ in its saturation give the stated estimate, including the immediate case $k=0$. Thus

~~~math
                       A(t)\le B_{L(t)}+Cr .                           \tag{6}
~~~

## An inequality for every distribution on frequencies

For any probability $Q$ of finite relative entropy $D(Q\Vert m)$ and $t\ge1$ we claim

~~~math
            B_{L(t)}\le D(Q\Vert m)+Cr+5t\,\mathbb E_Q F .             \tag{7}
~~~

Put $d_i=\mathbb E_Q f_i$, $v_i=\min(1,\max(t d_i,r/N))$, and $q_i=2\sqrt{t/v_i}$. Process the sites in increasing order of $v_i$, accepting each if the largest-rank minimizing lattice on the accepted set stays zero at threshold $u$. Let $I$ be the final set and $l=|I|\ll r$. Write $`D_I=\mathop{\mathrm{diag}}(1/q_j:j\in I)`$, let $M$ be the least-covolume sublattice of $D_I\Lambda_I$ of largest minimizing rank, and put

~~~math
             T=\sum_{i\in I}\ln q_i+\ln\det M .
~~~

Here $\Lambda_I$ denotes relations supported on $I$. The [rescaling argument](binary-entropy-up-to-the-size-of-a-dissociated-set.md#rescaling-the-relation-lattice) gives

~~~math
                B_{L(t)}\le T+ul+\tfrac18\sum_i v_i .                  \tag{8}
~~~

We detail the change in volume at this threshold. For each rejected $i$ the relation $e_i+b_i$ from that argument satisfies

~~~math
        \mathrm{dist}(D_I b_i,\mathrm{span}\,M)^2\le v_i/(4t),
~~~

since earlier sites have shrink factors at most $\sqrt{v_i/(4t)}$ and all factors are at most $1/2$. Scale every rejected coordinate by $1/\sqrt t$. Adjoining the scaled rows to $M$ multiplies its covolume by at most $t^{-(N-l)/2}\prod_{i\notin I}\sqrt{1+v_i/4}$. Let $`k=l-\mathop{\mathrm{rank}}M`$. Expanding back on this codimension-$`k`$ subspace multiplies volume by at most

~~~math
              t^{(N-l)/2}\prod_{i\in I}q_i\, t^{-k/2}.
~~~

Indeed each of the $k$ omitted factors in any maximal minor is at least $\sqrt t$. The last power cancels the extra $k(\ln t)/2$ in the objective. This proves (8).

For $`Z=\int\exp(-\sum_{i\in I}q_i^2 f_i)\,dm`$, the [wrapped Gaussian bound (5)](all-positive-renyi-orders-up-to-the-size-of-a-dissociated-set.md#two-scales-on-one-set-of-sites) gives $Z\le e^{-T+Cl}$. Jensen applied under $Q$ after dividing the integrand by the density of $Q$ gives

~~~math
      -\ln Z\le D(Q\Vert m)+\sum_{i\in I}q_i^2 d_i
                 \le D(Q\Vert m)+4l+4t\sum_i d_i .
~~~

In the last step use $q_i^2 d_i\le4$ when $td_i\le1$ and $q_i^2 d_i=4td_i$ otherwise. Since $\sum_i v_i\le r+t\sum_i d_i$, (8) proves (7).

## Removing the Laplace weight

Take $`dQ=e^{A(5t)-5tF}\,dm`$ in (7). The last term cancels the energy term in the relative entropy, so $B_{L(t)}\le A(5t)+Cr$. For $t\ge5$ use this at $t/5$ and apply (5). For $1\le t\le5$ use the [unit-scale bound (3)](all-positive-renyi-orders-up-to-the-size-of-a-dissociated-set.md#an-integral-on-the-character-group) at one, monotonicity and (5). Together with (6) this proves the first line of (1).

Write $`P=m\{F\le r/t\}`$. On this set the weight at $t$ is at least $e^{-r}$, giving $P\le e^{r-A(t)}$. In the reverse direction, for any $K>1$,

~~~math
         P\ge e^{-A(Kt)}-e^{-(K-1)r-A(t)} .
~~~

By the first line of (1) and (5), $A(Kt)-A(t)\le Cr(1+\ln K)$. Choose $K$ so large that $K-1>C(1+\ln K)+1$. The discarded term is then at most $e^{-r}$ times the first term. This proves the second line of (1).

The same estimate holds with $F\le c r/t$ for any fixed $c>0$ with an error constant allowed to depend on $c$. For $t\ge c$ use the second line at $t/c$ and (5). If $1\le t<c$ the upper bound on the mass follows from $e^{cr-A(t)}$, and the lower bound by inclusion.

## Allowing rotation of the common phase

The condition $F\le E/2$ implies the real part of the sum is at least $N-E$. For the converse let $\omega_i=\exp(2\pi i\xi x^i/p)$ and choose a unit complex number $\eta$ in the direction of their sum, arbitrarily when it vanishes. For a counted frequency,

~~~math
          \sum_i|\omega_i-\eta|^2\le2E,\qquad
          \sum_{i=0}^{N-2}|\omega_{i+1}-\omega_i|^2\le8E .
~~~

The second sum is four times $F$ on the first $N-1$ powers at frequency $(x-1)\xi$, which is again uniform. Its mass below $2E$ is at most $\exp(2tE-A_{N-1}(t))$ for $t=r/E$. Removing one site lowers $B_{L(t)}$ by at most $L(t)$ by padding the shorter optimizer with zero. This is $O(r)$ in the stated range. Thus (1) on the two words proves (2), using the constant-factor variant for the lower bound on the mass. The case $N=1$ is immediate. Integrating the slopes and applying the [binary entropy comparison (1)](binary-entropy-up-to-the-size-of-a-dissociated-set.md) proves (3).

Finally on any $r$ dissociated sites,

~~~math
  e^{-A(1)}\le\int\prod_{i\ \mathrm{selected}}
                   (1-(1-e^{-1}) f_i)\,dm
                    =\left(\frac{1+e^{-1}}2\right)^r .
~~~

The inequality uses the chord bound on $[0,1]$. In the product only the constant choices survive integration because a nonconstant selection would require a signed relation. Applying this to the first $N-1$ sites with at least $r-1$ dissociated positions and using the rotation estimate at $E=t=1$ gives $\ln(p/C(1))\ge c_0(r-1)-2$ for $c_0>0$. This absorbs the additive error in (2) in the lower estimate of (4). For the upper estimate use $B_{L(r)}\ge B_u\ge r(\ln 2)/2$ by the [binary support bound](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md).
