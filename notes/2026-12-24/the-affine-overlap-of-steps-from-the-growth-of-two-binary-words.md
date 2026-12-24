# The affine overlap of steps from the growth of two binary words

## The slope measured in the original prime group

Let $p>2^{n-1}$ be prime, let $x$ have order at least $n$ modulo $p$, and put

~~~math
 A_v=\sum_{i=0}^{v-1}\{0,x^i\},\quad A=A_n,\quad
 S_v=\ln|A_v|,\quad S=S_n,\quad s=S/n .
~~~

For a nonzero scalar $a$ write $`Z_a=\ln|A+aA|-S`$, where $aA$ denotes scalar multiplication. For integers $k\ge1$, $h\ge0$ use

~~~math
 \begin{aligned}
 D_{k,h}&=\{w:\text{for each }0\le i\le h,\text{ some progression of }
                  k+1\text{ terms with step }x^i w\text{ lies in }A\},
 \\ M_{k,h}(a)&=\max_b |\{w\in D_{k,h}:aw+b\in D_{k,h}\}|.
 \end{aligned}
~~~

Zero is allowed as a step. All starts can vary. In particular
$`D_{1,h}=\bigcap_{i=0}^h x^{-i}(A-A)`$.

First take [retained indices and near-minimizers](long-progressions-in-many-directions-in-the-original-binary-sums.md#one-set-of-starting-points-for-every-step). Thus $n=2^j$, the prime has $n$ bits, the minimum rate $`s_j`$ tends to zero, $`i^3s_i\ge j^3s_j`$ for $`j<i\le2j`$ and $`s\le(1+O(1/j))s_j`$. Let $d,H$ be the degree and log Mahler measure of the lifted unit. Put

~~~math
 X=S-nH,\qquad L=\ln(1/s),\qquad W=Xs^{1/3}/L,\qquad
 B=2S_{n/2}-S,\qquad \lambda=(S-B)/n .
~~~

**Theorem.** Uniformly in $a,k,h$ we have

~~~math
 \boxed{\displaystyle
            \ln M_{k,h}(a)\le(S-hH-d\ln k-Z_a)_++O(W).}             \tag{1}
~~~

For $k=1$ the following formulas use only ordinary counts in the prime group. Write $`D=D_{1,h}`$ and $`Y=(S-h\lambda)_+`$. Then

~~~math
 \boxed{\begin{aligned}
    \ln M_{1,h}(a)&=(Y-Z_a)_++o(B),
    \\ \ln|D+aD|&=Y+\min(Y,Z_a)+o(B).
 \end{aligned}}                                                     \tag{2}
~~~

In particular after all $n$ shifts one has $Y=B$. The increase on adding a scaled copy of the surviving set agrees, up to $o(B)$, with the increase on the original word truncated at $B$. This holds even for a scalar chosen after seeing all the steps.

There is an upper bound for a **single collision** as well. If $m=h+1\ge n$ and $`M_{k,h}(a)>1`$, then

~~~math
 \boxed{\displaystyle
    Z_a+d\ln k+(m-n)H\le \tfrac d2\ln(mn/d)+O(W).}                  \tag{3}
~~~

For example suppose $s\sim(9/4)(\ln\ln n/\ln n)^3$ and take fixed $t,\beta\ge0$ with $h=n+\lfloor tB/\lambda\rfloor$ and $k=n^{\beta+o(1)}$. If $`Z_a/B+t+2\beta\ge1+\epsilon`$ for fixed $\epsilon>0$, the map $(u,v)\mapsto v-au$ on $`D_{k,h}^2`$ is injective for all sufficiently large inputs. If $`Z_a/B+t+2\beta\le1-\epsilon`$, some fiber has at least $\exp(\epsilon B/2)$ pairs for all sufficiently large inputs, as shown below. The estimates do not exclude slow growth of the original word.

## Bounds without minimization

At every prime, without any small-rate hypothesis,

~~~math
               M_{k,h}(a)\,|A+aA|\le |A+A-A|^2 .                    \tag{4}
~~~

Choose one pair $(u,v)\in A^2$ per value of $v-au$, and fix $b$ attaining the maximum. Add $(w,aw+b)$ to the pair for each admissible $w$. The new value of the linear form recovers the old one, hence the pair and then $w$. Since $`D_{k,h}\subseteq A-A`$, the two new coordinates belong to $A+A-A$. Complementing bits shows $-A$ is a translate of $A$, proving (4).

Here is a version that also charges shifts and the progression length. Suppose $P$ is the minimal polynomial of an algebraic unit $\alpha$, with $P(x)=0\bmod p$, degree $d\le n/2$, log measure $H$, and

~~~math
                  (n+1)H+d\ln(4n)<\ln p.                           \tag{5}
~~~

Write $`U_v`$ for the first $v$ power columns in the integral power basis of $O=\mathbb Z[\alpha]$, $T$ for multiplication by $\alpha$, and

~~~math
 Z(v)=U_v[-1/2,1/2]^v,\qquad C_n=\ln\mathop{\mathrm{vol}}_d Z(n),
 \qquad g(v)=\tfrac12\ln\det(U_v U_v^{\mathsf T})\quad(v\ge d).
~~~

For every such input,

~~~math
 \begin{aligned}
 \ln M_{k,h}(a)
    &\le (2C_n-\ln|A+aA|-hH-d\ln k)_++O\big(d(1+C_n/n)\big),
 \\ M_{k,h}(a)>1,\quad m=h+1\ge d
   &\ \Longrightarrow\quad
       \ln|A+aA|+d\ln k+g(m)\le 2C_n+\tfrac d2\ln(32m)+O(d).
 \end{aligned}                                                       \tag{6}
~~~

For instance the [common lift at every prime](../2026-12-23/a-common-lift-through-the-saturation-width-from-two-ordinary-strides.md#choosing-the-recurrence-and-bounding-its-degree) gives $H\le s$ and $d\ll ns^{4/3}/L$ for small $s$. Thus (5) holds for all sufficiently large $n$ throughout $s\le(\ln n)^{-3/4}$. We retain $`C_n`$ in (6) outside the minimizing regime.

## Counting pairs by a lattice of relations

Assume (5). Binary readings lift uniquely to $O$ since the absolute norm of a nonzero polynomial value at $\alpha$ of degree at most $n$ and coefficient one-norm at most $4n$ is at most $`e^{nH}(4n)^d<p`$. Reduction to zero would imply divisibility of this norm by $p$. The same test lifts the consecutive identities in a progression and the relations between first differences on successive shifts. In detail, for $`w\in D_{k,h}`$ let $z(w)$ be the difference of the first two lifted terms for step $w$, in the order second minus first. This is independent of the witnessing progression. Every $k\alpha^i z(w)$ for $0\le i\le h$ is a difference of lifted binary readings, by applying the test one step at a time. In particular $z(w)$ reduces to $w$.

Let $`M_v`$ be the [Lewis matrix](deleting-an-interval-from-the-ordinary-subset-sums.md#comparing-volumes-after-a-deletion) of $`U_v`$ and write $`M=M_n`$, $\ell(M)=\tfrac12\ln\det M$. Explicitly the matrix at width $v$ minimizes $`\ell(\sum_i u_i u_i^{\mathsf T}/w_i)+\tfrac12\sum_i w_i`$ over positive weights on the power columns $`u_i`$, and equals the matrix inside $\ell$ at the minimizing weights. The weights sum to $d$. In coordinates normalized by $M^{-1/2}$ the body $Z(n)$ has radius at most $\sqrt d$ and volume between $1$ and $e^{O(d)}$, by the [normalized minor argument in (14)](deleting-an-interval-from-the-ordinary-subset-sums.md#a-choice-between-two-counts). In particular $`\ell(M)\le C_n`$.

In $O^2$ use the lattice

~~~math
      \Gamma=\{(u,v):v-au=0\bmod p\},\qquad
                    Q=M^{-1}\oplus M^{-1},
~~~

where reduction means evaluation at $x$. For a positive matrix $R$ write $`\det_R J`$ for the covolume of a lattice $J$ in the metric of squared norm $v^{\mathsf T}Rv$. For **every** sublattice $J\subseteq\Gamma$,

~~~math
                 \ln|A+aA|\le 2\ell(M)+\ln\det_Q J+O(d).            \tag{7}
~~~

Indeed attach an ordinary half-open unit cube to one lifted pair per value of $v-au$. These cells are disjoint modulo $J$ and fit inside a translate of $2Z(n)\times 2Z(n)$ by the first $d$ power columns. Normalize by $Q^{1/2}$ and project off the span of $J$. The projected volume is at most $e^{O(d)}$ by the ball volume formula, and the volume on each fiber modulo $J$ is at most $`\det_Q J`$. Undo the change of coordinates.

Set $\mathcal T=T\oplus T$. This preserves $\Gamma$ in both directions. Every exterior power in metric $Q$ has norm at most $`e^{O((C_n+d)/n)}`$. Indeed the Lewis minima $`\phi_v=\ell(M_v)+d/2`$ are nondecreasing and concave for $v\ge d$, and $`\phi_d\ge0`$. Both $`M_n`$ and $`T M_n T^{\mathsf T}`$ are dominated by $`M_{n+1}`$ by monotonicity under adding columns. Thus the log of the product of singular values of $T$ above one is at most $`\phi_{n+1}-\phi_n\ll(C_n+d)/n`$ in metric $M^{-1}$. This follows by comparing $`M_n^{-1/2}T M_nT^{\mathsf T}M_n^{-1/2}`$ to $`M_n^{-1/2}M_{n+1}M_n^{-1/2}`$, whose eigenvalues are at least one. The exterior bound follows on the product as well.

Consider the metric

~~~math
           Q_{k,h}=k^2\big(Q+(\mathcal T^h)^{\mathsf T}Q\mathcal T^h\big).
~~~

It has the same exterior bound up to an absolute factor in the exponent, by restriction to the invariant graph in two copies of the product space. We use the [invariant span argument and Gaussian estimate (13)](deleting-an-interval-from-the-ordinary-subset-sums.md#from-invariant-subspaces-to-every-lattice). In either metric the minimum log covolume among sublattices of $\Gamma$, allowing zero, is attained within $`O(d(1+C_n/n))`$ by a saturated invariant one. Here saturation is in $\Gamma$. Indeed add successive translates of a minimizer until its span stabilizes, then saturate. Submodularity of log covolume bounds each increase by the log exterior bound, and at most $2d$ steps are needed.

Each nonzero invariant rational subspace is a vector space over $\mathbb Q(\alpha)$, hence has dimension $d$ or $2d$. On such a subspace $\mathcal T^h$ has product of expanding eigenvalue moduli at least $e^{hH}$. The corresponding product of singular values above one is at least this large by the spectral radius of an exterior power. It follows that

~~~math
     \ln\det_{Q_{k,h}} J\ge \ln\det_Q J+d\ln k+hH
~~~

for every nonzero invariant $J$. Apply (7). In a fiber counted by $`M_{k,h}(a)`$ subtract one fixed lifted pair from all the others. The resulting points of $\Gamma$ are distinct and have squared $`Q_{k,h}`$ norm at most $64d$ by the endpoint differences at shifts zero and $h$. The Gaussian estimate at threshold zero and fixed small width bounds their log count by minus the minimum log covolume plus $O(d)$. This proves the first line of (6).

If two different pairs survive, take their lifted difference $(u,v)$ with $u\ne0$. The map $z\mapsto(uz,vz)$ sends $O$ injectively into $\Gamma$. Its image $J$ has rank $d$. Apply this map to $`U_m`$ and multiply by $k$. Each column has squared $Q$ norm at most $32d$ by the same differences at its own shift. Thus the product of the $d$ nonzero singular values in normalized coordinates is at most $(32m)^{d/2}$. The same product is $`k^d\det_Q J\,e^{g(m)}`$ by using the image of the power basis. Combining with (7) proves the second line of (6).

## Retained lengths and the matching lower bound

Return to the retained hypotheses. Here $`C_n=S+O(W)`$ by the [identity-image comparison (3)](the-affine-minimum-at-logarithmic-precision.md#the-uniform-estimate), and $d\ll W=o(X)$, $H\sim s$, $X\ll S/j$, $d\ln n=o(S)$. Thus (5) holds and (6) gives (1). For $m\ge n$ we have

~~~math
   g(m)\ge g(n)+(m-n)H,\qquad
   g(n)\ge C_n-\tfrac12\ln\binom nd .
~~~

The first inequality follows by nondecreasing shift excess, and the second by Cauchy–Schwarz on the absolute minors. This proves (3).

The [two losses estimate (2)](../2026-12-23/the-loss-on-both-sides-of-a-retained-length.md#two-counts-from-the-same-multiplier) gives $B\sim X$ and $\lambda=H+o(X/n)$. We have $`\ln |D_{1,h}|=Y+o(X)`$ by [the full shift count (7)](long-progressions-in-many-directions-in-the-original-binary-sums.md#what-survives-a-full-word-of-shifts). The same argument below works with $Y$ replaced by

~~~math
                   Y_k=(S-h\lambda-d\ln k)_+
~~~

whenever $`\ln |D_{k,h}|=Y_k+o(X)`$. In particular this holds at the leading rate for the stated $t,\beta$ by (8) there. The replacement of $H$ by $\lambda$ in positive parts costs $o(X)$ uniformly, since both parts vanish when $h\ge 3n/2$. For the rest of the proof write $`Y_k`$ and assume this estimate on $`D_{k,h}`$. Counting pairs and using (1) already gives

~~~math
        \ln|D_{k,h}+aD_{k,h}|\ge 2Y_k-(Y_k-Z_a)_+-o(X),
~~~

since these sets of steps are symmetric.

For the reverse inequality we need the growth of the Lewis matrices through width $n+h$. For $0\le h\le3n/2$ we have

~~~math
                      \ell(M_{n+h})-\ell(M_n)\le hH+o(X).            \tag{8}
~~~

Indeed at $v=n,2n$, $`\ell(M_v)=S_v+O(W)`$ by the normalized volume estimate and the identity-image comparison, using exact lifting through width $2n$ by the same norm test. Also $`S_{2n}=S+nH+o(X)`$ by the two losses estimate. For any $v\ge d$ and integer $l\ge0$ we have $`\ell(M_{v+l})-\ell(M_v)\ge lH`$. Indeed $`M_{v+l}`$ dominates both $`M_v`$ and $`T^l M_v(T^l)^{\mathsf T}`$. Conjugating by $`M_v^{-1/2}`$ shows that its normalized ordered eigenvalues dominate both one and the squared singular values of $`M_v^{-1/2}T^l M_v^{1/2}`$ at the corresponding indices. The product of the singular values above one is at least $e^{lH}$ by the exterior spectral radius. For $h\le n$ subtract this lower bound in logarithms from $n+h$ to $2n$. For $h>n$ use concavity of $`\phi_v`$ after $2n$. This proves (8).

Let $J$ now be a saturated invariant lattice within $O(d)$ of the minimum log covolume in $\Gamma$ for metric $Q$. If $`S-Z_a`$ is larger than a sufficiently large constant times $W$, the minimum is negative by more than this error. To see this, a largest fiber of $A^2$ under $v-au$ has at least $`e^{S-Z_a}`$ members. Its differences from a fixed lifted pair lie in $\Gamma$ in a ball of radius $O(\sqrt d)$, so the Gaussian estimate gives

~~~math
                   \ln\det_Q J\le -S+Z_a+O(d).
~~~

The full lattice $\Gamma$ has log covolume $\ln p-2\ell(M)>0$, since its index is $p$. Hence in the indicated case $J$ has rank $d$.

For rank $d$, the log increase in covolume on $J$ from $Q$ to $`Q_{1,h}`$ is at most $hH+o(X)$. In one copy of the power space the increase is

~~~math
  \tfrac12\ln\det\left(1_d+
         M_n^{1/2}(T^h)^{\mathsf T}M_n^{-1}T^h M_n^{1/2}\right)
                   \le \ell(M_{n+h})-\ell(M_n)+\tfrac d2\ln 2 .
~~~

Here $`1_d`$ is the identity. Use equality of the two determinants with the rectangular factors exchanged, and $`M_n+T^hM_n(T^h)^{\mathsf T}\preceq2M_{n+h}`$ by monotonicity for the two included lists. By (8) the full product space therefore costs at most $2hH+o(X)$. Its quotient by the span of $J$ costs at least $hH$. Indeed taking the infimum over lifts of a quotient vector in the two squared norms is at least the sum of their separate infima. The quotient action is again one copy of multiplication by $\alpha$, so its expanding eigenvalues give the stated bound. Subtracting the quotient cost gives the claim. Consequently

~~~math
               \ln\det_{Q_{k,h}}J\le -S+Z_a+hH+d\ln k+o(X).
~~~

The rank-$`d`$ lattice has at least $`\exp(-\ln\det_{Q_{k,h}}J-O(d))`$ points in its ball of radius $2\sqrt d$. In orthonormal coordinates average the number of points in translates of the unit cube over a fundamental domain and subtract one point of a largest translate. Take one lifted pair per value of $v-au$ on $`D_{k,h}^2`$ and add these lattice points to each representative. The resulting sets are disjoint by reduction and lie in a ball of radius $O(\sqrt d)$ for $`Q_{k,h}`$. The whole lattice $O^2$ has minimum log covolume at least $`-2Y_k-o(X)`$ there. Indeed the same invariant span argument applies and any nonzero invariant subspace has one or two copies of the field. In metric $Q$, a rank-$`d`$ invariant lattice has log covolume at least $`-\ell(M_n)`$ by projecting to either nonzero component, and the full rank has lower bound $`-2\ell(M_n)`$. Each copy costs at least $hH+d\ln k$ on changing the metric.

The Gaussian upper bound on this whole ball now gives

~~~math
                 \ln|D_{k,h}+aD_{k,h}|
                         \le 2Y_k-(Y_k-Z_a)_++o(X),
~~~

using the trivial pair count when $`Y_k\le Z_a`$ or $`S-Z_a=O(W)`$, and also when $h\ge3n/2$. This proves the sum formula. The largest fiber is at least the mean and (1) supplies the reverse inequality. Taking $k=1$ proves (2).

Finally at the leading rate $\ln d\sim\ln n$, $B\sim(d/2)\ln n$ by [the leading comparison](long-progressions-in-many-directions-in-the-original-binary-sums.md#ruling-out-a-last-nonzero-direction). Thus in the example following (3), $`Y_k=(1-t-2\beta)_+B+o(B)`$. The fiber formula proves the lower assertion there, while (3) proves injectivity above the threshold. The behavior at equality remains open.
