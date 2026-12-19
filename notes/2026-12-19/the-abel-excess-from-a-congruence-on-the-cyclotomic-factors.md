# The Abel excess from a congruence on the cyclotomic factors

There is a formula for the correction to the straight line in the four-digit problem. Its variables live entirely on the cyclotomic factors of the auxiliary polynomial. The irreducible factor fixes the linear term and enters the metric and the congruence. The number of input pairs gives an upper bound. At the first crossing the linear term cancels from the Abel average. Two endpoint counts determine the correction for the upper bound up to the dimension error.

## Statement

Assume failure of uniform growth and take the [selected near-minima](all-short-strides-at-one-near-minimum-in-the-original-prime.md#the-finite-conclusion). Let $B$ be the binary sums on the first $n=2^j$ powers of the selected multiplier $y$ at the original prime. Write

~~~math
 \begin{aligned}
   &S=\ln |B|,\quad \rho=S/n,\quad T=\ln(1/\rho),\quad
                Q=2S-\ln|B+y^n\cdot B|,
   \\ &\Xi=d+Q\rho/T,\qquad \Delta=d+Q\rho+\sqrt{dQ\rho T},
 \end{aligned}
~~~

where $d$ is the degree of the lifting unit $\beta$ with minimal polynomial $P$. Use the [dimension estimate (5)](the-dimension-cost-at-the-four-digit-crossing.md#enlarging-the-test-primes-in-the-volume-estimate) for $G=P$. It gives $J=PC$ with $C$ a product of cyclotomic polynomials, possibly with repetitions. Set

~~~math
       h=\deg C\ll\Delta/T,\qquad k=d+h\ll\Xi,\qquad
       \Lambda=\mathbb Z[Z]/(J),\quad W=\mathbb Z[Z]/(C),\quad M=PW .
~~~

If $C=1$, take $W=M=0$. Otherwise $[W:M]=|\mathrm{Res}(P,C)|$. Give $\Lambda$ its width-$`n`$ Lewis metric. On $W_{\mathbb R}$ use two Euclidean norms,

* $`\|\cdot\|_0`$ is the quotient norm under reduction modulo $C$.
* $`\|\cdot\|_1`$ is the norm of the unique real lift with zero reduction modulo $P$.

The second lift exists by coprimality over the rationals. Thus $`\|\cdot\|_0\le\|\cdot\|_1`$. Denote the respective dual norms by $`\|\cdot\|_{0,*},\|\cdot\|_{1,*}`$. The dual lattices $`W^*\subseteq M^*`$ are the integral linear forms on the indicated lattices, in the same dual vector space.

For coprime integers $a\ge b\ge1$ put $c=(a^2+b^2)^{1/2}$. Define the finite counts

~~~math
 \begin{aligned}
 H_0&=\#\{\xi\in M^*:\|\xi\|_{1,*}\le\sqrt h\},
 \\ H(a,b)&=\#\left\{(\xi,\eta)\in(M^*)^2:
   \begin{array}{l}
     a\xi-b\eta\in W^*,
     \\ \|b\xi+a\eta\|_{1,*}^2+\|a\xi-b\eta\|_{0,*}^2\le 2hc^2
   \end{array}\right\},
 \\ D(a,b)&=\ln H_0-\ln H(a,b).
 \end{aligned}                                                       \tag{1}
~~~

For $h=0$ both counts are one. The congruence in (1) is an equality in the finite group $`M^*/W^*`$. For $b=1$ it reads $\eta=a\xi$ there.

**Theorem 1.** Uniformly in the coprime pair,

~~~math
 \boxed{\begin{aligned}
       -O(\Xi)\le D(a,b)&\le\ln H_0\ll\Delta,
       \\ \ln|b\cdot B+a\cdot B|-S
             &=\min\{S,d\ln c+D(a,b)\}+O(\Xi).
 \end{aligned}}                                                      \tag{2}
~~~

The second line holds at the original prime for $d\ln(3+a)\le n/4$, and on the binary sums in $\mathbb Z[\beta]$ for every such pair without a size restriction. In particular the change from the line when the pair count has yet to saturate is the log loss in (1) up to $O(\Xi)$.

**Theorem 2.** Write $f(l)=\ln|B+2^l\cdot B|-S$, $`m=\min\{l\ge1:f(l)\ge S/2\}`$, $N=2m$ and $z=1-1/N$. Put $D_l=D(2^l,1)$. Then the [truncated Abel average](one-abel-average-controls-every-smaller-dilate-of-a-binary-sumset.md) satisfies

~~~math
 \boxed{\begin{aligned}
 A_N&=\frac1N\sum_{l=1}^{N-1}z^{l-1}\left(f(l)-\frac lN f(N)\right)
    \\ &=\frac1N\sum_{l=1}^{N-1}z^{l-1} D_l
            -(1-2/e)\min\{2D_m,D_N\}+O(\Xi).
 \end{aligned}}                                                      \tag{3}
~~~

Thus, for example, $A_N/\Xi\to\infty$ would force $\ln H_0/\Xi\to\infty$ as well as a large weighted loss. Retaining the minimum in (3) accounts for saturation at $N$.

## The two parts of the lattice calculation

For a lattice $L$ in a Euclidean space let $D_L=-\ln\det L$ in its span, and put $F(L)=\max_{U\subseteq L}D_U$ over all sublattices, including zero. We use

~~~math
                        F(L)=D_L+F(L^*).                             \tag{4}
~~~

Indeed one can saturate $U$ and then take its annihilator in $`L^*`$, the dual of the orthogonal quotient of $L$ by $U$. Its determinant is $\det U/\det L$, and this correspondence is involutive on primitive sublattices. Also $F(L\oplus L')=F(L)+F(L')$ in orthogonal sums, by projecting an arbitrary sublattice to one factor and taking the kernel. The volume of the orthogonal quotient by the kernel dominates the projected volume.

Let $K=\ker(\Lambda\to\mathbb Z[Z]/(P))$. Reduction modulo $C$ identifies $K$ isometrically with $M$ in the norm $`\|\cdot\|_1`$. The [ball estimate (2)](linear-equations-on-several-binary-words.md#counting-in-balls) and (4) give

~~~math
                  \ln H_0=F(K)-D_K+O(h)=\sum_i\gamma_i+O(h),          \tag{5}
~~~

with the thresholds of the [ordinary sumset estimate (9)](the-dimension-cost-at-the-four-digit-crossing.md#a-lattice-retaining-the-extra-dimensions). Indeed $F(K)-D_K$ is the limit of $h\ln t+F(K)-F(K,t)$ as $t\to\infty$ in that notation. This proves the bound for $\ln H_0$.

Consider the lattice and its primitive sublattice

~~~math
 L=\{(u,v)\in\Lambda^2:bu+av\in K\},\qquad
 E=\{(u,v)\in L:u=v=0\bmod C\}.
~~~

The [lattice image estimate (1)](linear-equations-on-several-binary-words.md#a-lattice-calculation) as in [the two-input formula (10)](the-dimension-cost-at-the-four-digit-crossing.md#two-binary-inputs) gives

~~~math
       S=D_\Lambda-F(K)+O(\Xi),\qquad
       \ln|b\cdot B+a\cdot B|=2D_\Lambda-F(L)+O(\Xi).                 \tag{6}
~~~

The comparison at the prime follows by the same norm bound, using digits up to $a+b\le2a$.

Maximize $D_U$ over sublattices $U$ of $L$ containing $E$, and call the answer $F_E(L)$. We claim

~~~math
               F(L)=\max\{2F(K),F_E(L)\}+O(\Xi).                     \tag{7}
~~~

Both values are attained by competitors. For the reverse bound increase the width from $n$ through $n+2k$. By the [two contractions argument](lifting-masks-at-the-actual-log-support.md#growth-of-the-ranks), the greatest rank maximizer at some width in this range has rational span invariant under componentwise multiplication by $Z$. Its objective is at least $F(L)$ in the original metric. Returning any fixed sublattice to the original metric costs at most $`2(D_{n+2k}^*-D_n^*)=O(\Xi)`$ by [the volume comparison (7)–(8)](the-dimension-cost-at-the-four-digit-crossing.md#a-lattice-retaining-the-extra-dimensions).

Such an invariant rational space splits under the two idempotents for $P$ and $C$. Its $P$ component is either zero or the whole line $bu+av=0$ over the field $\mathbb Q[Z]/(P)$. This follows because invariance under $Z$ implies invariance under rational polynomials in $Z$. In the first case the lattice is inside $K^2$. In the second case the saturated lattice contains $E$. This proves (7), including when $C$ has repeated factors.

## Computing the quotient by the irreducible component

The map $(u,v)\mapsto bu+av\bmod P$ has image $\Lambda/K$ by coprimality of the integers, and the induced quotient norm is the ordinary quotient norm divided by $c$. This follows by taking the shortest real lift in each coordinate with coefficients $b/c^2,a/c^2$. Factoring the determinant gives

~~~math
        D_L=2D_\Lambda-(D_\Lambda-D_K+d\ln c)
            =D_\Lambda+D_K-d\ln c.
~~~

Give $T_{a,b}=L/E$ the orthogonal quotient norm. Factoring the volume of every lattice containing $E$ through the quotient and using (4) yields

~~~math
             F_E(L)=D_E+F(T_{a,b})=D_L+F(T_{a,b}^*).                 \tag{8}
~~~

We now compute both the integral structure and the metric of the quotient. Reducing modulo $C$ gives exactly

~~~math
        T_{a,b}=\{(r,s)\in W^2:br+as\in M\}.
~~~

Indeed any such pair lifts to $\Lambda^2$ with $bu+av$ equal modulo $C$ to an element of $K$. Subtracting that element from the combination leaves a multiple of $C$ in $\Lambda$. Correct the two lifts by multiples of $C$ using Bézout for $a,b$ to make the combination equal to the chosen element.

Apply the orthogonal change of coordinates with rows $(b,a)/c$ and $(a,-b)/c$ to the real lifts. In the first coordinate the lift is prescribed by the zero reduction modulo $P$. In the second we may use any lift. Hence the norm squared of $(r,s)$ in the quotient is

~~~math
               c^{-2}\big(\|br+as\|_1^2+\|ar-bs\|_0^2\big).
~~~

The same change of coordinates gives the corresponding formula on linear forms with the two dual norms. A pair $(\xi,\eta)$ of forms is integral exactly when $`\xi,\eta\in M^*`$ and $`a\xi-b\eta\in W^*`$. Indeed $T_{a,b}$ is generated by $M^2$ and the pairs $(aw,-bw)$ with $w\in W$. To see this take integers $u_0,v_0$ with $a u_0+b v_0=1$ and take $w=u_0 r-v_0 s$. The two remaining coordinates are $v_0(br+as)$ and $u_0(br+as)$.

Thus $H(a,b)$ counts exactly the points of the dual quotient lattice in its ball of radius $\sqrt{2h}$. By the same ball estimate,

~~~math
              F_E(L)=D_\Lambda+F(K)-d\ln c-D(a,b)+O(h).             \tag{9}
~~~

Substituting (9) into (7) and then (6) gives the second line of (2).

## The lower bound for the correction even after saturation

We need an upper bound for $F_E(L)$ even when (7) chooses the other term. Apply the two contractions argument to $L/E$ with the quotient metrics. Both contractions descend since both preserve the subspace of $E$. In at most $2h$ increments there is a maximizer with invariant span, using the zero-dimensional case directly. Its full inverse image $U$ in $L$ is invariant in rational span and contains $E$. Its negative log determinant at this width is at least $F_E(L)$ at width $n$, by contraction also on $E$.

Here is the extension of [the short polynomial projection (11)–(13)](the-dimension-cost-at-the-four-digit-crossing.md#an-invariant-subspace-and-a-choice-of-projection) needed for this $U$. Write $D$ for the monic gcd of $J$ and both coordinates of all elements of $U$. We have $D\mid C$ by the nonzero $P$ component. Project by $(u,v)\mapsto u+g(Z)v$. Let $D_g$ be the corresponding gcd using just the image. We can arrange

~~~math
 \begin{aligned}
   D\mid D_g\mid C,\qquad &\ln|\mathrm{Res}(P,D_g/D)|\ll\Xi,
   \\ \deg g\le\lceil T\rceil,\qquad &\sum_i |g_i|\le 603,\qquad
            |a-bg(z)|\gg a\quad(P(z)=0).
 \end{aligned}                                                       \tag{10}
~~~

Indeed take $g=t+Z^i+2Z^j$ with the two exponents independent uniform from one through $\lceil T\rceil$. Choose $t$ independently and uniformly from $20,\dots,119$ if $a/b\ge250$, and from $500,\dots,599$ otherwise. The last two terms together have modulus at most four at every root of $P$ eventually, since $|\ln|z||\ll\rho$. These choices give the separation in (10), so the projection has nonzero $P$ component. For each order $l$ with $\Phi_l\mid C/D$, the exceptional value of $g$ at a primitive root is still a single prescribed value or impossible. Its probability is at most $1/100$ and at most $2(1/l+1/\lceil T\rceil)^2$ by the same two-circle calculation. Avoid the first $\sqrt T$ orders simultaneously with probability bounded below. The expected log resultant of the remaining extra factors is $O(\Delta/T)=O(\Xi)$ by [the resultant bound (12)](the-dimension-cost-at-the-four-digit-crossing.md#an-invariant-subspace-and-a-choice-of-projection), giving (10).

For any $(u,v)\in U$ the reductions modulo $P$ have the form $(a w,-b w)$ with $w\in\mathcal O=\mathbb Z[\beta]$. Both entries belong to $D\mathcal O$, so $w\in D\mathcal O$ by coprimality. The image thus lies modulo $P$ in $(a-bg)D\mathcal O$. Its saturation in $\Lambda$ is $D_g\Lambda$ by invariance and monic division. The index in that saturation is at least

~~~math
         \frac{\prod_{P(z)=0}|a-bg(z)|}{|\mathrm{Res}(P,D_g/D)|}
                          \ge \exp(d\ln c-O(\Xi)).
~~~

The kernel on $U$ consists of pairs $(-gv,v)$ with $v\in K$ by (10). Project it to the second coordinate. The [volume estimate for this projection](the-dimension-cost-at-the-four-digit-crossing.md#the-index-paid-by-the-projection) now gives

~~~math
                  F_E(L)\le D_\Lambda+F(K)-d\ln c+O(\Xi).
~~~

Indeed the image is measured at width increased by $\lceil T\rceil$ and the operator norm is at most $604$, costing $O(k)$. This width is at most $n+3k$ as $\lceil T\rceil\le k$ eventually by the selected degree bounds. The index subtracts at least $d\ln c-O(\Xi)$ from the upper bound on the negative log determinant of the saturation. The kernel contributes at most $F(K)+O(\Xi)$. This and (9) complete (2).

## How long the ordinary sumset formula persists

For $h>0$ put $G(c)=\sum_i\min(\gamma_i,\ln c)$, using the thresholds in (5), and $L_0=\lfloor n/h\rfloor$. We have the following bounds for every coprime pair,

~~~math
 \boxed{\displaystyle
    G(c)-\max_{1\le r\le h} r\ln^+\frac{c\sqrt k}{L_0\sqrt r}-O(h)
                    \le D(a,b)\le G(c)+O(h).}                        \tag{11}
~~~

In particular if $c\le n/\sqrt{hk}$, then $D(a,b)=G(c)+O(h)$, since $L_0\ge n/(2h)$ and $r\ln(2\sqrt{h/r})=O(h)$. At this scale $d\ln(3+a)=o(n)$ and $d\ln c=o(S)$ because $d\ln n=o(S)$. Consequently the log size of $b\cdot B+a\cdot B$ agrees with that of the sum of $a+b$ copies of $B$ to error $O(\Xi)$, by the [ordinary sumset formula (1)](the-dimension-cost-at-the-four-digit-crossing.md#the-finite-bounds). Indeed $1\le(a+b)/c\le\sqrt2$ and the total slope is at most $k$.

For a scalar $x>0$, write $xL$ in the argument of $F$ for the same lattice with lengths multiplied by $x$. Project $`T_{a,b}^*`$ to $`W^*`$ by $(\xi,\eta)\mapsto a\xi-b\eta$, with target lengths divided by $c$ in the norm $`\|\cdot\|_{0,*}`$. This is a contraction. The kernel consists of $(b\zeta,a\zeta)$ with $`\zeta\in M^*`$ by coprimality, with lengths multiplied by $c$ in the norm $`\|\cdot\|_{1,*}`$. Thus

~~~math
      F(cK^*)\le F(T_{a,b}^*)\le F(cK^*)+F(c^{-1}W^*).
~~~

For the upper bound factor any sublattice through the projection and kernel as in (4). By (4) also,

~~~math
             F(K^*)-F(cK^*)=h\ln c+F(K)-F(c^{-1}K)=G(c).
~~~

This reduces (11) to bounding $`F(c^{-1}W^*)`$.

Let $\mu_1,\ldots,\mu_r$ be a basis of any rank-$`r`$ sublattice of $`W^*`$. Put $Y_i=(\mu_j(Z^i\bmod C))_{1\le j\le r}$. Its Gram matrix in the dual of the quotient norm is

~~~math
                  A=\sum_{i=0}^{n-1}\frac{Y_iY_i^\top}{\omega_i},
                   \qquad \sum_i\omega_i=k ,
~~~

by the [Lewis metric definition](lifting-masks-at-the-actual-log-support.md#a-metric-for-the-entire-word) applied in $\Lambda$. Indeed forms on a quotient pull back isometrically. On each of $L_0$ disjoint blocks $I$ of $h$ consecutive sites the columns include $r$ independent integral vectors, since the power columns in each block form a basis of $W$. Denote the block contribution to $A$ by $A_I$. The selected minor has absolute determinant at least one. The arithmetic-geometric mean inequality for its $r$ weights gives

~~~math
                \det(A_I)^{1/r}\ge r/\sum_{i\in I}\omega_i .
~~~

Applying the trace bound to $A^{-1/2}A_I A^{-1/2}$ and summing over the blocks gives

~~~math
        \det(A)^{1/r}\ge \sum_I\det(A_I)^{1/r}
                                    \ge r L_0^2/k .
~~~

Taking minus log covolume after scaling by $1/c$ proves (11).

## Cancellation at the first crossing

The [first crossing estimate (11)](counting-solutions-by-the-successive-minima-of-the-integer-equations.md#the-abel-mean-and-a-sharp-cutoff-using-only-four-digits) gives $N d\ln2\sim S$, so (2) applies through $N$. Put $s=d\ln2$. Replacing $d\ln c$ by $ls$ for $a=2^l,b=1$ costs at most $O(d)$. We have

~~~math
                 f(l)=\min(S,ls+D_l)+O(\Xi).
~~~

By (11), $D_1\le h\ln\sqrt5+O(h)$ for $h>0$, and $D_1=0$ for $h=0$. Hence $f(1)=O(\Xi)$ by (2).

The [triangle inequality](one-abel-average-controls-every-smaller-dilate-of-a-binary-sumset.md#the-triangle-inequality-and-a-decreasing-sequence) therefore gives $S/2\le f(m)\le S/2+O(\Xi)$. Since $\Delta=o(S)$, the cap at $m$ is inactive. This yields

~~~math
             S=Ns+2D_m+O(\Xi),\qquad
             f(N)=Ns+\min(2D_m,D_N)+O(\Xi).                           \tag{12}
~~~

In the weighted sum over $1\le l<N$ we may remove the cap for a total cost after division by $N$ of

~~~math
                   O\left(\Delta/N+\Delta^2/S\right)=o(\Xi).
~~~

Indeed clipping is possible only within $O(1+\Delta/s)$ sites of $N$, with cost $O(\Delta)$ each. Here $\Delta\ll T\Xi$ by the arithmetic-geometric mean inequality, $Q\ll S/j$, $d\ll Q\rho^{1/3}/T$, and $T=O(\ln j)$, so $T\Delta/S\to0$ and $T/N\to0$. Finally

~~~math
       \frac1N\sum_{l=1}^{N-1} z^{l-1}\frac lN
                        =\int_0^1xe^{-x}\,dx+O(1/N)
                        =1-2/e+O(1/N).
~~~

Inserting (12) cancels the linear terms and proves (3).

### What this leaves to bound

The [strict lower bound](a-strict-lower-bound-at-the-four-digit-crossing.md) is at scale $S/N^2\asymp d/N$, below the error in (3). In particular (3) is useful for larger deviations. It gives the upper bound $A_N\le (1-e^{-1})\ln H_0+O(\Xi)$ by (2), since $\Delta/N=o(\Xi)$. The congruence count could still be large for most of the powers of two. Neither a lower bound on the average loss at scale greater than $\Xi$ nor a contradiction to uniform failure follows here.

The upper bound has a version with only prime-field quantities. Set

~~~math
 b_0=\min\{b\ge2:\ln|bB|\ge n/8\},\qquad
 d_0=(n/8-S)/\ln b_0,\qquad
 \Xi_0=d_0+Q\rho/T,\quad
 \Delta_0=d_0+Q\rho+\sqrt{d_0Q\rho T}.
~~~

Here $bB$ means repeated addition. Then

~~~math
 \boxed{\begin{aligned}
 A_N &\le (1-e^{-1})\big(\ln|(2^N)B|-S-d_0N\ln2\big)+O(\Xi_0),
 \\ A_N &\ll\Delta_0.
 \end{aligned}}                                                      \tag{13}
~~~

Indeed $D_l\le G(2^N)+O(h)$ for $l<N$ by (11) and monotonicity, with $G=0$ if $h=0$. Apply (3) and use $\Delta/N=o(\Xi)$ again. The ordinary sumset formula identifies $G(2^N)$ up to $O(\Xi)$ since $dN\ln2\sim S=o(n)$. The [calibration at the larger alphabet](the-dimension-cost-at-the-four-digit-crossing.md#calibration-and-abel-average) gives $S|d_0/d-1|\ll\Xi$. This proves (13).

Thus it would suffice to force an unbounded ratio $A_N/\Delta_0$ in the [finite near-minimum range](an-ordinary-rank-test-on-the-residue-classes-of-a-word.md#what-would-prove-uniform-growth) along every sequence with $\rho\to0$, $m\to\infty$ and the displayed crossings. The second line of (13) would contradict it on the selected sequence. The dependence on $d_0$ matters when $d_0$ is far below its upper bound $O(Q\rho^{1/3}/T)$.
