# Long gaps from lifts in Lewis coordinates

Take the list $x_i=x^i$ for $0\le i<n$ in the field of an $n$-bit prime $p$, with $x\ne0$. Let $A$ be its binary subset sums. Put $m\to\infty$, $L=\ln m=o(n)$, $D=\ln p/L$. Suppose the counts along a sequence of these inputs satisfy

~~~math
     \ln\frac{|\lfloor c m\rfloor A|}{|mA|}
                         =D\ln c+o(D)\qquad(c>0\text{ fixed}).        \tag{1}
~~~

This holds on the eligible powers at a [maximal Abel average](a-sharp-abel-average-for-repeated-ordinary-sums.md#one-value-and-a-converse-at-the-same-prime) with limiting constant $\ln 2$. No bound on $D/m$ is needed.

## Steps comparable to the whole digit interval

For nonempty $Y\subseteq mA$ let

~~~math
       b_i(k,Y)=\frac{|(Y+kx_i)\setminus Y|}{|Y|}.
~~~

**Theorem.** For any fixed $C>0$, uniformly over positive integer steps $k_i\le C m$ chosen separately at each site,

~~~math
    \boxed{\displaystyle
       \min_{\varnothing\ne Y\subseteq mA}
            \sum_i\frac{b_i(k_i,Y)}{k_i}
        \ \sim\ \sum_i\frac{b_i(k_i,mA)}{k_i}
        \ \sim\ \frac Dm .}                                          \tag{2}
~~~

In fact $\max_i k_i=o(m/\sqrt\delta)$ suffices, with $\delta=o(1)$ given in (4) below.

Consider the cyclic order on the field obtained by stepping by $x_i$. Pool the runs of $mA$ over all $i$, counting each run once. For every fixed $C$, a proportion tending to one have length **greater than** $C m$. The same holds for the intervening gaps. Indeed $mA$ is a proper subset eventually by (1), and in order $i$ it has $|mA|b_i(1,mA)$ runs and as many gaps. A run of length $l$ contributes at most $\min(l,k)$ exits under a step of length $k$. This bound also applies to the gaps since a set and its complement have equal exit counts. Take $k=\lceil 2Cm\rceil$ and compare (2) at $1$ and $k$.

In Fourier terms put $Y=mA$ and $\Pi(r)=|\sum_{y\in Y}\exp(2\pi\mathrm i r y/p)|^2/(p|Y|)$. By character orthogonality (2) implies

~~~math
    \mathbb E_\Pi\sum_i\big(1-\cos(2\pi k r x_i/p)\big)
                      =(1+o(1))kD/m\qquad(1\le k\le C m).            \tag{3}
~~~

The comparison $b_i(k,Y)\le k b_i(1,Y)$ follows from the triangle inequality for symmetric differences. For $Y=mA$ the sum of $b_i(1,Y)$ is at most $(1+o(1))D/m$ by the [single-coordinate bound (3)](full-coordinate-lines-through-a-representative-of-a-sum.md#increasing-a-single-coordinate). Indeed raising one cap by one adds exactly $|Y|b_i(1,Y)$ points. With $a=\lfloor m/\ln m\rfloor$, summing that bound counts at most $\ln p/\ln(a+1)$ interior digits per representative and divides by $m-2a+1$. Thus it remains to prove the lower bound in (2).

## Small coordinate projections

Use the integer kernel $\Lambda_w$ of the first $w$ powers and its greatest-rank minimizing lattice $M_w$ at the parameter $t=L-10\ln L$,

~~~math
  B_t(w)=\min_{N\subseteq\Lambda_w}
       \big(\ln\det N+(w-\mathop{\mathrm{rank}}N)t\big).
~~~

The determinant is Euclidean covolume in the span. Put $M=M_n$, $\Lambda=\Lambda_n$, $`E=\mathop{\mathrm{span}}M`$, $`d=n-\mathop{\mathrm{rank}} M`$ and

~~~math
                    \delta=\frac{\ln p-dt}{n}.                       \tag{4}
~~~

Write $P$ for orthogonal projection onto $E^\perp$. Let $K$ be the image of $[-1/2,1/2]^n$ and $\Gamma$ the image of $\Lambda$. We may follow $P$ by an invertible linear map on the target, transforming $K$ and $\Gamma$ together. Write $U(s)$ for volume of $sK$ modulo $\Gamma$ in these coordinates.

By the [volume comparison (3)](from-one-abel-average-of-whole-sets-to-every-subset-at-the-same-scale.md#from-a-weighted-deficit-to-a-volume-ratio) the ratios $U(cm)/U(m)$ have the logarithms in (1) up to $o(D)$. Rounding a radius costs $O_c(d/m)$ in log volume since $U(v)/U(u)\le(v/u)^d$ for $v\ge u>0$. The full lattice trial and integrality give $dt\le\ln p$, hence $d\le(1+o(1))D$. Taking $c=2$ gives the opposite bound. Thus $d\sim D$ and $\delta=o(1)$. In particular $d\to\infty$. We have $B_t(n)<\ln p$ since otherwise the full lattice would be a minimizer of larger rank. Thus $\delta>0$. Minimality also gives $M=\Lambda\cap E$, since any proper enlargement in the same span reduces the determinant.

We claim

~~~math
                \max_i \|P e_i\|_2^2\ll\delta .                       \tag{5}
~~~

Indeed $B_t(w)$ is nondecreasing in $w$, and both zero paddings of each minimizing span belong to the next one by the [inclusion argument](one-coefficient-of-the-cayley-distance-polynomial-at-linear-radius.md#charging-the-degree-at-the-same-prime). Here padding at the beginning uses that the list consists of consecutive powers. From width $\lceil n/3\rceil$ on, the codimensions are at most $\ln p/t=o(n)$, so the spans are nonzero. The two paddings of a nonzero span increase its dimension by at least one, hence the codimensions cannot increase. In particular $B_t(\lceil n/3\rceil)\ge dt$. Some $\lceil n/3\rceil<w\le\lfloor n/2\rfloor$ therefore has

~~~math
                  B_t(w)-B_t(w-1)\ll\delta .
~~~

Slice $M_w$ at the hyperplane where either endpoint coordinate vanishes. This gives a trial at width $w-1$ using $x\ne0$. There must be a rank drop, since otherwise the last displayed increment would be at least $t$. If $l$ is the squared norm of the projection of that coordinate vector off the span of $M_w$, the orthogonal length removed is at least $1/\sqrt{1-l}$. Indeed the endpoint homomorphism on $M_w$ has nonzero integral image, and its restriction to the span has operator norm $\sqrt{1-l}$. The sliced trial has unchanged codimension, so $-\frac12\ln(1-l)\le B_t(w)-B_t(w-1)$. Both endpoint values of $l$ are $O(\delta)$. Each position of the full word is the endpoint of some such window. Padding its span into $E$ proves (5).

## Changing the metric

Apply [the Lewis weight construction](../2026-12-19/lifting-masks-at-the-actual-log-support.md#a-metric-for-the-entire-word) to the columns $a_i=P e_i$. They are nonzero since $M=E\cap\Lambda$ and if $e_i\in E$ then $p e_i\in M$, forcing $\det M\ge p$ by the index in its integer saturation. Indeed $e_i$ itself is not a modular relation and has order $p$ modulo $M$ in that saturation. This would contradict $B_t(n)<\ln p$.

Choose $B=\sum_i a_i a_i^{\mathsf T}/\omega_i$ with $\omega_i^2=a_i^{\mathsf T}B^{-1}a_i$. For completeness the map on positive weights replacing them by the indicated square roots contracts the sup distance of their logarithms by $1/2$, by positive semidefinite comparison of the matrices and their inverses. This gives the required fixed point. In the new coordinates the columns $v_i=B^{-1/2}a_i=\omega_i u_i$ satisfy

~~~math
     \|u_i\|=1,\qquad \sum_i\omega_i u_i u_i^{\mathsf T}=I_d,
     \qquad \sum_i\omega_i=d,\qquad
     \max_i\omega_i\ll\delta .                                      \tag{6}
~~~

For the last inequality use $B\succeq I_d/\max_i\omega_i$ since $\sum_i a_i a_i^{\mathsf T}=I_d$, then (5) at a maximum weight. We henceforth use $K=\sum_i[-v_i/2,v_i/2]$ and the corresponding $\Gamma$.

Let $B_2$ denote the Euclidean unit ball in these coordinates. We need the bound

~~~math
           \frac{\mathop{\mathrm{vol}}(K+s\sqrt d B_2)}
                {\mathop{\mathrm{vol}}K}
                 \le (d+1)\exp(C_0 d s^{2/3})\qquad(s\ge0).           \tag{7}
~~~

For $0\le j\le d$ let $V_j$ be the sum of the $j$-volumes of the parallelepipeds on $j$ distinct columns, with $V_0=1$. For each independent $j$-tuple with span $W$, the sum of distances of all columns to $W$ is at least $d-j$, since $`\sum_i\omega_i\|P_{W^\perp}u_i\|^2=d-j`$. Extending each tuple by one column therefore gives $(j+1)V_{j+1}\ge(d-j)V_j$ when counting unordered sets. Thus $V_{d-l}\le\binom dl V_d$.

Adding a segment of length $a$ to a convex body adds $a$ times the volume of its orthogonal projection normal to the segment, by integration along lines. Applying this successively, also in the projections, gives

~~~math
    \mathop{\mathrm{vol}}(K+zB_2)
             =\sum_{l=0}^d V_{d-l}\mathop{\mathrm{vol}}(B_2^l)z^l ,
~~~

where $B_2^l$ is the unit ball in dimension $l$. Each choice of segments gives the product of their successive orthogonal lengths. In particular $`V_d=\mathop{\mathrm{vol}}K`$. At $z=s\sqrt d$ each term with $l\ge1$ divided by $V_d$ is at most $(C s(d/l)^{3/2})^l$, using $`\mathop{\mathrm{vol}}(B_2^l)\le(C/\sqrt l)^l`$. Maximizing its logarithm gives (7).

## Multiplicity in a thickened projection

For a region $H$ put $N(H)=|\Gamma\cap H|$. For all fixed $0<\epsilon<1$, $a\ge 2$ and $b>0$,

~~~math
      \ln\frac{N(amK+b m\sqrt d B_2)}{N(2\epsilon m K)}=o(d).        \tag{8}
~~~

Indeed $`N(2\epsilon m K)U(\epsilon m)\ge(\epsilon m)^d\mathop{\mathrm{vol}}K`$ by integrating the multiplicity on $\epsilon mK$. For $H=amK+b m\sqrt d B_2$ and fixed $R>1$, choose one measurable representative in $RmK$ per projected point and translate this selection by all points of $\Gamma\cap H$. The translates are disjoint, so $`N(H)U(Rm)\le\mathop{\mathrm{vol}}(RmK+H)`$. By (1) and the volume comparison,

~~~math
     \ln\frac{U(Rm)}{U(\epsilon m)}
                           =d\ln(R/\epsilon)+o(d).
~~~

Using (7), the upper limit of the left side of (8) divided by $d$ is at most $\ln(1+a/R)+C_0(b/(R+a))^{2/3}$. Send $R$ to infinity.

Let $\phi$ map the field into $\mathbb R^d/\Gamma$ by taking any integer representation and applying the new projection with columns $v_i$. Fix any center $z$ on this torus. For $0<\epsilon<1$ let $X$ consist of the residues with

~~~math
            \phi(y)\in z+(mK+\epsilon m\sqrt d B_2)\bmod\Gamma .
~~~

We claim that for every nonempty such $X$, its minimum normalized edge boundary $\rho(X)=\min_{\varnothing\ne Z\subseteq X}\sum_i b_i(1,Z)$ satisfies

~~~math
          \rho(X)\ge \frac dm\left(
             \frac{\exp(-C_0\epsilon^{2/3})}{1+2\epsilon}
                                    -o_\epsilon(1)\right).             \tag{9}
~~~

Here the last term tends to zero for fixed $\epsilon$, uniformly over the center.

Choose a minimizing $Z\subseteq X$. By the [edge iteration bound (7)](a-sharp-edge-boundary-threshold-for-the-cayley-graph-of-the-powers.md#integrating-the-two-bounds), $|Z+hA|\le e^{h\rho(X)}|Z|$ for all integers $h\ge1$. For each point of $Z$ choose a lift in $\mathbb Z^n/M$ projecting into the displayed region at a fixed representative of $z$. This is possible by the definition of $\Gamma$. Add to each lift one representative in $\Lambda$ of every element of $\Gamma\cap2\epsilon mK$. The resulting set $Z'$ has size $N(2\epsilon mK)|Z|$. Let $A'$ be the binary cube image in $\mathbb Z^n/M$. For $1\le h\le m$, every residue has at most $N(8mK+2m\sqrt d B_2)$ preimages in $Z'+hA'$. Indeed the difference of two such lifts projects into this region by the triangle inequality, and equal projections at a common residue give equal lifts by $M=\Lambda\cap E$. Consequently (8) gives

~~~math
                  |Z+hA|/|Z|\ge e^{-o(d)}|Z'+hA'|/|Z'|.              \tag{10}
~~~

To estimate the last ratio use the union of the unit cells based at $Z'$ in $\mathbb R^n/M$. Its projection lies in a translate of

~~~math
                Q=((1+2\epsilon)m+1)K+\epsilon m\sqrt d B_2 .
~~~

The cell union has volume $|Z'|$ and enlarging by $[0,h]^n$ gives volume $|Z'+hA'|$. Write $F$ for the fiber volume over the projected point, using the compact fibers $E/M$ and a constant Jacobian in disintegration. For every $t>0$ the set where the enlarged fiber volume is at least $t$ contains the set where $F\ge t$ plus the projection of $[0,h]^n$, a translate of $hK$. Indeed every individual shift of a fiber translates it without loss. One can use closed cells and compact superlevel sets since the fiber volumes of compact sets are upper semicontinuous.

By Brunn–Minkowski each nonempty superlevel set gains a factor at least

~~~math
       \left(1+h(\mathop{\mathrm{vol}}K/\mathop{\mathrm{vol}}Q)^{1/d}\right)^d
~~~

in volume. Integrating in $t$ bounds $|Z'+hA'|/|Z'|$ below by this factor. By (7),

~~~math
       (\mathop{\mathrm{vol}}K/\mathop{\mathrm{vol}}Q)^{1/d}
          \ge \frac{\exp(-C_0\epsilon^{2/3}-o(1))}
                    {(1+2\epsilon)m+1}.
~~~

Take $h=\lfloor\alpha m\rfloor$ for fixed $0<\alpha<1$ in (10) and the upper iteration bound. Divide the logarithms by $d$ and then let $\alpha$ decrease to zero to prove (9).

## Smoothing by a different amount at every site

For any probability $f$ on the field put
$\mathcal V_i(f)=\tfrac12\sum_y|f(y+x_i)-f(y)|$. The same formula applies to nonnegative functions. Starting with uniform measure on $Y\subseteq mA$, $Y\ne\varnothing$, independently add $J_i x_i$ for each $i$, with $J_i$ uniform on $0,\ldots,k_i-1$. If $f$ is the resulting law, telescoping the average in coordinate $i$ and using contraction under the other convolutions gives

~~~math
                   \mathcal V_i(f)\le b_i(k_i,Y)/k_i .                \tag{11}
~~~

Suppose $\sum_i k_i^2\omega_i^2=o(m^2 d)$, which by (6) holds in the claimed range. The projected centered increment has second moment

~~~math
       \mathbb E\left\|\sum_i(J_i-\mathbb E J_i)v_i\right\|^2
                 =\frac1{12}\sum_i(k_i^2-1)\omega_i^2=o(m^2 d).
~~~

The starting projection lies in a translate of $mK$. Hence for the center shifted by the mean increment the law $f$ gives mass $1-o(1)$ to the region defining $X$ even with $\epsilon$ replaced by $\epsilon/2$.

Multiply $f$ by a cutoff $\chi$ equal to one on this smaller region, decreasing linearly in torus distance from the translate of $mK$ to zero at distance $\epsilon m\sqrt d$. Its Lipschitz constant is at most $2/(\epsilon m\sqrt d)$, so

~~~math
     \sum_i \mathcal V_i(\chi f)
          \le\sum_i\mathcal V_i(f)+
                     \frac{\sum_i\|v_i\|}{\epsilon m\sqrt d}
          =\sum_i\mathcal V_i(f)+\frac{\sqrt d}{\epsilon m}.
~~~

On the other hand every positive superlevel set of $\chi f$ lies in $X$. Integrating its edge boundary gives $`\sum_i\mathcal V_i(\chi f)\ge\rho(X)\|\chi f\|_1`$. This norm tends to one. Apply (9) and (11) and send $\epsilon$ to zero to prove (2).

## Counting phases outside a shrinking arc

Use the probability $\Pi$ in (3) with $Y=mA$. Write $\theta_i$ for the centered representative of $r x_i/p$ modulo one, for $r$ sampled from $\Pi$. Write $b_i=b_i(1,mA)$. For every fixed $R>0$ and every real $s\to\infty$ with $s=o(m/\sqrt\delta)$,

~~~math
  \boxed{\displaystyle
       \frac{m}{sD}\sum_i
           \left|\Pr_\Pi(|\theta_i|>R/s)
                   -\frac{s b_i}{\pi^2 R}\right|\longrightarrow0 .}   \tag{12}
~~~

In particular this counts the phases at the scale $s=m$. We prove the absolute errors can be summed by testing arbitrary sets of sites.

Let $I$ be any subset of indices, varying with the input. Pass to a subsequence on which $\lambda=(m/D)\sum_{i\in I} b_i$ converges to $\lambda_0\in[0,1]$, using (2). Put

~~~math
       \nu=\frac m{sD}\sum_{i\in I}\mathcal L_\Pi(s\theta_i),
       \qquad F(t)=\int(1-\cos(2\pi t z))\,d\nu(z).
~~~

Here $\nu$ is symmetric since $\Pi$ is symmetric and $p$ is odd. At $t=k/s$, for positive integers $k=O(s)$, (2) with step $k$ on $I$ and step one elsewhere gives

~~~math
        F(k/s)=\frac m{sD}\sum_{i\in I} b_i(k,Y)
                        =\frac{k}{s}(\lambda+o(1)).
~~~

The error is uniform in this range. The square root of $2F(t)$ is the $L^2(\nu)$ norm of $1-\exp(2\pi\mathrm i t z)$. Thus for $|t-t'|\le1/s$,

~~~math
     |\sqrt{F(t)}-\sqrt{F(t')}|\le\sqrt{F(t-t')}
                      \le\sqrt{F(1/s)}=O(s^{-1/2}),
~~~

since $|z|\le s/2$. It follows that $F(t)\to\lambda_0|t|$ uniformly on compact intervals.

For fixed $a>0$ the finite measure $(1-\cos(2\pi a z))\nu$ has Fourier transform

~~~math
       \tfrac12(F(t+a)+F(t-a))-F(t)\longrightarrow
                                \lambda_0(a-|t|)_+ .
~~~

The limit is the transform of $`\lambda_0(\sin(\pi a z)/(\pi z))^2\,dz`$, by convolving two indicators of $[-a/2,a/2]$. The continuity theorem for characteristic functions gives weak convergence to this measure after normalizing by total masses and rescaling back. If $\lambda_0=0$, total masses tend to zero directly. On any compact set away from zero take $a$ small enough to keep the multiplier strictly positive there. Dividing the limiting density by $1-\cos(2\pi a z)$ gives convergence against continuous functions supported there to

~~~math
                           \frac{\lambda_0}{2\pi^2 z^2}\,dz .
~~~

For $T>0$ we also have
$`\nu(|z|>T)\le 2T\int_0^{1/T}F(t)\,dt`$,
since the average of $1-\cos(2\pi t z)$ on that interval is at least $1-1/(2\pi)$ for $|z|>T$. Thus the upper limit of this tail is at most $\lambda_0/T$. Truncating first at $T$ and then sending $T$ to infinity gives $\nu(|z|>R)\to\lambda_0/(\pi^2 R)$. This proves convergence of the signed discrepancy for every sequence of subsets $I$, since each subsequence admits the same argument. Taking separately the sets of positive and negative discrepancies proves (12).

There is also a uniform extension of the [Fejér estimate for the boundary measure](directional-boundaries-and-the-lengths-of-gaps-in-ordinary-sumsets.md#the-fourier-coefficients-count-short-gaps-exactly) $\nu_m$ from that note. For every fixed $C>0$,

~~~math
         \sum_{k=1}^{\lfloor Cm\rfloor}
                      |\widehat\nu_m(k)|=o(1).                         \tag{13}
~~~

Indeed set $d_i(y)=1_Y(y+x_i)-1_Y(y)$. By orthogonality $\widehat\nu_m(k)$ is $\sum_{i,y}d_i(y)d_i(y+kx_i)$ divided by $2|Y|\sum_i b_i$, the number of boundary edges. A nonzero product requires another boundary edge within the next $Cm$ sites. The first such separation is a run or gap length, hence the proportion of possible starting edges is $o(1)$ by (2). For each such edge there are at most $O_C(1)$ possible partners because every occupied run has length at least $m+1$, as $Y$ is a union of intervals of this length in each ordering. This proves (13) and hence uniform convergence to one after convolution with the Fejér kernel of any degree at most $Cm$.

## A finite test at one radius

At bit length $n$ set $m=\lfloor n/\ln n\rfloor$. For an $n$-bit prime and a multiplier of order at least $n$, form $Y=mA$ and compute

~~~math
    T(p,x)=\frac{1}{p|Y|D}
        \sum_{r\bmod p}\left|\sum_{y\in Y}e^{2\pi\mathrm i r y/p}\right|^2
          \#\{0\le i\lt n:\|r x^i/p\|_{\mathbb R/\mathbb Z}>1/m\}.
~~~

It suffices to prove that for some $c>0$ at infinitely many bit lengths, **every** such pair has $|T(p,x)-1/\pi^2|\ge c$. Indeed failure of [uniform exponential binary growth](one-coefficient-of-the-cayley-distance-polynomial-at-linear-radius.md#the-exact-limiting-exponent) would give inputs satisfying (1) at every sufficiently large bit length by the [sharp Abel average and interval converse](a-sharp-abel-average-for-repeated-ordinary-sums.md#one-value-and-a-converse-at-the-same-prime). On these inputs (12) at $s=m$ and $R=1$, together with (2), gives $T(p,x)\to1/\pi^2$. The required separation is open.
