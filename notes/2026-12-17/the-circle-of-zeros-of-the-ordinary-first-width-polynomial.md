# The circle of zeros of the ordinary first-width polynomial

For a fixed nontorsion algebraic unit $`\alpha`$ with $`M(\alpha)<2`$, let $`Y_j(z)`$ count the distinct subset sums of $`1,z,\ldots,z^{j-1}`$, with $`Y_0=1`$. Its native growth rate is $`h=\lim_j j^{-1}\ln Y_j(\alpha)>0`$. At a root $`x`$ of its minimal polynomial modulo a prime $`p`$, let $`T_y`$ be the first width representing residue $`y`$. Write

~~~math
 C(q)=p^{-1}\sum_{y\in\mathbb F_p}q^{T_y},\qquad
 P=\ln p,\qquad n=\lceil\log_2p\rceil,\qquad g=n^{-1}\ln Y_n(x).
~~~

Fix $`A\ge2`$. After removing $`O_{\alpha,A}(X/(\ln X)^A)`$ rational primes in each sufficiently large dyad $`(X,2X]`$, the following limits hold through all remaining primes and all their roots. In particular $`g\to h`$. Count zeros with multiplicities.

**Theorem.** Inside the open unit disk, the zero counting measure of $`C`$ divided by $`P`$ converges vaguely to uniform angular measure of total mass $`1/h`$ on the circle $`|q|=e^{-h}`$. Thus for $`0<r_1<e^{-h}<r_2<1`$ and a fixed arc of arguments $`I`$ in radians,

~~~math
 \#\{q:C(q)=0,\ r_1\lt |q|\lt r_2,\ \arg q\in I\}
         =\left(\frac{|I|}{2\pi h}+o(1)\right)\ln p.                 \tag{1}
~~~

A compact annular sector whose closure misses that circle has $`o(\ln p)`$ zeros. At the positive real direction there is a local count. Take any $`R=R_p\to0`$ with $`RP/\ln P\to\infty`$. For fixed $`a>0`$ and real $`b<c`$,

~~~math
 \#\{q:C(q)=0,\ |\ln|q|+g|\lt a gR,\ b gR\lt \arg q\lt c gR\}
             =\left(\frac{c-b}{2\pi}+o(1)\right)RP .                 \tag{2}
~~~

Use the principal argument. Constants and convergence may depend on the source, the exception exponent and the fixed counting region.

## Real growth determines the zero measure

On every compact real interval $`\mathcal I\subset(0,\infty)`$, we have

~~~math
 P^{-1}\ln C(e^{-vg})=-\min(v,1)+O_{\alpha,A,\mathcal I}(\ln P/P).     \tag{3}
~~~

Indeed $`\ln Y_j(x)=\min(jg,P)+O_{\alpha,A}(\ln P)`$, all residues occur by $`O_{\alpha,A}(P)`$ sites, and at least half occur by a width $`j_0`$ with $`g j_0=P+O_{\alpha,A}(\ln P)`$. Bound each coefficient by $`Y_j/p`$ and use $`\min(jg,P)-v jg\le(1-v)_+P`$ for the upper bound. The constant coefficient and the half covered by $`j_0`$ give the lower bound. [Support profile, prime exceptions and first zero](the-first-width-of-an-ordinary-residue-at-the-measured-support-rate.md#a-zero-near-the-radius-determined-by-the-growth-rate)

Set $`u_p=P^{-1}\ln|C(q)|`$ on the open unit disk. Positivity of the coefficients gives $`u_p(q)\le u_p(|q|)\le0`$. By (3) the radial upper bound on compact subannuli converges uniformly to
$`u(q)=\max\{-1,(\ln|q|)/h\}`$, with equality in the limit along the positive radius. Any subsequence has a further subsequence converging in local $`L^1`$ to a subharmonic function $`U`$. Indeed subharmonic compactness gives this alternative or locally uniform convergence to minus infinity, and $`u_p(0)=-1`$. Then $`U\le u`$, and $`U(r)\ge\limsup u_p(r)=u(r)`$ at each positive radius $`r<1`$. The latter follows by the submean inequality at $`r`$, passage to the limit in the disk average, and shrinking the disk. The upper inequality follows first almost everywhere and then everywhere by the same submean property and continuity of $`u`$. On each component off the critical circle $`u`$ is harmonic, so $`U-u`$ attains its maximum at an interior real point. It vanishes throughout the component. This identifies the full local $`L^1`$ limit. [Subharmonic compactness, Theorem 1.6.4](https://www.mi.uni-koeln.de/~vuviet/Vu_lectures.chapter1-3.pdf#page=22)

Taking the distributional Laplacian of $`\ln|C|`$ and dividing by $`2\pi`$ counts zeros. At $`r=e^{-h}`$ the limiting radial derivative jumps from zero to $`1/(hr)`$, giving the measure $`d\theta/(2\pi h)`$. Local $`L^1`$ convergence implies distributional convergence of the Laplacians. The sector boundary in (1) has zero limiting measure, proving the count.

For (2) use $`q=\exp[-g(1+R z)]`$ and $`U_p(z)=(P^{-1}\ln|C(q)|+1)/R`$. On each compact set (3) and positivity bound it above by $`\max(-\Re z,0)+o(1)`$. At real $`z`$ equality holds up to $`o(1)`$, since $`\ln P/(PR)\to0`$. The preceding compactness and maximum argument on the two half-planes gives local $`L^1`$ convergence to $`\max(-\Re z,0)`$. Its Laplacian divided by $`2\pi`$ is $`dy/(2\pi)`$ on the imaginary axis. The exponential coordinate is injective on a fixed rectangle for large $`p`$. The rectangle $`|\Re z|<a,\ -c<\Im z<-b`$ has boundary of limiting measure zero. The zero measure here is normalized by $`PR`$, proving (2).

## A count in one sector suffices for a gap

Put $`\theta_p=(\ln p)^{-1/2}`$. It suffices for a positive Mahler gap to prove that some absolute $`B<\infty`$ and $`\delta>0`$ give, on a density-one set of primes and at every square $`x\in\mathbb F_p^\times`$ of order greater than $`\sqrt p`$,

~~~math
 \#\{q:C_{p,x}(q)=0,\ e^{-\delta}\lt |q|\lt 1,\quad
                       |\arg q|\lt \theta_p\}\le B\sqrt{\ln p}.            \tag{4}
~~~

Under gap failure choose a fixed square unit $`\alpha=\gamma^2`$ of sufficiently small positive log measure that $`h<\delta`$ and $`1/(\pi h)>B`$. This is possible since $`h\le\ln M(\alpha)\le2\ln M(\gamma)`$. The square-order sieve gives a positive proportion of primes in each large dyad with a reduction of this unit that is a square of order greater than $`\sqrt p`$. The exceptions from (2) have density zero. Use (2) with $`R=\theta_p/g`$, $`a=1`$, $`b=-1`$ and $`c=1`$. The rectangle lies inside (4) and gives at least $`(1/(\pi h)+o(1))\sqrt{\ln p}`$ zeros, a contradiction. The source is fixed before taking the limit in the prime. [Square marks and the order sieve](ordinary-and-reflected-subset-sums-at-the-width-determined-by-the-original-rate.md#the-original-word-and-the-order-restriction)

A second sufficient estimate allows any fixed arc $`I`$ of positive length and an upper bound $`B\ln p`$ instead. Choose $`e^{-\delta}<r_1<e^{-h}<r_2<1`$ and choose the source so small that $`|I|/(2\pi h)>B`$. Then (1) gives the contradiction, including for arcs away from the positive radius. The uniform bound remains open for both choices of arc.

Since $`pC`$ has constant coefficient one and coefficient sum $`p`$, Jensen gives $`\sum_{|\zeta|<1}\ln(1/|\zeta|)\le\ln p`$. The quotient of this sum by $`\ln p`$ tends to one at the reductions in the theorem. Integrate the weight $`\ln(1/|q|)`$ with a continuous cutoff supported on a compact annulus, between zero and one and equal to one on the critical circle. The limiting contribution is $`h(1/h)=1`$. Thus an upper bound on this weighted sum allows the concentration that the unweighted count must control.
