# Optimizing the weighted Gaussian on the prime cycle

Take the powers $x_i=x^i$ for $0\le i<n$ with $\mathop{\mathrm{ord}}_p x\ge n$ at an $n$-bit prime $p$. Let $A$ be their ordinary subset sums and $Y=mA$ for positive integers $m\to\infty$. Write $L=\ln m=o(n)$ and $D=\ln p/L$. Assume a maximal Abel average along the sequence under consideration,

~~~math
       \frac1D\sum_{j\ge1}(j/m)e^{-j/m}
                        \ln\frac{|(j+1)A|}{|jA|}\to1 .                 \tag{1}
~~~

Use the [projection and Lewis coordinates (4)–(6)](long-gaps-from-lifts-in-lewis-coordinates.md#small-coordinate-projections) at $m$, recalled below. In particular $d\sim D$ is the dimension of the projection, $\omega_i$ are the Lewis weights with $\sum_i\omega_i=d$, and $K$ is the projected unit cube in Lewis coordinates.

## Counts and optimal weights

Let $\theta_i(r)$ be the signed representative of $r x_i/p$ in $[-1/2,1/2)$ for $r\bmod p$. For any positive weights $w_i$ with $\sum_i w_i=d$ put

~~~math
   R_w(r)=m^2\sum_i\frac{\theta_i(r)^2}{w_i},\qquad
   G_w(a)=\frac1p\sum_{r\bmod p}\exp(-\pi a^2 R_w(r)),\qquad
   S_w(c)=\{r:R_w(r)\le cd\}.
~~~

For all fixed $a,c>0$,

~~~math
 \boxed{\begin{aligned}
    \sup_w G_w(a)
       &= G_\omega(a)\exp(o(d))
        =\frac{\mathop{\mathrm{vol}}K}{|Y|}\,a^{-d}\exp(o(d)),
    \\ \sup_w |S_w(c)|
       &= |S_\omega(c)|\exp(o(d))
        =\frac{p\mathop{\mathrm{vol}}K}{|Y|}
                               (2\pi\mathrm e c)^{d/2}\exp(o(d)).
 \end{aligned}}                                                       \tag{2}
~~~

Every choice within a factor $\exp(o(d))$ of either supremum satisfies

~~~math
                         \sum_i|w_i-\omega_i|=o(d).                    \tag{3}
~~~

Thus the count can be optimized using only phases. The volume in (2) is for the specified metric and its normalization matters on the scale $d$. These are counts with equal weight on each frequency. The [subgaussian lower tail](entropy-from-a-subgaussian-bound-in-one-normal-direction.md#entropy-and-a-lower-tail-in-the-same-prime-cycle) instead uses spectral weights of $Y$.

There is a corresponding entropy maximum. Over all probabilities $Q$ on the frequencies satisfying $`\sum_i(\mathbb E_Q\theta_i^2)^{1/2}\le d\sqrt c/m`$, we have

~~~math
       \max_Q H(Q)=\ln|S_\omega(c)|+o(d).                             \tag{4}
~~~

For any law within $o(d)$ of this maximum the vector of root mean squares, normalized to have sum $d$, satisfies (3).

## The distribution inside the ellipsoid

Take $r$ uniformly in $S_\omega(c)$. Let $f_i$ be any real functions on the line of Lipschitz constant at most one. If $g$ is a centered normal of variance $c$, then for each fixed $\epsilon>0$,

~~~math
 \boxed{\displaystyle
   \Pr\left\{\left|\frac1d\sum_i\omega_i
       \left(f_i\left(\frac{m\theta_i(r)}{\omega_i}\right)
                         -\mathbb E f_i(g)\right)\right|>\epsilon\right\}
                    \le \exp(-c_{\epsilon,c} d)}                       \tag{5}
~~~

for some $c_{\epsilon,c}>0$ and all sufficiently large inputs, uniformly over the functions. In particular all but an exponentially small fraction of these frequencies have

~~~math
          \left|\frac m d\sum_i|\theta_i(r)|-\sqrt{2c/\pi}\right|
                                                        \le\epsilon .
~~~

The proof will use a comparison with a Gaussian in dimension $d$ after adding noise with arbitrarily small fixed variance.

## Geometry at the given Abel scale

Let $\Lambda$ be the integer kernel of the list modulo $p$. Let $M$ be a greatest-rank minimizing sublattice of $\Lambda$ for the cost

~~~math
       \ln\det M+(n-\mathop{\mathrm{rank}} M)t,\qquad t=L-10\ln L ,
~~~

where determinants of lattices mean Euclidean covolumes in their spans. Use $E=\mathop{\mathrm{span}} M$, $d=n-\dim E$, and write $P$ for orthogonal projection onto $E^\perp$ identified with $\mathbb R^d$. Then $M=E\cap\Lambda$. Put $a_i=P e_i$ and

~~~math
   T=\left(\sum_i a_i a_i^{\mathsf T}/\omega_i\right)^{-1/2},
   \qquad v_i=T a_i=\omega_i u_i,\qquad \|u_i\|_2=1,
   \qquad\sum_i\omega_i u_i u_i^{\mathsf T}=I_d.
~~~

The cited construction gives these positive weights and $d\sim D\to\infty$ under (1). We have $\omega_i\le1$. Define

~~~math
    K=\sum_i[-v_i/2,v_i/2],\qquad \Gamma=TP\Lambda,\qquad
    N(B)=|\Gamma\cap B|,\qquad U(b)=\mathop{\mathrm{vol}}(bK\bmod\Gamma).
~~~

Cauchy–Schwarz on the support function gives $K\subseteq(\sqrt d/2)B_2$ where $B_2$ is the Euclidean unit ball. We use the following two estimates for any fixed $C,\eta>0$,

~~~math
    \begin{aligned}
       |Y|&=\frac{\det M}{\det T}U(m)\exp(o(d)),
       \\ \ln\frac{N(Cm\sqrt d B_2)}{N(\eta mK)}&\le o(d).
    \end{aligned}                                                     \tag{6}
~~~

The first follows from the [count and volume comparison (3)](from-one-abel-average-of-whole-sets-to-every-subset-at-the-same-scale.md#from-a-weighted-deficit-to-a-volume-ratio), including the change of metric. The second is the [multiplicity estimate (8)](long-gaps-from-lifts-in-lewis-coordinates.md#multiplicity-in-a-thickened-projection).

For a lattice or its translate $B$ write $`\Theta(B)=\sum_{y\in B}\exp(-\pi\|y\|_2^2)`$. For every fixed $a>0$,

~~~math
         \Theta(\Gamma/(am))
                   =\frac{m^d\mathop{\mathrm{vol}}K}{U(m)}\exp(o(d)).
                                                                         \tag{7}
~~~

Indeed integrating multiplicities gives $m^d\mathop{\mathrm{vol}}K\le N(2mK)U(m)$. Conversely choose one representative in $mK$ of each point counted by $U(m)$, measurably by enumerating lattice translates. Translate these representatives by the lattice points in $\eta mK$. The translates are disjoint and lie in $(1+\eta)mK$. Hence

~~~math
    N(\eta mK)U(m)\le(1+\eta)^d m^d\mathop{\mathrm{vol}}K .
~~~

The Gaussian sum is at least $e^{-\pi\eta^2 d/(4a^2)}N(\eta mK)$. It is at most $2N(Cm\sqrt d B_2)$ for a sufficiently large fixed $C$ depending on $a$. In fact the tail is at most

~~~math
     e^{-\pi C^2 d/(2a^2)}\Theta(\Gamma/(\sqrt2 a m))
        \le e^{-\pi C^2 d/(2a^2)} 2^{d/2}\Theta(\Gamma/(am)),
~~~

by Poisson summation. Use (6) in both directions of comparison with $N(\eta mK)$ and $N(2mK)$ as needed, then send $\eta$ to zero. This proves (7) without an absolute bound on $N(mK)$.

## Passing to the dual lattice

For now take any weights $0<w_i\le L^4$ of sum at most $d$. Put $S=\mathop{\mathrm{diag}}(w_i^{-1/2})$ and

~~~math
    T_w=(PS^2P^{\mathsf T})^{-1/2},\qquad
    L_w=T_w T^{-1},\qquad \Gamma_w=T_w P\Lambda=L_w\Gamma .
~~~

Write $B^\vee$ for the dual of a lattice in its span. Extend the definition of $G_w$ to these capped weights by the same formula. We claim, uniformly over these weights for every fixed $a>0$,

~~~math
 \begin{aligned}
     G_w(a)&\le\frac1p\Theta(amS\Lambda^\vee)
          \\ &=\frac1p\Theta(am\Gamma_w^\vee)\exp(o(d))
          \\ &=\frac{\det T_w}{(am)^d\det M}
                                     \Theta(\Gamma_w/(am))\exp(o(d)).
 \end{aligned}                                                        \tag{8}
~~~

Here and below matrix products on lattices denote their images. The error terms in (8) are uniform in the capped weights. The lattice $\Lambda^\vee$ is the union of the $p$ cosets $\theta(r)+\mathbb Z^n$ by character orthogonality. Keeping their centered representatives gives the first bound.

For the second line take the subspace $S E^\perp$ with orthonormal frame $W_w=SP^{\mathsf T}T_w$. In the coordinates of this frame the sublattice $S(\Lambda^\vee\cap E^\perp)$ is $\Gamma_w^\vee$. Indeed $P(\Lambda^\vee\cap E^\perp)=(P\Lambda)^\vee$ and $W_w^{\mathsf T}SP^{\mathsf T}=T_w^{-1}$. Other fibers are translates of this lattice, with centered Gaussian mass maximal at the unshifted lattice by Poisson summation.

The fibers are indexed by projections of $\Lambda^\vee$ onto $E$, which lie in $M^\vee$. For $y\in\Lambda^\vee$ the distance of $Sy$ to $S E^\perp$ is at least $L^{-2}$ times the distance of $y$ to $E^\perp$. Thus the total factor from orthogonal components is between one and

~~~math
                 \Theta(am L^{-2} M^\vee)=\exp(o(d)).
~~~

Indeed every sublattice of $e^t M^\vee$ has covolume at least one by optimality, as in the [dual stability argument](the-largest-doubling-of-repeated-ordinary-subset-sums.md#a-small-exceptional-set-of-coordinates-in-each-fiber). Since $mL^{-2}e^{-t}=L^8$, the [stable Gaussian bound (4)](../2026-12-19/a-logarithmic-digit-alphabet-for-the-exact-finite-support-bound.md#the-volume-bound) gives log mass $O(n e^{-c_a L^{16}})=o(d)$. This proves the second line. The last uses Poisson summation and $\det\Gamma_w=p\det T_w/\det M$ from disintegration along $E$.

At $w=\omega$ the first inequality in (8) loses only a factor $\exp(o(d))$. More precisely, for every fixed $\delta>0$,

~~~math
   \frac1p\Theta((1+\delta)amS\Lambda^\vee)\le e^{o(d)}G_\omega(a).
~~~

For each coordinate $|\theta|\le1/2$ the noncentral terms of the periodized Gaussian divided by the centered term at the smaller scale sum to at most

~~~math
        \sum_{j\in\mathbb Z\setminus\{0\}}
                    \exp(-((1+\delta)^2-1)\pi a^2m^2 j^2/4),
~~~

since $|\theta+j|\ge\max(|\theta|,|j|/2)$ and $\omega_i\le1$. Multiplying the one-dimensional bounds costs $\exp(o(d))$. Apply (8), (7) and (6) at both scales and let $\delta$ decrease to zero. This proves the first formula in (2) for $G_\omega(a)$.

## A comparison allowing arbitrary positive weights

Still under the cap $L^4$, put $J=L_w^{\mathsf T}L_w$. Then

~~~math
       J^{-1}=\sum_i\frac{\omega_i^2}{w_i} u_i u_i^{\mathsf T},
       \qquad
       \sum_i\frac{\|w_i u_i-\omega_i J u_i\|_2^2}{w_i}
                          =\sum_i w_i-\mathop{\mathrm{tr}} J.           \tag{9}
~~~

The second formula follows by expanding the square and using the first. The identity $\sum_i\omega_i u_i u_i^{\mathsf T}=I_d$ gives the cross term $-2\mathop{\mathrm{tr}}J$. In particular $\mathop{\mathrm{tr}}J\le d$.

Fix $0<\eta<1$ and replace each singular value of $L_w$ below $\eta$ by $\eta$ to form $L'$. Then

~~~math
   (\det L_w)\Theta(L_w\Gamma/(am))
          \le(\det L')\Theta(L'\Gamma/(am))
          \le (\det L')\Theta(\eta\Gamma/(am)).
~~~

The first inequality follows by Poisson summation since $`\|(L')^{-\mathsf T} z\|_2\le\|L_w^{-\mathsf T} z\|_2`$ for each $z$. The second follows term by term. Applying (7) and (8) gives

~~~math
       \ln\frac{G_w(a)}{G_\omega(a)}
            \le\ln\det L'+o_\eta(d)
            \le\frac d2\ln(1+\eta^2)+o_\eta(d),                        \tag{10}
~~~

by the arithmetic-geometric mean inequality on the squared singular values, whose sum is at most $d(1+\eta^2)$. Sending $\eta$ to zero proves the desired upper bound.

If the left side of (10) is bounded below by $-o(d)$, we also have

~~~math
           \mathop{\mathrm{tr}}|J-I_d|=o(d).
~~~

Indeed with $\lambda_i'$ the squared singular values of $L'$, the sum of $\lambda_i'-1-\ln\lambda_i'$ is at most $d\eta^2+o_\eta(d)$. The inequality $x-1-\ln x\ge(\sqrt x-1)^2$ and Cauchy–Schwarz give $\sum_i|\lambda_i'-1|\ll d\eta+o_\eta(d)$. Undoing the replacements costs at most $d\eta^2$. Now use (9) and the frame identity to get

~~~math
   \sum_i|w_i-\omega_i|
       \le\sqrt{d(d-\mathop{\mathrm{tr}}J)}
                             +\mathop{\mathrm{tr}}|J-I_d|=o(d).
~~~

Here the first term bounds the sum of $|w_i-\omega_i u_i^{\mathsf T}J u_i|$. The second bounds the remaining weighted sum of absolute quadratic forms of $J-I_d$.

Finally suppose $w_i$ are unrestricted with sum $d$. Set $w_i'=\min(w_i,L^4)$. In $G_w(a)$ omit the factors at the at most $d/L^4$ changed positions, then periodize the remaining Gaussian factors. Every resulting one-dimensional factor has nonnegative Fourier coefficients by Poisson summation. Reinserting the missing periodized factors with weights $L^4$ therefore retains at least the product of their constant coefficients in the average over $r$. Each such coefficient is $L^2/(am)$. This proves

~~~math
          G_w(a)\le \exp(o(d))\frac1p
            \Theta(am\mathop{\mathrm{diag}}((w_i')^{-1/2})\Lambda^\vee).
~~~

The right side obeys exactly the upper estimate in (10) for $w'$ by its proof. Under near equality we obtain $\sum_i|w_i'-\omega_i|=o(d)$, and the removed weight $d-\sum_i w_i'$ is then $o(d)$. This proves (3) for the Gaussian problem.

## A sharp cutoff and an entropy constraint

For each $a>0$,

~~~math
                  |S_w(c)|\le p G_w(a)e^{\pi a^2 cd}.
~~~

The choice $a=(2\pi c)^{-1/2}$ gives the upper bound in (2) and transfers (3) to the count once the lower bound is proved.

For $0<c'<c$ put $a'=(2\pi c')^{-1/2}$ and take the law on frequencies proportional to $\exp(-\pi(a')^2 R_\omega)$. Under this law $R_\omega/d$ tends in probability to $c'$. Indeed the log moment generating function of $R_\omega$ divided by $d$ tends to $-\tfrac12\ln(1-2c'z)$ at every fixed $z<1/(2c')$ by the Gaussian formula in (2). Apply exponential Markov bounds with small positive and negative $z$, using derivative $c'$ at zero. For $0<\delta<c'$ the interval $(c'-\delta,c)$ therefore gives

~~~math
       |S_\omega(c)|\ge (1-o(1))p G_\omega(a')
                                  \exp(\pi(a')^2(c'-\delta)d).
~~~

Send $\delta$ to zero and $c'$ to $c$. This proves the remaining count claims.

For any law $Q$ put $`\sigma_i=(\mathbb E_Q\theta_i^2)^{1/2}`$. Unless $Q$ is supported at zero all these numbers are positive. Choose $w_i=d\sigma_i/\sum_j\sigma_j$. Under the constraint of (4),

~~~math
              \mathbb E_Q R_w=m^2(\sum_i\sigma_i)^2/d\le cd.
~~~

Relative entropy against the law proportional to $\exp(-\pi a^2R_w)$ gives $H(Q)\le\ln(pG_w(a))+\pi a^2cd$. Take the optimizing $a$ above to obtain the upper bound and (3) for the normalized profile in case of near equality. The trivial law at zero cannot approach the maximum. Indeed the count formula at $c$ exceeds that at $c/2$ by a factor $\exp((\ln2)d/2+o(d))$. Conversely the uniform law on $S_\omega(c)$ satisfies the constraint by Cauchy–Schwarz, proving (4).

## Adding a small Gaussian in the projected space

Here $w=\omega$, $S=\mathop{\mathrm{diag}}(\omega_i^{-1/2})$ and $W=W_\omega$ has rows $\sqrt{\omega_i}u_i^{\mathsf T}$. Take the Gaussian probability $\mathcal P$ on $mS\Lambda^\vee$ proportional to $`\exp(-\|y\|_2^2/(2c))`$. The uniform probability on the vectors $mS\theta(r)$ for $r\in S_\omega(c)$ is pointwise at most $\exp(o(d))\mathcal P$. Indeed each such vector has squared norm at most $cd$, and by (8) at $a=(2\pi c)^{-1/2}$ the normalizing sum is $|S_\omega(c)|\exp(-d/2+o(d))$.

Decompose $y=Wz+y_\perp$ under $\mathcal P$. For every fixed $\beta>0$,

~~~math
            \Pr_{\mathcal P}(\|y_\perp\|_2>\beta\sqrt d)
                     \le\exp(-\beta^2d/(4c)+o(d)).                    \tag{11}
~~~

Indeed multiplying the weights by $`\exp(\|y_\perp\|_2^2/(4c))`$ still costs at most $\exp(o(d))$ by the orthogonal component estimate in (8) at the enlarged variance.

For fixed $b>0$ let $Z_b$ be an independent centered Gaussian of covariance $b I_d$, with density $g_b$. We claim that the density of $z+Z_b$ is bounded pointwise by

~~~math
                               e^{o_b(d)} g_{c+b}.                     \tag{12}
~~~

To check this write $B=m\Gamma^\vee$. For each possible $y_\perp$ the points $z$ form a translate of $B$. For $h=cb/(c+b)$ use the identity $g_c(z)g_b(v-z)=g_{c+b}(v)g_h(z-cv/(c+b))$. The sum of the last factor over any translate of $B$ is at most $\sum_{z\in B}g_h(z)$ by Poisson summation. The total weight $`\sum_{y_\perp}\exp(-\|y_\perp\|_2^2/(2c))`$ is $\exp(o(d))$ by (8). In the normalizing sum keep just the central fiber. Thus the ratio of the density to $g_{c+b}$ is bounded by

~~~math
     \exp(o(d))\frac{\sum_{z\in B}g_h(z)}{\sum_{z\in B}g_c(z)}
       =\exp(o(d))\frac{\Theta(\sqrt{2\pi h}\,\Gamma/m)}
                              {\Theta(\sqrt{2\pi c}\,\Gamma/m)}
       =\exp(o_b(d))
~~~

by (7), proving (12).

## From the projected Gaussian to the individual phases

The function

~~~math
              F(y)=\frac1d\sum_i\omega_i f_i(y_i/\sqrt{\omega_i})
~~~

has Lipschitz constant at most $1/\sqrt d$ by Cauchy–Schwarz. For a centered Gaussian $G$ with covariance $(c+b)I_d$ the mean of $F(WG)$ differs from the prediction in (5) by at most $\sqrt b$ by coupling with an independent Gaussian increment, since all $u_i$ are unit vectors.

For completeness, if $G$ is centered Gaussian of covariance $v I$ and $f$ has Lipschitz constant $1/\sqrt d$, then

~~~math
       \Pr(|f(G)-\mathbb E f(G)|>t)
                              \le 2\exp(-2dt^2/(\pi^2 v)).
~~~

For smooth $f$ use Jensen's inequality to bound the centered exponential moment by that of $f(G)-f(G')$ for an independent copy $G'$. Integrate the derivative of $f(G'\cos u+G\sin u)$ over $[0,\pi/2]$ and apply Jensen with uniform $u$. The velocity is independent of the position and has covariance $v I$, so the exponential moment at $\lambda$ is at most $\exp(\pi^2\lambda^2v/(8d))$. Optimize over either sign of $\lambda$. Gaussian smoothing and passage to the limit give the Lipschitz case.

Apply this bound to $F(WG)$ and then (12) to $F(W(z+Z_b))$. Choose $b$ so small that $3\sqrt b<\epsilon/4$ and take $\beta=\epsilon/4$ in (11). With probability at least $1-\exp(-c_0d)$ the noise has norm at most $2\sqrt{bd}$ by the same concentration bound for the scaled norm. The Lipschitz bound, (11) and the mean comparison therefore give exponential concentration of $F(y)$ about the prediction in (5) under $\mathcal P$. Transfer by pointwise domination to the uniform law on the centered representatives. This proves (5).

The count and the Gaussian phase law follow under (1). They do not yet exclude (1) or improve the fourth-root lower bound for ordinary binary entropy.
