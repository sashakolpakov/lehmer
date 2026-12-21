# A uniform collision error at small total log measure

## Statement

Let $P$ be the monic minimal polynomial of a nontorsion algebraic unit, $j\ge1$, $Q=P^j$, $D=\deg Q$ and $h=\ln M(Q)=j\ln M(P)$. Work in $R=\mathbb Z[X]/(Q)$, write $x=X\bmod Q$, and use Haar probability on the torus of additive characters of $R$. Write $y_i\in\mathbb R/\mathbb Z$ for the turn at $x^i$, and $`\|y_i\|`$ for distance to the nearest integer. Put

~~~math
 \mathcal P(t)=\lim_{n\to\infty}\frac1n\ln
        \mathbb E\exp\left(t\sum_{i=0}^{n-1}\cos(2\pi y_i)\right),
 \qquad b=\max\{h,\mathcal P(h)/h\},\quad L=\ln(1/b).
~~~

For independent fair binary words $F,G$ of length $n$ put
$B_j(n;P)=-\ln\Pr(Q\mid F-G)$.
The constants below are absolute. As $h\to0$, uniformly including growing $j$,

~~~math
     L\longrightarrow\infty,\qquad
     \boxed{\displaystyle 0\le h-\lim_{n\to\infty}B_j(n;P)/n
                    \le h\exp(-cL/h).}                              \tag{1}
~~~

In particular the upper bound is $o(\exp(-A/h))$ for **every** fixed $A$. This improves the [truncated Gaussian estimate](../2026-12-20/a-truncated-gaussian-bound-for-each-new-phase-and-ordinary-binary-atoms.md#how-much-the-truncation-costs) in the length limit. All width thresholds below may depend on $Q$. We do not assume a positive lower bound on $h$.

The main estimate concerns the entropy of the integer carries of an arbitrary random orbit. We use two kinds of observations. First we locate a short interval containing a lift of each turn. Then we measure a linear combination of preceding lifts with squared coefficient norm $O(h)$. The second observations distinguish rare predictions at information cost proportional to their probability times $\ln(1/h)$, even when the probability is much smaller than the error probability of an individual test.

## The critical pressure with repeated roots

For $t\ge0$ the limit defining $\mathcal P(t)$ exists and equals a supremum by nonnegative Fourier expansion. We use

~~~math
             \mathcal P(h)=o(h),\qquad
             \mathcal P(2h)\ge h .                                  \tag{2}
~~~

For the second bound, for any fixed $Q$ each orbit with a specified list of centered carries has Haar mass at most $C_Q e^{-nh}$. In fact the first $D$ turns are Haar coordinates. Differences of two lifts with the same carries solve the homogeneous real recurrence. In its companion matrix coordinates the initial difference and the difference after $n-D$ steps are bounded. Project the latter onto the expanding generalized eigenspaces, of determinant growth $e^{(n-D)h}$, and use the initial bound on the complementary coordinates. Conversely for each fixed $0<r<1/4$ the event $`\max_{i<n}\|y_i\|\le r`$ has mass at least $c_{Q,r}e^{-nh}n^{-C_Q}$. Take a small box in the contracting directions, the inverse image under $n$ steps of a small box in the expanding directions, and a polynomially shrinking box on the neutral space. Inverse powers on the expanding space are bounded, as are forward powers on the contracting space. This gives $\mathcal P(t)\ge t-h$ by taking the length limit and then $r\downarrow0$. The same boxes in the collision integral
$\mathbb E\prod_{i<n}\cos^2(\pi y_i)$ give the left inequality of (1), with existence of the limit by subadditivity of $B_j$.

Here are details for using the [full limiting pressure proof](../2026-12-19/the-full-limiting-pressure-for-arbitrary-contracting-conjugates.md#statement) in the first bound of (2). In that proof replace the list of contracting roots by the list with multiplicities, of total log mass $h$, and the additive group by $R$. Independent copies of a node in the list can be assigned to different parts. The following checks explain why the estimates and the order of limits are unchanged.

* On any sublist with $l$ copies of $z$, use the sequences $\binom{i}{a}z^{i-a}$ for $0\le a<l$. The orthogonal complement on the Hardy space is the Blaschke product with those multiplicities times the Hardy space, by vanishing of precisely those Taylor derivatives. Thus the [projection formula](../2026-12-19/all-orders-decay-of-the-sparse-return-pressure.md#projection-identities-at-arbitrary-multiplicity) and forward action on projected monomials hold. The [fourth moment extraction](../2026-12-19/a-grid-piece-from-a-large-fourth-moment.md#statement) extends by perturbing the radii to distinct nodes respecting conjugation. For a fixed list the Blaschke products converge uniformly on the circle, hence the projection columns at zero converge in $\ell^2$ and $\ell^4$. Use half the original fourth moment threshold. The extracted denominators stay bounded in this limit since the maximum occupied cell mass is at least the least individual mass. Pass to a constant selection of indices and denominator and take the limit. There are no ties for the retained cells at small grid parameter.
* In the [continuous grid coordinates](../2026-12-19/the-critical-pressure-from-a-moving-gaussian-covariance.md#coordinates-at-the-grid-spacing), replace $l$ identical diagonal entries $a_z+\mathrm i w_z$ of the matrix in a cell by one lower Jordan block of that size, and replace the vector of ones there by the first basis vector. The coordinates of the resulting exponential orbit are $e^{-(a_z+\mathrm i w_z)t}(-t)^v/v!$ for $0\le v<l$. The Gram matrix is positive definite by linear independence of these exponential polynomials, for example by their distinct pole orders after Laplace transformation. The identities $`A_c+A_c^*=v_c v_c^*`$, $`\|v_c\|^2=2m h_c`$ and the bound from triangularization follow by the same differentiation and trace calculation. Use conjugate blocks at conjugate nodes. At integer powers these vectors after the grid rotation are fixed linear transforms of the Taylor derivatives at each node. In the [grid transfer estimate](../2026-12-19/grid-transfer-for-the-continuous-covariance.md#the-spectral-density-on-the-line) the determinant ratio for $D_b(y)$ is the same product over the list, with repetitions. In particular the transfer conclusion also follows by distinct radial perturbations for a fixed list and fixed grid denominators. The line densities converge in $L^1$ by the product formula and the common integrable bound $|1-D_b(y)|^2\ll(1+|y|)^{-2}$ for this fixed list. The choices of sublist have a constant subsequence.
* The [integer filters](../2026-12-19/separating-finitely-many-grids-with-integer-polynomials.md#choosing-integer-differences-with-positive-means) and [avoidance on the remaining list](../2026-12-19/avoiding-resonances-on-the-remaining-conjugates.md#statement) use these grid, projection and transfer identities, counting masses with repetitions. Choosing the differences of powers uses only translation, monotonicity of cosine means and Cauchy–Schwarz on the character torus. Multiplication by $x$ is a group automorphism, and the two-copy argument for monotonicity and the Fourier normalization hold on this torus as well.
* Both observations of the [covariance and information argument](../2026-12-19/the-full-limiting-pressure-for-arbitrary-contracting-conjugates.md#one-observation-and-two-information-sums) are determined by the same sum in $R$ and the grid signs. Indeed congruence modulo $P^j$ forces agreement of every derivative used, even for a node shared by several parts. Division by a common power is valid in $R$. Thus (3)–(14) of that proof hold with total mass $h$. Perturbations above were used only for the two geometric selection estimates. No perturbation of the ring, its means, or the random walk is required. All dimensions are fixed in the width limit there, and the subsequent estimates depend on the total mass and fixed tolerances. The same contradiction proves (2).

## An interior interval and a source of noise

All subsequent arguments need only (2) and the recurrence. Set $J=\ln(1/h)$ so $1\ll L\le J$ for small $h$, and set

~~~math
                \delta=b^{1/8},\qquad
                m=\lceil C_0 J/L\rceil
~~~

with a sufficiently large absolute $C_0$. Let $Y$ be **any** random character, with turns $y_i$. Write $`U=\mathbb E\sum_{i<w}\|y_i\|^2`$ over $0\le i<w$. We first consider a central interval $I$ of length $w/4$ at distance at least $w/4$ from both ends, with integer rounding allowed. For simplicity take $w$ divisible by four. Denote by $C_I$ all the ordinary centered carries, namely $Q(S)y$ on the rows fitting in $I$, on choosing centered representatives, with $S$ the forward shift.

We will prove, taking terms proportional to $U$ as zero when $U=0$,

~~~math
 \mathsf H(C_I)\le
      O_Q(\ln(2w))+ C h U\left(J+\frac1L\ln\frac{ew}{hU}\right).
                                                                         \tag{3}
~~~

Let $W$ be an independent character with density proportional to
$\exp(2h\sum_{i<w/2}\cos(2\pi W_i))$ relative to Haar, with $W_i$ its turns. For sufficiently large $w$ at fixed $Q$,

~~~math
               \frac2w\sum_{i\lt w/2}\mathbb E\|W_i\|^2\ll b.
                                                                         \tag{4}
~~~

Indeed the derivative of the normalized log integral at $2h$ is at least its secant from $h$. The value at $h$ is at most $hb$ and that at $2h$ is at least $h-hb$ by (2) and the width limit. Use $`1-\cos(2\pi z)\ge8\|z\|^2`$.

Independently choose an integer $a$ uniformly among offsets such that $[a,a+w/2)$ lies in $[0,w)$ and contains $I$. There are at least $w/4$ choices. Observe $a$ and the translated character with turns $W_i+y_{a+i}$. Relative to the observation with $Y=0$, the mean conditional relative entropy given $Y$ is at most $C hU$. Indeed for fixed $a,Y$ the log density difference integrated under translation is

~~~math
      2h\sum_{i\lt w/2}\mathbb E\cos(2\pi W_i)
                   (1-\cos(2\pi y_{a+i}))
       \le C h\sum_{i\lt w/2}\|y_{a+i}\|^2 ,
~~~

using inversion symmetry. At each $i\in I$ the noise $W_{i-a}$ has mean squared distance $O(b)$ by averaging over $a$ in (4). Each use of this experiment has fresh noise and offset.

## Locating the turns and choosing the lifts

Use $m$ such observations, collectively $A$. Their information about $Y$ is at most $CmhU$ by comparison with the product of the reference laws. At each site $i\in I$ estimate $y_i$ to distance at most $\delta$ with failure probability at most $h^8$, conditional on every $Y$. In fact one reading fails at distance $\delta/3$ with probability $O(b/\delta^2)$ by (4). Choose a reading of smallest radius containing strictly more than half the readings about it. When a strict majority is within $\delta/3$ this estimate is within $\delta$. The failure bound follows by the binomial estimate $2^m(Cb/\delta^2)^{m/2}\le h^8$ for large $C_0$.

Choose a fixed seam $c\in[.48,.52]$ satisfying

~~~math
              \sum_{i\in I}\Pr(\|y_i-c\|\le4\delta)\ll\delta U .
                                                                         \tag{5}
~~~

Averaging over $c$ proves existence since only turns with $`\|y_i\|>.4`$ can contribute for small $h$. Let $g$ on the circle be the lift into $[c-1,c)$ outside distance $4\delta$ of the seam, linearly interpolated across the omitted arc. It agrees with the centered lift near zero, is bounded by one and has Lipschitz constant $O(1/\delta)$.

Write the estimate at each site in $[c-1,c)$. If it is nonnegative take $t_i$ to be the actual lift of $y_i$ in $[c-1+3\delta,c+3\delta)$ and $I_i=[-.1,.6]$. Otherwise take the lift in $[c-1-3\delta,c-3\delta)$ and $I_i=[-.6,.1]$. These endpoints ensure $`|t_i|\le2\|y_i\|`$ for small $h$. The intervals $I_i$ are known from $A$. An accurate estimate implies $t_i\in I_i$, since the estimate and the true turn can be lifted within $\delta$ of one another in the chosen interval of length one. Also $t_i\in I_i$ always when $`\|y_i\|\le.1`$. Thus, with $`E_i=\{t_i\notin I_i\}`$,

~~~math
   \sum_{i\in I}\Pr(E_i)\le 100 h^8 U,\qquad
   \sum_{i\in I}\mathbb E|t_i-g(y_i)|^2\ll\delta U .                    \tag{6}
~~~

The second estimate follows from (5). The factor $U$ in the first is important at very low energies.

## A linear measurement of the preceding lifts

Write $`Q_*(z)=z^D Q(1/z)`$, so $`Q_*(0)=1`$. Let $B$ be the finite Blaschke product for its open disk zeros with multiplicities, normalized by $B(0)=e^{-h}$. The coefficients are real. Put

~~~math
       T(z)=B(z)/B(0)-1,\qquad
       V(z)=B(z)/(B(0)Q_*(z)).
~~~

Then $T(0)=0$, $V(0)=1$, $T$ is analytic near the closed disk and

~~~math
        \|T\|_\infty\le3,\qquad
        \sum_{l>0}T_l^2=e^{2h}-1\le3h.                               \tag{7}
~~~

The coefficients of $V$ need not decay in the presence of neutral roots. To avoid a boundary term from $V$, use instead the following past convolution identity. Extend $t$ by zero before $I$, and let $`d_i=(Q_* t)_i`$ in causal convolution notation. Thus $d_i$ is the integer carry for every row ending at $i$ after the initial $D$ sites. At those initial sites the $d_i$ are real and bounded by a constant depending on $Q$. For all later sites

~~~math
     t_i+(Tt)_i=d_i+\sum_{l>0}V_l d_{i-l}.                             \tag{8}
~~~

If $V$ has unit-circle poles, or simply to handle all cases at once, reveal along with $A$ the initial $D$ values of $d_i$ rounded to precision $(2w)^{-C_Q}$, at cost $O_Q(\ln(2w))$ in entropy. Here and below choose $C_Q$ large enough. All open disk poles are canceled, so $|V_l|\ll_Q(1+l)^D$ by partial fractions. The earlier sum in (8) is therefore known within $.005$ from the rounded values and all preceding integer carries. Write $A'$ for $A$ augmented by these rounded values. In particular this handles any neutral multiplicity.

To estimate $(Tt)_i$, make another observation as in (4), together with the real vector

~~~math
        O_i=t_i+g(W_{i-a})+N_i \qquad(i\in I),
                \qquad N_i\sim\mathcal N(0,\delta/h)
~~~

with independent Gaussian entries independent of everything else. Compare with the same unshifted reference law for the character and offset, with the additional vector given by $g$ of the observed turns on $I$ plus independent Gaussians of the same variance. Thus under the true law the relative entropy for the extra vector, conditional on $Y,A'$ and the fresh observation, has expectation

~~~math
        \frac h{2\delta}\sum_{i\in I}
          \mathbb E|t_i+g(W_{i-a})-g(W_{i-a}+y_i)|^2\ll h U.           \tag{9}
~~~

Indeed for any two turns $v,y$,

~~~math
          |g(v)+g(y)-g(v+y)|\ll\delta^{-1}\|v\|\|y\|.
~~~

The left side vanishes when both distances are below $.1$. Otherwise the Lipschitz estimate bounds it by $O(\delta^{-1})$ times the smaller distance, which suffices. Now use (4), (6), independence of the fresh observation and $b/\delta^2\le\delta$. This proves (9). With $m$ independent repetitions conditional on $Y,A'$, let $Z$ denote all the new observations. The chain rule and comparison with the product reference give

~~~math
              \mathsf I(Y;Z\mid A')\ll m h U.                          \tag{10}
~~~

For a site $i$ past a fixed initial segment of $I$ the measurement $(TO)_i$ differs from $(Tt)_i$ by a quantity of conditional second moment $O(\delta)$ given $Y,A'$. The Gaussian part contributes at most $3\delta$ by the **row norm** in (7). For the other part, convolve the whole length-$`w/2`$ sequence $g(W_l)$, extended by zero, with $T$. The sum of expected squares of the result is $O(bw)$ by the **operator norm** in (7), (4), and $`|g(v)|\le3\|v\|`$. Averaging its entry at $i-a$ over $a$ gives $O(b)$. Our actual convolution on $I$ differs only by a tail from before $I$. Since $T$ has absolutely summable coefficients, after discarding an initial number of sites depending only on $Q$ this error is at most $\sqrt\delta$ pointwise. Discard at least the initial $D$ sites.

The median of the $m$ measurements estimates $(Tt)_i$ within $.01$ with probability at least $1-h^8$ given **every** $Y,A'$, by $2^m(C\delta)^{m/2}\le h^8$. Consequently given $A'$, the preceding integer carries and $Z$, one can estimate $d_i$ by rounding the estimate of $(Tt)_i$ plus the center of $I_i$ minus the known approximation to the last sum of (8). It is correct outside $E_i$ and the measurement failure event since $.35+.01+.005<1/2$.

## Predicting a rare carry

For each tested $i$ write $\mathcal F_i$ for the information in $A'$ and the preceding integer carries. Thus $\mathcal F_{i+1}$ also contains $d_i$. Round

~~~math
        \mathbb E[(Tt)_i\mid\mathcal F_i]
                +\mathop{\mathrm{center}}(I_i)
                -\text{the known approximation in (8)}
~~~

to the nearest integer $k_i$ and put $R_i=d_i-k_i$. Write

~~~math
      p_i=\Pr(R_i\ne0\mid\mathcal F_i),\quad
      e_i=\Pr(E_i\mid\mathcal F_i),\quad
      M_i=\mathbb E[t\mid\mathcal F_{i+1}]
                       -\mathbb E[t\mid\mathcal F_i] .
~~~

In particular $M_i$ is a **vector** martingale difference for the whole lifted word. Taking the conditional expectation of (8) given $\mathcal F_{i+1}$ gives

~~~math
        |R_i|\le |(T M_i)_i|+.855+
                            2\Pr(E_i\mid\mathcal F_{i+1}).
~~~

Here $.855$ accounts for rounding, the interval radius and the error in (8). For a nonzero integer $R_i$ the constant can be moved to the left leaving $.145|R_i|$. By Cauchy–Schwarz on the single row of $T$, followed by orthogonality of the vector increments,

~~~math
     \sum_i\mathbb E R_i^2
       \ll h\sum_i\mathbb E\|M_i\|_2^2+\sum_i\Pr(E_i)
       \le C h\mathbb E\|t\|_2^2+C h^8 U
       \ll h U.                                                     \tag{11}
~~~

This is a bound summed over histories, with no pointwise variance assumption on the past given a particular history. Using just the operator norm in this step would lose the factor $h$.

Let $`G_i=\{p_i\le h,\ e_i\le h\}`$, measurable in $\mathcal F_i$. We claim

~~~math
                \sum_i\mathbb E[\mathbf1_{G_i}p_i]\ll hU/L .           \tag{12}
~~~

Fix a history in $G_i$. Let $D_i$ be the event that the estimate using $Z$ differs from $k_i$. Its probability is at most $p_i+e_i+h^8\le3h$. The probability that $R_i\ne0$ and $D_i$ holds is at least $p_i(1-h^8)-e_i$. In this last bound the measurement failure probability is multiplied by $p_i$, since the bound was conditional on $Y,A'$ and these determine every carry. Comparing the conditional law of $Z$ given $R_i\ne0$ with its law given just the history, and testing that relative entropy on $D_i$, gives a contribution to the conditional information of at least

~~~math
                (p_i(1-h^8)-e_i)\ln(1/(3h))-p_i\ln 2 .
~~~

This also holds for $p_i=0$, by nonnegativity. We used the elementary binary lower bound $a\ln(1/q)-\ln 2$ for relative entropy with event probabilities $a,q$, applying the displayed upper bound on the reference probability. Other histories cost nonnegative information. Summing the conditional informations for $d_i$ by the chain rule gives at most (10). Using (6) and $m\ll J/L$ proves (12). In particular there is no additive error of order $w h^8$ in (12).

## Entropy of all the carries

Write $H_2$ for binary entropy in nats. For each history the entropy of $d_i$ is $H_2(p_i)$ plus $p_i$ times the entropy of $R_i$ conditional on being nonzero. The latter weighted term is bounded by a constant times the conditional second moment of $R_i$, by comparison with weights proportional to $e^{-r^2}$ on the nonzero integers. Its total cost is $O(hU)$ by (11). On $p_i>h$ use $H_2(p_i)\le p_i\ln(e/h)$ and (11). The histories with $e_i>h$ have total probability at most $100h^7U$. On the remaining histories use concavity with (12), giving total binary entropy at most

~~~math
                C\frac{hU}{L}\ln\frac{ewL}{hU}.
~~~

The discarded initial integer carries cost $O_Q(1)$, since each lies in a fixed bounded alphabet. We have thus bounded the entropy of the lifted carries conditional on $A'$. The information of $A'$ about $Y$ is at most $CmhU+O_Q(\ln(2w))$.

Given all the lifted carries the vector $t$ is in a real affine space of dimension at most $D$ by the exact recurrence. The signs with equality at the $2|I|$ hyperplanes $t_i=\pm1/2$ determine the corrections back to centered lifts, hence all centered carries on $I$. The number of sign patterns in dimension $D$ is at most $\sum_{l=0}^D2^l\binom{2|I|}{l}$ by induction adding one hyperplane, including boundary faces. This costs $O_Q(\ln(2w))$ in entropy. Since $C_I$ is a function of $Y$, these estimates prove (3).

## From the interior bound to the collision rate

It suffices to take $n$ a power of two tending to infinity at fixed $Q$. Let $`U_n=\mathbb E\sum_{i<n}\|y_i\|^2`$ on $[0,n)$, under any law. For each power of two $l\le n/8$ split $[2l,4l)$ into its two length-$`l`$ halves and apply (3) to them with the respective enlarged intervals $[l,5l)$ and $[2l,6l)$. Reflect the intervals about the midpoint of $[0,n)$ for the right half. A translated observation on a subinterval is permitted since the common initial shift is absorbed into the source character. The enlarged intervals have bounded overlap, so their lengths sum to $O(n)$ and their expected energies sum to $O(U_n)$. Uncovered end sites and intervals below the fixed width threshold cost $O_Q(1)$. Only $O_Q(\ln(2n))$ carry rows cross boundaries, each with a fixed finite alphabet. Summing (3) by concavity, or the log-sum inequality, gives

~~~math
       \mathsf H(C_{[0,n)})\le O_Q(\ln^2(2n))
               + C h U_n\left(J+\frac1L\ln\frac{en}{hU_n}\right).
                                                                         \tag{13}
~~~

Take the source law with density proportional to $\prod_{i<n}\cos^2(\pi y_i)$ relative to Haar. Its normalizing integral is the collision probability by Fourier inversion. The relative entropy to Haar is at least $nh-\mathsf H(C_{[0,n)})-O_Q(1)$ by the carry cell bound at the beginning of the proof. On the other hand it equals $B_j(n;P)+\mathbb E\sum_i\ln\cos^2(\pi y_i)$, which is at most $B_j(n;P)-\pi^2 U_n$ by integrating the tangent inequality. With $u=U_n/n$ this gives

~~~math
      h-B_j(n;P)/n\le
        O_Q(\ln^2(2n)/n)
          +C h u\left(J+\frac1L\ln\frac{e}{hu}\right)-\pi^2 u .
~~~

Since $hJ\to0$ and $L\to\infty$, the last two terms together are bounded by
$C(h/L)u\ln(1/u)-u$ for sufficiently small $h$. Maximizing over $u\ge0$ and taking the width limit proves (1).

## Consequence for the Abel test

Let $s_{k,1}$ be the [rates one collision below the square](an-abel-test-one-collision-below-the-square.md#the-rate-at-a-real-exponent). Under failure of uniform ordinary growth,

~~~math
          k\ln k\,s_{k,1}\longrightarrow\infty ,
       \qquad
       \frac{\sum_{k\ge3}s_{k,1}z^k}{\ln\ln(1/(1-z))}
                           \longrightarrow\infty\quad(z\uparrow1).
~~~

Indeed, fix any $A>0$. By [density of the available log measures](an-abel-test-one-collision-below-the-square.md#under-failure-every-small-positive-rate-can-be-tested), at order $k$ take $P$ with $h=k\ln M(P)\sim A/\ln k$. In the length limit in (3) of that note the ordinary rate is at most $h/k$, and (1) gives

~~~math
            s_{k,1}\ge h/k-kh\exp(-cL/h)=(1-o(1))h/k .
~~~

Here $L\to\infty$ even along this choice of increasing orders. Take the lower limit for each fixed $A$, then let $A$ increase. The Abel assertion follows by comparison with the sum of $1/(k\ln k)$ up to $(1-z)^{-1}$. Consequently even a finite lower limit of this normalized Abel sum would imply uniform growth. No such upper estimate is proved here.

More generally the same argument works uniformly over $0<r\le1$,

~~~math
            \inf_{0\lt r\le1}\frac{k\ln(k^2/r)}{r}\,s_{k,r}
                            \longrightarrow\infty .                  \tag{14}
~~~

Indeed take $h\sim A/\ln(k^2/r)$ along any sequence of $k\to\infty$ and choices of $r$. The relative error in the lower bound $rh/k-kh\exp(-cL/h)$ is $(k^2/r)\exp(-cL/h)\to0$ for every fixed $A$. This also strengthens the [reciprocal sum of the zeros](the-zeros-in-the-exponent-of-the-collision-average.md#the-reciprocal-sum).
