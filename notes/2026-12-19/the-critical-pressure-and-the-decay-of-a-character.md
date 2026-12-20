# The critical pressure and the decay of a character

A positive critical pressure on the scale of the log measure would force a single small set of values to work for **every adaptive list of powers**. Start at zero, choose a power from a fixed interval, add or subtract it with a fair sign, and repeat. The choice of the next power may depend on the entire history and use extra randomness independent of the next sign. Repetitions are allowed. For every such rule a specified fraction of the paths must stay inside the small set from start to finish. Even if an opponent chooses the powers, the signs can be chosen online to keep the path in this set.

This gives an obstruction involving ordinary addition in the original prime cycle. For algebraic powers we also relate the size of the set to the **first positive point of the limiting pressure**. A nonzero rate of spreading in a vanishing fraction of the usual number of steps would force a jump in the derivative of that pressure.

## One set for all choices of the powers

Let $\alpha$ be a nontorsion algebraic unit with $H=\ln M(\alpha)$. Use the exponential pressure on the character torus of the additive group $\mathbb Z[\alpha]$, with Haar probability and $\cos y_v=\Re\chi(v)$. Put

~~~math
 F_n(t)=\int\exp\left(t\sum_{j=0}^{n-1}\cos y_{\alpha^j}\right),
 \qquad
 P(t)=\lim_{n\to\infty}\frac{\ln F_n(t)}n .
~~~

The limit exists by supermultiplicativity. At $t=H$ this pressure differs by $O(H^2)$ from the log rate of the [signed return partition](the-critical-pressure-at-one-real-expanding-conjugate.md#the-limit-at-a-salem-unit) at weight $H/2$ per occupied site for small $H$. The comparison of integrands there works for every unit.

**Theorem.** Fix $0<b<\delta<1$. Suppose $P(H)\ge\delta H$. For all sufficiently large $n$ at this unit, put

~~~math
          k=\left\lfloor\frac{\delta nH}{4\ln(1/b)}\right\rfloor .
~~~

There is a single set $D\subset\mathbb Z[\alpha]$ containing zero, of size

~~~math
                       |D|\le\exp((1-\delta/2)nH),                    \tag{1}
~~~

with the following properties for walks using any of $1,\alpha,\ldots,\alpha^{n-1}$ as steps.

* For **every** choice of the successive steps before their fresh fair signs, the probability that all $k$ partial sums lie in $D$ is at least $\max(2^{1-k},b^k/2)$.
* There is a deterministic rule for signing each proposed step that keeps every partial sum in $D$ through step $k$, against every sequence of proposals.
* At any stopping time up to step $k$ the negative log of the largest atom of the position is at most $(1-3\delta/4+o(1))nH$.

Shorter walks are covered by extending them to length $k$. The estimate on $D$ costs a fixed fraction of the ordinary exponent. For comparison, $n^{-1}$ times the log binary count lies between $H(1-O(e^{-c/H}))$ and $H+O_\alpha(\ln n/n)$ for small $H$, by the [native peak estimate](../2026-12-18/a-sharp-linear-lower-bound-for-binary-hasse-readings.md#the-native-estimate-with-a-repeated-factor) and the embedding bound.

## A finite inequality

Work on the character group of a finitely generated abelian group in which doubling is injective. This includes the odd prime cycle. For labels $v_0,\ldots,v_{N-1}$ let $F_N$ be defined by the same integral with these labels. At a fixed $t>0$ set

~~~math
    f(x)=\frac1{F_N(t)}\int\cos y_x\,
                          \exp\left(t\sum_{j\lt N}\cos y_{v_j}\right).
~~~

Expansion in characters gives $f(x)\ge0$, $f(0)=1$ and

~~~math
                             \sum_x f(x)=e^{Nt}/F_N(t).
~~~

Indeed the exponential has absolutely summable nonnegative Fourier coefficients and is invariant under character inversion. The sum is its value at the trivial character after normalization.

Suppose a set of permitted steps $v$ satisfies $f(v)\ge b>0$. For every $x$ and every such $v$,

~~~math
          \frac{f(x+v)+f(x-v)}2
             =\mathbb E_t(\cos y_x\cos y_v)
             \ge f(x) f(v)\ge b f(x).                               \tag{2}
~~~

The expectation uses the normalized exponential weight. The inequality follows from the [two-copy calculation](../2026-12-18/a-contour-shift-and-a-zero-interval-for-the-sparse-pressure.md#monotonicity-of-the-local-expectations). In two independent copies use the sum and difference of two Haar characters. The joint law is preserved since doubling on the character group is onto. The two cosine differences in the covariance become products of sines, and expansion of the common density in products of cosines gives a sum of squares with nonnegative coefficients.

Write $X_i$ for a walk from zero with the indicated step choices and fair signs. By (2), $b^{-i}f(X_i)$ is a submartingale. It applies also if the next step uses extra randomness independent of the new sign. Put

~~~math
                        D=\{x:f(x)\ge b^k/2\}.
~~~

Stop at the first exit from $D$ through step $k$, or at $k$ if there is no exit. On exit the stopped value is at most $1/2$, while on survival it is at most $b^{-k}$. Its expectation is at least one. This gives survival probability at least $b^k/2$. For the deterministic rule choose the sign with larger $f$ at each step. Inductively $f(X_i)\ge b^i$. Both signs work at the first step by evenness, giving the separate survival bound $2^{1-k}$ for $k\ge1$. We have proved these assertions with

~~~math
                 |D|\le 2 b^{-k}e^{Nt}/F_N(t).                        \tag{3}
~~~

Moreover, without stopping, $\mathbb E f(X_k)\ge b^k$. Hence **each** endpoint law satisfies

~~~math
          -\ln\max_x\Pr(X_k=x)\le Nt-\ln F_N(t)+k\ln(1/b).           \tag{4}
~~~

The same bound holds for the negative log of the largest atom at any stopping time bounded by $k$, by the stopped submartingale inequality.

## Obtaining all $n$ steps

For the geometric list put $m_i=\mathbb E_t\cos y_{\alpha^i}$ at width $N$. At width $L$ the average of these $L$ means is at least $\ln F_L(t)/(Lt)$ by convexity. Choose a position attaining at least the average. Monotonicity under adding couplings follows by differentiating and applying (2) before its last inequality. Multiplication by the unit is an automorphism, so translating the list translates the means. Use all $n$ translates of the width-$`L`$ list starting at $0,\ldots,n-1$ inside width $N=n+L-1$. Thus $n$ consecutive steps have means at least the displayed average in the same law. Divide labels and the set $D$ by the common initial power to start at one.

At $t=H$ choose $L$ fixed at the unit, sufficiently large that this average is at least $b$. Then $Nt-\ln F_N(t)\le(1-\delta+o(1))nH$ as $n\to\infty$. Equations (3) and (4) prove (1) and the peak bound.

More generally, at any $t>0$ the same proof works for every $`0<b<P'_-(t)`$, since $(\ln F_L)'(t)/L$ has lower limit at least $`P'_-(t)`$ by backward secants.


## A stronger obstruction at the onset of pressure

For a sequence $\alpha_i$ of units with $H_i\to0$, pass to a locally uniform limit

~~~math
               p(\lambda)=\lim_i P_i(\lambda H_i)/H_i .
~~~

Such limits exist along subsequences by convexity and the common Lipschitz bound one. The limits are nonnegative, nondecreasing, and at least $`(\lambda-1)_+`$ by the [biased collision estimate](the-critical-pressure-at-one-real-expanding-conjugate.md#the-limit-at-a-salem-unit). Set

~~~math
         \lambda_*=\inf\{\lambda\ge0:p(\lambda)>0\}\in[0,1],
                \qquad m_*=p'_+(\lambda_*).
~~~

At a given unit let $A(n,k)$ be the supremum of the negative log peak in (4) over adaptive walks on its first $n$ powers with at most $k$ steps. Define

~~~math
  B=\lim_{\epsilon\downarrow0}\limsup_i\limsup_{n\to\infty}
       \frac{A_i(n,\lfloor\epsilon nH_i\rfloor)}{nH_i}.
~~~

The outer limit exists by monotonicity. We have

~~~math
                 \boxed{\displaystyle B\le\lambda_*m_*.}             \tag{5}
~~~

In particular $B=1$ would imply the full limiting law $`p(\lambda)=(\lambda-1)_+`$, by the Lipschitz and lower bounds. Even $B>0$ forces a positive threshold and a positive right derivative at the threshold.

Here the saving beyond (4) comes from the entire list of values of $f$, using moments higher than one. For $1<s\le2$ put $r=s/(s-1)$. The Hausdorff–Young inequality gives

~~~math
                \sum_x f(x)^r
                  \le \left(\frac{F_N(st)}{F_N(t)^s}\right)^{1/(s-1)}.
~~~

This is interpolation of the Fourier coefficient map from $L^1$ to $\ell^\infty$ and from $L^2$ to $\ell^2$, with Haar probability. If the endpoint law has peak $a$, Jensen's inequality gives $b^{kr}\le \mathbb E f(X_k)^r\le a\sum_x f(x)^r$, with the same estimate after bounded stopping. Thus

~~~math
             -\ln a\le
         \frac{\ln F_N(st)-s\ln F_N(t)+s k\ln(1/b)}{s-1}.            \tag{6}
~~~

The same right side plus $r\ln 2$ bounds $\ln|D|$ for the single set in (3).

Fix a differentiability point $`\lambda>\lambda_*`$ of $p$ and $0<b<p'(\lambda)$. By convexity and local uniform convergence we have $b<P'_{i,-}(\lambda H_i)$ eventually. Apply the preceding translate argument at each such unit with $t=\lambda H_i$. Take the upper limit first in $n$ at fixed unit, then in $i$. The right side of (6) divided by $nH_i$ gives the bound

~~~math
                 \frac{p(s\lambda)-s p(\lambda)
                         +s\epsilon\ln(1/b)}{s-1}.
~~~

Send $\epsilon\downarrow0$ first and then $s\downarrow1$. This gives $B\le\lambda p'(\lambda)-p(\lambda)$. Finally let $`\lambda\downarrow\lambda_*`$ through differentiability points. The derivatives converge to $`m_*`$ and $`p(\lambda_*)=0`$, proving (5).

## The original prime cycle

Take the [selected near-minima at the original prime](one-abel-average-for-the-critical-return-and-a-central-frequency.md#the-prime-calculation), writing $p$ for the prime, $n$ for its bit length, $x$ for the multiplier and $h$ for the log binary count per site. Thus $h\to0$, $nh\to\infty$, and the loss $Q$ on doubling satisfies $Q=o(nh)$. Write $Z_w$ for the signed return polynomial in that prime field.

Suppose for fixed $0<b<\delta<1$ along these inputs

~~~math
                      \ln Z_n(h/2)\ge\delta nh .
~~~

Then (1) and all three conclusions hold in the additive group of $\mathbb F_p$ with $H$ replaced by $h$, at **this very width** $n$. In particular, a single online rule for choosing the powers with fresh fair signs and negative log peak at least $(1-\delta/2)nh$ at the indicated number of steps excludes this lower bound for sufficiently large inputs.

Indeed choose $L=o(n)$ with $Q=o(Lh)$ and $L\to\infty$. By the [cut estimate (3) and exact lifting through the original width](one-abel-average-for-the-critical-return-and-a-central-frequency.md#the-abel-comparison), $\ln Z_L(h/2)/(Lh)\ge\delta-o(1)$. Let $F_w(h)$ be the exponential average on the prime cycle. On the first $n$ sites $\ln F_n(h)\ge\ln Z_n(h/2)$, and the analogous inequality holds at width $L$, by $e^{h\cos y}\ge1+h\cos y\ge0$. Extend to $N=n+L-1$ for the translate argument. Positivity of the Fourier coefficients gives $F_N(h)\ge F_n(h)$. There is no lifting requirement at this extended width. Therefore the fixed $b<\delta$ works, and $Nh-\ln F_N(h)\le(1-\delta+o(1))nh$. Equations (3) and (4) give the assertions in the original prime.

## An example of spreading with few steps

For comparison, suppose a conjugate has modulus $e^g$ with $g>0$ tending to zero. One obtains

~~~math
             B\ge\limsup_i g_i/H_i
~~~

for any such choices on the sequence above. Put $s=\lfloor1/g\rfloor$ and $L=\lceil\ln(16/g)/g\rceil$. In each complete block of $L$ sites independently choose one of its first $s$ exponents uniformly and use a fair sign. Within the block after dividing out its initial power, any different signed choices differ at the given embedding by at least $g$. For distinct exponents use the difference of moduli and for equal exponents use opposite signs. Each choice has modulus at most $\mathrm e$ there. In comparing two walks at their last different block, the earlier blocks contribute after normalization at most $2\mathrm e/(e^{gL}-1)<g$. Hence the choices are recovered from the total. The negative log peak is $\lfloor n/L\rfloor\ln(2s)$, with $\ln(2s)/L\sim g$. The number of steps divided by $nH$ is at most $1/(LH)\to0$ since $g\le H$.

This recovers the limiting pressure law when one real conjugate carries asymptotically all the log measure. To use (5) in general one still needs a lower bound on the spreading of signed sums when no individual conjugate carries a substantial fraction. The bound $B=1$ remains open in that case.

## Coding the entire contribution from bounded lists

The preceding example extends to the **sum** of the log moduli of any bounded number of expanding conjugates, with an explicit sparsity condition on the code. Let $S_i$ be conjugation-closed sets of expanding conjugates of $\alpha_i$ with $|S_i|\le d_0$ fixed as an upper bound, and let

~~~math
                    h_i=\sum_{\beta\in S_i}\ln|\beta|.
~~~

Then

~~~math
                         B\ge\limsup_i h_i/H_i.                        \tag{7}
~~~

When this upper limit is positive, one can encode labels by lists of exponents so that the signed reading determines **both the label and all signs**, for every signing. The lists use at most $d_0$ sites per block of $\lfloor R/h_i\rfloor$ positions. They encode at least $\exp(R-O(1))$ labels per block for arbitrarily large fixed $R$ along a subsequence attaining the upper limit, eventually in $i$ for each $R$. There is no bound needed on the algebraic degrees, separations between these conjugates or distances of their angles from rational multiples of $\pi$.

Suppose the upper limit is positive and pass to a subsequence attaining it. Apply the [bounded-dimensional coordinates, (3) and (4)](the-critical-pressure-in-bounded-expanding-dimension.md#coordinates-that-survive-coalescence) to the nodes $\beta^{-1}$ for $\beta\in S_i$. We recall the precise properties after further subselection, suppressing the index on $h=h_i$.

* There is a fixed real space $E$ of dimension $1\le r\le d_0$, a vector $v$ with component $1$ in each cluster, and real operators $L_i\to L$ commuting with the cluster rotations $U$. The spectrum of $L$ is in the open left half-plane and $`\mathrm{tr}\,L=-1`$.
* With $A_i=U(e^{\mathrm i\theta_i})e^{hL_i}$, any equality at the unit, read in reverse order, implies the same equality on the list $A_i^j v$. Indeed reverse a difference of readings of common length $n$ by dividing by $\beta^{n-1}$ in each embedding, then use the cluster interpolation there. We have $`\|A_i^j\|\le C e^{-chj}`$ for $j\ge0$.
* The measures $h\sum_{0\le j<\lfloor1/h\rfloor}\delta_{(hj,e^{\mathrm i j\theta_i})}$ converge weakly to Lebesgue measure on $[0,1]$ times Haar probability on a compact subgroup $K$ of the phase torus. The coordinate characters of distinct clusters are distinct on $K$.

The vectors $U(\omega)e^{sL}v$ for $0<s<1$, $\omega\in K$ span $E$. In fact a real linear functional vanishing on them, extended complex linearly, vanishes separately on each cluster trajectory by character orthogonality. Analytic continuation to $s=0$ and differentiation there give zero on all powers of $L$ applied to the cluster component $1$. Those powers span the cluster polynomial space even at repeated limiting roots.

Select a basis $U(\omega_a)e^{s_a L}v$, $1\le a\le r$, perturbing the times slightly so they are distinct. For each sign vector $\sigma$ define

~~~math
              G_\sigma(t)=\sum_{a=1}^r
                             \sigma_a U(\omega_a)e^{t_a L}v .
~~~

At $t=s$ the derivative has columns given by the basis vectors multiplied by $L$ and the corresponding signs. Thus it is invertible. The $2^r$ values $G_\sigma(s)$ are distinct by linear independence. Choose a fixed closed box $J$ around $s$ of positive volume, with disjoint coordinate intervals inside $(0,1)$, so that each $G_\sigma$ is injective there with Jacobian bounded away from zero, and the images for distinct signs are separated by a positive distance. This uses the inverse function theorem for finitely many maps.

Write $M=\lfloor R/h\rfloor$. Choose a fixed large constant $D$ as follows. For any signed choice of $r$ positions inside a block, its vector total $Y$ has norm at most $`rC\|v\|`$. For all sufficiently large fixed $R$ and large $i$, any difference of tails after the block satisfies

~~~math
        \left\|\sum_{m\ge1} A_i^{(m-1)M}(Y_m-Y'_m)\right\|\le D .
~~~

This follows from the geometric series using $hM\ge R-1$. Thus to separate the current block in spite of all later choices, it suffices that differences of its signed totals avoid $A_i^M B_D$, where $B_D$ is the closed ball of radius $D$. The rotation in $A_i^M$ commutes with $L_i$ and is orthogonal. Hence

~~~math
                   A_i^M B_D=e^{hM L_i}B_D
                                  \subset e^{RL} B_{2D}
~~~

eventually at each fixed $R$, by convergence of $e^{-RL} e^{hM L_i}$ to the identity. This accounts for rotations even when the initial phases of successive blocks vary.

Choose points in $J$ greedily. After selecting $t$, forbid every $t'$ with $G_\sigma(t')-G_\sigma(t)\in e^{RL}B_{4D}$ for at least one $\sigma$. By change of variables the forbidden volume is at most $C_1 e^{-R}$ since the Jacobians are bounded below and $\det e^{RL}=e^{-R}$. Here $C_1$ is independent of $R$. Differences for distinct signs already avoid that ellipsoid for large $R$ since $`\|e^{RL}\|\to0`$. We can therefore choose at least $c_1 e^R$ points, with $c_1>0$ fixed, so every pair of distinct point and sign assignments has difference outside $e^{RL}B_{4D}$.

For each of these finitely many points, at fixed $R$, approximate each $(t_a,\omega_a)$ by $(hj_a,e^{\mathrm i j_a\theta_i})$ with $j_a<\lfloor1/h\rfloor$. Every open neighborhood of the target has positive limiting measure because Haar measure has full support on $K$. Weak convergence therefore gives approximations as close as desired for all large $i$, simultaneously for this finite list, including when $K$ is infinite. The positions within a point are distinct by the disjoint time intervals. Since $L_i\to L$, each vector $A_i^{j_a}v$ approximates the required vector. Take errors so small that all differences of the discrete signed totals still avoid $e^{RL}B_{2D}$, which is possible at fixed $R$ by applying the fixed matrix $e^{-RL}$ to the errors.

Repeat this list of choices in each complete block of the reversed word. If two encodings differ, cancel all earlier identical blocks and divide out the common invertible power of $A_i$. The first different block cannot be canceled by the remaining tail by the separation just proved. Therefore the labels and signs are uniquely determined by the original reading. The positions within a block may always be proposed in the same increasing order of the disjoint time intervals, and the reversed position $j$ means the allowed power $\alpha_i^{n-1-j}$.

Choose labels independently and uniformly before taking the fair signs. This gives negative log peak at least $\lfloor n/M\rfloor(R+\ln c_1)$ using $r\lfloor n/M\rfloor$ steps. For each $\epsilon>0$ take $R$ large enough that $r/M\le\epsilon H_i$ eventually, using $h_i\le H_i$. Let $n\to\infty$ at fixed unit, then $i\to\infty$ along the chosen subsequence, then $R\to\infty$. This proves (7).

In particular if bounded lists, with the bound allowed to depend on the desired accuracy, can capture an arbitrarily high fraction of $H_i$ along subsequences, then $B=1$ and (5) gives the full limiting pressure law. The missing case is a positive fraction of log measure spread over unboundedly many conjugates. There the constants in this coding argument need further control.

## A peak bound for a growing list, conditional on every signing

There is a different argument even for certain growing lists. Use the [finite sparse layer construction](a-sparse-binary-layer-from-the-expanding-conjugates.md#the-finite-construction) with $r$ expanding conjugates, maximum log modulus $h$, sum of the log moduli $`H_*`$, and parameters $t,L,q$ satisfying its hypotheses. In each of its $r$ windows choose one position independently and uniformly, in each of $k$ blocks of size $q$. Attach a prescribed sign to each window, allowed to vary between blocks. For the resulting signed reading $X$ at the unit,

~~~math
           \boxed{\displaystyle
              -\ln\max_x\Pr(X=x)\ge k(qH_*-r\ln 8).}                 \tag{8}
~~~

This controls the multiplicities of the actual choices. It also applies with independent fair signs by averaging over their assignments.

Here are the details. Use the [basis and estimates (7) of that construction](a-sparse-binary-layer-from-the-expanding-conjugates.md#covering-by-the-binary-choices), denoting its block length in stride coordinates by $b_0=q/t$. In the maximum norm on $\mathbb R^r$ one has

~~~math
       T=A^{b_0},\qquad |\det T|=e^{-qH_*},\qquad
       \|T^{-1}\|\le w/2,\qquad
       \max_{0\le j\le2w}\|A^j-I\|\le1/(4r).
~~~

As in the layer construction, reverse the word to use the contracting reciprocal powers. In each block subtract the total at the window centers with the same signs, then apply $(A-I)^{-1}$, commuting with $T$. Equality of the original readings implies equality of the resulting vector sums

~~~math
              \sum_{m=0}^{k-1}T^m Y_m .
~~~

The vectors are independent. Each $Y_m$ is the value at a uniform integer point $x\in[-w,w]^r$ of the map

~~~math
           F_\sigma(x)=\sum_{a=1}^r \sigma_a
                  \left(\sum_{j=0}^{w+x_a-1}A^j e_a-
                              \sum_{j=0}^{w-1}A^j e_a\right),
~~~

where $\sigma$ is the prescribed vector of signs for that block. Subtracting the signed diagonal map $`x\mapsto(\sigma_a x_a)_a`$ leaves a map of Lipschitz constant at most $1/4$, by summing the error bound $1/(4r)$ over the columns. Thus the images of distinct integer points are at least $3/4$ apart and all lie in the cube of radius $5w/4$.

Write $\mathcal L$ for law. Use independent smoothing variables $Z,U$ uniform on centered cubes of radii $2w,1/4$ respectively. All extra variables below are independent. In the sense of measures,

~~~math
       \mathcal L(Y_m+U)\le4^r\mathcal L(Z),\qquad
       \mathcal L(TZ)\le 2^r\mathcal L(2TZ+U).
~~~

Indeed the small translated cubes in the first law are disjoint inside the larger cube and the density ratio there is at most $(8w/(2w+1))^r$. For the second comparison, each point $Tz$ with $`\|z\|\le2w`$ lies in the support cube of $2TZ$ after subtracting any possible value of $U$, since $`\|T^{-1}U\|\le w/8`$. Thus the density of $2TZ+U$ there is exactly $2^{-r}$ times that of $TZ$. Consequently

~~~math
             \mathcal L(Y_m+TZ)\le8^r\mathcal L(Z'+2TZ),
~~~

where $Z'$ is an independent copy of $Z$. This comparison requires no upper bound on $`\|T\|`$.

Let $D_m$ be the supremum density, in the essential sense, of $\sum_{j<m}T^j Y_j+T^m Z$. Apply the last comparison after $T^m$ and convolve with the preceding sum. The extra independent summand $2T^{m+1}Z$ cannot increase a supremum density. Hence $D_{m+1}\le8^r D_m$, with $D_0=(4w)^{-r}$. An atom of mass $a$ in the unsmoothed sum after $k$ blocks contributes density $a|\det T|^{-k}D_0$ on a translate of the final smoothing region. This proves (8).

For instance if there is no root-of-unity quotient among the selected conjugates, take $L=\ln(1/h)/(a+1)$ with $a$ the number of nonreal pairs. If $r=o(\sqrt{\ln(1/H)})$ then $r=o(L)$, $q\sim L/h$ and $r=o(qH)$. Apply (8) with $k=\lfloor n/q\rfloor$. Thus (7) still holds with the right side $`\limsup_i H_{*,i}/H_i`$ for these growing lists. More generally it suffices that the layer construction applies with $r=o(qH)$. Obtaining the same conclusion without a restriction on the list remains open.
