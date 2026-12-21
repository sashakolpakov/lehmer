# Near-maximal mass and the summand threshold at every unit

## The conclusion

Let $\theta$ be any nontorsion algebraic unit of log Mahler measure $0<H<\ln2$. Use the [signed Poisson sum](how-many-sums-can-have-nearly-maximal-mass-at-a-salem-unit.md#a-bound-uniform-in-the-degree), its probabilities $p_{N,t}(v)$, their ratios $b_{N,t}(v)=p_{N,t}(v)/p_{N,t}(0)$ and the pressure $P(t)$, so $f(t)=t-P(t)$ is the log cost per site of zero. For any fixed $\eta>0$ and $t>0$ with $f(t)<H$, some $\lambda>0$ satisfies

~~~math
       \limsup_N\frac1N\ln\#\{v:b_{N,t}(v)\ge e^{-\lambda N}\}
                         \le\eta H .                                 \tag{1}
~~~

Here the constants can depend on the unit. The result allows any number of expanding directions and any number of conjugates on the unit circle.

At an $n$-bit reducing prime $p$ let $x$ be the image of $\theta$. Fix $0<s<\beta<1$, put

~~~math
     A=\left\{u\bmod p:sn\le
         \left|\sum_{i=0}^{n-1} e^{2\pi\mathrm i u x^i/p}\right|
              \le\beta n\right\},
~~~

and let $N_m(A)$ count the ordered zero-sum $m$-tuples in $A$. For the exponents

~~~math
 I(s)=\lim_{p\to\infty}\frac1n\ln\frac{p}{|A|},\qquad
 J_\infty(s)=\lim_{m\to\infty}\lim_{p\to\infty}
                     \frac1n\ln\frac{|A|^{m-1}}{N_m(A)}
~~~

we obtain the following test. If $f$ never reaches $H$ put $s_c=1$. Otherwise let $t_c$ be its first hitting time and $s_c=P'_-(t_c)$. Then

~~~math
 \boxed{\begin{aligned}
      J_\infty(s)&=I(s) &&(0\lt s\le s_c,\ s<1),
      \\ J_\infty(s)&\le\frac{1-s}{1-s_c}I(s_c)\lt I(s) &&(s_c\lt s<1).
 \end{aligned}}                                                       \tag{2}
~~~

In the second line the upper bound holds at every fixed $m\ge3$. These are successive limits at a fixed unit. We give the implication for varying units below.

## The separation statement

Use one embedding from each expanding real place or conjugate pair, indexed by $i=1,\ldots,r$. Write $\alpha_i$ for its image of $\theta$, $g_i=\ln|\alpha_i|>0$, and $d_i=1$ or $2$ according as the place is real or complex. Put $D=\sum_i d_i$ and identify the product of these spaces with $\mathbb R^D$. Multiplication by $\theta$ acts by a block diagonal map $T$ with blocks $e^{g_i}U_i$ for orthogonal $U_i$. We have $\sum_i d_i g_i=H$.

Fix $0<\eta,\delta<1/2$ and $C_0>0$. Suppose $\mathcal D\subset\mathbb Z[\theta]$ has at least $e^{\eta HN}$ elements each representable by at most $C_0N$ signed powers with exponents in $[0,N)$. We show that for all sufficiently large $N$ there are bounded positive integers $L,M$, a width $N'=L N$, integer shifts $0\le j_a\le N'-N$ and random $Y_a\in\mathcal D$, such that for **every** fixed set of exterior signs

~~~math
       \sup_y\Pr\left(\sum_{a=1}^M\sigma_a\theta^{j_a}Y_a=y\right)
                             \le e^{-(1-\delta)HN'}.                 \tag{3}
~~~

The law of the $Y_a$ is independent of the signs. All constants in this proof may depend on $\theta,\eta,\delta,C_0$.

The estimates on each individual embedding are useful here. After subtracting a common origin in that embedding all real coordinates fit in $[0,e^{C_1 N})$, and the images of any two distinct elements have distance at least $e^{-C_1 N}$ there for fixed $C_1$. Indeed the image in each embedding $\sigma$ of the number field has modulus at most $C_0 N\max(1,|\sigma\theta|^N)$, and the product of the moduli for a nonzero difference over all embeddings is at least one. A complex place uses both real coordinates together for this separation.

## Offsets which allocate entropy to every place

Let $Y$ be uniform on $\mathcal D$ and write $E=\ln|\mathcal D|\ge\eta HN$. Fix a large positive integer $b$, independent of $N$. At place $i$ and integer depth $k$ take the dyadic box containing the translated image of $Y$ with side

~~~math
          w_i(k)=2^{-\lfloor b g_i k/\ln2\rfloor}.
~~~

Call this box label $X_i(k)$. The partitions are nested. There is a common $R=\lceil C_2 N/b\rceil$, with $C_2$ independent of $b$, such that for $k\le-R$ every label is constant and for $k\ge R$ any one label determines $Y$. Use $N$ sufficiently large at fixed $b$.

For an integer vector $a$ put $`F(a)=\mathop{\mathrm{Ent}}((X_i(a_i))_i)`$, the discrete Shannon entropy in nats. Minimize over integer offsets $a$ the function

~~~math
   \Phi(a)=\sum_{h\in\mathbb Z}
              \left(F(a+h\mathbf 1)-E\,\mathbf 1_{h\ge0}\right)
                               -\frac Er\sum_i a_i .
~~~

Each sum has finite support. Adding the same integer to all coordinates leaves $\Phi$ unchanged. Normalize the largest offset to zero. If some $a_i<-2R$, raising it to $-2R$ leaves every joint entropy unchanged. For $h<R$ that place is still constant and for $h\ge R$ a largest-offset place already determines $Y$. The linear term decreases. Thus a minimizer exists with all offsets in $[-2R,0]$.

At this minimizer $\Phi(a+e_i)\ge\Phi(a)$ gives for each $i$

~~~math
 \sum_{h=-R}^{R-1}
 \mathop{\mathrm{Ent}}\big(X_i(a_i+h+1)\mid(X_j(a_j+h))_j\big)
                         \ge E/r.                                    \tag{4}
~~~

This uses the forward difference at the minimum, including when some offsets coincide. There is no independence assumption across embeddings.

## A separate binary tree for each place

Write $g_-=\min_i g_i$, $g_+=\max_i g_i$ and fix an integer $q$ with $q g_->2g_+$. Fix a place $i$. Select one residue class of starting depths $h$ modulo $q$ carrying at least $E/(rq)$ in (4). Use consecutive groups of $q$ steps starting in this class, extending the range at either end by at most $q$ so the root is constant and the terminal labels determine $Y$.

Use the joint partitions at these group boundaries to form a tree. At a node of depth $h$ label its children just by the first new digit at place $i$, namely the subbox at depth $a_i+h+1$ relative to the parent box at place $i$. Several children may have the same label. We retain at most one child of each label at every node and can still keep at least $e^{E/(rq)}$ leaves.

Indeed let $M(v)$ be the maximum attainable leaf count below node $v$ with this rule, starting with one at a leaf. For each label $l$ take the largest $M(w)$ among children $w$ of that label, then sum these maxima over $l$. This gives $M(v)$. By the log-sum inequality,

~~~math
     \ln M(v)\ge\mathop{\mathrm{Ent}}(l\mid v)
                   +\mathbb E[\ln M(w)\mid v]
~~~

under the original conditional distribution. Iterate down the tree before pruning. The sum of the label entropies is exactly the selected contribution in (4).

Fix the vector of residues modulo three of the first digit indices in place $i$ at every group, choosing the most populated pattern. This costs at most $(2R/q+3)d_i\ln3$ in log count. Choose $b$ large enough that the remaining leaves number at least $e^{E/(2rq)}$. Distinct children of any surviving node now differ in some component of the first digit at $i$ by at least three.

At each group specify a child by the **full** tuple of relative subbox indices at the end of the group. The alphabet size is bounded by a constant $B$ independently of $N$, since each coordinate is refined by a factor at most $2e^{bqg_+}$. Apply the [binary schedule argument](how-many-sums-can-have-nearly-maximal-mass-at-a-salem-unit.md#a-binary-tree-with-prescribed-digit-gaps). There is a tree with at least $cN$ prescribed branching groups and the same pair of full indices at a given branching group on every path. At other groups the continuation can depend on the path. Indeed if every schedule had fewer than $cN$ branches, their count would be bounded by the sum of $\binom{l}{j}B^{2j}$ over $j<cN$ with $l\le2R/q+3$. For sufficiently small fixed $c$ this is less than $e^{E/(2rq)}$, whereas schedules number at least as many as the retained leaves.

Write $S(u)$ for the block diagonal map multiplying each block $j$ by $e^{g_j u}$, and let $A_0$ multiply block $j$ by $e^{g_j b a_j}$. For a branching group starting at $h$ take the difference of the two child centers in a fixed order and apply $S(bh)A_0$, calling the result $v_{ih}$. It is independent of the parent. With Euclidean norms,

~~~math
      |v_{ih}|\le 2\sqrt D,\qquad
      |(v_{ih})_i|\ge e^{-b g_+}.                                    \tag{5}
~~~

In fact normalized parent sides are between one and two and the first digit separation gives the second bound. Differences of arbitrary continuations in the two children, normalized the same way, are within $2\sqrt D e^{-q b g_-}$ of this vector by the diameter of a normalized child. This applies also to differences of conditional means.

## Shifts spanning all expanding directions

For any vectors $v_i$ satisfying (5), the vectors

~~~math
                         T^j v_i,\qquad 1\le i\le r,\quad 0\le j\lt D
~~~

span the whole real space. Quantitatively for every real unit vector $z$,

~~~math
               \sum_{i,j}|\langle z,T^j v_i\rangle|^2
                           \ge c_\theta e^{-2b g_+}.                  \tag{6}
~~~

Indeed over the reals one can interpolate a real polynomial of degree below $D$ acting on the spectrum of $T$ by one on any designated place and zero elsewhere. At a complex place one can also prescribe multiplication by the imaginary unit there and its conjugate on the conjugate root. The eigenvalues are all distinct, so the interpolating coefficients are bounded in terms of the fixed unit. Applying these polynomials to $v_i$ isolates its $`i`$th component and, for a complex place, a perpendicular vector of equal length. Project onto $z$ and use Cauchy–Schwarz to obtain (6). This argument still works with an arbitrary blockwise orthogonal rotation of each $v_i$ before forming its powers. By increasing $b$ in advance we can also allow independent errors of norm at most $`2\sqrt D\|T^j\| e^{-q b g_-}`$ in each vector $T^j v_i$, losing at most a fixed factor in (6).

Choose a large integer stride $W$, to be specified below. Let $N'=LN$ with $L$ a sufficiently large fixed integer. Take as target times $u$ the multiples of $W$ in

~~~math
             bR+D\le u\le N'-N-bR-D .
~~~

For each place, each target and each of its $\ge cN$ branching groups, the initial shift $k=u+bh$ lies in $[0,N'-N-D+1]$. For each tree pick a bounded list of initial shifts in this interval so that all places cover a common fraction at least $1-\delta/8$ of the target times. Indeed the shifts from the branching groups at a given target are distinct. A uniform random initial shift therefore covers it with probability bounded below independently of $N$. Taking a sufficiently large constant number of samples for each place, a union bound over the places and averaging over targets prove the assertion. For large $L$, and then large $N$, the number $J$ of commonly covered times satisfies

~~~math
                            JW\ge(1-\delta/3)N'.                      \tag{7}
~~~

Assign each such time one initial shift and corresponding group per place. In decreasing order of times, each fixed shift uses distinct groups in increasing order of depth.

For each listed initial shift $k$ of tree $i$ take $K$ copies at each of $k,k+1,\ldots,k+D-1$. Only at assigned groups do those copies make independent fair choices. At every unused branch take the first child. All skipped decisions are deterministic as in the extracted trees. This gives the random variables in (3), with a bounded total number once $K$ is fixed.

## Concentration in the expanding space

Fix the exterior signs in (3). Write $`Y_*`$ for the vector of the resulting sum at the expanding places, and $M_l$ for its conditional mean after revealing the choices at the first $l$ covered times $u_1>\cdots>u_J$. Put $`M_0=\mathbb E Y_*`$. Conditional on the past, the vector

~~~math
       Z_l=\frac{2}{\sqrt K} S(-u_l) A_0(M_l-M_{l-1})
~~~

is a sum of independent fair signs times vectors of norm $\le C/\sqrt K$, with covariance between $cI$ and $CI$ for fixed $c,C>0$ independent of $W,K,N$. To see this, the coefficient from each active copy is its shifted, normalized difference of child means divided by $\sqrt K$, up to sign. For $k=u_l+bh$ put $`U=\mathop{\mathrm{diag}}(U_i)`$. Before division the vector for additional shift $j$ is

~~~math
           T^j U^k(v_{ih}+e),\qquad |e|\le 2\sqrt D e^{-qb g_-},
~~~

because $S(-u_l)T^k=U^k S(bh)$. Group one copy of each assigned place and additional shift together and apply (6), including the error bound. Sum over the $K$ groups to get the lower covariance bound. The upper bound follows from the coefficient norms and the number $rDK$ of active choices.

Here is an estimate valid under these uniform covariance and coefficient bounds. Choose $0<\epsilon<\delta/8$. For suitable $v$, then large $W$, then sufficiently large $K$, the function $G(x)=e^{-|x|^2/(2v)}$ satisfies for each such sign sum $Z$ and $w\ge W$

~~~math
        \mathbb E G(S(w)(x-Z))
                    \le e^{-(1-2\epsilon)HW}G(x).                    \tag{8}
~~~

We can decrease $w$ to $W$. The Gaussian Fourier formula and $\det S(W)=e^{HW}$ bound the expectation uniformly by

~~~math
   (v/(2\pi))^{D/2}e^{-HW}
     \int_{\mathbb R^D}e^{-v|S(-W)y|^2/2}
                       |\mathbb E e^{\mathrm i\langle y,Z\rangle}|\,dy
                       \le C_v e^{-HW}.
~~~

Indeed up to radius $K^{1/4}$ all cosine arguments in the characteristic function have magnitude at most $CK^{-1/4}$. The product is bounded by $e^{-c'|y|^2}$ by the lower covariance bound. At fixed $v,W$ the remaining Gaussian integral can be made smaller than one by taking $K$ large. Thus $C_v$ can be chosen independently of $W$.

On the other hand the upper covariance bound and the moment generating function of fair signs give $\Pr(|Z|\ge|x|/2)\le C'e^{-c''|x|^2}$ by applying the scalar tail bound to each coordinate. On the complementary event the kernel is at most $\exp(-e^{2g_-W}|x|^2/(8v))$. Choose $v$ with $\epsilon c''\ge1/(2v)$ and then $W$ large enough that the second bound is at most $e^{-c''|x|^2}$. Taking the geometric mean of the uniform and spatial bounds with weights $1-\epsilon,\epsilon$ yields (8) after increasing $W$ to absorb the fixed prefactor.

Set $u_{J+1}=u_J-W$ and for a target vector $y$ put

~~~math
   x_l=\frac{2}{\sqrt K}S(-u_l)A_0(y-M_{l-1}),\qquad
   x_{l+1}=S(u_l-u_{l+1})(x_l-Z_l).
~~~

Iterate (8) conditionally. Since $`M_J=Y_*`$, the probability of equality to $y$ is at most $\mathbb E G(x_{J+1})\le e^{-(1-2\epsilon)HWJ}$. Now (7) proves (3).

## Passing to the threshold and varying the unit

The [cosine correlation argument](how-many-sums-can-have-nearly-maximal-mass-at-a-salem-unit.md#why-sums-of-translates-are-relevant) uses only multiplication by a unit, positivity and a bound of the form (3). In detail choose $\delta$ with $f(t)<(1-\delta)H$. All values counted in (1) with $\lambda\le1$ have representatives with at most $C_0 N$ jumps by a Poisson tail bound. If there are at least $e^{\eta HN}$ such values, average (3) over independent signs. The correlation inequality gives

~~~math
       e^{-M\lambda N}
          \le e^{-(1-\delta)HN'}/p_{N',t}(0).
~~~

For small fixed $\lambda$ and large $N$ this contradicts the strict gap in the choice of $\delta$. This proves (1). Splitting the moment at that cutoff gives $`A_m(t)\le\max\{\eta H,H-(m-1)\lambda\}`$ in the notation of the [threshold argument](how-many-sums-can-have-nearly-maximal-mass-at-a-salem-unit.md#the-exact-threshold-for-many-summands). Thus $A_m(t)\to0$ when $f(t)<H$. If $f(t)=H$, then $A_m(t)=H$ for each fixed $m$. Indeed at most $e^{NH+o(N)}$ readings carry at least half the mass, by the embedding box count at all places and the integer norm separation in their product. Apply Hölder as in the one-place proof.

The proof of (9) in that argument now applies, using (3) above with half the indicated tolerance in the [endpoint Hölder estimate](how-many-sums-can-have-nearly-maximal-mass-at-a-salem-unit.md#the-endpoint-by-changing-the-tilt-after-addition). In particular the number of copies used there remains bounded as $t$ increases to $t_c$, since $C_0$ may be chosen uniformly on $[t_c/2,t_c]$. This proves (2).

Along any hypothetical sequence of units with $H\to0$, the [fixed-band estimate](the-exact-energy-exponent-of-a-fixed-band-from-two-pressures.md#the-finite-sets-and-their-limiting-rates) gives $I(s)\sim sH$ for every fixed $0<s<1$. Consequently

~~~math
    \boxed{\quad J_\infty(s)=o(H)\ \text{for every fixed }0\lt s<1
                            \quad\Longleftrightarrow\quad s_c\to0.\quad}
                                                                         \tag{9}
~~~

If $s_c\to0$, use $I(s_c)\le s_c H$ in (2). Otherwise pass to a subsequence on which $s_c$ is bounded below and take a smaller fixed $s$. Then $J_\infty(s)\sim sH$ on that subsequence. Thus a sublinear saving even after the summand limit at every band would require an exact terminal affine interval of $I$ starting at a threshold tending to zero.

There is always some interval of equality. More precisely, if $t_c$ is finite, the nonnegative cosine covariances used above give $P'_-(t_c)\ge B_0'(t_c)$, where $B_0(t)=\ln I_0(t)$ for the modified Bessel function. Indeed each tilted cosine mean is at least the mean when only that site is tilted, which is $B_0'(t)$. Integrate this finite-width derivative inequality over any subinterval, take the width limit and then the left derivative. Since $t_c\ge H$, we have $s_c\ge B_0'(H)=H/2+O(H^3)$, also true if $s_c=1$.

The order of the limits matters. For fixed $m$ the [independent upper bound](many-summands-and-homoclinic-characters.md#an-independent-restriction-on-the-required-number) gives $J_m(s)=o(H)$ on every such sequence. On the second alternative above, the order needed to recover a fixed fraction of $I(s)$ therefore tends to infinity. This leaves open a uniform linear saving at a fixed order and the uniform exponential growth problem.
