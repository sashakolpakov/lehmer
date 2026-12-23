# Keeping the full ordinary count after thinning the positions

## A power saving on the entire count

Take any [winning input](summing-the-loss-on-shortening-a-minimizing-word.md#the-finite-counts) at width $n$. Use either the prime cycle or a minimizing nontorsion algebraic unit. For $`J\subseteq U=\{0,\ldots,n-1\}`$ let $`A_J(b)`$ denote the readings at these positions with integer digits from zero through $b$. Put

~~~math
 A=A_U(1),\qquad S=\ln|A|,\qquad s=S/n,\qquad \ell=\ln(1/s).
~~~

Write $`X=S-nH_{G_0}`$ for the ordinary excess defined below. We have $`0<X\ll n(s-r(2n))`$ with $r(2n)$ the minimum binary log count per site at twice the length.

**Theorem.** For each sufficiently small fixed $\beta>0$ and $b=\lfloor\exp(s^{-\beta})\rfloor$, at all sufficiently large $n$ with $s$ sufficiently small, there are a set $J$, a positive integer $M\le b$ and a translation $v$ satisfying

~~~math
       \boxed{\displaystyle
        M\cdot A\subseteq v+A_J(b),\qquad |J|\ll \frac{S}{\ln b}+\frac{X}{\sqrt{\ln b\,\ln\ln b}}.}       \tag{1}
~~~

The dot means scalar multiplication. In particular $`|A_J(b)|\ge |A|`$. The elementary cardinality lower bound on the number of sites is $S/\ln(b+1)$. We obtain that order whenever $X\le S\sqrt{\ln\ln b/\ln b}$, and under a further arithmetic condition below.

In (1) all but $O(S/\ln b)$ retained sites can be confined to the first $O(X)$ positions, or to the last $O(X)$ positions. We give a summable estimate for the extra sites below.

The [prior bound (1)](sparse-intersections-that-recover-the-drop-in-the-minimum.md#a-count-at-one-multiplicative-shift) gave a power saving on one part and an inverse logarithm on the residual. Here the power saving also applies when that residual is comparable with $S$. The estimates for intersections in that note apply at the new sparsity.

We first retain most of the log count. The main construction uses the optimizing lattice at **every successive length**, including lengths where the last coefficients of the relations have a nontrivial common factor.

## Data at consecutive lengths

Work in the algebraic lift with minimal polynomial $P$ from the [transfer to units](a-summable-doubling-bound-at-every-ordinary-minimum.md#from-an-ordinary-minimizer-to-a-polynomial). Binary partitions agree in width $n$ and the unit reduces to the winning multiplier in the prime version. Inclusions pass through this reduction.

Set $`T_*=s^{-\beta}`$. For an auxiliary price $t$ we use either of the scales

~~~math
         t=c\sqrt{T_*\ln T_*}\qquad\text{or}\qquad t=c T_*
~~~

with a small fixed $c>0$. Let $`M_m`$ be the greatest-rank minimizer in

~~~math
        B(m)=\min_{L\subseteq\Lambda_m}
             \{\ln\det L+t(m-\mathrm{rank}\, L)\},
      \qquad \Lambda_m=\{z\in\mathbb Z^m:P\mid z(T)\}.
~~~

Here $z(T)$ lists the coordinates in increasing powers and determinants mean covolumes in the spans. Let $`k_m=m-\mathrm{rank}\,M_m`$. We need

~~~math
                 B(m)\le m s+C_0 X\quad (1\le m\le n),\qquad k_n\ell\ll s^\rho X             \tag{2}
~~~

with absolute $`C_0,\rho>0`$. At price $u=\ln\sqrt 2$ and width $n$ use the primitive polynomial gcd $`G_0`$ of the optimizing rows, with positive leading coefficient. Put $`d=\deg G_0`$, $`H_{G_0}=\ln M(G_0)`$ for its log Mahler measure, and $`X=S-nH_{G_0}`$. The [ordinary rank estimate (4)](a-summable-doubling-bound-at-every-ordinary-minimum.md#from-an-ordinary-minimizer-to-a-polynomial) and [native estimates (3)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept) give $`P\mid G_0`$, unit endpoints, $`0<X\ll n(s-r(2n))`$ and

~~~math
   k_n\ell\le k_{n,u}\ell\ll s^\rho X,\qquad d\le k_{n,u},
                       \qquad E_{G_0}(n)\ll X .
~~~

Here $`k_{n,u}`$ is the codimension at price $u$ and $`E_{G_0}(j)`$ is the log volume of the first $j$ coefficient shifts of $`G_0`$ minus $`jH_{G_0}`$. We used monotonicity in the price. Test all fitting shifts at width $m\ge d$. The cost is at most $`mH_{G_0}+E_{G_0}(n)+td`$ by monotonicity of the excess. At $`m<d`$ use the zero lattice. This proves (2) with $`\beta<\rho/4`$.

Each $`M_m`$ is saturated in $\mathbb Z^m$ by optimality and monic division. The [lattice nesting argument](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans) gives both inclusions of $`M_{m-1}`$ in $`M_m`$, by padding a zero at either end. Every orthogonal quotient of $`M_m`$ of rank $j$ has determinant at most $e^{jt}$ by testing its kernel. Intersecting $`M_m`$ with the last-coordinate hyperplane gives $B(m-1)\le B(m)$, since a nonzero last-coordinate image costs at least one in determinant.

Put

~~~math
                     m_0=\lceil 2 C_0 X/t\rceil .
~~~

For small $s$, $`1\le m_0<n`$ and $`m_0\asymp X/t`$ by $X\le S$ and $X\gg s^{-\rho}\ell$ from (2) and $`k_n\ge1`$. For $`m\ge m_0`$ we have $`B(m)<tm`$, so $`M_m`$ is nonzero. Its last coordinate is active, since otherwise shifting the minimizing lattice one site right gives another minimizer with a later last active coordinate, contrary to uniqueness. Write $`c_m`$ for the positive generator of its last-coordinate image. Nesting by the right shift gives $`c_m\mid c_{m-1}`$ for $`m>m_0`$.

Let $`W_m`$ denote the orthogonal complement of the span of $`M_m`$, $`P_m`$ its orthogonal projection and $`G_m=P_m\mathbb Z^m`$, a lattice with determinant $`1/\det M_m`$. For $`m>m_0`$ write

~~~math
       f_m: W_{m-1}\longrightarrow W_m,\quad f_m(z)=P_m(z,0),
       \qquad v_m=P_m e_m
~~~

where $`e_m`$ is the last coordinate vector. Then

~~~math
        f_m f_m^*=I-v_mv_m^*,\qquad
        a_m=-\tfrac12\ln(1-\|v_m\|^2)\ge0,
        \qquad [G_m:f_mG_{m-1}]=c_m .
~~~

The first identity follows by nesting. The nonzero projection of $`e_m`$ into the span of $`M_m`$ has norm $`\sqrt{1-\|v_m\|^2}`$, so $`f_m`$ is surjective over the reals. Saturation identifies $`G_m`$ with $`\mathbb Z^m/M_m`$, proving the index formula. The orthogonal quotient of $`M_m`$ by its last-coordinate kernel has length $`c_m e^{a_m}`$, including at $`m_0`$ with the same definition of $`v_{m_0},a_{m_0}`$. Hence

~~~math
       \ln c_m+a_m\le t,\qquad
       \sum_{m>m_0}a_m\ll S,\qquad \sum_{m>m_0}\ln c_m\ll X .                           \tag{3}
~~~

Indeed the same length costs at most $B(m)-B(m-1)$ in logarithms by using that kernel at the preceding length. Sum through $n$ to bound the $`a_m`$. If $`c_j>1`$ for some $`j>m_0`$, all $`c_m`$ with $`m_0<m\le j`$ are at least two. Thus $`(j-m_0)\ln 2\le B(j)\le js+C_0 X`$, giving $j\ll X$. Summing through the last such $j$ proves the other estimate.

We also need the fiber lattice $`N_m=G_{m-1}\cap\ker f_m`$. Every orthogonal quotient of $`N_m`$ of rank $j\ge1$ has determinant at most $e^{2tj}$. To see this, first project $`M_m`$ off $`M_{m-1}`$ inside $`W_{m-1}\oplus\mathbb R`$. The zero-last-coordinate part of this projection is exactly $`N_m\times\{0\}`$ by saturation. In passing from a quotient of $`N_m`$ to the quotient of the whole projection by the same kernel, the rank increases by one and the determinant is multiplied by $`c_m e^{a_m}\ge1`$. Thus the first determinant is at most $e^{(j+1)t}\le e^{2jt}$.

## Selecting by index and by covariance

Let $D$ be a positive integer divisible by

~~~math
                     \prod_{p\mid c_{m_0}} p^{\lceil t/\ln p\rceil} ,
~~~

using distinct primes and taking $D=1$ for an empty product. Put

~~~math
       R=T_*/100,\qquad A_*=e^{10R},\qquad \sigma=e^{10R}.
~~~

Take $D$ equal to the displayed product. If $`a_0`$ is the number of distinct prime divisors of $`c_{m_0}`$, then $`a_0!\le c_{m_0}\le e^t`$ by (3), giving $`a_0\ll t/\ln t`$. Thus

~~~math
              \ln D\le t a_0+\ln c_{m_0}\ll t^2/\ln t.
~~~

For bounded $`a_0`$ one has $\ln D\ll t$. Throughout this construction assume $t+\ln D\le R$, ensured by a sufficiently small $c$ at the first scale and, with that extra condition, also at the second scale.

Choose sites successively. In the first $`m_0`$ positions keep all sites. At length $m$, let $`H_m\subseteq G_m`$ be the lattice generated by the projected coordinate vectors at the retained sites, and let $`K_m`$ denote $\sigma^2$ times the sum of their outer products in $`W_m`$. Initially $`H_{m_0}=G_{m_0}`$ and $`K_{m_0}=\sigma^2 I`$. We maintain

~~~math
            D G_m\subseteq H_m,\qquad
            A_* I\prec K_m\preceq\sigma^2 I.                       \tag{4}
~~~

For $`m>m_0`$ write $`f=f_m`$, $`v=v_m`$. Let $`L_m`$ be the order of $v$ modulo $`fH_{m-1}`$, so $`L_m\mid c_m D`$. Retain the site if $`L_m\nmid D`$. This suffices for the first inclusion since $`G_m=fG_{m-1}+\mathbb Z v`$. Whenever this rule triggers, $`\ln L_m\ge t`$ by the choice of $D$ and $`c_m\mid c_{m_0}`$. At any step

~~~math
    [G_m:H_m]\le c_m[G_{m-1}:H_{m-1}]\,
                      L_m^{-\mathbf1_{\{\text{retained}\}}}.
~~~

Taking logs and summing, (3) gives $O(X/t)$ sites retained by this rule. All of them occur at lengths $m\ll X$, since $`c_m=1`$ implies $`L_m\mid D`$.

In addition, let $`E=K_{m-1}-A_* I`$ and retain the site if

~~~math
                        \lambda=A_*v^*(fEf^*)^{-1}v>s .
~~~

With $\epsilon=1$ for a retained site and zero otherwise,

~~~math
    K_m=f K_{m-1}f^*+\epsilon\sigma^2 vv^*,\qquad
    K_m-A_* I=fEf^*+(\epsilon\sigma^2-A_*)vv^* .
~~~

This proves (4) by the rank-one test and the upper bound from using all sites. To count selections, put $`U_m=(K_m-A_*I)/\sigma^2`$. The compression satisfies

~~~math
          \ln\det(f U_{m-1} f^*)\ge\ln\det U_{m-1}-2a_m .
~~~

Indeed $`(ff^*)^{-1/2}f`$ has orthonormal rows, and compressing a positive matrix bounded by the identity to a subspace can only increase its determinant, by eigenvalue interlacing. The remaining log change to $`U_m`$ is

~~~math
              \ln\big(1+(\epsilon\sigma^2/A_*-1)\lambda\big).
~~~

This is at least $-2s$ on a skipped site, nonnegative on a retained one and at least $R$ whenever the second rule triggers, since $R/\ell\to\infty$. The initial log determinant is at least $`-O(m_0)`$ and the final one at most zero. Summing and using (3) gives $`O(S/T_*)`$ sites under this second rule. Write $`J_1`$ for the resulting set.

## A probability estimate for the retained sites

We give the discrete argument because a covariance bound on its own need not control the number of integer readings. Use $`\phi_K`$ for centered Gaussian density with covariance $K$ on a Euclidean space, and $\det H$ for the covolume of a full lattice there. For positive definite $K$ and any full lattice $H$, suppose $`e^u H^*`$ is weakly stable, meaning all its sublattices have determinant at least one. If $K\succeq e^{2u+2t} I$, then uniformly in the center $y$,

~~~math
            (\det H)\sum_{z\in H}\phi_K(z-y)
                    \le \exp(O(\dim K\, e^{-2t})).                    \tag{5}
~~~

Here $\dim K$ denotes the dimension of the space. Indeed Poisson summation bounds the left side by $`\sum_{w\in H^*}\exp(-2\pi^2 w^* K w)`$. Use the [Gaussian estimate (2)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) at width $e^{-t}/(2\pi)$ on $`e^u H^*`$. The actual log error per dimension is $O(\exp(-c' e^{2t}))$.

We will push a probability law bounded by $`C\det H\,\phi_K(z)`$ on $H$ through a surjective linear map $f$. Assume $fH$ is a lattice and $N=H\cap\ker f$. The new point probabilities on $fH$ are at most

~~~math
        C\exp(O(\mathrm{rank}\,N\, e^{-2t}))\det(fH)\,\phi_{fKf^*}(z)   \tag{6}
~~~

if (5) applies on $N$ with the conditional covariance along the fiber. Indeed the Gaussian restricted to that fiber is its conditional Gaussian density times $`\sqrt{\det(ff^*)}\,\phi_{fKf^*}(z)`$ by the linear change of variables. Also $`\det(fH)=\sqrt{\det(ff^*)}\det H/\det N`$ by using a basis of the kernel and lifts of an image basis. This proves (6), including the trivial zero-dimensional fiber. The conditional precision matrix is the restriction of $K^{-1}$ to the kernel. In particular a lower bound on $K$ by a scalar times the identity passes unchanged to the conditional covariance.

At each site of $`J_1`$ take an independent integer digit proportional in probability to $\exp(-j^2/(2\sigma^2))$ for $`|j|\le\lceil\sigma^2\rceil`$. Its mass function is bounded above by $`\exp(O(e^{-2t}))\phi_{\sigma^2}(j)`$ by Poisson summation on $\mathbb Z$ at zero and the Gaussian tail bound. Use zero at the other sites. Let $Z$ be the projection of the resulting vector into $`W_n`$. We claim

~~~math
     \Pr(Z=z)\le \exp(O(n e^{-2t}))\det H_n\,\phi_{K_n}(z)
                        \qquad(z\in H_n).                            \tag{7}
~~~

First apply (6) at length $`m_0`$ with $`H=\mathbb Z^{m_0}`$, $`f=P_{m_0}`$. Here $`e^t M_{m_0}^*`$ is weakly stable by the orthogonal quotient estimates, since primitive sublattices of the dual correspond to duals of orthogonal quotients. Thus (5) applies.

At each extension, first apply (6) to $`H_{m-1}`$ and $`f=f_m`$. Its kernel lattice contains $`D N_m`$ by (4), so its dual lies in $`D^{-1}N_m^*`$. Consequently we can use $u=2t+\ln D$ in (5), since $`e^{2t}N_m^*`$ is weakly stable. The covariance is at least $`A_* I`$ in the old space and on the fiber. After this update the Gaussian covariance is $`K'=f K_{m-1} f^*\succeq A_* e^{-2t}I`$ by (3).

If we keep the site, take the independent digit and apply (6) to $`(z,j)\mapsto z+jv_m`$ on $`fH_{m-1}\times\mathbb Z`$. The kernel lattice is generated by $`L_m(-v_m,1)`$, of length at most $`\sqrt 2\,e^t D`$. In (5) we may therefore take $u=t+\ln(2D)$, since $`\min(A_* e^{-2t},\sigma^2)\ge e^{2u+2t}`$. The new covariance is exactly $`K_m`$. All fiber ranks used in the iteration sum to at most $2n$ by telescoping dimensions. This proves (7).

## Approximating the centers of the ordinary readings

We now use $`k=k_n`$, $`G=G_n`$ and $`K=K_n`$. Write $`J'=P_n\Lambda_n`$ for the subgroup identifying equal algebraic readings on the projected lattice $G$. By saturation two projected integer words are equal modulo $J'$ precisely when their readings coincide. Choose a binary representative $`b_y`$ for each $y\in A$, with projection $`z_y=P_n b_y`$. These $`z_y`$ lie in distinct cosets of $J'$.

Take $`l=\lceil T_*/s\rceil`$ and sample sites independently with probability $1/l$, using the **same** sample $`J_2`$ for every $y$. Let $`w_y`$ be the projection of the word $`l b_y`$ restricted to $`J_2`$ and padded by zeros. Independence and the sum of squared lengths of the projected coordinate vectors give

~~~math
             \mathbb E\|w_y-z_y\|^2\le l k .
~~~

Some sample has size at most $4n/l$ and mean squared error over $A$ at most $4lk$ by Markov's inequality. Retain that sample and the subset $A'\subseteq A$ of size at least $`|A|/2`$ on which the squared error is at most $8lk$.

Take $y$ uniformly in $A'$ independently of $Z$. At a representative $u\in G$, the probability of its coset for $`Z+w_y`$ is at most

~~~math
    \frac{\exp(O(n e^{-2t}))\det H_n}{|A'|}
                \sum_{y\in A'}\sum_{z\in J'}\phi_K(u+z-w_y)
~~~

by (7), extending the bound by zero probability outside its support. Set $\epsilon=e^{-t}$. Completing squares and using (4) give

~~~math
        \phi_K(u+z-w_y)
           \le (1+\epsilon)^{k/2}
             \exp\!\left(\frac{4lk}{\epsilon A_*}\right)
                 \phi_{(1+\epsilon)K}(u+z-z_y).
~~~

The prefactor including the exponential is $\exp(O(n e^{-t}))$ since $l\le e^t$ eventually. All the points $`u+z-z_y`$ in the double sum are distinct in $G$. Use (5) for $G$ with stability parameter zero, since $`G^*=W_n\cap\mathbb Z^n`$ is weakly stable. This bounds the probability by

~~~math
              \frac{2\exp(O(n e^{-t}))}{|A|}\,[G:H_n]
                \le \frac{2\exp(O(n e^{-t}))}{|A|}\,D^k .
~~~

Thus for $`J_0=J_1\cup J_2`$ and $a=2\lceil\sigma^2\rceil+l$, translating the digit intervals to start at zero gives

~~~math
  |J_0|\ll S/T_*+X/t,\quad \ln(2a)\le 21R,\quad
  \ln |A_{J_0}(a)|\ge S-k\ln D-O(1+n e^{-t}).                      \tag{8}
~~~

The common sample here avoids any loss from the volume of the original projected binary cube.

## Paying only for the log count still missing

Shrink the allowed range of $\beta$ so it is less than a quarter of the positive exponent $\delta$ in the [ordinary alphabet estimate (2)](a-summable-doubling-bound-at-every-ordinary-minimum.md#the-finite-counts). Take $q=\lceil s^{-\beta/2}\rceil$. That estimate and (8) imply

~~~math
 \begin{aligned}
       C&=\ln|A_U(a+q)|-\ln|A_{J_0}(a)|
        \\ &\ll s^{\delta-\beta} S + k\ln D+1+n e^{-t}\ll S/T_* .
 \end{aligned}
~~~

Here $\ln D\le R\le s^{-\beta}/100$ and (2) pays for the index, even for the larger choice of $t$. Apply the [anchored thinning argument (4)](sparse-intersections-that-recover-the-drop-in-the-minimum.md#an-elementary-way-to-reduce-the-number-of-positions) with this $`J_0,a,q`$ and stopping size $`\lceil S/T_*\rceil`$. This adds at most $`\lceil S/T_*\rceil+4C/\ln q=O(S/T_*)`$ sites to $`J_0`$, giving $`M\cdot A\subseteq v+A_J(b')`$ with $`|J|\ll S/T_*+X/t`$. For the alphabet budget, that proof starts with $a$ and multiplies its size by at most $3q!q$ at each stage before one final factor of two. The scalar multiplies by $q!$ per stage. Thus

~~~math
            \ln(M b')\le \ln(2a)+O(\ell q\ln q)
                     \le 21R+o(s^{-\beta})<\ln b.
~~~

Scalar multiplication is injective over the unit, and also at the prime since $\ln b=o(n)$ by the lower bound on the rates. We have proved (1).

The estimate $`|J|\ll S/\ln b`$ also holds if, at $t=c s^{-\beta}$, the integer $`c_{m_0}`$ has a bounded number of distinct prime factors and $c$ is chosen sufficiently small for that bound. This includes $`c_{m_0}=1`$. More generally one can use any $t$ between the stated scales with $t+\ln D\le R$, giving $`O(S/T_*+X/t)`$ positions. A uniform bound on the number of distinct prime factors at the larger scale has not been shown.

## Location and sum of the extra sites

The initial $`m_0`$ positions and all sites retained under the index rule lie in the first $O(X)$ positions. The covariance selections, $`J_2`$ and the additional sites in the final thinning argument together have size $`O(S/T_*)`$. Thus for some absolute $`C_1,C_2`$ at fixed $\beta$ we have

~~~math
            |J\setminus [0,C_1X)|\le C_2 S/\ln b.
~~~

The same conclusion with the interval at the other end follows by taking the list in reverse order. After rescaling, the multiplier becomes its inverse, also minimizing since reversal preserves cardinalities. Reversing the rows of the relation lattice intertwines the optimizations at the two units, sending $`G_0`$ to its reciprocal up to sign because the endpoint coordinates are active. This preserves $`H_{G_0}`$ and $X$.

For $n=2^i$ write $`s_i=r(2^i)`$, $`S_i=2^i s_i`$, $`b_i=\lfloor\exp(s_i^{-\beta})\rfloor`$. For each winner take the minimum size $`j_i`$ of any $J$ satisfying the containment in (1) with $`1\le M\le b_i`$. By increasing $`C_2`$ if necessary, for each $`0\le\eta<\beta/2`$ we have

~~~math
   \boxed{\displaystyle
    \sum_{i\ge I:\ s_i\le s_0} s_i^{-\eta}
       \max_{\mathrm{winners}}
       \left(\frac{j_i}{S_i}-\frac{C_2}{\ln b_i}\right)_+
       \ll_{\beta,\eta}
       \frac{s_I^{\beta/2-\eta}}{\sqrt{1+\ln(1/s_I)}} .}             \tag{9}
~~~

Here $I$ is sufficiently large and $`s_0`$ sufficiently small. Indeed (1) and the bound on $X$ give an upper bound for each weighted summand by a constant times

~~~math
              (s_i-s_{i+1})
               \frac{s_i^{\beta/2-\eta-1}}{\sqrt{\ln(1/s_i)}} .
~~~

By concatenation at a minimizing unit, $`s_i`$ is nonincreasing on the tail. Bound the denominator below using $`s_I`$ and integrate $v^{\beta/2-\eta-1}$ over the disjoint intervals of decrease. This proves (9). It leaves the summability of the relative drops $`(s_i-s_{i+1})/s_i`$ themselves open.
