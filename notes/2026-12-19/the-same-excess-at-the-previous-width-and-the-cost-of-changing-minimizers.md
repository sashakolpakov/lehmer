# The same excess at the previous width and the cost of changing minimizers

For a nontorsion algebraic unit $\alpha$ write $L_m(\alpha)$ for the natural log of the number of binary readings on the first $m$ powers starting at one. Put $\mathcal M(m)=\min_\gamma L_m(\gamma)$ over nontorsion algebraic units.

Take a word of length $n$ at $\alpha$. Write $S=L_n(\alpha)$ and $s=S/n$. Use the [full gcd](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md) $F$ at threshold $u=\ln\sqrt2$ and set

~~~math
            H=\ln M(F),\qquad X=S-nH .
~~~

**Theorem 1.** There is an absolute $\delta>0$ such that if

~~~math
             \mathcal M(n)\ge (1-\delta)S,\qquad
                         L_{2n}(\alpha)\ge 2(1-\delta)S,              \tag{1}
~~~

then uniformly as $s\to0$,

~~~math
 \boxed{\begin{aligned}
     L_m(\alpha)&\le mH+X+o(X) && (1\le m\le n),
     \\ L_m(\alpha)&= mH+X+o(X) && (n/3\le m\le n).
 \end{aligned}}                                                       \tag{2}
~~~

In the second range the full gcd at width $m$ has the same nontorsion part as $F$, with multiplicities. The distinction between $H$ and the log measure of the minimal polynomial of $\alpha$ matters. The statement retains all the nontorsion factors even if several of them contribute.

At an ordinary minimum, if the minimum rates are close at widths $n$ and $4n$, this gives

~~~math
      2L_{n/2}(\alpha)-L_n(\alpha)
                =(1+o(1))X,\qquad
      2L_n(\alpha)-L_{2n}(\alpha)
                =(1+o(1))X .                                        \tag{3}
~~~

Here $n$ is even. We give the precise conditions and a consequence for the total change of minimizing multipliers [below](#two-finite-comparisons-at-a-change-of-minimizer).

## The higher threshold preserves all nontorsion factors

Let $\Lambda_w$ be the integer relation kernel in width $w$ for $\alpha$. Write $B_t(w)$ for the minimum of $`(w-\mathop{\mathrm{rank}}M)t+\ln\det M`$ over sublattices $M\subseteq\Lambda_w$, and $M_w(t)$ for the greatest-rank minimizer. Determinants of lattices are Euclidean covolumes in their spans, with $\det 0=1$. Put

~~~math
       D=n-\mathop{\mathrm{rank}} M_n(u),\qquad
       t=\tfrac12\ln(n/D),\qquad a=X/S .
~~~

The [two-block estimates (3) and (21)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#retaining-the-full-support-excess-at-every-later-width) give

~~~math
        D\ln(1/s)\ll X,\qquad
        \deg F+E_F(n)\ll X,\qquad 0\lt a\le3\delta .                     \tag{4}
~~~

Here $E_R(k)$ denotes log volume of the first $k$ coefficient shifts of $R$ minus $k\ln M(R)$. In proving (4) one needs only the second condition of (1). We will choose $\delta$ sufficiently small, then take $s$ sufficiently small. In particular $t>u$. With $D\le C a S/\ln(1/s)$, monotonicity of $v\ln(n/v)$ at small $v/n$ gives

~~~math
         Dt\ll S a\left(1+\frac{\ln(1/a)+\ln\ln(1/s)}{\ln(1/s)}\right)
                    \ll S(\delta+o(1)).                              \tag{5}
~~~

Write $G$ for the primitive positive-leading gcd at $t$, $g=\deg G$ and $h=\ln M(G)$. By [nesting](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans), $G\mid F$ and $g\le D$. Hence $G$ is monic with unit constant term. Also $G(\alpha)=0$ since every relation vanishes there.

For any such polynomial $R$, write $D_v^R$ for the log determinant of the lattice of all its fitting multiples in width $v$. We have

~~~math
       D_n^G\le B_t(n)+Dt\le B_u(n)+2Dt\le S+C(X+Dt).                \tag{6}
~~~

The first step is the [shift extension argument for the actual gcd](the-peak-pays-for-the-entire-excess-of-a-single-binary-reading.md#passing-to-support-for-the-actual-gcd). In detail, start at $M_n(t)$ and adjoin its consecutive translates until the next rank increase is one. This happens within $D$ steps by the highest-degree argument. The resulting rational span consists of all fitting multiples of the gcd, since it uses both endpoints and adjoining its own shift raises the rank by one. Each added projected lattice has log determinant at most $t$ times the added rank by optimality, so the whole increase is at most $2Dt$. More precisely if the starting codimension was $k\le D$ the increase is at most $(k+D)t$, of which $kt$ is already in $B_t(n)$. Saturating and decreasing the width to $n$ can only decrease the determinant. The second step in (6) uses $M_n(u)$ as a trial and the last uses $B_u(n)-nH\ll X$.

We claim

~~~math
                        E_G(n)\ll(\delta+o(1))S .                      \tag{7}
~~~

First $E_G(n-g)=D_n^G-(n-g)h=O(S)$. The [additive comparison of shift widths (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) gives $E_G(2n)-E_G(n-g)=O(g+S/\ln(n/g))=o(S)$. Remainders modulo $G$ determine the readings. By adding a disjoint half-open unit cube in the power basis at each remainder, as in the [recurrence volume bound (8)–(9)](the-joint-cost-of-power-readings-after-keeping-every-shorter-tail.md#an-upper-bound-from-the-recurrence-space), we obtain

~~~math
 \begin{aligned}
       L_{2n}(\alpha)
             &\le D_{2n}^G+g\ln2+\tfrac12\ln\binom{2n}{g}
             \\ &\le D_n^G+n h+O(Dt)+o(S).
 \end{aligned}
~~~

For the first line, the volume of the projected unit cube is the sum of absolute maximal minors of a matrix with orthonormal rows, at most $\binom{2n}{g}^{1/2}$ by Cauchy–Binet. For the second line use $g\le D$ and the preceding estimate of the increase of $E_G$. Now (1) and (6) imply $nh\ge S-O((\delta+o(1))S)$. Substitution in (6) proves (7).

Apply the [quotient estimate (7)](the-nontorsion-factors-at-a-minimum-and-their-overlap-at-every-short-power.md#estimates-for-taking-a-quotient) to $F,G$ at width $n$. It gives $\deg(F/G)+E_{F/G}(n)\ll(\delta+o(1))S$. If $F/G$ had a nontorsion root then both $G$ and $F/G$ would give an upper bound on $\mathcal M(n)$ by their own remainder counts. By the recurrence volume bound those two bounds add to

~~~math
                  2\mathcal M(n)\le nH+O((\delta+o(1))S).
~~~

Since $nH\le S$ this contradicts (1) for sufficiently small absolute $\delta$. Consequently

~~~math
           F/G\text{ has only roots of unity},\qquad h=H .             \tag{8}
~~~

## Recovering the full measure from the projected volume

Write $L_m[G]$ for the log number of width-$`m`$ binary remainders modulo $G$. The high threshold was chosen so that

~~~math
                 L_n(\alpha)\le L_n[G]\le L_n(\alpha)+O(D).           \tag{9}
~~~

Indeed project orthogonally off $M_n(t)$ by $\Pi$. In a fixed reading at $\alpha$ the projected inputs are in one coset of $J=\Pi\Lambda_n$. The dimension of the projected space is at most $D$, and $e^{-t}J$ is weakly stable by optimality, meaning that every sublattice has determinant at least one. After centering the binary cube and scaling by $e^{-t}$ the projected points lie in a ball of radius $\sqrt D/2$. This ball contains at most $e^{CD}$ points of any given coset by Poisson centering and the [stable Gaussian estimate (2)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) at unit parameter. Equal projections imply equal remainders modulo $G$ by saturation of the minimizing lattice. This proves (9).

Use the standard power basis of the real remainder space modulo $F$ of dimension $f=\deg F$. Denote by $C_m$ the image there of $[-1/2,1/2]^m$ under taking remainders. Put

~~~math
       K=\{v\in\mathbb Z^f:v\equiv0\bmod G\},\qquad
       W_m=\mathop{\mathrm{vol}}(C_m\bmod K)
                   \quad(m\ge f),
~~~

using the coefficient vector as polynomial representative and Euclidean quotient volume. The important point is that $K$ is independent of $m$. We have

~~~math
      L_m[G]\le\ln W_m+f\ln2 \quad(m\ge f),
                 \qquad S=\ln W_n+o(X).                               \tag{10}
~~~

For the first bound, distinct remainders modulo $G$ give different integer points modulo $K$. Their unit cells are disjoint there and fit in a translate of $2C_m$ since the first $f$ columns give the identity. The doubling map on the quotient increases volume by at most $2^f$.

For the second bound use the [projected volume formula (4)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept) for the reading modulo $G$. We give the details of its applicability to this ring.

* At all widths $j\le n$ and thresholds $v\le u$, the minimizers and costs are the original ones. Every row of $M_j(v)$ is divisible by $G$ by padding into $M_n(t)$. Conversely the kernel modulo $G$ is contained in the kernel at $\alpha$, so the original trials already attain the minimum. The greatest-rank convention is preserved.
* The proof of the [short suffix bound (6)–(10)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#extracting-nearly-the-whole-cost-in-a-short-suffix) uses these costs and shift inclusion, with the parameters $X,s$ and starting width chosen for $\alpha$. The entropy bound for the reading modulo $G$ follows even by projection to the original reading at $\alpha$ for every choice of biases. All the estimates selecting the early polynomial $Q$ therefore hold with the same errors $O(\epsilon X)$ for an arbitrary fixed tolerance $\epsilon$.
* In the [rounding and volume transfer (11)–(15)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#keeping-the-whole-projected-input-volume) take the remaining kernel to be the multiples of $G$. All multiples of $F$ and of $Q$ are still relations. Multiplication by the variable is invertible by the unit constant term of $G$, and doubling is injective by torsion freeness. The lattice multiplicity estimate uses just the minimizing cost at $u$, which is unchanged. This gives the lower bound of the volume formula with error $o(X)$.
* In orthonormal projection coordinates for $F$ the volume formula adds $D_n^F$ to the log volume modulo the projected kernel. Passing to the power basis multiplies volumes by $e^{D_n^F}$, since the first $f$ projected coordinate vectors have volume $e^{-D_n^F}$ and go to the standard basis. The projected kernel goes to $K$, since $G\mid F$ and the first $f$ coordinates realize every representative.

Thus the lower bound is $L_n[G]\ge\ln W_n-o(X)$. Since $D=o(X)$ by (4), (9) and the first bound of (10) prove the second.

### Expansion in a quotient of fixed dimension

Let $T$ denote multiplication by the variable modulo $F$. It preserves $K$ in both directions. Project the quotient $\mathbb R^f/K$ onto the expanding generalized eigenspaces of the multiplication operator modulo $G$, along its remaining generalized eigenspaces, in real coordinates. This is well-defined since reduction modulo $G$ kills $K$. Denote the projection by $\pi$ and the resulting invertible operator on this base by $T_+$. Its absolute determinant is $e^h=e^H$ by (8), with multiplicities included.

At $f\le m\le n$ we claim

~~~math
                      W_n\ge 2^{-f} e^{(n-m)H} W_m .                  \tag{11}
~~~

Disintegrate quotient volume over $\pi$ using translation-invariant volume on the fibers with the constant Jacobian absorbed. This follows also by a linear choice of complementary coordinates in $\mathbb R^f$ since $K$ lies in the kernel of the base map. The base of $C_m$ has positive finite volume. Take a fiber of $C_m\bmod K$ with volume at least $`W_m/\mathop{\mathrm{vol}}(\pi C_m)`$. For every point of $T_+^{n-m}\pi C_m$, a lift from $T^{n-m}C_m$ translates that entire fiber into the sum of the two bodies modulo $K$. Different base points give different fibers. By integration the sum has volume at least $e^{(n-m)H}W_m$. But

~~~math
                     C_m+T^{n-m}C_m\subseteq 2 C_n .
~~~

The local Jacobian of doubling is $2^f$, proving (11). When $2m\le n$ the two sets of input positions are disjoint and the factor $2^{-f}$ can be removed.

By (9)–(11) and $L_m(\alpha)\le L_m[G]$ we have the first line of (2). For $m<f$ simply use $L_m(\alpha)\le m\ln2\le f\ln2=o(X)$.

## Matching the lower bound at shorter widths

Take $m=\lceil n/3\rceil$. Put $F_m,H_m,X_m$ for the corresponding full gcd at $u$, its log measure and the excess for the **same** $\alpha$ at width $m$. By the first line of (2) the rate there tends to zero. Apply the [later-width bound (24)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#retaining-the-full-support-excess-at-every-later-width) at $m$ to obtain

~~~math
 \begin{aligned}
         S&\le nH_m+X_m+o(X_m)
          \\ &=\frac nm L_m(\alpha)
                             -\left(\frac nm-1-o(1)\right)X_m
          \\ &\le nH+\frac nm X+o(X)
                             -\left(\frac nm-1-o(1)\right)X_m .
 \end{aligned}
~~~

It follows that $X_m\le(1+o(1))X$, and $n H_m\le nH+O(X)$ by the first line of (2). By (4) at this width and subadditivity of excess, $\deg F_m+E_{F_m}(n)\ll X_m$. Here we only use the general degree and excess estimate in (4), which does not need either hypothesis in (1).

By nesting $F\mid F_m$. The quotient estimate gives $\deg(F_m/F)+E_{F_m/F}(n)\ll X$. If the quotient had a nontorsion root, its remainder count would give $\mathcal M(n)\le n(H_m-H)+O(X)\ll X$, impossible by (1) and (4) for small enough $\delta$. Hence the nontorsion parts are identical. For every intermediate width $m\le v\le n$, its gcd $F_v$ satisfies $F\mid F_v\mid F_m$, so has the same measure too. Now (24) of the cited proof at $v$ yields

~~~math
               X\le L_v(\alpha)-vH+o(L_v(\alpha)-vH).
~~~

The estimate is uniform because $n/v\le3$ and $L_v(\alpha)/v\le3s$. This proves (2).

## Two finite comparisons at a change of minimizer

Use the [minimizing finite experiment](a-single-power-and-a-tauberian-bound-for-the-minimum-ordinary-support.md#the-finite-experiment). At $n=2^j$ let $(p_j,x_j)$ minimize the ordinary count $Y_n(x)$ for primes of bit length $n^2$ and multipliers of order at least $n^2$. Ties can be settled arbitrarily. Put

~~~math
 \begin{aligned}
     S_j&=\ln Y_n(x_j),\qquad s_j=S_j/n,\qquad
                 b_j=1-\ln Y_{2n}(x_j)/(2S_j),
     \\ U_j&=\ln Y_{n/2}(x_j),\qquad V_j=\ln Y_n(x_{j-1}),
     \\ g_j&=U_j-S_{j-1},\qquad r_j=V_j-S_j,\qquad
                    w_j=(g_j+r_j)/S_{j-1}.
 \end{aligned}
~~~

Thus $g_j$ is the extra log count at the shorter width from using the newer multiplier, and $r_j$ the extra log count at the longer width from using the older one. Both are eventually nonnegative by [lifting through twice the tested width](a-single-power-and-a-tauberian-bound-for-the-minimum-ordinary-support.md#lifting-the-counts-and-comparing-widths). Write $\alpha_j$ for any such minimizing native lift and $H_j,X_j$ for the quantities of Theorem 1 there.

**Theorem 2.** Suppose $s_j\to0$. At each sufficiently large $j$ with $s_{j+1}\ge(1-\delta)s_{j-1}$, uniformly over the choices,

~~~math
 \boxed{\begin{aligned}
      (n/2)(H_{j-1}-H_j)&=g_j+r_j+o(X_j),
            \\ X_j-X_{j-1}&=2g_j+r_j+o(X_j).
 \end{aligned}}                                                       \tag{12}
~~~

In particular the measure can increase by at most $o(X_j/n)$ and the unnormalized excess can decrease by at most $o(X_j)$. The opposite changes are measured up to these errors by two nonnegative finite counts on a log scale.

To prove this set $m=n/2$. Both units satisfy (1) in width $n$. Indeed their counts there have logarithms at most $ns_{j-1}$ by minimality and concatenation, while $\mathcal M(n)=ns_j$ and their log counts at width $2n$ are at least $2ns_{j+1}$. Use native counts in this argument. We need modular lifting for the older unit only up to width $n$.

Theorem 1 gives

~~~math
                   U_j=mH_j+X_j+o(X_j),\qquad
                   V_j=nH_{j-1}+X_{j-1}+o(X_{j-1}).                   \tag{13}
~~~

For the second formula apply (2) at width $n$ for the older unit. Its log measure at $n$ is the one at $m$ and its excess at $m$ is asymptotic to the one at $n$, as asserted there. Subtracting $S_{j-1},S_j$ in (13) gives (12) first with errors $o(X_j+X_{j-1})$. The second line and nonnegativity imply $X_{j-1}\le(1+o(1))X_j$, proving (12).

For (3), more precisely take $\alpha=\alpha_j$ and suppose $s_{j+2}\ge(1-\delta)s_j$. Apply (1)–(2) first at $n$, then at $2n$ with this same $\alpha$, since $L_{2n}(\alpha)\le2ns_j$ and $L_{4n}(\alpha)\ge4ns_{j+2}$. This proves (3) and thus $2S_j b_j=(1+o(1))X_j$ on these indices.

## Where the accumulated decrease occurs

Suppose $s_j\to0$ and $b_j\to0$. Put

~~~math
         t_N=\ln(s_{j_0-1}/s_N),\qquad
         T(z)=\sum_{j\ge j_0}\ln(s_{j-1}/s_j)z^j \quad (0\lt z<1)
~~~

for a sufficiently large fixed $j_0$. Use the set $\mathcal I$ from the [joint count test](the-joint-count-at-two-consecutive-minima.md#a-test-using-only-finite-counts). It consists of those $j$ where the log of the number of distinct pairs of readings at $x_{j-1},x_j$ on the same word of length $n/2$ is at least $S_{j-1}+U_j-\sqrt{b_j}S_{j-1}$. Then

~~~math
     \boxed{\displaystyle
         \sum_{\substack{j_0\le j\le N\\ j\in\mathcal I}}w_j
            \sim\sum_{j=j_0}^N w_j\sim t_N,\qquad
         \sum_{j\in\mathcal I,\ j\ge j_0}w_j z^j
            \sim \sum_{j\ge j_0}w_j z^j\sim T(z).}                     \tag{14}
~~~

The limits are $N\to\infty$ and $z\uparrow1$ respectively. This gives coefficient one on a sum of nonnegative finite quantities measuring changes at both tested widths.

Indeed by [the two-block comparison (11)](the-joint-count-at-two-consecutive-minima.md#how-much-of-a-divergent-abel-sum-must-come-from-the-large-joint-counts),

~~~math
     (1/2-o(1))(s_{j-1}-s_j)/s_j
                     \le b_j\le (s_j-s_{j+1})/s_j .
~~~

Hence successive rate ratios tend to one. The conditions for (12) hold eventually, and $X_j/S_j\le(2+o(1))b_j$ by (21) of the two-block estimate. We also have $X_{j-1}\le(1+o(1))X_j$ by (12). Therefore $H_{j-1}/s_{j-1}=1+O(b_j)$ and $|H_{j-1}-H_j|\ll b_j s_{j-1}$. Taylor expansion and (12) give

~~~math
                 w_j=\ln(H_{j-1}/H_j)+o(b_j).                         \tag{15}
~~~

By the [overlap dichotomy (7)–(9)](the-joint-count-at-two-consecutive-minima.md#when-two-nontorsion-parts-meet), $H_{j-1}=H_j$ eventually outside $\mathcal I$. Sum (15) using $\sum_{j=j_0}^N b_j\le t_{N+1}=(1+o(1))t_N$ and $H_N/s_N\to1$. This proves (14) for partial sums, then for Abel sums by multiplying by $(1-z)z^N$ and summing, using divergence of $t_N$.

### Restricting further to substantial changes

For example let $\eta(s)>0$ tend to zero with $s$, and retain just the indices

~~~math
       \mathcal R=
           \{j:b_j\ge\eta(s_j)\}
              \ \cup\ \{j\in\mathcal I:w_j\ge b_j/2\}.
~~~

Uniform exponential growth at all sufficiently large primes at their own bit lengths, for every multiplier of order at least that bit length, is equivalent to $\sum_{j\in\mathcal R} b_j<\infty$.

To check the forward implication use the [minimum comparison](a-single-power-and-a-tauberian-bound-for-the-minimum-ordinary-support.md#lifting-the-counts-and-comparing-widths), giving $\lim s_j>0$ and $\sum b_j<\infty$. Conversely convergence of the restricted series in the case $s_j\to0$ would force $b_j\to0$. The terms with $w_j<b_j/2$ contribute at most $(1/2+o(1))t_N$ to the first sum in (14). But $w_j\ll b_j$ by (15), so the remaining terms force divergence of the restricted series.

On this latter branch $j\in\mathcal I$, $w_j\ge b_j/2$, when $s_j,b_j\to0$, (12) and $X_j\le(2+o(1))S_j b_j$ imply

~~~math
             H_{j-1}-H_j\ge(1/2-o(1))s_{j-1}b_j,\qquad
             X_j-X_{j-1}\ge(1/8-o(1))X_j .
~~~

Thus one may discard even changes to disjoint nontorsion parts if the crossed counts show too little increase. Convergence of the remaining series is open.

## A single comparison with all previous widths

In fact the excess bounds need no accumulation of errors over a long run of changes. Suppose $s_j\to0$. For every pair of sufficiently large indices $i<j$,

~~~math
             X_i\ll X_j,\qquad
             b_j\le\delta\ \Longrightarrow\ X_i\le(1+o(1))X_j .       \tag{16}
~~~

The small error tends to zero as $i\to\infty$, uniformly in $j>i$ and in all the minimizing choices. The second estimate requires small loss only at the final index.

To prove this put $m=2^i$, $n=2^j$ and $R=n/m\ge2$. By the [later-width bound (24)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#retaining-the-full-support-excess-at-every-later-width) at the older minimum,

~~~math
        S_j\le L_n(\alpha_i)
         \le nH_i+\big(1+e_i(1+\ln R)\big)X_i,\qquad e_i\to0 .
~~~

There is no need to lift a word of length $n$ at the older prime. The native comparison suffices. In the reverse direction,

~~~math
        S_i\le L_m(\alpha_j)\le mH_j+C_j X_j
~~~

with $C_j=O(1)$ by the recurrence upper bound applied to $F_j$ and monotonicity of shift excess. If $m<\deg F_j$ use $m\ln2\ll X_j$ instead. When $b_j\le\delta$, (1) holds at the newer minimum, so (2) gives $C_j=1+o(1)$.

Insert $H_i=(S_i-X_i)/m$ into the first estimate and use the second. This gives

~~~math
           \big(R-1-e_i(1+\ln R)\big)X_i\le(R C_j-1)X_j .
~~~

Since $(1+\ln R)/(R-1)$ is bounded on $R\ge2$, this proves (16). In particular if $b_j\to0$ then $X_j$ is asymptotic to its running maximum. Fixed early terms are negligible since $X_j\to\infty$ by (4).

### Retaining only strict records of the unnormalized block loss

The following additional restriction on the finite test is now possible. Write

~~~math
               Q_j=2S_j-\ln Y_{2n}(x_j)=2S_j b_j .
~~~

For the same positive function $\eta$ tending to zero, let

~~~math
 \mathcal R_*=\{j:b_j\ge\eta(s_j)\}
       \ \cup
       \ \{j\in\mathcal I:w_j\ge b_j/2,
                          \ \max_{j_0\le i\lt j} Q_i\le (9/10)Q_j\}.
~~~

The maximum over the empty set is zero. Uniform growth is equivalent to $`\sum_{j\in\mathcal R_*}b_j<\infty`$.

Indeed the reverse implication needs checking only for $s_j\to0$ and $b_j\to0$ as before. Then $Q_j=(1+o(1))X_j$ by (3), since successive rate ratios tend to one. By (16) and divergence of $X_j$,

~~~math
                    \max_{j_0\le i\lt j}Q_i=(1+o(1))X_{j-1} .
~~~

But whenever $j\in\mathcal I$ and $w_j\ge b_j/2$, the bound just after (15) gives $X_{j-1}\le(7/8+o(1))X_j$. Thus all such indices eventually satisfy the strict record condition, which proves the claim. Along the second set in $`\mathcal R_*`$ the positive values of $Q_j$ grow by at least a factor $10/9$ at each successive retained index. A summable upper bound for the normalized losses on this set and the large individual losses is still needed.
