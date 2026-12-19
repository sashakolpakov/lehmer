# Crossing at an ordinary minimum

A large loss on doubling can come from a change of preferred multiplier or from a change inside the same multiplier. We obtain an arithmetic test for both possibilities, including at indices where the relative loss stays bounded away from zero. The slope used here is the log Mahler measure of a polynomial. For the internal change the two polynomials are related by exact divisibility.

## A supporting line at every small rate

Let $\alpha$ be a nontorsion algebraic unit and $L_v(\alpha)$ the natural log of the number of ordinary binary readings in width $v$. Write $L_v[G]$ for the analogous log number of binary remainders modulo a monic integral polynomial $G$. Put $S=L_n(\alpha)$ and $s=S/n$.

**Theorem 1.** As $s\to0$ there is a monic integral polynomial $G=G_n(\alpha)$ with unit constant term and $G(\alpha)=0$ such that, writing $g=\deg G$, $h=\ln M(G)$ and $t=\frac12\ln(1/s)$, we have

~~~math
 \boxed{\begin{aligned}
      S&=L_n[G]+o(S)=nh+E_G(n)+g t+o(S),
      \\ L_v(\alpha)&\le L_v[G]\le S+(v-n)h+o(S)(1+\ln^+(v/n))
                       \qquad(v\ge1).
 \end{aligned}}                                                          \tag{1}
~~~

Here $E_G(k)$ is the log volume of the first $k$ consecutive coefficient shifts minus $kh$. The error is uniform in $v$ and the unit. For this choice of polynomials we also have

~~~math
             G_{2n}(\alpha)\mid G_n(\alpha).                              \tag{2}
~~~

No near-minimality or small doubling loss is assumed. The price for this scope is that the error in (1) is measured against the entire log count. The [earlier affine estimates](the-same-excess-at-the-previous-width-and-the-cost-of-changing-minimizers.md) give smaller errors relative to the excess under their additional conditions.

### Choosing a nearby width

Let $\Lambda_v$ be the integer relation lattice at $\alpha$ in width $v$. Write $B_a(v)$ for the minimum of $`\ln\det M+(v-\mathop{\mathrm{rank}}M)a`$ over sublattices of $\Lambda_v$, and $M_v(a)$ for the greatest-rank minimizer. Determinants are Euclidean covolumes in the respective spans. At $u=\ln\sqrt2$ the [codimension estimate (3)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept) gives

~~~math
      D=n-\mathop{\mathrm{rank}}M_n(u)\ll S/\ln(1/s).
~~~

We take $s$ small enough that $`t>u`$. The codimension at $t$ is at most $D$. Take the first $w\ge n$ where the codimensions at $t$ in widths $w,w+1$ agree. By [inclusion and the consecutive shifts description](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans),

~~~math
       n\le w\le n+D,\qquad M_w(t)=\mathcal T_w^G,                     \tag{3}
~~~

where $\mathcal T_v^G$ is the lattice of all fitting integer multiples of a primitive polynomial $G$ at width $v$, taken with positive leading coefficient. Indeed the nonzero minimizing spaces have nonincreasing codimensions by shifting. The integer relation kernel is saturated by torsion freeness, so the minimizing lattice is saturated in the whole integer lattice.

Take $F$ to be the full gcd at $u$ in width $w$ and $f=\deg F$. We have $L_w(\alpha)=S+O(D)$ by adding at most $D$ bits. By the same codimension and gcd estimates, $F$ is monic with unit constant term, $\ln M(F)\le L_w(\alpha)/w$, and $f\le D$ by inclusion of shifts. Since $M_w(u)\subseteq M_w(t)$, we have $G\mid F$. Thus $G$ is monic with unit constant term, and it vanishes at $\alpha$ by (3). For width $2n$ the threshold does not decrease by subadditivity of $L_n$, and the new nearby width is larger than $w$. Padding the first minimizing lattice into the second one proves (2).

### Saturation of the extra directions

For $R=F,G$ put $D_w^R=\ln\det\mathcal T_w^R$. Let $\Pi$ be orthogonal projection off the span of $\mathcal T_w^F$, and use

~~~math
  Z=\Pi[-1/2,1/2]^w,\qquad J=\Pi\Lambda_w,\qquad K=\Pi\mathcal T_w^G,
       \qquad r=e^t=s^{-1/2}.
~~~

The orthogonal quotient $J/K$ means the projection off the span of $K$ within the projected space. Since the lattices of fitting multiples are saturated, $K$ is primitive in $J$ and

~~~math
      \mathop{\mathrm{rank}} K=f-g,\qquad
                      \ln\det K=D_w^G-D_w^F .
~~~

The variational inequalities at $t$ imply that both $rK^\vee$ and $(J/K)/r$ are weakly stable, meaning that every sublattice has determinant at least one. In fact $K$ is an orthogonal quotient of $M_w(t)$ and every further quotient of rank $b$ has determinant at most $r^b$. Duality gives the first assertion. The second follows by lifting sublattices off $M_w(t)$.

Two estimates at this scale are

~~~math
 \begin{aligned}
              \ln\mathop{\mathrm{vol}} Z&\ge ft-O(f),
      \\ \ln\max_y |(y+J)\cap Z|&\le (f-g)t-\ln\det K+o(S).
 \end{aligned}                                                           \tag{4}
~~~

For the first, use the [ordinary projection volume lower bound (23)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#retaining-the-full-support-excess-at-every-later-width) with $`r_z=|\ln|z||`$ for the roots of $F$ repeated with multiplicity. It gives

~~~math
 \begin{aligned}
      \ln\mathop{\mathrm{vol}} Z
       &\ge \tfrac f2\ln(w/f)-\tfrac12\sum_z\ln(1+w r_z)-O(f)
       \\ &\ge \tfrac f2\ln\frac{w}{f+2w\ln M(F)}-O(f)\ge ft-O(f).
 \end{aligned}
~~~

Here $\sum r_z=2\ln M(F)$ and $f+2w\ln M(F)\ll S$.

For the second let $B=(\ln(1/s))^{1/4}$ and use a Gaussian of width $r B$. The body lies in the ball of radius $\sqrt w/2$, so paying for the Gaussian weight costs a log of at most $w/(8r^2B^2)=o(S)$. Write $`\Theta_L(a)=\sum_{z\in L}\exp(-\|z\|^2/(2a^2))`$. By [Poisson centering, slicing and the stable estimate (2)–(3)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice),

~~~math
 \begin{aligned}
     \Theta_J(r B)&\le \Theta_K(r B)\Theta_{J/K}(r B),
     \\ \Theta_K(rB)&=\frac{(\sqrt{2\pi}\,rB)^{f-g}}{\det K}
                        \Theta_{rK^\vee}(1/(2\pi B)),
     \\ \ln\Theta_{rK^\vee}(1/(2\pi B))+
                \ln\Theta_{J/K}(r B)&\ll f(1+\ln B)=o(S).
 \end{aligned}
~~~

The quotient may have rank smaller than $g$. These bounds prove (4) in every rank.

The [projected volume formula (4)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept) gives $`L_w(\alpha)=D_w^F+\ln\mathop{\mathrm{vol}}(Z\bmod J)+o(S)`$. Dividing ordinary volume by the multiplicity in (4) gives

~~~math
             S\ge D_w^F+gt+\ln\det K-o(S)
                    =D_w^G+gt-o(S)=B_t(w)-o(S).                     \tag{5}
~~~

### Using the polynomial at all widths

For $v\ge g$, adding half-open unit cells in the power basis and bounding the projection volume by Cauchy–Schwarz on the maximal minors gives

~~~math
      L_v[G]\le (v-g)h+E_G(v-g)+g\ln2+\tfrac12\ln\binom vg .
~~~

This is the [cell argument in the proof of (7)](the-same-excess-at-the-previous-width-and-the-cost-of-changing-minimizers.md#the-higher-threshold-preserves-all-nontorsion-factors). The last two terms are at most

~~~math
      gt+O(g(1+\ln(S/g)+\ln^+(v/n)))
                =gt+o(S)(1+\ln^+(v/n))
~~~

since $g\le D\ll S/\ln(1/s)$. Also $D_w^G=(w-g)h+E_G(w-g)$, so $E_G(w-g)=O(S)$ by (5). By monotonicity and the [additive width estimate (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error),

~~~math
       E_G(v-g)\le E_G(w-g)+
            O\left(g+\frac{S(1+\ln^+(v/n))}{\ln(n/g)}\right).
~~~

In particular $E_G(n)=E_G(w-g)+o(S)$ by the two-sided comparison of these comparable widths. Also $(w-n+g)h=o(S)$. Thus (5) and the cell upper bound give the first line of (1), then the second for $v\ge g$. At $`v<g`$, use $L_v[G]\le g\ln2=o(S)$ and $S-nh\ge-o(S)$. This proves Theorem 1.

At a native minimum $S=\min_\gamma L_n(\gamma)$ over nontorsion algebraic units, **every** divisor $R\mid G$ having a nontorsion root $\beta$ therefore satisfies

~~~math
                   S\le L_n(\beta)\le L_n[R]\le L_n[G]=S+o(S).         \tag{6}
~~~

In particular if $G$ splits into several nontorsion factors their individual remainder counts and even the count modulo their full product all agree on this log scale.

## Four contributions when a minimum changes

Use the [ordinary minimizing pairs and lifts](a-single-power-and-a-tauberian-bound-for-the-minimum-ordinary-support.md#lifting-the-counts-and-comparing-widths) at consecutive dyadic widths $m=n/2$ and $n=2^j$. The units $\alpha,\beta$ respectively minimize the native counts at $m,n$. Write

~~~math
 \begin{gathered}
     S_{j-1}=L_m(\alpha),\quad S_j=L_n(\beta),\quad s_j=S_j/n,\quad
      Q_{j-1}=2S_{j-1}-L_n(\alpha),\quad Q_j=2S_j-L_{2n}(\beta),
        \qquad b_j=Q_j/(2S_j),
     \\ g_j=L_m(\beta)-S_{j-1},\qquad r_j=L_n(\alpha)-S_j.
 \end{gathered}
~~~

All counts here are also the finite counts at the original chosen primes. In what follows suppose $s_j\to0$, without a hypothesis on the losses. Use Theorem 1 for the four polynomials

~~~math
      A=G_m(\alpha),\qquad B=G_n(\beta),\qquad
           C=G_m(\beta),\qquad D=G_{2n}(\beta).
~~~

Write $h_T=\ln M(T)$. We have $D\mid B\mid C$. For the **same** unit $\beta$ put

~~~math
      P_j=2L_m(\beta)-S_j,\qquad Y_j=S_j-nh_B .
~~~

Then

~~~math
 \boxed{\begin{aligned}
       Q_j-Q_{j-1}
          &=(Q_j-Y_j)+(Y_j-P_j)+2g_j+r_j,
      \\ -o(S_j)\le Q_j-Y_j&\le n(h_B-h_D)+o(S_j),
      \\ -o(S_j)\le Y_j-P_j&\le n(h_C-h_B)+o(S_j),
         \\ 0\le g_j+r_j&\le m(h_A-h_B)+o(S_j).
 \end{aligned}}                                                         \tag{7}
~~~

In addition,

~~~math
       \boxed{\displaystyle Q_j-Q_{j-1}+r_j
                                    \le n(h_A-h_D)+o(S_j).}           \tag{8}
~~~

For the identity in (7) just collect terms. All the widths in question have log counts between $S_j/2$ and $2S_j$ by minimality and concatenation. Applying (1) at both ends of the interval $[n,2n]$ gives

~~~math
    n h_D-o(S_j)\le L_{2n}(\beta)-S_j\le n h_B+o(S_j).
~~~

Likewise $S_j-L_m(\beta)$ lies between $m h_B-o(S_j)$ and $m h_C+o(S_j)$. These bounds give the next two lines. Use (1) for the older unit going forward and the newer one going backward to get the last line. For (8) note that

~~~math
         Q_j\le S_j-nh_D+o(S_j),\qquad
         Q_{j-1}\ge S_{j-1}-m h_A-o(S_j),\qquad
         S_j+r_j\le S_{j-1}+m h_A+o(S_j).
~~~

Subtract and use $n=2m$.

In particular, if the log losses $Q_j$ increase by a fixed proportion of the log count while $g_j+r_j=o(S_j)$, (7) forces a nontorsion factor of $C/D$ of positive total log measure on the scale of $s_j$. If $C/D$ has only torsion roots, the same increase requires an actual crossing cost $2g_j+r_j$ of that size.

### When the old and new polynomials meet

Suppose $Q_j-Q_{j-1}\ge cS_j$ for some fixed $`c>0`$. If $A,B$ have any common nontorsion root, one of the two **actual minima** has a polynomial $G$ from (1) splitting as $G=R T$, where both factors have nontorsion roots and

~~~math
                            h_T\ge (c/2-o(1))s_j .                     \tag{9}
~~~

Indeed $h_A-h_D\ge(c-o(1))s_j$ by (8). If $h_A-h_B$ supplies at least half of that difference, take $G=A$ and $R=\gcd(A,B)$. Otherwise take $G=B$ and $R=D$. Now (6) applies to both factors and their product at that minimum. In particular one of the nontorsion roots in this splitting has individual log measure at most half the log measure of $G$. No coprimality is required.

## A degree-free lower bound on the increase, even near a plateau

Here is a separate combinatorial estimate that also handles large normalized losses when $Q_j-Q_{j-1}$ is small.

Let $A$ be any nonempty finite subset of an abelian group and $T$ an automorphism. Write $A_k=\sum_{i=0}^{k-1}T^i A$, $`S=\ln |A|`$ and $`\Delta=\ln |A_2|-S`$. Then

~~~math
                \boxed{\ln |A_k|\le S+(2k-1)\Delta\quad(k\ge1).}       \tag{10}
~~~

Let $Y$ be uniform on $A_k$ and fix one representative tuple $`(V_i)_{0\le i<k}`$ for each possible $Y=\sum_iT^i V_i$. Independently of $Y$ take independent $U_i$ uniform on $A$. Add the noise

~~~math
                             Z=\sum_i T^{i+1} U_i .
~~~

Its entropy is at most $S+(k-1)\Delta$. Indeed the first term costs $S$. Each later increase in the entropy of the running sum is the mutual information of the new summand with the new sum by independence. Omitting all earlier terms except its immediate predecessor can only increase this information by data processing. The two-term sum has entropy at most $`\ln|A_2|`$ and the predecessor has entropy $S$.

Since $Y+Z$ is a function of the tuple $(V_i+T U_i)_i$, data processing gives

~~~math
 \begin{aligned}
      I(Y;Y+Z)&\le I(Y;(V_i+T U_i)_i)
             \\ &\le \sum_i \mathsf H(V_i+T U_i)-k S\le k\Delta .
 \end{aligned}
~~~

Conditional on $Y$ the coordinates are independent translates of the uniform noise. Finally $\mathsf H(Y)\le\mathsf H(Y+Z)=\mathsf H(Z)+I(Y;Y+Z)$ by independence, proving (10).

For an ordinary reading in width $n$, take $A$ to be the reading set and $T$ multiplication by the $n$-th power of the multiplier. In the native unit ring this is invertible. For a unit $\gamma$ with $H(\gamma)=\ln M(\gamma)\le1/100$, the [earlier support bound (2)](an-additive-gain-over-the-full-measure-term-at-every-later-binary-width.md#preserving-the-earlier-support) gives $\liminf_{k\to\infty}L_{kn}(\gamma)/k\ge nH(\gamma)$. Consequently at every width,

~~~math
              L_{2n}(\gamma)-L_n(\gamma)\ge \tfrac12 n H(\gamma).      \tag{11}
~~~

In particular, writing $z_j=1-2b_j$ for the ratio $(L_{2n}(\beta)-S_j)/S_j$, we get

~~~math
            z_j\ge \frac{H(\beta)}{2s_j}
                 \gg \frac{(\ln j/j)^3}{s_j}.                        \tag{12}
~~~

Indeed $H(\beta)\le s_j$ by the [full gcd estimate](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept) and the lift has degree below $2^j$, so the [Dobrowolski bound used for the ordinary minimum](a-single-power-and-a-tauberian-bound-for-the-minimum-ordinary-support.md#lifting-the-counts-and-comparing-widths) applies. On any subsequence where $s_j\le K(\ln j/j)^3$, the normalized losses are separated from $1/2$ by a positive constant depending only on $K$.

## A large loss constrains every subsequent minimizing choice

In fact, for every $t\ge1$,

~~~math
 \boxed{\begin{aligned}
   1\le S_{j+t}/S_j &\le 1+(2^{t+1}-1) z_j,
   \\ z_{j+t} &\le 6\,\frac{S_{j+t}-S_{j+t-1}}{S_{j+t}}
                           \le 6(2^{t+1}-1) z_j .
 \end{aligned}}                                                       \tag{13}
~~~

The first upper bound is (10) on the unit $\beta$ with $k=2^t$, by comparison with the later minimum. For the second choose **any** minimizing lift at $j+t$. Use its half-width reading set in (10) with $k=4$. Its half-width log count is at least $S_{j+t-1}$ and its full-width log count is $S_{j+t}$. Subtract the latter from the four-block bound, leaving at most six times the increase from half to full width. The last inequality uses monotonicity of the minimum log counts. Only the finite partitions through twice each unit's own minimizing width need to be lifted.

Thus, for example, if $z_j\to0$ on a subsequence and $w_j$ is any sequence of positive integers with $2^{w_j} z_j\to0$, all the next $w_j$ minima simultaneously satisfy $S_{j+t}=(1+o(1))S_j$ and $b_{j+t}=1/2-o(1)$, including every tie. The rate at the end of the interval is at most $(1+o(1))2^{-w_j}s_j$.

Finally at a [geometric record (8)](the-loss-at-many-strides-of-the-same-minimizing-word.md#a-single-test-on-geometric-records) with parameter $`1<\rho<2`$,

~~~math
               Q_j-Q_{j-1}\ge Q_j\left(1-\frac{s_{j-1}}{\rho s_j}\right).
~~~

For fixed $`\xi>0`$ with $`\rho-\xi>1`$, records with $b_j$ bounded below and $s_{j-1}/s_j\le\rho-\xi$ therefore satisfy (9) whenever the two polynomials meet. In the remaining case $`s_{j-1}/s_j>\rho-\xi`$, the [overlapping words estimate (11)](the-joint-count-at-two-consecutive-minima.md#how-much-of-a-divergent-abel-sum-must-come-from-the-large-joint-counts) gives $z_j\le 2-\rho+\xi+o(1)$, and (12)–(13) apply directly. The bounds do not exclude repeated changes between disjoint polynomials or the accumulation of the normalized losses.
