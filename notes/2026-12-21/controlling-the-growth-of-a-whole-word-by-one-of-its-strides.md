# Controlling the growth of a whole word by one of its strides

For a nontorsion algebraic unit $y$, write $`S_l(y)`$ for the log number of distinct sums of subsets of $1,y,\ldots,y^{l-1}$ and $H(y)=\ln M(y)$. We compare the three counts in the [ordinary product inequality](one-product-inequality-for-ordinary-subset-sums-at-every-fixed-stride.md). The useful error scale is the excess for the **stride alone**, which may be much smaller than the corresponding excess for the full progression.

## The growth estimate

At $y,l$ take the integer kernel $`\Lambda_l(y)`$ of evaluation at $y$ on coefficient lists of length $l$. In this kernel minimize

~~~math
       \ln\det L+(l-\mathop{\mathrm{rank}}L)\ln\sqrt2
~~~

over sublattices, using the Euclidean covolume in the span and taking greatest rank at a tie. Write $`F_l(y)`$ for the primitive gcd of its rows as polynomials, with positive leading coefficient, and $`h_l(y)=\ln M(F_l(y))`$. We only use this definition at sufficiently small $`S_l(y)/l`$. In this range the lattice is nonzero, the gcd is monic with unit constant term, and $`H(y)\le h_l(y)\le S_l(y)/l`$ by the [full gcd comparison](../2026-12-19/the-peak-pays-for-the-entire-excess-of-a-single-binary-reading.md#passing-to-support-for-the-actual-gcd).

Fix an integer $j\ge2$ and a real constant $C>1$. Set

~~~math
         \beta=\alpha^j,\qquad N=jm,\qquad
         s=S_m(\beta)/m,\qquad X=S_m(\beta)-m h_m(\beta).
~~~

**Theorem.** Uniformly as $s\to0$ over nontorsion algebraic units $\alpha$, for $N\le l\le CN$,

~~~math
 \boxed{\displaystyle
       (l-N)H(\alpha)-o(X)
             \le S_l(\alpha)-S_N(\alpha)
             \le(l-N)h_N(\alpha)+o(X).}                              \tag{1}
~~~

The errors can depend on $C,j$. The usual estimate using the excess at $\alpha$ would give $`o(S_N(\alpha)-Nh_N(\alpha))`$ in the upper bound. We do not need any comparison of that error with $X$.

Suppose $`h_N(\alpha)=H(\alpha)`$ and $[\mathbb Q(\alpha):\mathbb Q(\beta)]=1$. Then

~~~math
 \boxed{\displaystyle
       S_N(\alpha)+S_N(\beta)-S_{(j+1)N}(\alpha)
                       =(1+o(1))(S_N(\beta)-NjH(\alpha))>0 .}         \tag{2}
~~~

Thus in this setting a strict violation is forced as soon as $s$ is sufficiently small. The hypothesis on $`h_N`$ permits arbitrary cyclotomic factors in $`F_N(\alpha)`$. If the degree drops by $e=[\mathbb Q(\alpha):\mathbb Q(\beta)]$, still with equality of the two heights at $\alpha$, the formula becomes

~~~math
    S_N(\alpha)+S_N(\beta)-S_{(j+1)N}(\alpha)
       =(1+o(1))(S_N(\beta)-NH(\beta))-(e-1)NH(\beta).                 \tag{3}
~~~

In particular this proves the product inequality when the second term dominates the first by a fixed factor.

## Why the stride controls the cost of projection

Write $`G=F_m(\beta)`$, $Q(T)=G(T^j)$ and $`F=F_N(\alpha)`$, with degrees $g,k=jg,f$ respectively. Use $`D_\beta,D_\alpha`$ for the codimensions of the two minimizing lattices. By the [ordinary estimates (3)–(5)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept),

~~~math
       g\le D_\beta,\qquad D_\beta\ln(1/s)\ll X,\qquad
                     E_G(m)\asymp X.                                 \tag{4}
~~~

Here $`E_B(v)`$ is the log volume of the first $v$ coefficient shifts of $B$ minus $v\ln M(B)$. The smallness assumption for $\alpha$ also holds since $`S_N(\alpha)\le j S_m(\beta)`$ by separating residues. By [inclusion of the minimizing lattices on sublists](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans), all $j$ copies of the minimizing lattice for $\beta$ on the residue classes modulo $j$ are in the minimizing lattice at $\alpha$. In particular

~~~math
                     D_\alpha\le jD_\beta,\qquad F\mid Q,             \tag{5}
~~~

the latter by taking the gcd of the rows on residue zero. Thus $`D_\alpha+k=o(X)`$. Also $\deg\alpha\le f$. The [earlier support preservation inequality (2)](../2026-12-19/an-additive-gain-over-the-full-measure-term-at-every-later-binary-width.md#preserving-the-earlier-support) at $\alpha$ now gives the first inequality of (1). At $\beta$ it gives

~~~math
          S_N(\beta)-NH(\beta)\ge X-O(g)\ge(1-o(1))X,
~~~

since $`h_m(\beta)\ge H(\beta)`$. Thus (2)–(3) follow from (1) with $C=j+1$ by $jH(\alpha)=eH(\beta)$.

For $B=F,Q$ and a word of length $v\ge N$, let $`P_v^B`$ be orthogonal projection off the real span of the fitting shifts of $B$. Use

~~~math
  \begin{aligned}
    D_v^B&=(v-\deg B)\ln M(B)+E_B(v-\deg B),
    \\ Z_v^B&=P_v^B[-1/2,1/2]^v,\qquad
    J_v^B=P_v^B\Lambda_v(\alpha),\qquad
    V_v^B=\mathop{\mathrm{vol}}(Z_v^B\bmod J_v^B).
  \end{aligned}
~~~

Use ordinary Euclidean volume on a fundamental domain, including any unbounded directions. All projected groups here are discrete since the spaces are rational. We will prove

~~~math
                    S_N(\alpha)\ge D_N^F+\ln V_N^F-o(X).              \tag{6}
~~~

The distinction from simply applying the ordinary formula at $\alpha$ is the scale on the right of (6).

## Counting which tuples merge

Inside $`J_N^Q`$ take the subgroup $`J_0`$ obtained by projecting the direct sum of the $j$ separate kernels $`\Lambda_m(\beta)`$ on their residue classes. Set $`Z=Z_N^Q`$, $`V_0=\mathop{\mathrm{vol}}(Z\bmod J_0)`$. Grouping the coordinates by residues shows that the fitting shifts of $Q$ and the projections split into $j$ identical blocks for $G$. In particular $`D_N^Q=jD_m^G`$ and $`V_0`$ is the $j$-th power of the corresponding volume at $\beta,m,G$. The [volume formula (4)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#the-volume-to-be-kept) applied only to the stride gives

~~~math
                        jS_m(\beta)=D_N^Q+\ln V_0+o(X).              \tag{7}
~~~

The projected centered binary words occupy $`e^{jS_m(\beta)}`$ points modulo $`J_0`$ and $`e^{S_N(\alpha)}`$ points modulo $`J_N^Q`$. Indeed an integer vector with zero projection is an integer multiple of $Q$ by monic division, hence a relation even in the separate kernels.

Suppose $b$ distinct points modulo $`J_0`$ merge in the second quotient. Subtract the first point to get $b$ distinct elements of $`J_N^Q/J_0`$ represented in $2Z$. Every point of $`Z\bmod J_N^Q`$ then has at least $b$ lifts to $`3Z\bmod J_0`$, by adding these elements to a representative in $Z$. The quotient map is locally volume preserving and its fibers are discrete, so integration gives

~~~math
                   b\,V_N^Q\le\mathop{\mathrm{vol}}(3Z\bmod J_0)
                                     \le 3^k V_0.
~~~

The last step is dilation by three on the quotient. This bounds every fiber of the binary readings. By (7),

~~~math
                          S_N(\alpha)\ge D_N^Q+\ln V_N^Q-o(X).       \tag{8}
~~~

Now use the [volume comparison (14)–(15)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#passing-to-the-later-polynomial). It gives

~~~math
                   V_N^Q\ge e^{D_N^F-D_N^Q-O(k+D_\alpha)}V_N^F .
~~~

To spell out its applicability, $F$ is the actual minimizing gcd at $N$, $F\mid Q$, and the projected kernel of the map from the space for $Q$ to the space for $F$ has lattice given by the projections of the fitting integer multiples of $F$. Its log determinant is $`D_N^F-D_N^Q`$. Lifting any of its sublattices along the fitting shifts of $Q$ gives a trial at the threshold $\ln\sqrt2$. Thus the determinant lower bound for sublattices used in (15) there applies with dimensions $`k,D_\alpha`$. That proof requires no minimizing property of $Q$. This proves (6) by (8) and (5).

## Comparing the two lengths through the larger polynomial

The [upper bound (5) and covering estimate (22)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#retaining-the-full-support-excess-at-every-later-width) now give

~~~math
 \begin{aligned}
     S_l(\alpha)-S_N(\alpha)
          &\le D_l^F-D_N^F+
                  \ln\frac{\mathop{\mathrm{vol}}Z_l^F}
                          {\mathop{\mathrm{vol}}Z_N^F}+o(X).
 \end{aligned}                                                       \tag{9}
~~~

We control both increments through $Q$, avoiding the possibly much larger initial value of $`E_F`$.

First, for $N\le v\le CN$,

~~~math
     E_Q(v-k)\ll_{C,j}X,\qquad
       E_F(l-f)-E_F(N-f)\ll_{C,j} k+
                       \frac{E_Q(N-k)+k}{\ln(N/k)}=o(X).           \tag{10}
~~~

For the first assertion use $`E_Q(N-k)=jE_G(m-g)`$ by residue classes and subadditivity of shift excess. For the second use the circle potential in the [angular width argument (6)–(8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error). Smooth all folded roots by the same radius. At common density cap $N$ the nonnegative obstacle function of $F$ at $N-f$ is bounded by that of $Q$ at $N-k$. Indeed the source densities satisfy $`\mu_F\le\mu_Q`$, and wherever $`h_F>h_Q`$ the subtracted density for $F$ equals $N$, at least that for $Q$. Thus $`2|D|(h_F-h_Q)\le0`$ there. Pairing with the positive part proves the comparison by the positive Dirichlet form of $`|D|`$ (equivalently take the limit of the forms for $`I-P_t`$ divided by $t$ with the Poisson kernel). The positive part must be constant, and $`h_F`$ vanishes somewhere since $N>f$. Here $`h_F,h_Q`$ denote obstacle functions, distinct from the scalar $`h_l(y)`$.

The increase of the variational maximum for $F$ is at most $`(l-N)\int h_Q`$. By (6) in the angular argument this is $`O_C((E_Q(N-k)+k)/\ln(N/k))`$. The maximum differs from the shift excess by at most $f/2$ at either endpoint. Removing the smoothing proves (10) since $k=o(X)$ and $N/k\to\infty$.

For the remaining volume term put

~~~math
             U_v=\tfrac12\sum_{F(z)=0}
                      \ln^+\frac{\min(v,1/|\ln|z||)}k ,
~~~

using multiplicities and the infinite reciprocal at zero log radius. The denominator is $k$, the degree of the larger polynomial. We claim

~~~math
         U_v-O(k)\le\ln\mathop{\mathrm{vol}} Z_v^F
             \le U_v+O_{C,j}\big(k(1+\ln(1+X/k))\big).               \tag{11}
~~~

The lower bound follows from [projection volume (23)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#retaining-the-full-support-excess-at-every-later-width) since $f\le k$. For the upper one, use the [effective lengths (14)–(15)](../2026-12-19/the-joint-cost-of-power-readings-after-keeping-every-shorter-tail.md#effective-lengths-of-recurrence-subspaces) for **all** the roots of $Q$ at length $v$. For each such root let $`T_i\ge1`$ be its effective length and $`L_i=\min(v,1/|\ln|z_i||)`$. By construction $`\ln T_i\ge\ln^+(L_i/k)`$ and

~~~math
      \sum_i(\ln T_i-\ln^+(L_i/k))
                          \ll_{C,j} k(1+\ln(1+X/k)).
~~~

Here $`\ln M(Q)=h_m(\beta)\le s`$ and (10) applies. The same upper bound holds for any sublist since every difference is nonnegative. Also $`\sum_i\ln T_i\ll_{C,j}X`$ by the radial estimate (7) in the same proof.

Keep just the modes for $F$, retaining the effective lengths assigned for $Q$. At each cutoff their span is a subspace of the original span, so (15) there still bounds the one-norm by $O(\sqrt{kT})$ times the two-norm. Group the retained modes by $`a=\lceil\log_2 T_i\rceil`$ with counts $`b_a`$. Project the cube onto the successive orthogonal differences of the nested spans. Each projection fits in a ball of radius $O(\sqrt{k2^a})$ by that one-norm bound. Multiplying their volumes gives

~~~math
       \ln\mathop{\mathrm{vol}} Z_v^F
           \le O(k)+\tfrac12\sum_{a:b_a>0} b_a\ln(k/b_a)
                        +\tfrac12\sum_{i\ {\rm retained}}\ln T_i .
~~~

Add a separate bin of size $k-f$ with label zero. Comparing the resulting probability vector with weights proportional to $e^{-\eta a}$, using $\eta=k/(k+X)$ and $`\sum a b_a\ll_{C,j} X`$, bounds the entropy sum by $`O_{C,j}(k(1+\ln(1+X/k)))`$. This proves (11). Its error is $o(X)$, and $`0\le U_l-U_N\le(f/2)\ln C`$. Substitution into (9) gives the upper side of (1).
