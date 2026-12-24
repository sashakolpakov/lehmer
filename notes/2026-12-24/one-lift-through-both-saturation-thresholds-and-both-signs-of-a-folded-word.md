# One lift through both saturation thresholds and both signs of a folded word

## Ordinary sums and the same digits read in reverse

Let $p$ be an $n$-bit prime and let $x$ have order at least $n$ modulo $p$. Use natural logarithms, and let $qB$ denote a sum of $q$ copies of a set. Define

~~~math
 \begin{aligned}
   A_t(z)&=\sum_{i=0}^{t-1}\{0,z^i\},\qquad A_t=A_t(x),
   \\ J_t&=\sum_{i=0}^{t-1}\{(0,0),(x^i,x^{-i})\}\subseteq\mathbb F_p^2,
   \\ B_v^\sigma&=\sum_{j=1}^{v}\{0,x^j+\sigma x^{1-j}\},
                              \qquad \sigma\in\{1,-1\}.
 \end{aligned}
~~~

The two coordinates of $`qJ_t`$ read the same digits in opposite orders up to scaling. The sets $`qB_v^\sigma`$ use one digit for each pair reflected around $1/2$.

Take $n/2\le m\le n$ and put

~~~math
   P=\ln p,\quad S=\ln |A_m|,\quad s=S/m,\quad L=\ln(1/s),
          \qquad Z=2S-\ln |A_{2m}| .
~~~

**Theorem.** Suppose $s$ is sufficiently small. There is one reciprocal nontorsion algebraic unit $\alpha$ reducing to $x$ such that, simultaneously for all integers $q\ge1$, with $`U_q=\ln|qA_m(\alpha)|`$,

~~~math
 \boxed{\begin{aligned}
      \ln|qA_m| &= \min(P,U_q)+O(Z/L),
      \\ \ln|qJ_m| &= \min(2P,U_q)+O(Z/L).
 \end{aligned}}                                                       \tag{1}
~~~

The largest fibers of either reduction on the **distinct** elements of $`qA_m(\alpha)`$ have log sizes $`(U_q-P)_++O(Z/L)`$ and $`(U_q-2P)_++O(Z/L)`$, respectively. Here $`r_+=\max(0,r)`$. The second reduction sends a polynomial value at $\alpha$ to its readings at both $x$ and $x^{-1}$.

For $m=2v$ we also have, for both signs and all $q$,

~~~math
 \boxed{\begin{aligned}
       \ln|qB_v^\sigma|&=\min(P,U_q/2)+O(S/L),
       \\ \ln|qA_{2v}|&=\min(P,2\ln|qB_v^\sigma|)+O(S/L).
 \end{aligned}}                                                       \tag{2}
~~~

In particular one can read the ordinary count to leading order from either sign at every alphabet, even across the range where the ordinary reading has saturated and the two-coordinate reading is still growing. These are counts of distinct sums. A separate [coverage estimate](#covering-every-residue) treats the first alphabet filling the entire group.

The [scalar divisor formula](../2026-12-23/the-recurrences-controlling-all-digit-counts-and-coverage-at-one-prime.md#two-quantities-from-the-same-finite-list) counts ordinary readings for every alphabet. The [binary folding formula](../2026-12-23/reversal-products-and-folded-binary-sums-at-every-prime.md#two-counts-from-the-same-word) includes other reflection centers and a finer binary error. Here we keep the two prime reductions together and use a single irreducible factor through both thresholds.

## The two kernels at every price

For $e=1,2$ let $`\Lambda_t^{(e)}`$ be the lattice of coefficient vectors on $t$ sites annihilated by evaluation at $x$ for $e=1$, and by evaluation at both $x,x^{-1}$ for $e=2$. For a lattice $R$ on $t$ sites with basis rows also denoted by $R$, write

~~~math
 \begin{aligned}
  r_t(R)&=t-\mathop{\mathrm{rank}}R,\qquad u=\ln\sqrt2,
  \\ \mathcal H_t(R)&=\tfrac12\inf_{0\lt w_i\le1}
       \left(\ln\det(R\mathop{\mathrm{diag}}(w_i)R^{\mathsf T})
                              +\sum_i(w_i-\ln w_i)\right),
  \\ D_a(R;t)&=\mathcal H_t(R)+a r_t(R),\qquad
  C_a^{(e)}(t)=\min_{R\subseteq\Lambda_t^{(e)}}D_a(R;t)
                                    \quad(a\ge u).
 \end{aligned}
~~~

The empty determinant is one. Use a greatest-rank minimizer in every tie. We recall why the same estimates hold for both kernels.

Take $M$ the greatest-rank minimizer of $`\ln\det M+u r_m(M)`$ in $`\Lambda_m^{(1)}`$ with Euclidean covolume. Let $`k=r_m(M)`$ and $G$ be the primitive polynomial gcd of its rows with positive leading coefficient. The [original width estimates (1), (5)](../2026-12-23/a-common-lift-through-the-saturation-width-from-two-ordinary-strides.md#choosing-the-recurrence-and-bounding-its-degree) apply since $p>2^{m-1}$ and the order is at least $m$. In particular

~~~math
  G(x)=0,\qquad G\text{ monic},\qquad G(0)=\pm1,\qquad
       \deg G\le k,\qquad kL\ll X=S-m\ln M(G)\ll Z .
~~~

Here $M(G)$ is Mahler measure. Every irreducible factor of $G$ is reciprocal up to sign, by the small measure bound there and Smyth's theorem. An irreducible factor vanishing at $x$ is noncyclotomic. Call any monic divisor of $G$ vanishing at $x$ **marked**. Thus $M$ is contained in both modular kernels. It is active at the last coordinate, since otherwise shifting by one gives a different greatest-rank minimizer, contrary to uniqueness by determinant submodularity.

For $a=u+\ln q$ we have

~~~math
   \ln|qA_m|=C_a^{(1)}(m)+O(Z/L),\qquad
   \ln|qJ_m|=C_a^{(2)}(m)+O(Z/L).                                    \tag{3}
~~~

Indeed the [common metric argument](../2026-12-23/the-recurrences-controlling-all-digit-counts-and-coverage-at-one-prime.md#weighted-cost-on-the-modular-kernel) uses the recurrence $G$ with ordinary optimizer $M$ and excess $O(X)$. Both modular kernels contain the fitting multiples of $G$. Each greatest-rank weighted optimizer contains $M$ because adjoining $M$ cannot increase the ordinary cost at $u$, and the added correction $\mathcal H-\ln\det+(a-u)r$ is nonincreasing under inclusion. For the joint kernel the same adjoining argument works since every trial is in the scalar kernel and $M$ is itself in the joint kernel. Apply the [metric formula (1)](../2026-12-23/one-metric-for-all-alphabets-and-all-images.md#a-minimum-of-affine-functions). All remaining codimensions are at most $k$, so the total error is $O(k+s^{1/48}X)=O(Z/L)$. The same argument gives (3) for the reading at any marked irreducible factor, replacing the kernel by its fitting multiples. In particular increasing $q$ by any bounded factor changes each of these logs by $O(Z/L)$.

For fixed $e,a$ abbreviate the minimum by $C(t)$, with $C(0)=0$. [Weighted submodularity (5)](../2026-12-23/a-submodular-formula-for-all-alphabets.md#exact-submodularity-and-shift-inclusion) implies that $C(t)$ is concave in $t$. Take the sum and intersection of the two one-site translations of an optimizer in $t+1$ places. The sum is a trial at $t+1$ and the intersection shortens to a trial at $t-1$. Padding costs $a+1/2$ per coordinate and cancels. Consequently

~~~math
                 C(m)-C(m-1)\le C(m)/m\le eP/m=O(1) .                \tag{4}
~~~

The full kernel has cost $eP$ at $m$, since $x\ne x^{-1}$ and the first two columns suffice. The width comparison in (4) is independent of the price.

### Extending to the full span of the gcd

Let $R$ be the greatest-rank optimizer at $m$ for either kernel, $`r=r_m(R)\le k`$, and $F$ the primitive gcd of its rows with positive leading coefficient. Thus $F\mid G$ by inclusion of $M$. Write $f=\deg F$ and let $`\mathcal T_F(t)`$ denote the fitting multiples of $F$ on $t$ sites. For some $0\le h\le r-f$, the lattice

~~~math
                       R_h=\sum_{i=0}^h T^iR
~~~

spans $`\mathcal T_F(m+h)`$ over $\mathbb Q$. Indeed divide the spans by $F$. Their gcd is one and the top degree is active. Each extra shift increases the dimension by at least two until the entire divided polynomial space is spanned. Growth by just one forces the space to consist of consecutive shifts of a single polynomial. To see this for a space $V$ use $`W=\{b\in V:Tb\in V\}`$ of dimension $\dim V-1$. When $\dim V>1$, $W+TW$ then equals $V$ and induction applies. Gcd one makes that polynomial constant.

Each extension increases $`D_a`$ by at most $C(m)-C(m-1)$. In the submodularity inequality for $`R_{j-1}`$ and $T^j R$ in width $m+j$ the intersection lies in the translated kernel on the $m-1$ overlapping sites. The padding costs for the two inputs and this intersection cancel. Apply (4) successively to obtain

~~~math
              D_a(R_h;m+h)\le C(m)+C_0(r-f)                          \tag{5}
~~~

for an absolute $`C_0`$. This uses the [shift extension argument](../2026-12-23/the-weighted-cost-of-two-modular-readings.md#applying-the-formula-for-all-images) at arbitrary price.

If $F$ is unmarked then neither $F(x)$ nor $F(x^{-1})$ vanishes. Evaluation on $`\mathcal T_F(m+h)`$ maps onto the full group in either problem, using $F,TF$ since $m-f\ge2$. Thus the index of $`R_h`$ in this lattice is at least $p^e$. For equal-rank inclusion the weighted determinant costs differ by the log index. If $F$ is marked the same index is at least one. Also $`\mathcal H_t(\mathcal T_F(t))`$ is nondecreasing up to a possible error $f/2$ between any two widths. Indeed the [absolute minor comparison (3)](../2026-12-23/the-recurrences-controlling-all-digit-counts-and-coverage-at-one-prime.md#weighted-cost-on-the-modular-kernel) gives

~~~math
    \ln Z_F(t)\le\mathcal H_t(\mathcal T_F(t))\le \ln Z_F(t)+f/2 ,
~~~

where $`Z_F(t)`$ is the volume in the power basis of the zonotope of the first $t$ powers modulo $F$, by complementary minors. This volume is nondecreasing and at least one. Use $`Z_1(t)=1`$.

We have thus shown

~~~math
 \begin{cases}
   eP+af\le C(m)+C_0(r-f),& F\text{ unmarked},
   \\ \ln Z_F(m)+af\le C(m)+C_0(r-f),& F\text{ marked}.
 \end{cases}                                                         \tag{6}
~~~

In the marked case every irreducible marked factor of $F$ gives a lift whose log support is at most $C(m)+O(Z/L)$. Indeed $`\mathcal T_F(m)`$ lies in the corresponding kernel, and its weighted trial cost has this bound. The same lift always maps onto the joint reading since its polynomial is reciprocal.

### One irreducible factor for all alphabets

Take $e=2$. As $q$ increases, the greatest-rank optimizers for $a=u+\ln q$ are nested under inclusion by submodularity with the two different prices. Their gcds therefore form a descending chain under divisibility. Eventually the full kernel is optimal because its cost is $2P$. Its gcd is one, using the rows $p$ and $(T-x)(T-x^{-1})$ with integral representatives. At $q=1$ the gcd is marked since otherwise (3) and (6) would give $2P\le 2S+O(Z/L)$, impossible for sufficiently small $s$.

Choose a marked irreducible factor of the last marked gcd, and take $\alpha$ to be one of its roots. For every earlier $q$ it divides the optimizer's gcd. In that range (6) and (3) give $`U_q\le\ln|qJ_m|+O(Z/L)`$. At all later $q$, (6) gives $`\ln|qJ_m|\ge 2P-O(Z/L)`$. The reverse bound by $`\min(2P,U_q)`$ always holds, proving the second line of (1).

For the scalar optimum, an unmarked gcd gives $`\ln|qA_m|\ge P-O(Z/L)`$. A marked gcd gives a lift, possibly different, on which the count dominates the joint count. Thus in either case

~~~math
            \ln|qA_m|\ge \min(P,\ln|qJ_m|)-O(Z/L) .
~~~

Projection gives the other direction. This proves the first line of (1) with the same $\alpha$.

For either reduction of $`D=qA_m(\alpha)`$, add every element of a largest fiber to one representative per output on $D$. All these sums are distinct and lie in $2D$. Since $`\ln|2D|=U_q+O(Z/L)`$ by (3) for that factor, the average and maximum log fiber sizes differ by $O(Z/L)$, where the average size means $`|D|`$ divided by the number of nonempty fibers.

## Folding at every multiplier

Here take any odd prime and any $x$ with $x^2\ne1$, without a rate or order assumption. For every $q,v\ge1$ put

~~~math
       D=\ln\frac{|3qJ_{v+1}|}{|qJ_v|},\qquad
                   E=\ln\frac{|2qJ_{2v}|}{|qJ_{2v}|}.
~~~

Then

~~~math
 \boxed{\begin{aligned}
       -3D&\le 2\ln|qB_v^\sigma|-\ln|qJ_{2v}|\le D+E,
       \\ |qB_v^\sigma|&\le |qA_{2v}|\le4|qB_v^\sigma|^4 .
 \end{aligned}}                                                       \tag{7}
~~~

Use the joint columns $(x^i,x^{-i})$ on sites $1-v,\ldots,v$. Translating the index interval only rescales the coordinates. Project by $`\pi_\sigma(a,b)=a+\sigma xb`$. On sites $1,\ldots,v$ the image is $`qB_v^\sigma`$. On the whole interval it is $`2qB_v^\sigma`$ up to translation. Both projections together are injective. Conversely, repeating each digit at its partner gives points $(a,x^{-1}a)$ with $`a\in qB_v^+`$. Complementing each partner digit to $q$ gives a translate of the points $(b,-x^{-1}b)$ with $`b\in qB_v^-`$. These lines are complementary. Consequently

~~~math
 |qJ_{2v}|\le|2qB_v^+|\,|2qB_v^-|,\qquad
 |qB_v^+|\,|qB_v^-|\le |2qJ_{2v}|.
~~~

Write $`b_j^\sigma=x^j+\sigma x^{1-j}`$. We have

~~~math
       (x-x^{-1})b_j^\sigma=b_{j+1}^{-\sigma}-b_{j-1}^{-\sigma},
                \qquad b_0^\sigma=\sigma b_1^\sigma .
~~~

Thus $`|qB_v^\sigma|\le |2qB_{v+1}^{-\sigma}|`$. Each coefficient on the right has range of length at most $2q$ after collecting terms, including the repeated first generator. Also $`|2qB_{v+1}^\sigma|\le e^D|qB_v^\sigma|`$. Indeed add a largest fiber of $`\pi_\sigma`$ on the joint set with sites $1,\ldots,v$ to one representative per projected value on twice the joint set with sites $1,\ldots,v+1$. The sums are distinct. This proves the first line of (7).

For the second line the repeated or complemented digits already give the lower bound. Since

~~~math
              b_j^\sigma-x^{-1}b_{j-1}^\sigma=(1-x^{-2})x^j ,
~~~

the count $`|qA_v|`$ is at most $`2|qB_v^\sigma|^2`$. Indeed the second term uses generators $`b_0^\sigma,\ldots,b_{v-1}^\sigma`$ and the doubled digit interval at the first generator is covered by two translates of $[0,q]$. Use $`|qA_{2v}|\le|qA_v|^2`$.

Return to the hypotheses of (2). The argument for (3) applies also at $v,v+1$, with error $O(S/L)$, since their binary rates are at most $2s$ and their prime and order lower bounds hold. By (4) at $v+1$ the increment of the joint minimum costs $O(P/v)=O(1)$ at every price. Increasing the alphabet by a fixed factor costs $O(S/L)$ by (3). Thus $D+E\ll S/L$. Equations (7) and (1) prove (2).

## Covering every residue

Keep $m=2v$ and the small-rate assumption. Let $`G_v`$ denote the primitive gcd of the ordinary scalar optimizer at width $v$ and price $u$. Use the finite list of its monic divisors $F$ vanishing at $x$. Write $f=\deg F$ and define

~~~math
                     Q_2=\max_F \left(\frac{p^2}{Z_F(m)}\right)^{1/f}.
~~~

Let $`b_J`$ be the first positive integer $q$ with $`qJ_m=\mathbb F_p^2`$, and $`b_\sigma`$ the first with $`qB_v^\sigma=\mathbb F_p`$. Then

~~~math
       Q_2-1\le b_J\ll Q_2\ln(2k),\qquad
                 Q_2\ll b_\sigma\le 2b_J .                            \tag{8}
~~~

All three quantities are finite. In particular there is a positive lower bound on $`\ln Q_2`$ of order $m/k$, up to an absolute factor. Indeed both shifts of the ordinary scalar optimizer at one width are contained in the next, by determinant submodularity. Thus $`G\mid G_v`$, and $`\ln Z_G(m)=O(S)`$ by the [zonotope bound (7)](../2026-12-23/a-common-lift-through-the-saturation-width-from-two-ordinary-strides.md#choosing-the-recurrence-and-bounding-its-degree).

We give the details needed to adapt the [one-coordinate coverage argument](../2026-12-23/the-recurrences-controlling-all-digit-counts-and-coverage-at-one-prime.md#moving-backwards-from-the-original-width). In particular the rank of the image of a polynomial evaluation on the two coordinates must be checked.

For the cube and the joint kernel let $`\mu_{\rm KL}`$ be the maximum projected volume obstruction to covering. The [projection identity (9)](../2026-12-23/the-recurrences-controlling-all-digit-counts-and-coverage-at-one-prime.md) here reads

~~~math
  \ln\mu_{\rm KL}
      =\sup_{\substack{R\subseteq\Lambda_m^{(2)}\\ r_m(R)>0}}
                  \frac{2P-\ln\mathcal Z(R)}{r_m(R)} ,
~~~

where $\mathcal Z(R)$ is the sum of absolute maximal minors. The index in the ambient integer lattice is $p^2$. Testing $`\mathcal T_F(m)`$ gives $`Q_2\le\mu_{\rm KL}`$, since every marked $F$ on this list also vanishes at $x^{-1}$. Let $`a_*`$ be the first $a\ge u$ with $`C_a^{(2)}(m)=2P`$. This price exists by the full-rank trial and satisfies $`a_*>u`$ by (3). The absolute minor comparison gives $`\ln\mu_{\rm KL}\le a_*+1/2`$.

We prove $`a_*\le\ln Q_2+O(1)`$. For $`u<a<a_*`$ take the joint optimizer $R$ at $m$. Its codimension is positive. Put

~~~math
   V_j=\{g:\deg g\lt m-j,\quad T^i g\in R\ (0\le i\le j)\},
                  \qquad r_j=m-j-\mathop{\mathrm{rank}}V_j .
~~~

These are lattices of integral polynomials. We have

~~~math
          D_a(V_j;m-j)\le D_a(R;m)=C_a^{(2)}(m)<2P.                   \tag{9}
~~~

Indeed in width $m+1$ intersect $`V_{j-1}`$ with $TR$. Their intersection is $`TV_j`$ and the sum costs at least $`C_a^{(2)}(m+1)\ge C_a^{(2)}(m)`$. The last inequality follows from concavity and nonnegativity at every width. Submodularity and cancellation of padding prove (9) by induction.

Every fitting translate of the ordinary scalar optimizer at $v$ lies in $R$. This optimizer lies in the joint kernel at $v$ by the same marked-factor argument as before. Intersect its translate with $R$ and use the ordinary scalar minimum at $v$ on the intersection. Adjoining the translate cannot increase the scalar Euclidean objective at $u$, and the correction to price $a$ and weighted cost is nonincreasing. Greatest rank proves the assertion. Thus $`V_j`$ contains the optimizer at $v$ whenever $m-j\ge v$.

In this range $`r_j\ll S`$, since $`a r_j\le C_a^{(2)}(m)\le C_u^{(2)}(m)+ak`$ by (9) and inclusion of $M$ at price $u$. The inclusions $`V_{j+1}+TV_{j+1}\subseteq V_j`$ imply $`r_{j+1}\ge r_j`$ while $`V_{j+1}`$ is nonzero. There is a first equality $`r_{j+1}=r_j=f`$, with $`j<f`$ and $m-j-1\ge v$ since $S=o(m)$ as the rate tends to zero. The consecutive-shift argument in (5) now shows that $`V_j`$ spans $`\mathcal T_F(m-j)`$ for a primitive polynomial $F$ of degree $f$. Both endpoints are active because all fitting translates of the scalar optimizer at $v$ lie in $`V_j`$. In particular $F$ divides $`G_v`$ and can be taken monic. If $F$ were unmarked, its evaluations at both $x,x^{-1}$ would be nonzero. The index of $`V_j`$ in its saturation would be at least $p^2$ by testing $F,TF$, contradicting (9). This excludes an intermediate index contribution of just $p$.

By (9),

~~~math
            \mathcal H_{m-j}(\mathcal T_F(m-j))+af<2P .
~~~

For $t\ge f$, $`\mathcal H_t(\mathcal T_F(t))`$ is nonnegative and concave in $t$. This follows by submodularity on the two translated multiple lattices, whose sum is the full multiple lattice one site later and intersection is the one site shorter lattice after removing padding. Its increments after $m-j$ are at most $2P/(m-j-f)=O(1)$ since $f\ll S$. Consequently $`\ln Z_F(m)+af\le 2P+O(f)`$, proving $`a\le\ln Q_2+O(1)`$ and the claim on taking the limit.

The [zonotope covering estimate (11) and projection off the ordinary optimizer](../2026-12-23/the-recurrences-controlling-all-digit-counts-and-coverage-at-one-prime.md#covering-all-residues) give $`b_J\le\mu\ll\mu_{\rm KL}\ln(2k)`$ for the joint cube covering radius $\mu$, and $`\mu_{\rm KL}\le\mu\le b_J+1`$. The dimension reduction applies unchanged since $M$ is inside the joint kernel and minimizes the ordinary Euclidean objective there as well. This proves the joint bounds.

Projection of the full joint set gives $`b_\sigma\le2b_J`$. Conversely, if $`qB_v^\sigma`$ covers, the difference recurrence in (7) gives coverage by $`2qB_{v+1}^{-\sigma}`$. The complementary lines used there then give full coverage by $`3qJ_{m+2}`$. For a maximizing $F$ in $`Q_2`$ we have $`\ln Z_F(m)\le2P`$, hence $`\ln Z_F(m+2)\le\ln Z_F(m)+O(f)`$ by the same concavity and absolute minor comparison. Its projected volume obstruction at the longer width gives

~~~math
            3q+1\ge(p^2/Z_F(m+2))^{1/f}\gg Q_2 .
~~~

This proves (8).

## Longer words and the individual reduction fibers

Under the [ordinary comparison hypotheses (1)](the-affine-minimum-at-logarithmic-precision.md#the-uniform-estimate) and with the lift and notation $X,s,R,d$ of that result, there is a further conclusion for all integers $v\ge C X/s$ and $q\ge1$, with no upper limit on the width. In this section use that lift for $\alpha$ and write

~~~math
  W=\ln|A_{2v}(\alpha)|+d\ln q,\qquad
  D_\sigma=\sum_{j=1}^{v}\{0,\ldots,q\}
                        (\alpha^j+\sigma\alpha^{1-j}).
~~~

Then

~~~math
 \boxed{\begin{aligned}
       \ln|D_\sigma| &= W/2+O(R),
       \\ \ln|qB_v^\sigma|&=\min(P,W/2)+O(R),
       \\ \ln\max_b|\{a\in D_\sigma:a\bmod x=b\}|
                           &=(W/2-P)_++O(R).
 \end{aligned}}                                                       \tag{10}
~~~

Here reduction means sending $\alpha$ to $x$. In particular the loss in log count on either sign at the prime is the full log cost of the largest fiber up to $O(R)$.

Indeed the joint map is reduction modulo the intersection of the two distinct prime ideals for $x,x^{-1}$, of index $p^2$. Apply the [all-ideal theorem (1)](one-saturation-threshold-for-every-ideal-and-every-alphabet.md#counting-every-residue-including-the-largest-fiber). It gives $`\ln|qJ_{2v}|=\min(2P,W)+O(R)`$ with maximum log fiber $`(W-2P)_++O(R)`$, and the two increments $D,E$ of (7) are $O(R)$ since an additional binary position costs at most $\ln 2$ and $d\le R$. This proves the middle line. Over the number field the same proof of (7) applies with $\alpha$ in place of $x$, where the joint map on ordinary readings is injective by reciprocity. The unreduced counts in the all-ideal theorem give the first line.

Take a largest reduction fiber for each sign. Their pairwise sums are distinct, since the two sets lie in opposite eigenspaces of the rational involution $`a\mapsto\alpha\,\iota(a)`$, where $\iota(\alpha)=\alpha^{-1}$. Each sign fixes both prime readings on its fiber. Thus all these sums lie in one joint reduction fiber of a translate of a rescaling of $`2qA_{2v}(\alpha)`$, by repeating or complementing digits as above. Their product count has logarithm at most $`(W-2P)_++O(R)`$ by the joint fiber bound at $2q$. The first two lines of (10) give a lower bound $`(W/2-P)_+-O(R)`$ for each sign by averaging. Subtraction proves the final line.

These comparisons give a common threshold for both signs. A uniform positive lower bound for the original binary rate remains open.
