# The recurrences controlling all digit counts and coverage at one prime

## Two quantities from the same finite list

Let $p$ be an $n$-bit prime and $x$ a residue of multiplicative order at least $n$. Set

~~~math
 A_v=\sum_{i=0}^{v-1}\{0,x^i\},\quad A=A_n,\quad S=\ln|A|,\quad
 s=S/n,\quad \ell=\ln(1/s),\quad Z=2S-\ln|A_{2n}|.
~~~

Assume $s$ sufficiently small. All constants below are absolute. The set $jA$ is the sum of $j$ copies, equivalently the readings with digits $0,\ldots,j$. Put $P=\ln p$ and

~~~math
             b=\min\{j\ge1:jA=\mathbb F_p\}.
~~~

In the lattice $`\Lambda_v`$ of relations $f(x)=0\bmod p$ on $v$ coefficient sites, take at $v=n$ the greatest-rank minimizer $M$ of log covolume plus $u=\ln\sqrt2$ times codimension. Write $k$ for its codimension and $G$ for the primitive gcd of its rows with positive leading coefficient. Use the [ordinary estimates](the-weighted-cost-of-two-modular-readings.md#an-arbitrary-multiplier-and-an-arbitrary-dilate)

~~~math
   G(x)=0\bmod p,\quad G\text{ monic},\quad G(0)=\pm1,\quad
   \deg G\le k,\quad k\ell\ll X=S-n\ln M(G)\ll Z\le S,
~~~

where $M(G)$ denotes Mahler measure.

Form the finite list of all monic $F\mid G$ vanishing at $x$ modulo $p$. Call these divisors marked. Put $`d_F=\deg F`$, and let $`Z_F(n)`$ be the sum of absolute maximal minors of the matrix of remainders of $1,T,\ldots,T^{n-1}$ modulo $F$ in the power basis. Set

~~~math
   Q=\max_{F\ {\rm marked}}\left(\frac p{Z_F(n)}\right)^{1/d_F}.
~~~

**Theorem.** Uniformly for all integers $j\ge1$,

~~~math
 \boxed{\displaystyle
  \ln |jA|=
       \min\{P,\ \min_{F\ {\rm marked}}(\ln Z_F(n)+d_F\ln j)\}
                               +O(k+s^{1/48}X).}                       \tag{1}
~~~

The error is $O(Z/\ell)$. For full coverage one has

~~~math
 \boxed{\displaystyle
       Q\le\mu_{\rm KL}\le \sqrt{\mathrm e}\,e^{O(s)}Q,\qquad
       Q-1\le b\ll Q\ln(2k).}                                         \tag{2}
~~~

Here $`\mu_{\rm KL}`$ is the maximum volume obstruction to covering by the unit cube modulo $`\Lambda_n`$, over **all** nonzero rational quotients, defined below. In particular $Q\ge\exp(c n/k)$ for some absolute $c>0$. Near full coverage an additive error in (1) need not be small compared with the degree controlling the last segment. We prove (2) by a comparison whose error scales with that degree.

## Weighted cost on the modular kernel

Use the [weighted determinant and exact submodularity (2)–(5)](a-submodular-formula-for-all-alphabets.md#a-weighted-determinant). Explicitly, for basis rows $R$ in $v$ sites and $`r=v-\mathrm{rank}\,R`$ set

~~~math
 \begin{aligned}
 \mathcal H_v(R)&=\tfrac12\inf_{0\lt w_i\le1}
  \left[\ln\det(R\,\mathrm{diag}(w_i)R^{\mathsf T})
                           +\sum_i(w_i-\ln w_i)\right],
 \\ D_a(R;v)&=\mathcal H_v(R)+ar,\qquad
 C_a(v)=\min_{R\subseteq\Lambda_v}D_a(R;v)\qquad(a\ge u).
 \end{aligned}
~~~

Take the empty determinant to be one. When $\det R$ has a lattice as argument it denotes covolume in its span. Write $\mathcal Z(R)$ for the absolute maximal minor sum of the basis rows. We use the precise comparison

~~~math
       \ln\mathcal Z(R)\le\mathcal H_v(R)
                     \le\ln\mathcal Z(R)+r/2 .                        \tag{3}
~~~

Indeed by the [Lewis normalization](one-metric-for-all-alphabets-and-all-images.md#the-common-metric) of the projected unit cube off $R$, in the minimizing metric of the weighted determinant its normalized image is

~~~math
     K'=\sum_i w_i[-1/2,1/2]u_i,\qquad
     \|u_i\|=1,\qquad \sum_i w_i u_i u_i^{\mathsf T}=I_r .
~~~

Omit zero columns. If $E$ is orthogonal projection in orthonormal coordinates, $`B=E\,\mathrm{diag}(1/w_i)E^{\mathsf T}`$ and the normalizing map is $B^{-1/2}$. Thus $`\mathcal H_v(R)=\ln\det R+\tfrac12\ln\det B+r/2`$ by the weighted formula, whereas $\ln\mathcal Z(R)$ has $\ln\mathrm{vol}(K')$ in place of $r/2$ by complementary minors. With $`U_I`$ the matrix of columns $`u_i`$ on $I$ and $`w_I=\prod_{i\in I}w_i`$,

~~~math
  1=\sum_{|I|=r}w_I\det(U_I)^2
       \le\mathrm{vol}(K')=\sum_{|I|=r}w_I|\det U_I|
       \le\sqrt{\sum_{|I|=r}w_I}\le\sqrt{r^r/r!}\le e^{r/2}.
~~~

We used Hadamard, Cauchy–Schwarz and $`\sum_iw_i=r`$. At $r=0$ (3) is exact.

Every zero padding site costs $a+1/2$. Apply submodularity to the two translates of an optimizer at width $v$ in $v+1$ sites. The intersection fits on $v-1$ sites and the padding cancels. Thus $`C_a(v)`$ is concave in $v$, starting at zero, and nondecreasing since it is nonnegative at every width. Also $`C_a(v)\le P`$ by the full relation lattice for $v\ge1$.

At a given width any greatest-rank optimizer contains each fitting translate of any shorter ordinary optimizer at price $\lambda\le u$. In fact adjoining such a translate $L$ to a trial of rank gain $g$ reduces its cost by at least $(a-\lambda)g$. Ordinary determinant submodularity bounds the increase in log covolume by $\ln\det L-\ln\det(L\cap R)\le\lambda g$, and the correction $\mathcal H-\ln\det$ is nonincreasing under inclusion. This also gives containment for **any** optimizer when $a>\lambda$, by saturation in the kernel.

In particular we can restrict to $M\subseteq R$ at width $n$. The [common metric formula (1)](one-metric-for-all-alphabets-and-all-images.md#a-minimum-of-affine-functions) applied to the scalar remainder problem modulo $G$ and its image modulo $p$ gives

~~~math
           \ln |jA|=C_{u+\ln j}(n)+O(k+s^{1/48}X).                   \tag{4}
~~~

Indeed the ordinary optimizer in the remainder problem is still $M$, and its excess is $O(X)$ by the [scalar comparison](the-weighted-cost-of-two-modular-readings.md#applying-the-formula-for-all-images). On all the restricted trials (3) and the extra price $u$ together cost $O(k)$.

## A comparison with an error per degree

Write $`\mathcal T_F(v)`$ for the lattice of fitting multiples on $v$ sites. For a marked divisor its maximal minor sum is $`Z_F(v)`$ by complementary minors, since the remainder matrix has an identity minor and the perpendicular lattice is primitive. Put

~~~math
  B(a)=\min\{P,\ \min_{F\ {\rm marked}}
              (\mathcal H_n(\mathcal T_F(n))+a d_F)\}.
~~~

We prove for some absolute $`C_0`$ and $`\delta=C_0s`$ that

~~~math
      \boxed{\displaystyle B(a-\delta)\le C_a(n)\le B(a)
                       \qquad(a\ge u+2\delta).}                       \tag{5}
~~~

The upper bound is by testing the indicated lattices. If the full lattice minimizes, the lower bound also follows. The argument below works for any optimizer of positive codimension, including a tie at full cost.

## Moving backwards from the original width

Fix a price as in (5) and a positive-codimension optimizer $R$ at $n$. For $h\ge0$ put

~~~math
  R_h=\{f\in\mathbb Z[T]:\deg f\lt n-h,\ T^j f\in R\ (0\le j\le h)\},
           \qquad r_h=n-h-\mathrm{rank}\,R_h .
~~~

In particular $`R_0=R`$. Then

~~~math
            D_a(R_h;n-h)\le D_a(R_{h-1};n-h+1)\le C_a(n)
                         \qquad(1\le h\lt n).                            \tag{6}
~~~

Indeed in width $n+1$ intersect $`R_{h-1}`$ with $TR$. The intersection is $`TR_h`$, and the sum costs at least $`C_a(n+1)\ge C_a(n)`$. The inputs have $h$ and one padded sites and the intersection has $h+1$, proving (6) by submodularity. This direction of the shift comparison works even at $`C_a(n)=P`$.

Let $i=\lfloor n/2\rfloor$ and let $L$ be a greatest-rank weighted optimizer at $u$ on $i+1$ sites. It is nonzero since $`C_u(i+1)\le C_u(n)=O(S)`$ by (4). Both endpoints are active by uniqueness and translation. Every fitting translate of $L$ lies in $R$ by weighted submodularity at the two prices. In detail use the intersection as a trial at $u$ in the shorter block, the sum at $a$ in the longer one, and cancel padding. A positive rank gain would strictly improve $R$ since $a>u$, and a rank-preserving proper enlargement would lower the covolume. Consequently $`R_h`$ contains every fitting translate of $L$ in its width.

While $n-h\ge i+1$, each $`R_h`$ has active endpoints. Its codimension is at most $`C_a(n)/a\le C_u(n)/a+k=O(S)`$ by (6) and the trial at $u$ containing $M$. Also $`R_{h+1}+TR_{h+1}\subseteq R_h`$ gives $`r_{h+1}\ge r_h`$ while $`R_{h+1}\ne0`$. Hence a first equality $`r_{h+1}=r_h=d`$ occurs with $h\le d-1$, $d=O(S)$ and $n-h-1\ge i+1$.

At this equality $`R_h`$ spans all multiples of a single primitive polynomial $F$ of degree $d$ on $m=n-h$ sites. Indeed the rational span $V$ of $`R_{h+1}`$ has $\dim(V+TV)=\dim V+1$ and $V+TV$ spans $`R_h`$. A space with this equality is spanned by consecutive shifts of one polynomial. Induct on dimension using $U=V\cap T^{-1}V$, for which $\dim U=\dim V-1$ and $U+TU=V$ when $\dim V>1$. Active endpoints give the stated degree and a nonzero constant term.

The lattice $R$ is primitive in the ambient integer group. It is saturated in the kernel by optimality and any remaining index would be $p$, impossible since $`\ln\det R\le P-ar_0<P`$. Taking the indicated inverse images and intersections preserves primitivity. Thus $`R_h=\mathcal T_F(m)`$ by Gauss's lemma and $F(x)=0\bmod p$. We have not yet shown $F\mid G$.

## Returning to the original divisor list

For $v\ge m$ extend $`\mathcal T_F(v)`$ by one site. Add a translate of $L$ ending at the new site. Its rows are multiples of $F$ by containment in $`R_h`$ at the shorter width. The rank gain is one and the sum saturates to $`\mathcal T_F(v+1)`$. The intersection fits on $i$ sites of overlap. Submodularity at price $u$ gives

~~~math
   \mathcal H_{v+1}(\mathcal T_F(v+1))-\mathcal H_v(\mathcal T_F(v))
                     \le C_u(i+1)-C_u(i)\le C_u(n)/i=O(s).            \tag{7}
~~~

The padding cancels and the two multiple lattices have the same codimension. The last inequality uses concavity. This prevents the cost of returning to width $n$ from depending on the much larger price $a$.

Extend to $N=n+d$, at most $2d$ steps. Then add $M,TM,\ldots,T^{d-1}M$ in that width. The resulting lattice $J$ spans the fitting multiples of $F'=\gcd(F,G)$ over the rationals, with monic normalization. Indeed modulo $F$ the indicated translates span the ideal generated by the rows of $M$, since every residue is represented in degree below $d$. In particular $F'$ is integral since $G$ is monic integral. Put $d'=\deg F'$. The total rank gain after the extension is $d-d'$, so by the ordinary optimizer test and (6)–(7), for an absolute $`C_1`$,

~~~math
             D_a(J;N)\le C_a(n)+ C_1 s d-(a-u)(d-d').                \tag{8}
~~~

Here $`J\subseteq\Lambda_N`$. If $F'$ did not vanish at $x$, the index in the full multiple lattice would be at least $p$ by evaluation. Then $`P+a d'\le D_a(J;N)`$, impossible for $`a-u>C_1 s`$ by (8).

Saturate now to $`\mathcal T_{F'}(N)`$ and shorten to width $n$. Neither operation increases the cost. For shortening, the new leading coefficient of each added top shift is one. With weight $w$ at the last site the squared weighted orthogonal distance from earlier rows is at least $w$, so the log determinant increment together with $w-\ln w$ in the formula for $2\mathcal H$ is nonnegative. Take infima. Since the shortened lattice is a trial at $n$, (8) gives

~~~math
  0\le\mathcal H_n(\mathcal T_{F'}(n))+a d'-C_a(n)
                      \le C_1s d-(a-u)(d-d').
~~~

For $`C_0\ge2C_1`$ this forces $d'\ge d/2$, so the right side is at most $\delta d'$. This proves (5).

The slopes of $B$ and $`C_a(n)`$ on $a\ge u$ are bounded by $k$. Thus (5) yields $`C_a(n)=B(a)+O(sk)`$ even on $[u,u+2\delta]$ by comparison at the upper endpoint. Now (3) and (4) prove (1).

## From a price to a covering obstruction

Let $K=[-1/2,1/2]^n$. For any full lattice $\Gamma$ and symmetric convex body $D$ centered at zero, define

~~~math
  \mu_{\rm KL}(\Gamma,D)=\sup_\pi
   \left(\frac{\det\pi\Gamma}{\mathrm{vol}_{r}(\pi D)}\right)^{1/r}
~~~

over projections onto positive dimensions $r$ with lattice image. It suffices to take orthogonal projections since an invertible change of quotient coordinates cancels. Write $`\mu_{\rm KL}=\mu_{\rm KL}(\Lambda_n,K)`$. For $`R=\Lambda_n\cap\ker\pi`$ the projected covolume is $p/\det R$ and projected volume is $\mathcal Z(R)/\det R$ for orthogonal $\pi$. Hence

~~~math
        \ln\mu_{\rm KL}=\sup_{\substack{R\subseteq\Lambda_n\\r>0}}
                              \frac{P-\ln\mathcal Z(R)}r ,
                \qquad r=n-\mathrm{rank}\,R.                         \tag{9}
~~~

We may include all sublattices since saturating in the kernel decreases the minor sum. Testing the fitting multiples gives $`Q\le\mu_{\rm KL}`$.

Let $`a_*`$ be the first price $a\ge u$ with $`C_a(n)=P`$. The cost is the minimum of finitely many affine functions, one per possible rank, including the constant $P$. In particular $`a_*`$ is finite and

~~~math
                 a_*\ge u+(P-C_u(n))/k\gg n/k.
~~~

For small $s$ this is above $u+2\delta$. Since $`C_a(n)<P`$ at prices tending up to $`a_*`$, (5) supplies a marked divisor at each such price with $`\ln Z_F(n)+(a-\delta)d_F<P`$. Consequently

~~~math
        \ln Q\le \ln\mu_{\rm KL}\le a_*+1/2
                       \le \ln Q+\delta+1/2 .                         \tag{10}
~~~

The middle inequality follows from (9), (3) and the defining optimality at $`a_*`$. This proves the first statement of (2) and the lower bound on $Q$.

## Covering all residues

For completeness we give the argument for the logarithm in (2). Write $\mu(\Gamma,D)$ for the smallest $t$ with $\Gamma+tD$ covering the ambient space. Projection and volume give $`\mu\ge\mu_{\rm KL}`$. For a full-dimensional centered zonotope $D$ of dimension $l$ and full lattice $\Gamma$ we will use

~~~math
               \mu(\Gamma,D)\ll\mu_{\rm KL}(\Gamma,D)\ln(2l).          \tag{11}
~~~

Here is a proof using the [central section estimate (5)](one-metric-for-all-alphabets-and-all-images.md#the-lattice-minimum-in-this-metric), from [Letwin, Reis and Rothvoss, Lemma 4.3](https://hexagonmath.org/pdf/2612.01564v1#page=13). Put $D$ in Lewis coordinates as for (3), applying the same change to the lattice. The argument applies to any generating list for the zonotope. Then $D$ is contained in the Euclidean ball of radius $\sqrt l/2$ by Cauchy–Schwarz. Every projection has volume at most $e^{C l}$ for an absolute $C$, by the ball volume formula in the projected dimension.

Set $`q=\mu_{\rm KL}(\Gamma,D)`$ and minimize

~~~math
                \ln\det L+(l-\mathrm{rank}\,L)t,\qquad
                t=\ln q+2C+1,\qquad L\subseteq\Gamma.
~~~

The optimizer is primitive. Project off its span by $\pi$, with target dimension $r$. If $r>0$, comparison with $\Gamma$ gives

~~~math
          rt\le\ln\det\pi\Gamma
                         \le r\ln q+\ln\mathrm{vol}_r(\pi D)
                         \le r\ln q+C l,
~~~

so $r\le l/2$. Comparison with sublattices of $L$ gives $`\det U\ge e^{-t\,\mathrm{rank}\,U}`$ for every sublattice $U$ of the dual of $L$ in its span. Indeed for primitive $U$ project $L$ onto the span of $U$, obtaining its dual there, and test the kernel. Thus the central section estimate covers the span of $L$ with $L$ and an $O(q)$ dilation of $D$ intersected with that span. Recurse in the quotient if nonzero. Its body is another zonotope and its volume obstruction is at most $q$ by composition. A quotient representative lifts in the same dilation of $D$, leaving a correction in the span of $L$. The dilations therefore add, proving (11) by halving dimension.

For our cube first project off $M$. This is a $k$-dimensional quotient and (11) costs $`O(\mu_{\rm KL}\ln(2k))`$ there. In the span of $M$ the same dual determinant test at $u$ gives a covering by $M$ and an $O(1)$ dilation of the central section, since the cube is already in Lewis coordinates. Thus $`\mu(\Lambda_n,K)\ll Q\ln(2k)`$.

Finally

~~~math
                    b\le\mu(\Lambda_n,K)\le b+1 .
~~~

For the first inequality translate the covering cube to $[0,\mu]^n$ and apply it to integral points. All representatives so obtained are integral. Conversely if the digits through $b$ cover, round a real vector down in every coordinate and add back the fractional parts after representing its integral part modulo $`\Lambda_n`$. This gives the second inequality and finishes (2).

The [recurrence projection argument](full-coverage-at-the-scale-of-a-recurrence-projection.md#bounds-at-the-original-bit-length) further improves the logarithmic factor in (2). The argument here locates the obstruction to full coverage in a finite family attached to the original binary count. It leaves open whether the initial count itself always satisfies $S\gg n$.
