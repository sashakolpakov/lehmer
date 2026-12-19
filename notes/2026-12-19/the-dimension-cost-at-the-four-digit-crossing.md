# The dimension cost at the four-digit crossing

Keeping the cyclotomic factors from a short suffix gives a smaller error on one side of the four-digit profile. Each extra dimension contributes at most one threshold to the growth of the ordinary sumsets.

## The finite bounds

Assume failure of uniform exponential growth and take the [selected multipliers](all-short-strides-at-one-near-minimum-in-the-original-prime.md#the-finite-conclusion) at primes of bit length $n=2^j$. Let $B$ be the binary sums on the first $n$ powers of $y$, starting with one. Write

~~~math
 S=\ln |B|,\qquad Q=2S-\ln|B+y^n B|,\qquad \rho=S/n,\qquad T=\ln(1/\rho).
~~~

Let $d$ be the degree of the lifting unit $\beta$ with minimal polynomial $P$. Put

~~~math
 \Delta=d+Q\rho+\sqrt{dQ\rho T},\qquad \Xi=d+Q\rho/T .
~~~

Here $d\ll Q\rho^{1/3}/T$, $Q\ll d\ln n$, $Q\ll S/j$, $\ln M(P)\sim\rho$ and $d\ln n=o(S)$. Write $bB$ for repeated addition and $a\cdot B$ for scalar multiplication.

**Theorem 1.** There are $h_0\ll\Delta/T$ nonnegative real thresholds $\gamma_i$ of total sum $O(\Delta)$ such that for every integer $b\ge1$ with $d\ln(3+b)\le n/4$,

~~~math
  \boxed{\displaystyle
    \ln|bB|=S+d\ln b+\sum_{i=1}^{h_0}\min(\gamma_i,\ln b)+O(\Xi).}      \tag{1}
~~~

In particular $\ln(|B+B|/|B|)\asymp d$ whenever $Q/d=O(T/\rho)$ by the [binary insertion lower bound (3)](counting-solutions-by-the-successive-minima-of-the-integer-equations.md#reading-the-slope-in-the-same-prime-cycle).

For every integer $a\ge1$ with $d\ln(3+a)\le n/4$,

~~~math
 \boxed{\begin{aligned}
   \ln|B+a\cdot B|&\ge\min(2S,S+d\ln a)-O(\Xi),
   \\ \ln|B+a\cdot B|&=\ln|(a+1)B|+O(\Xi)
                               &&\text{if }a\le n/\Xi .
 \end{aligned}}                                                       \tag{2}
~~~

Within this same range, once $a\ge\exp(S/d)$ the log loss from the number of ordered pairs is $O(\Xi)$. At smaller $a$ the inclusion upper bound can differ from the lower bound by the sum of truncated thresholds. The error $\Xi$ is $O(d)$ if $\rho\ln n=O(T)$. The two-sided error $\Delta$ is $O(d)$ if $\rho T\ln n=O(1)$.

### Calibration and Abel average

Set

~~~math
 b_0=\min\{b\ge2:\ln|bB|\ge n/8\},\qquad
 d_0=\frac{n/8-S}{\ln b_0},\qquad m_0=\frac{S}{2d_0\ln2}.
~~~

Write $R_l=2S-\ln|B+2^l\cdot B|$. Then

~~~math
 \begin{aligned}
    R_l&\le S(1-l/(2m_0))_++O(\Xi)
                   &&(1\le l\le m_0/(4\rho)),
    \\ \frac{1-z}{S}\sum_{l\ge1}z^{l-1}R_l
          &\le 1-\frac{1-e^{-2t}}{2t}
                    +O_t(\Xi/S+e^{-t/(4\rho)})
                   &&(t>0,\ z=e^{-t/m_0}).
 \end{aligned}                                                        \tag{3}
~~~

Indeed (1) gives existence of $b_0$ by $\lceil\exp(n/(5d))\rceil$. Applied on both sides it gives $d\ln b_0=n/8-S+O(\Delta)$, hence $S|d_0/d-1|\ll\rho\Delta\ll\Xi$. The range in (3) lies inside that of (2). Replacing $d$ by $d_0$ in $`(S-dl\ln2)_+`$ costs $O(\Xi)$ through $3m_0$, after which both positive parts vanish. Integrate the line against $t e^{-tx}$ on $[0,2]$. The sum error is $O_t(1/m_0)=O_t(\Xi/S)$ and the tail uses $R_l\le S$. The first $l$ with $R_l\le S/2$ is at most $m_0+O(\Xi/d)$. This calibration permits the smaller error on the upper side of the [four-digit profile (11)](counting-solutions-by-the-successive-minima-of-the-integer-equations.md#the-abel-mean-and-a-sharp-cutoff-using-only-four-digits).

## Enlarging the test primes in the volume estimate

Use any $G$ in the [ordinary binary support theorem (3)](a-power-saving-for-ordinary-binary-words-on-rotated-polynomials.md#binary-support-and-the-volume-of-the-projection), with its notation

~~~math
 N=us,\quad g=Nd=\deg G,\quad h=\ln M(G),\quad X=NQ,\quad
 \Delta_G=g+Xh+\sqrt{gXhT},\qquad \Xi_G=g+Xh/T .
~~~

Thus $N=\rho^{-o(1)}$, $h=\rho^{1-o(1)}$, $h\gg\rho$ and $g\ll X\rho^{1/3}/T$. Using the parameters at the selected multiplier changes the scales by factors tending to one. Write $V_w(G)$ for the log volume in the power basis of the image of $[-1/2,1/2]^w$ under taking remainders. It equals $`D_w(G)+\ln\mathrm{vol}\,Z_w(G)`$ in that theorem. Let $S_b(G)$ be log support for remainders with digits zero through $b$ at width $n$.

**Theorem 2.** Uniformly for integers $b\ge1$,

~~~math
            S_b(G)=V_n(G)+g\ln b+O(\Delta_G).                          \tag{4}
~~~

There is a monic cyclotomic product $C$, possibly one, with $J=GC$, $k=\deg J$ satisfying

~~~math
  k-g\ll\Delta_G/T,\qquad k\ll\Xi_G,\qquad
  S_b(J)=V_n(J)+k\ln b+O(\Xi_G).                                      \tag{5}
~~~

The last comparison holds also at any width in $[n,n+3k]$ with that width on both sides. For $G=P$, $\Delta_G\asymp\Delta$ and $\Xi_G\asymp\Xi$.

### The determinant at a pair of equal codimensions

Use the [same short widths and minimizers](a-power-saving-for-ordinary-binary-words-on-rotated-polynomials.md#two-short-widths-with-small-dimension), with $W=2\lceil Q\rho^{-9/8}\rceil$ and threshold $\lambda=T^{-8}$. At any pair $t,t+1$ of equal minimizing codimensions with $W/T^3\le t\le W$, the minimizer at $t$ consists of the fitting shifts of $J=GC$ with $C$ cyclotomic, depending on $t$. Write $k=g+k_0=\deg J$ and $Y=E_C(t)$, where $E$ is excess at the indicated number of shifts. The trial and the exclusion of extra nontorsion roots there give

~~~math
     k\ll XT^8,\qquad D_t(J)+\lambda k\le D_t(G)+\lambda g,
     \qquad E_G(2n)\ll X .
~~~

For a small absolute $c>0$ use the primes $p'$ in $[R,4R]$ with

~~~math
            R=c\min\{T/h,\sqrt{TX/(gh)}\},\qquad r=\#\{p'\}\asymp R/T .
~~~

Indeed $\ln R\asymp T$ by the bounds on $h,g$. We claim

~~~math
         D_t(J)\ge D_t(G)+c_1Y-O(g+X/r+gRh)                           \tag{6}
~~~

for an absolute $c_1>0$. We retain the cost $gRh$ of pairs of distinct primes separately after averaging.

Let $G_{p'}$ denote the full powered root polynomial. The primes exceed the bounds $m,M$ on strides and rotation orders defining $G$. Since $4RmM^2\le\rho^{-4/3}\sqrt{T}$ eventually, [degree preservation (5)](all-short-strides-at-one-near-minimum-in-the-original-prime.md#removing-the-collisions) applies. The power maps are injective on the roots and distinct primes give coprime polynomials. Indeed equality after rotation forces equal absolute logarithmic heights and hence equal products of stride and prime. For equal products, raising to the least common multiple of the rotation orders removes the rotations, so the same embedding and rotation must occur.

Apply [interleaving (8)](../2026-12-18/interleaving-the-local-depths-at-a-powered-multiplier.md#distributing-the-excess-over-all-powered-polynomials) directly to $G$. Only the first powered layer is nonempty, giving

~~~math
         E_{G_{p'}}(t)\le E_G(2p't)+gp'h\ll X+gRh\ll X .
~~~

Use [width comparison (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) if $2p't>2n$, since $\ln(n/g)\gg T$. The last bound uses $Rh\le cT$. This allows $p'h$ to grow.

Suppose $k_0>0$. Set $l=t-k$, $b'=\lfloor l/r\rfloor$, $v=l-b'$. We have

~~~math
   \ln(t/k_0)\ge(9/8-o(1))T,\qquad
   \ln(b'/k_0)\gg\ln(t/k_0),\qquad X/t=o(h).
~~~

Indeed $\ln r\le T+o(T)$ and $X/t\ll NT^3\rho^{9/8}$. Thus $Y\gg k_0T$ by the disjoint block bound and $E_C(b')\gg Y$, $E_C(2p't)\ll Y$ by width comparison.

Use the [optimizing density and energy (6)–(8)](the-cyclotomic-excess-at-a-slow-binary-minimum.md#a-density-shared-by-all-the-prime-strides) for $G$ at $v$, writing $\nu$ for the density and $\nu_{p'}$ for its pushforward. Its potential error $\delta$ is $O(X/t)$. The powered potential and coprime resultant tests give

~~~math
 \begin{aligned}
    \mathcal E(\nu_{p'})&\ll X+gR\delta\ll X,
    \\ \mathcal B(\nu_{p'},\nu_{q'})&\ll gR(h+\delta)\ll gRh
                                             &&(p'\ne q'),
    \\ \mathcal E\left(r^{-1}\sum_{p'}\nu_{p'}\right)&\ll X/r+gRh .
 \end{aligned}
~~~

Consequently the [cyclotomic test (9)](the-cyclotomic-excess-at-a-slow-binary-minimum.md#testing-an-arbitrary-cyclotomic-part) yields

~~~math
 \mathcal B(\nu,\mu_C)\ge
          -O\left(\sqrt{Y(X/r+gRh)}+Rk_0(h+X/t)+gY/t\right).
~~~

Indeed if $m_a$ is the multiplicity of $\Phi_a$ in $C$, the correction $`C'_{p'}=\prod_a\Phi_a^{m_{p'a}}`$ has $`E_{C'_{p'}}(t)\ll Y/p'`$ by the interior layers. Its pairing costs $O(\sqrt{XY/R})$ by the individual pushforward bound. For the common term use the averaged energy above. Replacing the cyclotomic measures by optimizers costs $O(gY/t)$ and the quotient of $C(Z^{p'})C'_{p'}(Z^{p'})$ by $C(Z)$ costs $O(Rk_0(h+X/t))$ by its degree and the potential comparison.

Add the optimizer for $C$ at $b'$ to $\nu$. The [variational comparison (10)](the-cyclotomic-excess-at-a-slow-binary-minimum.md#comparing-the-two-determinants-at-the-same-width) gains at least $c_2Y$ before the interaction bound and errors $O(k+k_0(h+X/t)+X/r)$. Here restoring the width for $G$ costs $O((k_0+b')X/t)$ by concavity. The term $Rk_0(h+X/t)$ is at most $2cTk_0$ eventually, so it is absorbed by choosing $c$ small. The constants in $E_C(b')\gg Y$ are uniform for fixed $c\le1$ since $\ln r\le T+o(T)$. The square root costs an arbitrarily small multiple of $Y$ plus $O(X/r+gRh)$. This proves (6), immediate also for $C=1$.

By the choice of $R$, $X/r+gRh\ll Xh+\sqrt{gXhT}$. The trial gives $Y\ll\Delta_G$ and $k_0\ll\Delta_G/T$, so $k\ll\Xi_G$.

### Retaining the suffix polynomial

Choose the same pair at $w\in[W/2,W]$ and the smaller pair at a width of order $w/T$ as in [the binary suffix estimate (6)](a-power-saving-for-ordinary-binary-words-on-rotated-polynomials.md#the-largest-atom-on-a-binary-suffix). Fix $J$ from $w$. Both codimensions are $O(\Xi_G)$. Before replacing the determinant in that estimate, the negative log peak at width $w$ modulo $G$ is at least

~~~math
        \ln\det M_w-O(\Xi_G+W e^{-c_3 C_1T})=D_w(J)-O(\Xi_G)
~~~

for every independent bit law with probabilities in $[1/4,3/4]$. Take $C_1$ sufficiently large that the exponential error is at most $X\rho^2$. The estimate holds modulo $J$ too, by refinement.

The [prefix rounding proof](a-power-saving-for-ordinary-binary-words-on-rotated-polynomials.md#completing-the-word-with-ordinary-digits) uses columns from the shifts of $J$. Projecting off those same shifts, the suffix determinant cancels exactly. This gives (5) for binary digits at any of the stated widths. Projecting instead off the shifts of $G$ costs $O(\Delta_G)$ by (6) and gives the lower bound in (4). The cell upper bound and binary insertion at the first $k$ or $g$ sites in the respective power bases give both estimates for all $b$.

## A lattice retaining the extra dimensions

Take $G=P$ and fix $J$ from (5). Use

~~~math
    \Lambda=\mathbb Z[Z]/(J),\qquad
    K=\ker(\Lambda\longrightarrow\mathbb Z[Z]/(P)).
~~~

The rank of $K$ is $h_0=k-d$. The power basis identifies $\Lambda$ with $\mathbb Z^k$. At widths $n\le w\le n+3k$ use the [Lewis metric (6)](lifting-masks-at-the-actual-log-support.md#a-metric-for-the-entire-word) on $\Lambda$, with the induced metric on sublattices and orthogonal product metric on pairs. Put

~~~math
 D_w^*=-\ln\det_w\Lambda,\qquad
 F_w(L,b)=\max_{U\subseteq L}
       \left(\mathop{\mathrm{rank}}(U)\ln b-\ln\det_w U\right)
                     \qquad(b>0)
~~~

over all sublattices, including zero. Write $`D^*,F`$ at width $n$. The lengths of the $w$ power columns are the Lewis weights, at most one with sum $k$. The cube lies in the ball of radius $\sqrt k$ in this metric and has metric volume at least one by the zonotope estimate there. The ball volume is at most $e^{O(k)}$, so

~~~math
  D_w^*=V_w(J)+O(k),\qquad D_w^*-D^*=O(\Xi).                           \tag{7}
~~~

For the second estimate use (5) at both widths with $b=1$ and at most $3k$ extra bits. Both the identity and multiplication by $Z$ contract between consecutive widths. In particular

~~~math
                   0\le F_w(K,1)-F(K,1)\le D_w^*-D^* .                \tag{8}
~~~

Indeed the volume contraction on any subspace is bounded in log cost by the contraction on the full space. This follows by completing an orthonormal basis and projecting the added vectors off the image of the subspace.

Apply the [lattice image estimate (1)](linear-equations-on-several-binary-words.md#a-lattice-calculation) to the remainder set modulo $J$ with digits zero through $b$ and the metric divided by $b$. Its points have norm at most $\sqrt k$ by least squares, its ambient lattice has a basis of lengths at most one, and its log count is $`D^*+k\ln b+O(\Xi)`$ by (5) and (7). Use the identity for the initial homomorphism in that estimate and reduce modulo $P$ for the final image. Thus for every positive integer $b$,

~~~math
           S_b(P)=D^*+k\ln b-F(K,b)+O(\Xi).                           \tag{9}
~~~

The function $x\mapsto F(K,e^x)$ is a maximum of finitely many affine functions, one per rank by discreteness of exterior powers. Its integer slope increases from zero to $h_0$, and its constant value far to the left is zero. Hence it is $`\sum_{i=1}^{h_0}(x-\theta_i)_+`$, counting a break as many times as its slope increase. Subtracting (9) at $b=1$ gives the formula in (1) with $`\gamma_i=(\theta_i)_+`$. Taking $b$ arbitrarily large in the native remainder formula and using (4) at $b$ and one gives $\sum_i\gamma_i\ll\Delta$.

For the transfer to the prime, differences of readings with digits up to $b$ have log absolute norm, when nonzero, at most $d\ln(2bn)+n\ln M(P)<\ln p$ in the stated range. This also works with $b=a+1$ in (2). Thus equality at $\beta$ and equality modulo the prime agree throughout. This proves (1).

## Two binary inputs

For a positive integer $a$ use the same lattice image estimate with two binary sets modulo $J$, adding their remainders with coefficients $1,a$ and reducing modulo $P$. With

~~~math
             L_a=\{(u,v)\in\Lambda^2:u+av\in K\}
~~~

we obtain

~~~math
         \ln|B+a\cdot B|=2D^*-F(L_a,1)+O(\Xi),
         \qquad S=D^*-F(K,1)+O(\Xi).                                  \tag{10}
~~~

Here (10) holds for the binary set in $\mathbb Z[\beta]$ for every positive integer $a$. Its prime-field version uses the transfer range $d\ln(3+a)\le n/4$ from (2).

### An invariant subspace and a choice of projection

At each width $w$ take a maximizer $U_w$ of greatest rank for $F_w(L_a,1)$. Apply the [two contractions argument](lifting-masks-at-the-actual-log-support.md#growth-of-the-ranks) in the product metric. Both maps preserve $L_a$, so $U_{w+1}$ contains $U_w$ and its componentwise multiple by $Z$. At some $n\le w<n+2k$ the rational span of $U_w$ is invariant. Otherwise the rank would increase at all $2k$ steps, impossible since $L_a$ has rank $2k-d$. Fix such a width and write $U=U_w$. Its objective dominates the original one.

If $U\subseteq K^2$, projecting onto one coordinate and taking the kernel gives $F_w(L_a,1)\le2F_w(K,1)$. Otherwise the second-coordinate image modulo $K$ has full rank $d$ by invariance and irreducibility of $P$. We will prove, for $a$ larger than an absolute constant,

~~~math
            F_w(L_a,1)\le D^*+F(K,1)-d\ln a+O(\Xi).                  \tag{11}
~~~

We need the following consequence of the cyclotomic test in (6),

~~~math
                         \ln|\mathrm{Res}(P,C)|\ll\Delta .             \tag{12}
~~~

Indeed $\mathcal B(\nu,\mu_C)\ge-O(\Delta)$ there since $Y\ll\Delta$, $Rk_0(h+X/t)\ll Y$ and $X/r+gRh\ll\Delta$. The potential comparison gives $\mathcal B(\mu_P,\mu_C)\ge\mathcal B(\nu,\mu_C)-k_0\delta$. All roots of $C$ lie on the circle, so factoring the distances to them gives $\ln|\mathrm{Res}(P,C)|=k_0\ln M(P)-\mathcal B(\mu_P,\mu_C)$.

Let $D$ be the monic gcd of $J$ and both coordinates of every element of $U$, considered as polynomials. It divides $C$ since the second coordinate has nonzero image modulo $P$. For an integer polynomial $f$ take the projection $(u,v)\mapsto u+f(Z)v$ and let $D_f$ be the corresponding gcd using just this image. We choose $f$ so that

~~~math
       D\mid D_f\mid C,\quad
       \ln|\mathrm{Res}(P,D_f/D)|\ll\Xi,\quad
       \deg f\le\lceil T\rceil,\qquad
       \sum_i|f_i|\le103.                                             \tag{13}
~~~

Take $f=c+Z^i+2Z^j$ with $c$ uniform in $1,\ldots,100$ and $i,j$ independent uniform in $1,\ldots,L$, $L=\lceil T\rceil$, independent also of $c$. Every conjugate $z$ of $\beta$ has $|\ln|z||\le\ln M(P)$ since $\beta$ is a unit. Thus $|f(z)|\le106$ eventually. For $a>212$ the projection has nonzero image modulo $P$ and $D_f\mid C$.

For each order $l$ with $\Phi_l\mid C/D$, an increase in the multiplicity from $D$ to $D_f$ requires a single prescribed value for $f(\zeta_l)$ at a primitive root of that order, or is impossible. Indeed divide both coordinates by the power of $\Phi_l$ in $D$ and take a pair whose resulting coordinates do not both vanish there. The event has probability at most $1/100$ by varying $c$. Conditional on $c$, it has probability at most $2(1/l+1/L)^2$. For any prescribed sum of a unit complex number and twice a unit complex number there are at most two ordered pairs, by intersecting circles of radii one and two. Each residue of an exponent has probability at most $1/l+1/L$.

With probability bounded below by an absolute constant there is no increase at any $l\le\sqrt T$. Indeed use $1/100$ for the first twenty orders and sum $8/l^2$ thereafter. At larger orders the expected total log resultant of the added factors is $O(\Delta/T)$ by (12) and the bound $8/T$ per order, charging the entire multiplicity in $C$ on each event. Each log resultant is nonnegative by integrality. Restricting to the first event increases this expectation by at most a constant factor, proving (13).

### The index paid by the projection

Write $\mathcal O=\mathbb Z[Z]/(P)$. The projected lattice $A_f$ of $U$ under $u+fv$ has saturation $D_f\Lambda$. In fact its rational span is an ideal by invariance and is generated by its gcd. Monic division gives the integral saturation. The image of that saturation modulo $P$ is $D_f\mathcal O$. On the other hand the image of $A_f$ lies in $(f-a)D\mathcal O$ since $u+av\in K$ and $D$ divides $v$. Therefore

~~~math
 [D_f\Lambda:A_f]\ \ge
 \ \frac{[D\mathcal O:(f-a)D\mathcal O]}{[D\mathcal O:D_f\mathcal O]}
   =\frac{\prod_{P(z)=0}|a-f(z)|}{|\mathrm{Res}(P,D_f/D)|}
   \ge \exp(d\ln a-O(\Xi)).
~~~

The inequality uses the intersection of the two sublattices inside $D\mathcal O$. The numerator is at least $(a/2)^d$.

Use the metric at width $w+L$ for $A_f$. This width lies within (7) since $L\le k$ eventually by $Q\ll d\ln n$ and the [selected scales](selecting-an-irreducible-polynomial-at-the-original-prime-width.md#the-conclusion-at-one-prime). The negative log covolume of any sublattice of $\Lambda$ is at most $`D_{w+L}^*`$ since the quotient by its saturation is generated by projections of vectors of length at most one. Hence

~~~math
           -\ln\det_{w+L} A_f\le D^*-d\ln a+O(\Xi).
~~~

The projection to $A_f$ has operator norm at most $104$ from the product metric at $w$ by the two contractions and (13). Its kernel on $U$ consists of $(-fv,v)$ with $v\in K$, since $a-f$ is invertible over the rational field modulo $P$. Projecting this kernel onto the second coordinate is injective and contracts, so its negative log covolume is at most $F_w(K,1)$. Factoring the volume through the orthogonal quotient by the kernel costs at most $2k\ln104$ in the logarithm. This proves (11) by (8).

The two possibilities for $U$ in (10) now give the first inequality in (2), including the case $a\le212$ by the trivial lower bound $S$.

### All digits versus four digits at small scales

For $c=\sqrt{1+a^2}$ the map $(u,v)\mapsto u+av$ has norm $c$ and sends $L_a$ into $K$. Its kernel is a copy of $\Lambda$ scaled by $c$. Factoring any sublattice through this map gives

~~~math
                  F(L_a,1)\le F(\Lambda,1/c)+F(K,c).
~~~

When $a\le n/\Xi$ we claim $`F(\Lambda,1/c)\le D^*-k\ln c+O(k)`$. Indeed among disjoint intervals of $k$ sites at width $n$ one has sum of Lewis weights at most $2k^2/n$. The $k$ columns there form a basis by the unit constant term of $J$. For any primitive sublattice of corank $r>0$, its orthogonal quotient has $r$ independent columns from this interval. Its covolume is at most $(2k^2/(nr))^r$ by Hadamard and arithmetic-geometric mean. Thus the sublattice objective exceeds the full-lattice objective by at most $r\ln(2ck^2/(nr))=O(k)$ from above, using $ck/n=O(1)$. Saturation only improves the objective.

Combining with (10) gives a lower bound $`D^*+k\ln c-F(K,c)-O(\Xi)`$. Replacing $c$ by $a+1$ changes this by $O(k)$ since the logarithms differ by at most $\ln2$ and the slopes of the maximum lie in $[0,k]$. The lower bound is $\ln|(a+1)B|-O(\Xi)$ by (9), and inclusion gives the opposite bound. This proves (2).

The remaining uniform growth problem would follow, for example, from an excess over the upper line in (3) by an unbounded multiple of $\Xi$ at some tested index on every such sequence. No such excess is proved here.
