# The degree saving after deleting an interval of a prime cycle

At each sufficiently large fixed $L$, we determine the limiting worst loss after deleting an interval from a prime cycle with five copies of the subset sums. The limit holds along all primes in each of two ranges of deletion lengths. The polynomial controlling a failure of coverage also gives a pointwise saving proportional to its degree times the logarithm of the reciprocal of its log measure. For shorter deletions the polynomial can be taken hyperbolic.

## The estimate and the two limits

Use the [prime cycle problem](deleting-one-short-interval-from-a-prime-cycle.md#a-question-on-a-finite-abelian-group). Let $r$ be prime and set

~~~math
  1\le t\le\lceil(\ln r)^2\rceil,\qquad m=r-t,\qquad u=\frac{\ln2}{L}.
~~~

Here $L$ and $t$ are integers. A finite abelian group $G$ has an automorphism $T$ and an element $a$ with orbit $a_i=T^i a$ satisfying

~~~math
  T^r=1,\quad \sum_{i=0}^{r-1}a_i=0,\quad
  G=\langle a_0,\ldots,a_{r-1}\rangle,\quad
  \gcd(r,|G|)=1,\quad b=\ln|G|\le mu .
~~~

Write $C_j$ for sums on the first $j$ positions with digits $0,\ldots,5$. Put

~~~math
       \Delta=\ln\frac{|G|}{|C_m|},\qquad
       E_L(r,t)=\max_{G,T,a}\frac{\Delta}{t}.
~~~

For a monic integer polynomial $B$ with $|B(0)|=1$ put $h(B)=\ln M(B)$, the sum of $\ln^+|\alpha|$ over the roots with multiplicities. Call $B$ hyperbolic if it has no root of modulus one. Define

~~~math
  h_*(L)=\sup_{h(B)\lt u} h(B),\qquad
  h_{\rm hyp}(L)=\sup_{\substack{h(B)\lt u\\ B\ {\rm hyperbolic}}}h(B).
~~~

Both suprema allow products, repetitions and $B=1$.

**Theorem.** For all sufficiently large $L$ and $r$, if $\Delta>0$, there is a monic integer polynomial $F$ of degree $D\ge1$ with $|F(0)|=1$ and $0\lt h=h(F)\lt b/m$ such that

~~~math
 \boxed{\displaystyle
  \Delta\le th-\big(\tfrac12-o_L(1)-o_r(1)\big)D\ln(1/h).}              \tag{1}
~~~

The errors tend to zero in the indicated variables uniformly over the other parameters. If $th\le\ln r$, removing the cyclotomic factors of $F$ leaves a hyperbolic polynomial of the same log measure.

Consequently for each sufficiently large fixed $L$ and $t=t(r)$ in the stated range,

~~~math
 \boxed{\displaystyle
  \lim_{\substack{r\to\infty\\ r\ {\rm prime}}} E_L(r,t)
       =
       \begin{cases}
          h_*(L) & \ln r=o(t),
          \\ h_{\rm hyp}(L) & t\to\infty,\quad tu\le\ln r .
       \end{cases}}                                                   \tag{2}
~~~

The upper bounds by the respective suprema hold at each sufficiently large prime. In particular, if there is no hyperbolic unit of positive log measure below $u$, then $C_m=G$ for all sufficiently large primes throughout $1\le t\le L\ln r/\ln 2$ within our range.

The saving in (1) is a fixed proportion of $tu$ whenever $D\ge ctu/\ln(1/u)$ for fixed $c>0$. It leaves open the case of much smaller degrees. The [additive saving at every degree](#an-additive-saving-at-every-degree) still gives $tu-\Delta\gg_L\ln\ln t$ as $t$ grows.

## The polynomial and the two lattices

Suppose $\Delta>0$. Let $\Lambda_j$ be the kernel in $\mathbb Z^j$ of reading the first $j$ positions in $G$, and minimize over sublattices $N_j\subseteq\Lambda_j$ the cost

~~~math
         \ln\det N_j+(j-\mathop{\mathrm{rank}}N_j)\lambda,
                \qquad \lambda=1/10 ,
~~~

choosing greatest rank at a tie. All determinants of lattices are covolumes in their real spans. We use the [last equal pair and index formula (5)](deleting-one-short-interval-from-a-prime-cycle.md#the-shorter-interval-under-a-measure-bound) and the [degree bound (7)](deleting-one-short-interval-from-a-prime-cycle.md#a-degree-bound-in-terms-of-the-deleted-interval). These apply for every $t$ here, since $L\ge68$ and $m$ tends to infinity. They give a width $w$ and the polynomial $F$ of the theorem, with

~~~math
   m-D\le w\le m,\qquad D<9t/L,\qquad s=w-D .
~~~

Write $\Lambda=\Lambda_w$, $N=N_w$, and $`S=\mathbb Z^w\cap\mathop{\mathrm{span}}N`$. The $s$ fitting coefficient shifts of $F$ form a basis of $S$, and

~~~math
  N=S\cap\Lambda,\qquad H=F(T)G,\qquad
  [S:N]=|H|,\qquad \ln\det N+D\lambda\lt b .                             \tag{3}
~~~

In particular $\ln\det S\lt b$. Put $E=\ln\det S-sh\ge0$, using the Gram–Schmidt and Jensen bound for the shifts in the index formula. We will prove the more detailed estimate

~~~math
 \Delta\le th-(1-o_r(1))E
      -(\lambda-2h-o_L(1)-o_r(1))D.                                  \tag{4}
~~~

Let $`V=\mathop{\mathrm{span}}N`$, $W=V^\perp$ and $P$ be orthogonal projection to $W$. The projected lattices are

~~~math
    J=P\Lambda\subseteq\mathcal O=P\mathbb Z^w,\qquad
    \dim W=D,\qquad \det\mathcal O=1/\det S .
~~~

The determinant follows by extending a basis of the primitive lattice $S$ to an integral basis. For a lattice $\Gamma$ write $\Gamma^\vee$ for its dual in its span and $\tau(\Gamma)$ for the minimum of $(\det M)^{1/k}$ over its sublattices $M$ of positive rank $k$. Weak stability means $\tau(\Gamma)\ge1$. We have

~~~math
            \tau(N^\vee)\ge e^{-\lambda},\qquad
            \tau(J)\ge e^\lambda.                                     \tag{5}
~~~

Indeed every orthogonal quotient of $N$ of rank $k$ has determinant at most $e^{k\lambda}$ by comparing the cost with that of its kernel. Dualizing bounds every primitive sublattice of $N^\vee$, which suffices by saturation. Lifting any rank-$`k`$ sublattice of $J$ and adjoining $N$ gives the other inequality by optimality.

## Small coordinate projections

Let $T_j$ be the log covolume of $j$ successive coefficient shifts of $F$, with $T_0=0$. The increments are nonincreasing, since the distance of the last shift from its predecessors can only increase when the first predecessor is omitted. Consider any site $i$ and take the longer subinterval ending or starting at $i$ in the word of length $w$. Its length $\ell$ is at least $w/2$. Among the $\ell-D$ shifts fitting there, orthogonalize the shift touching $i$ last. The residual has coordinate of modulus one at $i$, since $F$ is monic with unit constant term. Its length is $\exp(T_{\ell-D}-T_{\ell-D-1})$ by the volume ratio. Since $\ell-D\le s$, the increment is at most

~~~math
     \frac{T_{\ell-D}}{\ell-D}\le\frac{T_s}{\ell-D}
          \le\frac b{\ell-D}\ll u .
~~~

Here $T_j$ is nondecreasing because the endpoint residual has length at least one. Testing against the normalized residual in $V$ bounds $`\|Pe_i\|^2`$ by $1-\exp(-2(T_{\ell-D}-T_{\ell-D-1}))$. This and the trace of $P$ give

~~~math
  \gamma^2=\max_i\|P e_i\|^2\ll u,\qquad \sum_i\|P e_i\|^2=D .         \tag{6}
~~~

The dual of $\mathcal O$ is $W\cap\mathbb Z^w$. Any rank-$`k`$ sublattice $M$ there has a basis with some nonzero integer minor of order $k$. This minor pairs the exterior product of the basis with $k$ coordinate vectors. Projecting these vectors onto $W$ preserves that pairing. Thus $`1\le\det M\,\gamma^k`$, proving $\tau(\mathcal O^\vee)\ge1/\gamma$.

## Counting integral classes by volume

The [central section covering estimate](reading-the-first-divergent-moment-by-comparing-two-ranks.md#the-short-rows-contain-the-minimizing-lattice) gives covering radius at most $\pi/\tau(\Gamma^\vee)$ in the ambient sup norm for a lattice $\Gamma$ in its span. This uses [Letwin, Reis and Rothvoss, Corollary 4.2](https://hexagonmath.org/pdf/2612.01564v1#page=12) with the smoothed product of squared cosines on the ambient cube, followed by a limit as the smoothing radius goes to zero. The resulting covering radii for $N$ and $\mathcal O$ are at most $\pi e^\lambda$ and $\pi\gamma$, respectively.

Take $\delta=1/100$, so $\pi e^\lambda+2\delta<7/2$, and take $L$ large enough for $\pi\gamma<\delta$. Set

~~~math
              c=(5/2)\mathbf1,\qquad U=W\cap[-\delta,\delta]^w .
~~~

Use volume on $W/J$ induced by Lebesgue measure, of total mass $\det J$. The shifted grid $(\mathcal O-Pc)/J$ partitions this torus into cells of volume $\det\mathcal O$ within sup distance $\delta$ of their centers. Indeed choose a nearest grid point in the sup norm in $W$, breaking ties lexicographically in lattice coordinates. This rule is measurable and translation equivariant under $\mathcal O$, so it descends modulo $J$. At least $`\mathop{\mathrm{vol}}(U\bmod J)\det S`$ cells meet the image of $U$. Each such center has a representative in $W$ of sup norm at most $2\delta$.

Every center corresponds to $[S:N]$ classes of $\mathbb Z^w/\Lambda$ because the kernel of the projection to $\mathcal O/J$ is $S/N$. For each of these classes choose an integral lift $z$, adjusting by $\Lambda$ to make $P(z-c)$ equal the small representative. Subtract an element of $N$ to bring the $V$ component of $z-c$ within sup norm $\pi e^\lambda$ of zero. Now each digit of $z$ is integral and strictly between $-1$ and $6$. All classes counted give distinct elements of $C_w$, proving

~~~math
         |C_m|\ge |C_w|\ge\det N\,\mathop{\mathrm{vol}}(U\bmod J).         \tag{7}
~~~

## The Gaussian on the projected torus

We show that

~~~math
        \mathop{\mathrm{vol}}(U\bmod J)\ge
                    \exp\big((\lambda-o_L(1))D\big).                  \tag{8}
~~~

Set $R=L^{1/8}$ and $\sigma=e^\lambda R$. Let $Y$ have density $`\sigma^{-D}\exp(-\pi\|y\|^2/\sigma^2)`$ on $W$. Its coordinate variances are $\sigma^2 z_i/(2\pi)$, where $`z_i=\|Pe_i\|^2`$. By the Gaussian rectangle inequality of Šidák the probability of $U$ is at least the product of the coordinate probabilities. To see this, condition on one nonconstant coordinate. The conditional probability of all the previous symmetric strips is an even log-concave function of that coordinate, by integrating the Gaussian over the orthogonal directions and applying Prékopa's theorem. It decreases with the absolute coordinate, so conditioning on its central interval increases the average. Iteration proves the product bound, including degenerate coordinates by omission.

By the Gaussian tail bound and (6),

~~~math
 \begin{aligned}
    -\ln\Pr(Y\in U)
       &\ll \sum_{z_i>0}\exp\big(-\pi\delta^2/(\sigma^2 z_i)\big)
       \\ &\le D\sup_{0\lt z\le C/L}\frac{\exp(-\pi\delta^2/(\sigma^2z))}{z}
        =o_L(1)D .
 \end{aligned}                                                        \tag{9}
~~~

Indeed each tail tends to zero uniformly, and the supremum is attained at $C/L$ for large $L$, giving $O(L\exp(-c_0 L^{3/4}))$ for an absolute $c_0>0$.

Write $`\rho_v(A)=\sum_{x\in A}\exp(-\pi\|x\|^2/v^2)`$ for a lattice or its translate. By (5) the lattice $e^{-\lambda}J$ is weakly stable. It admits an injective linear contraction onto a weakly stable lattice $K$ of determinant one, as in the [proof of Lemma 3.2 of Letwin, Reis and Rothvoss](https://hexagonmath.org/pdf/2612.01564v1#page=10). In brief, divide by the minimum normalized determinant and take a primitive minimizing sublattice of determinant one. Its orthogonal quotient is weakly stable by lifting. Contract that quotient inductively while fixing the first span. Weak stability follows by bounding the determinant of any sublattice below by the product of its intersection determinant and projected determinant. The total determinant is one, so duality also gives weak stability of $K^\vee$.

The density of $Y\bmod J$ satisfies

~~~math
 \begin{aligned}
     \sigma^{-D}\rho_\sigma(J+y)
       &\le \sigma^{-D}\rho_\sigma(J)\le \sigma^{-D}\rho_R(K)
       \\ &=e^{-\lambda D}\rho_{1/R}(K^\vee)
       \\ &\le e^{-\lambda D}
                 \big(1-\exp(-R^2/(2\mathrm e))\big)^{-D}.
 \end{aligned}                                                        \tag{10}
~~~

The steps use Poisson summation with nonnegative Fourier coefficients, the contraction, Poisson summation at zero, and [Letwin, Reis and Rothvoss, Corollary 4.4, equation (4.6)](https://arxiv.org/pdf/2610.29238#page=19) on $K^\vee$. By (9) the image of $U$ has probability at least $\exp(-o_L(1)D)$. Dividing by the density bound proves (8). In combination with (3) and (7) this gives

~~~math
   \ln|C_m|\ge \ln|H|+s h+E+(\lambda-o_L(1))D .                        \tag{11}
~~~

## The resultant and the contribution of roots near the circle

Remove the cyclotomic factors of $F$ to get $B$. They act invertibly on $G$ by the [prime order argument following (5)](deleting-one-short-interval-from-a-prime-cycle.md#the-shorter-interval-under-a-measure-bound), so $B(T)G=H$. With $\Phi_r=1+X+\cdots+X^{r-1}$ the generator gives a surjection

~~~math
   \mathcal R=\mathbb Z[X]/(B,\Phi_r)\longrightarrow G/H .
~~~

The source has order $`|\mathop{\mathrm{Res}}(B,\Phi_r)|`$ by the determinant of multiplication by $\Phi_r$ modulo $B$. Write $\kappa$ for the log order of the kernel. For each root $\alpha_i$ of $F$ with multiplicity put $r_i=|\ln|\alpha_i||$. Since $|B(1)|\ge1$, taking the product of $|\alpha_i^r-1|$ over the roots of $B$ gives

~~~math
   \ln|G/H|+\kappa=\ln|\mathcal R|
        \le rh+\sum_{i=1}^D\ln(1+e^{-r r_i}) .                        \tag{12}
~~~

We use the [radial estimate in Theorem 3, equation (7)](../2026-12-19/the-joint-cost-of-power-readings-after-keeping-every-shorter-tail.md#an-upper-bound-from-the-recurrence-space), with polynomial $F$, width $w$ and degree $D$. Its excess is exactly $E$, and $h<1$, so

~~~math
    E\ge \frac12\sum_{i=1}^D
      \ln^+\frac1{D\max(w^{-1},r_i)}-O(D).                             \tag{13}
~~~

For $r_i\le r^{-1/2}$ each logarithm in (13) is at least $(\ln r)/3$ for large $r$, because $w\sim r$ and $D=O((\ln r)^2)$. These roots contribute $O((E+D)/\ln r)$ to the sum in (12). The others contribute at most $D e^{-\sqrt r}$. Subtracting (11) and using $r-s\le t+2D$ proves (4) even with $\Delta+\kappa$ on the left.

Take $L,r$ large enough that the coefficients of $E$ and $D$ subtracted in (4) are at least $1/2$ and $\lambda/2$, respectively. Since $\Delta>0$, we obtain $D\le 2th/\lambda$. This gives the uniform comparison

~~~math
             D/w\le (2t/(\lambda w))h=o_r(1)h ,
~~~

including when $h$ tends to zero. Since the constant term of $F$ has modulus one, $\sum_i r_i=2h$. Jensen's inequality in (13) gives

~~~math
 E\ge \frac D2\ln\frac1{D/w+2h}-O(D)
       \ge \frac D2\ln(1/h)-O(D).                                     \tag{14}
~~~

Now $\ln(1/h)\ge\ln(1/u)$ tends to infinity with $L$. Combining (14) and (4) proves (1), again with $\Delta+\kappa$ on the left. For example, if $\Delta\ge(1-\epsilon)tu$, then $E+D\ln(1/h)\ll\epsilon tu$ by (4) and (1).

## An additive saving at every degree

For each sufficiently large fixed $L$ and all sufficiently large $t$ in our range,

~~~math
             \boxed{\displaystyle tu-\Delta\gg_L\ln\ln t .}           \tag{15}
~~~

Indeed, if $\Delta>0$, put $\theta=M(F)$. The [norm separation argument in (6)](an-exact-finite-list-for-adding-positions-instead-of-repeating-the-set.md#an-unbounded-cutoff-with-an-exact-list) also applies to a reducible polynomial with repetitions. The product of all roots outside the unit circle equals $\theta$ up to sign, by complex conjugation. Thus $\theta$ is an algebraic integer of degree at most $2^D$, and each conjugate has modulus at most $\theta$, since its root product uses a submultiset. Take the norm of the nonzero algebraic integer $2-\theta^L$. All other conjugates have modulus at most four, so

~~~math
      4^{1-2^D}\le 2-\theta^L\le 2L(u-h) .
~~~

By (1), $`tu-\Delta\ge t\,4^{1-2^D}/(2L)+(D/4)\ln(1/u)`$ for large $L,r$. If $2^D\le(\ln t)/(2\ln4)$, the first term is at least $2\sqrt t/L$. Otherwise $D\ge(\ln\ln t)/\ln2-O(1)$ and the second term suffices. The case $\Delta=0$ is immediate.

## The threshold for a hyperbolic polynomial

Suppose $B$ has a root of modulus one. It must have a nonreal conjugate pair there since the roots $1,-1$ have been removed. There are at least two further roots of $F$ since $h>0$ and $|F(0)|=1$. Keep this pair separate in (13), and apply Jensen to the other $D-2$ roots. This yields

~~~math
 \begin{aligned}
     E&\ge \ln(w/D)
       +\frac{D-2}{2}\ln\frac1{D/w+2Dh/(D-2)}-O(D)
      \\ &\ge \ln r+\frac{D-2}{2}\ln(1/h)-O(D).
 \end{aligned}                                                        \tag{16}
~~~

Here $D\ge4$, $w\sim r$ and $D/w=o_r(1)h$. Use the crude upper bound $D\ln 2$ for the sum in (12), keeping the entire coefficient of $E$ in (11). These two bounds and (16) imply

~~~math
       0<\Delta\le th-\ln r-\frac{D-2}{2}\ln(1/h)+O(D)\lt th-\ln r
~~~

for all sufficiently large $L,r$. Thus $th\le\ln r$ forces $B$ to be hyperbolic.

There is also no further quotient loss in this range. By (1) with $\Delta+\kappa$, we have $\kappa<\ln r$. The kernel in (12) is invariant under multiplication by $X$, whose $`r`$th power is the identity. Since the kernel has fewer than $r$ elements, every orbit in it is a singleton. As $\Phi_r$ annihilates it, every such fixed point is killed by $r$. The kernel must be trivial.

## Realizing the limits at every sufficiently large prime

For the upper bounds in (2) apply (1), removing cyclotomic factors in the shorter range. We show the matching lower bounds one fixed polynomial at a time. Take $B$ from the corresponding supremum with $0\lt h=h(B)\lt u$, discarding cyclotomic factors. Let $\beta=X\bmod B$ in $\mathcal A=\mathbb Z[X]/(B)$ and use the additive group

~~~math
      G=\mathcal A/\Phi_r(\beta)\mathcal A,\qquad a=1,\quad Tz=\beta z .
~~~

The orbit conditions hold, and $r\nmid|G|$ for all large primes since $\Phi_r=(X-1)^{r-1}$ modulo $r$ and $B(1)\ne0$. The resultant calculation, including multiplicities, gives

~~~math
    \ln|G|=rh+
       \begin{cases}
          O_B(1)& B\ {\rm hyperbolic},
          \\ O_B(\ln r)& \text{in general}.
       \end{cases}                                                    \tag{17}
~~~

For a root off the circle, factor out $\max(1,|\alpha|)^r$ in $|\alpha^r-1|$. For a root on the circle, $\alpha$ has infinite order and the [Baker–Wüstholz bound in multiplicative form, Corollary 5.2.4](https://webspace.science.uu.nl/~beuke106/diophantine/LinearForms.pdf#page=3) gives $|\alpha^r-1|\ge r^{-C_B}$ for large $r$. This proves (17) for every sufficiently large prime. Since $h\lt u$ and $t=o(r)$, the size restriction holds eventually.

For unrestricted $B$, the [packing bound with derivative coordinates](deleting-one-short-interval-from-a-prime-cycle.md#the-exact-worst-loss-with-eleven-copies) gives $\ln|C_m|\le mh+O_B(\ln r)$. The argument counts words before reduction and uses only that the digits are bounded. In brief, the normalized derivatives of orders $0,\ldots,e-1$ at each root of multiplicity $e$ give real coordinates, taking real and imaginary parts at one root per complex pair. The power basis maps to a full lattice. Each derivative of order $i$, divided by $i!$, has modulus at most $5m^{i+1}\max(1,|\alpha|)^m$ on the words. Packing translates of a fixed fundamental cell gives the bound.

For hyperbolic $B$ we can remove the logarithmic error, even with repeated factors. On $\mathcal A\otimes\mathbb R$ split multiplication by $\beta$ into its stable and unstable generalized eigenspaces, with operators $T_-$ and $T_+$ there. Both $`\sum_{j\ge0}\|T_-^j\|`$ and $`\sum_{j\ge0}\|T_+^{-j}\|`$ converge by Jordan form. Apply the linear map $I\oplus T_+^{1-m}$ to all word values before reduction. Their images remain in a fixed bounded set by these sums, reversing the order on the unstable component. The images of a fixed bounded fundamental cell of $\mathcal A$ also remain bounded. The transformed translates at distinct word values have disjoint interiors and volume proportional to $\exp(-(m-1)h)$ since $|\det T_+|=e^h$. This proves $\ln|C_m|\le mh+O_B(1)$.

It follows from (17) that $\Delta/t\ge h-O_B((\ln r)/t)$ in general and $\Delta/t\ge h-O_B(1/t)$ in the hyperbolic case. Taking the lower limit first and the supremum over $B$ second proves (2). A zero supremum already follows from the upper bound and nonnegativity.

## Saving against the actual projection bound

Fix a sufficiently large $L$ and let $t=t(r)\to\infty$ in the full range through $\lceil(\ln r)^2\rceil$. Measure the saving against the [projection bound](deleting-one-short-interval-from-a-prime-cycle.md#projecting-off-the-interval) by

~~~math
                  A=tb/r-\Delta\ge0 .
~~~

**Corollary.** On any sequence of inputs with $b\ge\delta r$ for some fixed $\delta>0$, bounded $A$ forces $D,E,\kappa=O(1)$ and eventually $F$ is hyperbolic and $\kappa=0$. In particular the orbit map gives an exact quotient

~~~math
      \mathbb Z[X]/(F,\Phi_r)\ \simeq\ G/F(T)G,\qquad
       \ln|F(T)G|=O(r/t).                                             \tag{18}
~~~

Conversely, (18) with $F$ from a fixed finite list of hyperbolic monic integer polynomials with unit constant term and $0\lt h(F)\lt u$ implies $A=O(1)$.

Indeed, bounded $A$ makes $\Delta\ge\delta t-A>0$ eventually. Since $h\lt b/m$, we have $t(b/r-h)>-t^2h/r\ge-t^2u/r=-o(1)$. Hence (4) with $\Delta+\kappa$ gives

~~~math
          A\ge t(b/r-h)+\kappa+E/2+\lambda D/2 .                      \tag{19}
~~~

This bounds $D,E,\kappa$ and gives $b/r=h+O(1/t)$. Even one root of $F$ on the circle would give $E\ge\tfrac12\ln(w/D)-O(D)$ by (13), a contradiction. Thus $B=F$. The kernel in (12) has bounded order, so the prime orbit argument following (16) makes it trivial for large $r$. There are only finitely many possible $F$ since the coefficients are bounded by $2^D e^h$. Thus (17) gives $\ln|G/F(T)G|=rh+O(1)$ uniformly, proving (18).

Conversely, (18) and (17) give $b/r=h+O(1/t)$. The image of $C_m$ in the quotient has size at most $\exp(mh+O(1))$ by the hyperbolic packing estimate. Bounding each fiber by $|F(T)G|$ gives $\Delta\ge th-O(1)$, hence $A=O(1)$. In particular each fixed hyperbolic unit with $0\lt h\lt u$ gives such inputs at every sufficiently large prime by the construction for (17), with $F(T)G=0$ and $b/r\to h$.

Consequently $h_{\rm hyp}(L)=0$ is equivalent to $A\to\infty$ uniformly on $b\ge\delta r$ for every fixed $\delta>0$. In fact in this case $A\ge\min(tb/r,\ln r)-o(1)$ on **all** inputs. When $\Delta>0$, the polynomial $B$ must have a root on the circle, so the strict bound following (16) gives $A>\ln r-t^2u/r$. When $\Delta=0$, the saving is $tb/r$. Thus a positive gap for hyperbolic units is equivalent to this uniform divergence for one fixed sufficiently large $L$, even testing only $t=\lceil(\ln r)^2\rceil$.
