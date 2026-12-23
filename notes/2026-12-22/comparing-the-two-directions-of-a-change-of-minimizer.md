# Comparing the two directions of a change of minimizer

## A test on the same binary words

Take any sequence of [minimizing primes and multipliers](a-summable-comparison-on-a-single-prime-cycle.md#two-integer-minima-and-a-doubled-word). Write $n=2^j$, $`t=t_j=b_j`$ and $\ell=\ln(1/t)$. Use the monic polynomial $`G_j`$ at the last pair of equal codimensions in $[n/2,n]$ in the prime kernel, as in [the bound at positive limiting rate](one-intersection-of-difference-sets-at-each-binary-width.md#a-bound-that-works-at-positive-limiting-rate). This rule is available for all sufficiently large $j$.

For one sufficiently large absolute constant $C$, put

~~~math
          s=\min(n,\lceil Cn/\ell\rceil),\qquad m_0=2n,\quad m_1=2n+s .
~~~

At each of these two widths $m$ take the **same word** $u$ for two readings. The word represents the polynomial $`U=\sum_{i\lt m}u_iT^i`$. Use the pair

~~~math
     (a,b)=\big(U\bmod G_j,\ U\bmod G_{j+1}\big)
~~~

of integral remainders. Both readings can be taken as weighted sums in the same prime cycle, as proved below. Allow any set of words

~~~math
              \{0,1\}^m\subseteq\mathcal W_m\subseteq\{0,\ldots,63\}^m .
~~~

Write $`J_m`$ for the set of distinct pairs. At fixed $b$ count the different $a$'s, and conversely. Put

~~~math
  M_{a\mid b}(m)=\max_b\#\{a:(a,b)\in J_m\},\qquad
  M_{b\mid a}(m)=\max_a\#\{b:(a,b)\in J_m\},\qquad
  D_m=\ln\frac{M_{a\mid b}(m)}{M_{b\mid a}(m)} .
~~~

**Theorem.** A uniform positive exponential rate for ordinary binary sums at every sufficiently large prime and every multiplier of order at least the bit length is equivalent to

~~~math
    \boxed{\displaystyle
       \sum_j\ \min_{\mathcal W_{m_0},\mathcal W_{m_1}}
            \frac{(D_{m_1}-D_{m_0})_+}{s t_j}<\infty .}                 \tag{1}
~~~

The choices can be made independently. In (1) one can restrict the choices at each width to the two full cubes with largest digit $1$ or $63$. In particular convergence using **only ordinary binary words** suffices. All conclusions hold for arbitrary ties in selecting the minima. Each term vanishes when $`G_j=G_{j+1}`$.

Here is the uniform estimate in the case $`t_j\to0`$. Set

~~~math
   d_i=\deg G_i,\qquad h_i=\ln M(G_i),\qquad Y_i=2^i(t_i-h_i),
              \qquad Y=Y_j+Y_{j+1},
~~~

where $M$ denotes Mahler measure. For **every** $1\le s\le n$ and all the allowed choices of words,

~~~math
    \boxed{\displaystyle
             D_{2n+s}-D_{2n}
                    =s(h_j-h_{j+1})+O(Y/\ell) .}                      \tag{2}
~~~

Thus the test compares changes in the directional fiber counts over a common interval whose relative length can tend to zero. We do not establish the summability in (1).

## The two marginal kernels and their intersection

Write $`F=G_j`$, $`G=G_{j+1}`$, $`L=\mathop{\mathrm{lcm}}(F,G)`$, taking the monic sign. The joint reading is equivalent to reduction modulo $L$ by monic division. For any of these polynomials $P$ put $`d_P=\deg P`$, $`H_P=\ln M(P)`$, and let $`E_P(u)=f_P(u)-uH_P`$ be the excess of the log covolume of the first $u$ shifts. The [bounds (4) and proof there](one-intersection-of-difference-sets-at-each-binary-width.md#a-bound-that-works-at-positive-limiting-rate) give, for a fixed absolute $K$ and $i=j,j+1$,

~~~math
  0\lt h_i\lt t_i<0.17,\qquad
   d_i+E_{G_i}(2^i)\ll Y_i\ll 2^i(t_i-t_{i+K}).
                                                                    \tag{3}
~~~

In particular $Y=o(n)$ since the rates decrease to a limit. For $P=F,G,L$,

~~~math
        H_P\le 2t,\qquad d_P+E_P(3n)\ll Y.                          \tag{4}
~~~

Indeed $`E_F,E_G`$ are nonnegative, increasing and concave from zero by Jensen on successive monic residuals and inclusion of translates. For $L$ use [the sum and intersection inequality (2)](completing-the-cyclotomic-part-once-at-a-short-prefix.md#a-comparison-using-the-gcd) at width $4n$, dropping the nonnegative resultant term. Subtract the linear terms using $`H_L+H_{\gcd(F,G)}=H_F+H_G`$. The degree offsets cost $`O(d_F+d_G)`$, the gcd excess is nonnegative, and $`4n-d_L\ge3n`$ eventually.

For a realization in one cyclic group take the minimizing prime $p$ at width $n$, of bit length $10n^2$. For $P=F,G$ use the weights

~~~math
             w_i(P)=(T^i\bmod P)(z)\pmod p,\qquad 0\le i<3n,
~~~

at a common residue $z$. Each remainder of a word with digits through 126 has coefficient size at most $`126(3n)(1+2^{d_P}e^{H_P})^{3n}`$ by multiplication by $T$ followed by monic reduction, using the coefficient sum bound on $P$. This is $\exp(o(n^2))$ by (3). Distinct remainders therefore have a nonzero difference polynomial modulo $p$. Fewer than $`2(1+d_F+d_G)127^{6n}\lt p`$ residues can be excluded by all such differences for the two readings, padding shorter words by zeros. Choose any remaining $z$. Both marginal and joint supports, including sums of two allowed support sets, are faithfully represented. These weights obey the respective recurrences and need not be powers of $z$.

When $`t_j\to0`$, the [degree saving (5)](which-factors-can-change-the-doubling-loss.md#the-two-nested-polynomials) and [drop comparison (7)](a-summable-comparison-on-a-single-prime-cycle.md#the-same-polynomial-at-three-widths) give some absolute $\delta>0$ with

~~~math
       d_i\ell\ll t^\delta Y_i,\qquad
       Y_i\ll 2^i(t_i-t_{i+1}),\qquad i=j,j+1 .                      \tag{5}
~~~

The first inequality uses $`t_{j+1}\le t`$. In particular $Y\gg\ell$ and $Y\le3nt$.

## A bound for enlarging the joint alphabet

Assume $`t_j\to0`$, and take $P=F,G$ or $L$ throughout this section. Let $`A_m(P)`$ denote the binary support modulo $P$. Uniformly at $2n\le m\le3n$,

~~~math
             \ln\frac{|126A_m(P)|}{|A_m(P)|}\ll Y/\ell .             \tag{6}
~~~

Here $bA$ is the sum of $b$ copies of $A$. We give the details since the joint polynomial need not be selected by any of the minimizations.

Let $\Lambda$ be the kernel of reduction modulo $P$ at width $m$. Let $M$ minimize $`\ln\det M+v(m-\mathop{\mathrm{rank}}M)`$ among its sublattices, with greatest minimizing rank, where $v=\ln\sqrt2$. Write $k$ for its codimension, $`P_M`$ for the orthogonal projection off $M$ in orthonormal coordinates and $V$ for the volume of $`P_M[-1/2,1/2]^m`$ modulo $`P_M\Lambda`$. We show

~~~math
   \ln|A_m(P)|\ge \ln\det M+\ln V-O(Y/\ell),\qquad
   \ln|126 A_m(P)|\le \ln\det M+\ln V+k\ln127.                       \tag{7}
~~~

For the upper estimate $M$ is saturated because $\Lambda$ is saturated and saturation lowers covolume. The lattice $`P_M\mathbb Z^m`$ has covolume $1/\det M$ by basis completion. It has a measurable fundamental domain inside $`P_M[-1/2,1/2]^m`$ by rounding any lift coordinatewise and selecting the first available translate on a fixed fundamental domain. Distinct readings give disjoint translates of this cell modulo $`P_M\Lambda`$ up to null sets. They fit inside a translate of the projected cube dilated by 127. Dilation by that integer multiplies quotient volume by at most $127^k$ by its local Jacobian. This proves the upper bound.

For the lower bound use the [early minimization and rounding construction](a-support-lower-bound-at-the-minimum.md#a-recurrence-before-the-suffix) with

~~~math
    \lambda=t^{1/8},\quad u=\lceil Yt^{-1/4}\rceil,\quad
    q=\lceil Yt^{-1/2}\rceil,\quad r=\lfloor t^{-1/8}\rfloor .
~~~

Here $q=o(n)$ and $u=o(q)$. On widths $i\in[u,2u]$ the fitting multiples of $P$ cost at most $`iH_P+E_P(i)+\lambda d_P\ll Y`$ at penalty $\lambda$, by (4). The greatest-rank minimizing lattices in these kernels have codimension $O(Y/\lambda)=o(u)$, decrease weakly in codimension by nesting, and are saturated. Hence at some consecutive widths $w,w+1$ the two minimizers are the fitting shifts of a common primitive polynomial $Q$ of degree $d$ divisible by $P$. Its log measure is $O(Y/u)=o(1)$ by Jensen, giving monic sign and unit constant term. The [disjoint block estimate (6)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#a-bound-for-the-slope-at-the-original-width) gives $d\ln\lfloor w/d\rfloor\ll Y$. Since $d/w\ll t^{1/8}$,

~~~math
                           k\le d\ll Y/\ell .                         \tag{8}
~~~

Indeed every fitting shift of $Q$ at $m$ lies in $M$ by nesting under translation and increase of penalty.

For clarity let $`T_i`$ be the lattice of fitting shifts of $Q$, $`F_i=\ln\det T_i`$, and $`P_i`$ orthogonal projection off $`T_i`$. From the [endpoint estimate and rounding (5), (7)–(8)](a-support-lower-bound-at-the-minimum.md#rounding-a-prescribed-center) we use two facts. Every orthogonal quotient of rank $a$ of $`T_w`$ has covolume at most $e^{\lambda a}$ by testing its kernel. Also $`F_{w+1}-F_w\le\lambda`$ by padding. For any center $`b=(b_0,b_1)\in[-1/32,1/32]^m`$ split before the last $q$ sites, write $`P_m=(P_0,R P_q)`$, with $`P_0`$ the prefix block. There are prefix signs $a$ with

~~~math
   |\det R|=e^{F_q-F_m},\qquad \|R\|\le1,\qquad
       \|R^{-1}P_0(b_0-a)\|\le51\sqrt d .                             \tag{9}
~~~

The cited proof uses only the endpoint bound at $w$, $q\ge w$, and $3\lambda\lt67/3200$, all valid here.

Take independent suffix signs $\epsilon$ with means $`b_1`$. We need only the coarse bound

~~~math
             \mathsf H(P_q\epsilon)\ge F_q-O(d+Y/\ell),             \tag{10}
~~~

where $\mathsf H$ is Shannon entropy in nats. Here are the details for these fixed-size biases. If $`v_i`$ are the power-basis remainder columns modulo $Q$, Fourier inversion on the bit variables $`(1+\epsilon_i)/2`$ bounds each atom by

~~~math
         \int_{\mathbb T^d}\exp\left(-c\sum_i
                     \|v_i^{\mathsf T}\theta\|_{\mathbb R/\mathbb Z}^2\right)
                      \,d\theta .
~~~

This follows from $`|\mathbb E e^{2\pi i z(1+\epsilon_i)/2}|^2=1-(1-b_{1,i}^2)\sin^2(\pi z)`$ and $`|b_{1,i}|\le1/32`$. Apply the [weighted Gaussian integral argument](a-support-lower-bound-at-the-minimum.md#the-weighted-gaussian-integral) with constant weights. For each consecutive initial interval of length $w$, increase the coefficient there to $cr$ and use $c(1-2rw/q)$ elsewhere. Hölder bounds the integral by the geometric mean of the modified ones, since the average coefficient is at most $c$ at each site. The initial Poisson estimate costs a factor $\exp(O(w e^{-c' r}))$ over the Gaussian determinant bound, by the quotient bound for $`T_w`$. On adding adjacent sites the log error is $O(e^{-c'/\lambda})$ per site by $`F_{w+1}-F_w\le\lambda`$ and the nearest $w$ old sites having coefficients at least $c/2$. The final weighted Gram matrix dominates $`(c/2)\sum v_i v_i^{\mathsf T}`$, whose unscaled determinant is $`e^{2F_q}`$. Thus the atom is at most

~~~math
            \exp(-F_q+O(d+w e^{-c'r}+q e^{-c'/\lambda})).
~~~

This gives (10), since $w=O(Yt^{-1/4})$ and $q=O(Yt^{-1/2})$.

We include the passage from (10) to the full projected volume. Choose $U$ uniformly on $`P_M[-1/64,1/64]^m`$ modulo $`P_M\Lambda`$, and select a measurable lift $`u_0`$ in that cube. Its projected class has differential entropy $\mathsf h(U)\ge\ln V-k\ln32$ by dilation. Independently take $X$ uniform on

~~~math
               \{x\in\mathbb R^d:\|P_m^{\mathsf T}x\|_\infty\le1/64,\quad
                                                   \|x\|\le C_0\sqrt d\}
~~~

for a large absolute $`C_0`$. This set has volume at least $e^{-O(d)}$. For a standard Gaussian, the centered strips have joint probability at least the product of their probabilities by the [Gaussian strip argument](a-support-lower-bound-at-the-minimum.md#two-scales-of-random-means). Each negative log probability is $`O(\|P_m e_i\|^2)`$ by the one-dimensional Gaussian tail and $`\|P_m e_i\|\le1`$. Their sum is $O(d)$. Choose $`C_0`$ so the Gaussian tail beyond the ball is at most half this lower bound and use bounded Gaussian density. In particular $\mathsf h(X)\ge-O(d)$.

Apply (9) at $`b=u_0+P_m^{\mathsf T}X`$ and draw the suffix as in (10). Write $`Z=P_m(a,\epsilon)`$ and $`Z_P`$ for the sign reading modulo $P$. Conditional on $U,X$ the projection $Z$ determines $`P_q\epsilon`$ by (9), taking the first admissible prefix signs in a fixed order. By (9) and centering,

~~~math
   \mathbb E\|R^{-1}(Z-P_m u_0-X)\|^2\ll d,\qquad
                    \mathbb E\|Z-P_m u_0\|^2\ll d .
~~~

The first estimate bounds $\mathsf h(X\mid Z,U)$ above by $`\ln|\det R|+O(d)`$ by Gaussian maximum entropy. Hence by (9)–(10),

~~~math
                  \mathsf H(Z\mid U)\ge F_m-O(Y/\ell).
~~~

Put $`J=P_m\Lambda`$ and $`\Gamma=P_m M`$. The [conditional Gaussian estimate following (12)](a-support-lower-bound-at-the-minimum.md#the-cost-of-extra-relations) at parameter **one** gives

~~~math
     \mathsf H(Z\mid Z_P,U)\le O(d)-\ln\det\Gamma,
                  \qquad \ln\det\Gamma=\ln\det M-F_m .
~~~

Indeed at fixed reading $Z$ lies in one translate of $2J$ since the quotient by $P$ is torsion free. Compare with Gaussian masses centered at $`P_m u_0`$ using the second moment above. Projecting $J$ off $\Gamma$ gives a weakly stable lattice after scaling by $e^{-v}$, and $e^v\Gamma^\vee$ is weakly stable by testing quotients of $M$. Poisson summation on $2\Gamma$ therefore bounds the centered Gaussian mass on $2J$ by $e^{O(d)}/\det\Gamma$, exactly as in the linked estimate. Consequently $`\mathsf H(Z_P\mid U)\ge\ln\det M-O(Y/\ell)`$.

Finally $`P_M=A P_m`$ for a contraction $A$ since $`T_m\subseteq M`$. The class of $AZ$ modulo $`P_M\Lambda`$ is determined by $`Z_P`$. As in the [input volume argument](a-support-lower-bound-at-the-minimum.md#adding-the-input-volume), subtract this class from $U$ and use the Euclidean error $`A(Z-P_m u_0)`$ of second moment $O(d)$. Reduction modulo the lattice cannot increase differential entropy. The resulting upper bound on $`\mathsf h(U\mid Z_P)`$ is $O(k(1+\ln(d/k)))=O(d)$ by Gaussian maximum entropy. The lifts in these arguments may be chosen by enumerating lattice translates on a fundamental domain and selecting the first feasible vertex of the cube slice. For a fixed sign word the errors are translations on the corresponding pieces, so the conditional densities used here exist. Adding the mutual information of $U$ and $`Z_P`$ proves (7), since signs and bits have the same support size. This completes (6).

## Change of the conditional counts

For the two marginal polynomials $P=F,G$, the final lattice $M$ in (7) consists of **all** fitting shifts of $P$. Indeed at the corresponding earlier equal pair this was the optimizer in the prime kernel, and remains so on restriction to multiples of $P$. Nesting in that restricted kernel includes all the shifts at every later width. Consequently $`P_M\Lambda=0`$, and (7) gives, for either marginal support $A$ of the chosen word set,

~~~math
    \ln|A|= f_P(m-d_P)+\ln V_m(P)+O(Y/\ell),
~~~

where $`V_m(P)`$ is ordinary volume of the orthogonal projection of the unit cube off the fitting shifts. For $2n\le m\le3n$, the [angular width comparison (7)–(8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) gives

~~~math
             E_P(m-d_P)=E_P(2n-d_P)+O(Y/\ell).
~~~

Here (4) bounds the initial excess, $`\ln(n/d_P)\gg\ell`$, and the degree error is allowed by (5). For the ordinary volume use [the radial bounds (23)](../2026-12-19/two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#retaining-the-full-support-excess-at-every-later-width). Its logarithm differs from

~~~math
       \frac12\sum_{P(z)=0}\ln^+\frac{\min(m,1/|\ln|z||)}{d_P}
~~~

by $`O(d_P(1+\ln(1+Y/d_P)))`$, counting multiplicities and using $1/0=+\infty$. This error is $O(Y/\ell)$ by (5) and $`d_P\ln(1+Y/d_P)\ll\sqrt{d_P Y}`$. The displayed term changes by only $`O(d_P)`$ on the interval. Thus for a constant $`c_P`$ independent of $m$ and the choice of words,

~~~math
                        \ln|A|=m H_P+c_P+O(Y/\ell).                  \tag{11}
~~~

For any joint support $`J_m`$ with marginal supports $A,B$,

~~~math
       |J_m|\le M_{a\mid b}(m)|B|\le|J_m+J_m| ,
       \qquad
       |J_m|\le M_{b\mid a}(m)|A|\le|J_m+J_m| .                    \tag{12}
~~~

The first upper bound follows by adding the entire largest fiber to a choice of one pair above each $b$. The sum determines $b$ by its second coordinate, hence the chosen pair, then the fiber element. Interchange coordinates for the other bound. Since the joint reading is reduction modulo $L$, (6) implies

~~~math
        |D_m-(\ln|A|-\ln|B|)|\le\ln\frac{|J_m+J_m|}{|J_m|}
                              \ll Y/\ell .
~~~

Subtract (11) at the two widths to obtain (2).

## Summing only over changes

If the rates have positive limit, take the full alphabet through 63 at both widths. For $P=F,G,L$ and $2n\le m\le3n$,

~~~math
         mH_P\le\ln|63A_m(P)|\le\ln|126A_m(P)|\le mH_P+O(Y).
~~~

The upper bound is the [recurrence zonotope estimate (1)](the-volume-of-a-recurrence-zonotope-from-the-shift-excess.md#a-uniform-bound-at-every-width) and (4). For the lower bound the [bounded second moment construction (3)](a-lower-bound-for-the-doubling-loss-with-63-digits.md#a-large-fiber-at-the-double-length) gives at least the minimum log covolume plus $v$ times codimension in the kernel. A sublattice of rank $a$ costs at least $`aH_P`$ in log covolume by an integer echelon basis in increasing degree and Jensen on its orthogonal residuals. Each residual is a polynomial multiple over the reals of $P$ with nonzero integral leading coefficient. Since $`H_P\le2t\lt v`$, the lower bound follows. Thus (12) gives $`D_m=m(h_j-h_{j+1})+O(Y)`$. Now $s\asymp n$ with constants allowed to depend on the limit, and

~~~math
    |h_j-h_{j+1}|\le t_j-t_{j+1}+Y/n .
~~~

The series in (1) converges by (3) and telescoping.

Suppose instead $`t_j\to0`$. Put $`\Delta_j=1-t_{j+1}/t_j`$. By the [degree bound and telescoping argument](which-factors-can-change-the-doubling-loss.md#omitting-the-exceptional-indices), $`t_j\gg(\ln j/j)^3`$. Hence there are arbitrarily late indices $a$ with $`\Delta_a`$ below any fixed positive constant. By (5) we can require $`h_a\ge 0.9 t_a`$. Choose $b\ge a$ minimal with $`t_{b+1}\le t_a/2`$ and repeat after $b$. On each such disjoint block,

~~~math
   \sum_{j=a}^b(h_j-h_{j+1})_+\ge h_a-h_{b+1}\ge0.4 t_a,
        \qquad
   \sum_{j=a}^b\frac{Y_j+Y_{j+1}}{2^j}\ll t_a .
~~~

The second estimate follows directly from (5). Eventually $s\ge Cn/\ell$. Divide (2) by $s$, take positive parts and then the minimum over word sets. The total error on this block is $`O(t_a/C)`$ with absolute implied constant. Fix $C$ large enough that this is at most $`0.2t_a`$. Dividing each nonnegative term by $`t_j\le t_a`$ now gives at least $0.2$ per block in (1). Thus the series diverges. The [equivalence for the original prime question](a-summable-comparison-on-a-single-prime-cycle.md#identifying-the-minima) proves the theorem.
