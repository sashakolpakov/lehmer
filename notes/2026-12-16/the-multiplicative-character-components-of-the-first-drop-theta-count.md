# The multiplicative character components of the first-drop theta count

The first-drop test reads a ratio of two partial theta coefficient sums at a prescribed dilation in a prime field. Varying the dilation gives a family in one genus. We compute its average at the same cutoff as the test and separate its nonconstant components into explicit products of character-twisted theta series. The prescribed dilation has a count exponentially above the average. The difference persists after removing all characters up to a growing order.

Let $p$ be a sufficiently large odd prime, $n=\lceil\log_2 p\rceil$, $b=\lfloor\log_2 n\rfloor$, $v=(1,x,\ldots,x^{b-1})$ over $\mathbb F_p$, and $\rho=p^{-1/(10b)}$. Assume that $x$ has order at least $n$ and that the first $b$ powers have at most $e^{b/4}$ distinct ordinary subset sums. Set
~~~math
 C=\lceil p\rho^2\rceil,\quad r=\rho\sqrt{C/p},\quad
 T=\lfloor Cp^2\rho^2\rfloor,\quad
 L=b^2,\quad Q=L(L+1)/2 .
~~~
For each $s\in\mathbb F_p^\times$ define
~~~math
 \Lambda_s=\{(a,c)\in\mathbb Z^{2b}:(a,c)\bmod p=(\xi v,s^{-1}\xi v)
                        \text{ for some }\xi\in\mathbb F_p\},\qquad
 \Theta_s(z)=\sum_{(a,c)\in\Lambda_s}
          e^{2\pi i z(p\|a\|^2+C\|c\|^2)} .
~~~
Let $S_s$ sum its coefficients of indices $0$ through $T$, and put $\overline S=(p-1)^{-1}\sum_s S_s$. The marked dilation is $u=\prod_{j=1}^L(1-x^j)$ in $\mathbb F_p^\times$. The short binary collision supplies a nontorsion algebraic unit of degree $d<b$ and log Mahler measure $H\le(\ln 2)/2$ as in the [theta count reduction](the-first-drop-as-a-ratio-of-two-theta-coefficient-counts.md#what-a-short-binary-collision-supplies).

Uniformly on these inputs,
~~~math
 \ln\frac{S_u}{S_1}=-QH\,(1+O(1/b)),\qquad
 \ln\frac{\overline S}{S_1}=-\frac{d\ln p}{10b}+O(b^3).                 \tag{1}
~~~
In particular the mean gives an exponentially stronger decay than the benchmark would require for $S_u/S_1$. Even a competitor reaching the benchmark has a marked count much larger than the mean. The estimate that would exclude a drop is $S_u/S_1\le\exp[-Q(\ln\tau-o(1))]$ uniformly, where $\tau=1.1762808\ldots$ is the degree-ten measure.

## One genus for every dilation

The forms have weight $b$ at common level $4p^3 C$, allowing an imprimitive level. Indeed $\Lambda_s$ contains $p\mathbb Z^{2b}$, so in its bilinear dual the coordinates of a block with diagonal quadratic coefficient $h=p,C$ belong to $(2ph)^{-1}\mathbb Z$. Multiplying the dual quadratic form by $4p^3 C$ makes it integral. The underlying real forms coincide. Away from $p$, all lattices are the ambient integral lattice. At $p$ we have $0<C<p$. For an integral lift of $s$, put $Y=(s-1)I_b/2$ in $M_b(\mathbb Z_p)$ and
~~~math
 X=\begin{pmatrix}0&Y\\ -(p/C)Y^{\mathsf T}&0\end{pmatrix},\qquad
 U=(I+X)(I-X)^{-1}.
~~~
The reduction of $X$ is square-zero, so both factors $I\pm X$ are invertible over $\mathbb Z_p$. The matrix $X$ is skew-adjoint for $\operatorname{diag}(pI_b,CI_b)$, which makes $U$ an isometry. Modulo $p$ it acts by $(a,c)\mapsto(a+(s-1)c,c)$. This sends the line spanned by $(v,v)$ onto the one spanned by $(s v,v)$ and thus carries $\Lambda_1$ onto $\Lambda_s$ locally. The forms are in one genus and their theta series have identical constant terms at every cusp. Consequently $\Theta_s-\Theta_t$ is a cusp form for every $s,t$. [Siegel’s same-genus theorem, cited by Pizer in the proof of Lemma 5.20](https://www.numdam.org/article/CM_1980__40_2_177_0.pdf#page=30)

For a multiplicative character $\chi$ of $\mathbb F_p^\times$, put
~~~math
 \theta_\chi(z)=\sum_{\xi\ne0}\chi(\xi)
           \sum_{a\equiv \xi v\ (p)}e^{2\pi iz\|a\|^2}.
~~~
Every nontrivial character gives an exact identity
~~~math
 \sum_{s\ne0}\chi(s)\Theta_s(z)
                 =\theta_\chi(pz)\theta_{\overline\chi}(Cz).            \tag{2}
~~~
The common zero residue pair drops out by character orthogonality. Every remaining pair of residues $(\xi v,\eta v)$ occurs for exactly $s=\xi/\eta$. The left side of (2) is cuspidal by the genus calculation. Odd characters give zero because the squared norm is unchanged by negation. In particular the nonconstant Fourier components in the dilation variable are partial coefficient sums of explicit cusp forms.

## The coefficient average

For a residue $\xi$ write $f(\xi)$ for the Euclidean norm of the centered lift of $\xi v/p$ in $(\mathbb R/\mathbb Z)^b$, and $D(t)=\{\xi:f(\xi)\le t\}$. In the theta count each admitted residue pair has unique representatives since $r,\rho<1/2$. Its condition is $f(\xi)^2/r^2+f(\eta)^2/\rho^2\le1$. In particular $S_1=|D(r_1)|$ with $r_1=r/\sqrt{1+C/p}$. If $V$ counts all residue pairs satisfying this condition, counting the nonzero pairs according to $s=\xi/\eta$ gives
~~~math
 (p-1)(\overline S-1)=V-|D(r)|-|D(\rho)|+1 .                            \tag{3}
~~~

We use the lattice description of the small balls at this input. Its lattice $\Gamma\subset\mathbb R^d$ has covolume $1/p$ and covering radius at most $\rho^9$. Its body $K=\{y:\|Wy\|\le1\}$ is an ellipsoid between the Euclidean balls of radii $e^{-O(b^2)}$ and $1$. In each ball of radius at most $\rho$, the centered residues identify exactly with $\Gamma\cap tK$ and the norm of the residue is $\|Wy\|$. These facts follow by lifting the short polynomial recurrence and applying transference to its dual relation lattice. [Small ball lifting and covering bound](the-first-drop-as-a-ratio-of-two-theta-coefficient-counts.md#recovering-an-integer-from-the-counts)

Write $k=\operatorname{vol} K$ and $c_d=\Gamma(1+d/2)^2/\Gamma(1+d)$, where the latter occurrences of $\Gamma$ denote Euler's gamma function. The ellipsoid of pairs $(y,z)$ with $\|Wy\|^2/r^2+\|Wz\|^2/\rho^2\le1$ has volume $c_d k^2(r\rho)^d$, by a linear change to the Euclidean $2d$-ball. Its inradius is at least $r e^{-O(b^2)}$ and the product lattice has covering radius at most $\sqrt2\,\rho^9$. Voronoi-cell comparison with inner and outer homothetic ellipsoids therefore gives
~~~math
 V=(1+o(1))p^2 c_d k^2(r\rho)^d,\qquad
 |D(t)|=(1+o(1))p k t^d\quad (t=r_1,r,\rho).
~~~
The relative errors tend to zero uniformly since $r\sim\rho^2$ and $|\ln\rho|\gg 2^b/b$. Here $|\ln k|=O(b^3)$ and $|\ln c_d|=O(d)$, using the volume of a ball and $d<b$. Thus $V\ge p^{1.7-o(1)}$, so the deleted axes and the constant in (3) cost a vanishing relative error. Also $(r/r_1)^d=(1+C/p)^{d/2}=1+o(1)$. Substitution gives the more precise mean formula
~~~math
             \frac{\overline S}{S_1}=(1+o(1))c_d k\rho^d.               \tag{4}
~~~

For completeness, the marked count still uses the same cyclic resultant. Let $A=\prod_{j=1}^L(I-C_P^j)$ for the companion matrix $C_P$ of the short unit. Put $B=|\det A|$. On the lifted torus the target condition selects $B$ translates of $A^{-1}rK$. The anchor condition $f(\eta)\le\rho$ retains just the translate at zero, since the other centers have distance at least $1/B$ to the origin, $\ln B=O(b^4)$, and $\|A^{-1}\|\le e^{O(b^6)}$. On the retained translate the anchor norm is at most $\|W\|\|A^{-1}\|r\le\rho^{3/2}$ for all large $p$. Replacing $r$ by $r(1-\rho)$ therefore suffices for the combined quadratic cutoff. Its inner and outer ellipsoids each have inradius at least $r(1-\rho)e^{-O(b^5)}$, using $\|A\|\le e^{O(b^5)}$. Voronoi comparison now yields $S_u=(1+o(1))pkr^d/B$ uniformly. The stronger relative precision $1+O(b\rho)$ follows by retaining the shell factors above. Together with $S_1=(1+O(b\rho))pkr^d$, this even gives $\operatorname{round}(S_1/S_u)=B$. The estimate $\ln B=QH(1+O(1/b))$ for the same $A$ proves the marked assertion of (1). [Cyclic resultant estimate](the-first-drop-as-a-ratio-of-two-theta-coefficient-counts.md#which-prime-factors-carry-the-logarithmic-growth)

## Which character orders carry the marked reading

Let $a_\chi=(p-1)^{-1}\sum_s\chi(s)S_s$. The trivial character gives $\overline S$, and positivity gives $|a_\chi|\le\overline S$ for every character. By (1),
~~~math
                   S_u/\overline S=\exp[d\ln p/(10b)+O(b^4)].           \tag{5}
~~~
Thus at least $p^{(1-o(1))d/(10b)}$ even characters must contribute nonzero partial coefficient sums in Fourier inversion at $u$. In fact, fix $0<\delta<1$ and let $D=p^{(1-\delta)d/(20b)}$. The cyclic character group has at most $\sum_{j\le D}\varphi(j)\le D(D+1)/2$ characters of order at most $D$. Their combined absolute contribution divided by $S_u$ tends to zero by (5), since $\ln p/b\gg b^4$. Hence
~~~math
 S_u=\sum_{\operatorname{ord}(\chi)>D}\overline{\chi(u)}a_\chi+o(S_u).
~~~
This locates the remaining estimate in the high-order character components of (2). The arithmetic mean in (4) ranges over marked lattice lines in one genus. The classical genus average uses different weights and can include additional isometry classes.

## Cancellation along the powers of the marked dilation

The same cutoff distinguishes the two orientations of the multiplicative orbit. Let $J=\lfloor(\ln p)/b^8\rfloor$. Uniformly for $1\le j\le J$,
~~~math
 \frac{S_{u^j}}{S_1}=B^{-j}(1+O(b\rho)),\qquad
 \frac{S_{u^{-j}}}{S_1}=1+O(b\rho).                                    \tag{6}
~~~
Indeed $\max(1,\|A^j\|,\|A^{-j}\|,B^j)=\exp(O(jb^6))=\rho^{-o(1)}$. For $u^j$ the target now has $B^j$ inverse-image translates and the nonzero centers have distance at least $1/B^j$ to the origin. Only the zero translate meets the anchor and its volume is $kr^d/B^j$. Its inradius exceeds $r\rho^{o(1)}$ up to a fixed factor, much larger than the covering radius $\rho^9$. The anchor norm on this translate is at most $\rho^{3/2}$, so the same inner shell of radius $r(1-\rho)$ gives the first estimate. For $u^{-j}$ every target point in $rK$ has its anchor represented by $A^j y$ with norm $\|WA^j y\|\le\|W\|\|A^j\|r\le\rho^{3/2}$. Thus the entire target of radius $r(1-\rho)$ again passes. This time its volume is $(1-\rho)^d kr^d$. These comparisons prove (6).

The degree-height bound used in the theta reduction gives $B\ge2$ on all sufficiently large retained inputs. Consequently
~~~math
 \sum_{j=1}^J\frac{S_{u^{-j}}-S_{u^j}}j=S_1(\ln J+O(1)).
~~~
Here $b\rho\ln J=o(1)$. In character coordinates the inner kernel is the difference of two conjugate sums, bounded by $2|\sum_{j\le J}\sin(jt)/j|$ at phase $t=\arg\chi(u)$. For a uniform bound take $t\in[0,\pi]$ by symmetry, bound the part up to $1/t$ using $|\sin(jt)|\le jt$, and apply summation by parts with the geometric series bound $2/|1-e^{it}|$ to the rest. At $t=0$ the sum vanishes. It follows for the same cutoff $D$ on character orders as above that
~~~math
             \sum_{\operatorname{ord}(\chi)>D}|a_\chi|
                         \gg S_1\ln J .
~~~
Indeed the removed characters have total absolute size $o(S_u)$. Thus a triangle-inequality estimate for the individual cuspidal components already exceeds $S_1$ by a growing factor. An upper bound of benchmark size for the marked reading must retain cancellation among their phases or use other structure.

## A dimension-independent bound at one interior theta value

At the common imaginary argument $z_0=i/(2\pi Cp^2\rho^2)$ put $Z_s=\Theta_s(z_0)$ and $z_\chi=(p-1)^{-1}\sum_s\chi(s)Z_s$. At this single point the marked ratio still reads the same cyclic resultant, and every individual nontrivial character satisfies
~~~math
                  Z_u/Z_1=(1+o(1))/B,\qquad |z_\chi|\le1+o(1).          \tag{7}
~~~
Both errors are uniform. Nearly all of the marked value therefore comes from characters of order greater than $p^{1/2-d/(10b)}e^{-b^5}$. This is at least $p^{2/5-o(1)}$ throughout the retained range.

For the count define the periodized Gaussian
~~~math
 K_t(\xi)=\sum_{a\equiv\xi v\ (p)}e^{-\|a/p\|^2/t^2}.
~~~
Then $Z_s=\sum_\xi K_r(\xi)K_\rho(\xi/s)$. Gaussian Poisson summation in each coordinate gives a Fourier expansion in $\xi\in\mathbb F_p$ with nonnegative coefficients, whose sum is
$K_t(0)=(\sum_{j\in\mathbb Z}e^{-j^2/t^2})^b=1+o(1)$ for $t\le2\rho$. In particular $0\le K_t(\xi)\le K_t(0)$. For nontrivial $\chi$ the complete sum $\sum_{\xi\ne0}\chi(\xi)e^{2\pi i h\xi/p}$ vanishes at $h=0$ and has magnitude $\sqrt p$ otherwise. The latter follows by squaring the absolute value, writing the two residues as $v\eta,\eta$, and summing first over $\eta\ne0$. Thus $|\sum_{\xi\ne0}\chi(\xi)K_t(\xi)|\le\sqrt p K_t(0)$. The factorization (2) gives $|z_\chi|\le pK_r(0)K_\rho(0)/(p-1)$, proving the character bound.

To verify the marked count, use $e^{-v}=\int_v^\infty e^{-h}\,dh$ for $v\ge0$. This integrates the counts already used in (1), with both radii multiplied by $\sqrt h$. On $\rho\le h\le 4\ln p$ the target radius is at least $r\sqrt\rho$ and the anchor radius is at most $\rho\sqrt{4\ln p}$. The lattice lifting remains exact up to the latter radius since the recurrence error is bounded by $\rho\sqrt{4\ln p}\,\|P\|_1<1$ and all centered coordinates are shorter than $1/2$. The nonzero kernel centers still miss the anchor since $B\rho\sqrt{4\ln p}=o(1)$. The ratio of the anchor norm to its permitted radius on the retained translate is at most $\|W\|\|A^{-1}\|r/\rho\le\sqrt\rho$. The Voronoi error still tends to zero uniformly since the smallest inradius is at least $r\sqrt\rho\,e^{-O(b^5)}$. Thus the two cumulative counts in this entire range are $(1+o(1))pkr^d h^{d/2}$ for $s=1$ and $(1+o(1))pkr^d h^{d/2}/B$ for $s=u$. The range $0\le h\le\rho$ contributes at most $\rho$ times the count at $h=\rho$. Above $H_*=4\ln p$ the integral is at most $e^{-H_*/2}\Theta_s(z_0/2)$ because $e^{-\max(v,H_*)}\le e^{-(v+H_*)/2}$. The Gaussian bounds $K_{\sqrt2 t}(\xi)\le1+o(1)$ give $\Theta_s(z_0/2)=O(p)$. The omitted tails of the volume integral are also negligible, since $d<b=O(\ln\ln p)$ and $H_*=4\ln p$. Writing $g_d=\Gamma(1+d/2)$ gives
~~~math
             Z_1=(1+o(1))g_d pkr^d,\qquad Z_u=(1+o(1))g_d pkr^d/B.
~~~
The same integration of the one-ball count gives $\sum_\xi K_t(\xi)=(1+o(1))g_d pkt^d$ for $t=r,\rho$. Averaging over dilations pairs all nonzero residues once. The zero pair contributes $K_r(0)K_\rho(0)=1+o(1)$ and contributes negligibly to the mean. Hence $z_{\boldsymbol 1}/Z_1=(1+o(1))g_d k\rho^d$ and $z_{\boldsymbol 1}=o(Z_u)$ by (1).

Finally $\ln Z_u=(1-d/(5b))\ln p+O(b^4)$. For $D_*=p^{1/2-d/(10b)}e^{-b^5}$ the nontrivial characters of order at most $D_*$ have combined absolute contribution $O(D_*^2)=o(Z_u)$ by (7). Fourier inversion gives
~~~math
                   Z_u=\sum_{\operatorname{ord}(\chi)>D_*}
                                \overline{\chi(u)} z_\chi+o(Z_u).
~~~
In particular at least $p^{1-d/(5b)-o(1)}$ nontrivial character products in (2) have nonzero values at $z_0$. Equations (7) and (1) show that ruling out a first drop requires an upper bound $Z_u/Z_1\le\exp[-Q(\ln\tau-o(1))]$ at this interior point. The uniform estimate on each summand leaves the phase sum at the prescribed dilation to be bounded.

## Character orders at a larger radius

The interior-point test permits a radius depending only on $b$. Replace $\rho$ by $e^{-b^7}$, and redefine $C,r,z_0,K_t,Z_s,z_\chi$ with this radius. The unit and the integer $B$ stay attached to the same filtered pair. Then
~~~math
 \frac{Z_u}{Z_1}=\frac{1+o(1)}B,\qquad
 \ln Z_u=\ln p-2db^7+O(b^4),\qquad
 |z_\chi|\le1+o(1)\quad(\chi\ne\boldsymbol 1).                            \tag{8}
~~~
Indeed the previously established covering radius $p^{-9/(10b)}$ is smaller than $\rho^9$ for large $b$. All distortion factors in the Gaussian proof are at most $e^{O(b^6)}$, and $\sqrt{4\ln p}=e^{O(b)}$, so $\rho$ still suppresses them. In particular $B\rho\sqrt{4\ln p}=o(1)$ and the anchor-to-radius bound is at most $\sqrt\rho$ on the retained translate. The volume and completion arguments proving (7) now give (8). The trivial character contributes a fraction $(1+o(1))g_d k\rho^d B=o(1)$ of the marked value.

For $m=p-1$ write $\tau_0(m)$ for the number of its positive divisors. Its cyclic character group has at most
$\sum_{j\mid m,\ j\le D}\varphi(j)\le D\tau_0(m)$ characters of order at most $D$. Thus for
~~~math
          D=\frac{p}{\tau_0(p-1)}\exp(-2db^7-b^5)
~~~
all characters of order at most $D$ have combined absolute contribution $o(Z_u)$. Here $D=p^{1-o(1)}$ at every prime. For the elementary divisor bound, given any $\epsilon>0$, at large primes $\ell$ use $a+1\le 2^a\le\ell^{\epsilon a}$ for every $a\ge1$ and at the finitely many smaller primes absorb the finite maxima of $(a+1)\ell^{-\epsilon a}$ into the implied constant. This gives $\tau_0(m)=O_\epsilon(m^\epsilon)$.

On a set of primes of relative density one the same conclusion holds for the explicit order cutoff $D=p\exp(-3b^8)$. Indeed $\sum_{t\le2X}\tau_0(t)=O(X\ln X)$ by counting divisors in the opposite order. Thus only $O(X/\ln^2 X)$ integers in $[X,2X]$ have $\tau_0(t)>(\ln X)^3$. The prime number theorem on this interval and dyadic summation give $\tau_0(p-1)\le(\ln p)^3$ on a set of relative density one (an endpoint shift by one has no effect). Since $d<b$ and $\ln\ln p=O(b)$, the stated explicit cutoff obeys the bound above. On all retained pairs, at least $p\exp[-2db^7-O(b^4)]$ nontrivial cusp products have nonzero values at the new imaginary argument.
