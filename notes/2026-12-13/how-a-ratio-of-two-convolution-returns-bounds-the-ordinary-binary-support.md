# How a ratio of two convolution returns bounds the ordinary binary support

At a prime $p$ put $m=\lceil\log_2p\rceil$ and take $x\in\mathbb F_p^\times$ of order greater than $2m^2$. Write $Y_m=|S_m(x)|$ for the number of ordinary binary subset sums on $1,x,\ldots,x^{m-1}$. For positive integers $s,n$ let $c_{s,n}$ be the probability that two independent sums of $s$ independent fair binary words on those $n$ sites agree. The characters of the prime cycle give
```math
   p(c_{s,n}-1/p)=\sum_{k\ne0} f_n(k)^s,\qquad
   f_n(k)=\prod_{j\lt n}\cos^2(\pi kx^j/p).
```
Fix an integer $r\ge2$. At all sufficiently large primes every eligible multiplier satisfies at least one of the following statements.

- It is a scalar reduction of a nontorsion unit of degree $d<r$ and measure strictly below two. From a finite list depending only on $r$, such a unit reproduces the complete ordinary width-$`m`$ partition.
- Uniformly for **all** positive integers $a,s$ it satisfies
  ```math
       c_{as,m}-1/p\le C_r a^{-r/2}(c_{s,m-r+1}-1/p).                  \tag{1}
  ```

In particular if (1) fails at $r=4$ then $Y_m\ge\rho^m>p^{\log_2\rho}$, where $\rho$ is the plastic number. A failure at $r=3$ gives $Y_m\ge\varphi^m>p^{\log_2\varphi}$, where $\varphi$ is the golden ratio. These are lower bounds on the support of **one** unmodified binary word. More generally each fixed $r$ gives a positive exponential lower bound on this support upon failure of (1). Its constant may depend on $r$. The estimate leaves open the support bound for an unrestricted mark satisfying (1).

There is a converse diagnosis using just one pair of times. Define
```math
    D_r(p,x)=-\frac1{\ln m}
        \ln\frac{c_{m^4,m}-1/p}{c_{m^2,m-r+1}-1/p}.                   \tag{2}
```
On the finite list it equals $d+O_r(1/\ln m)$ at every sufficiently large scalar reduction. At all other eligible marks it is at least $r-O_r(1/\ln m)$, by (1). Thus for sufficiently large $p$, the test $D_r<r-1/2$ recognizes membership in the list, and rounding then recovers the exact degree. Both differences in (2) are positive since $p$ is odd. A threshold at a fixed tolerance is possible in (1); the power law compares two times and uses up only $r-1$ binary sites.

## Inflating short phase vectors on the shortened word

Write $M=m$, $n=m-r+1$. For a counted frequency $h$ put $z^{(i)}=( [h x^{j+i}]_p/p)_{0\le j<n}$, with $0\le i<r$ and centered integer representatives. These vectors belong to the lattice
```math
  \Lambda_n=\mathbb Z^n+\tfrac1p\mathbb Z(1,x,\ldots,x^{n-1}).
```
If $f_M(h)\ge e^{-v^2/s}$ then $`\|z^{(i)}\|_2\le v/(\pi\sqrt s)`$ for every $i$, since $`-\ln\cos^2(\pi y)\ge\pi^2\|y\|_{\mathbb R/\mathbb Z}^2`$. Let $H_M$ be the nonzero frequencies meeting this threshold.

Suppose some $h\in H_M$ gives $r$ rationally independent vectors $z^{(i)}$. Let $W$ be their span. The saturated lattice $W\cap\Lambda_n$ has a basis $u_1,\ldots,u_r$ of norm at most $r v/(\pi\sqrt s)$ each. Indeed use the increasing spans of these short independent vectors. At each step the rank-one primitive quotient has a generator with orthogonal projection at most the length of the new short vector, because that vector represents a nonzero multiple of the generator. Subtract integer combinations of the preceding short vectors to reduce its component in their span into the centered parallelepiped on those vectors. Its total length is at most $1+(r-1)/2$ times the original radius. The lifted generators form the desired basis.

Take $0<v\le v_r$, where $v_r$ is a sufficiently small fixed constant, and set $q=\lfloor c/((1+r^2)v)\rfloor$ for a small absolute $c>0$. For every $h'\in H_M$ let $z(h')$ be its first $n$ centered phases. All the vectors
```math
         qz(h')+\sum_{i=1}^r b_i u_i,\qquad 0\le b_i\lt q,
```
are distinct. Equality implies their offsets agree modulo $q\Lambda_n$, hence modulo $q(W\cap\Lambda_n)$ by saturation. Then the basis coefficients and $z(h')$ agree. All have norm at most $c/\sqrt s$. Distinct such short lattice points have distinct residues in $\Lambda_n/\mathbb Z^n$, since nonzero integer vectors have norm at least one. At most one has trivial residue. The others give $f_n(k)^s\ge1/2$ by $-\ln\cos^2(\pi y)\le C y^2$ near zero. Since $q\ge2$ for small $v_r$, it follows that
```math
        |H_M|\ll_r v^r \sum_{k\ne0} f_n(k)^s.                          \tag{3}
```
This argument is purely finite and the ratio of the two radii controls the exponent regardless of the initial time $s$.

There is a related estimate using the uniform distribution on **distinct endpoints** in place of fair words. For a radius $1/K$ with $K\gg_r\sqrt m$, take all nonzero frequencies with $-\ln f_M(k)\le K^{-2}$. Dilate by $q=\lfloor cK/((1+r^2)\sqrt m)\rfloor$. The resulting short vectors have norm at most $c/\sqrt m$, so their inner products with every binary representative have magnitude at most $c$. The Fourier transform of the uniform endpoint law has modulus at least one half there. Its complete squared mass is $p/Y_n$. Also $Y_M\le2^{r-1}Y_n$. In the independent case this proves, writing $T_K$ for the number of nontrivial peaks,
```math
               \frac{T_KY_m}{p}\ll_r(\sqrt m/K)^r.                      \tag{4}
```
Consequently violating this endpoint estimate also forces degree below $r$, including for inverse-polynomial tolerances. For instance if $K=e^{o(m)}$ with $K/\sqrt m\to\infty$, a near maximal product can still force a bounded degree independently of $m/\ln K$.

## Dependent shifts and the finite list

Suppose the $r$ vectors of some nonzero $h$ are dependent. An integer relation with first nonzero coefficient at position $u$ and last at $w\le r-1$ gives a recurrence with nonzero end coefficients on the consecutive segment indexed from $u$ to $n-1+w$. Its length is $L=n+w-u$, at least $m-r+1$, and a zero-order relation is impossible since $hx^j\ne0$. Extend this segment bilaterally over the rationals and take its primitive minimal recurrence $R$ with positive leading coefficient. Its degree $d'$ lies between one and $r-1$. Evaluating its first recurrence equation modulo $p$ gives $R(x)=0\bmod p$.

Apply the rank-one Hankel determinant inequality to this integer segment. The entries have sup norm at most $p v/(\pi\sqrt s)$, so
```math
      M(R)^{L-2d'+1}\le p(2\sqrt{d'}\,v/(\pi\sqrt s))^{d'}.
```
Since $L\ge m-r+1$, $p<2^m$ and $s\ge1$, choosing $v_r$ sufficiently small as a function of $r$ gives $M(R)<2$ at every large prime. Thus $R$ has unit end coefficients. Some irreducible monic factor $P$ vanishes at $x$ and has $M(P)<2$ and degree below $r$. Its coefficient one-norm is at most $2^r$, so the set of all such factors is fixed and finite. High order rules out cyclotomic factors once $p$ grows. For a fixed source on this list, a nonzero native signed word difference at width $m$ has absolute norm at most $m^{\deg P} M(P)^{m-1}<p$ for every sufficiently large $p$. This proves the promised equality partition, uniformly over the finite list. The proof only needs the rank-one norm inequality for the shortest recurrence, so it allows the original integer relation to have arbitrarily large coefficients. [Hankel determinant bound, equation (5)](the-sharp-count-of-almost-invariant-characters-at-exponential-tolerance.md#one-nontrivial-character-forces-a-bounded-degree-unit)

At marks off the list, (3) thus holds even when $H_M$ is empty. Put $z=-s\ln f_M(k)$ for $k\ne0$. For the terms with $z\le v_r^2$, integrate the counting estimate (3) against $`a e^{-a z}\,dz`$ on $[0,v_r^2]$, also including its boundary term at $v_r^2$. This gives a bound $O_r(a^{-r/2})\sum_{k\ne0}f_n(k)^s$. For $z>v_r^2$, $e^{-az}\le e^{-(a-1)v_r^2}f_M(k)^s\le e^{-(a-1)v_r^2}f_n(k)^s$. Combining proves (1). At any fixed $r$ the finite atom bound on a nontorsion unit $\alpha$ gives $\ln Y_m\ge m I(\ln M(\alpha))$ with $I(H)>0$ for $H>0$; finiteness gives a uniform positive value on the list. [Native binary atom inequality](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

In degrees two or three some conjugate of the source or its inverse has real modulus $M(P)$: choose the side of the unit circle with just one conjugate, which must be real. There are no nonreal conjugates on the circle in the cubic case, since then the remaining conjugate would have modulus one by the unit norm. Reversal and complementing odd-index bits preserve support size under inversion and sign. At a positive real base $1<b<2$, the interval $[0,1/(b-1)]$ is the union of its two affine images under $y\mapsto(y+\epsilon)/b$, $\epsilon=0,1$. Its level-$`m`$ cover gives at least $b^m$ distinct endpoints by length. In degree two the minimal unit measure is $\varphi$. In degree three each nontorsion unit is nonreciprocal and Smyth's bound gives $M(P)\ge\rho$. This proves both numerical support conclusions. [Smyth, nonreciprocal lower bound](https://doi.org/10.1112/blms/3.2.169)

## The two measured collision probabilities at a fixed source

Fix a unit polynomial $P$ on the list, with $H=\ln M(P)<\ln 2$. For $n=m$ or $n=m-r+1$ put $v_j$ equal to the column of $\alpha^j$ in its integral power basis and $G_n=\sum_{j<n}v_jv_j^{\mathsf T}$. For $s=m^2$ or $s=m^4$, at all sufficiently large scalar reducing primes and at all reducing roots,
```math
       c_{s,n}-1/p\sim\frac{\pi^{-d/2}s^{-d/2}}{\sqrt{\det G_n}}.       \tag{5}
```
Here the congruence is sampled on the full prime cycle. To justify it, put $a_x=(1,x,\ldots,x^{d-1})$, $\Lambda=\mathbb Z^d+\mathbb Z a_x/p$. In coordinates $`y=\sqrt s\,G_n^{1/2}\theta`$, the lattice of sampled phases has determinant $s^{d/2}\sqrt{\det G_n}/p$. Its covering radius tends exponentially to zero. In fact a nonzero dual vector is $s^{-1/2}G_n^{-1/2}b$ with $b(x)=0\bmod p$, identifying $b$ with its polynomial of degree less than $d$. Its nonzero algebraic norm is divisible by $p$. For every conjugate $\beta$,
```math
    |b(\beta)|\le \|G_n^{-1/2}b\|\left(\sum_{j\lt n}|\beta|^{2j}\right)^{1/2}.
```
This follows by Cauchy–Schwarz on multiplying the conjugate-evaluation row by $G_n^{1/2}$. The product of these row norms is $M(P)^n n^{O_P(1)}$ up to source-dependent constants. The resulting dual minimum grows exponentially since $H<\ln2$ and $s$ is polynomial. Euclidean lattice transference in this fixed dimension proves the covering assertion. [Euclidean transference inequality, equation (3.54)](https://epub.uni-regensburg.de/13828/1/MP77.pdf#page=47)

Take a chart where all centered linear phases have modulus at most a fixed $`\eta<1/(3\|P\|_1)`$. Outside the chart the moment integrand is at most $e^{-c_P s}$ and its normalized contribution is negligible compared with (5). In the chart the first $d$ phases determine the others by the exact real recurrence $P$, since every recurrence sum of centered phases is an integer of magnitude below one. In $y$-coordinates choose these unique lifts. On each fixed ball the integrand converges uniformly to $`e^{-\pi^2\|y\|^2}`$, from Taylor's theorem and $`\|G_n^{-1/2}v_j\|\le1`$. Everywhere in the chart it is bounded by another Gaussian $`e^{-c\|y\|^2}`$. Voronoi-cell comparison gives Riemann-sum convergence on compact balls and a uniform integrable Gaussian majorant on their complements, because the cell radius tends to zero. This proves (5), with the zero-frequency contribution negligible since $s^{d/2}\sqrt{\det G_n}=e^{mH}m^{O_P(1)}=o(p)$. The same source determinant satisfies $\sqrt{\det G_n}\asymp_P M(P)^n n^{u/2}$, where $u$ is the number of neutral conjugates. Thus the square-root determinant ratios at the two widths differ by a bounded factor. Substitution in (2) gives $D_r(p,x)=d+O_r(1/\ln m)$ uniformly on the finite list. Distinct irreducible polynomials on the list have disjoint scalar root sets at all sufficiently large primes by their nonzero resultants. [Power-column determinant and native Gaussian chart](how-much-of-the-binary-fourier-mass-one-frequency-band-sees.md#counting-the-characters-closest-to-one)

## A single test with a growing degree cutoff

Take any integer $R=R_m\to\infty$ with $R\ln(2R)=o(\ln m)$, for example $R=\lfloor\ln m/(\ln\ln m)^2\rfloor$. At each prime measure just
```math
    E_m=-\frac1{\ln m}
      \ln\frac{c_{m^6,m}-1/p}{c_{m^4,m-R+1}-1/p}.                       \tag{6}
```
Uniformly for every sufficiently large prime and every eligible $x$, if $E_m<R-1/2$ then a nontorsion monic unit factor of degree $d\le E_m+O(1)$ reproduces every ordinary binary equality and inequality at width $m$. In particular
```math
 \frac{\ln Y_m}{m}\gg
       \left(\frac{\ln\ln(4+E_m)}{\ln(4+E_m)}\right)^3 .                \tag{7}
```
If $h<\ln2$ is fixed and $\ln Y_m/m\le I(h)$, rounding $E_m$ in this range recovers the exact degree. Conversely, at any scalar reduction of a unit of degree below $R$ with $0<H=\ln M(P)\le h$, one has $E_m=d+o(1)$ uniformly and all ordinary comparisons lift. In (7) a bounded observed $E_m$ yields a positive exponential rate independent of the degree of any initially proposed lift. The estimates permit $E_m$ to grow, and give no fixed positive lower bound for all eligible marks.

Here are the uniform constants in the inverse argument. For every $2\le r\le R$ use the two times $s=m^4$ and $as=m^6$. One may now use $v_r=c/(1+r^2)$ with a small absolute $c$ in (3). That argument costs a factor at most $(C(1+r^2))^r$. Integration costs $\Gamma(1+r/2)$, and the omitted exponential tail is at most $a^{-r/2}\exp(O(r\ln(2r)))$ since $v_r^{-1}=O(r^2)$. Thus the constant in the bound for the measured ratio is at most $\exp(O(r\ln(2r)))$, uniformly if no dependent near-peak occurs. Shortening from $m-r+1$ to $m-R+1$ can only increase the denominator. Consequently either $E_m\ge r-o(1)$ or there is an actual dependent near-peak as above, with sup norm on the integer segment at most $p v_r/(\pi m^2)$.

For such a peak the segment costs at most $3r$ sites in the determinant exponent. Since $r=o(\ln m)$ the Hankel bound forces $M(R_0)<2$ for its primitive minimal recurrence $R_0$ of degree $1\le d'<r$. For any irreducible marked factor $P$ of $R_0$ of degree $d$, the same bound gives
```math
      (m-1)\ln M(P)+d\ln m
       \le\ln p-2d'\ln m+d\ln m+O(r+d'\ln(2r))<\ln p.
```
Indeed $M(P)\le M(R_0)$ and the $O(r)$ loss of sites now costs at most $O(r)$ in logarithmic measure. This proves exact native lifting of every signed difference with coefficients in $`\{-1,0,1\}`$. The order cutoff again excludes cyclotomics since $\varphi(k)\ge\sqrt{k/2}$ for a primitive root of order $k$, and its reduced order divides $k$. Taking $r$ to be the lesser of $R$ and $\lceil E_m+1\rceil$ (and at least two) gives the degree claim when $E_m<R-1/2$. The native atom bound, monotonicity of $I$ with $I'(0)=1$, and Dobrowolski's bound on the logarithmic measure now imply (7). On the additional small-support condition the native atom estimate forces $H\le h$. [Degree-dependent lower bound and the native atom comparison](../../solved-conjectures/research/lehmer-mahler-measure/the-degree-forced-by-the-entropy-of-binary-differences.md)

It remains to check the claimed uniform converse and rounding. For $d\le R$, $H\le h$ the moment calculation (5) still holds with relative error $o(1)$ at $s=m^4,m^6$ and $n=m,m-R+1$. Indeed $`\|P\|_1\le 2^d e^h=m^{o(1)}`$ and the product of conjugate row norms in its dual bound is at most $m^{d/2}e^{(n-1)h}$. Thus the dual minimum in the scaled coordinates is at least $\exp(c_h m/d)$, for all large $m$. Euclidean transference makes the cell radius at most $d\exp(-c_hm/d)$, uniformly. The square root of the power-column Gram determinant has the same upper bound $m^{d/2}e^{(n-1)h}$ by Hadamard after division by the Vandermonde determinant, whose magnitude is at least one. Outside the chart choose $`\eta=1/(3\|P\|_1)`$; suppression is $`\exp(-c s/\|P\|_1^2)`$, negligible even after scaling by $s^{d/2}\sqrt{\det G_n}$. On the scaled ball of radius $m^{1/4}$ the Taylor error in the logarithm is $O(m/s)=o(1)$ uniformly, by the leverage bound in (5). All these points lie in the chart since $m^{1/4}/\sqrt s<\eta$. Moving by one cell changes the Gaussian log density there by $o(1)$. The tail beyond the ball is bounded after cell comparison by $C^d e^{-c'\sqrt m}$, which is $o(\pi^{-d/2})$. These bounds justify the relative error even in growing dimension and the removal of $1/p$. The native norm bound $m^d e^{(m-1)h}<p$ also gives the claimed partition.

The two Gram determinants at these neighboring widths cost only $O_h(R)$ in log ratio. To see this, the identity $\det G_{d+k}=\det(T_k^{\mathsf T}T_k)$ uses the coefficient matrix $T_k$ of the first $k$ shifts of $P$; both determinants sum the squares of complementary minors, since the shift columns are a primitive integral basis of the kernel of the power map. The log determinant increments decrease because each is the logarithm of the squared distance of the last shift from the preceding shifts, and translating a previous least-squares approximation is admissible at the next step. The empty determinant is one. Thus for $n=m-R+1$,
```math
 0\le \tfrac12\ln(\det G_m/\det G_n)
   \le(R-1)\,\frac{(n-1)h+(d/2)\ln m}{n-d}=O_h(R).
```
The lower inequality also follows from $G_m\succeq G_n$. Formula (5) now gives $E_m=d+O_h(R/\ln m)+o(1)$, as asserted. [Complementary-minor identity and decreasing increments](../../solved-conjectures/research/lehmer-mahler-measure/how-binary-occupancy-in-one-interval-controls-mahler-measure.md#congruences-between-powers-and-their-binary-zonotopes)

## An unconditional bound in terms of a finite return statistic

A version allowing several lengths gives an estimate for the ordinary support at **every** eligible mark, with no hypothesis on the statistic. Put $J=\lfloor\sqrt m\rfloor$, $s=m^4$ and $a=m^{20}$. Take $B_m$ to be the smallest integer $2\le r\le J$ for which the following strict inequality holds, using $B_m=J$ if the set is empty:
```math
  \frac{c_{as,m}-1/p}{c_{s,m-r+1}-1/p}>
            \exp(r\sqrt{\ln m})(1+r)^{4r} a^{-r/2}.
```
Then uniformly at all sufficiently large primes
```math
   \frac{\ln Y_m}{m}\gg
     \left(\frac{\ln\ln(4+B_m)}{\ln(4+B_m)}\right)^3 .                  \tag{8}
```
At every reducing root of each fixed nontorsion unit of degree $d$ and measure below two, $B_m=d+1$ eventually. Thus this measurement has an intrinsic finite-degree calibration. It allows any prescribed slowly growing bound on the measured value to be used in (8).

In the independent case the dilation argument works for all $2\le r\le J$ at radii $v\le c/(1+r^2)$, with bound $(C(1+r)^2 v)^r$ in (3). The small-radius integral costs at most $\Gamma(1+r/2)$ up to an absolute exponential in $r$. The complementary tail costs at most $(C(1+r)^{5/2})^r a^{-r/2}$, using the maximum of $a^{r/2}e^{-(a-1)c^2/(1+r^2)^2}$ for $a\ge1$. Altogether the constant is at most $(C(1+r)^3)^r$, which the displayed test threshold exceeds uniformly for large $m$. Hence passing entails a dependent near-peak on a segment of length $L\ge m-r+1$. Its minimal recurrence $R_0$ has degree $d'<r$ and
```math
   M(R_0)^{L-2d'+1}\le
               p(2\sqrt{d'} v_r/(\pi m^2))^{d'}\le p.
```
In particular $\ln M(R_0)\le\ln2+O(r/m)$, even at $r=J$. Choose a primitive irreducible marked factor $P$ of degree $d<r$, and put $w=\lfloor m/2\rfloor$. Any signed word difference $G$ at width $w$ not divisible by $P$ has
```math
  0<|\mathop{\mathrm{Res}}(P,G)|\le w^d M(P)^{w-1}\lt p,
```
since $d\ln m=o(m)$. This estimate includes a nonmonic $P$ by the usual leading coefficient in the resultant. Thus every binary comparison on the first half coincides in the prime field and at a root of $P$. If the root is not an algebraic unit, no two different binary words agree there: trimming a nonzero signed difference would give a monic unit polynomial vanishing there. Therefore $Y_m\ge 2^w$ in this case. Otherwise $P$ is a nontorsion unit polynomial by the order bound; the native atom bound at width $w$ and Dobrowolski give (8) with $r=B_m$. Moreover if $\ln Y_m/m\le I(h)/3$ for any fixed $0<h<\ln2$, the half-width test excludes the nonunit case and forces $M(P)\le e^h$ for all large $m$. In this case the same resultant estimate gives the **full** binary equality partition at $P$ because $d\ln m=o(m)$.

If the test never passes, $B_m=J$. The known all-prime estimate for the Shannon entropy $H(X)$ of the single fair word gives $H(X)/m\gg(\ln\ln(4+m)/\ln(4+m))^3$, using its difference-entropy bound and $H(X-X')-H(X)\le H(X)\le m\ln2$. Since $\ln J\sim(\ln m)/2$ and $H(X)\le\ln Y_m$, this yields (8) in the remaining case. For calibration at a fixed unit, at $r=d+1$ formula (5) gives a ratio comparable to $a^{-d/2}$ (its proof works unchanged at the polynomial times $m^4,m^{24}$). This exceeds the threshold eventually. For each fixed $2\le r\le d$, passage would force a root of a different irreducible unit polynomial of degree below $r$ and measure below two, by the fixed-$`r`$ inverse. The finite list of their nonzero resultants with the fixed minimal polynomial excludes all sufficiently large reducing primes. This proves the stated calibration. A positive uniform lower bound in (8) independent of the measured statistic remains unproved. [All-prime entropy in terms of the difference-entropy increment](../../solved-conjectures/research/lehmer-mahler-measure/the-degree-forced-by-the-entropy-of-binary-differences.md)
