# How often one multiplicative step leaves a low-energy spectral set

Let $p$ be prime, $n=\lfloor\log_2 p\rfloor$ and $x\in\mathbb F_p^\times$ have order greater than $p^{1/3}$. On the additive characters $h\in\mathbb F_p$, set
```math
 E(h)=\sum_{i=0}^{n-1}\sin^2(\pi h x^i/p),\qquad
 D(s)=\{h:E(h)\le s\},\qquad b_0=\exp(-n/\ln n).
```
Suppose $D(b_0)$ contains a nonzero frequency. Write $e(s)$ for the fraction of $h\in D(s)$ for which $xh\notin D(s)$. There is a nontorsion algebraic unit $y$ reducing to $x$, of degree $d\le 2\ln n$ and logarithmic Mahler measure $H=\ln M(y)<\ln2$, for which
```math
 e(s)=\Psi(H)+O((\ln n)^2/n),\qquad
 \Psi(H)=1-\frac4\pi\arctan(e^{-H})=\frac2\pi\arctan(\sinh H).           \tag{1}
```
The error is absolute for all sufficiently large $p$, simultaneously at every $n^8 b_0\le s\le e^{-\sqrt n}$. Thus the fraction leaving in one step measures $H$ at the same prime, without an estimate of the number of lattice points per unit volume or knowledge of the degree. The hypothesis and the fraction only use data in $\mathbb F_p$.

In particular, pick any $s_n$ in this interval, and minimize $e(s_n)$ over the indicated high-order multipliers passing the nonzero-frequency test, with empty minimum set to one. Then
```math
 \liminf_{p\to\infty}\min_x e(s_n)=\Psi(H_*),\qquad
 H_*=\inf_{y\ {\rm nontorsion\ algebraic\ unit}}\ln M(y).                  \tag{2}
```
The equality persists on deleting any set of relative prime density zero. A uniform positive lower bound on this directed boundary fraction would prove Lehmer's conjecture. The boundary is measured on the permutation $h\mapsto xh$ for the specified spectral sets.

A sharper formulation below uses a single annulus containing at least $p^{9/16}$ frequencies. Its normalized boundary has the same optimal constant and requires no preliminary test at a smaller radius. [Single-annulus criterion, equation (12)](#the-sharp-constant-using-only-one-nonzero-annulus)

## The exact finite-dimensional distortion

For the existence of $y$, the inverse estimate at $b_0$ gives
```math
       nH+(v-C)d\le\ln(p/|D(b_0)|)+C,\qquad
       v=\tfrac12\ln(1/(A b_0\ln n)).
                                                                            \tag{3}
```
Indeed $D(b_0)$ contains zero and both signs of its nonzero frequency. Since $v\sim n/(2\ln n)$ and $\ln p<n\ln2+\ln2$, this gives both restrictions on $y$. [Small-cutoff inverse, equation (8)](reading-the-mahler-infimum-from-one-interval-above-the-zero-eigenvalue.md#a-degree-bound-at-radii-that-approach-zero-faster)

Write $v_i$ for the column of coordinates of $y^i$ in its integral power basis of $\mathbb Z[y]$. Let $U$ be the transpose of multiplication by $y$, so $v_{i+1}=U^{\mathsf T}v_i$. Set $G_m=\sum_{i<m}v_iv_i^{\mathsf T}$, starting at $i=0$, and $W_m=\sqrt{\det G_m}$ for $m\ge d$. For $m>d$ write $t_m$ for the largest singular value of $G_m^{1/2}UG_m^{-1/2}$. All its singular values other than $t_m$ and $1/t_m$ are one. Indeed $U^{\mathsf T}G_m U-G_m=v_m v_m^{\mathsf T}-v_0v_0^{\mathsf T}$ has rank at most two and $|\det U|=1$. The case here has $d\ge2$. One has the exact bounds
```math
 M(y)\le t_m\le W_m/W_{m-1}
       \le M(y)^{(m-1)/(m-d)} m^{d/(2(m-d))}.                             \tag{4}
```
For the first inequality take the exterior power of degree equal to the number of conjugates outside the unit circle, with multiplicity. This degree is between one and $d-1$. Its operator norm is $t_m$ and its spectral radius is the product $M(y)$ of the expanding moduli.

For the upper inequality, the trace of the normalized rank-two difference and the determinant lemma give
```math
       t_m^2+t_m^{-2}=(W_{m+1}/W_m)^2+(W_{m-1}/W_m)^2.                    \tag{5}
```
Indeed the two squared vector norms in the trace difference are $v_m^{\mathsf T}G_m^{-1}v_m=(W_{m+1}/W_m)^2-1$ and $v_0^{\mathsf T}G_m^{-1}v_0=1-(W_{m-1}/W_m)^2$. The latter uses unimodularity to remove the first site. It decreases with $m$, so $W_m/W_{m-1}$ decreases. Substitution in (5) gives the middle bound in (4) since $u^2+u^{-2}$ is increasing for $u\ge1$. Also $W_d=1$, so $W_m/W_{m-1}\le W_m^{1/(m-d)}$. Under the Vandermonde matrix of the power basis the full list of columns becomes $(\sigma(y)^i)_{\sigma,i}$. The absolute determinant of the basis matrix is the square root of the absolute integral discriminant and is at least one. Hadamard's inequality on the rows gives $W_m\le m^{d/2}M(y)^{m-1}$. This proves (4). In particular $0\le\ln t_n-H\ll d\ln n/n$ and $t_n\le3$ for large $n$ here.

## Comparing the finite group with the intersection of two ellipsoids

The characters of reduction at $x$ are the classes modulo $\mathbb Z^d$ of
```math
 \Lambda=\mathbb Z^d+p^{-1}\mathbb Z(1,\tilde x,\ldots,\widetilde{x^{d-1}})^{\mathsf T},
```
where the tildes denote integer lifts. This lattice has covolume $1/p$ and $U$ acts on its quotient by multiplication by $x$. In the range $s\le e^{-\sqrt n}$, write $a_i$ for the centered phases in turns of $h x^i/p$ at $h\in D(s)$. Each $|a_i|\le\sqrt s/2$. If $P$ is the minimal polynomial of $y$, then $`\|P\|_1\le2^d M(y)`$. Every $\sum_k P_k a_{j+k}$ within the word is an integer of absolute value less than one. The recurrence therefore holds exactly. The first $d$ centered phases give a unique $z\in\Lambda$ with $v_i^{\mathsf T}z=a_i$ for the whole word.

Set $r=\sqrt s/\pi$ and $`\|z\|_G^2=z^{\mathsf T}G_nz`$. For $D(s)$, the count is bracketed by the lattice counts in $`\|z\|_G\le r`$ and $`\|z\|_G\le r(1+Cs)`$. This uses the Taylor bound for $\sin^2$ in the enclosing direction and $|\sin u|\le |u|$ in the inscribed direction. Distinct lattice vectors in the enclosing ball give distinct classes because their first $d$ coordinates are small. For $h,xh\in D(s)$ the identical bounds hold in the intersection of this ball and $`\|Uz\|_G\le r`$, with both radii inflated in the outer bound. Indeed the first $d$ shifted phases agree with the next $d$ phases in the first word, fixing the shifted lift to be $Uz$. This uses $n\ge d+1$.

The covering radius of $\Lambda$ in this norm is at most $`\delta=C d\,3^d\sqrt{b_0}`$. To see this, the nonzero character at the innermost cutoff gives a nonzero rational lattice vector $z_0$ of norm at most $C\sqrt{b_0}$. The $d$ vectors $U^jz_0$ for $0\le j<d$ are independent by irreducibility of the minimal polynomial of $U$ over $\mathbb Q$. They lie in $\Lambda$, with norms at most $Ct_n^j\sqrt{b_0}$. Rounding inside their fundamental parallelepiped gives the asserted radius for their span lattice and hence for $\Lambda$.

In the coordinates $G_n^{1/2}z$ the intersection contains the ball of radius $r/t_n$. Thus tiling by nearest-point cells brackets its lattice count by its volume divided by the scaled covolume, times $(1\pm t_n\delta/r)^d$. The same reasoning applies to the ball. Including the Taylor inflation gives a relative error $O(d(\delta/r+s))$ in both counts. This is $O(n^{-3/2})$ uniformly in the stated range, since $r\ge n^4\sqrt{b_0}/\pi$ and $d\le2\ln n$.

Diagonalize the two quadratic forms in the normalized coordinates. Slicing in the $d-2$ unchanged directions leaves a disk and an equal-area ellipse with semiaxes in ratios $t_n$ and $1/t_n$ to the disk radius. The ratio of intersection area to disk area is independent of the slice radius. Polar integration in a quadrant gives $4\arctan(1/t_n)/\pi$. In detail, up to angle $\arctan t_n$ the relative squared radius is $(t_n^2\cos^2\theta+t_n^{-2}\sin^2\theta)^{-1}$, whose integral is $\arctan(1/t_n)$ by substitution of $\tan\theta$. The remaining arc has the same angular length and relative squared radius one. This proves (1) by (4).

## Several energy boundaries and the ordinary binary sums

Take any list $n^8 b_0\le s_1<\cdots<s_k\le e^{-\sqrt n}$ with $s_{j+1}\ge16s_j$. In either direction one multiplication step maps $D(s_j)$ into $D(s_{j+1})$, since both $U$ and its inverse have norm $t_n\le3$ and the Taylor inflation tends to one. An edge can therefore cross at most one listed boundary. For the set $A$ whose indicator is the sum modulo two of the indicators of $D(s_j)$, counting each crossing gives
```math
 \frac{|\{h\in A:xh\notin A\}|}{\sum_j|D(s_j)|}
       =\frac{\sum_j |D(s_j)|e(s_j)}{\sum_j |D(s_j)|}
       =\Psi(H)+O((\ln n)^2/n).                                          \tag{6}
```
The directed count follows by halving symmetric differences, since multiplication is a permutation. This allows order $n/\ln n$ cutoffs. The normalization is the sum of the enclosed counts. There is also a bound with the usual normalization by the number of vertices of $A$. The ball volume comparison above gives $|D(s_j)|/|D(s_{j+1})|\le 4^{-d}(1+O(n^{-3/2}))$. In the alternating sum for $|A|$, pair each negative term with the positive one immediately above it. Their total magnitudes have ratio at most $q=4^{-d}(1+O(n^{-3/2}))$. Hence
```math
  1\le\frac{\sum_j|D(s_j)|}{|A|}\le\frac{1+q}{1-q}\le\frac{17}{15}+O(n^{-3/2}).
```
Here $d\ge2$. Even using the number of vertices of $A$ as denominator, increasing the number of these annuli cannot turn a vanishing one-step exit probability into a fixed positive one.

To prove sharpness in (2), fix any nontorsion unit with $M(y)<2$. At each sufficiently large prime where it reduces, $D(b_0)$ has a nonzero character. Indeed the ellipsoid of $G_n$-radius $\sqrt{b_0}/(2\pi)$ has volume divided by lattice covolume equal to $p\omega_d(\sqrt{b_0}/(2\pi))^d/W_n$, where $\omega_d$ is the Euclidean unit ball volume. This tends to infinity by the Hadamard bound at fixed degree. Averaging its translates and taking differences gives a nonzero lattice vector inside twice the radius. Its small first $d$ coordinates ensure the character is nonzero. The proof of (1) now applies directly with this fixed $y$. Complete splitting and the norm-product order sieve give a positive-density set of reductions with the stipulated order. Let $H$ tend to $`H_*`$ for the upper inequality in (2). The lower inequality follows from (1) for every eligible mark. [Prime selection, Lemma 6](https://arxiv.org/pdf/1810.13363#page=4)

Finally set $`S_n(x)=\{\sum_{i<n}\epsilon_i x^i:\epsilon_i\in\{0,1\}\}`$, again starting at $i=0$. On every mark passing the nonzero-frequency test, (3) gives $n^d M(y)^{n-1}<p$ for all sufficiently large $p$. The norm of every nonzero native difference of two binary words is bounded above by this quantity. A reduction to zero at $x$ would force $p$ to divide the norm. Thus the partitions of binary words by equal sums are exactly identical at $x$ and $y$. In particular,
```math
          0.44 H\le \frac{\ln |S_n(x)|}{n}
               \le H+O(d\ln(2n)/n).                                      \tag{7}
```
The lower bound follows from the ordinary binary growth theorem and subadditivity in word length. For the upper bound divide each real or complex embedding coordinate by $\max(1,|\sigma y|^{n-1})$. The resulting endpoints have sup norm at most $n$. Distinct endpoints have sup distance at least $M(y)^{-(n-1)/d}$ by their nonzero integral difference norm. Packing disjoint half-radius balls in the product of real intervals and complex disks gives at most $(1+2nM(y)^{(n-1)/d})^d$ endpoints. Hence (1) estimates the growth exponent of the original ordinary subset sums within the factors in (7), using a single observed boundary fraction. No fixed positive lower bound for (2) is obtained here. [Ordinary binary growth theorem, Theorem 1](https://arxiv.org/pdf/1810.13363#page=1)

## Exponential retention over a growing number of steps

Use $s=e^{-\sqrt n}$ and draw $h$ uniformly from $D(s)$. Set $K=\lfloor n/(4\ln n)\rfloor$. For $1\le k\le K$ take any schedule $`J\subseteq\{0,\ldots,k\}`$ containing $0$ and $k$. Let $R(J)$ be the probability that $x^j h\in D(s)$ at every scheduled time. Uniformly in all such schedules,
```math
 (1-O(n^{-2}))\exp[-k(H+C d\ln n/n)]
 \ \le\ R(J)\ \le\ (1+O(n^{-2}))\,2^{d/2}\exp(-kH).                    \tag{8}
```
In particular at $k=K$,
```math
             -K^{-1}\ln R(J)=H+O((\ln n)^2/n).                            \tag{9}
```
Checking just the two endpoints or checking every intervening step gives the same exponential rate. All probabilities here are actual proportions of characters in the given finite group.

For the lower bound, the $G_{n+k}$-ellipsoid of radius $r=\sqrt{s}/\pi$ is contained in the event of staying inside at every time. Indeed its budget for the sum of squared phases over the whole extended word implies the budget for each window. Its volume relative to the $G_n$-ball is $W_n/W_{n+k}$. By (4) and monotonicity, every factor $W_{i+1}/W_i$ for $i\ge n$ is at most $\exp(H+C d\ln n/n)$. To control the lattice error note that $G_{n+k}\preceq G_n+(U^k)^{\mathsf T}G_nU^k$ for $k\le n$, since the first and last windows cover the word. Thus the covering radius in the extended norm is at most $2\cdot3^k\delta$. The ratio $3^k\delta/r$ is at most $\exp[-c n/\ln n]$ for large $n$, because $\ln3/4<1/2$. The same cell comparison as for one step gives the stated relative precision.

For the upper bound use only the endpoints. Their words overlap in at least $d$ consecutive phases, so exact recurrence lifting identifies the shifted trajectory with $U^kz$. In the $G_n$-coordinates put $T=G_n^{1/2}UG_n^{-1/2}$. The intersection of the two radius-$`r`$ ellipsoids lies inside the ellipsoid with matrix $`(I+(T^k)^*T^k)/2`$. If $a_i$ are the singular values of $T^k$, the square root of its determinant is at least $2^{-d/2}\prod_i\max(1,a_i)$. This product of expanding singular values is at least $M(y)^k$, by the same exterior-power argument as in (4). The intersection contains a ball of radius $r/3^k$, so the discrete count incurs relative error $O(d(3^k\delta/r+s))=O(n^{-2})$, including the sine comparison. This proves (8). Taking logarithms and using $d/K=O((\ln n)^2/n)$ gives (9).

At small $H$ the two graph observables recover the growth rate of the original binary support to leading order. More precisely, along any sequence of marks passing the test on which $n^{-1}\ln |S_n(x)|\to0$, uniformly over schedules ending at $K$,
```math
       \frac{\ln |S_n(x)|}{n}
       \ \sim\ -\frac{\ln R(J)}{K}
       \ \sim\ \frac{\pi}{2}e(s)
       \ \sim\ H.                                                         \tag{10}
```
Indeed (7) forces $H\to0$. The native collision probability for two independent fair binary words is the Haar integral of $\prod_i\cos^2(\theta_i/2)$, where $\theta_i$ are the centered angles of a character at the powers of $y$. This is bounded by the integral of $\exp(-\sum_i\theta_i^2/4)$. The finite-width Gaussian estimate bounds the latter by $\exp[-n(H-C H e^{-a/H})]$ with absolute $a,C>0$ for small $H$. The support size is at least the reciprocal collision probability, and reduction preserves the full partition of words here. Finally the degree bound $d\le 2\ln n$ and Dobrowolski's measure bound give $(\ln n)^2/n=o(H)$ uniformly. Now use (7), (9), and $\Psi(H)\sim 2H/\pi$. Conversely any sequence of fixed algebraic units approaching measure one, if it exists, gives such a sequence of finite graphs by the sharpness argument for (2). [Finite-width Gaussian estimate, equation (3)](how-many-bits-an-ordinary-subset-sum-collision-can-reveal.md#a-bound-for-independent-changes-of-law-on-disjoint-groups-of-sites) · [Dobrowolski's lower bound](https://doi.org/10.4064/aa-34-4-391-401)

One can prescribe any $\omega(n)\to\infty$ with $\omega(n)\le\ln n$ and tighten the initial test to $b_0=\exp(-n/\omega(n))$. Use $K=\lfloor n/(4\omega(n))\rfloor$ and retain $s=e^{-\sqrt n}$. Now (3) gives $d\le2\omega(n)$, the proof of (8) has mesh margin of order $n/\omega(n)$, and the error in (9) is $O(\omega(n)\ln n/n)$. Every fixed unit with $H<\ln2$ still passes the initial test at all sufficiently large reducing primes. In particular, on every mark passing this tighter test the explicit unconditional estimate is
```math
   \min\left(e(s),\ -K^{-1}\ln R(J),\ n^{-1}\ln |S_n(x)|\right)
       \ \ge\ c\left(\frac{\ln\ln(6\omega(n))}{\ln(6\omega(n))}\right)^3. \tag{11}
```
This follows by the degree bound and Dobrowolski, absorbing bounded degrees via finiteness at bounded measure. The fixed-source sharpness proof still recovers (2) for every such prescribed divergence rate. Slowing $\omega$ improves (11) while shrinking the initial set of qualifying multipliers. The lower bound still tends to zero for every fixed choice of the diverging function.

## The sharp constant using only one nonzero annulus

At every prime use the single annulus
```math
 b=e^{-\sqrt n},\qquad A_x=\{h:b/2\lt E(h)\le b\}.
```
Among $x$ of order greater than $p^{1/3}$ keep only those with $|A_x|\ge p^{9/16}$. Both the eligibility test and the statistic below now use solely the vertices in this one annulus and their images under multiplication. With the empty minimum set to one,
```math
 \liminf_{p\to\infty}\min_x
    \frac{|\{h\in A_x:xh\notin A_x\}|}{|A_x|}
        =1-\frac4\pi\arctan(e^{-H_*}).                                    \tag{12}
```
This equality holds after deleting any set of primes of relative density zero. The particular threshold $9/16$ places the count strictly above the square root of $p$ while admitting fixed units approaching the infimum.

Indeed $|D(b)|\ge p^{9/16}$. Apply the small-cutoff inverse (3) with $b$ in place of $b_0$. It gives a marked unit with $d=O(\sqrt n)$ and $H\le(7/16)\ln2+o(1)$. Every phase word in $D(b)$ satisfies the real recurrence exactly. Indeed (3) gives $d\le((7/8)\ln2+o(1))\sqrt n<0.62\sqrt n$, so $2^d M(y)\sqrt b=o(1)$. Also (4) gives $\ln t_n=H+O((\ln n)/\sqrt n)$, so $t_n$ is below $\sqrt2$ by a fixed margin for large $n$.

Here the large count itself controls the lattice mesh. Put $L=|D(b)|$, $r=\sqrt b/\pi$ and let $\lambda_1$ denote the least nonzero $G_n$-norm in $\Lambda$. The $L$ lifts lie in the ball of radius $(1+Cb)r$. Packing balls of radius $\lambda_1/2$ around them gives $\lambda_1/r\le 2(1+Cb)/(L^{1/d}-1)\le 4L^{-1/d}$. The first $d$ iterates of a shortest vector under $U$ span, as in the proof of (1). Thus the covering radius satisfies $`\delta/r\le C d\,t_n^d L^{-1/d}\le e^{-c\sqrt n}`$. To check the exponential margin, $d\ln t_n\le0.22\sqrt n$, while $(\ln L)/d\ge0.62\sqrt n$ eventually. These estimates require no additional inner-frequency test.

In each direction multiplication therefore sends $D(b/2)$ into $D(b)$. No edge crosses both boundaries. At $s=b$ and $s=b/2$ the ball and intersection comparisons giving (1) apply directly with the new mesh, with absolute error $O((\ln n)/\sqrt n)$ in each exit fraction. The ratio of the enclosed counts is $|D(b/2)|/|D(b)|=2^{-d/2}(1+O(d b+d^2 e^{-c n/d}))$. Taking half the sum of the two symmetric differences and dividing by $|A_x|$ gives
```math
  \frac{|\{h\in A_x:xh\notin A_x\}|}{|A_x|}
     =\frac{1+2^{-d/2}}{1-2^{-d/2}}\Psi(H)+O((\ln n)/\sqrt n).           \tag{13}
```
The prefactor lies between one and three since $d\ge2$. This proves the lower bound in (12).

For the converse, the plastic cubic has a real root between one and $4/3$ and its other two roots have modulus below one. Thus $`H_*\le\ln(4/3)<(7/16)\ln2`$. Fix any nontorsion unit $y$ with $H$ below that threshold and choose a prime $q$ arbitrarily large. For all sufficiently large such $q$ the unit is not a $`q`$th power in $F=\mathbb Q(y)$, since the possible roots in this fixed field have heights $h(y)/q$ and bounded-degree bounded-height sets are finite. For any $z^q=y$, if $r=[F(z):F]<q$, taking norms makes $y^r$ a $`q`$th power in $F$. Since $\gcd(r,q)=1$, this would make $y$ a $`q`$th power there. Therefore $\deg z=q\deg y$ and $\ln M(z)=H$.

At fixed $z$, its high-order split reductions occur on a set of positive relative prime density. The averaging argument for (2) gives $|D((1-1/\sqrt2)^2 b)|\ge p\exp[-nH-o_z(n)]$. The triangle inequality for $\sqrt E$ and Cauchy–Davenport imply $|A_x|\ge |D((1-1/\sqrt2)^2 b)|-1$, since $D(b)$ is proper. Hence these reductions pass the annulus test for all sufficiently large such primes. For clarity, the marked unit of the inverse has the same minimal polynomial as this fixed $z$ at all sufficiently large reducing primes: if the two monic polynomials differ, their resultant is nonzero, divisible by $p$, and of size at most $2^{d\deg z}M(y_{\rm inv})^{\deg z}M(z)^d=\exp(O_z(\sqrt n))<p$. Here $y_{\rm inv}$ denotes the unit from (3). Thus (13) applies with the full degree $q\deg y$. First take $p$ to infinity for this fixed radical, then let $q$ increase to remove the prefactor, then take $H$ down to $`H_*`$. This proves (12), with the same prime-deletion assertion as (2).

In particular on any such eligible sequence with the annular exit fraction tending to zero, $H\to0$ and $d\to\infty$ by bounded-degree finiteness. The argument for (7) applies since $nH+d\ln n<\ln p$. The Gaussian collision estimate and Dobrowolski, now with $d=O(\sqrt n)$, give
```math
        \frac{\ln|S_n(x)|}{n}\ \sim\ \frac\pi2
          \frac{|\{h\in A_x:xh\notin A_x\}|}{|A_x|}.
```
Thus a hypothetical failure would be visible to first order in the growth exponent of the ordinary binary sums and in the normalized boundary of the same one nonzero annulus.

## A finite-prime check

At the plastic cubic $P(X)=X^3-X-1$, take $p=220348259$, $x=604$ and $n=27$. The order of $x$ is $110174129$. The generalized characteristic polynomial of the two Gram forms, up to nonzero scalar, is $(\lambda-1)(237\lambda^2-551\lambda+237)$. The planar formula therefore predicts one-step retention $4\arctan(1/t_{27})/\pi=0.82325084$ for the continuous ellipsoid. The actual finite sine-energy counts, including zero, are

| Energy cutoff | Frequencies in the ball | Frequencies staying after one step | Retention |
|---|---:|---:|---:|
| $1/25$ | 129 | 107 | 0.82946 |
| $2/25$ | 345 | 283 | 0.82029 |
| $3/25$ | 661 | 545 | 0.82451 |
| $1/4$ | 1985 | 1635 | 0.82368 |

To enumerate the balls through $1/4$, center the residues $z_i=h x^i\bmod p$. Necessarily $|z_i|\le p/6$. On this interval $|\sin(\pi z_i/p)|\ge3|z_i|/p$, so $36\sum_i z_i^2\le p^2$. Integer pruning with these conditions leaves 1140 positive representatives before the final sine tests. The boundary comparisons for them and their images were certified by 100-bit interval arithmetic. This fixed-width example tests the geometry directly at cutoffs suited to enumeration. The shrinking intervals in (1) are an asymptotic assertion.
