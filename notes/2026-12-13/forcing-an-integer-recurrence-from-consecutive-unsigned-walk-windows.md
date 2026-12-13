# Forcing an integer recurrence from consecutive unsigned-walk windows

Set $n=\lceil\log_2 p\rceil$, $F(d)=(\ln d/\ln\ln d)^3$ for large $d$, and fix the integer $s=1024$. At sufficiently large primes take $n>s$ and put $t_j=j(n-s)$. The $`j`$th observation at a multiplier $x$ and nonzero frequency $h$ is
```math
             R_j=\left|\frac1n\sum_{i=0}^{n-1} e_p(h x^{t_j+i})\right|,
          \qquad e_p(z)=\exp(2\pi i z/p).
```
Two successive observations share exactly $s$ power positions. Write $K_p$ for the least $k$ such that for every $x$ of order greater than $2n^2$ and every $h\ne0$, some $j$ in $0,\ldots,k-1$ has $R_j<1-1/n$. With $\mathcal D=\liminf_{\deg\alpha\to\infty}F(\deg\alpha)\ln M(\alpha)$ over nontorsion algebraic units,
```math
         \limsup_p \frac{K_p}{F(n)}=\frac{\ln2}{\mathcal D}\le\frac{4\ln2}{9},
    \qquad \limsup_p K_p<\infty\quad\Longleftrightarrow\quad
                                  \text{Lehmer's conjecture}.                  \tag{1}
```
The right side of the first equality is zero when $\mathcal D=\infty$. These positions are prescribed before choosing a prime except for their dependence on its bit length. The last observation ends within $k n$ original power positions. The statement uses the original annulus of width $1/n$ and the original order cutoff at every sufficiently large prime. [Earlier test with free frequency multipliers](one-multiplicative-pattern-testing-every-unsigned-power-walk-at-a-prime.md) · [Prior short-time test using higher order and freely chosen delays](testing-original-power-walks-by-shared-times-on-their-own-orbits.md)

## Lifting the angles consistently

Suppose all $k$ observations survive, that is, $R_j\ge1-1/n$. The total number of positions is $N=n+(k-1)(n-s)$. In a surviving window use the direction of its mean as reference angle $c$ in turns. The deviations $e_i$ from $c$, taken modulo one, satisfy $\sum_i(1-\cos(2\pi e_i))\le1$. Each has a unique lift in $[-1/4,1/4]$ and
```math
               \sum_i e_i^2\le1/16.                                        \tag{2}
```
Indeed concavity gives $`\sin(\pi t)\ge2\sqrt2\,t`$ for $0\le t\le1/4$. Consecutive windows have $s$ shared sites. The circular distance between their centers is at most $1/(2\sqrt{s})$, since the vector of the differences of their two deviation lists on those sites has norm at most $1/2$ and each entry represents that same distance modulo one. Lift the next center by this shortest displacement from the preceding one. At a shared site the two resulting lifts of the angle differ by an integer of absolute value at most $1/2+1/(2\sqrt{s})<1$. They coincide. This gives a real lift $a_i$ of every angle in the tape (for large $n>2s$ no site belongs to three windows).

Put $v_i=a_{i+1}-a_i$ for $0\le i<N-1$. Each $p v_i$ is integral and reduces to $(x-1)h x^i$ modulo $p$. The sequence is nonzero modulo $p$ at every position.

## A determinant bound with a fixed filter

Fix $1\le r\le n-1$. Every length-$`r`$ row of consecutive $v_i$ comes from $r+1$ consecutive angles inside at most two adjacent windows. More precisely it can be partitioned between these two windows at a single join. Decompose those angles as the piecewise constant center plus deviations $e_0,\ldots,e_r$ relative to the assigned center. By (2), $`\|e\|_2\le\sqrt{1/8}`$. The one change of center has magnitude at most $1/(2\sqrt{s})$, also when a row lies in one window.

For $\rho=3/4$ multiply such a row on the right by the upper triangular matrix $B_r$ taking a row $w$ to $(\sum_{i=0}^j\rho^{j-i}w_i)_{0\le j<r}$. Its determinant is one. Every transformed row has the form
```math
         u+z(1,\rho,\ldots,\rho^{r-1}),\qquad |z|\le1/4,\qquad
         \|u\|_2\le c_s=
              \frac{2\sqrt{1/8}}{1+\rho}+\frac{1}{2\sqrt{s(1-\rho^2)}}<0.43 .       \tag{3}
```
To see this, extend $e_0,\ldots,e_r$ by zero to the integers. The bilateral first difference $e_{j+1}-e_j$ followed by convolution with $(1,\rho,\rho^2,\ldots)$ has operator norm $2/(1+\rho)$ on $\ell^2$. This is the maximum of $|e^{it}-1|/|1-\rho e^{-it}|$, by Parseval. The difference at position $-1$ is $e_0$, so cropping to the causal row removes precisely $\rho e_0(1,\rho,\ldots,\rho^{r-1})$. The center jump contributes at most its magnitude times $(1-\rho^2)^{-1/2}$ in norm. These observations prove (3). In particular the potentially large endpoint correction always lies on the same line.

Select any $r$ such rows. Expand their determinant by multilinearity after applying $B_r$. Terms involving two copies of the common line vanish. Hadamard's inequality bounds the result by $c_s^r+C r c_s^{r-1}$ with an absolute $C$. At $r=n-1$ this is strictly less than $1/p$ for large $n$, since $p\le2^n$ and $c_s<1/2$. On multiplying every row by $p$, the resulting integer matrix has rank at most one modulo $p$. Its determinant is divisible by $p^{r-1}$, so the determinant of the original rows lies in $p^{-1}\mathbb Z$. It must vanish. The filtering is used only for the real determinant estimate and leaves the determinant itself intact.

Therefore the matrix of *all* consecutive width-$`r`$ rows at $r=n-1$ has column rank less than $r$. A nonzero primitive integer vector in its right kernel gives one recurrence valid at every fitting shift. Remove $a$ zero entries at its beginning and $b$ at its end, and remove the same number of tape positions at the corresponding ends of the $v$ sequence. The remaining tape of length $L=N-1-a-b$ satisfies the trimmed recurrence of degree $r-1-a-b$. Its two nonzero outer coefficients extend the tape in both directions over $\mathbb Q$. In the application below $k\ge5$ and the tape is long enough for the extension. Write $P$ for the primitive integer minimal recurrence of this extended sequence and $d$ for its degree. Then $1\le d\le r-1-a-b$, both end coefficients are nonzero, and $P(x)=0\pmod p$ by applying any fitting recurrence equation to the known nonzero geometric reduction. In particular $L-2d+1\ge N-2n$.

## From the recurrence to its Mahler measure

Take the $d$ by $d$ leading Hankel matrix $U$ of the remaining tape and its translate $V$ by $D=L-2d+1>0$ sites. Minimality makes $U$ invertible. A row or column dependence of shorter length, valid through $d$ consecutive shifts, would propagate to all shifts. The linear recurrence gives $V=T^D U$ for the companion shift $T$. The polynomial $p\det(ZU-V)$ has integer coefficients. To see this for every coefficient, expand each determinant in its rows, each of which comes from $U$ or $V$. After scaling by $p$ the same rank-one congruence yields the factor $p^{d-1}$ in every mixed integer determinant. Its primitive polynomial part is, up to sign, $`\mathop{\mathrm{Res}}_X(P(X),X^D-Z)`$. The companion-matrix identity gives proportionality over the rationals. Primitivity of this resultant follows by reduction modulo any prime: the reduction of primitive $P$ is nonzero and cannot have a common root with $X^D-Z$ over the rational function field in $Z$. Equivalently take the resultant in the reverse order against its monic first polynomial. Thus its Mahler measure $M(P)^D$ is bounded by the Mahler measure of $p\det(ZU-V)$. [Hankel determinant and its primitive resultant](../../solved-conjectures/research/lehmer-mahler-measure/recovering-a-common-integer-recurrence-from-one-narrow-orbit.md#one-survivor-supplies-the-polynomial)

For $|Z|=1$ multiply the pencil on the right by $B_d$. Its rows again satisfy (3), now with residual norm at most $2c_s$ and common-line coefficient at most $1/2$. Multilinearity gives
```math
                  M(P)^{L-2d+1}
                 \le p\big((2c_s)^d+C'd(2c_s)^{d-1}\big)\le C''p .                  \tag{4}
```
The last constant is absolute because $2c_s<1$. In particular a survivor across $k\ge5$ windows at a sufficiently large prime supplies a marked polynomial of degree below $n$ with $\ln M(P)\le(\ln p+O(1))/(N-2n)<\ln2$. An irreducible primitive factor marked by $x$ consequently has leading and constant coefficients of modulus one. A cyclotomic factor of conductor $m$ would make the reduced order of $x$ divide $m$. Its degree $\varphi(m)\ge\sqrt{m/2}$ would exceed $n$. Thus some marked factor gives a nontorsion algebraic unit.

## Counting the windows

For $0<A<\mathcal D$ and sufficiently large $n$, every nontorsion unit of degree at most $n$ has log measure at least $A/F(n)$ by eventual monotonicity of $F$ and bounded-degree finiteness. Equation (4) excludes any survivor at $k=\lceil v F(n)\rceil$ whenever $v A>\ln2$. Under a uniform Mahler gap the same inequality excludes survivors for one sufficiently large constant $k$.

Conversely the previous unrestricted lower bound applies to *any* $k$ directions at a small-unit reduction, hence to these particular powers $x^{t_j}$. At fixed-source reductions with $k\ln M(\alpha)<\ln2$ a nonzero frequency survives every one of them. At degree-scale reductions approaching finite $\mathcal D$ the same holds for $k=\lfloor vF(n)\rfloor$ whenever $v\mathcal D<\ln2$. These marked reductions can be taken to have order greater than $2n^2$. This proves (1). In particular allowing arbitrary additional observation times inside a horizon of length $v n F(n)$ does not improve the lower coefficient, by applying the long-window moment lower bound to the entire tape at the same reductions. The result makes the test deterministic; excluding the resulting arbitrarily small marked unit factors is still the missing uniform gap. [Small-unit and long-window lower bounds](testing-original-power-walks-by-shared-times-on-their-own-orbits.md#reductions-with-high-order-and-a-lower-bound-for-all-times)

## Exact threshold at a fixed number of windows

Write $`H_*=\inf_\alpha\ln M(\alpha)`$ over nontorsion units. For each fixed integer $k\ge5$ and all sufficiently large $p$, survival of a frequency in all $k$ prescribed windows produces a marked nontorsion unit factor $G$ satisfying the **strict** bound $M(G)^k<2$. Conversely, if any nontorsion unit has measure to the $`k`$th power below two, arbitrarily large high-order reductions of that unit have a surviving nonzero frequency for all $k$ windows. Consequently
```math
    \limsup_{p\to\infty} K_p=
       \left\lceil\frac{\ln2}{H_*}\right\rceil\quad (H_*>0),\qquad
    \limsup_{p\to\infty}K_p=\infty\quad (H_*=0).                             \tag{5}
```
In particular, five such windows eventually suffice at every eligible multiplier if and only if every nontorsion unit has Mahler measure at least $2^{1/5}$. This lower bound on measure remains open. The windows depend on the bit length and their frequency multipliers are $x^{t_j}$.

To prove the strict bound, restore the ends of the tape. By (4) the primitive minimal recurrence $P$ has log measure
```math
               H\le\frac{\ln2}{k-2}+o_k(1)<0.232
```
for $k\ge5$. Its leading and constant coefficients have modulus one. Denote by $u_j$ the two-sided exact extension of the central tape, indexed on the original $m=N-1$ increment positions. The numbers $p u_j$ are integers and reduce to the same geometric sequence as $p v_j$ even outside the trimmed interval. Indeed the recurrence propagates integrally both ways, and $P(x)=0\bmod p$. Thus $e_j=v_j-u_j$ is integral. It vanishes except possibly in the first $a$ and last $b$ positions. Shrink these two boundary lengths to their minimum values $a',b'$, using zero length on a side without an error. If $a'>0$ the error $e_{a'-1}$ is a nonzero integer, and if $b'>0$ so is $e_{m-b'}$.

Put $R=d+a'+b'\le n-2$ and $D=m-2R+1=N-2R$. Take the initial and final size-$`R`$ Hankel matrices for the *actual* tape and form the pencil as above. Replacing the tape by $u$ gives a pencil of rank at most $d$ for every $Z$, since its columns lie in the same recurrence space. The change is supported on two square corners, the first of size $a'$ in the upper left and the second of size $b'$ in the lower right. The first matrix does not encounter the opposite error region, and likewise for the last matrix, since $k\ge5$ and $n$ is sufficiently large. The corner determinants are, up to sign, $Z^{a'} e_{a'-1}^{a'}$ and $e_{m-b'}^{b'}$. This follows from their respective anti-triangular forms. Use determinant one for an empty corner.

In the complementary-minor expansion of the full determinant the rank bounds force exactly $a'+b'$ rows and columns from the change. Its only possible nonzero minor of that size takes both full corners. Thus the full determinant factors into their determinants and the middle size-$`d`$ minor of the exact pencil, up to sign. The middle minor uses the two exact Hankel blocks starting at $2a'$ and $2a'+D$. Its first block is invertible by minimality, and its primitive pencil is the power resultant from (4). Multiplication by $p$ again makes every coefficient integral, since the two exact tapes have the same rank-one congruence. Consequently the full determinant has Mahler measure at least $p^{-1} M(P)^D$. Nonzero integer boundary errors cannot lower it.

For the upper bound first apply $B_R$, then multiply the common-line direction in (3) by $(1+R)^{-1}$ while fixing its orthogonal complement. The last operation divides the determinant by $1+R$. Each row in the transformed actual first and last block now has norm at most $c_s+C/(1+R)$. For two such rows $u',v'$ the mean over $|Z|=1$ of $`\|Zu'-v'\|^2`$ is $`\|u'\|^2+\|v'\|^2`$. Hadamard's inequality followed by Jensen's inequality for the logarithm bounds the Mahler measure of the original pencil by
```math
       (1+R)\left[\sqrt2\big(c_s+C/(1+R)\big)\right]^R
                           \le C_1(1+R)(\sqrt2 c_s)^R .
```
Writing $A=-\ln(\sqrt2 c_s)>0.49$, the two estimates give
```math
                 N H+(A-2H)R\le\ln p+\ln(1+R)+O(1).                       \tag{6}
```
In particular $A-2H>0.026$ for large $n$. Assume along some sequence of surviving marks that $kH\ge\ln2$. Since $N=kn-(k-1)s$, (6) makes $R=O_k(1)$ on this sequence. The degrees of $P$ and their measures are then bounded, so its primitive polynomials form a finite set. Their Mahler measures are algebraic units: the product of the roots outside the unit circle equals the measure up to sign, since nonreal roots occur in conjugate pairs and $P$ has unit outer coefficients. Therefore $M(P)^k$ cannot equal two. Finiteness puts $kH$ strictly above $\ln2$ by a fixed margin along the alleged sequence, contradicting (6) as $n\to\infty$. This proves $kH<\ln2$ for every surviving mark at sufficiently large primes. The marked irreducible factor from (4) has no larger measure.

For a fixed unit with $k\ln M(\alpha)<\ln2$, the positive Fourier moment lower bound from the preceding section applies to the $k$ prescribed times at reductions of arbitrarily high order. If $`H_*>0`$, the integer $`k=\lceil\ln2/H_*\rceil`$ is at least five by Lehmer's degree-ten unit. The strict bound just proved makes this $k$ sufficient even in the equality case; at $k-1$ some unit meets the strict lower-witness condition. If $`H_*=0`$ the same condition holds for every fixed $k$. This proves (5).
