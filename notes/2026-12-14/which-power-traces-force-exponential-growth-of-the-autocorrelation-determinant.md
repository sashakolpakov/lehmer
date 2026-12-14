# Which power traces force exponential growth of the autocorrelation determinant?

Let $R$ be any monic complex polynomial of degree $d$. Give its coefficient shifts $R,XR,\ldots,X^{m-1}R$ the ordinary Hermitian inner product on coefficients, let $H_m$ be their Gram matrix, and put $N=m+d$. Write $h=\sum_\alpha\ln^+|\alpha|$ over the roots with multiplicity, with zero contribution for a zero root. Replace each root outside the unit disk by $1/\bar\alpha$, keep all other roots, and call the resulting numbers $b_1,\ldots,b_d$. For $s>0$ define
```math
 p_k=\sum_{j=1}^d b_j^k,\qquad
 E(s)=\sum_{k\ge1}e^{-2k/s}\frac{|p_k|^2}{k}
     =-\sum_{i,j}\ln|1-e^{-2/s}b_i\bar b_j|.
```
Both formulas converge at every finite $s$. The second computes the same nonnegative number with finitely many terms. For $N\ge128d$ and $N$ sufficiently large,
```math
 \ln\det H_m\ \ge\ 2mh+
     \min\{E(\sqrt N),N/16384\}-2d\exp(-\sqrt N/2).                     \tag{1}
```
In particular $\sum_{k\le\sqrt N}|p_k|^2/k\ge\delta N$ gives a fixed positive determinant rate, for any fixed $\delta>0$, even with mixed autocorrelation signs or repeated roots. No separation of roots is required. On the factorial schedule $N=D\lceil\ln D\rceil$, $d=D+1$, a sequence with $\ln\det H_m=o(N)$ must have both $h=o(1)$ and $E(\sqrt N)=o(N)$. The lower bound applies unchanged to complex roots of modulus one that are not roots of unity. [Integer determinant and its connection to the finite quotient](which-finite-quotient-counts-the-surplus-in-the-factorial-annulus.md)

## The radius that fits in the finite matrix

Set $\rho=e^{-1/s}$, $`s_*=\max(1,s)`$, $u_j=\rho b_j$, and define the maximum of the sum of the Poisson kernels by
```math
 L(s)=\max_{|z|=1}\sum_j\frac{1-|u_j|^2}{|1-\bar u_j z|^2}.
```
A more precise bound and its companion upper estimate are
```math
 \begin{split}
 \ln\det H_m-2mh &\ge E(s)+d\ln(1-e^{-N/(2s_*)})
                         &&\text{if }16L(s)\le N,
 \\ \ln\det H_m-2mh &\le E(s)+2md/s
                         &&\text{for every }s>0.                         \tag{2}
 \end{split}
```
Thus when $d=o(s)$ and $16L(s)\le N$ with $s\le N$, the normalized difference between $\ln\det H_m-2mh$ and $E(s)$ tends to zero provided $d=o(N)$. The criterion allows clusters when the stated Poisson sum stays within the finite matrix size.

To prove (2), first take pairwise distinct reflected roots. Let $V_t(b)$ have rows $(1,b_i,\ldots,b_i^{t-1})$, let $\Delta(b)=\prod_{i<j}(b_j-b_i)$, and form the sum
```math
 Z_m(b)=\sum_{0\le k_1<\cdots\lt k_d\lt N}
    \left|\frac{\det(b_i^{k_j})_{i,j}}{\Delta(b)}\right|^2 .
```
On the unit circle, replacing the roots by $b$ divides the squared polynomial modulus by $e^{2h}$, so it divides the determinant by $e^{2mh}$. For the reflected monic polynomial, its shift matrix has orthogonal complement spanned by the evaluation rows (conjugating rows when using the Hermitian inner product). Complementary minors agree in modulus after normalizing the evaluation determinant on the first $d$ columns to one. Thus $Z_m(b)=e^{-2mh}\det H_m$ by Cauchy–Binet. Each alternant quotient is a homogeneous polynomial of degree $\sum_j k_j-d(d-1)/2$ between zero and $md$. In particular $Z_m(u)\le Z_m(b)\le e^{2md/s} Z_m(u)$. The infinite sum for $u$ is $e^{E(s)}$ by Cauchy–Binet and the Cauchy determinant for $(1-u_i\bar u_j)^{-1}$. This gives the upper bound. These sum identities are also the rectangular Schur expansion and the Cauchy identity. [Gessel's Toeplitz and Schur identities, summarized by Tracy and Widom](https://www.math.ucdavis.edu/~tracy/selectedPapers/2000s/CV76.pdf#page=2)

For the lower bound, compare the finite and infinite Gram forms of the geometric sequences $(1,\bar u_i,\bar u_i^2,\ldots)$. A linear combination is the Taylor coefficient sequence of
```math
 f(z)=A(z)/J(z),\quad \deg A\lt d,\quad
 J(z)=\prod_j(1-\bar u_j z),\quad B(z)=\prod_j(z-u_j)/J(z).
```
Define $g(z)=z^{d-1}\overline{A(1/\bar z)}/J(z)$. Direct substitution gives $f(z)=B(z)z^{-1}\overline{g(1/\bar z)}$ and $`\|g\|_2=\|f\|_2`$ on the unit circle. Write $`v=e^{1/(2s_*)}`$. All poles of $f$ and $g$ are outside $|z|\le v$. Parseval on that circle and contraction of the Taylor norm at radius $1/v$ imply
```math
 \sum_{k\ge N}|[z^k]f|^2
 \le v^{-2N-2}\max_{|z|=1}|B(vz)|^2\,\|f\|_2^2 .
```
For $|z|=1$ and any $u=u_j$, one has $|1-v\bar u z|\ge |1-\bar u z|/2$. Indeed $1-v|u|\ge(1-|u|)/2$ since $|u|\le v^{-2}$, and the angular term in the square increases with $v$. Subtracting the two squared moduli gives
```math
 \ln\left|\frac{vz-u}{1-v\bar u z}\right|
 \le \frac{2(v^2-1)(1-|u|^2)}{|1-\bar u z|^2}.
```
Since $`v^2-1\le(e-1)/s_*`$, the whole boundary product has log modulus at most $`4L(s)/s_*`$. Under the condition in (2) the tail fraction is at most $`e^{-N/(2s_*)}`$. Every finite Gram form therefore retains at least $`1-e^{-N/(2s_*)}`$ of the corresponding infinite form, giving at least its $`d`$th power in the determinant ratio. The identical Vandermonde normalization cancels. This proves (2) for distinct roots. All determinant and finite product expressions are continuous. Repeated roots follow by approximation, using the tail bound before imposing $16L(s)\le N$ to include the equality case.

To obtain (1), the Poisson kernel at $u_j$ is at most four times that at $\rho u_j$: $|1-\rho\bar u_j z|\le2|1-\bar u_jz|$ because $|u_j|\le\rho$, and the new numerator is larger. Fourier expansion and Cauchy–Schwarz now give
```math
 L(s)\le4\left(d+2\sum_{k\ge1}\rho^{2k}|p_k|\right)
 \le4\big(d+s_*\sqrt{E(s)}\big).
```
Here $2(\sum_{k\ge1}k\rho^{2k})^{1/2}=1/\sinh(1/s)\le s$. Choose $s\le\sqrt N$ where $E(s)=\min(E(\sqrt N),N/16384)$, using continuity, monotonicity and $E(0+)=0$. The zero-energy case follows from the constant alternant term directly. Then $`16L(s)\le64(d+s_*\sqrt{E(s)})\le N`$. Apply (2) and $\ln(1-y)\ge-2y$ for $0\le y\le1/2$. This proves (1).

## A cluster test and the remaining frequencies

For an angle $\phi$, let $K$ be the number of roots $b_j$ on the unit circle whose arguments lie within $1/\sqrt N$ radians of $\phi$. At $s=\sqrt N$ these roots each contribute at least $c\sqrt N$ to the Poisson kernel sum there, with an absolute $c>0$, since $1-\rho\asymp1/\sqrt N$. Hence
```math
                  K\le C\big(d/\sqrt N+\sqrt{E(\sqrt N)}\big).
```
At factorial width, $d/\sqrt N=o(\sqrt N)$. Consequently any one arc of this length containing at least $\delta\sqrt N$ roots for fixed $\delta>0$ already gives an exponential determinant by (1). If $h=o(1)$ and $E(N)=o(N)$, the unconditional upper bound in (2) instead gives $\ln\det H_m=o(N)$. These statements isolate a necessary trace condition at the square-root cutoff and a sufficient smallness condition at the full cutoff. Establishing a uniform positive lower rate for the integer inputs remains open.

## A prescribed trace contribution at the actual coefficient cutoff

Fix any $\gamma>0$. There are integer inputs to the factorial determinant problem with the same fixed positive measure and with
```math
                \lim \frac{\ln\det H_m-2mh}{N}=\gamma.                  \tag{3}
```
They have a noncyclotomic pair of unit-circle roots. The additional term in (3) comes from repeated cyclotomic roots, which the coefficient formulation permits. This example distinguishes the trace contribution to the finite determinant from the underlying growth rate of an irreducible factor.

Use $P_0=X^4-X^3-X^2-X+1$. Its two trace values $X+X^{-1}$ solve $y^2-y-3=0$. The positive solution is greater than two, and the negative one is in $(-2,2)$. The latter cannot be the trace of a root of unity because it has a conjugate outside $[-2,2]$. Set $v=\lfloor\gamma\ln D/\ln\ln D\rfloor$, $t=\lfloor(d-4)/v\rfloor$ and $w=d-4-tv$. Use
```math
 R=(X^t-1)^vP_0 A_w,\qquad A_0=1,\qquad A_w=1+X^w\quad(w>0).
```
It has degree $d$, vanishes at one, and $`\|R\|_1\le10\cdot2^v=D^{o(1)}`$, which meets the prescribed cutoff. Its log measure is exactly $h=\ln M(P_0)$. Its off-diagonal autocorrelations have both signs. Indeed $R(1)=0$ forces a negative one, and an exclusively nonpositive list would force every unit-circle root to be a root of unity, by the weighted squared-difference identity.

Take $s=N/[256(v+w+5)]$. The $`t`$th roots of unity with multiplicity $v$ contribute a maximum of $vt(1+\rho^t)/(1-\rho^t)\le vt+2vs$ to the Poisson kernel sum. This follows by summing its Fourier series on the grid. The remaining $w+4$ roots each contribute at most $1+2s$. Hence $16 L(s)\le N$ for all sufficiently large $D$. Here $s/d\to\infty$ and $s\le N$, so (2) determines the log determinant up to $o(N)$.

The grid alone has power trace $vt$ at multiples of $t$ and zero elsewhere. Its energy is exactly
```math
                         v^2t\left[-\ln(1-e^{-2t/s})\right].
```
We have $vt\sim D$ and $s/t\asymp\ln D$, so the bracket equals $\ln\ln D+O(1)$ and this energy is $(\gamma+o(1))N$. The remaining roots have energy at most $(w+4)^2[-\ln(1-e^{-2/s})]=o(N)$. Cauchy–Schwarz in the weighted sum of power traces bounds the absolute cross term by twice the geometric mean of these two energies. This proves (3).

There is a comparison at precisely the same degree and measure. Replace $(X^t-1)^v$ by $X^{vt}-1$, leaving the other factors untouched. The two inputs have identical reflected power traces for every $1\le k<t$, since both grids have trace zero there. For the new input the grid energy at the same $s$ is $vt[-\ln(1-e^{-2vt/s})]=o(N)$. The other factors still contribute $o(N)$, and $2md/s=o(N)$. The upper bound in (2) and $Z_m(b)\ge1$ now imply $\ln\det H_m=2mh+o(N)$. In particular equal traces up to order $t-1\asymp D\ln\ln D/\ln D$ can coexist with a difference $(\gamma+o(1))N$ between the log determinants. The example concerns the full integer coefficient class, and makes no assertion about a restriction to irreducible factors.
