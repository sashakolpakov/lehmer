# Counting adjacent windows before an unsigned power walk leaves a thin annulus

At an odd prime $p$, let $n=\lceil\log_2p\rceil$, $e_p(a)=\exp(2\pi i a/p)$, and $\Phi_x(h)=n^{-1}\sum_{0\le j<n} e_p(hx^j)$. Call $x$ eligible if its multiplicative order exceeds $2n^2$. Use tolerances $\delta=\delta_n$ with
```math
       \frac{1}{n^A}\le\delta_n\le\frac{1}{20n\ln n}                         \tag{1}
```
for some fixed $A>1$ and all sufficiently large $n$. This includes $\delta_n=n^{-1-\epsilon}$ for every fixed $\epsilon>0$. A window escapes at $t$ if $|\Phi_x(hx^t)|<1-\delta$. Let $K_p$ be the least $k$ such that the prescribed times $0,n-1,\ldots,(k-1)(n-1)$ give an escape for every eligible $x$ and every $h\ne0$. Let $B_p$ be the least last time with the same property when **all** starting times from zero through $B_p$ are used.

Put $F(v)=(\ln v/\ln\ln v)^3$ for large $v$, and let $\mathcal D$ be the liminf of $F(\deg\alpha)\ln M(\alpha)$ over nontorsion algebraic units of degree tending to infinity. Then
```math
 \limsup_{p\to\infty}\frac{K_p}{F(n)}
   =\limsup_{p\to\infty}\frac{B_p}{nF(n)}
   =\frac{\ln2}{\mathcal D}\le\frac{4\ln2}{9}.                              \tag{2}
```
Use zero for the quotient at $\mathcal D=\infty$. Bounded $K_p$, and separately $B_p=O(n)$, are each equivalent to Lehmer's conjecture. The single common endpoint of consecutive prescribed windows supplies every first difference in their union. No choice of times depends on a multiplier or a prime beyond the length $n$. At the wider tolerance $1/n$ a deterministic filtered-minor argument gives the same sharp asymptotic with 1024 shared sites, and random delays give sparse tests under a power-order cutoff. [Deterministic wide-annulus theorem](forcing-an-integer-recurrence-from-consecutive-unsigned-walk-windows.md) [Sparse tests at tolerance $1/n$](testing-original-power-walks-by-shared-times-on-their-own-orbits.md) · [Arithmetic constant and degree-scale reductions](../2026-12-12/the-dobrowolski-constant-in-long-ordinary-words-at-every-prime.md)

## An exact recurrence from one run of surviving windows

Suppose the first $k$ prescribed windows survive for the same $(x,h)$, where $4\le k\le n$. Put $g=(x-1)h\ne0$, $N=k(n-1)$ and $v_j=[gx^j]_p/p$ for $0\le j<N$, using centered representatives. On one window write $z_i=e_p(hx^{t+i})$ and $w=n^{-1}\sum_i z_i$. The squared chord between $z_{i+1}$ and $z_i$ is at least $16v_{t+i}^2$. Summing the upper bound $2(|z_i-w|^2+|z_{i+1}-w|^2)$ gives
```math
   \sum_{i=0}^{n-2}v_{t+i}^2\le\frac n4(1-|w|^2)\le\frac{n\delta}{2}.
```
Every interval of $n+1$ sites in the difference list meets at most three such blocks. Its squared norm is at most $E=3n\delta/2$.

Take independent fair bits $U_i$ for $0\le i\le n$. For every fitting shift $j$, Hoeffding's inequality gives
```math
  \Pr\left\{\left|\sum_{i=0}^n(U_i-1/2)v_{j+i}\right|\ge1/2\right\}
   \le 2\exp[-1/(2E)] .
```
The probability of a violation among at most $n^2$ shifts is $o(1)$ by (1). More than half of the $2^{n+1}$ words therefore obey all the strict inequalities. Two of them agree on evaluation at $x$ modulo $p$. Their nonzero signed difference polynomial $D$ annihilates the list at every fitting shift over the reals: its evaluation on the normalized phases is an integer of absolute value less than one.

The difference words could have matching initial or final digits. Remove their outer zero coefficients, change the overall sign to obtain a monic unit polynomial $D_0$, and trim the corresponding positions from the two ends of the phase list. If the original words have $a$ matching digits at the left and $b$ at the right, the remaining list starts at $a$, has length $N'=N-a-b$, and the degree of $D_0$ is $m=n-a-b$. Every shift of the shortened polynomial on this remaining list is covered. Extend it bilaterally by this recurrence and take its minimal monic rational recurrence $R$ of degree $r$. It divides $D_0$ and has integral coefficients and unit constant term. It has positive degree since the phases are nonzero. Evaluating its first recurrence modulo $p$ shows $R(x)=0$. The estimate
```math
 N'-2r+1=N-n+m-2r+1\ge N-2n+1
```
absorbs both trimmed ends. This trimming is relevant because the choice of words controlled only the shifts where their full length fits.

For the leading $r$ by $r$ integer Hankel matrix $U$ of the shortened list $p v_j$, let $V$ be its translate by $s=N'-2r+1$. In the determinant pencil $\det(YU-V)$, each mixed determinant is divisible by $p^{r-1}$ since its columns reduce into one line modulo $p$. The matrix $U$ is invertible by minimality, and $V=T^sU$ for the companion shift $T$. The monic polynomial $\det(YI-T^s)$ has integral coefficients and Mahler measure $M(R)^s$. The divisibility includes the leading coefficient $\det U$, giving $M(R)^s\le M(p^{1-r}\det(YU-V))$. Every column of $U,V$ has Euclidean norm at most $p\sqrt E$ by the local energy estimate. Hadamard's inequality on the unit circle yields
```math
                    M(R)^{N'-2r+1}\le p(2\sqrt E)^r \lt p.                      \tag{3}
```
[Integer Hankel-pencil argument](../../solved-conjectures/research/lehmer-mahler-measure/recovering-a-common-integer-recurrence-from-one-narrow-orbit.md#one-survivor-supplies-the-polynomial)

Choose an irreducible factor $P$ of $R$ vanishing at $x$ modulo $p$. If $P$ were cyclotomic of index $q$, the order of $x$ would divide $q$. But $\varphi(q)\ge\sqrt{q/2}>n$, by the prime-power formula, while $\deg P\le n$. Thus the survivor forces a nontorsion unit of degree at most $n$ with
```math
              \big(k(n-1)-2n+1\big)\ln M(P)<\ln p.                           \tag{4}
```
For each $D_1<\mathcal D$ all such units eventually satisfy $\ln M(P)\ge D_1/F(n)$: use the definition at growing degree and Northcott finiteness at bounded degree. Equations (3)–(4) give the upper bounds in (2). Under a uniform positive Mahler gap, (4) bounds $K_p$ absolutely.

## Simultaneous lower estimates

At any reduction of a degree-$`d`$ unit of log measure $H$, the support of sums of $s$ independently sampled original powers within width $m$ has size at most $\exp(mH+d\ln(2+4s))$, by counting the algebraic integers in the embedding box before reduction. Hence the Fourier moment of order $2s$ of the uniform step law is at least $\exp(-mH-d\ln(2+4s))$, by the collision inequality. [Norm packing on sums with replacement](a-fixed-time-return-for-the-unsigned-walk-on-the-original-powers.md)

First set $m=n$ and $s=\lceil n/\delta\rceil$. For any $k$ nonzero frequency multipliers, the normalized mean of the product of their $2s$-power moments is at least $\exp(-k(nH+d\ln(2+4s)))$: their Fourier coefficients are nonnegative and their constant coefficients multiply. The zero frequency contributes $1/p$, and outside the simultaneous annuli the product is at most $e^{-2n}$. At degree-scale eligible reductions with $\ln p=d(\ln d)^4+O(1)$ along a sequence attaining finite $\mathcal D$, we have $F(d)\sim F(n)$ and $d\ln n=o(n/F(n))$. Hence whenever $v\mathcal D<\ln2$ and $k\le vF(n)$, the product lower bound exceeds $1/p+e^{-2n}$. Some nonzero frequency survives even an unrestricted list of $k$ multipliers. For a fixed source it suffices that $kH<\ln2$. Positive-density eligible reductions exist for every fixed nontorsion unit. [Degree-scale prime supply and fixed-source order sieve](testing-original-power-walks-by-shared-times-on-their-own-orbits.md#reductions-with-high-order-and-a-lower-bound-for-all-times)

For the last starting time, set $m=n+B$, and take $s=\lceil m/\delta\rceil$. A long phase sum of modulus at least $m-n\delta$ leaves modulus at least $n(1-\delta)$ on every subwindow. Away from this long annulus the $2s$-power moment integrand is at most $e^{-2n}$. The preceding packing bound therefore supplies such a nonzero frequency when $mH+d\ln(2+4s)<\ln p$ with a margin tending to infinity. Take $B=\lfloor vnF(n)\rfloor$ at the degree-scale reductions for $v\mathcal D<\ln2$; at a fixed source one may take any $B=\lfloor vn\rfloor$ with $(1+v)H<\ln2$. These statements prove the lower bounds in (2) and the bounded-scale equivalences.

## Disjoint blocks and an exact last width for a fixed unit

Fix an irreducible nontorsion unit polynomial $P$ of degree $d$, with $H=\ln M(P)$ and $u$ roots on the unit circle. Here it suffices that $n\delta\to0$ and $\ln(1/\delta)=o(n)$. At every sufficiently large reducing prime and **every** root of $P$, the least number of arbitrary tests is precisely $k_P=\lceil\ln(2)/H\rceil$, and the fully disjoint windows at $0,n,\ldots,(k_P-1)n$ suffice. When $H<\ln2$ the least last start for all windows at that root satisfies
```math
       B_{p,x}=\frac{\ln p+(d/2)\ln(n\delta)-(u/2)\ln\ln p}{H}
                       -n+O_P(1).                                             \tag{5}
```
In particular $\delta=n^{-2}$ subtracts $(d+u)\ln\ln p/2$ in the numerator. There is no density exception in any signature.

To see this, take one surviving window and let $\theta$ be its mean direction in turns. Lift the phases as $\theta+\epsilon_i$ modulo one, with $|\epsilon_i|\le1/2$. Chord distance to the unit vector in the mean direction gives $\sum_i\epsilon_i^2\le n\delta/8$. Every fitting sum $P(1)\theta+\sum_jP_j\epsilon_{i+j}$ is an integer. Since $`\|P\|_2\sqrt{n\delta/8}\to0`$, these integers equal a common $\ell$. Squaring and summing over the $n-d$ shifts gives
```math
        (n-d)|\ell-P(1)\theta|^2
            \le \|P\|_1^2\sum_i\epsilon_i^2=O_P(n\delta).
```
Thus $g=P(1)h\ne0\pmod p$ satisfies $`\sum_{i<n}\|gx^{t+i}/p\|^2=O_P(n\delta)`$ on the entire window. The same multiplier works on all windows, independently of their individual mean directions. This covers the gaps that taking first differences of disjoint blocks would leave.

Let $W_m$ be the least squared phase energy on the first $m$ positions over nonzero characters. On a union of a bounded number of surviving length-$`n`$ windows, covering every site, the preceding argument gives $W_m=O_P(n\delta)$. Conversely, $W_m\le n\delta/(2\pi^2)$ supplies a nonzero character surviving every subwindow by the real-part bound. At energies tending to zero the recurrence has zero carries in all signatures. The unwrapped lattice minimum is comparable to $(e^{mH}m^{u/2}/p)^{2/d}$ with constants depending only on $P$. In particular if $m=k_P n$, then $k_P H>\ln2$ implies that the union of those disjoint windows cannot survive. Strictness follows because $M(P)$ is an algebraic unit, and none of its positive integer powers equals two. The earlier moment lower bound with fixed $d$ excludes any smaller number of arbitrary tests. [Unwrapped lattice minimum and the small-energy equality](the-last-width-with-a-large-binary-fourier-coefficient-at-every-reducing-prime.md#when-reduction-modulo-one-can-save-energy)

For $H<\ln2$ this bounds $m=n+B_{p,x}$ by $O_P(n)$. Cover any such width $m\ge n$ by $\lceil m/n\rceil$ windows, allowing the last to overlap. The two energy implications put the transition at $mH+(u/2)\ln m=\ln p+(d/2)\ln(n\delta)+O_P(1)$. Here $m\asymp_P\ln p$ and $\ln(1/\delta)=o(n)$, so solving gives (5). These fixed-polynomial conclusions allow the original tolerance $c_P/n$ also when $c_P>0$ is chosen sufficiently small in terms of $P$; choose it to keep the recurrence carries zero on one window and the total energy below $`\|P\|_2^{-2}`$ on the bounded covering. For $M(P)<2$ a separate bilateral energy argument gives the original $1/n$ tolerance and the exact last width in every signature. [The original-radius fixed-source theorem](a-mahler-lower-bound-for-homoclinic-energy-at-the-original-window-radius.md) Neither window escape by itself nor the sharper fixed-source location establishes exponential binary support at the original width.
