# The covering obstruction for a contraction of a binary word

## A bound up to the last price

Let $p$ be an $n$-bit prime, $x$ of order at least $n$ modulo $p$, $`A_v`$ the binary readings of the first $v$ powers beginning at one, $`A=A_n`$, $`S=\ln|A|`$ and $s=S/n$. Write $P=\ln p$. Let $k$ be the codimension of the [ordinary minimizer at the original width](the-recurrences-controlling-all-digit-counts-and-coverage-at-one-prime.md#two-quantities-from-the-same-finite-list). Write $`b_v`$ for the least digit cap filling the prime field in $v$ sites and $`\mu_v`$ for the Kannan–Lovász volume obstruction of the $v$-cube modulo the relation lattice $`\Lambda_v`$ at $x$.

Fix $\kappa\ge0$, $\epsilon>0$ and $\nu>0$. All constants below may depend on these. Consider integers $q,J\ge1$ and $0\le m\le\kappa n$ with

~~~math
          q/J\ge 1+\kappa+\epsilon .
~~~

Suppose that, except for at most $`|A|^{1-\nu}`$ distinct $a\in A$,

~~~math
                 qa\in z+J A_{n+m}
~~~

for a fixed translate $z$. The same test can use the extension $[-m,n)$ at the other end.

**Theorem.** There is an integer $C$ depending only on the fixed parameters such that for $s$ sufficiently small and $n$ sufficiently large,

~~~math
 \boxed{\displaystyle
   q\gg\mu_{Cn},\qquad b_{Cn}\ll q\ln(2k),\qquad
   \ln q\ge \frac{\ln p-O(S)}k .}                                   \tag{1}
~~~

In particular this applies even with $q$ growing. At fixed $q,J$, every extension ratio bounded strictly below $q/J-1$ forces $S\gg n$. The coefficient of $\ln p$ in the last estimate is one. If $q$ is small relative to the volume obstruction at the longer width, the test must fail on more than the stated number of elements.

The input from [moving windows](a-linear-extension-from-reversal-and-moving-windows.md) is reversal symmetry. We change the metric of the projected relations so that the Gaussian test works at a constant factor below the covering obstruction, including in small dimension.

## A reversible projection at a prescribed price

Use the [weighted costs and notation](the-recurrences-controlling-all-digit-counts-and-coverage-at-one-prime.md#weighted-cost-on-the-modular-kernel) $`C_t(v)`$ at $t\ge u=\ln\sqrt2$. Let $a$ be the first price with $`C_a(Cn)=P`$. This price exists and

~~~math
       a\ge u+\frac{P-C_u(Cn)}{k},\qquad C_u(Cn)\le C C_u(n)=O_C(S),
             \qquad \ln\mu_{Cn}\le a+1/2 .                            \tag{2}
~~~

In fact concavity gives the middle inequality. The greatest-rank weighted optimizer at $u$ in $Cn$ sites has codimension at most $k$ by containment of all translates of the ordinary optimizer at $n$, using one independent top coordinate per new site. Testing it at $a$ gives the first inequality. The last follows from [the projection formula (9) and comparison (3)](the-recurrences-controlling-all-digit-counts-and-coverage-at-one-prime.md#from-a-price-to-a-covering-obstruction), which apply at every width.

Take $C$ sufficiently large depending on the fixed parameters and $t=a-1>u$, for small $s$. For every $n\le v\le Cn$, $`C_t(v)\le C_t(Cn)<P`$. The greatest-rank optimizer $`R_v`$ is nonzero, has codimension in $[1,k]$ and contains the translates just described. Its two translates lie in $`R_{v+1}`$ by weighted submodularity. The codimensions are nonincreasing by the active last coordinate. Thus at some $`(C-1)n\le N<Cn`$ the codimensions at $N,N+1$ agree, say at $r$.

As in the [consecutive dimension argument](the-recurrences-controlling-all-digit-counts-and-coverage-at-one-prime.md#moving-backwards-from-the-original-width), $`R_N`$ spans precisely the fitting multiples of a polynomial $F$ of degree $r$, since the space plus its shift has dimension just one larger. Both ends are active. The containment of the original optimizer gives $F\mid G$ with monic normalization, where $G$ is its gcd at $n$. Thus $F(0)=\pm1$ and $\ln M(F)\le\ln M(G)\le s$. By [Smyth's theorem](https://doi.org/10.1112/blms/3.2.169) and reciprocity up to sign of the cyclotomic factors, the row span of $`R_N`$ is invariant under reversal.

Let $E$ be orthogonal projection off $`R_N`$ in orthonormal coordinates. Its columns are all nonzero by the end coefficients of $F$, since no monomial is divisible by $F$. Let $`w_i`$ be the minimizing weights for $`\mathcal H_N(R_N)`$, and set

~~~math
 B=E\,\mathrm{diag}(1/w_i)E^{\mathsf T},\qquad
 Y=B^{-1/2}E,\qquad Ye_i=w_i u_i .
~~~

The [Lewis identities](one-metric-for-all-alphabets-and-all-images.md#the-common-metric) give

~~~math
   \|u_i\|_2=1,\qquad \sum_i w_i u_i u_i^{\mathsf T}=I_r,\qquad
   \sum_i w_i=r,\qquad w_i=w_{N-1-i}.                               \tag{3}
~~~

For symmetry, the function minimized in the variables $`\ln w_i`$ is strictly convex by Cauchy–Binet (a log sum of exponentials plus a linear function and a strictly convex sum of exponentials). Thus the reversing permutation preserves its unique minimum.

The lattice $`\Gamma=Y\Lambda_N`$ has every rank-$`h`$ sublattice of covolume at least $e^{th}$. Indeed add lifts of a basis to $`R_N`$ and keep the old weights as a trial. The change in the weighted objective at those weights is the log covolume of the added rows projected off the old ones in the metric $`\mathrm{diag}(w_i)`$, minus $th$. This change must be nonnegative. The projected metric is exactly that of $Y$, since

~~~math
   \min_{Ez=Ef}\ \sum_i w_i z_i^2
      =(Ef)^{\mathsf T} B^{-1}(Ef)=\|Yf\|_2^2
~~~

by constrained least squares.

## Testing the contraction in this metric

It suffices to use the extension on the right, as replacing $x$ by $x^{-1}$ reverses each word after common scaling and reflects the lattices. By the [opposite completions argument](one-sided-extra-powers-in-an-affine-cover-of-binary-sums.md#from-almost-all-to-an-exact-inclusion), choose a fixed $h$ sufficiently large that

~~~math
       Q=2q(h-1),\qquad D=2hJ,\qquad
       Q\cdot A\subseteq z_1+D A_{n+m},\qquad
       (1+\kappa)D/Q\le1-\eta
~~~

for a fixed $\eta>0$. The number of parts $h$ is independent of $q,J$. Here $Q\cdot A$ denotes scalar multiplication.

Suppose $Q\le \xi e^t$ for a sufficiently small fixed $\xi>0$. For $`\mathcal B=\{\gamma\in\Gamma:\|\gamma\|_2\le 2Q\sqrt r\}`$, the [Gaussian lattice bound (2)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#a-gaussian-bound-relative-to-the-integer-lattice) on $e^{-t}\Gamma$ at scale $\sqrt\xi$ gives

~~~math
            \ln|\mathcal B|
                  \le 2\xi r-r\ln(1-e^{-c/\xi})=O(\xi r).
~~~

For a standard Gaussian $g$ in $\mathbb R^r$,

~~~math
   \mathbb E\max_{\gamma\in\mathcal B}\langle g,\gamma\rangle
        \le 2Q\sqrt{2r\ln|\mathcal B|}\ll Qr\sqrt\xi .
~~~

Take $K=N-n-m$, $0\le j\le K$, $`I_j=[j,j+n)`$ and $`E_j=[j+n,j+n+m)`$. On $`I_j`$ take opposite binary words whose difference realizes the width in direction $Y^{\mathsf T}g$. Apply the inclusion scaled by $x^j$ to both and subtract. The resulting error is $Yf$ with $`f\in\Lambda_N`$ and $`\|f\|_\infty\le Q+D\le 2Q`$. It lies in $\mathcal B$ by (3) and Cauchy–Schwarz. The output difference has digits bounded by $D$ on $`I_j\cup E_j`$. Taking expectations, using $`\mathbb E|\langle g,Ye_i\rangle|=\sqrt{2/\pi}\,w_i`$ and putting $\theta=D/Q$, gives

~~~math
          (1-\theta)\sum_{i\in I_j}w_i-\theta\sum_{i\in E_j}w_i
                                      \ll r\sqrt\xi .                \tag{4}
~~~

Here are details of the summation so the constants in (4) can be used at fixed $\xi$. Weight window $j$ by $`v_j=1-j/K`$ and add weight $\beta n$ at $j=0$, with $\beta=\eta/16$. Extend $`v_i`$ by zero for $i>K$. Before the extra weight, every site $i\ge n$ has coefficient at least

~~~math
      ((1-\theta)n-\theta m)v_i-\theta m(n+m)/K
          \ge \eta n v_i-\kappa(1+\kappa)n^2/K .
~~~

Indeed the input starts give $n$ terms no smaller than $`v_i`$ after zero extension, and each of the at most $m$ extra starts costs at most $`v_i+(n+m)/K`$. Choose $C$ so large that the error is at most $\eta\beta n/4$, that $`v_i\ge1/3`$ on the first half and that $`E_0`$ lies there. On $[0,n)$ the extra weight gives at least $\eta\beta n$ without any loss. From $n$ to the midpoint the coefficient is at least $\eta n/3-\eta\beta n/4-\beta n$. In the second half it is at least $-\eta\beta n/4$. Pairing by (3) gives a total at least $`c_\eta n r`$ for some $`c_\eta>0`$. This contradicts (4) since the window weights sum to $`O_C(n)`$ and $\xi$ can be taken small after $C$ is fixed.

Thus $q\gg e^a$ and (2) gives both lower estimates in (1), using $k=O(S)$ to absorb additive constants. The bound on $`b_{Cn}`$ follows by the [covering argument (11)](the-recurrences-controlling-all-digit-counts-and-coverage-at-one-prime.md#covering-all-residues) at width $Cn$, first projecting off the ordinary optimizer there. Its codimension is at most $k$ by ordinary shift inclusion. This completes (1).

The proof needs the stated affine containment. It does not establish that such a contraction must exist for every multiplier.
