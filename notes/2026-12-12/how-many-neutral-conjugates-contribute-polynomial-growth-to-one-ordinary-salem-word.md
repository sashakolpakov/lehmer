# How many neutral conjugates contribute polynomial growth to one ordinary Salem word

Let $K_n(\lambda)$ count the ordinary binary sums on the first $n$ powers of a Salem number $\lambda$, and put $H=\log\lambda$. For every fixed $0<\kappa<\log2$, choose the largest odd integer $s\le\kappa/H$. When $H$ is sufficiently small in terms of $\kappa$, there is a constant $\delta_\kappa>0$ such that, at every width $n\ge s$ with $l=\lfloor n/s\rfloor$,
```math
       K_n(\lambda)\ge
         \delta_\kappa^s e^{(l-1)sH}l^{s-1}.                           \tag{1}
```
Consequently along any sequence of Salem numbers with $H\to0$ and widths with $nH\to\infty$,
```math
     \liminf\frac{H(\log K_n(\lambda)-nH)}{\log(nH)}\ge\log2.         \tag{2}
```
More generally, for every fixed number $r$ of expanding conjugates, the same normalized limit inferior is bounded below by a positive constant depending only on $r$ for reciprocal units, as shown in (4). The same positions supply the entire factor $e^{nH-O(1)}$ and a polynomial in width whose exponent is asymptotic to $\kappa/H$. For the fixed degree-ten Lehmer Salem number $\lambda_0$, an explicit calculation below gives $K_n(\lambda_0)\ge 10^{-8}n^2\lambda_0^n$ for every $n\ge6$.

## Choosing compact conjugates close to a regular polygon

Write $d=\deg\lambda$. The discrepancy of the arguments of its $d-2$ compact conjugates, with full-circle length normalized to one, is $D\ll\log(2d)/\sqrt d$ when $H\le1$. It follows by bounding their logarithmic energy from the full polynomial's nonzero integral discriminant and applying the Erdős–Turán inequality. Dobrowolski's bound gives $1/H\ll(\log(3d)/\log\log(3d))^3$. Thus $s^2D\to0$. Choose a compact conjugate with argument within $2D$ of $j/s$ for each $1\le j\le (s-1)/2$, and use its complex conjugate for $s-j$. The intervals are disjoint and each has normalized length greater than the discrepancy. Place the real root $\lambda$ at index zero. [Discriminant proof of the discrepancy estimate](../../solved-conjectures/research/lehmer-mahler-measure/compact-fourier-sampling-and-powered-angular-discrepancy-for-salem-numbers.md#an-effective-discrepancy-estimate-from-the-discriminant) · [Dobrowolski's estimate](https://doi.org/10.4064/aa-34-4-391-401)

In the resulting real $s$-dimensional space, consisting of one real coordinate and $(s-1)/2$ complex coordinates, let $B$ multiply by the selected conjugates. Write $v$ for their common input vector of ones. The first $s$ vectors $B^jv$ form a real basis. In that basis let $T$ represent $B^s$. The norm below is its maximum absolute row sum.

Let $V$ be the complex Vandermonde evaluation matrix for the selected conjugates, with column indices $0\le j<s$. Replace the compact entries by the exact corresponding $s$-th roots to obtain $V_0$. Let $F$ be the unnormalized Fourier matrix, $a=(1,\lambda,\ldots,\lambda^{s-1})$ and $S=\sum_j a_j$. Then $V_0=F+e_0(a-\mathbf1)^\top$, interpreting $a,\mathbf1$ as columns in this formula. Since $F^{-1}e_0=\mathbf1/s$ and $`\|F^{-1}\|_\infty=1`$, the rank-one inverse formula gives
```math
 \|V_0^{-1}\|_\infty\le
  1+S^{-1}\|(a-\mathbf1)^\top F^{-1}\|_1\le2,\qquad
 V_0^{-1}e_0=\mathbf1/S.
```
For the ideal grid the diagonal matrix of the $s$-th powers is $D_0=I+(e^{sH}-1)e_0e_0^\top$. In the coefficient basis its action is
```math
           T_0=I+(e^{sH}-1)\mathbf1 a^\top/S,
           \qquad \|T_0\|_\infty=e^{sH}.
```
If $D_1$ is the actual diagonal matrix of the $s$-th powers, the entrywise phase bounds give $`\|V-V_0\|_\infty=O(s^2D)`$, $`\|D_1-D_0\|_\infty=O(sD)`$ and $`\|V\|_\infty\le2s`$. In particular the inverse of $V$ has bounded norm. In $T=V^{-1}D_1V$ the contribution of $D_1-D_0$ is $O(s^2 D)$. The remaining matrix is $T_0$ conjugated by $V_0^{-1}V=I+O(s^2 D)$ in the same matrix norm. Hence $`\|T\|_\infty\le e^{sH}+o(1)`$. The coefficient matrix is real by the conjugate pairing. Fix $\delta_\kappa=(2-e^\kappa)/2$ so that $`\|T\|_\infty+\delta_\kappa\le2`$ for all sufficiently small $H$.

## Rounding whole blocks while retaining all the directions

Write $C=[-1,1]^s$ in the coefficient basis. One block of $s$ signed binary digits supplies every corner of $C$. More generally, suppose $`\|T\|_\infty+\delta\le2`$ and $0<\delta\le1$. Every point of $\delta\sum_{i<l} T^i C$ is a signed endpoint at width $ls$ plus a point of $C$. Indeed process the blocks from the highest toward the lowest. If the current error is in $C$, its image under $T$, added to the next desired coefficient in $\delta C$, lies in $2C$. Rounding each coordinate to the nearest sign leaves an error in $C$. Start at zero and apply this rule at each block. Signs and ordinary bits have the same support cardinality by affine rescaling.

It follows by covering volume that
```math
    K_{ls}(\lambda)\ge
      \delta^s\frac{\mathop{\mathrm{vol}}(\sum_{i\lt l}T^i C)}
                         {\mathop{\mathrm{vol}}(C)}
      \ge \delta^s\left(\sum_{i\lt l}e^{isH}\right) l^{s-1}.              \tag{3}
```
For the last inequality one may work in embedding coordinates, where $T$ acts by similarities on its line and planes. For any full-dimensional convex body $C$, the volume of this sum divided by that of $C$ is at least the product, over the real dimensions, of the geometric sums of the eigenvalue moduli. The compact directions all have modulus one. Bound the expanding sum by its last term and use monotonicity of the count in width. This proves (1). Since $sH\to\kappa$, one has $|nH-(l-1)sH|\le2\kappa$ and $\log l=\log(nH)+O_\kappa(1)$ for $nH\to\infty$. Multiply the logarithm of (1) by $H$, and then let the fixed $\kappa$ increase to $\log 2$. This proves (2). [Convex-body volume inequality for sums of simultaneous dilates](../../solved-conjectures/research/lehmer-mahler-measure/adaptive-doubling-of-power-zonotopes.md#lower-bound-from-the-conjugate-moduli)

At a selected prime multiplier whose width-$`n`$ ordinary partition has a Salem lift, all these inequalities hold for the actual $K_n(x)$. At the deterministic minimizer construction the lift has degree $d\le\log n$; its splitting and order tests do not specify that it is Salem. For every fixed Salem $\lambda<2$, all sufficiently large primes admitting a reduction preserve its binary partition up to $n=\lfloor\log_2p\rfloor$, by the bound $n^d\lambda^{n-1}<p$ on nonzero norms. [Exact partition at the selected multiplier](one-ordinary-multiplier-per-width-with-half-the-bits-in-each-block.md#what-a-short-minimizer-guarantees-at-full-width)

## A quadratic surplus at the fixed degree-ten Lehmer number

Take the root $\lambda_0>1$ of $X^{10}+X^9-X^7-X^6-X^5-X^4-X^3+X+1$ and the compact pair of trace $t$ in $(-0.584665,-0.584663)$. The trace polynomial is $R(Y)=Y^5+Y^4-5Y^3-5Y^2+4Y+3$, as follows on dividing the reciprocal polynomial by $X^5$ and setting $Y=X+X^{-1}$. It changes sign at the two displayed decimals. The real root satisfies $1.176280<\lambda_0<1.176282$ by the same sign test on its minimal polynomial. The three selected coordinates satisfy $X^3-(\lambda_0+t)X^2+(1+\lambda_0 t)X-\lambda_0=0$. Their one-step matrix in the basis $1,X,X^2$ is
```math
 C_0=\begin{pmatrix}
      0&0&\lambda_0\\1&0&-(1+\lambda_0t)\\0&1&\lambda_0+t
 \end{pmatrix}.
```
The row absolute sums of $C_0^3$ are bounded above by $1.918$, $1.989$, $1.644$ respectively. These bounds follow by interval multiplication on the rational intervals just given; the middle row has approximate entries $(-0.31227,0.99154,0.68412)$. Thus (3) applies with $s=3$ and $\delta=1/100$. For $l=\lfloor n/3\rfloor$ it gives $K_n(\lambda_0)\ge 10^{-6}\lambda_0^{3(l-1)}l^2$. At $n\ge6$ we have $l\ge n/4$ and $3(l-1)\ge n-5$, proving the stated $10^{-8}n^2\lambda_0^n$ bound. [Lehmer's polynomial and its conjugates](../2026-12-09/the-first-zeros-of-the-even-return-polynomial-at-high-order-multipliers.md)

## Retaining all expanding conjugates in bounded signature

Fix $r\ge1$. There are $c_r,C_r,H_r>0$ such that for every reciprocal unit of log measure $0<H\le H_r$ with at most $r$ expanding conjugates, counting both members of a nonreal pair, one has
```math
       \log K_n(\alpha)\ge nH+
                \frac{c_r}{H}\log(nH)-\frac{C_r}{H}\qquad(nH\ge1).     \tag{4}
```
Repeated or close arguments of the expanding eigenvalues are allowed. The Salem argument gives the explicit limiting coefficient in (2) when there is a single real expanding eigenvalue. In this section use $r$ for the actual number, taking the weakest constants over smaller counts.

**A block with neutral phases on a frequency grid.** Choose an integer $q$ divisible by $r$, sufficiently large depending only on $r$, and put $P=\lfloor1/(4qH)\rfloor$, $N=qP$. In the upper semicircle there is a closed arc of normalized length bounded below in terms of $r$, separated from the real axis and from all the expanding arguments by a distance $c'_r>0$. Use a smaller concentric arc $I$ so that a neighborhood of $I$ and of its reflection still have this separation. For each $P$-th root of unity with angle in $I$, choose one nearby compact conjugate and use its conjugate at the negative angle. Their number $k$ satisfies $c'_rP\le k\le P$. Indeed the angular discrepancy of a reciprocal unit of bounded measure is $D\ll\log(2d)/\sqrt d$ in degree $d$. The noncompact angles are the expanding angles and their reflections. The same arc count as before supplies choices within $2D$ of their target angles, and $N^2D=o(1)$ by Dobrowolski. [Angular discrepancy in every reciprocal signature](../../solved-conjectures/research/lehmer-mahler-measure/denominators-and-short-vectors-in-the-first-powers-of-a-reciprocal-trace.md#the-native-quadratic-form-on-low-powers)

In the selected real coordinates let $B$ again act by the conjugates. Write its column at time $j$ as $(a_j,b_j)$ for its expanding and compact parts. Write $b_j^0$ for the corresponding compact vector at the exact grid angles, so $b_{j+P}^0=b_j^0$. Let $E=\sum_{j<N}[-a_j,a_j]$, $W=\sum_{j<P}[-b_j^0,b_j^0]$ and $Z=\sum_{j<N}[-B^jv,B^jv]$. Here $v$ is the vector of ones. With the usual identification of conjugate pairs with real planes, $W$ contains a Euclidean ball of radius $c\sqrt P$ for an absolute $c>0$. Indeed for a neutral linear functional the first $P$ samples have squared norm comparable to $P$ times the squared norm of its Fourier coefficients by discrete orthogonality, and maximum at most $\sqrt{k}$ times the coefficient norm. Their absolute sum is consequently at least $cP/\sqrt{k}$ times that norm.

For $0\le j\le2N$ each $b_j-b_j^0$ has Euclidean norm $O(\sqrt P ND)$, hence belongs to $O(ND)W$. Replacing any $N$ continuous compact columns by their grid versions costs at most $O(N^2D)W$ for coefficients of modulus at most one. Similarly $B_0^N W\subset(1+o(1))W$ for the true compact action $B_0$, since $\zeta^N=1$ on the ideal grid. All small errors here tend to zero with $H$ at fixed $r,q$.

**Separation of expanding and neutral targets.** With an $r$-dependent constant independent of $q$, for all sufficiently small $H$ one has
```math
                       Z\supset c''_r(E\times qW).                      \tag{5}
```
First replace the compact columns by their grid versions. Apply a real functional and write $g_j$ for its expanding part, $h_j$ for its ideal periodic neutral part. Let $F(X)=\prod_i(X-\gamma_i)$ run over all expanding conjugates and let $L$ be the forward shift. Then $F(L)g=0$ and $`\|F\|_1\ll_r1`$. On the neutral band the reciprocal multiplier $1/F$ has an extension on the full circle with Fourier coefficients of absolute sum $O_r(1)$. Indeed multiply by a smooth cutoff equal to one on $I$ and its reflection, supported at distance $\gg_r1$ from expanding angles. The function and its first two derivatives are bounded in terms of $r$, since the roots have modulus at most $e^H$ and stay away from that support. Define the extension to be zero off the cutoff neighborhood and use integration by parts. The shifts of a periodic sequence preserve its absolute sum over one full period, so the bounded Fourier series, applied as a sum of shifts, gives

```math
                \sum_{j\lt P}|h_j|\ll_r\sum_{j\lt P}|F(L)h_j|.
```
At least $q-1$ periods fit among $0\le j<N-r$. There $F(L)h_j=F(L)(g+h)_j$. Therefore $q\sum_{j<P}|h_j|\ll_r\sum_{j<N}|g_j+h_j|$, and the triangle inequality gives the same upper bound for $\sum_{j<N}|g_j|$. This proves the product inclusion by support functions for the ideal compact columns. Restoring the actual columns changes its right-hand support comparison by at most $o(1)$ times the support function of $W$, which is absorbed in (5).

Two elementary expanding-coordinate estimates are also used: $a_j\in(C'_r/N)E$ for $j<N$, and $B_+^N E\subset C'_r E$ for the expanding action $B_+$. Both hold uniformly for $NH\le1/2$. The first follows by averaging the forward or backward recurrence for $B_+^t$ over $t\le(N-1)/(2r)$, where every other coordinate occurs at most $r$ times. For the second, on each residue class modulo $N/r$ the next $r$ values are combinations of the first $r$ with bounded coefficients by Cayley–Hamilton. The coefficient absolute sum of the characteristic polynomial at these strides is $\le2^re^{NH}$. Both assertions therefore hold even if expanding angles approach each other. [Explicit constants in the two support-function estimates](how-much-finite-binary-growth-exceeds-the-mahler-term-across-power-rows.md#a-quantitative-threshold-for-a-growing-number-of-expanding-conjugates)

**Rounding without paying one error per neutral coordinate per period.** To approximate any point of $Z$, start with its continuous coefficients on the $N$ sites in $[-1,1]$. Fix the $r$ expanding coordinates and the $P$ real sums of coefficients in the residue classes modulo $P$. Replace the coefficients by an extreme point of this slice of the cube. Among the fractional coordinates, the number beyond one per occupied fractional residue class is at most $r$. Otherwise the restricted constraint matrix has more columns than $r$ plus the number of those classes, giving a line through that extreme point in the slice. Round each fractional coordinate to the nearest sign.

The expanding error belongs to $C'_r(P+r)E/N\subset (2C'_r/q)E$ for $P\ge r$. On the ideal grid the change to the extreme point cost zero in neutral coordinates, and rounding costs at most $(r+1)W$: each residue contains at most $r+1$ fractional entries. The difference between the original continuous compact target and the rounded signs, compared at true and ideal phases, costs at most $O(N^2D)W$. The final simultaneous error consequently lies in
```math
                 R=((2C'_r/q)E)\times((r+2)W).
```
Choose $q$ sufficiently large in terms of the constants in (5) and the expanding-coordinate estimates. They give $R\subset Z/2$ and $B^N R\subset Z/2$, using $B_0^N W\subset2W$ for the latter. The choice is independent of $H$ because those constants were independent of $q$.

Each target in $\tfrac12\sum_{i<l}B^{iN}Z$ can now be rounded block by block from highest to lowest. Each new target is in $Z/2$, the incoming error is in $B^NR\subset Z/2$, and their sum admits the rounding just proved with error in $R$. Covering by the final errors, which all lie in $Z$, and using the volume inequality of (3) gives
```math
      K_{lN}(\alpha)\ge 2^{-r-k}e^{(l-1)NH}l^k.
```
Here all expanding directions are present, so their determinant contributes exactly $e^H$ per original step. For sufficiently small $H$, $1/8\le NH\le1/4$ and $c_r/H\le k\le C_r/H$. Taking $l=\lfloor n/N\rfloor$ and adjusting constants proves (4).

## The mass beyond any fixed number of expanding coordinates

In every reciprocal signature choose a conjugation-stable set $J$ of at most $r$ expanding conjugates, put $H_J=\sum_{\gamma\in J}\log|\gamma|$, and keep $H=\log M(\alpha)$. For fixed $r\ge1$ the argument of (4) gives
```math
             \log K_n(\alpha)\ge nH_J+
                \frac{c_r}{H}\log(nH)-\frac{C_r}{H}                    \tag{6}
```
for all sufficiently small $H$ and $nH\ge1$. It suffices to consider nonempty $J$, since any upper bound on the number of chosen places can be enlarged for the weaker empty-set assertion.

Use the true expanding block on $J$ and choose $I$ separated from the phases of $J$ and their reflections. Every arc of radius $d^{-1/4}$ around a target grid argument contains $\gg d^{3/4}$ conjugates, by the full angular discrepancy bound. At least half of these have modulus at least one: the involution $\gamma\mapsto1/\bar\gamma$ preserves the argument and takes every contracting conjugate to a distinct expanding one. At one such root the log modulus is $O(H d^{-3/4})$ since all positive log moduli sum to $H$. Use this root and its complex conjugate as the auxiliary pair. The grid arcs are disjoint for small $H$ by Dobrowolski. Up to time $2N$ the discrepancy per coordinate from the ideal periodic powers is now $O(N(d^{-1/4}+Hd^{-3/4}))$, whose product with $N$ still tends to zero. This preserves both the replacement estimates and the error propagation over a single block. Reapplying the same tracking at every join requires only those one-block estimates. In the volume ratio each auxiliary geometric sum is at least $l$, because these eigenvalues have modulus at least one. The determinant contribution of $J$ is $e^{H_J}$, which proves (6). An empty $J$ can also be treated by dropping all its constraints.

In particular, at the selected finite mark with $d\le\log n$, suppose $H\to0$ and $\log K_n(x)\le nH+Ad$ for fixed $A$. The native partition is exact, and $\log(nH)\sim\log n$ by Dobrowolski. Thus for every fixed $r$ and every such $J$,
```math
                        nH(H-H_J)\ge c'_r\log n
```
eventually. Here $Ad=o(H^{-1}\log n)$. This bounds the actual log measure that must lie outside any fixed collection of expanding places.

## What can be gained by repeating the row inequality

For a nontorsion unit of arbitrary signature, the independent-row packet bound at stride $g=ue$, where $e=[\mathbb Q(\alpha):\mathbb Q(\alpha^g)]$ and $ud\le n$, is $K_n(\alpha)\ge K_{\lfloor n/g\rfloor}(\alpha^g)^e ((1+u)/2)^d$. In a chain of such steps write $U=\prod u_j$, $E=\prod e_j$ and $G=UE$. At every step the degree is divided by the same factor that multiplies its number of independent row alphabets. The terminal degree term collected along the whole chain is consequently
```math
       d\sum_j\log((1+u_j)/2)\le d\log((1+U)/2).
```
This follows from $(1+a)(1+b)\le2(1+ab)$ for $a,b\ge1$. The terminal support term is $E\log K_{\lfloor n/G\rfloor}(\alpha^G)$, because the floors compose. Since $[\mathbb Q(\alpha):\mathbb Q(\alpha^G)]=E$, the single combined stride is eligible whenever the chain is: its final full-basis requirement is $\lfloor n/G\rfloor\ge d/E$. It gives at least the entire iterated certificate. In particular the row multipliers alone cannot repeatedly earn $d\log(1/H)$ at successive depths. Formula (3) above obtains its width-dependent gain by tracking actual neutral coordinates through block joins. [Independent-row packet bound, equation (3)](how-much-finite-binary-growth-exceeds-the-mahler-term-across-power-rows.md#combining-packets-on-the-original-positions)

At the selected input there is also a direct measure of what happens if one multiplies the support sizes of time blocks. Suppose its exact lift has $H\to0$ and degree $d\le\log n$. Partition the first $bt$ sites into $b=\lfloor n/t\rfloor$ blocks of length $t=\lceil d/H\rceil$ and draw an endpoint independently and uniformly from each block. Their ordered tuple has $K_t^b$ equally likely possibilities. For every fixed $0<\eta<1$, with probability at least $1-\exp[-(\eta+o(1))nH\log(1/H)]$ the observed sum comes from at least
```math
                       \exp[(1-\eta)nH\log(1/H)]
```
different ordered tuples of block endpoints, even with the leftover sites fixed at zero. These tuples count distinct values on each block before joining.

Indeed the $\lfloor t/d\rfloor$ consecutive power bases give $K_t\ge(1+\lfloor t/d\rfloor)^d\ge H^{-d}$ by counting independent sublists. The full native support is at most $(1+2n)^d e^{nH}$ by packing the embedding box with balls of radius $1/2$ in the maximum over embeddings: every nonzero difference has integral norm of magnitude at least one. At $d\le\log n$ Dobrowolski gives $bd=(1+o(1))nH$ and $d\log(1+2n)=o(nH)$. For a map on $K_t^b$ equally likely tuples with at most $K_n$ images, the probability of a fiber smaller than $T$ is at most $TK_n/K_t^b$. Substitute the claimed threshold. This estimate applies in every signature and requires only $H\to0$ at the selected input. [Power-basis sublist count](what-one-binary-partition-determines-about-its-algebraic-sources.md#how-many-different-minimal-polynomials-can-share-a-finite-partition)

These bounds permit $H\to0$. In particular, at the selected widths the polynomial gain in (2) can have logarithm $o(nH)$ while $H$ itself tends to zero. A positive absolute limit inferior of $n^{-1}\log K_n$ remains unproved.
