# How a short circular interval forces an integral unit recurrence

Let $X=\log p$, $m=\lfloor X/(2\log2)\rfloor$ and let $L_N(y)$ be the shortest circular interval containing a nonzero dilation of $1,y,\ldots,y^{N-1}$ in $\mathbb F_p$. Write $A_N=\log(p/L_N(y))$. Lehmer's conjecture is equivalent to the existence of $\epsilon>0$ for which

```math
          L_{3m}(y)/L_m(y)\ge(p/L_m(y))^\epsilon
```

at all sufficiently large primes and every $y$ of multiplicative order greater than $2X^2$ satisfying $A_{3m}\ge(\log X)^5$. Under these finite conditions there is a nontorsion algebraic unit of log Mahler measure $H$ with

```math
       \frac{\log(L_{3m}/L_m)}{\log(p/L_m)}
              =(1+o(1))\frac{2H}{2\log2-H}.
```

The error is uniform. More generally for the equivalence alone the cutoff can be weakened to $A_{3m}\ge s(X)$ with any prescribed $s(X)/\log X\to\infty$ and $s(X)=o(X)$. A density-one set of tested primes suffices in both versions. The finite test counts ordinary consecutive residues containing the power orbit after dilation. Its uniform positive exponent is open.

## An annihilating polynomial without a coefficient bound

Set $s=(\log X)^5$ or use the general cutoff just specified. Put $D=\lceil2X/s\rceil$. At either $N=m$ or $N=3m$ lift the points in a minimizing affine coordinate to $[0,L_N-1]$. Their $N-1$ successive integer differences $g_i$ are bounded in absolute value by $L_N$ and reduce to $cy^i$, for some $c\ne0$. The rectangular Hankel matrix with columns $i=0,\ldots,D$ and rows $j=0,\ldots,N-2-D$, entry $g_{i+j}$, has rank at most $D$ over the rationals. Each $(D+1)$-minor is divisible by $p^D$, since the reduction has rank at most one. Its absolute value is at most $(D+1)^{(D+1)/2}L_N^{D+1}<p^D$, since $(D+1)(s-\tfrac12\log(D+1))>X$.

Choose a nonzero rational vector in the column kernel and let its first and last nonzero positions be $a,b$. Put $t=b-a$, which is positive since no $g_i$ vanishes modulo $p$. Removing the initial zero coefficients gives a recurrence with nonzero leading and constant coefficients on the block starting at $g_a$ and ending at $g_{N-2-D+b}$. Its length is $J=N-1-D+t$. This block extends to a two-sided rational sequence by the recurrence. Let $Q$ be the primitive integral normalization of the monic minimal rational recurrence polynomial of that extension. It has degree $1\le r\le t\le D$ and nonzero leading and constant coefficients. A complete window of the integer block gives $Q(y)=0$ modulo $p$. Write $a_r$ for its leading coefficient.

Consider the algebra $V=\mathbb Q[T]/(Q)$, the class $v$ of $T$, and the functional $\ell$ taking $v^j$ to the $`j`$th term of the extension, indexed from the start of the block. The pairing $\ell(xz)$ on $V$ is nondegenerate, even if $Q$ has repeated factors. Otherwise a nonzero polynomial of degree less than $r$ would annihilate the sequence after pairing with all $v^j$, contrary to minimality. Negative powers lie in $V$ since $Q(0)\ne0$.

Put $E_h=\sum_{0\le i<h}\mathbb Z v^i$ for $h\ge r$. The index $[E_{h+1}:E_h]=|a_r|$ follows from Gauss's lemma, since the leading coefficient of every integral multiple of $Q$ is divisible by $a_r$ and the shifted recurrence realizes $a_r$ itself. Write $B=(\ell(v^{i+j}))_{0\le i,j<r}$ and $k=J-2r+1=N-O(D)$. Enlarge the row lattice from $E_r$ to $E_{J-r+1}$, leaving the column lattice at $E_r$. The enlarged matrix still has integer entries from the original block and has rank at most one modulo $p$, by the geometric reductions of all its entries in the power generators. Switching to a lattice basis preserves this rank upper bound. The determinant of $B$ is nonzero by nondegeneracy. Therefore

```math
                 |\det B|\ge p^{r-1}|a_r|^k .
```

Let $B_k$ be the matrix from the shifted window, with entries $\ell(v^{k+i+j})$. In the power basis $B_k=BC^k$ for the matrix $C$ of multiplication by $v$. Its characteristic polynomial is $Q/a_r$. On $|z|=1$ every entry of $B+zB_k$ has absolute value at most $2L_N$. The geometric mean of the absolute determinant on that circle equals $|\det B|\prod_{Q(\theta)=0}\max(1,|\theta|)^k$ by the one-variable Jensen formula, with roots counted with multiplicity. Hadamard's inequality gives

```math
      p^{r-1}M(Q)^k\le (2\sqrt r\,L_N)^r,\qquad
      rA_N\le X-k\log M(Q)+r\log(2\sqrt r).
```

In particular $\log M(Q)=O(1)$ uniformly at either width since $D\log(2D)=o(X)$. At $N=3m$ it is at most $(2/3+o(1))\log2$.

## The same unit at both widths

At each width choose an irreducible primitive factor $P_N$ of $Q$ vanishing at $y$ modulo $p$. Its degree is at most $D$ and $\log M(P_N)\le\log M(Q)$. The factor for the long width has measure less than two, hence absolute leading and constant coefficients one. It also has positive degree and nonzero constant term. Two distinct normalized irreducible factors at the two widths would have a nonzero integer resultant divisible by $p$. The square of this resultant divides the absolute discriminant of their product. Mahler's discriminant bound for that squarefree integral polynomial of degree at most $2D$ and bounded log measure gives log absolute discriminant $O(D\log(2D))=o(X)$. This is impossible. The same argument settles any choice of marked factor at the same width. Thus a single monic unit polynomial $P$ is marked throughout. Its root $u$ is nontorsion since a cyclotomic index is at most $2(\deg P)^2<2X^2$, while the order of $y$ would divide that index. Write $d=\deg P$, $H=\log M(P)$.

For either width, the last determinant inequality gives $d A_N\le X-NH+O(D\log(2D))$, since $d\le r$, $A_N\ge0$, $H\le\log M(Q)=O(1)$ and $k=N-O(D)$. Conversely the embedding lattice of $\mathbb Z[u]$ and the dual residue kernel give $d A_N\ge X-NH-O(d\log(2d))$. This latter inequality holds unconditionally. If $X-(N-1)H>d\log(4d)+H$, apply the short dual vector bound. Otherwise the right side after subtracting a sufficiently large multiple of $d\log(2d)$ is nonpositive. [Dual residue kernel bound](the-rank-and-volume-needed-to-cover-ordinary-powers-in-a-prime-cycle.md#the-shortest-arithmetic-progression-at-two-widths)

We have proved $d A_N=X-NH+O(D\log(2D))$ for $N=m,3m$. For $s=(\log X)^5$ the error is $O(X/(\log X)^4)=o(mH)$ by Dobrowolski. Taking the difference and dividing by $A_m$ gives the stated ratio. For arbitrary $s/\log X\to\infty$ this gives error $o(X)$, already sufficient to force a positive exponent if the Mahler gap holds. Indeed $mH\gg X$ in that case, and $X-mH$ is bounded below by a fixed positive multiple of $X$ from the long-width measure cap. [Dobrowolski's lower bound](https://doi.org/10.4064/aa-34-4-391-401)

If the gap fails, fix a nontorsion source with $H>0$ as small as desired. On positive-proportion completely split primes in every large dyad its reductions have order greater than $2X^2$, by excluding the divisors of $N(u^i-1)$ for $i\le2(\log(2p))^2$. The fixed-source interval estimate gives $A_N=(X-NH)/d+O_u(1)$ for both widths provided $H<(2/3)\log2$. Hence $A_{3m}\gg_u X$ and the ratio tends to $2H/(2\log2-H)$, violating any proposed positive exponent if $H$ is sufficiently small. [Fixed-source reductions and interval estimates](two-shortest-arithmetic-progressions-detect-a-mahler-gap.md#recovering-the-native-measure)

## The same cutoff at widths $m$ and $2m$

The two-width criterion also holds with $2m$ in place of $3m$. Specifically, take $`\mathop{\mathrm{ord}}_p(y)>2X^2`$, $A_{2m}\ge s(X)$, $s(X)/\log X\to\infty$, and $s(X)=o(X)$. Lehmer's conjecture is equivalent to having an absolute positive exponent, for this fixed cutoff, in $L_{2m}/L_m\ge(p/L_m)^\epsilon$ at all sufficiently large primes. A density-one set of primes again suffices.

The Hankel argument at $N=m,2m$ and the resultant argument give a shared primitive irreducible $P$ of degree $d\le D$ with positive leading coefficient and $H=\log M(P)\le\log 2+o(1)$. The error here comes from replacing $2m$ by $2m-O(D)$ and from $D\log(2D)=o(X)$. Cyclotomic polynomials are excluded as above. A polynomial with leading or constant coefficient of magnitude at least two has $H\ge\log2$, so every marked source with $H<\log2$ is an algebraic unit.

The lower bound for $dA_N$ extends to every such primitive polynomial. Let $a$ be its leading coefficient and $u$ one of its roots. Use the lattice $E_N=\sum_{i<N}\mathbb Z u^i$ in the real embedding space of $\mathbb Q(u)$. Its power-basis sublattice $E_d$ has covolume $`2^{-r_2}\sqrt{|\mathop{\mathrm{disc}}P|}\,a^{1-d}`$ by the Vandermonde determinant. Since $[E_N:E_d]=a^{N-d}$, dividing the embedding coordinates by $\max(1,|\sigma u|)^{N-1}$ gives the exact normalized covolume

```math
              2^{-r_2}\sqrt{|\mathop{\mathrm{disc}}P|}\,M(P)^{-(N-1)}.
```

The marking $E_N\to\mathbb F_p$ is well-defined since each integral polynomial relation is an integral multiple of the primitive $P$. It is surjective since $1\in E_N$. Every one of the $N$ normalized powers has coordinates of magnitude at most one. Minkowski's cube theorem on the dual of the index-$`p`$ kernel now gives a nonzero vector of sup norm at most $\sqrt2\exp(((N-1)H-X)/d)$. If this norm bound times $d$ is less than one, the resulting character is nontrivial, since triviality would make its pairings with the power basis integers of magnitude less than one. Its pairings with all powers give the bound $L_N\le1+2\sqrt2 d\exp((1-1/d)X+(N-1)H/d)$. If the norm bound times $d$ is at least one, then $X-(N-1)H\le d\log(\sqrt2 d)$ and one uses $A_N\ge0$. Thus $dA_N\ge X-NH-O(d\log(2d))$ also for a nonmonic $P$. Together with the Hankel upper bound this proves

```math
                   dA_N=X-NH+O(D\log(2D)),\qquad N=m,2m.
```

For $s=(\log X)^5$, the error is $o(mH)$ uniformly. This follows from Dobrowolski for units, and from $H\ge\log2$ in the other case. Consequently

```math
    \frac{\log(L_{2m}/L_m)}{A_m}
           =(1+o(1))\frac{H}{2\log2-H},\qquad
    \log(L_{2m}/L_m)\gg A_m
          \left(\frac{\log\log(8X/A_m)}{\log(8X/A_m)}\right)^3 .
```

Indeed $X-mH\ge(1/2-o(1))X$, so $d$ is within absolute constant factors of $X/A_m$. Substitution into Dobrowolski gives the second bound, and the nonunit bound also implies it. For general $s/\log X\to\infty$ the additive error $o(X)$ suffices under a fixed positive gap. Conversely fixed nontorsion sources of arbitrarily small $H$ have qualifying reductions on a positive proportion of primes in each sufficiently large dyad, with limiting ratio $H/(2\log2-H)$ by the fixed-source estimate. This proves both versions of the equivalence.

## Testing only the shorter interval

Put $A=A_m$. At every sufficiently large prime, the unconditional estimate

```math
   \log(L_{2m}/L_m)\gg A
       \left(\frac{\log\log(8X/A)}{\log(8X/A)}\right)^3
```

holds whenever $A\ge(\log X)^5$ and $`\mathop{\mathrm{ord}}_p(y)>50(X/A)^2`$. The assumptions involve only the shorter interval and the order. If $A_{2m}\le A/2$, the left side is already at least $A/2$. Otherwise use the preceding proof with $s=A/2$ and $D=\lceil4X/A\rceil\le5X/A$. The small-minor argument uses $(D+1)(s-\tfrac12\log(D+1))>X$, which holds uniformly here, including when $A$ is a fixed proportion of $X$. The error $D\log(2D)=O(X/(\log X)^4)$ is still $o(mH)$, and the stated order exceeds $2D^2$, excluding cyclotomy. The previous visible lower bound applies.

In particular, for every fixed $0<\delta\le1$, a positive exponent depending only on $\delta$ holds for all $L_m\le p^{1-\delta}$ and all $y$ of order greater than $50/\delta^2$. More generally the existence of a uniform positive exponent is equivalent to Lehmer's conjecture with only $A_m\ge s_0(X)$ and $`\mathop{\mathrm{ord}}_p(y)>50(X/A_m)^2`$ as input assumptions, for every fixed choice $s_0(X)/\log X\to\infty$ and $s_0(X)=o(X)$. The same division into two cases gives the forward implication since $D\log(2D)=o(X)$. The fixed small-measure sources above give the converse, also on density-one sets of primes.
