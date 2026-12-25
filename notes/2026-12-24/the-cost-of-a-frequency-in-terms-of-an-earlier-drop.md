# The cost of a frequency in terms of an earlier drop

## An inequality on every retained band

Suppose uniform exponential growth fails. Write $`\sigma_j`$ for the minimum log ordinary binary count per site at width $n=2^j$ over nontorsion algebraic units, equivalently the [finite minimum at primes](../2026-12-19/the-original-prime-width-at-almost-every-dyadic-scale.md#the-two-finite-experiments) with $n^2$ bits for large $j$. Use any sufficiently large [retained index](linear-masks-throughout-almost-every-dyadic-band.md#choosing-the-exceptional-bands). Take any minimizing pair of an $n$-bit prime $p$ and a multiplier $x$ of order at least $n$. The log count there is $`n\sigma_j`$. Use the fitted unit $\alpha$ with

~~~math
       H=\ln M(\alpha)\sim\sigma_j,\qquad
       X=n(\sigma_j-H)>0,\qquad X=o(nH).
~~~

For $A\subseteq[0,n)$ and $2H\le v\le \ln\sqrt2$ let $`B_v(A)`$ be the minimum of $`\ln\det M+v(|A|-\mathrm{rank}\, M)`$ over sublattices $M$ of the integer kernel of the powers $x^i$, $i\in A$, at the prime. Use Euclidean covolumes and $\det0=1$. Put

~~~math
       E_v(A)=B_v(A)-H|A|,\qquad
       a_k(A)=\frac1n\left|\sum_{i\in A}e^{2\pi\mathrm i ki/n}\right|,
       \qquad
       \ell(k)=\min_{\substack{(r,s)\in\mathbb Z^2\setminus\{0\}
                        \\ s\equiv kr\bmod n}}\max(|r|,|s|).
~~~

**Theorem.** For every mask $A$, nonzero frequency $k\bmod n$ and integer $l$ with $1\le l\le j/16$ and $j2^l\le H\ell(k)$,

~~~math
      \boxed{\displaystyle
          n a_k(A)\min\{H,\sigma_{j-l}-\sigma_j\}
                    \ll X+E_v(A).}                                    \tag{1}
~~~

The constant is absolute. This uses the actual earlier minimum, with no record assumption or cost hypothesis on the mask. Applying (1) at $v=2H$ to any trial lattice of rank $r$ gives the upper estimate on its right side

~~~math
        X+E_{2H}(A)\le X+\ln\det M-rH+H(|A|-r).
~~~

For any fixed $`0<\delta<1/2`$ one can take $l=\lfloor\delta j/10\rfloor$ except at $O(n^{2\delta})$ frequencies. Indeed $H\gg(\ln j/j)^3$, so $\ell(k)\ge n^\delta$ suffices. To count exceptions set $D=n^\delta$ and take $1\le r\le D$, $`|s|\le D`$. For each $r$ the congruence admits at most $(1+2D/g)g\le3D$ choices of $k$ in total, since $g=\gcd(r,n)\le D$ must divide $s$. Negating both coordinates allows positive $r$, and $r=0$ is impossible for a short nonzero vector.

In particular take the [successive record lows](degree-descent-by-averaging-primitive-directions.md#which-indices-are-used) of $`z_j=1-\sigma_{j+b}/\sigma_j`$ with the fixed offset $b$ there. For $`E_v(A)\le C X`$, outside those exceptional frequencies,

~~~math
                a_k(A)\ll_{C,\delta} z_j+1/j.                         \tag{2}
~~~

In fact the disjoint earlier drops in (11) there give $`\sigma_{j-l}-\sigma_j\ge\lfloor l/b\rfloor \sigma_j z_j`$, while $`X\ll n\sigma_j z_j`$. Equation (2) uses the index $j$ even for very slowly vanishing rates. When $`\sigma_{j-l}\ge(1+c)\sigma_j`$ for fixed $c>0$, (1) already gives $`a_k(A)\ll_{C,c} X/(nH)`$ without a record.

## The lattice at a price of order H

Suppose (1) fails by unbounded factors along a sequence, writing $`a=a_k(A)>0`$ and $`R=(X+E_v(A))/a`$. The [prime lift and exact excess estimates (12)](degree-descent-by-averaging-primitive-directions.md#the-exact-excess-for-the-lattice-cost) apply for every price here. In detail the lifted costs agree on all masks through price $\ln\sqrt2$. At the unit, any lattice of rank $r$ has log determinant at least $rH$ by Jensen on orthogonal residuals in order of increasing degree. Thus $`E_v`$ is nonnegative on every finite set of integer sites, using the unit to extend the definition. It is translation invariant and submodular. Its interval increments decrease and hence are nonnegative. By monotonicity in price,

~~~math
        E_v([0,w))\le E_v([0,n))\ll X\quad(0\le w\le n),\qquad
        2 B_v([0,n))-B_v([0,2n))\ll X .
~~~

We have $R=o(nH)$ and $`R=o(n(\sigma_{j-l}-\sigma_j))`$. The [arc and prefix argument (13)](degree-descent-by-averaging-primitive-directions.md#the-exact-excess-for-the-lattice-cost) uses the tested excess plus the two-block cost divided by the bias. Thus for the odd $k'$ among $k,k+1$, every interval of residues $J$ and every ordinary interval $I\subseteq[0,n)$,

~~~math
     U_J=\{i\in[0,n): k'i\bmod n\in J\},\qquad
                 B_v(U_J\cap I)\le H|U_J\cap I|+O(R).                 \tag{3}
~~~

Take $m=n/4096$, $`U=U_{[0,m)}`$, and the largest-rank optimizer $M$ on $U$ at price $v$, of codimension $D$. We have

~~~math
              \ln\det M+vD\le mH+O(R),\qquad D=o(m),
~~~

where the second bound follows from $\ln\det M\ge(m-D)H$ and $v-H\ge H$. The [lift and shift argument (5)–(6)](one-factor-from-many-thin-sets-of-positions.md#lifting-a-single-lattice-of-relations) applies at $v$. Its height budget is at most $`\ln\det M+v(2D+1)\le 4mH+v<nH/2`$ eventually. Consequently all the lifted rows of $M$ share an irreducible Laurent factor $F(T,Z)$ vanishing at $(\alpha^n,\alpha^g)$, where $g$ inverts $k'$ modulo $n$. This includes the optimizers on every subset of $U$ by nesting. The [leading coefficient estimate](one-factor-from-many-thin-sets-of-positions.md#the-measure-paid-by-one-row) gives

~~~math
               (m-D)m(F)\le\ln\det M,\qquad
                     m(F)\le H+O(R/n),                                \tag{4}
~~~

with logarithmic measure over the two circles.

Use the support coordinates $(i,y)=(nu+gy,y)$ of $T^uZ^y$. We claim both widths are $O(R/H)$. For either coordinate use the [tile argument](one-factor-from-many-thin-sets-of-positions.md#narrow-support-in-two-independent-directions) with window length $w=\lceil R/H\rceil$. This tends to infinity since $X\gg\deg\alpha$ by the native estimates. By (3) the sum of the tile excesses is $O((1+n/w)R)=O(nH)$. More precisely, with window length instead $`w=\lceil C_0R/H\rceil`$ this sum is $`O(R+nH/C_0)`$ uniformly in the offset. On each tile of codimension $D'$ the excess is at least $(v-H)D'\ge H D'$. Thus taking $`C_0`$ sufficiently large, the total codimension is at most $m/2$ eventually. For support width $\Delta$ in the tested coordinate, the tile argument gives average total codimension at least $m\min(1,\Delta/w)$ by division by $F$ and translation from a minimum monomial. This proves the claimed widths at the smaller price as well.

## Testing a unit at the earlier width

If the support is collinear, the [primitive direction calculation](one-factor-from-many-thin-sets-of-positions.md#what-a-frequency-must-satisfy) applies by (4) and the widths $o(n)$. The direction is $(1,s)$ up to sign with $s\equiv k'\bmod n$. Thus the second width is $`|s|\deg\alpha`$, where $`|s|\ge\ell(k)-1`$ by the vector $(1,s+k-k')$. We can use $\gamma=\alpha$ with $\deg\gamma\ll R/(H\ell(k))$.

Otherwise the [support lattice calculation (7)](degree-descent-by-averaging-primitive-directions.md#descent-for-a-factor-in-a-thin-set) gives sorted degrees $`A_1\ge B_1\ge1`$ in a basis of the actual support differences with

~~~math
             A_1\ll\frac{R}{H\ell(k)},\qquad
                   A_1 B_1\ll\frac{R^2}{H^2 n}.
~~~

In particular $R\gg H\sqrt n$. Apply the [primitive-direction estimate (1)](degree-descent-by-averaging-primitive-directions.md#a-noncyclotomic-specialization-of-controlled-degree) at $`L=3\ln n\,(n/R)^{1/8}`$. This exceeds $`\ln(2 A_1 B_1)`$ eventually and the log measure error is $O(R/n)$. Using (4), we obtain a nontorsion unit $\gamma$ with

~~~math
 \begin{aligned}
       \ln M(\gamma)&\le H+O(R/n),
       \\ \frac{\deg\gamma}{R}
          &\ll\frac1{H\ell(k)}
                +(\ln n)^6 n^{1/12} R^{-5/12} H^{-4/3}
            \ll\frac1{H\ell(k)}+n^{-1/8+o(1)} .
 \end{aligned}                                                       \tag{5}
~~~

Here $H^{-1}=n^{o(1)}$. The final bounds also hold in the collinear case.

Thus $2^l j\deg\gamma\ll R$ by the two restrictions on $l$. Testing $\gamma$ at width $2^{j-l}$ by the [embedding box bound](../2026-12-19/sparse-poisson-digits-carry-the-full-entropy.md#the-entropy-budget) gives

~~~math
       \sigma_{j-l}\le \ln M(\gamma)+O(2^l j\deg\gamma/n)
                          \le H+O(R/n)\le \sigma_j+O(R/n),
~~~

contrary to our assumption. This proves (1). The estimate does not force a mask to have both small excess and a large Fourier coefficient. Uniform positive growth remains open.
