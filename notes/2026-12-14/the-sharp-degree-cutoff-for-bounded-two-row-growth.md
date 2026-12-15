# The sharp degree cutoff for bounded two-row growth

For a nonzero algebraic number $\beta$ of degree $d$, let $A_m(\beta)$ be the set of binary subset sums of $1,\beta,\ldots,\beta^{m-1}$. Put $Y_m=|A_m(\beta)|$. For every $m\ge1$ and every nonzero scalar $z$ in a characteristic-zero field containing $\beta$,

```math
              |A_m(\beta)+zA_m(\beta)|
               \ge 2^d Y_m-C_d Y_m^{1-1/d}.                         \tag{1}
```

The constant depends only on $d$. Both the leading constant and the power of the error are attained by binary sums of powers. Consequently the generating polynomial of the degrees that can occur at unbounded widths with $|A_m+zA_m|\le K Y_m$ is exactly

```math
                  \sum_{d=1}^{\lfloor\log_2 K\rfloor} w^d             \tag{2}
```

for nontorsion bases and fixed $K\ge1$. This counts degrees once. It also holds for the algebraic bases lifting qualifying prime-field pairs at the short widths below. The examples giving equality in (2) have minimal polynomial $X^d-2$. For reciprocal units the upper cutoff holds, while these examples are outside that class.

## Why the error has a larger radius of convergence

Use a rational basis to identify $F=\mathbb Q(\beta)$ with $\mathbb Q^d$. For any nonzero real linear functional $L$ on the coordinate space, the map

```math
                  x\longmapsto (L(x),L(\beta x),\ldots,L(\beta^{d-1}x))
```

is injective on $F$. In fact a nonzero element of its kernel would give a rational basis $x,\beta x,\ldots,\beta^{d-1}x$ annihilated by $L$. For $m\ge d$ apply this map to $A_{m-d+1}$. Each coordinate is a value of $L$ on $A_m$. The omitted $d-1$ sites have at most $2^{d-1}$ possible sums. Hence, writing $Y=Y_m$,

```math
         |L(A_m)|^d\ge |A_{m-d+1}|\ge 2^{1-d}Y .                    \tag{3}
```

If $z\in F$, clear common denominators to write the two finite sets in $\mathbb Z^d$. Theorem 1.2 of van Hintum, Keevash and Tiba, with comparison parameter one, gives $|A_m+zA_m|^{1/d}\ge (2-c_d/n)Y^{1/d}$ whenever $A_m$ cannot be covered by $n$ parallel hyperplanes. By (3) one can take $n=\lceil(2^{1-d}Y)^{1/d}\rceil-1$. For sufficiently large $Y$ this gives (1) by expansion. Increasing $C_d$ covers bounded $Y$ and $m<d$. If $z\notin F$, the two summands determine the ordered pair uniquely and the count is $Y^2$, which also gives (1). [Van Hintum, Keevash and Tiba, *On Ruzsa's discrete Brunn–Minkowski conjecture*, Theorem 1.2](https://doi.org/10.1090/proc/17015)

For a fixed nontorsion $\beta$ let $S_m$ be the minimum mixed count over nonzero scalars, or the count at any prescribed slope that may change with $m$. Concatenation gives $Y_{m+n}\le Y_mY_n$. Thus $\gamma=\lim Y_m^{1/m}=\inf_{m\ge1}Y_m^{1/m}$ exists. Also $\gamma>1$. A binary collision would make $\beta$ a unit, since its signed relation has leading and trailing coefficients $\pm1$ after removal of a monomial. For a nontorsion unit some conjugate has modulus greater than one. Taking powers at a fixed spacing large enough that its modulus raised to that spacing is at least two gives distinct sums by the triangle inequality. Without a collision all $2^m$ sums survive.

With $R=1/\gamma$, consider the two series

```math
   F_\beta(t)=\sum_{m\ge1}Y_m t^m,\qquad
   E_\beta(t)=\sum_{m\ge1}\max(2^dY_m-S_m,0)t^m .
```

The first has radius $R<1$ and diverges at $R$, because $Y_m R^m\ge1$. By (1) the second has radius **at least $R^{1-1/d}>R$**. Consequently

```math
       \liminf_{t\uparrow R}
          \frac{\sum_{m\ge1} S_m t^m}{F_\beta(t)}\ge 2^d.             \tag{4}
```

Here the quotient is interpreted as $+\infty$ where its numerator diverges. This proves an upper degree cutoff from a uniform bound on that real-radius quotient, even if it holds only along a sequence approaching each base's own radius. The coefficientwise bound (1) also suffices if $S_m/Y_m\le K$ only along an unbounded sequence of individual widths.

## Attainment and an exact enumeration below four

Take $\beta=2^{1/d}$, of degree $d$ by Eisenstein. Multiplication by $\beta^d=2$ makes the binary sums at positions in residue class $i$ form a whole interval of integers times $\beta^i$. The $d$ basis coordinates are independent. At $m=dq+s$ with $0\le s<d$, one gets $Y_m=2^m$ and

```math
        |A_m+A_m|=(2^{q+2}-1)^s(2^{q+1}-1)^{d-s}.
```

In particular at $m=dq$ this is $(2Y_m^{1/d}-1)^d$. The loss from $2^dY_m$ has order $Y_m^{1-1/d}$, so even the larger radius for the error series is sharp. The width generating function on each residue class can be written explicitly. If $P_s(X)=(4X-1)^s(2X-1)^{d-s}$, it is

```math
    \sum_{q\ge0}|A_{dq+s}+A_{dq+s}|t^q
        =\sum_{j=0}^d\frac{[X^j]P_s(X)}{1-2^jt},
```

with $A_0$ consisting of zero. This proves the lower inclusion in (2). For the upper inclusion (1) suffices at fixed degree because $Y_m\to\infty$. The cutoff is also uniform when the base changes with the width. The independent cube on the first $\min(d,m)$ powers gives $K\ge(3/2)^{\min(d,m)}$ by the basis-cube inequality. For fixed $K$ and large $m$ this leaves only finitely many possible degrees. Taking the maximum of their constants in (1), and using $Y_m\ge m+1$ from the distinct individual powers and zero, excludes every excess degree uniformly. [Basis-cube inequality](../../research/lehmer-mahler-measure/bounded-binary-doubling-recovers-every-native-quinary-relation.md#the-degree-cost-of-doubling)

For the prime-field version use the finite catalogue at a fixed rational $K$. Its hypotheses are $p>(2m^2)^{3m}$ and $\mathrm{ord}_p(y)>2m^2$ for $A=A_m(y)$. They hold for large eligible primes at $m=\lfloor\log_2\lceil\log_2 p\rceil\rfloor$ and for the shorter growing widths on that schedule. Every qualifying pair comes from a computable finite list, with all binary equalities preserved. Bounds (1) and (3) remove every candidate degree $d>\log_2 K$ at sufficiently large widths, **uniformly** over these pairs. To see effectiveness without numerical values for the constants in the discrete Brunn–Minkowski theorem, use the box estimate proved below. Conversely $X^d-2$ has roots at infinitely many completely splitting primes. For each such root $y$, $y^j=1$ implies $2^j=1$ modulo $p$, so $\mathrm{ord}_p(y)\ge\lceil\log_2 p\rceil$. At the stated short width, all native two-row partitions for slope one agree with reduction eventually. For a nonzero difference polynomial $D$ the norm is at most $(2m)^d 2^{m-1}<p$ by multiplying the conjugate bounds. The marked lift is unique up to conjugacy here for $m>d$ because $X^d-2$ is itself a quinary relation. [Finite catalogue and exact transfer](a-finite-list-of-bases-and-slopes-for-bounded-binary-doubling.md)

For each fixed rational $K<4$ the surviving pairs can be enumerated completely. When $K<2$ the list is empty at sufficiently large widths. For $2\le K<4$ the lifted base is rational. Its primitive polynomial has both endpoint coefficients of absolute value at most two. Thus the nontorsion choices are $2,-2,1/2,-1/2$. In all four cases the binary set is a translated and scaled interval of $Y=2^m$ consecutive integers. Reversing the order of the bits handles reciprocals and reflecting alternate bits handles negative bases. For a slope of reduced absolute value $u/v$ the exact mixed count for $Y\ge\max(u,v)$ is

```math
                          (u+v)Y-uv .
```

Indeed in the square of pairs $0\le i,j<Y$ representing $vi+uj$, each fiber is a chain in the primitive direction $(u,-v)$. The number of points without a predecessor is $Y^2-(Y-u)(Y-v)$. Changing the slope sign translates the sumset. Only finitely many slopes arise by the catalogue, so for all sufficiently large widths the surviving ones are precisely $\pm1$ when $2\le K<3$, and $\pm1,\pm2,\pm1/2$ when $3\le K<4$, at each eligible reduction of the four bases. At $K=4$ the degree-two example enters.

## An effective box estimate for the finite catalogue

For a fixed native pair $(\beta,z)$ on the catalogue, take the notation $B_\sigma(m),V_m,D,\mathcal O$ of its proof. That proof gives $Y_m\ge\kappa V_m$ at all qualifying widths, with explicit $\kappa>0$. Both rows lie in $I=D^{1-m}(\mathcal O+z\mathcal O)$. Scale the real and complex coordinates by the reciprocals of $B_\sigma(m)\max(1,|\sigma z|)$, placing both sets in a unit box. The resulting lattice has covolume $c_F/(V_m h_F(z))$ where $c_F$ is the covolume of $\mathcal O$. Every nonzero scaled lattice point has supremum norm at least a fixed multiple of $(V_m h_F(z))^{-1/d}$ by the field norm. Minkowski's second theorem now supplies $d$ independent lattice vectors with norms at most a computable constant times $(V_m h_F(z))^{-1/d}$. Their sublattice has bounded index by the determinant bound. Cramer's rule bounds the coordinates of both rows in this basis by a constant times $(V_m h_F(z))^{1/d}$. Multiplying these coordinates by that index clears all denominators. Thus after translation the two rows fit in integer boxes of side $N\le C_{\beta,z,K}Y_m^{1/d}$, with a computable constant.

For nonempty integer sets $U,V$ in such boxes, compress both sets along each coordinate by replacing each occupied line fiber with an initial interval of the same size. The size of the sumset can only decrease, since at each sum of projected fibers the compressed intervals start at zero and their union has size equal to the largest interval. The previous downward closures are preserved at each step by nesting. The sum $W$ of the two compressed downsets is a downset in a box with at most $2N$ points per side. Adding the $d$ coordinate bits successively gains at most $d(2N+2)^{d-1}$ points altogether, by counting nonempty fibers. Continuous Brunn–Minkowski applied to the two compressed sets thickened by $[0,1)^d$ gives

```math
      (|U|^{1/d}+|V|^{1/d})^d
           \le |W+\{0,1\}^d|\le |U+V|+d(2N+2)^{d-1} .
```

This proves (1) with a computable pair-dependent constant on all qualifying widths. The catalogue is finite, and $Y_m\ge m+1$ there because the base is nontorsion. For each excess degree, stop once the effective relative error is smaller than $2^d-K$. This gives a terminating width bound for the prime-field cutoff. [Green and Tao, *Compressions, convex geometry and the Freiman–Bilu theorem*, Section 2](https://arxiv.org/abs/math/0511069#page=6)

## A finite-width bound when the observed ratio grows

At the same short prime widths put $K=|A+cA|/Y$ and $v=\log K$. If $Y<2^m$, choose a marked irreducible factor $P$ of a signed binary relation. The endpoint coefficients of the relation make the lift a nontorsion unit. The resultant estimate in the finite catalogue transfers every single-row equality and, whenever two distinct endpoint pairs collide, the whole two-row partition. In that case a sign choice in the quotient of the two nonzero differences gives the native slope. The independent basis cube in the first $d=\deg P$ sites then gives $K\ge(3/2)^d$. In the collision-free two-row case $K=Y\ge2^d$ and any slope outside the native field realizes this direct count. Thus

```math
          d\le D=\min\big(m-1,\lfloor v/\log(3/2)\rfloor\big).
```

Let $\delta_D$ be the minimum of $\log2$ and the logarithmic Mahler measures of nontorsion units through degree $D$, using $\log2$ if the latter list is empty. It is computable by enumerating through measure two. Then

```math
                    \log Y\ge m\delta_D-(4D+7)v .
```

To prove this write $H=\log M(P)$, take $`j=\max(2,\lceil\log_2(\|P\|_1-1)\rceil)`$, and put $s=2^j-1$. The digit-alphabet theorem gives $|sA_m(\beta)|\ge e^{mH}$ as $`s\ge\|P\|_1-2`$. The binary digit-plane estimate gives $|sA_m(\beta)|\le Y K^{4j-5}$. With $`\|P\|_1\le 2^d e^H`$ these imply $\log Y\ge(m-4v/\log2)H-(4d+3)v$. For $4v\le m\log2$ use $H\ge\delta_D$ and $\delta_D\le\log2$. Otherwise the stated lower bound is already nonpositive since a nontorsion unit has $d\ge2$. [Digit-alphabet theorem](../../research/lehmer-mahler-measure/the-sharp-digit-alphabet-from-one-integral-relation.md) · [Digit-plane estimate (3)](how-little-two-row-growth-forces-a-small-mahler-measure.md#an-estimate-uniform-in-the-scalar-and-the-degree)

For each fixed $C>0$, if $K\le m^C$ then $D=O_C(\log m)$ and the subtracted term is $O_C((\log m)^2)$. Voutier's explicit degree bound and the positive minima at bounded degrees give, as $m\to\infty$,

```math
     \log Y\ge(1/4-o(1))\,m
                   \left(\frac{\log\log\log m}{\log\log m}\right)^3 .
```

This also holds if $Y=2^m$. The normalized lower bound can still tend to zero. [Voutier, *An effective lower bound for the height of algebraic numbers*](https://arxiv.org/abs/1211.3110)

## What would complete the unrestricted determinant calculation

Let $R(P)=\Delta_{d^2}(P)/\Delta_{d^2-1}(P)$ on the original admissible reciprocal polynomials. Fix $T>1$. If every $P$ with $R(P)\le T^2$ satisfies $\liminf_{t\uparrow R}\sum_m S_m t^m/F_\beta(t)\le K$ at a root $\beta$ of $P$ for a common finite $K$, taking $S_m$ to be the minimum mixed count, all such $P$ have degree at most $\lfloor\log_2 K\rfloor$. Each of those degrees has an explicit finite polynomial list. At $T=6/5$ even a uniform bound strictly below $2^{56}$ would eliminate every degree from 56 onward. The census through degree 55 leaves the degree-ten and degree-eighteen small-measure candidates and their reflections, all of which pass the exact determinant comparison. No such upper bound has been proved on the unrestricted marked polynomials. The error-radius separation and the exact polynomial (2) prove the cutoff for bounded two-row growth. Establishing it for all small-determinant inputs remains open. [Determinant reduction and finite lists](what-is-finite-in-the-determinant-gap.md) · [Exact low-degree checks and the unrestricted degree series](the-shortest-recurrence-that-bounds-the-exceptional-degrees.md#the-exact-doubling-limit-counts-all-marked-roots)
