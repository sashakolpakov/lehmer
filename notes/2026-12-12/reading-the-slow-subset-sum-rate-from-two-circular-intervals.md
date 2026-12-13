# Reading the slow subset-sum rate from two circular intervals

For $y\in\mathbb F_p^\times$ let $S_m(y)$ consist of the subset sums of $1,y,\ldots,y^{m-1}$. Write $L_j(y)$ for the shortest arithmetic progression in the additive group containing $1,y,\ldots,y^{j-1}$. Its common difference may be any nonzero residue and may change with $j$. Use natural logarithms and put

```math
 X=\log p,\qquad m=\left\lfloor X/(2\log2)\right\rfloor,\qquad
 A=\log(p/L_m),\qquad R=\frac{\log(L_{2m}/L_m)}{A}.
```

Assume $A\ge(\log X)^5$ and $`\mathop{\mathrm{ord}}_p(y)>50(X/A)^2`$. For independent fair binary digits let $h_\infty$ be minus the log of the largest atom of their sum, divided by $m$. Put $h_0=m^{-1}\log|S_m(y)|$. There is an absolute $c>0$ such that at every sufficiently large prime

```math
           h_0\ge h_\infty\ge c
              \left(\frac{\log\log(8X/A)}{\log(8X/A)}\right)^3 .       \tag{1}
```

In particular, for any fixed $0<\delta<1$ the hypotheses $L_m\le p^{1-\delta}$ and $`\mathop{\mathrm{ord}}_p(y)>50/\delta^2`$ already give $|S_m(y)|\ge\exp(c_\delta m)$. This conclusion uses the positions of the powers to certify exponential growth of their ordinary binary subset sums.

Along any sequence of qualifying marks with $p\to\infty$, if any one of $h_\infty,h_0,R$ tends to zero then all three tend to zero and

```math
            h_\infty=(2\log2+o(1))R,\qquad h_0=(2\log2+o(1))R.        \tag{2}
```

Thus in the slow regime the change of a single geometric statistic recovers the leading constant for both the total number of sums and the largest fiber of the binary cube. The convergence in (2) concerns sequences with vanishing rate.

## A single short interval controls the binary word

Apply the integer Hankel construction to the width $m$ alone with $D=\lceil2X/A\rceil$. It supplies a primitive annihilating polynomial $Q$ of degree $1\le r\le D$ and an index $k\ge m-3D$, with

```math
             rA\le X-k\log M(Q)+r\log(2\sqrt r).
```

In particular $\log M(Q)=O(1)$ since $D\log(2D)=o(X)$. Choose a primitive irreducible factor $P$ with $P(y)=0$ modulo $p$, let $d=\deg P$, and write $H=\log M(P)$. The order hypothesis excludes a cyclotomic factor, since its index would be at most $2d^2$. [Hankel construction and determinant estimate](how-a-short-circular-interval-forces-an-integral-unit-recurrence.md#an-annihilating-polynomial-without-a-coefficient-bound)

Put $n=m-3D$, so $n/m\to1$ uniformly. If $U$ is a nonzero difference of two width-$`n`$ words and $P$ does not divide $U$, then its resultant with $P$ is a nonzero integer of magnitude at most $n^d M(P)^{n-1}$. This bound includes the leading coefficient of a nonmonic $P$. Moreover,

```math
     d\log n+(n-1)H\le d\log n+X-rA+r\log(2\sqrt r)\lt X.
```

The last inequality uses $A\ge(\log X)^5$, $d\le r$ and $\log n=O(\log X)$. If $U(y)=0$, the resultant must be divisible by $p$, a contradiction. The finite and native partitions of the binary cube thus coincide up to $n$ sites. If the absolute leading or constant coefficient of $P$ exceeds one, no nonzero binary difference can be divisible by $P$. Indeed after removal of its initial power of $T$ the difference has both endpoint coefficients of magnitude one. In this case the first $n$ digits have largest atom $2^{-n}$.

In the remaining case $P$ defines an algebraic unit. The finite binary fiber bound gives a native largest atom at most $e^{-nI(H)}$, where, with $b=\sqrt{1-e^{-2H}}$,

```math
        I(H)=\tfrac12\big[(1+b)\log(1+b)+(1-b)\log(1-b)\big].
```

This function is positive for $H>0$ and $I(H)=H+O(H^2)$ as $H\downarrow0$. Convolution with the remaining $m-n$ independent digits cannot increase the largest atom. Dobrowolski's bound for $H$, together with $d\le D\le3X/A$, proves (1). The finitely many bounded degrees can be absorbed into the absolute constant. [Proof of the finite fiber bound](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md) · [Dobrowolski's degree-dependent bound](https://doi.org/10.4064/aa-34-4-391-401)

## Recovering the leading rate

If $h_\infty\to0$, the preceding estimates force $P$ to define a unit eventually and $H\to0$. The same holds if $h_0\to0$, since $h_\infty\le h_0$. In this case every native width-$`m`$ sum lies in the embedding box with radii $m\max(1,|\theta|)^{m-1}$ over the conjugates $\theta$ of the unit. Scale the radii down by the factors $\max(1,|\theta|)^{m-1}$. Two distinct points have sup distance at least $e^{-(m-1)H/d}$ in the scaled box, since their unscaled difference has nonzero integral norm. Packing in real and complex coordinates gives $|S_m(y)|\le(Cm)^d e^{(m-1)H}$ with an absolute $C$. Moreover $d\log(Cm)=o(mH)$ by Dobrowolski and the cutoff on $A$. Together with the lower atom estimate, this gives $h_\infty\sim h_0\sim H$ whenever $H\to0$.

Write $A_{2m}=\log(p/L_{2m})$. The one-width determinant bound gives $dA\le X-mH+O(D\log(2D))$ and the dual lattice bound for the same $P$ gives $dA_{2m}\ge X-2mH-O(d\log(2d))$. Therefore $H\to0$ implies $A_{2m}/A\to1$, or $R\to0$. Conversely, if $R\to0$ the long interval has $A_{2m}\ge A/2$ eventually. At these two widths the Hankel and dual lattice estimates give

```math
                   R=(1+o(1))\frac{H}{2\log2-H}.
```

The same factor $P$ may be used in both proofs. Two different marked irreducibles from the two constructions would have a nonzero resultant divisible by $p$, while their degrees are $O(X/A)$ and their log measures are bounded. The discriminant estimate on their squarefree product bounds the log resultant by $O((X/A)\log X)=o(X)$. Consequently $R\to0$ implies $H\to0$ and $`H\sim2\log2\,R`$. This proves (2). [Two-width estimates and the nonmonic dual lattice](how-a-short-circular-interval-forces-an-integral-unit-recurrence.md)

A uniform positive lower bound for $R$ on this family is equivalent to Lehmer's conjecture. For each fixed $\delta>0$ the positive-exponent conclusion already holds by (1) on $L_m\le p^{1-\delta}$. A sequence defeating a uniform bound would have to satisfy $L_m=p^{1-o(1)}$ together with the short-interval cutoff and $R\to0$. Its ordinary binary sums would have exactly the slow rate in (2). The existence or exclusion of such a sequence is open.
