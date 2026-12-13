# Two shortest arithmetic progressions detect a Mahler gap

For a prime $p$, a nonzero residue $y$ and a positive integer $n$, let $L_n(y)$ be the smallest number of consecutive residues in a circular interval containing $t,ty,\ldots,ty^{n-1}$ for some $t\ne0$. Equivalently, it is the length of the shortest arithmetic progression containing the first $n$ powers. The two widths may use different dilations. Put $X=\log p$ and $m=\lfloor X/(2\log2)\rfloor$. Lehmer's conjecture is equivalent to the existence of a constant $\epsilon>0$ for which

```math
       \frac{L_{2m}(y)}{L_m(y)}
           \ \ge\ \left(\frac{p}{L_m(y)}\right)^\epsilon
```

whenever $p$ is sufficiently large, the multiplicative order of $y$ exceeds $5X$, and $L_{2m}(y)\le p\exp(-3\sqrt X)$. Requiring this only on a density-one set of primes gives the same equivalence. All input data are the prime and the initial orbit under repeated multiplication by $y$.

## An integer recurrence from the long interval

Set $D=\lceil\sqrt{X/\log2}\rceil$ and $B=\lceil e^{X/(D+1)}\rceil$. More than $p$ polynomials of degree at most $D$ have coefficients in $[0,B]$, so their evaluations at $y$ give a nonzero difference vanishing modulo $p$. Divide this difference by its content and select a primitive irreducible factor $P$ vanishing at $y$ modulo $p$. A nonzero constant content is smaller than $p$. The factor has positive degree $d\le D$, nonzero constant term, and

```math
  \log\|P\|_1\le d\log2+\log M(P)
         \le D\log2+\log\big(\sqrt{D+1}\,B\big)
         \le (2\sqrt{\log2}+o(1))\sqrt X .
```

The middle estimate uses multiplicativity, the fact that every nonzero integral polynomial has measure at least one, and the coefficient Euclidean-norm bound for Mahler measure. This accounts for factors without any assumption of monicity. In particular $`\log(d\|P\|_1)<2\sqrt X`$ for large $p$.

Write $n=2m$ and $L=L_n(y)$. Lift one minimizing affine change of coordinates on the orbit to integers in $[0,L-1]$ and take successive differences $g_0,\ldots,g_{n-2}$. They have absolute value less than $L$ and reduce to $cy^j$ at position $j$, for a fixed $c\ne0$. Since $`L\|P\|_1<p`$, their recurrence modulo $p$ defined by $P$ is exact over the integers throughout the available range.

Let $u$ be a root of $P$ with the indicated marking, let $a_d$ be its leading coefficient, and set $E_h=\sum_{0\le i<h}\mathbb Z u^i$. Each $E_h$ with $h\ge d$ has rank $d$. Define the rational functional $\ell$ on $\mathbb Q(u)$ from $\ell(u^j)=g_j$ for $j<d$. The rational recurrence gives this identity up to $j=n-2$. For $h\ge d$ one has

```math
                    [E_{h+1}:E_h]=|a_d|.
```

The relation $u^{h-d}P(u)=0$ proves that the cyclic quotient has order dividing $|a_d|$. Conversely an integer polynomial expressing $q u^h$ through the earlier powers is an integral multiple of $P$ by Gauss's lemma, so $a_d$ divides $q$.

The integer matrix $(g_{i+j})_{0\le i,j<d}$ is the matrix of $(v,w)\mapsto\ell(vw)$ in the two power bases of $E_d$. Its determinant $\Delta$ is nonzero. Indeed $g_0\not\equiv0\pmod p$, so the functional is nonzero, and multiplication by any nonzero element of the field is invertible. Change the first lattice to $E_{n-d}$, using any integer basis there, while keeping the second at $E_d$. All pairings are integers since they use powers only up to $n-2$. They reduce modulo $p$ to the product of the two evaluations times $c$, hence this larger-lattice matrix has rank at most one modulo $p$. Evaluation on these lattices is well-defined because every integral relation on $u$ is a multiple of $P$. The Smith normal form and the index formula give

```math
    p^{d-1}|a_d|^{n-2d}\le |\Delta|\le d^{d/2}L^d .
```

The right side is Hadamard's bound. If $|a_d|\ge2$, then $X-n\log2<2\log2$ gives $\log(p/L)\le\tfrac12\log d+(2+2/d)\log2$, whereas the assumed short interval gives at least $3\sqrt X$. Thus $|a_d|=1$. The reversed integer sequence reduces to a nonzero multiple of $y^{-j}$ and satisfies the reciprocal recurrence. Repeating the argument proves $|P(0)|=1$. Hence $u$ is an algebraic unit. If it were a root of unity of order $q$, then $\varphi(q)=d$, $q\le2d^2<5X$ for large $p$, and $y^q=1$. The order assumption excludes this.

## Recovering the native measure

Put $H=\log M(u)>0$. The uniform interval estimate for algebraic units has the following lower-bound ingredient whenever $`L\|P\|_1<p`$,

```math
          (n-d-1)H\le X-d\log(p/L)+d\log(d\|P\|_1).
```

This ingredient follows from the first and last recurrence windows and the determinant divisibility $p^{d-1}\mid |N(P'(u)t)|$ for the trace functional representing the differences. Its proof needs no prior bound on $H$. Here the right side is at most $X-d\sqrt X$, so first $H=O(1)$ and then $nH\le X-\tfrac12 d\sqrt X$ for sufficiently large $p$. In particular $0<H<\log2$. The hypotheses of the two-sided interval estimate now hold at both widths. [Uniform shortest-progression estimate and its norm proof](the-rank-and-volume-needed-to-cover-ordinary-powers-in-a-prime-cycle.md#the-shortest-arithmetic-progression-at-two-widths)

For $k=m,2m$ the conclusion gives

```math
       d\log L_k=(d-1)X+kH+O\big(d^{3/2}\log(2d)\big).
```

Since $d=O(\sqrt X)$ and $H\gg(\log(2X))^{-3}$ by Dobrowolski, the error is $o(mH)$ uniformly. Subtracting the two widths and also subtracting the width-$`m`$ formula from $dX$ gives

```math
      \frac{\log(L_{2m}/L_m)}{\log(p/L_m)}
                 =(1+o(1))\frac{H}{2\log2-H}.
```

The denominator on the right is at least $\log2$. A uniform Mahler gap therefore supplies a uniform positive exponent in the finite cyclic test. [Dobrowolski's degree-dependent lower bound](https://doi.org/10.4064/aa-34-4-391-401)

Conversely, if there are nontorsion units of arbitrarily small positive $H$, fix any such unit with $H<\log2$ and fixed degree $d$. The rational primes splitting completely in the normal closure have positive density and positive proportion in all sufficiently large dyads by Chebotarev. In the dyad $[T,2T)$ exclude those dividing any $N(u^j-1)$ for $j\le5\log(2T)$. Their number is $O_u(\log^2(2T))$ from the archimedean norm bound. The remaining primes give order greater than $5X$. At those reductions the two-sided interval estimate applies directly to this fixed unit. Its long-interval bound gives $\log(p/L_{2m})=(X-2mH)/d+O_u(1)>3\sqrt X$ for large $p$. The same quotient of interval lengths tends to $H/(2\log2-H)$ there. Taking $H$ arbitrarily small contradicts any proposed positive exponent, even on a density-one set of primes. This argument leaves the uniform positive exponent open.

## Recovering the unique polynomial

Given one minimizing dilation and interval at width $2m$, form the $m$-by-$`m`$ integer Hankel matrix $(g_{i+j})_{0\le i,j<m}$. Its rank is exactly $d$. The recurrence gives the upper bound and the leading $d$-by-$`d`$ principal minor is nonzero by the pairing argument. The first $d$ equations for the next column now uniquely recover the coefficients of the monic $P$. Every marked primitive irreducible factor furnished by the pigeonhole construction gives the same recurrence, so the normalized polynomial is independent of the auxiliary factor, the short polynomial and the minimizing dilation.

Even without the dilation, under the stated interval promise the polynomial can be recovered in polynomial bit time from $p,y$. Apply LLL with parameter $3/4$ to the lattice of integer coefficient vectors of length $D+1$ whose evaluation at $y$ is zero modulo $p$. Its determinant is $p$ because evaluation is onto, and a basis is obtained from $p$ in the constant coordinate and each higher monomial minus its residue. The first reduced vector gives a nonzero polynomial $Q$ with $`\|Q\|_2\le2^{D/4}p^{1/(D+1)}`$. Factor its primitive part over the rationals and select any irreducible factor vanishing at the mark. For every such $P$ the norm bound becomes

```math
      \log(d\|P\|_1)\le \log D+\tfrac54D\log2+X/(D+1)
              \le (\tfrac94\sqrt{\log2}+o(1))\sqrt X<2\sqrt X .
```

Thus the same recurrence and uniqueness proof identify the recovered polynomial. The calculation uses a promise on $L_{2m}$ and need not find an optimal dilation or certify that the promise holds.

## An unconditional bound in the two visible lengths

Write $A=\log(p/L_m)$. There is an absolute $c>0$ such that every qualifying mark at a sufficiently large prime satisfies

```math
      \log(L_{2m}/L_m)\ \ge\ c A
          \left(\frac{\log\log(8X/A)}{\log(8X/A)}\right)^3 .
```

Indeed $dA=X-mH+o(mH)$ and $0<H<\log2$, so $X/(3A)\le d\le 2X/A$ uniformly for large $p$. Likewise $\log(L_{2m}/L_m)=(1+o(1))mH/d\gg AH$. Dobrowolski gives $H\gg(\log\log(8d)/\log(8d))^3$ at all degrees, absorbing the finitely many bounded degrees into the absolute constant. Within a fixed multiplicative factor of the argument these logarithmic factors are comparable, giving the displayed inequality. In particular, on any subrange $L_m\le p^{1-\delta}$ for fixed $\delta>0$, one gets $L_{2m}/L_m\ge(p/L_m)^{c_\delta}$ with $c_\delta>0$ independent of the prime and of the mark. The undetermined uniform exponent concerns marks with $\log(p/L_m)=o(\log p)$.
