# How the factors of a plane section share its Mahler measure

Fix a primitive integral, absolutely irreducible polynomial $F(X,Y)$ of $Y$-degree $b\ge1$ and $X$-degree $w$. Suppose its zero set in the multiplicative torus is not a translate of a subtorus by a torsion point. Write $B=m(F)>0$ for the average of $\ln|F|$ on the unit torus and let $k$ be its number of nonzero coefficients. Consider exponents $h\to\infty$ for which $U_h(X)=F(X,X^h)$ has leading and constant coefficients of absolute value one. Every irreducible factor, normalized to be monic, is then the polynomial of an algebraic unit.

For **every noncyclotomic irreducible factor** $P\mid U_h$, put $d=\deg P$ and $H(P)=\ln M(P)$. Uniformly in the factor,

```math
 \left|\frac{bh}{d}H(P)-B\right|
     \ll_F \bigl(\ln(2h)\bigr)^5 h^{-\min(1/2,\,1/(k-1))}.              \tag{1}
```

In particular, a factor whose degree is a fraction $\delta$ of the section degree carries $(B+o_F(1))\delta$ in log measure, uniformly as the factor varies. The degree of the section is $bh+O_F(1)$. The constants in (1) are for the fixed plane polynomial.

## The smallest possible degree and the number of factors

Set $`C=\|F\|_1`$, the sum of the absolute values of its integral coefficients. For a nontorsion root $\alpha$ of $P$, choose the coefficient polynomial $A(X)=[Y^j]F$ of largest $j$ with $A(\alpha)\ne0$. Such a coefficient exists since the coefficients in $Y$ are coprime over $\mathbb Q[X]$. The equation at $\alpha$ and $\alpha\ne0$ imply $j\ge1$. For every conjugate $z$ of $\alpha$ with $|z|>1$, comparison with the lower powers of $z^h$ gives

```math
             |A(z)|\,|z|^{h-w}\le C.
```

For the remaining conjugates $|A(z)|\le C$. The product of all $|A(z)|$ is the absolute value of a nonzero rational integer, so $(h-w)H(P)\le d\ln C$. Voutier's effective form of Dobrowolski's bound gives $H(P)\gg 1/(\ln(3d))^3$. For the finitely many small degrees a positive constant follows from finiteness of the monic polynomials of bounded degree and bounded measure, and Kronecker's theorem. Since $d\le bh+w$, writing $\ell=\ln(2h)$ gives

```math
                 d\gg_F h/\ell^3.                                      \tag{2}
```

Thus $U_h$ has $O_F(\ell^3)$ noncyclotomic factors counted with multiplicity. Its cyclotomic factors have total degree $O_F(1)$: each distinct torsion root $z$ gives a torsion point $(z,z^h)$ on the fixed curve, and there are finitely many such points by the plane torsion-point theorem. For $h>w$ the coefficient rows of $U_h$ are disjoint. A nonzero root of a $k$-term polynomial has multiplicity at most $k-1$, as follows by applying $`(X\,d/dX)^j`$ for $0\le j<k$ and taking the Vandermonde determinant on its distinct exponents. [Voutier, effective height bound](https://arxiv.org/abs/1211.3110) · [Beukers and Smyth, cyclotomic points on curves](https://www.maths.ed.ac.uk/~chris/preprints/beukers_smyth.pdf#page=7)

## A lower bound at every factor

For integers $K,L\ge1$ put $\vartheta(t)=\sum_{j\in\mathbb Z}e^{-t j^2}$, $J_K(B)=\ln\vartheta(1/K)-\ln\vartheta(e^{2B}/K)$, and

```math
 u=\min\!\left(h,\max\!\left(0,\left\lceil\frac{d-w(L-1)}{b}\right\rceil\right)\right).
```

For digits $0,\ldots,K$ the resultant bound preserves all formal classes on a $u$ by $L$ strip. Their log support is at least $uLJ_K(B)$. Joining length-$`hL`$ blocks loses at most $d\ln(10KhL)$ per join, and the limiting scalar log support per site is at most $H(P)$. These finite estimates give

```math
            H(P)\ge \frac{u}{h}J_K(B)-\frac{d\ln(10KhL)}{hL}.           \tag{3}
```

The bound holds for every $K$ at each fixed input. [Resultant strip, digit estimate and carry bound](which-plane-subset-sums-survive-at-an-individual-power.md#the-sharp-measure-bound-at-an-individual-factor)

Take $K=h$ and $L=\lceil\sqrt{d\ell}\rceil$. Gaussian summation gives $J_h(B)=B+O_F(e^{-c_F h})$ for some $c_F>0$, by applying $`\vartheta(t)=\sqrt{\pi/t}\,\vartheta(\pi^2/t)`$ at the two arguments. We have $u\ge d/b-O_F(L)$ even when the ceiling is truncated at $h$, since $d\le bh+w$. Also $\ln(10KhL)=O_F(\ell)$. If $r_P=d/(bh)$, equations (2) and (3) yield

```math
       H(P)\ge r_P\!\left(B-O_F\!\left(\sqrt{\ell/d}\right)\right)
             \ge r_P\!\left(B-O_F(\ell^2/\sqrt h)\right).               \tag{4}
```

## Recovering the upper bound from the whole section

Theorem 4.1 of Brunault, Guilloux, Mehrabdollahei and Pengo gives

```math
   |m(U_h)-B|\ll_F \ell^2 h^{-1/(k-1)}.                                \tag{5}
```

The specialization matrix is $(1,h)$, whose shortest nonzero integral kernel vector in maximum norm has norm $h$. The theorem applies for all sufficiently large $h$, including when the curve meets the unit torus. [Effective Boyd–Lawton theorem, Theorem 4.1](https://aif.centre-mersenne.org/item/10.5802/aif.3611.pdf#page=15)

List the noncyclotomic factors with multiplicity. Their weights $r_P$ sum to $1+O_F(1/h)$ by the total degree and the bounded cyclotomic degree. Their $H(P)$ sum to $m(U_h)$. For any one occurrence of a factor, subtract (4) for every other occurrence from (5). This gives

```math
 H(P)-r_P B\ll_F \ell^2 h^{-1/(k-1)}+\ell^2 h^{-1/2}+h^{-1}.
```

Dividing by $r_P\gg_F\ell^{-3}$ from (2) and using (4) for the opposite inequality proves (1).

For fair binary digits at a root $\alpha$ of $P$, every width $N$ satisfies

```math
 -\frac1N\ln\max_z\Pr\!\left(\sum_{j=0}^{N-1}\varepsilon_j\alpha^j=z\right)
 \ \ge I(H(P)),\qquad
 I(s)=\tfrac12\big((1+t)\ln(1+t)+(1-t)\ln(1-t)\big),\quad t=\sqrt{1-e^{-2s}}.
```

The same lower bound holds for the normalized log number of distinct ordinary sums. Thus degree fractions bounded below give exponential growth with a uniform positive exponent for this fixed curve. For the fixed curve and directions $(1,h)$ in this note, the earlier degree theorem gives $r_P\gg_F1$, including when the leading coefficient has unit-circle zeros. Thus all its nontorsion factors have a uniform positive binary exponent. The constants may vary with the curve. Earlier bounds for moving curves give an absolute error for any divisor, and a separate resultant argument allows nonmonic irreducible factors in a fixed curve. [Fixed-curve degree theorem](../../research/lehmer-mahler-measure/a-factorwise-mahler-gap-for-every-fixed-curve-section.md) · [Divisors on moving curves](../2026-12-09/how-an-irreducible-moving-section-distributes-mahler-measure-among-its-factors.md) · [Relative heights at a fixed curve](../2026-12-09/the-resultant-of-a-section-against-all-conjugate-fibers.md#relative-heights-on-a-fixed-mixed-curve) · [Finite-width binary peak bound](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

## Exact ordinary growth when the plane binary rate equals its measure

Write $Y_N(P)$ for the number of distinct binary sums of $1,\alpha,\ldots,\alpha^{N-1}$ and $s(P)=\inf_N N^{-1}\ln Y_N(P)$. Suppose the ordinary binary log-support rate $s_0(F)$ per site on large rectangles modulo $F$ equals $B=m(F)$. Then uniformly over all the noncyclotomic factors,

```math
       s(P)/r_P=B+o_F(1).
```

Indeed the binary strip and carry estimate gives (3) with $J_K(B)$ replaced by $s_0(F)$ and $K=1$. The same $L=\lceil\sqrt{d\ell}\rceil$ then proves $s(P)\ge r_P(B-O_F(\ell^2/\sqrt h))$. Counting coordinate boxes at the conjugates gives $s(P)\le H(P)$, to which (1) applies. At any sequence of finite lengths $N/(h\ln(2h))\to\infty$ the result also holds for $\ln Y_N(P)/(Nr_P)$. Joining length-$`N`$ blocks costs at most $d\ln(10N)$ per join, so $0\le N^{-1}\ln Y_N(P)-s(P)\le d\ln(10N)/N$. After division by $r_P$ the upper bound tends to zero. This identifies the ordinary count itself under the stated binary hypothesis on the plane. [Rectangle rates and the binary join inequality](which-plane-subset-sums-survive-at-an-individual-power.md#passing-from-one-rectangle-to-every-ordinary-width)

## A finite list on a fixed reciprocal rational graph

Suppose $F(X,Y)=A(X)Y-D(X)$ with coprime $A,D$ and $|A(z)|=|D(z)|$ at every $|z|=1$. Retain the hypotheses above, in particular the unit ends. List the exterior zeros $a_1,\ldots,a_s$ of $A$, with multiplicity. The leading coefficient of $A$ has absolute value one, and Jensen's formula in $Y$ gives $B=m(A)=\sum_{i=1}^s\ln|a_i|>0$.

Uniformly over the noncyclotomic factors, the distance of $H(P)$ from the following finite set tends to zero:

```math
 \mathcal S=\left\{\sum_{i\in J}\ln|a_i|\;\middle|\;
                   \varnothing\ne J\subseteq\{1,\ldots,s\}\right\}.
```

Indeed, $A$ and $D$ have no zeros on the unit circle since any such zero would be common. On a fixed closed annulus about the circle, $R=D/A$ is nonzero and finite. Its radial logarithmic derivative is bounded there, so $|\ln|R(z)||\le C_F|\ln|z||$ by integration from the circle. A root satisfying $z^h=R(z)$ in the annulus therefore has $|z|=1$ when $h>C_F$. On compact subsets outside the unit circle, $A(z)-z^{-h}D(z)$ converges uniformly to $A(z)$. All roots of the sections have bounded modulus by the monic coefficient bound. Applying Rouché's theorem on disjoint small circles around the exterior zeros of $A$ and uniform convergence off these disks shows that exterior roots approach precisely the $a_i$, with their multiplicities. Each noncyclotomic monic unit factor has at least one exterior root by Kronecker's theorem. Its log measure therefore approaches a sum from $\mathcal S$.

By (1), the distance of $d/h$ from $\mathcal S/B$ tends to zero as well. In particular $\liminf d/h\ge\min_i\ln|a_i|/B>0$, and the binary exponent at every factor is bounded below by $I(\min_i\ln|a_i|)-o_F(1)$. The list supplies necessary alternatives. Determining which subsets actually occur is a factorization question. For $A=X^3-X-1$, $D=X^3A(1/X)$, the list has just one entry, $\ln(1.324717957\ldots)$, and the degree fraction tends to one. [The exterior root and degree of the plastic-number example](which-plane-subset-sums-survive-at-an-individual-power.md#the-sharp-measure-bound-at-an-individual-factor)

An example realizes two unequal fractions on the same sections. With $V=X^3-X-1$, $W=X^3V(1/X)$, take the fixed graph $YV^3-W^3=0$. For $h=3q$,

```math
 X^{3q}V^3-W^3=(X^qV-W)(X^{2q}V^2+X^qVW+W^2).
```

The second factor splits over the cube roots of unity into $X^qV-\zeta W$ for the two primitive cube roots $\zeta$. For each $\zeta^3=1$, Rouché's theorem gives exactly one exterior root of $X^q V-c\zeta W$ when $0<c<1$, since $|V|=|W|>0$ on the circle and $V$ has one exterior root $\theta$ (the plastic number). At $c=1$ there is at most one exterior root by continuity and, for large $q$, one near $\theta$ by convergence outside the circle. For $\zeta=1$ this root is real. For the two nonreal $\zeta$ the roots are nonreal conjugates, since $V,W$ are coprime and their quotient is real on the real axis. Those two exterior roots therefore belong to the same rational irreducible factor. The two displayed integral polynomials are coprime since a common root would make $X^qV=W=0$. All remaining factors are cyclotomic with bounded total degree. The section has exactly two noncyclotomic factors for all large $q$, with limiting degree fractions $1/3,2/3$ and limiting log measures $\ln\theta,2\ln\theta$. At $q=8$ their degrees are 10 and 16. The following PARI/GP code checks this finite example exactly.

~~~gp
V=x^3-x-1; W=1-x^2-x^3; q=8;
S=x^q*V-W; T=x^(2*q)*V^2+x^q*V*W+W^2;
if(S*T!=x^(3*q)*V^3-W^3 || gcd(S,T)!=1,error("section factors"));
native_degrees(f)=vecsort(apply(poldegree,select(g->!poliscyclo(g),Vec(factor(f)[,1]))));
if(native_degrees(S)!=[10] || native_degrees(T)!=[16],error("native degrees"));
~~~
