# A symmetric modular equation for the first-drop product and its square argument

Let $G_j$ minimize $2^{\deg P}\|P^{[j]}\|_1$ over minimal polynomials of nontorsion algebraic units, where $P^{[j]}$ raises the roots to the $j$th power with multiplicity. Set $c_m=(G_{64m^6}/1024)\bmod2$ in $\{0,1\}$, $S=\{m:c_m=1\}$ and

```math
 U(q)=q^{-5}\prod_{m\in S}(1-q^m)^4,\qquad
 U_0(q)=q^{-5}\prod_{31\nmid m}(1-q^m)^4.
```

The product $U_0$ uses positive indices throughout. There is a single symmetric polynomial $F\in\mathbb Z[X,Y]$, monic in both variables of degree 15 in each, uniquely specified below. It satisfies $F(U_0(q),U_0(q^2))=0$. If $M$ is the first missing index prime to 31, the defect for the actual minima is

```math
 F(U(q),U(q^2))=-5\cdot8^5 q^{M-146}+O(q^{M-145}).                    \tag{1}
```

Thus the one identity $F(U(q),U(q^2))=0$ over $\mathbb F_3((q))$ would already exclude every first drop. The same holds in characteristic zero and modulo every prime other than two and five. It remains open whether the score product satisfies this identity.

There is an exact distinction before specifying $F$. The series $U(q)$ and $U(q^2)$ are algebraically dependent in both outcomes. Their primitive irreducible relation in characteristic zero has equal degrees in its two variables exactly at the benchmark. There its bidegree is $(15,15)$ and its normalization is $X_0(62)$. After any drop its bidegree is $(2d,d)$, where $d=\max(5,4\sum_{m\in S}m)$, and its normalization is the projective line. These statements use the established alternative that $S$ is either all positive integers prime to 31, or a finite subset containing one, with unchanged bits below $M\ge2$. [Arithmetic input and normalization of the unit](../2026-12-15/the-boundary-slope-and-winding-of-the-first-drop-euler-product.md) · [Earlier modular polynomial involving the separate $j$-series modulo two](../2026-12-15/a-level-31-modular-unit-for-the-first-graeffe-drop.md)

## The two cusp branches

Write $q=e^{2\pi iz}$. The function $U_0=(\eta(z)/\eta(31z))^4$ is a modular unit on $X_0(31)$. It has pole order five at infinity from its product and zero order five at the other cusp by eta inversion. Thus the function has degree five. Pull it back by the two degree-three maps $X_0(62)\to X_0(31)$, $z\mapsto z$ and $z\mapsto2z$, obtaining $X=U_0(q)$ and $Y=U_0(q^2)$. Both now have degree 15. Their poles are precisely the cusps $\infty$ and $1/31$, with pole orders $(5,10)$ at the first cusp and $(10,5)$ at the second. Indeed the first map carries these two cusps to infinity and has respective ramification indices one and two by their cusp widths. The second map has index two at infinity, takes $1/31$ to $2/31$ in the infinity cusp, and its remaining index above that cusp is one. [Degeneracy maps and their degrees](https://web.math.pmf.unizg.hr/~petorli/index_files/Doctoral_dissertation.pdf#page=54)

These two functions generate the whole function field. On the image curve consider $Z=Y/X^2$. At infinity it is $1+8q+O(q^2)$, whereas at $1/31$ it vanishes. Hence the two poles of $X$ map to distinct points of the normalized image. The only preimage of the first point is infinity, and the simple zero of $Z-1$ there forces ramification index one. The degree of the map to the normalized image is therefore one. The minimal polynomial of $Y$ over $\mathbb C(X)$ has degree 15 and is monic with coefficients in $\mathbb C[X]$, since $Y$ has no poles over finite $X$. It has degree 15 in $X$ by the other projection. The dual cyclic isogeny interchanges the two projected elliptic curves and their order-31 subgroups, so interchanging $X,Y$ preserves the irreducible curve. Its defining polynomial is symmetric: an antisymmetric polynomial would be divisible by $X-Y$. Denote its monic normalization by $F$.

Here is a direct integrality check. Put $t=1/U_0(q)\in q^5(1+q\mathbb Z[[q]])$. The Laurent series rings $\mathbb Z[[q]][1/t]$ and $\mathbb Z[[q^{1/2}]][1/t]$ are finite free over $\mathbb Z[[t]][1/t]$ of ranks five and ten. In general, for $t=w^e(1+O(w))$ with integral coefficients, subtract the coefficient of each successive $w^h$ using $w^{h\bmod e}t^{\lfloor h/e\rfloor}$; this constructs the unique decomposition over $\mathbb Z[[t]]$. Consider the characteristic polynomials of multiplication by $U_0(q^2)$ on the first module and by $U_0(q^{1/2})$ on the second. Their product is the expansion of $F$ over the pole $X=\infty$. Indeed above a level-31 point the three cyclic order-two quotients have arguments $2z,z/2,(z+1)/2$. The last two branches are given by $q^{1/2}$ and $-q^{1/2}$, while the underlying level-31 point itself has five local sheets over $X$. Thus the two characteristic polynomials account for all 15 local sheets. Their coefficients lie in $\mathbb Z[[t]][1/t]$, so all coefficients of $F$, already polynomials in $X=t^{-1}$, are integers.

If an explicit linear specification is preferred, take the 256 monomials $X^iY^j$ for $0\le i,j\le15$. Substitute $U_0(q),U_0(q^2)$ and annihilate coefficients at the 451 exponents from $-225$ through $225$, inclusive. This system has one-dimensional kernel. Indeed the combination has pole order at most $225$ at each of the two poles, so a zero of order greater than $225$ at infinity cannot be balanced by poles elsewhere. It must vanish identically and hence is a scalar multiple of $F$. Normalize the coefficient of $Y^{15}$ to one. This determines the universal test polynomial using just the benchmark product.

## The finite branch and the first defect

After a drop write $A=\sum_{m\in S}m$ and $R(q)=U(q)$. The rational function $R$ has degree $d=\max(5,4A)$, since its numerator has constant one and denominator $q^5$. The functions $X=R(q)$ and $Y=R(q^2)$ generate $\mathbb C(q)$. At zero, $X$ has pole order five and $Y/X^2-1=8q+O(q^2)$. The only possible other pole of $X$ is infinity. If infinity is a pole, the identity $R(q^{-1})=q^{10-4A}R(q)$ shows that $Y/X^2$ is unchanged by inversion, so that $Y/X^2-1$ has a simple zero there also. The two poles map to distinct points of the normalized image, since $X$ has pole order $4A-5\ne5$ at infinity and the simple zeros force ramification index one at both poles. The point over $q=0$ again has a single preimage of index one. Thus the primitive relation has degrees $\deg_X=2d$, $\deg_Y=d$.

To compute the defect of the fixed benchmark equation, use the local parameter $w=X^{-1/5}$ near its first pole, choosing the fifth root with $w=q+O(q^2)$. The five local roots of $F(X,Y)$ at that cusp have the expansions

```math
      Y=X^2(1+8\zeta w+O(w^2)),\qquad \zeta^5=1.
```

The ten remaining roots have pole growth $O(X^{1/2})$ by the orders $(10,5)$ at the other cusp. Now put $X=U(q)=U_0(q)(1+4q^M+O(q^{M+1}))$. At the branch $\zeta=1$ the benchmark argument $q'$ determined by $U_0(q')=X$ satisfies $q'=q(1-4q^M/5+O(q^{M+1}))$. The actual value $U(q^2)$ differs from $U_0((q')^2)$ by $-8q^{M-10}(1+O(q))$, since the actual product first changes at relative order $2M$ at this argument. Its differences from the other four roots start with $8(1-\zeta)q^{-9}$, using $M\ge2$. The product of its differences from the remaining ten roots is $q^{-100}(1+O(q))$, since $U(q^2)\sim q^{-10}$. Multiplying these factors and using $\prod_{\zeta^5=1,\ \zeta\ne1}(1-\zeta)=5$ proves (1).

## The polynomial modulo three

The following rows give the coefficients of $X^iY^j$ for $j=i,\ldots,15$, starting with $i=0$. Reflect across the diagonal, counting a diagonal term once. There are 32 nonzero entries before reflection.

```text
0000000000000001
000000000000120
00000000011010
0000002011100
000211101100
20010110000
0102012000
220110000
21020000
0000000
200000
00000
0000
000
00
0
```

For a finite check, set $A(q)=\prod_{1\le m\le450,\,31\nmid m}(1-q^m)^4\bmod(3,q^{451})$. Form a column for $i\le j$ from the coefficients through 450 of $q^{225-5i-10j}A(q)^iA(q^2)^j$, adding the swapped term when $i<j$. The displayed vector kills all 451 rows. After deleting the column $(0,15)$, the remaining 135 columns are independent over $\mathbb F_3$. Hence the displayed vector equals the monic reduction of the integral $F$. The following SageMath code specifies both finite checks; `rows` is the list of strings in the display.

```python
K = GF(3)
R = PowerSeriesRing(K, 'q', default_prec=451)
q = R.gen()
A = R(1).add_bigoh(451)
for m in range(1, 451):
    if m % 31:
        A *= (1 - q**m)**4
B = A(q**2).add_bigoh(451)
left = [A**i for i in range(16)]
right = [B**j for j in range(16)]

def column_term(i, j):
    return q**(225 - 5*i - 10*j) * left[i] * right[j]

pairs = [(i, j) for i in range(16) for j in range(i, 16)]
columns = []
for i, j in pairs:
    term = column_term(i, j)
    if i != j:
        term += column_term(j, i)
    columns.append([term[h] for h in range(451)])
matrix_of_terms = matrix(K, columns).transpose()
coefficients = vector(K, [int(rows[i][j-i]) for i, j in pairs])
assert (matrix_of_terms * coefficients).is_zero()
keep = [i for i, pair in enumerate(pairs) if pair != (0, 15)]
assert matrix_of_terms.matrix_from_columns(keep).rank() == 135
```
