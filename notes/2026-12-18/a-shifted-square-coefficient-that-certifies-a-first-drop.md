# A shifted-square coefficient that certifies a first drop

For a monic irreducible polynomial $P$ of a nontorsion algebraic unit, let $P^{[n]}$ have the $`n`$th powers of its roots, counted with multiplicity. Let $G_n$ be the minimum of $2^{\deg P}\lVert P^{[n]}\rVert_1$, where the norm sums the absolute coefficients. The benchmark uses $P_0(T)=T^{10}+T^9-T^7-T^6-T^5-T^4-T^3+T+1$. A first drop means that $G_n<2^{10}\lVert P_0^{[n]}\rVert_1$ at some width $n=64\cdot2^j$, $j\ge0$.

Take the actual score bits $c_m=(G_{64m^6}/1024)\bmod2$ in $`\{0,1\}`$ and $`S=\{m\ge1:c_m=1\}`$. Write $\delta(q)$ for the modular discriminant reduced modulo two. Work over $\mathbb F_2$ and define

```math
 V(q)=q^{-30}\prod_{m\in S}(1-q^m)^{24},\qquad
 F(q)=V(q)\delta(q^{31}),\qquad
 d_u=[q^{31u^2-30}]F(q)\quad (u=3,9,15,\ldots).
```

**One reading $d_u=1$ proves a first drop.** If the benchmark persists, every reading is zero. After a first drop every sufficiently late reading is one, with an explicit cutoff. Write $M$ for the first index prime to $31$ with $c_M=0$, $b=(17/6)^{1/6}$, $L=\lceil bM\rceil-1$ and $a=\lfloor L/31\rfloor$. Then

```math
         u>1+\frac{3}{31}\big(L(L+1)-31a(a+1)-2M\big)
                       \quad\Longrightarrow\quad d_u=1.                \tag{1}
```

Consequently zero readings at arbitrarily large $u$ would establish persistence. Even one zero at $u$ forces $bM(bM+1)>(31/3)(u-1)$ if a drop occurs. This is a bound on the first omitted selector index, whose ordinary score width is $64M^6$.

## Why the shifted square isolates one coefficient

The arithmetic input is that $S$ is the set of all positive nonmultiples of $31$ under persistence. After a drop $S\subseteq[1,bM)$, with $M$ and every multiple of $31$ absent. The discriminant satisfies $\delta(q)=q\prod_{m\ge1}(1-q^m)^{24}=\sum_{v\ge1,\ v\ {\rm odd}}q^{v^2}$ over $\mathbb F_2$. [Score parity and the level-31 unit](../2026-12-15/a-level-31-modular-unit-for-the-first-graeffe-drop.md) · [Cutoff after the first missing selector](../2026-12-15/how-a-first-drop-changes-a-positive-fraction-of-the-modular-coefficients.md) · [Discriminant modulo two](https://www.numdam.org/item/CRMATH_2012__350_7-8_343_0/)

Under persistence $V(q)=\delta(q)/\delta(q^{31})$, so $F(q)=\delta(q)$. Since $3\mid u$, the integer $31u^2-30$ is $6\bmod9$ and cannot be a square. This proves $d_u=0$.

After a drop $q^{30}V(q)$ is a polynomial with constant coefficient one and degree $D=24\sum_{m\in S}m$. The constant coefficient pairs with $q^{31u^2}$ in $\delta(q^{31})$ and contributes one to $d_u$. Another contribution would require an odd integer $v<u$ with $0<31(u^2-v^2)\le D$. The smallest possible difference is $31(u^2-(u-2)^2)=124(u-1)$. Thus $124(u-1)>D$ gives $d_u=1$. Summing through $L$, omitting the multiples of $31$ and $M$, gives $D\le12(L(L+1)-31a(a+1)-2M)$, proving (1).

There is a partition formulation using only the bits. Let $B=S\cup31\mathbb Z_{>0}$. The two parts of this union are disjoint and $F(q)=q\prod_{m\in B}(1+q^{8m})^3$. At $u=6k+3$, the reading is the parity of the number of partitions of

```math
                        31\frac{(3k+1)(3k+2)}2
```

using three distinguishable copies of each part in $B$, each copy usable once. The criterion leaves open whether these actual parity readings vanish infinitely often. [Related fourth-power coefficient criterion](../2026-12-15/extracting-fourth-power-coefficients-from-the-first-drop-series.md)

## The exact length of agreement with the modular form

If $M$ is the first missing nonmultiple of 31, then, in $\mathbb F_2[[q]]$,

~~~math
             F(q)-\delta(q)=q^{8M+1}+O(q^{8M+2}).
~~~

Indeed $F/\delta$ is the product of $(1-q^m)^{-24}=(1-q^{8m})^{-3}$ over the missing nonmultiples. The factor at $M$ has coefficient one at $8M$ and every later factor begins changing the product at a higher degree. Multiplication by $\delta(q)=q+\cdots$ gives the stated first discrepancy. This measures closeness in the Fourier expansion even when $M$ is arbitrarily large.

## Using the original widths on a linear schedule

The same certificate works with $c_m=(G_{4096m}/1024)\bmod 2$. Under persistence the retained indices are again the positive integers prime to 31. After a drop they lie below $(17/6)M$ for the first missing nonmultiple $M$ on this schedule. Thus (1) holds with $b=17/6$, and every observed zero gives a lower bound of order $\sqrt u$ on $M$ under the drop hypothesis. On this schedule $4096M$ is within an absolute factor of the first dyadic drop width, with an additive $O(4096)$ at small widths. The coefficient proof uses only the arithmetic description of the retained indices. [Linear schedule and dyadic-width comparison](the-angular-tail-of-the-first-drop-euler-product.md#reading-the-original-dyadic-width-on-a-linear-scale)
