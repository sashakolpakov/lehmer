# A reciprocal resultant bound for the pinned coefficient

Let $A$ be a monic integer polynomial of degree $m$, with constant coefficient $m$, trace $m$, one root $\theta\in(m,m+1)$ and all its other roots inside the open unit disk. Write $a_1=[X]A$, $n=m-1$, $\delta=\theta-m$ and $`H=|\mathop{\mathrm{Res}}(A,A^*)|`$, with $`^*`$ denoting reversal. Then
```math
 H^{1/n}\le (\theta^2-1)^{1/n}(\theta+1)^2(1-m^2/\theta^2).
 \tag{1}
```
In particular, uniformly over the row as $m\to\infty$,
```math
 \frac{a_1+1}{m}\ge (1/2-o(1))\frac{H^{1/(m-1)}}{m}.
 \tag{2}
```
This provides a positive percentage whenever an integer calculation gives $H^{1/(m-1)}\ge c m$. Below is an infinite family where a single gcd over a finite field certifies that inequality.

## Proof of the bound

Write $A=(X-\theta)B$, with $B$ monic, real and strictly disk stable. For a real monic stable polynomial $B$ of degree $n\ge1$ with constant $b$, its Schur transform $`C=(B-bB^*)/[X(1-b^2)]`$ is monic and stable of degree $n-1$, by Rouché on the unit circle. The identities $`B=XC+bC^*`$ and $`B^*=C^*+bXC`$ give
```math
 |\mathop{\mathrm{Res}}(B,B^*)|=(1-b^2)^n|\mathop{\mathrm{Res}}(C,C^*)|.
```
Indeed $`B^*-bB=(1-b^2)C^*`$, and taking products at the roots of $`C^*`$ gives $`|\mathop{\mathrm{Res}}(B,C^*)|=|\mathop{\mathrm{Res}}(XC,C^*)|=|\mathop{\mathrm{Res}}(C,C^*)|`$ since $`C^*(0)=1`$. Iterating the identity shows $`|\mathop{\mathrm{Res}}(B,B^*)|\le(1-b^2)^n`$. In the given class $|b|=m/\theta$. Factoring $`A^*=(1-\theta X)B^*`$ therefore gives
```math
 H=(\theta^2-1)\prod_{B(\alpha)=0}|1-\theta\alpha|^2\ |\mathop{\mathrm{Res}}(B,B^*)|,
```
which implies (1). The polynomial $A$ is irreducible since a monic integer factor containing only interior roots would have nonzero constant term of modulus below one. Its constant term excludes reciprocity, so $H>0$. Since $(\theta+1)^2(1-m^2/\theta^2)=(1+1/\theta)^2(\theta+m)\delta$ and $a_1+1\ge(m-2-1/m)\delta$ by the [reciprocal trace inequality](one-low-coefficient-of-a-pisot-polynomial-with-trace-and-constant-term-equal-to-its-degree.md#from-one-integer-coefficient-to-a-salem-number), (2) follows.

For each prime $p$ set $`h_p=\deg\gcd(\bar A,\overline{A^*})`$ in $\mathbb F_p[X]$. Multiplication by $`A^*`$ on $\mathbb Z[X]/A$ has determinant of absolute value $H$ and nullity $h_p$ modulo $p$. Its Smith normal form gives $p^{h_p}\mid H$. One can also use higher powers of $p$ in the Smith factors or multiply the contributions of different primes. For instance, $p\ge c m$ and $h_p\ge m-O(m/\log m)$ imply a fixed positive fraction by (2).

## A family with one large gcd

Take $m=32p$ for sufficiently large primes $p$, put $N=m/2$, $k=N-3$, $C=m-1$ and $l=(m-2)/2$. Use the degree-$`k`$ and degree-$`(k-1)`$ consecutive interlacing polynomials $g,I$ in the [Chebyshev construction](one-low-coefficient-of-a-pisot-polynomial-with-trace-and-constant-term-equal-to-its-degree.md#prescribing-the-trace-and-degree-without-losing-the-limit). Set
```math
 P=Y^3-4Y-1,\qquad K_C=(l(2Y+1)+Y)g+p\big((Y^2-4)g-P I\big).
```
Let $y=X+X^{-1}$ and define
```math
 S=X^N(Pg)(y),\qquad A=S-(X-1)X^{N-1}(y+2)K_C(y).
```
The real root $t>2$ of $P$ is its only root outside $(-2,2)$. The compact roots $v_1,v_2$ lie in $(-2,-3/2)$ and $(-3/10,-1/5)$ respectively by sign changes. The sign of $l(2v_i+1)+v_i+p(v_i^2-4)$ is negative at $v_1$ and positive at $v_2$ for large $p$. For the latter, dividing by $m$ gives a limit at least $1/5-4/32>0$. These signs agree with those of $r'(v_i)$ for $r=P/(Y-t)$. At a new root $v$ of $g$, the residue of $K_C/(rg)$ is $p(t-v)I(v)/g'(v)>0$. The compact roots of $P$ cannot be new roots of $g$, since $P$ is irreducible and has $t>2$ as a conjugate. All residues are therefore positive, so the [even-degree winding calculation](one-low-coefficient-of-a-pisot-polynomial-with-trace-and-constant-term-equal-to-its-degree.md#realizing-every-sufficiently-large-degree) gives one exterior root $\theta>m$ and all other roots strictly inside the disk.

The leading two coefficients of $K_C$ are $C,l-C-p$. In fact $g=Y^k-Y^{k-1}-(k-1)Y^{k-2}+\cdots$, and the corresponding expansion with $k-1$ in place of $k$ applies to $I$, so the coefficient of $Y^k$ in $(Y^2-4)g-P I$ is $-1$. Reversal symmetry of $S$ gives $[X]S=-1$. Expanding the other term in $A$ yields $A(0)=m$, $[X^{m-1}]A=-m$, and $a_1+1=l-p$. The reciprocal trace inequality applies already for $\theta>m$, giving $\theta-m<1$ for large $p$. Thus these are pinned inputs, with $(a_1+1)/m\to15/32$.

Modulo $p$, the reciprocal monic polynomial $X^k g(X+X^{-1})$ divides $A$ and $`A^*`$. Its degree is $2k=m-6$. Consequently the liminf of $H^{1/(m-1)}/m$ is at least $1/32$, since $p^{(m-6)/(m-1)}/m\to1/32$. Thus the gcd certificate alone recovers a lower coefficient fraction of $1/64-o(1)$.

## Size of this resultant on the unscaled padding

For the odd construction with fixed $P,K$ and the unscaled Chebyshev correction, $H^{1/(m-1)}$ stays bounded as $m\to\infty$. Indeed $`H=|\mathop{\mathrm{Res}}(A,D)|`$ for $`D=XA+A^*`$. At each of the $2k$ new roots $\zeta=e^{i\phi}$ of $D$ with $v=\zeta+\zeta^{-1}$, the construction gives $|A(\zeta)|=|(\zeta-\zeta^{-1})vP(v)I(v)|$. Here $|I(v)|=2|\sin(\phi/2)|\le2$ by the Chebyshev formula for $I$ at a root of $g$. These $2k$ factors are bounded by $8\max_{[-2,2]}|P|$. The remaining number of factors is fixed, since all other roots of $D$ belong to $(X^2+1)X^{\deg P}P(X+X^{-1})$. For each such root $z$, the root locations of $A$ give $|A(z)|\le(|z|+m+1)(|z|+1)^{m-1}$. Multiplying the bounds proves the claim. Thus the positive gcd test (2) requires other estimates on this family.

For explicit checks of the scaled construction, PARI/GP polynomial gcd, resultant, and the [exact Schur test](one-low-coefficient-of-a-pisot-polynomial-with-trace-and-constant-term-equal-to-its-degree.md#exact-checks-in-both-parities) give the following values. The exterior signs at $m,m+1$ are $-,+$ and the strict Schur test on $`A^*-mA`$ passes in each row.

| $p$ | $m$ | $a_1+1$ | $h_p$ | $v_p(H)$ |
|---:|---:|---:|---:|---:|
| 2 | 64 | 29 | 60 | 62 |
| 3 | 96 | 44 | 90 | 90 |
| 5 | 160 | 74 | 154 | 181 |
| 7 | 224 | 104 | 218 | 218 |
