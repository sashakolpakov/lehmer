# When two signed rows on the same support force a binary half-rate

Let $A,B\in\mathbb Z[X]$ have the same support in $[0,w]$, including $0$ and $w$, and have every nonzero coefficient equal to $1$ or $-1$. Suppose $A\ne\pm B$. Let $r$ be a positive odd integer, $q$ a positive power of two, and set

```math
 S(T)=T^q A(T^r)+B(T^r),\qquad
 U(r,w)=r(w+1)\ln(2w+2)\bigl(\ln(3r(w+1))\bigr)^3.
```

A root $\alpha$ of $S$ is inherited from the rows if $A(\alpha^r)=0$, which then also gives $B(\alpha^r)=0$. There is an absolute $C$ such that, whenever $q\ge C U(r,w)$, exactly one monic rational irreducible factor $`P_*`$ has nontorsion roots outside the inherited roots. It occurs once, has degree at least $q-w$, and has $`M(P_*)\ge8/5`$. At **every** width $j\ge1$, ordinary binary sums at any of its roots have largest fair atom at most $2^{-j/2}$ and at least $2^{j/2}$ distinct values. If $q/U(r,w)\to\infty$, its degree divided by $q+rw$ tends to one and $`\liminf\ln M(P_*)\ge\ln\varphi`$, where $\varphi=(1+\sqrt5)/2$. All the constants are independent of both rows and their shared support.

## One large local factor

Write $E=(A+B)/2$ and let $a_2,b_2$ be the orders of vanishing at $1$ of $\bar A,\bar E$ over $\mathbb F_2$, respectively. Both are defined and at most $w$: an agreeing sign exists because $B\ne-A$. Substitution by $T^r$ preserves these orders at $T=1$ since $r$ is odd. Assume $q>2w$ and put $Z=T-1$. In

```math
 S=(T^q-1)A(T^r)+2E(T^r)
```

the first odd coefficient in the $Z$-expansion occurs at $q+a_2$, by reduction modulo two. Below degree $q/2$, the first term contributes zero modulo four. Indeed $v_2\binom qj=v_2(q)-v_2(j)\ge2$ for $0<j<q/2$, since $\binom{q-1}{j-1}$ is odd. Thus the coefficient at $b_2<q/2$ has valuation one and every earlier coefficient has valuation at least two, allowing zero coefficients.

The line from $(b_2,1)$ to $(q+a_2,0)$ supports the lower Newton polygon. Earlier nonzero coefficients lie strictly above it because $e=q+a_2-b_2\ge q-w>w$. Between the endpoints all coefficients have integral valuation at least one, and beyond the right endpoint all valuations are nonnegative. The edge has length $e$ and slope $-1/e$. The Newton polygon counts exactly $e$ roots of $S(1+Z)$ of valuation $1/e$, with multiplicity. A rational $2$-adic irreducible factor through one has all its roots of that valuation and degree divisible by $e$, since its constant coefficient is a rational $2$-adic number. This gives a single irreducible local factor of degree $e$, occurring once. Its unique rational irreducible factor $`P_*`$ also occurs once. The total degree left outside $`P_*`$ is at most $(r+1)w$.

At $q>(r+1)w$, $`\deg P_*\ge q-w>rw`$, so $`P_*`$ cannot divide $A(T^r)$. Its roots are outside the inherited roots. For any nontorsion root $\alpha$ outside the inherited roots, let $d$ be its degree and $H$ its log Mahler measure. The signed ends make $\alpha$ a unit. At an exterior conjugate $z$ the section equation gives $|A(z^r)||z|^{q-rw}\le w+1$. At any other conjugate $|A(z^r)|\le w+1$. The product of all the $|A(z^r)|$ is the absolute value of a nonzero integer. Consequently

```math
                          (q-rw)H\le d\ln(w+1).
```

Voutier's lower bound gives $H\gg1/(\ln(3d))^3$ for nontorsion units, absorbing the finitely many small degrees by finiteness at bounded measure. For $d\le(r+1)w$ the displayed inequality forces $q\ll U(r,w)$. Thus for large enough absolute $C$ only $`P_*`$ can contribute nontorsion roots outside the inherited ones. Its positive measure follows below. [Voutier's effective bound](https://arxiv.org/abs/1211.3110)

## The golden-ratio bound after cancelling the common row factor

Take the monic gcd $G$ of $A,B$ and denote the coprime integer rows $A/G,B/G$ by $A_0,B_0$. Their ends have absolute value one. Normalize their signs separately to have constant coefficient one for the following estimate, which uses only boundary moduli. They still agree modulo two, since the original rows agree there and $\bar G\ne0$. They are unequal by the original nonproportionality. Put

```math
             h=\int_0^1\ln\max\{|A_0(e^{2\pi it})|,
                                      |B_0(e^{2\pi it})|\}\,dt.
```

The continuous boundary maximum $m(t)$ is positive since the rows are coprime. The analytic zero-free outer function

```math
 g(z)=\exp\!\left(\int_0^1\frac{e^{2\pi it}+z}{e^{2\pi it}-z}
                                  \ln m(t)\,dt\right)
```

has $g(0)=e^h$. Both $f=A_0/g$ and $k=B_0/g$ have modulus at most one in the disk, by subharmonicity of the logarithms and the Poisson majorant. Their constant terms equal $e^{-h}$. If $j$ is the first differing coefficient of the rows, $j\ge1$ and the $j$-th Taylor coefficients of $f,k$ differ by at least $2e^{-h}$ in absolute value.

For any analytic disk map $f$ bounded by one, $|[z^j]f|\le 1-|f(0)|^2$ for $j\ge1$. Indeed average $f$ over rotations by $j$-th roots of unity and write the result as a disk map in $z^j$. Schwarz–Pick bounds its derivative at zero; constant maps satisfy the same estimate. Applying this to both rows gives $e^{-h}\le1-e^{-2h}$, or $h\ge\ln\varphi$. The constant is attained by $1-X-X^2$ and $1+X-X^2$. They have equal moduli on the unit circle since one is the negative reciprocal of the other, and each has measure $\varphi$. For the original signs, Jensen in $Y$ gives $m(YA_0+B_0)=h$ as well. [The explicit golden sections](a-half-rate-at-the-six-term-golden-relation-on-dyadic-slopes.md)

## Transferring this measure to the individual factor

Use the original signs for the reduced plane equation $F=YA_0+B_0$. It is absolutely irreducible as the graph of a reduced rational function. Write $w_0=w-\deg G$ for the common row degree. At slope $(r,q)$, with $q>rw$, its directional exponent width is $D=q+rw_0$. A root of $`P_*`$ is a root of the reduced section since it is outside the inherited roots. Put $`d=\deg P_*`$ and $\rho=d/D$; then

```math
       1\ge\rho\ge\frac{q-w}{q+rw},\qquad d\le q+rw.
```

For integers $K,L\ge1$ the finite mixed-area strip and digit estimate at this unit gives

```math
 \ln M(P_*)\ge
    \left(\rho-\frac{w_0L}{D}\right)J_K(h)
                           -\frac{d\ln(10KqL)}{qL},                    \tag{1}
```

where $J_K(s)=\ln\vartheta(1/K)-\ln\vartheta(e^{2s}/K)$ and $\vartheta(v)=\sum_{i\in\mathbb Z}e^{-vi^2}$. The finite inequality applies to each plane curve separately. Its displayed constants do not depend on its coefficients or vary with the curve. It uses coprimality of $r,q$, which follows from their parities and the dyadic hypothesis. It holds for a cyclotomic factor too, since its proof only needs integral norm separation and an algebraic degree for the strip. [Mixed-area strip and digit estimate, equation (3)](how-ordinary-binary-rates-vary-along-primitive-plane-sections.md#comparing-one-factor-with-the-plane)

Take $L=\lceil\sqrt{q\ln(2Kq)/(w+1)}\rceil$. For each fixed $K$, both $w_0 L/D$ and the last term in (1) tend to zero uniformly as $q/U(r,w)\to\infty$, and $\rho\to1$. Indeed $U(r,w)\gg(rw)+(w+1)\ln(2(w+1))$. If $v=q/(w+1)$, the assumption implies $v\to\infty$ and $\ln(2(w+1))/v\to0$, which also gives $(w+1)\ln(2Kq)/q\to0$. The multiplier of $J_K(h)$ in (1) is eventually positive, so monotonicity gives the lower bound with $J_K(\ln\varphi)$. Gaussian summation gives $J_K(\ln\varphi)\to\ln\varphi$ as $K\to\infty$. Thus $`\liminf\ln M(P_*)\ge\ln\varphi`$. In particular some absolute finite $C$ guarantees $`M(P_*)\ge8/5`$ throughout $q\ge C U(r,w)$, since $8/5<\varphi$.

The scalar binary peak bound at log measure $H$ is $\exp[-jI(H)]$ at width $j$, where $I(s)=((1+t)\ln(1+t)+(1-t)\ln(1-t))/2$ and $t=\sqrt{1-e^{-2s}}$. It increases in $s$. At $s=\ln(8/5)$ the first seven terms of $\sum_{u\ge1}(39/64)^u/(2u(2u-1))$ exceed $347/1000>\ln2/2$. This proves the claimed half-rate both for the peak and for distinct ordinary sums. [Scalar peak estimate](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

## A finite-prime alternative for two readings

Let $x\in\mathbb F_p^\times$ have order at least $n=\lceil\log_2p\rceil$, and $a=\lfloor\log_2 n\rfloor$. Assume $q\ge C U(r,w)$ and $q+rw<a$. If $S(x)=0$ and $A(x^r)\ne0$, any factor of $S$ vanishing at $x$ is outside the inherited factors. A cyclotomic factor $\Phi_l$ would have $l\ge n$ and hence $\varphi(l)\ge\sqrt{n/2}>a$ for the admissible large widths, contradicting $\deg S<a$. Thus $`P_*(x)=0`$. Also $`M(P_*)\le M(S)\le\sqrt{2(w+1)}`$ by Parseval and Jensen. For a nonzero signed word $W$ of width $j\le a$, the integer resultant obeys

```math
              |\mathrm{Res}(P_*,W)|\le a^d M(P_*)^{j-1}\lt p .
```

Indeed $w+1\le a$, $d<a$, and $p>2^{2^a-1}$. A modular return makes this resultant divisible by $p$ and so zero over the integers. Conversely $`P_*\mid W`$ gives a modular return. Therefore every binary equality partition through width $a$ agrees with the partition at a complex root of $`P_*`$. The half-rate holds at the original width.

For a finite test, start with any partition $I,J$ of $`\{0,\ldots,w\}`$. Let $\Sigma_I,\Sigma_J$ be the sets of binary sums of the powers of $y=x^r$ on the respective masks. If two **different pairs of values** have the same reading under

```math
                 (u,v)\longmapsto (1+x^q)u+(x^q-1)v,
                      \qquad (u,v)\in\Sigma_I\times\Sigma_J,
```

take their signed word differences $E$ on $I$ and $K$ on $J$. Both evaluated differences are nonzero because $x^q\ne\pm1$, as $2q<n$. The equality gives $x^q(E+K)(y)+(E-K)(y)=0$. Since $E,K$ have disjoint support, $A=E+K$ and $B=E-K$ are nonproportional signed rows with identical support. Also $A(y)\ne0$, since $A(y)=0$ in this equation would imply $2E(y)=0$. Trimming a common initial power of $X$ gives rows of width at most $w$ satisfying the same test. Conversely, any such matched-support return with $A(y)\ne0$ gives distinct pairs for the partition by agreeing and opposite signs, since every signed sum on a mask is a difference of binary sums. It follows that either the prime has the half-rate, or **every** such map on partial-sum values is injective. On an injective mask, the reading takes exactly $`|\Sigma_I|\,|\Sigma_J|`$ values. They all occur, up to the fixed translation $\sum_{i\in J}y^i$, among ordinary binary sums of the original two rows: choose equal bits on $I$ and complementary bits on $J$.

For a concrete factorization with inherited nontorsion roots, take $G=1-X^3-X^6$ and multiply both golden rows $X^2-X-1$ and $1-X-X^2$ by $G$. Their supports remain identical and all occupied coefficients are signs. At $(r,q)=(1,128)$ the rational factor degrees are $6$ and $130$. The first factor is inherited, and the second is the golden section from the companion result. The degree-128 Newton edge occurs inside the second factor. These degree checks use exact rational factorization and a $2$-adic factorization at precision eight.

~~~gp
A=x^2-x-1; B=polrecip(A); G=1-x^3-x^6; q=128;
H=x^q*A+B; S=G*H;
if(!polisirreducible(G) || !polisirreducible(H) || poldegree(H)!=130,error("rational factors"));
if(vecsort(apply(poldegree,Vec(factorpadic(S,2,8)[,1])))!=[2,6,128],error("local degrees"));
~~~
