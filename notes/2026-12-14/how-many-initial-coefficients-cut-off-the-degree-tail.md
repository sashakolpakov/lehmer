# How many initial coefficients cut off the degree tail?

Take a positive square $h=m^2$ and a monic integer polynomial $A$ of degree $h$. Put $R_h=\log(h+2)$ and require every seed root to have modulus greater than $R_h$. Suppose

```math
             A(X)=A(0)+O(X^L),\qquad 1\le L\le h .
```

Thus the coefficients in positions $1,\ldots,L-1$ vanish. Consider the irreducible factors of $`X^{h+2m}A\pm A^*`$, where $`A^*=X^h A(1/X)`$. There is a sharp leading constant for a degree cutoff based on the length of this initial zero interval.

* Fix $r>1$ and $\eta>0$. If $L\ge(1/2+\eta)\log h/\log\log h$ at every sufficiently large $h$, then every noncyclotomic factor in those sections has $M(P)>r$ beyond an effective threshold, given an onset for the hypothesis. At all remaining stages every factor has bounded degree. This yields a finite verification of a positive determinant margin throughout this family.
* At the critical scale $L=\lfloor\log m/\log R_h\rfloor$, **every admissible polynomial $P$ still occurs** at all sufficiently large stages $m=j!$ in the minus sections. The seed may be required to be Eisenstein at two. One seed can realize any prescribed finite catalogue simultaneously. In fact the longest prefix for a fixed factor can be determined to within a bounded number of coefficients from its smallest exterior root modulus.

The target determinant is evaluated at the degree of the factor. Writing $d=\deg P$, it satisfies $R_{d^2}(P)=\Delta_{d^2}(P)/\Delta_{d^2-1}(P)\ge M(P)^2$. The lower construction preserves $P$ itself, including all its original determinant ratios. [Gram inequality and admissible list](one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md) · [The square-degree representation](when-a-growing-shift-cuts-off-the-degree-tail.md)

## Removing the upper tail

Let $p_j=\sum_{A(\alpha)=0}\alpha^{-j}$ with multiplicity. The Taylor series of $\log(A(z)/A(0))$ at zero is $-\sum_{j\ge1}p_jz^j/j$ for $|z|<R_h$. The zero prefix implies $p_j=0$ for $1\le j<L$. At every other $j$ one has $|p_j|\le h R_h^{-j}$. Since $A$ is real, the $p_j$ are real. On $z=\rho e^{i\theta}$ with $1<\rho\le r<R_h$ this gives the exact expansion

```math
 \log|A^*(z)/A(z)|-h\log\rho
     =\sum_{j\ge L} p_j\frac{\rho^j-\rho^{-j}}{j}\cos(j\theta).
```

The factor $(\rho^j-\rho^{-j})/(j\log\rho)$ is at most $2r^j$ by integration of the exponential. Consequently the finite comparison

```math
                  \frac{h(r/R_h)^L}{1-r/R_h}\lt m                    \tag{1}
```

excludes every root of either section in $1<|z|\le r$. Indeed $`|A^*/A|<\rho^{h+2m}`$ there. Every noncyclotomic irreducible factor is monic of constant term of magnitude one, so it has an exterior root and its measure exceeds $r$.

For an explicit stopping rule choose an integer $H$ beyond the onset of the prefix condition with

```math
 \log\log H>0,\qquad \log(H+2)\ge2r,\qquad
 \log\log H\ge\frac{1+2\eta}{\eta}\log r,\qquad H^{\eta/2}>2 .
```

All these conditions persist for larger $h$. There $L\log(R_h/r)\ge(1/2+\eta/2)\log h$, proving (1). Factors in all stages $h<H$ have degree at most $2H+2\lceil\sqrt H\rceil$. To obtain a numerical margin, enumerate through this degree the admissible polynomials of measure at most $r$, using the coefficient bound $|[X^i]P|\le r\binom di$. Each determinant ratio is rational and strictly greater than one. Take the minimum of those ratios and $r^2$, using just $r^2$ if the list is empty.

For a concrete finite calculation take $r=6/5$. At square stages $h=m^2\ge16$ require

```math
                 L\ \ge
          \ \left\lceil\frac{\log(2m)}
             {\log\bigl(R_h/(6/5)\bigr)}\right\rceil .                 \tag{2}
```

Then $R_h>2r$, so $(r/R_h)^L\le1/(2m)$ gives (1). The unrestricted smaller stages have $m=1,2,3$, with factor degree at most $24$. The exhaustive census already supplies the entire finite check. Among the admissible polynomials through degree 24, only the degree-ten and degree-eighteen sources and their reflections have measure at most $6/5$. All four have exact own-degree Gram ratios above $36/25$. Thus **every admissible factor of every section in this example satisfies $R_{d^2}(P)>36/25$**, including the smaller stages. The two integer margins can be compared as $25\Delta_{d^2}>36\Delta_{d^2-1}$. [Published low-degree census](https://doi.org/10.1080/10586458.2008.10128872) · [Identification of the four polynomials](the-rational-degree-series-at-bounded-stable-degree.md#the-exact-series-at-stable-degree-55-and-threshold-65) · [Exact determinant checks](reading-the-degree-cutoff-from-a-determinant-count.md#an-exact-evaluation-on-an-infinite-family)

## How long a zero interval one prescribed factor admits

Fix a nonempty squarefree product $P$ of admissible polynomials. Write $d=\deg P$ and $u=\min_{P(\alpha)=0,\ |\alpha|>1}|\alpha|$. Reciprocity and Kronecker give $u>1$, and $P(0)=1$. Put $R=\log(h+2)$, $h=m^2$ and, for $R>u$, let
```math
                       K=\frac{\log m}{\log(R/u)} .
```
For every sufficiently large $m$ divisible by the order of $X$ in $(\mathbb F_2[X]/(P\bmod2))^\times$, the greatest feasible prefix for this $P$ satisfies
```math
          \lfloor K\rfloor-d-3\ \le\ L_{\max,P}(m)\ \le\ \lceil K\rceil .
                                                                    \tag{3}
```
The lower bound works in the minus section with an Eisenstein seed satisfying $`\|A\|_1\le R^h\exp(h/\log h)`$, where $`\|A\|_1`$ is the sum of absolute coefficients. The upper bound holds for either sign without this coefficient restriction or irreducibility of the seed. In both cases all seed roots must have modulus greater than $R$. In particular (3) holds on the common factorial schedule $m=j!$ for each fixed finite catalogue, with an onset depending on the catalogue. For the upper bound, take $r=u$ in (1). If $L\ge\lceil K\rceil+1$ and $R>2u$, its left side is at most $mu/(R-u)<m$. This excludes a specific exterior root of $P$ from the section.

### A polynomial with the prescribed values at inverse pairs

Set $L=\lfloor K\rfloor-d-3$, positive for all large $m$. At the roots of $P$, choose values $w_\alpha$ satisfying $w_{1/\alpha}=\alpha^{2m}w_\alpha$. Give each interior root $\alpha$ the value one and its exterior partner $1/\alpha$ the value $\alpha^{2m}$. For each root on the unit circle give $\alpha$ the value $\alpha^{-m}$. These assignments respect complex conjugation. Choose conjugation-symmetric logarithms $l_\alpha$ of the values, real at real roots. There are no roots at $\pm1$, real exterior values are positive, and nonreal inverse pairs on the unit circle permit opposite arguments. The logs vanish at interior roots, are $O(1)$ at roots on the unit circle and are $O_P(m)$ at exterior roots.

Let $\ell_\alpha$ denote the Lagrange basis polynomial of degree below $d$ at $\alpha$. For a positive integer $t$ form the real polynomial
```math
 D_t(X)=1+X^L\sum_{P(\alpha)=0}\ell_\alpha(X)
              \frac{\exp(l_\alpha/t)-1}{\alpha^L}.
```
It is one modulo $X^L$ and $D_t(\alpha)^t=w_\alpha$. For $t\ge\max|l_\alpha|$ one has $|\exp(l_\alpha/t)-1|\le e|l_\alpha|/t$. The Lagrange polynomials have bounded coefficient norms depending only on $P$. On $|z|\le R$ the absolute value of $D_t-1$ is therefore bounded by
```math
          \frac{C_P R^{d-1}}t\bigl(R^L+m(R/u)^L\bigr).
```
Choose $t$ to make this less than $1/2$. One can take $t\ll_P m+R^{d-1}(R^L+m(R/u)^L)$. Since $(R/u)^K=m$ and $R^L\le m^{1+o_P(1)}$, this gives $t=O_P(h/R^4)$ at the chosen $L$. Put $W=D_t^t$ and $n=t(L+d)$, so $\deg W\le n=O_P(h/R^3)$ as $L=O_P(R)$. On the disk $|W|\ge2^{-t}$. In coefficient norm $`\|D_t-1\|_1\ll_P (1+m u^{-L})/t`$, giving $`\|W\|_1\le\exp(O_P(m))`$.

### Preserving the inverse-pair equations over the integers

Work in the power basis of $\mathbb R[X]/(P)$ and use $\mathop{\mathrm{rem}}_P$ for its degree-below-$`d`$ representative. Negative powers of $X$ belong to the integral order since $P(0)=1$. The linear involution
```math
                   \tau_m(v)=X^{-2m}v(1/X)\pmod P
```
has an integral matrix of norm $\exp(O_P(m))$. Indeed substitution by $1/X$ has a fixed integral matrix by reciprocity, and multiplication by $X^{-2m}$ is a power of a fixed integral matrix. The remainder $v=\mathop{\mathrm{rem}}_P W$ is fixed by $\tau_m$ by the prescribed values at all the distinct roots. For an integer $q\ge1$, round the coefficients of $qv/2$ to the nearest integers and apply $1+\tau_m$. The result $M_q$ is an integral fixed vector with $`\|M_q-qv\|_1\le\exp(O_P(m))`$.

Set
```math
  V=1+X^L\mathop{\mathrm{rem}}_P[X^{-L}(v-1)],\qquad
  V_q=q+X^L\mathop{\mathrm{rem}}_P[X^{-L}(M_q-q)] .
```
These polynomials have degree below $L+d$. The first represents $v$ modulo $P$ and the second represents $M_q$. Their difference $V_q-qV$ has coefficient norm $\exp(O_P(m+L))$ at most, by the matrix bound for multiplication by $X^{-L}$. The real polynomial $E=(W-V)/(PX^L)$ is well defined by the two congruences and $P(0)=1$. Round $qE$ coefficientwise to an integer polynomial $U_q$ of the same or lower degree and put $J=V_q+PX^L U_q$. Thus $J\equiv q\pmod{X^L}$ and $X^{2m}J(X)=J(1/X)\pmod P$.

The disk error of $J-qW=(V_q-qV)+PX^L(U_q-qE)$ is at most
```math
            C_P^{m+L}(n+L+d+2)R^{n+L+d}
```
for a fixed sufficiently large $C_P>1$, since each coefficient rounding contributes at most $1/2$. Choose $q$ as the ceiling of $2^{t+2}$ times this bound. It follows that $|J|\ge1$ on the disk. Also $\deg J\le\max(n,L+d)<h$ eventually. Bounding the same error in coefficient norm and using $`\|W\|_1\le\exp(O_P(m))`$ gives
```math
 \log\|J\|_1\ll_P t+m+L+(n+d+L)\log(2R)
                      =o_P(h/\log h).                              \tag{4}
```

### The monic seed

Let $U=\mathop{\mathrm{rem}}_{X^L}(1/P)$ be the integral inverse of $P$ modulo $X^L$. Form
```math
 \begin{aligned}
 A_0&=X^h+X^L\mathop{\mathrm{rem}}_P[X^{-L}(X^{-m}-X^h)],
 \\ A&=A_0+2N J+2c P U,\qquad c\in\{0,1\},\qquad N=\lceil 2R^h\rceil .
 \end{aligned}
```
The order condition gives $X^m=X^h=1$ modulo $(2,P)$, so the remainder in $A_0$ has even coefficients. The constant of $PU$ is one and $PU\equiv1\pmod{X^L}$. Choose $c$ to make $A(0)\equiv2\pmod4$. The resulting polynomial is monic, Eisenstein at two, and constant modulo $X^L$ since every added term has degree below $h$ and satisfies the prefix condition.

The coefficients of $A_0-X^h$ have total magnitude $\exp(O_P(h+m+L))$ by the fixed matrices for $X$ and $X^{-1}$, and this polynomial has degree below $L+d$. Also $`\|U\|_1\le\exp(O_P(L))`$ by the coefficient recursion for $1/P$. Hence on $|z|\le R$ one has $|A_0-X^h|+2|PU|=o_P(R^h)$, since $L+d=o(h)$ and $R\to\infty$. The term $2NJ$ strictly dominates $A_0+2cPU$ on that whole disk. Estimate (4) gives $`\|A\|_1\le R^h\exp(h/\log h)`$ for all sufficiently large $m$. Finally $A_0\equiv X^{-m}\pmod P$, $J$ is fixed by $\tau_m$, and $PU\equiv0\pmod P$. Thus $X^{2m}A(X)=A(1/X)\pmod P$, proving $`P\mid X^{h+2m}A-A^*`$.

## Which fixed factors survive a second term in the prefix length

Let $a=\log m$, $b=\log R$, and take any fixed real $\gamma$. Prescribe the integer prefix

```math
                 L_\gamma=\left\lceil\frac{a}{b}
                                   +\gamma\frac{a}{b^2}\right\rceil .
```

At every sufficiently late factorial stage, a fixed admissible factor $P$ occurs with this prefix **exactly when its smallest exterior root modulus is at least $\exp(\gamma)$**. This includes equality. To see it, let $v=\log u>0$. The center of (3) has the exact expansion

```math
       \frac{a}{b-v}=\frac{a}{b}+v\frac{a}{b^2}
                          +\frac{v^2a}{b^2(b-v)} .
```

For $\gamma>v$ the prescribed prefix eventually exceeds the upper bound in (3), since $a/b^2$ tends to infinity. For $\gamma<v$ it eventually lies below the lower bound. At equality the positive last term tends to infinity and absorbs the finite loss $d+3$ and both roundings. Thus $\gamma=0$ retains every fixed admissible polynomial, even with the ceiling in place of the floor. The onset can depend on $P$. Deciding whether a single positive determinant margin covers all the factors retained at $\gamma=0$ remains open.
