# Short power hits force binary anti-concentration at every prime

Fix $`A,C>0`$ and a nonzero rational number $`r\ne\pm1`$. There is an $`\epsilon>0`$ such that, at every sufficiently large prime $`p`$ where $`r`$ is defined, every $`x\in\mathbb F_p^\times`$ satisfying $`x^b=r\bmod p`$ for some $`1\le b\le A\log p`$ obeys

```math
 \max_{y\in\mathbb F_p}\Pr\left(\sum_{i=0}^{N-1}\xi_i x^i=y\right)
 \le p^{-\epsilon},\qquad N=\lceil C\log p\rceil .
```

The digits are independent fair bits. In particular the support has at least $`p^\epsilon`$ elements. The same conclusion holds if $`x^b`$ is any root modulo $`p`$ of the minimal polynomial of a fixed nonzero algebraic number that is not a root of unity. Every multiplicative order of $`x`$ is allowed. The exponent can depend on the fixed target. For exponents $`b`$ growing as a power of $`p`$, a different estimate counts collisions outside a set of primes of density zero. [Binary sum growth when a power hits a small rational](binary-sum-growth-when-a-power-hits-a-small-rational.md)

## A uniform inequality for targets of bounded degree

Fix an integer $`D\ge1`$. There exist $`c_C>0`$ and $`\delta_0(C,D)>0`$ with the following property. Fix $`0\lt\delta\lt\delta_0(C,D)`$. At every sufficiently large prime $`p`$ (depending only on $`C,D,\delta`$), suppose some atom at $`x\in\mathbb F_p^\times`$ of the above width-$`N`$ sum has mass at least $`p^{-\delta}`$. Let $`G\in\mathbb Z[T]`$ be the primitive irreducible polynomial of any nonzero algebraic number $`\gamma`$ of degree at most $`D`$ that is not a root of unity. For every integer $`b\ge1`$ such that $`G(x^b)=0\bmod p`$,

```math
 \delta\left(\frac{b\deg G}{\log p}
       +\frac{\log\lVert G\rVert_1}{\log(1/\delta)}\right)\ge c_C.       \tag{1}
```

This applies in particular to every target in any fixed number field $`K`$ by taking $`D=[K:\mathbb Q]`$. Here $`\lVert G\rVert_1`$ is the sum of the absolute values of its coefficients. For $`\gamma=u/v\in\mathbb Q^\times`$ in lowest terms this is $`|u|+|v|`$. For a fixed target and $`b\le A\log p`$, choose a fixed $`\delta`$ so small that the left side is below $`c_C`$. This proves the opening assertion. The same inequality includes roots of unity as targets if $`\mathop{\mathrm{ord}}_p(x)\ge(\log_2 p)^2`$.

## Degree and measure from a heavy atom

Write $`m_N(z)`$ for the largest atom at $`z`$, either in the prime field or over the complex numbers. The all-prime lifting theorem, with $`w=(\log 2)/(8\delta)`$, produces a monic irreducible unit polynomial $`Q`$ having $`Q(x)=0\bmod p`$. At a complex root $`\alpha`$ it gives

```math
 d=\deg Q\le 8\delta\log_2 p,\qquad
 m_N(\alpha)\ge e^{-NE(w)}p^{-\delta},\qquad E(w)\le C_0(1+w)e^{-2w}
```

for an absolute constant $`C_0`$. The proof obtains these bounds at every nonzero multiplier before invoking the order assumption to exclude cyclotomic factors. We retain such a factor when it occurs. Under the order condition above, the theorem gives a nontorsion $`\alpha`$. [Lifting theorem and the order condition](lifting-small-binary-supports-at-logarithmic-width-at-every-prime.md#how-many-algebraic-values-can-share-a-modular-sum)

Set $`H=\log M(Q)`$, the logarithmic Mahler measure. The native binary atom bound gives $`I(H)\le -N^{-1}\log m_N(\alpha)\le\delta/C+E(w)`$, where $`I(H)=v\mathop{\mathrm{arctanh}}(v)-H`$ and $`v=\sqrt{1-e^{-2H}}`$. This increasing function satisfies $`I(H)/H\to1`$ at zero. Since $`E(w)=o(\delta)`$ as $`\delta\downarrow0`$, we get $`H\ll_C\delta`$. Cyclotomic factors have $`H=0`$. [Native atom bound](the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

For the degree, put $`k=\lfloor N/d\rfloor`$. Each of the first $`k`$ disjoint consecutive blocks of $`d`$ powers is an integral basis of $`\mathbb Z[\alpha]`$, since $`\alpha`$ is a unit. Fourier inversion on its character torus bounds the largest atom by the integral of the absolute characteristic function. Discard the remaining factors of modulus at most one and apply Hölder with exponent $`k`$ to the block factors. In each basis the character coordinates are independent uniform circle coordinates. Consequently

```math
 m_N(\alpha)\le
 \left(\int_0^1 |\cos(\pi t)|^k\,dt\right)^d
 \le (C_1/\sqrt{k})^d
```

for an absolute $`C_1`$, by the Gaussian bound on the cosine around the nearest integer. The preliminary degree bound gives $`k\gg_C1/\delta`$. Taking logarithms and using the lower bound on the atom yields

```math
 d\ll_C\frac{\delta\log p}{\log(1/\delta)}.                              \tag{2}
```

This is where the gain of $`\log(1/\delta)`$ enters (1). [The consecutive-basis Fourier estimate](the-largest-binary-fiber-at-one-multiplier-in-every-prime-field.md)

## Separating the target by a norm

First suppose $`G(\alpha^b)=0`$. Then $`F=\mathbb Q(\alpha^b)`$ has degree $`\deg G\le D`$. If $`\gamma`$ is nontorsion then so is $`\alpha`$. If the target is torsion and the order assumption holds, the lift is nontorsion, so this equality is already impossible. In the nontorsion case write $`e=[\mathbb Q(\alpha):F]`$. Each conjugate of $`\alpha`$ over $`F`$ equals $`\alpha`$ times a $`b`$-th root of unity. Their product $`\nu\in F`$ therefore has absolute logarithmic height

```math
 h(\nu)=e h(\alpha)=\frac{H}{[F:\mathbb Q]} .
```

This product is nontorsion. Northcott finiteness gives a positive lower bound for the height of nonzero nontorsion algebraic numbers of degree at most $`D`$. After decreasing $`\delta_0(C,D)`$, this contradicts $`H\ll_C\delta`$.

Thus $`G(\alpha^b)`$ is a nonzero algebraic integer. Its norm is a nonzero integer divisible by $`p`$. Indeed, the evaluation map $`\mathbb Z[\alpha]\to\mathbb F_p`$ sends it to zero, so multiplication by it is singular on $`\mathbb Z[\alpha]/p\mathbb Z[\alpha]`$. This determinant argument also applies at ramified primes. Taking the product over complex embeddings gives

```math
 p\le |N_{\mathbb Q(\alpha)/\mathbb Q}G(\alpha^b)|
 \le \lVert G\rVert_1^d e^{b(\deg G)H}.
```

Substitution of (2) and the bound for $`H`$ proves (1).
