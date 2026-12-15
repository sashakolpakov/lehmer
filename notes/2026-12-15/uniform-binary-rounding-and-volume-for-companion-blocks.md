# A uniform count of binary sums from a polynomial rounding filter

Let $f(T)=\prod_{i=1}^s(T-g_i)$ be a real monic polynomial of degree $s\ge1$, with nonzero roots counted with multiplicity. Write $D(z)=\prod_i(1-g_i z)$. Let $Y_n(f)$ count the distinct residues of $\sum_{j=0}^{n-1}b_jT^j$ in $\mathbb R[T]/(f)$ with $`b_j\in\{0,1\}`$. If $P_x$ is the minimal polynomial of an algebraic number $x$ over $\mathbb Q$ and $f$ divides $P_x$ in $\mathbb R[T]$, every equality of two binary sums at $x$ gives equal residues modulo $f$. Thus $Y_n(x)\ge Y_n(f)$.

**Theorem.** Suppose $Q(z)=1+\sum_{j=1}^L q_jz^j$ is real, $D\mid Q$, and $\delta=2-\sum_{j=1}^L|q_j|>0$. Put $R=\max(1,|g_1|,\ldots,|g_s|)$ and

```math
E=3\cdot 2^s R^{L-1}\binom{L+s-1}{s}.
```

For $n\ge s$ and $m=\lfloor n/s\rfloor$ we have

```math
Y_n(f) \ge
\left(\frac{\delta}{2\sqrt{s}\,E}\right)^s
\prod_{i=1}^s\left(\sum_{j=0}^{m-1}|g_i|^{sj}\right).
```

The constants apply unchanged when roots coincide. For $R\le e^\eta$ and $L\eta\le1$ one can take $`E=3e\,2^s\binom{L+s-1}{s}`$. Thus at fixed $s$ and fixed feedback margin $\delta$, increasing the filter length costs at most a polynomial of degree $s^2$ in this regime.

## Rounding continuous coefficients

Use the basis $1,T,\ldots,T^{s-1}$ for the residue space. Let $A$ be multiplication by $T$ and $v$ the vector of $1$. Start with $e_j=0$ for $j<0$. For an input sequence $|y_j|\le\delta$, take $`\epsilon_j\in\{-1,1\}`$ nearest to $w_j=y_j-\sum_{i=1}^Lq_i e_{j-i}$ and put $e_j=w_j-\epsilon_j$. If the preceding errors have magnitude at most one, then $|w_j|\le2$. Hence $|e_j|\le1$ at every step. This is the usual one-bit feedback stability estimate. [Deift, Güntürk and Krahmer, Section 2](https://arxiv.org/abs/1001.5079)

Read the powers from high to low. With $q_0=1$, the signed endpoint error is

```math
\sum_{j=0}^{n-1} A^{n-1-j}v(y_j-\epsilon_j)
=\sum_{\ell=0}^{\min(n-1,L-1)}
e_{n-1-\ell}\sum_{i=0}^{\ell} q_i A^{\ell-i}v .
```

Indeed $y_j-\epsilon_j=\sum_{i=0}^Lq_i e_{j-i}$. Each error with $\ell=n-1-j\ge L$ has zero net contribution because $T^LQ(1/T)$ is divisible by $f(T)$. This cancellation includes all multiplicities of $f$.

To bound the remaining powers write $D(z)=\sum_{i=0}^s a_i z^i$ and $1/D(z)=\sum_{j\ge0}h_jz^j$, with $h_j=0$ for $j<0$. The elementary and complete homogeneous symmetric polynomials give $|a_i|\le\binom{s}{i}R^i$ and $|h_j|\le\binom{j+s-1}{s-1}R^j$ for $j\ge0$. In the quotient ring,

```math
\frac{D(z)}{1-zT}
=\sum_{u=0}^{s-1} z^u\sum_{i=0}^u a_iT^{u-i}.
```

Indeed the coefficient of each $z^u$ for $u\ge s$ is $T^{u-s}f(T)$. Dividing by $D$ and extracting the $T^b$ coordinate of $A^jv$ gives $\sum_{i=0}^{s-1-b}a_i h_{j-b-i}$. For $0\le b\le j$ its magnitude is at most $2^s\binom{j+s-1}{s-1}R^{j-b}$, and for $b>j$ it is zero. The bound with $R^j$ therefore holds in the maximum norm for every $j$. Summing the error estimate over $\ell<L$, with $\sum_{i=0}^L|q_i|\le3$ and $\sum_{\ell=0}^{L-1}\binom{\ell+s-1}{s-1}=\binom{L+s-1}{s}$, gives the stated radius $E$.

Every point of the continuous set $Z_n=\sum_{j=0}^{n-1}[-\delta,\delta]A^jv$ now belongs to a translate of $[-E,E]^s$ by a signed binary endpoint. The signed endpoints and the ordinary binary endpoints have the same cardinality by the affine change $\epsilon_j=2b_j-1$. Consequently $`Y_n(f)\ge\mathop{\mathrm{vol}}_s(Z_n)/(2E)^s`$.

## The volume contributed by each root

The first $s$ successive powers $A^jv$ are the monomial basis vectors. Grouping the first $sm$ inputs into blocks of length $s$ therefore gives

```math
Z_n\supseteq\sum_{j=0}^{m-1}A^{sj}[-\delta,\delta]^s
\supseteq\sum_{j=0}^{m-1}A^{sj}\delta B_2^s ,
```

where $B_2^s$ is the Euclidean unit ball. Apply the real Schur decomposition in this Euclidean space. The successive invariant subspaces form a flag $0=F_0\subset F_1\subset\cdots\subset F_h=\mathbb R^s$. Each orthogonal difference $U_i=F_i\ominus F_{i-1}$ has dimension $e_i=1$ or $2$. The map on $F_i/F_{i-1}$ has a diagonal block $B_i$ with $|\det B_i|=\rho_i^{e_i}$, where $\rho_i$ is the modulus of the real root or the common modulus of the nonreal pair.

In each $U_i$ take the Euclidean ball $C_i$ of radius $\delta/\sqrt{s}$. Their Minkowski sum lies in $\delta B_2^s$ by orthogonality. Thus $Z_n$ contains $\sum_i K_i$, with $K_i=\sum_{j=0}^{m-1}A^{sj}C_i\subseteq F_i$. Its $`i`$th summand projects onto the quotient as $\sum_{j=0}^{m-1} B_i^{sj}C_i$. The Brunn–Minkowski inequality there gives

```math
\mathop{\mathrm{vol}}_{e_i}(\mathop{\mathrm{proj}}_{U_i}K_i)
\ge\mathop{\mathrm{vol}}_{e_i}(C_i)
\left(\sum_{j=0}^{m-1}\rho_i^{sj}\right)^{e_i}.
```

In dimension two this uses only the determinant of the induced map, so the estimate allows any eccentricity of the projected ellipses. [Gardner, *The Brunn–Minkowski inequality*](https://sites.stat.washington.edu/jaw/COURSES/520s/523/HO.523.20/Gardner.BullAMS.02.pdf)

For each point in the projection of $K_i$ choose a preimage in $K_i$. The fiber of $K_1+\cdots+K_i$ above that point contains the translate of $K_1+\cdots+K_{i-1}$ by this preimage. Fubini's theorem therefore bounds $`\mathop{\mathrm{vol}}_s(Z_n)`$ below by the product of the displayed quotient volumes. The unit balls in dimensions one and two have volumes $2$ and $\pi$, respectively. Dropping these factors leaves $(\delta/\sqrt{s})^s$ times the product of all $s$ geometric sums, proving the theorem.

## Expanding and nearly neutral coordinates

Suppose $|g_i|\ge1$ for all $i$ and split the indices into two sets $I,J$. For $n\ge2s$ each geometric sum for $i\in I$ is at least $|g_i|^{n-2s}$ by its last term. For $i\in J$ it is at least $m\ge n/(2s)$. Hence

```math
Y_n(f)\ge
\left(\frac{\delta}{2\sqrt{s}\,E}\right)^s
R^{-2s|I|}(2s)^{-|J|}
\left(\prod_{i\in I}|g_i|\right)^n n^{|J|}.
```

On any family with common bounds on $s,L,R$ and a positive lower bound on $\delta$, the coefficient on the right has a uniform positive lower bound. The proof works in monomial coordinates throughout and requires no lower bound on the distance between two roots.

## A polynomial cost at every filter length for exterior roots

If all $|g_i|\ge1$, the error bound is polynomial in $L$ even for a fixed exterior root far from the unit circle. Put

```math
E_- = 2^{s+1}\left(\binom{L+s}{s}-1\right).
```

In the theorem one can replace $E$ by $E_-$ and multiply the lower bound by $|\det A|^{s-1}\ge1$. This bound depends only on the number of roots, the feedback margin, and the filter length, apart from the displayed determinant and geometric sums.

Use the inverse monomial basis $v,A^{-1}v,\ldots,A^{1-s}v$. It is a basis because multiplication by $A^{s-1}$ takes it to the reversed monomial basis. The preceding power estimate applied to $A^{-1}$ in these coordinates uses reciprocal roots of modulus at most one. It gives $`\|A^{-k}v\|_\infty\le2^s\binom{k+s-1}{s-1}`$ for $k\ge0$.

Since $Q(A^{-1})=0$, the incomplete sum multiplying the last errors can be written using only negative powers,

```math
\sum_{i=0}^\ell q_i A^{\ell-i}v
=-\sum_{i=\ell+1}^{L}q_i A^{-(i-\ell)}v .
```

Insert this in the exact endpoint error identity and sum first in $i$. In the inverse monomial coordinates the maximum norm of the error is at most

```math
2^s\sum_{i=1}^L |q_i|\sum_{k=1}^i\binom{k+s-1}{s-1}
= 2^s\sum_{i=1}^L |q_i|\left(\binom{i+s}{s}-1\right)
\le E_- .
```

For the volume estimate the first $s$ input directions now generate $A^{s-1}[-\delta,\delta]^s$. This common factor commutes with every $A^{sj}$, multiplying the lower bound for the volume by $|\det A|^{s-1}$. The flag and fiber argument applies in the Euclidean structure of the inverse monomial coordinates. Dividing by $(2E_-)^s$ proves the claim.
