# All-width binary growth with logarithmically many exterior rays

Let $x$ be a nontorsion algebraic unit, let $M=M(x)$ be the product of $\max(1,|g|)$ over its conjugates, and put $H=\log M$. Let $v$ count the distinct unit phases of the reciprocals of its expanding conjugates $g$, those with $|g|>1$. Thus an arbitrary number of conjugates on one ray counts just once. Put $`Y_n(x)=|\{\sum_{k=0}^{n-1}b_k x^k:b_k\in\{0,1\}\}|`$.

**Theorem.** If $H\le e^{-60v}$, then

```math
              Y_n(x)\ge M^n\quad(n\ge1),\qquad
              \lim_{n\to\infty}\frac{\log Y_n(x)}n=H.
```

In particular, a strict deficit of the limiting binary rate below $H$ requires $v>\log(1/H)/60$. Along a sequence with $H\to0$, this improves the previous order $\log(1/H)/\log\log(1/H)$ to $\log(1/H)$. The lower bound on binary growth still depends on $M$. [Earlier exterior-ray bound](exact-binary-growth-from-the-arguments-of-the-expanding-conjugates.md)

## Extrapolation from positive powers

Fix $v\ge1$ distinct unit complex numbers $\zeta_i$. Set

```math
 q=50v,\qquad M_0=(q+1){q+v-1\choose v-1},\qquad N=M_0^3.
```

For arbitrary complex $a_i,b_i$ let $f(k)=\sum_i(a_i+b_i k)\zeta_i^k$. We show

```math
                 |f(0)|\le e^{27/100}\max_{1\le k\lt N}|f(k)|.       \tag{1}
```

Expand $g(k)=f(k)^q$. Its phases are products of $q$ phases with repetitions, so there are at most $\binom{q+v-1}{v-1}$ distinct phases. At each phase its coefficient is a polynomial in $k$ of degree at most $q$, including after equal phases have been combined. Omit zero coefficients. Unless $g$ is identically zero, let $m$ be the sum of one plus the degrees of the surviving polynomials. Then $1\le m\le M_0$.

At a surviving phase $\rho$ with multiplicity $t$, use the $t$ coordinates $\binom{k}{a}\rho^{k-a}$ for $0\le a<t$. Write $w_k$ for the column consisting of these coordinates at all surviving phases and $`C_l=\sum_{k=0}^{l-1}w_k w_k^*`$. The sequence $g(k)$ is a linear functional of $w_k$. The first $m$ columns form an invertible confluent Vandermonde matrix. Moreover $w_{k+1}=Sw_k$ for a block triangular matrix $S$ with unit-modulus diagonal. This follows from Pascal's identity. Consequently $C_l$ is positive definite for $l\ge m$ and $|\det S|=1$.

For indices $0\le k_1<\cdots<k_m<l$, divide the minor in these columns by the minor in the first $m$ columns. The quotient is a Schur polynomial in the phases, repeated by multiplicity. Indeed for distinct nodes it is the quotient of the two alternants. Coalescing nodes and dividing out their internal Vandermonde factors gives the stated normalized derivative coordinates in both minors. The Schur coefficients are nonnegative, so on unit phases its modulus is at most its value at $m$ ones. That value is $\prod_{i<j}(k_j-k_i)/(j-i)$ by the confluent Vandermonde formula. Thus Cauchy–Binet gives

```math
            \frac{\det C_l}{\det C_m}\le {l\choose m}l^{m(m-1)}
                                        \le l^{m^2}.                  \tag{2}
```

For $l>m$ put $`h_l=w_0^*C_l^{-1}w_0`$. Removing the first column leaves $`SC_{l-1}S^*`$, so the rank-one determinant formula gives $1-h_l=\det C_{l-1}/\det C_l$. The matrices $C_l$ increase in the positive semidefinite order, hence $h_l$ decreases. The last one-step log determinant ratio is therefore at most the average of all $N-m$ ratios. By (2),

```math
 -\log(1-h_N)\le\frac{m^2\log N}{N-m}
          \le\frac{3\log M_0}{M_0(1-M_0^{-2})}<\log2.
```

For the last inequality $M_0\ge51$ and $\log t/t$ decreases there. Cauchy–Schwarz in the $C_N$ inner product gives $|g(0)|^2\le h_N\sum_{k<N}|g(k)|^2$. Moving its zero-index term to the left costs $h_N/(1-h_N)<1$. In particular $|g(0)|\le\sqrt{N}\max_{1\le k<N}|g(k)|$.

Now $q+1\le51^v$ and $\binom{q+v-1}{v-1}\le\binom{51v}{v}\le(51e)^v$. Thus $M_0\le(51^2 e)^v<e^{9v}$, $N<e^{27v}$, and $N^{1/(2q)}<e^{27/100}$. Taking the $`q`$th root proves (1).

## A double zero at every exterior phase

On the subspace of vectors $`(f(k))_{1\le k<N}`$ with the supremum norm, the map taking this vector to $f(0)$ is well-defined and has norm at most $e^{27/100}$ by (1). Extend this functional to $\mathbb C^{N-1}$ with the same norm by Hahn–Banach. Its coefficients $c_k$ satisfy $\sum_{k=1}^{N-1}|c_k|\le e^{27/100}<11/8$. Applying the identity first to $\zeta_i^k$ and then to $k\zeta_i^k$ shows that

```math
       \Phi(z)=1-\sum_{k=1}^{N-1}c_kz^k,qquad
       \Phi(\zeta_i)=\Phi'(\zeta_i)=0\quad(1\le i\le v).
```

The exterior phases are closed under conjugation. Averaging $\Phi(z)$ with $\overline{\Phi(\bar z)}$ gives real coefficients, with the same zeros, constant one, and coefficient tail norm below $11/8$. Its degree is less than $N$.

Write the reciprocal exterior roots as $w_j=r_j\xi_j$, where $\xi_j$ runs through the prescribed phases with possible repetitions. Their total $\sum_j-\log r_j$ is $H$. Since $H\le e^{-60v}$ and $N<e^{27v}$, we have $100N^2H<1$ and $r_j>1/2$. The finite Blaschke product

```math
             B(z)=\prod_j\frac{r_j-z/\xi_j}{1-r_j z/\xi_j}
```

has real coefficients, $B(0)=e^{-H}$ and $B(w_j)=0$. On the unit circle let $t_j=|z-\xi_j|$. Each factor $b_j$ has modulus one and satisfies $|1-b_j|\le3(-\log r_j)/t_j$ and $|b'_j|\le4(-\log r_j)/t_j^2$. The double zeros give $`|\Phi'|\le N^2\|\Phi\|_1t_j`$ and $`|\Phi|\le N^2\|\Phi\|_1t_j^2/2`$ by integration along the chord from $\xi_j$. Here $`\|\cdot\|_1`$ is the sum of the absolute Taylor coefficients. Applying the product rule and telescoping, with continuity at $t_j=0$, gives $`\|(\Phi(B-1))'\|_\infty\le5N^2\|\Phi\|_1H`$. For an analytic function $A$ on a neighborhood of the closed disk, Parseval and Cauchy–Schwarz give $`\|A\|_1\le |A(0)|+(\pi/\sqrt6)\|A'\|_2`$ in normalized angular measure. Since $`\|\Phi\|_1<19/8`$, this yields $`\|\Phi(B-1)\|_1<H+16N^2H`$. [Blaschke estimates at all radial levels](exact-binary-growth-from-the-arguments-of-the-expanding-conjugates.md#putting-all-radial-levels-on-their-rays)

The function $G=e^H\Phi B$ has constant one. Using $e^H<2$ and $e^H-1<2H$ gives $`\|G-\Phi\|_1<39N^2H`$ and therefore $`\|G-1\|_1<11/8+39/100<2`$. Write $G=A/E$ with real numerator and denominator of constant one. The denominator zeros lie outside the closed disk. Multiplying $A$ by a sufficiently long Taylor truncation of $1/E$ preserves each zero $w_j$ and gives a real polynomial of constant one and coefficient tail strictly below two.

The binary rounding and companion-matrix volume bound applied to this polynomial gives $Y_n(x)\ge c_x M^n$ for all sufficiently large $n$, with $c_x>0$ independent of $n$. At fixed $j$, concatenation gives $Y_{kj}(x)\le Y_j(x)^k$. Taking $`k`$th roots and sending $k$ to infinity yields $Y_j(x)\ge M^j$. The embedding lattice gives the upper bound $Y_n(x)\le C_x(1+n)^{\deg x}M^n$, which proves the rate assertion. [Binary rounding and volume bound](uniform-binary-rounding-and-volume-for-companion-blocks.md) · [Embedding-lattice upper bound](real-expanding-conjugates-and-the-markov-newman-inequality.md#counting-the-native-binary-words)
