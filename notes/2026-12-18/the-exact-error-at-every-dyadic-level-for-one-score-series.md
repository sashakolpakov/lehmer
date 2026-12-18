# The exact error at every dyadic level for one score series

One fixed holomorphic function determines the infimum of the log Mahler measures through its distances from spaces of modular forms of increasing level. At every dyadic level a finite Eisenstein sum is an exact best approximation. A translation average annihilates the entire competing space of forms with zero constant term. This also gives a formula for the infimum as a convergent sum of nonnegative errors.

For the monic minimal polynomials $P$ of nontorsion algebraic units put $`G_m=\min_P 2^{\deg P}\|P^{[m]}\|_1`$, where root powering retains multiplicities and the norm sums the absolute coefficients. Write

```math
   m_s=64\cdot2^s,\quad g_s=\ln G_{m_s},\quad a_s=g_s/m_s,
   \quad h=\inf_P\ln M(P),\quad
   t_s=\sum_{k\ge0}2^{-k-1}a_{s+k}.
```

Put $q=e^{2\pi iz}$ and $E(z)=\sum_{u\ge1,\ u\ {\rm odd}}\sigma_1(u)q^u$. For $k\ge1$ set $w_k=2^k(a_{k-1}-a_k)/a_0$. Use the single series

```math
         A(z)=E(z)-\sum_{k\ge1} w_k E(2^k z),
         \qquad \|F\|_*=\sup_{x\in\mathbb R,\ y>0} y^2|F(x+iy)|.
```

The $a_s$ decrease to $h$. The form $E$ has weight two on $\Gamma_0(4)$ and $`\|E\|_*=\lim_{y\downarrow0}y^2E(iy)=1/64`$. These facts imply convergence of the series in the indicated norm. [Score bounds, Eisenstein identity and cusp normalization](the-accumulated-error-of-a-level-four-modular-fit-to-the-dyadic-scores.md#a-classical-form-and-its-exact-error)

## The best approximation in the full space

Let $B_s$ be the distance from $A$ to $M_2(\Gamma_0(4\cdot2^s))$, divided by $`\|E\|_*`$. Then

```math
 B_s=\sum_{k>s}4^{-k}w_k
     =\frac{a_s-t_s}{2^s a_0}.
 \tag{1}
```

An optimizer is $E(z)-\sum_{1\le k\le s}w_kE(2^kz)$. The same truncation is optimal for complex weights whenever the defining series converges in norm; the first equality in (1), which evaluates the tail norm by summing its terms, uses their common sign.

For the proof set $Q=2^{s+1}$ and let $\Pi_Q f$ average the translates $f(z+j/Q)$ over $0\le j<Q$. This is a contraction for $`\|\cdot\|_*`$ and retains precisely the Fourier indices divisible by $Q$. Every modular form at finite distance from $A$ has zero constant at infinity. We claim $\Pi_Q f=0$ for every such $f$ of level $2Q$.

Indeed $\Pi_Q f(z)=(U_Q f)(Qz)$, where $U_Q f(z)=Q^{-1}\sum_{j=0}^{Q-1}f((z+j)/Q)$. This last function has weight two on $\Gamma_0(2)$. To check the transformation directly, take an integral matrix with rows $(a,b),(c,d)$, determinant one and even $c$. The residues $j'$ specified by $(a+jc)j'\equiv b+jd\pmod Q$ permute the residue classes modulo $Q$. The denominators are odd units, and cross multiplication for two inputs proves injectivity by the determinant identity. The matrix

```math
     \begin{pmatrix}
       a+jc & (b+jd-(a+jc)j')/Q
       \\ Qc   & d-cj'
     \end{pmatrix}
```

has determinant one and lower-left entry divisible by $2Q$. Acting on $(z+j')/Q$, it gives $((az+b)/(cz+d)+j)/Q$ with weight factor $(cz+d)^2$. This proves invariance after averaging. Holomorphy at the cusps is preserved because each summand is a rational matrix translate of a holomorphic modular form. The constant term of $U_Q f$ is zero. The level-two form $2E_2(2z)-E_2(z)$ has constant one, and $M_2(\Gamma_0(2))$ has dimension one by the weight-two dimension formula (genus zero and two cusps). Thus $U_Q f=0$. [Dimension formula for weight two](https://wstein.org/books/modform/modform/dimension_formulas.html)

The truncation is modular at level $4\cdot2^s$ by dilation. Since $E$ is supported on odd indices, its terms through $k=s$ are killed by $\Pi_Q$ and every tail term is fixed. For any admissible $f$, therefore, $`\|A-f\|_*\ge\|\Pi_Q(A-f)\|_*=\|\Pi_Q A\|_*`$. The truncation attains this lower bound. The norm of $E(2^kz)$ equals $`4^{-k}\|E\|_*`$, and every term with its nonnegative coefficient $w_k$ attains this value radially at zero. The triangle inequality and the radial limit give the first equality in (1). Substituting the weights and telescoping gives the second.

## Recovering the infimum and testing the benchmark

The identity $t_{s+1}=2t_s-a_s$ gives $2^s B_s=(t_s-t_{s+1})/a_0$, while $t_0/a_0=1-B_0$. Consequently

```math
                \frac h{a_0}=1-B_0-\sum_{s\ge0}2^s B_s.               \tag{2}
```

The sum converges also when $h=0$. In particular a positive gap is equivalent to a strict upper bound $B_0+\sum_{s\ge0}2^sB_s<1$. Successive differences satisfy

```math
        g_0 4^{s+1}(B_s-B_{s+1})=2g_s-g_{s+1}
                                 =\ln(G_{m_s}^2/G_{m_{s+1}}).
```

There are separated thresholds in this same approximation problem. If the degree-ten benchmark wins at every dyadic width, $g_0 4^sB_s\le(25/3)\ln2$ at every level. From the first width where the benchmark loses, $g_0 4^sB_s\ge(56/3)\ln2$ at every corresponding level. Indeed (1) gives $g_0 4^sB_s=m_s(a_s-t_s)$, exactly the scaled quantity in the level-four bound on the shifted score series. [Arithmetic separation at the first drop](the-accumulated-error-of-a-level-four-modular-fit-to-the-dyadic-scores.md#the-first-drop-on-the-original-widths)

More generally, $\liminf_{s\to\infty}4^s B_s$ is finite exactly when a unit attains $h$. To see necessity, take a degree-$`d`$ polynomial attaining $h$. Then $g_s\le m_sh+2d\ln2$ and $t_s\ge h$, so $4^s g_0 B_s\le2d\ln2$. Conversely, if $d_s$ is any winning degree, then $d_s\ln2\le2g_s-g_{s+1}\le g_0 4^{s+1} B_s$. A bounded subsequence of $4^s B_s$ gives winners of bounded degree and bounded measure. Only finitely many such monic polynomials exist by the coefficient bounds. One recurs along a subsequence, and dividing its score by the width shows that it attains $h$. In the unattained case $4^sB_s\to\infty$. The arithmetic estimate that would exclude a drop remains open.
