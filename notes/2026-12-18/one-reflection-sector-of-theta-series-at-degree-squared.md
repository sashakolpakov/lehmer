# One reflection sector of theta series at degree squared

Fix either sign. For every monic irreducible reciprocal integer polynomial $P$ of even degree $d$, a quotient of two lattice theta series of ranks $d^2/2$ and $d^2/2+1$ recovers $M(P)^2$ from its value at the zero cusp, with relative error $O_B(\sqrt{\ln d/d})$ when $\ln M(P)\le B$. The sign can be chosen before seeing the polynomial. This gives a half-rank version of the single-index determinant criterion. [Full determinant criterion](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md#why-the-last-determinant-ratio-suffices)

## The two theta series

Write $H=\ln M(P)$. For every positive even $w$ and $`\sigma\in\{1,-1\}`$, let $L_w^\sigma$ be the coefficient lattice of the polynomials $PQ$ with $Q\in\mathbb Z[T]$ of degree below $w$ satisfying $T^{w-1}Q(1/T)=\sigma Q(T)$. Pad $PQ$ to $d+w$ coefficients and use the Euclidean inner product. Reversal of this full vector acts by $\sigma$, since $P$ is reciprocal. The rank is $w/2$, and every squared norm is even since the coordinates come in disjoint pairs of equal absolute value. Put

```math
 \Theta_w^\sigma(z)=\sum_{v\in L_w^\sigma}e^{\pi i z\|v\|^2},
 \qquad
 C_m^\sigma=\frac12\lim_{t\downarrow0}
 \frac{1}{t}\left(\frac{\Theta_m^\sigma(it)}
                          {\Theta_{m+2}^\sigma(it)}\right)^2
 \quad (m\text{ positive and even}).
```

Each theta series is the zero component of the modular theta series of its even lattice, of weight half its rank, with the corresponding Weil representation. Its level can depend on the lattice. Poisson summation on the real span gives $`\lim_{t\downarrow0}t^{w/4}\Theta_w^\sigma(it)=1/\mathop{\mathrm{covol}}(L_w^\sigma)`$. Thus $2C_m^\sigma$ is exactly the ratio of the squared covolumes at widths $m+2$ and $m$, larger width in the numerator. [Lattice theta transformation](https://arxiv.org/abs/2208.01921)

## Estimating either sign

For each $j\ge0$ write $\Delta_j$ for the coefficient Gram determinant of $P,TP,\ldots,T^{j-1}P$, with $\Delta_0=1$, and put $s_j=\Delta_{j+1}/\Delta_j$. In the list of $j+2$ shifts, project the first and last columns orthogonally off the span of the intervening $j$ columns. Call the two residual vectors $a,b$. Reversal exchanges them, so $`\|a\|^2=\|b\|^2=s_j`$ by the Gram ratio formula. Write $h_j=\langle a,b\rangle/s_j$. Removing the direction of $a$ from $b$ gives the next Gram ratio

```math
                     s_{j+1}=s_j(1-h_j^2).
```

For even $m$, multiplication by $T$ embeds $L_m^\sigma$ isometrically in $L_{m+2}^\sigma$. A basis of the latter extends a basis of the former by $P(1+\sigma T^{m+1})$, since subtracting the two outer coefficients leaves a multiplier divisible by $T$ with zero last coefficient. Projection onto the interior span commutes with reversal. For this added vector it therefore equals projection onto the interior $\sigma$ eigenspace, the real span of $T L_m^\sigma$. Its residual is $a+\sigma b$. The ratio of squared covolumes is its squared norm, giving

```math
              C_m^\sigma=s_m(1+\sigma h_m),\qquad
              \tfrac12(C_m^++C_m^-)=s_m .
```

The two exterior coefficients of the residual have absolute value one, because every interior shift vanishes there. This proves $C_m^\sigma\ge1$.

The finite Gram bound at index $j+1$ gives

```math
 0\le\tfrac12\ln s_j-H\le E_j,\qquad
 E_j=\frac{(d-1)H+(d/2)\ln(j+d+1)}{j+1}.
```

Consequently $s_{m+1}\ge e^{2H}$ and $|h_m|\le b_m:=\sqrt{1-e^{-2E_m}}$. For either sign this proves the explicit bounds

```math
 1-b_m\le \frac{C_m^\sigma}{M(P)^2}\le e^{2E_m}(1+b_m).
```

Taking $m=d^2$ gives the claimed error. Across several widths there is a stronger average estimate. The recurrence and $s_j\to M(P)^2$ give $\sum_{j\ge m} h_j^2\le\sum_{j\ge m}-\ln(1-h_j^2)=\ln(s_m/M(P)^2)\le 2E_m$. For even $m$, the mean of $|C_j^\sigma/s_j-1|$ over the $m/2$ even indices in $[m,2m)$ is at most $2\sqrt{E_m/m}$ by Cauchy–Schwarz. [Finite Gram bound and its proof](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md#why-the-last-determinant-ratio-suffices)

In particular, a sequence of nontorsion polynomials from the reciprocal list with $d\to\infty$ has $H\to0$ exactly when $C_{d^2}^\sigma\to1$. To see the reverse implication without an a priori height bound, use $C_m^\sigma=s_{m+1}/(1-\sigma h_m)\ge M(P)^2/2$. Convergence to one makes the heights bounded, so the relative estimate applies. The remaining positive-gap inequality is a uniform lower bound $C_{d^2}^\sigma\ge1+\epsilon$ for one fixed sign and all sufficiently large degrees on that list.
