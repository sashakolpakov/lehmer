# The support cost in the half-mask bound

Let $p$ be an $n$-bit prime and let $x$ have order at least $n$. Write $k=\lfloor n/2\rfloor$ and $`\delta=d_k`$ for the [mean unmatched fraction](matching-at-half-the-positions-and-the-entropy-of-210-roots.md#a-single-test-with-no-sampling-parameter) at step one on a uniform $k$-subset of positions $1,\ldots,n-1$. Let $E$ be the expected Shannon entropy in nats of the sum on this subset, with the subset known and the retained bits independent and fair. Write $J$ for the mean information in nats about a new fair bit at position zero after adding it to this reading. Put

```math
    S_m(b)=\ln\left|\sum_{j=0}^{m-1}\{0,x^j,\ldots,bx^j\}\right|,
       \qquad S=S_n(1),\qquad s=S/n,
```

where the digits are all integers from zero to $b$. We work on any sequence with $\delta\to0$, without assuming that $s$ tends to zero or that the multiplier minimizes anything.

## How much more than half the positions can contribute

With $L=\ln(1/\delta)$ and $R=nJ\ln(2+E/(nJ))$, uniformly for all integers $m\ge n$ and $b\ge1$,

```math
 \boxed{\displaystyle
       E\le S\le S_m(b)\le E+
         O\left(R+(m+n\ln(b/\delta))\delta^2\right).}                \tag{1}
```

Here $\delta^2/2\le J\le\delta\ln2$ by the [binary information bounds](a-common-set-of-positions-for-matching-every-power.md#the-two-entropy-estimates), so $R\ll n\delta L$. This improves the cost of increasing the width and the alphabet in the [entropy and support bound from one endpoint](entropy-and-support-on-longer-words-from-one-endpoint.md) in the present high-order setting.

Thus the mean entropy on half the positions and the log count on the whole word agree to $o(n)$. The same holds on every longer word of length $o(n/\delta^2)$ even with digits up to $\exp(o(1/\delta^2))$. For the original set $Y$ this bounds $`\ln(|Y+Y|/|Y|)`$ by $O(n\delta L)$.

There is a lower bound in terms of the original support. Write $`r=\mathop{\mathrm{ord}}_p(x)`$, let $`h_n`$ be the least positive log Mahler measure of a unit of degree at most $n$, and put $`h=\max(h_n,2\ln p/r)`$, $a=s/\ln n$. Then

```math
    \boxed{\displaystyle
       (\pi/8+o(1))\delta^2
              \ge h+a\ln(1+e^{-2h/a}).}                             \tag{2}
```

Consequently $\delta\gg\sqrt{s/\ln n}$ at all sufficiently large inputs. If $\delta^2\sim 8h/\pi$ along a sequence with $h\to0$, then $s=o(h\ln n)$.

## A polynomial at a fixed threshold

The [half-density theorem](matching-at-half-the-positions-and-the-entropy-of-210-roots.md#a-single-test-with-no-sampling-parameter) gives $\delta\gg(\ln\ln n/\ln n)^{3/2}$. Set $z=(k+n\delta)/(n-1)$, so eventually $`1/2\le z<1`$. For all lengths $l\ge n$ the mean unmatched fraction at the forced first site, with independent sampling of the other positions at density $z$, is at most

```math
                        \delta+e^{-\Omega(n\delta^2)}\le2\delta      \tag{3}
```

by the binomial tail on the first $n-1$ other sites and contraction of total variation under convolution.

On the first $l$ positions let $`\Lambda_l`$ be the lattice of integer relations in the prime field. Use its greatest-rank minimizer $`M_l(t)`$ with cost

```math
       C_t(l)=\min_{N\subseteq\Lambda_l}\{\ln\det N+t(l-\mathop{\mathrm{rank}}N)\}.
```

Determinants are covolumes in the spans. Fix a sufficiently large absolute threshold $C$ to be chosen below. The [repetition estimate (4)](entropy-and-support-on-longer-words-from-one-endpoint.md#repetition-and-the-dimension-of-the-projection) gives

```math
           C_C(l)\le E+O_C(R)<0.7\ln p\qquad(n\le l\le4n).          \tag{4}
```

Here $E\le k\ln2$ and $R=o(n)$. The minimizing lattices are saturated in the ambient integer lattice, since any failure of saturation would cost an index at least $p$. They have positive codimension less than $n/4$ by taking $C$ large. By nesting under translation and padding the codimensions are nonincreasing. Thus within $[3n,4n]$ there is a pair of consecutive widths with equal codimensions. At the lower width $`m_0`$ the [consecutive-width argument](../2026-12-18/sharp-peak-bounds-on-arbitrary-masks-and-the-width-before-saturation.md#before-saturation-in-the-prime-field) gives all fitting multiples of a primitive integral polynomial $Q$ of degree $d$ equal to this codimension. Both end coefficients are nonzero. Indeed a nonzero minimizer uses both end coordinates by shift invariance and uniqueness of the greatest-rank minimizer. By Jensen applied to the shifts in increasing degree, $`(m_0-d)\ln M(Q)\le C_C(m_0)`$, so $Q$ can be taken monic with unit constant term.

Write $`T_l`$ for the fitting multiples of $Q$ at width $l$. For $`l\ge m_0`$, $`T_l\subseteq M_l(C)`$ by nesting. For any monic unit polynomial $P$, write $`F_P(l)`$ for the log determinant of its fitting multiples at width $l$. This equals half the log Gram determinant of the power columns in the quotient by $P$, by complementary minors.

## Bounding the codimension without changing the threshold

The essential point is to bound $d$ by $O(n\delta^2)$ at the **fixed** threshold $C$. We use a consequence of the [entropy loss estimate (6)](a-lower-bound-for-every-small-endpoint-deficit.md#entropy-lost-in-reduction). For any mask at width $`m_0`$, passing from the reading modulo $Q$ to the prime reading costs at most

```math
                       \epsilon_C d,\qquad
          \epsilon_C\ll \exp(-c e^{2C})                               \tag{5}
```

in entropy. Indeed project off the span of $`M_{m_0}(C)`$. The projection of $`\Lambda_{m_0}`$ is a rank-$`d`$ lattice all of whose rank-$`j`$ sublattices have determinant at least $e^{Cj}$ by testing the corresponding lifts. The Gaussian sum proof of the cited estimate therefore has dimension $d$ in its last bound. Equal projections are exactly equality modulo $Q$ by saturation.

Apply (5) to masks of the first $`l\le m_0`$ positions. Denote the mean forced first-bit distance modulo $Q$ at width $l$ by $`D_l^*`$, with density $z$ on the other positions. The increment identities for the two readings, conditional Pinsker and Cauchy–Schwarz give

```math
           \frac1n\sum_{l=n+1}^{2n}D_l^*
             \le 2\delta+\sqrt{2\epsilon_C d/(zn)} .                \tag{6}
```

Indeed the entropy increment at $l$ is $z$ times the mean information about the forced bit. Shifting an interval is invertible in the quotient because the constant coefficient is a unit. The sum of the information differences on this range is at most $`\epsilon_C d/z`$ by telescoping, since each difference is nonnegative. Each distance is the expected absolute posterior sign, and the mean square change of a posterior sign is at most twice the information difference. Now use (3).

Let $`\ell_l`$ be the squared norm of the first coordinate vector after projection off $`T_l`$ at width $l>d$. With $`\Delta_l=F_Q(l)-F_Q(l-1)`$ one has

```math
               \ell_l=1-e^{-2\Delta_l},\qquad
               \Delta_l\ge d\ln2/(2l).
```

The identity follows by deleting the first power column, which changes the remaining basis by a unimodular map. The increments are nonincreasing by orthogonalizing successive shifts. By the [doubling determinant comparison](the-endpoint-leverage-and-angular-clusters-at-half-density.md#the-finite-determinant), $`F_Q(2l)-F_Q(l)\ge d\ln2/2`$. Equivalently the doubled Gram matrix is a sum of two positive definite matrices of equal determinant, so this last inequality follows from log determinant concavity.

Use as a real observation the projected coordinate divided by $`\ell_l`$, of squared norm $`1/\ell_l`$ and first entry one. The [variance bound (4)](the-rank-and-the-two-ends-of-a-common-matching-set.md#a-real-observation-of-an-arbitrary-target) gives

```math
          D_l^*\ge (1+3z(1/\ell_l-1))^{-1/2}
                          \ge\sqrt{\ell_l/3}.
```

This variance bound uses only that the coordinate being tested has entry one. Thus (6) implies $`\sqrt{d/n}\ll\delta+\sqrt{\epsilon_C d/n}`$ with absolute constants independent of $C$. Fix $C$ large enough to absorb the last term. Using (6) again and monotonicity of $`\ell_l`$ proves

```math
              d\ll n\delta^2,\qquad \Delta_{2n}\ll\delta^2 .         \tag{7}
```

By (4) and monotonicity of the increments this gives

```math
           F_Q(m)\le E+O(R+m\delta^2)\qquad(m\ge n).
```

For any monic unit polynomial $P$ of degree $D\le m$ vanishing at $x$ modulo $p$, the [projected cube argument](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#counting-the-projected-cube) gives

```math
             S_m(b)\le F_P(m)+D\ln(b+1)+\tfrac12\ln\binom mD.        \tag{8}
```

Indeed in the power basis modulo $P$ the first $D$ columns form the standard basis. Adding the unit cube to each distinct integer reading gives a packing up to boundaries inside $b+1$ times the power zonotope. Its undilated volume is the sum of absolute maximal minors, bounded by Cauchy–Binet and Cauchy–Schwarz. Apply (8) to $Q$ and use (7). The last two terms are $O(n\delta^2\ln(b/\delta)+m\delta^2)$ by $\ln(m/n)\le m/n$ and monotonicity of $d\ln(em/d)$ for $d\le m$. This proves (1).

## A joint lower bound from the support and the order

For the sharper constant in (2) use the possibly different polynomial in the [endpoint determinant theorem (1)–(2)](the-endpoint-leverage-and-angular-clusters-at-half-density.md#the-finite-determinant). Choose its nontorsion irreducible factor $P$ through $x$. Write $D=\deg P$, $H=\ln M(P)$ and $`u_j`$ for the log moduli of its roots. Dropping the contributions of all other factors gives, at some $m\sim n$,

```math
 \begin{aligned}
    (\pi/8+o(1))\delta^2
       &\ge H+\frac1{2m}\sum_{j=1}^D\ln(1+e^{-2m|u_j|})
       \\ &\ge H+\frac D{2m}\ln(1+e^{-4mH/D}) .
 \end{aligned}                                                       \tag{9}
```

The last step uses convexity and $`\sum_j |u_j|=2H`$. In particular $D\ll n\delta^2$ and $H\ll\delta^2$. We have $H\ge(1-o(1))h$ by the same [two-root norm argument](a-lower-bound-for-every-small-endpoint-deficit.md#a-contracting-observation), since $D=o(n)$ and $P$ is reciprocal for small $H$.

Set $`\Delta=\ln D-D^{-1}\ln|\mathop{\mathrm{disc}}P|`$. The estimate (8) admits the following refinement for $P$ at width $n$,

```math
              s\le H+\frac D{2n}\left(\Delta+2\ln(n/D)+O(1)\right).
                                                                     \tag{10}
```

Indeed multiply the power columns by the square Vandermonde matrix on the roots. Its absolute determinant is $`\sqrt{|\mathop{\mathrm{disc}} P|}`$, and the new row norms are at most $`\sqrt n \exp((n-1)(u_j)_+)`$. Apply Hadamard to the row volume and substitute in (8).

The [discriminant estimate (3)](../2026-12-21/the-second-term-in-the-fourth-root-bound.md#the-degree-and-discriminant) gives $\Delta\gg\delta^{-2/3}L$ and integrality gives $\Delta\le\ln n$. Since $(D/n)\ln(n/D)\ll\delta^2 L$, (10) implies

```math
                 D/(2m)\ge s/\Delta-o(\delta^2)
                                 \ge a-o(\delta^2).
```

The function $F(u,v)=u+v\ln(1+e^{-2u/v})$ on the positive quadrant is increasing in both arguments and has bounded partial derivatives, as is also seen from $F(u,v)=v\ln(2\cosh(u/v))$. Thus (9) proves (2), even with $a$ replaced by $s/\Delta$ for this lift. Since $F(u,v)\ge v\ln2$, this proves the asserted lower bound for $\delta$. At the sharp constant relative to $h$ the added term forces $a/h\to0$.

### When the support rate stays positive

A further restriction on the same irreducible factor uses the negative log integral

```math
             J_P=\int_0^1\max(0,-\ln|P(e^{2\pi i y})|)\,dy.
```

At $s$ bounded below and $\delta\to0$, necessarily

```math
                 \Delta\gg\delta^{-2},\qquad
                 J_P\gg\frac{1}{\delta^2 L}.                         \tag{11}
```

Constants here may depend on the lower bound for $s$. The first claim follows from (10). For the second, put $`E_P(l)=F_P(l+D)-lH`$. For a sufficiently large fixed integer $K$ the [variational bound (4)](../2026-12-18/ordinary-binary-growth-before-the-angular-energy-can-be-cancelled.md) gives $`E_P(KD)\ll D(J_P+H)`$. Using the [comparison of widths (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) from $KD$ to $n-D$ gives

```math
                 E_P(n-D)\ll D\ln(n/D)(1+J_P).
```

Apply (8) and $D\ll n\delta^2$ to obtain $`s\ll\delta^2 L(1+J_P)`$, proving (11).

These restrictions apply even when the initial support rate is not small. They still allow $\delta$ and $s$ to tend to zero together, leaving the uniform positive bound on $\delta$ open.
