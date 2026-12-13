# A bounded-arity collision controls the degree at every common stride

Let $`n=\lfloor\log_2p\rfloor`$, $`\kappa,A>0`$, $`s\ge2`$ and $`C\ge1`$ be fixed. Let $`x\in\mathbb F_p^*`$ have multiplicative order at least $`\kappa n`$, and let

```math
    h=-\frac1n\ln\max_y\Pr\!\left(\sum_{i=0}^{n-1}\xi_i x^i=y\right)
```

for independent fair bits. Suppose a nonzero integer polynomial $`Q`$, normalized to have nonzero constant term, has at most $`s`$ nonzero coefficients of absolute value at most $`C`$. Assume that for some positive integer $`v`$,

```math
                    Q(x^v)=0\pmod p,\qquad v\deg Q\le An.             \tag{1}
```

For every sufficiently large prime, with $`g(t)=(\ln\ln(16+t)/\ln(16+t))^3`$,

```math
                   h\gg_{\kappa,A,s,C} g(n/v).                       \tag{2}
```

In particular this holds for an actual collision of ordinary binary words that differ in at most $`s`$ places on any arithmetic progression of step $`v`$, whatever the pattern of the occupied places and however many other sites are skipped. Here $`A=C=1`$ after removing the initial monomial. The normalized logarithmic support size is at least $`h`$.

There is also the following sharper necessary bound when $`h`$ is sufficiently small, where $`F(u)=u^{3/2}/\sqrt{\ln u}`$ for $`u\ge3`$. Constants may depend on $`\kappa,A,s,C`$.

```math
        v\ll \frac{n h}{F(\ln(1/h))}
                    \exp\!\left[-c h^{-1/3}\ln(1/h)\right].          \tag{3}
```

The elementary quadratic house estimate gives the weaker intermediate scale $`v\ll n h^3/F(\ln(1/h))`$ before applying Dobrowolski. The conclusion concerns a word of original exponent span at most $`An`$. Testing a fresh full-length word at $`x^v`$ generally has original span of order $`vn`$ and involves a separate lifting problem. [Density-one estimate for such full-length powered words](when-one-sparse-collision-at-an-integer-power-forces-original-binary-growth.md).

## An exponent bound on the entire rational division line

Write $`H(z)=\ln M(z)`$, $`d(z)=[\mathbb Q(z):\mathbb Q]`$, and $`h_{\rm abs}(z)=H(z)/d(z)`$. Given $`s,C`$, there is an effective $`J_{s,C}`$ with the following property. Let $`\beta`$ be *any* nontorsion algebraic unit annihilated by any nonzero integer Laurent polynomial with at most $`s`$ nonzero terms and coefficients of modulus at most $`C`$. If $`\alpha^u=\beta^w`$ for any nonzero integers $`u,w`$, then

```math
                  H(\beta)\le J_{s,C} H(\alpha).                       \tag{4}
```

The same holds if $`\alpha^u/\beta^w`$ is a root of unity, by taking a further common power. In particular for $`\alpha^v=\beta`$ and $`v\ge1`$,

```math
             [\mathbb Q(\alpha):\mathbb Q(\beta)]
                   =v H(\alpha)/H(\beta)\ge v/J_{s,C}.               \tag{5}
```

These two statements require neither a degree bound nor a bound on the gaps between occupied exponents. One may take $`\ln\ln(3J_{s,C})\ll s^3(\ln(2s)+(s-1)\ln(Cs))`$ with an absolute implied constant.

After trimming Laurent monomials write the original relation with increasing exponents $`0=m_0<\cdots<m_{r-1}`$, $`r\le s`$. Stop at the **first vanishing prefix**. It is an annihilating polynomial for $`\beta`$ in its own right; replace the original expression by this prefix. This choice ensures that every earlier prefix $`P_i(\beta)=\sum_{j\le i}c_j\beta^{m_j}`$ is nonzero, even if the original relation has unrelated zero subsums. At an embedding with $`|z|\le1`$ the equality to the negative suffix gives $`|P_i(z)|\le Cs |z|^{m_{i+1}}`$. At an embedding with $`|z|>1`$ use $`|P_i(z)|\le Cs |z|^{m_i}`$. Since $`\beta`$ is a unit and $`P_i(\beta)`$ a nonzero algebraic integer, multiplication gives

```math
      1\le |N P_i(\beta)|\le(Cs)^{d(\beta)}
                                      M(\beta)^{m_i-m_{i+1}}.
```

Thus every successive gap in this chosen relation obeys $`(m_{i+1}-m_i)h_{\rm abs}(\beta)\le\ln(Cs)`$. Its total width $`W`$ consequently satisfies $`W h_{\rm abs}(\beta)\le(s-1)\ln(Cs)`$. The unit condition supplies both the integrality of the prefixes and the equality between the products of the exterior radii and the reciprocals of the interior radii. This is the elementary norm argument behind the sparse polynomial gap theorem. [Related norm estimate for gaps in signed representations](a-common-interval-for-nondegenerate-representations-by-signed-powers.md#splitting-at-a-gap).

The existing division-line exponent theorem states that for every nontorsion unit with any rational relation in at most $`s`$ powers and of width times absolute height at most $`D`$, its logarithmic Mahler measure is at most $`J(s,D)`$ times the least positive logarithmic measure on its rational division line. The bound is effective, with $`\ln\ln(3J(s,D))\ll s^3(\ln(2s)+D)`$. On this line the logarithmic measures are positive integer multiples of the least one. Substitute $`D=(s-1)\ln(Cs)`$. As $`\alpha`$ belongs to the same line, its measure is at least the least one, proving (4). For (5), $`h_{\rm abs}(\beta)=v h_{\rm abs}(\alpha)`$ and $`\mathbb Q(\beta)\subseteq\mathbb Q(\alpha)`$, giving the equality there. The result compares two positive measures; it does not by itself bound the least measure away from zero. [Sparse division-line exponent bound](../../solved-conjectures/research/lehmer-mahler-measure/a-sparse-division-line-gap-without-field-torsion-bounds.md#exponent-bounds-in-terms-of-height-times-width) · [Least positive measure and the division-line spectrum](../../solved-conjectures/research/lehmer-mahler-measure/sparse-multiples-and-primitive-unit-lines.md#the-primitive-unit-in-the-field-generated-by-stable-powers).

## Lifting a bounded-arity word and using the smaller degree

When $`h`$ is sufficiently small the every-prime inverse supplies a nontorsion algebraic unit $`\alpha`$ whose monic minimal polynomial vanishes at $`x`$ modulo $`p`$, with

```math
                   d(\alpha)\ll_\kappa nh/F(\ln(1/h)),\qquad
                   H(\alpha)\ll_\kappa h .                              \tag{6}
```

If $`Q(\alpha^v)\ne0`$, its norm is a nonzero integer divisible by $`p`$, since reduction of the minimal polynomial at $`x`$ makes the resultant divisible by $`p`$. But

```math
       \ln|N Q(\alpha^v)|\le d(\alpha)\ln(Cs)+(v\deg Q)H(\alpha)
        \ll_\kappa n h\big(\ln(Cs)/F(\ln(1/h))+A\big)<\ln p .
```

So $`Q(\beta)=0`$ for $`\beta=\alpha^v`$, and $`\beta`$ is a nontorsion unit. In particular $`d(\beta)\le\deg Q\le An/v`$. A constant $`Q`$ cannot give (1) for primes larger than $`C`$. The case of a repeated signed position after collecting coefficients is covered by using the stated coefficient and term bounds for the resulting nonzero polynomial. [Every-prime inverse and its hypotheses](how-many-high-order-multipliers-have-a-small-binary-set-at-one-prime.md#the-degree-and-height-of-a-factor-at-a-slow-multiplier).

Dobrowolski's inequality, with bounded degrees absorbed by Northcott's theorem, gives $`H(\beta)\gg g(d(\beta))`$. The function $`g`$ decreases on $`[0,\infty)`$ since $`\ln16>e`$ and $`\ln t/t`$ decreases for $`t>e`$. Also $`g(At)\gg_A g(t)`$. By (4) and (6) we have $`H(\beta)\ll_{\kappa,s,C} h`$, proving (2). When $`h`$ exceeds the smallness threshold, (2) follows by decreasing its constant since $`g`$ is bounded. [Dobrowolski's degree-dependent bound](https://doi.org/10.4064/aa-34-4-391-401).

For (3), $`g(d(\beta))\ll h`$ implies $`d(\beta)\ge\exp(c h^{-1/3}\ln(1/h))`$ when $`h\to0`$. Indeed for $`t=\ln(16+d(\beta))`$ one has $`t/\ln t\gg h^{-1/3}`$, first giving $`t\gg h^{-1/3}`$, then $`t\gg h^{-1/3}\ln(1/h)`$. By (5),

```math
                   v\,d(\beta)\le J_{s,C}d(\alpha)
                            \ll_{\kappa,s,C} nh/F(\ln(1/h)).
```

This proves (3). At the intermediate scale, the maximum conjugate modulus $`R_\alpha`$ satisfies $`v\ln R_\alpha\le H(\beta)\le J_{s,C}H(\alpha)`$. The quadratic house inequality $`(6+10d(\alpha)\ln R_\alpha)H(\alpha)\ge1`$ gives $`v\le20J_{s,C}d(\alpha) H(\alpha)^2`$ for $`H(\alpha)\le1/12`$. Substitution of (6) gives the cubic upper bound. Equivalently, for $`u=v/n\to0`$ it gives $`h\gg (uF(\ln(1/u)))^{1/3}`$: if $`h\ge u^{1/4}`$ this follows directly, and otherwise $`\ln(1/h)\ge\frac14\ln(1/u)`$. [Quadratic house estimate](../../solved-conjectures/research/lehmer-mahler-measure/a-quadratic-lehmer-bound-from-the-capacity-of-a-disk-and-radial-slits.md).
