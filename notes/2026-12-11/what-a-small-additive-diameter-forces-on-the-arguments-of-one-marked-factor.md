# What a small additive diameter forces on the arguments of one marked factor

Let $`p`$ be prime, $`y\in\mathbb F_p^\times`$, and $`D`$ the signed additive diameter with generators $`1,y,\ldots,y^{n-1}`$. Let $`P`$ be any monic irreducible integral unit polynomial of degree $`1\le d\le n`$ with $`P(y)=0\bmod p`$. Write $`\alpha_i`$ for all its complex roots, $`H=\ln M(P)`$, and $`C=D/n`$. For every $`\epsilon>0`$ define

```math
  \Delta_\epsilon(P)=\tfrac12d\ln d
         -\sum_{i\lt j}\ln\max\{|\alpha_i-\alpha_j|,\epsilon\}.
```

Then

```math
 \ln p\le(n-1)(H+d\epsilon)+\Delta_\epsilon(P)
             +d[\ln(1+C)+2\ln(n/d)+O(1)].                               \tag{1}
```

All constants in this note are absolute. In the limit $`\epsilon\downarrow0`$ the defect is $`(d/2)\ln(d/R_P)`$ with $`R_P=|\mathrm{disc}(P)|^{1/d}`$. The positive cutoff caps the contribution of every unusually close pair at once.

There is also a bound in terms of an angular count directly observable from $`P`$. Write the arguments as $`0\le\theta_0\le\cdots\le\theta_{d-1}\lt2\pi`$, preserving multiplicities. Let

```math
 K=1+\sup_{0\le t\le2\pi}
      \left|\#\{j:\theta_j\lt t\}-dt/(2\pi)\right| .
```

One has

```math
      \ln p\le nH+d\ln(1+C)+O\big(dK\ln(\mathrm e n/d)+dH\big).          \tag{2}
```

Both bounds use one marked irreducible factor irrespective of the other factors present in a collision polynomial.

## Determinants of the power columns

Use the integer power basis in the order $`\mathbb Z[X]/P`$, and let $`A`$ have columns the first $`n`$ powers in that basis. Reduction at $`y`$ maps the order onto $`\mathbb F_p`$. The convex hull $`B_0`$ of the signed columns has $`DB_0`$ containing at least $`p`$ distinct integer points, since each residue has a signed representative of cost at most $`D`$. The first $`d`$ columns form the standard basis. The unit cells centered at these integer points fit in $`(D+d/2)B_0`$. Coning a facet triangulation of $`B_0`$ to zero bounds its volume by $`2^d/d!`$ times the sum of absolute maximal minors. Thus

```math
 p\le\frac{[2(D+d/2)]^d}{d!}\binom nd\max_I |\det A_I|.                 \tag{3}
```

For an index set $`I=\{j_1,\dots,j_d\}`$, its determinant, up to sign, is the Schur polynomial
$`s_I(z)=\det(z_i^{j_l})/\prod_{i\lt j}(z_j-z_i)`$ evaluated at the roots. Indeed multiplication by the ordinary Vandermonde matrix evaluates power-basis columns at these roots. Divisibility of the alternating numerator by the Vandermonde makes this polynomial holomorphic even at repeated nodes. [Power-basis minors as Schur polynomials](../../solved-conjectures/research/lehmer-mahler-measure/how-binary-occupancy-in-one-interval-controls-mahler-measure.md#finite-bounds-from-traces-of-roots)

Independently perturb the roots to $`z_i=\alpha_i+\epsilon e^{it_i}`$, with uniform angles. Iterated subharmonicity gives $`\ln|s_I(\boldsymbol\alpha)|\le\mathbb E\ln|s_I(\mathbf z)|`$ whenever the left side is finite. The boundary logarithms of a nonzero polynomial on these product circles are integrable by iterated one-variable Jensen. Alternatively one may regularize the submean by $`\ln(|s_I|+\delta)`$ and take $`\delta\downarrow0`$. Hadamard bounds the log numerator by $`(d/2)\ln d+(n-1)\sum_i\ln^+|z_i|`$. Each summand is at most $`\ln^+|\alpha_i|+\epsilon`$. For the denominator one-variable Jensen first at $`i`$ and then at $`j`$ gives

```math
 \mathbb E\ln|z_i-z_j|
  =\mathbb E_{t_j}\ln\max(\epsilon,|\alpha_i-z_j|)
  \ge\ln\max(\epsilon,|\alpha_i-\alpha_j|).
```

For the inequality the expectation is at least $`\ln\epsilon`$ and at least $`\mathbb E_{t_j}\ln|\alpha_i-z_j|`$. Consequently $`\ln|\det A_I|\le(n-1)(H+d\epsilon)+\Delta_\epsilon(P)`$. Substituting in (3), using $`d!\ge(d/\mathrm e)^d`$ and $`\binom nd\le(\mathrm e n/d)^d`$, gives (1). This estimate does not require a bound on the norm of a polynomial cofactor.

## Comparison with equally spaced arguments

Put $`u_j=e^{i\theta_j}`$ and $`\rho_j=|\alpha_j|`$ in the same angular order. Because $`|\alpha_i-\alpha_j|\ge\sqrt{\rho_i\rho_j}|u_i-u_j|`$, replacing all roots in the truncated log product by their phases changes its lower bound by at most $`(d-1)\sum_j|\ln\rho_j|/2=(d-1)H`$. The equality uses that the polynomial defines a unit.

For the unperturbed $`d`$th roots of unity the sum of the pair log distances is $`(d/2)\ln d`$ by their Vandermonde determinant. Extend the angles by $`\theta_{j+d}=\theta_j+2\pi`$ and put $`\delta_j=\theta_j-2\pi j/d`$. The counting discrepancy gives $`|\delta_j|\le2\pi K/d`$, including at repeated angles by taking one-sided limits.

Consider oriented pairs at cyclic separation $`s`$ with $`1\le s\le d/2`$. Give the antipodal separation half weight when $`d`$ is even, so all unordered pairs are counted once. Write $`f(t)=\ln(2|\sin(t/2)|)`$. For $`s>8K`$ Taylor-expand at $`t=2\pi s/d`$ with increment $`\delta_{j+s}-\delta_j`$. The segment stays at distance $`\gg s/d`$ from $`2\pi\mathbb Z`$, so $`|f''|\ll d^2/s^2`$. The linear term sums to zero over $`j`$ by periodicity. Discarding the cutoff can only lower the log sum at these separations. Thus the loss relative to the regular polygon is at most $`O(dK^2/s^2)`$ per separation, or $`O(dK)`$ in total.

There are $`O(dK)`$ remaining pairs. Each regular polygon chord has length at most $`O(K/d)`$ there, and the cutoff guarantees a log distance of at least $`\ln\epsilon`$ for the actual pair. Their total loss is at most $`O(dK\ln(2+K/(d\epsilon)))`$. Together the two ranges prove

```math
           \Delta_\epsilon(P)
           \ll dH+dK\ln\big(2+K/(d\epsilon)\big).
```

Taking $`\epsilon=K/n`$ in (1) proves (2). The argument permits coincident arguments and arbitrary relative radial displacements.

## Mean-square angular displacement and power sums

The largest angular discrepancy in (2) can be replaced by a mean-square displacement at a small extra logarithmic cost. Put $`x_j=\theta_j/(2\pi)`$, $`b=d^{-1}\sum_{j=0}^{d-1}(dx_j-j)`$, and $`\xi_j=dx_j-j-b`$. Set $`\kappa_j=1+|\xi_j|`$ and $`L=(d^{-1}\sum_j\kappa_j^2)^{1/2}`$. Then

```math
 \ln p\le nH+d\ln(1+C)
       +O\!\left(dL[\ln(2L)+\ln(\mathrm e n/d)]+dH\right).              \tag{3a}
```

To prove this, retain all regular-polygon linear terms before splitting the pairs. They sum to zero by periodicity, also for the rotated comparison grid specified by $`b`$. At any pair with $`s>8\max(\kappa_i,\kappa_j)`$, the Taylor error is at most $`O((\kappa_i^2+\kappa_j^2)/s^2)`$. Summing the cost charged to index $`i`$ over all its such separations costs $`O(\kappa_i)`$. At the remaining pairs, charge the larger $`\kappa_i`$. For each fixed $`i`$ there are at most two other indices at each separation $`s\le8\kappa_i`$. Dropping the linear approximation costs at most $`O(\kappa_i/s)`$ per pair, as $`|f'(2\pi s/d)|\ll d/s`$. The clipped logarithm loses at most $`O(\ln(2+\kappa_i/(d\epsilon)))`$ per pair compared with the regular chord. It follows that

```math
 \Delta_\epsilon(P)\ll dH+
   \sum_i\kappa_i\big[\ln(2\kappa_i)+\ln(2+\kappa_i/(d\epsilon))\big].
```

For a nonnegative parameter $`a`$, size-biased Jensen gives $`d^{-1}\sum_i\kappa_i\ln(2+a\kappa_i)\le L\ln(2+a L)`$. In fact with $`\bar\kappa`$ the mean, its Jensen upper bound is $`\bar\kappa\ln(2+aL^2/\bar\kappa)`$, and $`t\ln(2+c/t)`$ increases for $`t>0`$. Taking $`\epsilon=L/n`$ proves (3a).

Here $`L^2`$ is comparable up to absolute positive factors to one plus the following integral or series:

```math
 \int_0^1 |G(t)-\bar G|^2\,dt
     =\tfrac1{12}+d^{-1}\sum_j\xi_j^2
     =\frac{1}{2\pi^2}\sum_{k\ge1}
                \frac{\big|\sum_j e^{ik\theta_j}\big|^2}{k^2},
 \qquad G(t)=\#\{j:x_j\lt t\}-dt,\quad \bar G=\int_0^1G(t)\,dt .
```

For the first equality integrate the quadratic between successive ordered jumps. The integral of $`G^2`$ equals $`1/12+d^{-1}\sum_j(dx_j-j-1/2)^2`$, and $`\bar G=1/2-b`$. Repeated jumps follow by continuity. For the series, the distributional derivative of the periodic function $`G`$ has nonzero Fourier coefficients $`\sum_j e^{-2\pi ikx_j}`$. Divide each coefficient by $`2\pi ik`$ and use Parseval. Thus (3a) measures contributions from the whole set of conjugate angles.

## Consequence at high-order marks

Now take $`n=\lfloor\log_2p\rfloor`$, let $`h`$ be $`n^{-1}`$ times the log number of ordinary binary subset sums, and put $`v=\ln(1/h)`$. Suppose $`h\to0`$ and $`\mathrm{ord}_p(y)>p^{1/3}`$. Choose any marked irreducible factor $`P`$ of the small-slope plateau polynomial in the binary-diameter construction. All its binary words have native support at most $`\exp[(1+o(1))nh]`$, by first projecting to the full plateau. It is a nontorsion unit polynomial. A cyclotomic factor would give order at most its conductor, which is $`O(d^2)`$ since $`\varphi(k)\ge\sqrt{k/2}`$. The native height inequality and the many-prime native degree estimate therefore give

```math
          H=O(h),\qquad
          d/n\ll h\sqrt{\ln v}/v^{3/2}.                                  \tag{4}
```

For height, use the native bound $`I(H)\le -n^{-1}\ln\max_z\mu_{P,n}(z)`$ with increasing $`I`$ satisfying $`I(H)\sim H`$ at zero, and bound the peak exponent by log support. For degree, apply the native primary-factor estimate to $`P`$. [Height from a native binary atom](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber) · [Native degree at a small-support mark](how-binary-support-controls-the-directed-and-undirected-additive-diameters.md#what-a-high-order-sequence-attaining-the-leading-coefficient-must-retain)

In particular suppose $`\ln(1+C)=o(v^{3/2}/(h\sqrt{\ln v}))`$. This includes the order of diameter growth attained by the short-period examples. For every $`\omega\to\infty`$, (1), (2) and (4) force, simultaneously for every such marked factor,

```math
 \Delta_{1/(d\omega)}(P)\ge(\ln2-o(1))n,\qquad
 K\gg \frac{n/d}{\ln(\mathrm e n/d)}
    \gg\frac{\sqrt v}{h\sqrt{\ln v}}.                                   \tag{5}
```

The same lower bound for $`K`$ holds for $`L`$. Indeed, if $`L\ge n/d`$ it already holds. Otherwise $`\ln(2L)\ll\ln(\mathrm e n/d)`$ in (3a). In particular the power-sum series above must be $`\gg((n/d)/\ln(\mathrm e n/d))^2`$.

The first condition forces $`R_P\le d\exp[-(2\ln2-o(1))n/d]`$ and continues to hold after every pair distance below $`1/(d\omega)`$ is increased to that threshold. Conversely, for a fixed $`\sigma>0`$, if even one marked factor has $`\Delta_{1/(d\omega)}(P)\le(\ln2-\sigma)n`$, (1) gives $`\ln(1+C)\gg_\sigma n/d\gg_\sigma v^{3/2}/(h\sqrt{\ln v})`$. The same larger bound follows from (2) whenever $`K\ln(\mathrm e n/d)=o(n/d)`$. These estimates leave open whether a small binary support is possible at the required high-order marks.
