# Counting polynomials of small log Mahler measure

Let $`N(d,H)`$ count positive-leading integer polynomials of degree at most $`d`$ and log Mahler measure at most $`H`$. Uniformly for $`0\lt H\le1`$ and $`d\ge3`$,

```math
 \ln N(d,H)\ll
     H\ln(e/H)\frac{d}{\ln d}+d^{11/16}\sqrt{\ln(2d)}.                 \tag{1}
```

Multiplicities are unrestricted and the implied constant is absolute. In particular the coefficient of $`d/\ln d`$ tends to zero with $`H`$ in the limit with $`H`$ fixed first. The number of possible angular profiles of the exterior roots already attains the first term for real reciprocal polynomials satisfying the same height and discriminant inequalities.

## Keep the height in the count of exterior roots

Use the adaptive proof with the single cap $`M=e`$, so that every analytic and rounding constant is absolute. At exact degree $`d`$, put $`T=\lfloor(\ln d)/16\rfloor`$, $`D=d/T`$, and choose the integer $`L`$ uniformly from $`T,\ldots,2T-1`$. For a root $`\alpha`$ above the folding radius $`e^{L/d}`$ put $`\Delta=d\ln|\alpha|-L`$. Group the roots in the dyadic intervals of widths comparable to $`2^{-i}T`$ down to width one, and also use a far group for $`\Delta>T`$. The total sum of positive log moduli is at most $`H`$. Only $`HD`$ roots can ever enter these groups. Any such root enters the group of index $`i`$ for $`O(2^{-i}T)`$ integer choices of $`L`$. With $`r_i`$ the group population and $`J_i`$ the number of its base angular intervals, this gives

```math
     \mathbb E r_i\ll HD\,2^{-i},\qquad J_i\ll D\,2^i,
     \qquad r_{\mathrm{far}}\le HD,\qquad J_{\mathrm{far}}\ll D .
```

At angular tolerance $`\eta_i=\eta_*/(i+1)^2`$ the logarithmic classification cost for population $`r`$ is

```math
            O\big(x\ln(2+J_i/x)+x\ln(2+1/\eta_i)\big),
                  \qquad x=r/\eta_i .
```

Here $`\eta_*`$ is the absolute constant from the proof with cap $`e`$. The first term is increasing and concave in $`x`$. Substituting $`x_*=C HD\,2^{-i}(i+1)^2`$ after Jensen's inequality gives expected cost

```math
           O\big(HD\,2^{-i}(i+1)^2[i+1+\ln(1/H)]\big).
```

The far group, with tolerance $`\eta_*`$, costs $`O(HD\ln(e/H))`$. Consequently some $`L`$ gives total logarithmic cost $`O(HD\ln(e/H))`$. Recording $`L`$ and the group sizes costs $`O((\ln d)^2)`$, and the powered trace encoding costs $`O(d^{11/16}\sqrt{\ln(2d)})`$ with the fixed cap $`e`$. Both estimates are independent of $`H`$. Sum over the two possible leading coefficients and over degrees up to $`d`$, absorbing the cost in the last term of (1). Enlarging the absolute constant covers small $`d`$. [Adaptive classification and powered trace encoding](counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md)

## Allowing repeated factors

For arbitrary multiplicities write $`P=c\prod_{j\ge1}Q_j^j`$, where $`c`$ is the positive content and each $`Q_j`$ is the squarefree product of all distinct primitive factors occurring exactly $`j`$ times, normalized to positive leading coefficient. Put $`e_j=\deg Q_j`$. There are at most two possible contents and $`\sum_j j e_j\le d`$. The degree vectors have logarithmic cost $`O(\sqrt d)`$ by the ordinary partition bound. For fixed degrees each nonconstant $`Q_j`$ has log measure at most $`H`$, and the squarefree estimate counts its possibilities.

Put $`\gamma=11/16`$. The sum of the residual terms fits the one in (1), since Hölder gives

```math
       \sum_j e_j^\gamma
        \le d^\gamma
        \left(\sum_{j\ge1} j^{-\gamma/(1-\gamma)}\right)^{1-\gamma}
        \ll d^\gamma .
```

For $`e_j\ge d^{1/4}`$, the sum of $`e_j/\ln(2e_j)`$ is at most $`4d/\ln d`$. The degrees below this threshold sum to $`O(d^{5/8})`$: for $`j\le d^{3/8}`$ use $`e_j\lt d^{1/4}`$, and for larger $`j`$ use $`\sum j e_j\le d`$. Since $`H\ln(e/H)\le1`$, the latter cost is absorbed by the residual. Bounded positive degrees obey the same estimates by enlarging their absolute constant. This proves (1) for all polynomials. For each fixed $`\varepsilon>0`$, the residual in (1) can also be replaced by $`O_\varepsilon(d^{1/2+\varepsilon})`$, allowing the leading implied constant to depend on $`\varepsilon`$. It suffices to take $`0\lt\varepsilon\lt1/4`$. Take $`T=\lfloor c_\varepsilon\ln d\rfloor`$ with $`c_\varepsilon`$ sufficiently small, and decrease the coefficient of $`\ln d`$ in the powering exponent so that the factor $`e^{2T} C_e^s\sqrt{\ln(2d)}`$ is $`O_\varepsilon(d^{\varepsilon/2})`$. A smaller fixed grid precision still yields Newton injectivity. In the multiplicity argument use $`\gamma=1/2+\varepsilon/2`$. For its leading term split at $`e_j=d^b`$, with $`0\lt b\lt 2\gamma-1`$. The smaller degrees sum to $`O(d^{(1+b)/2})`$ by splitting at $`j=d^{(1-b)/2}`$.

## Consequence for the number of slow multipliers

Fix $`C>0`$, put $`n=\lfloor C\ln p\rfloor`$, and let $`N_p(C,\delta)`$ count multipliers of order at least $`(\log_2p)^2`$ whose largest fair binary atom at width $`n`$ is at least $`p^{-\delta}`$. Write $`F(v)=v^{3/2}/\sqrt{\ln v}`$ for $`v\ge3`$. For sufficiently small fixed $`\delta>0`$, at every sufficiently large prime the available lift at $`N=\lceil C\ln p\rceil`$ gives a marked nontorsion unit with degree $`d_0\ll \delta\ln p`$, height $`H\ll_C\delta`$ and negative log largest atom at most $`O_C(\delta\ln p)`$. Indeed one extra bit reduces the peak by at most two, and the inverse with exponent $`2\delta`$ loses $`NE((\ln2)/(16\delta))=o_C(\delta\ln p)`$ in the native peak. Its bound using $`I(H)`$ gives the stated height. The native all-unit estimate for that peak exponent is at least $`c d_0 F(\ln(N/d_0))`$ once $`N/d_0`$ is sufficiently large. Consequently

```math
       d_0\ll_C \frac{\delta\ln p}{F(\ln(1/\delta))}.
```

At $`n=\lfloor\log_2p\rfloor`$ the same estimates hold for order at least $`\kappa n`$, with constants depending on fixed $`\kappa>0`$. [Every-prime lift and the height comparison](../../solved-conjectures/research/lehmer-mahler-measure/lifting-small-binary-supports-at-logarithmic-width-at-every-prime.md) · [All-unit estimate for the native peak](using-powers-of-a-congruence-ideal-to-bound-every-binary-atom.md) · [The linear-order threshold at the standard width](how-many-high-order-multipliers-have-a-small-binary-set-at-one-prime.md#the-degree-and-height-of-a-factor-at-a-slow-multiplier)

Each possible minimal polynomial is squarefree and contributes at most $`d_0`$ roots. Applying (1) at the displayed degree cutoff, with $`H=C'\delta`$, and taking $`p\to\infty`$ first gives

```math
 \limsup_{p\to\infty}
      \frac{\ln(1+N_p(C,\delta))\,\ln\ln p}{\ln p}
     \ll_C \frac{\delta^2\ln(1/\delta)}{F(\ln(1/\delta))}
     =\delta^2\sqrt{\frac{\ln\ln(1/\delta)}{\ln(1/\delta)}}.             \tag{2}
```

In particular, take sufficiently small fixed $`\eta>0`$. At each sufficiently large prime, every collection of at least $`\exp(\eta\ln p/\ln\ln p)`$ eligible multipliers contains one whose binary support has size at least

```math
       p^{\,c_C\sqrt{\eta}\,[\ln(1/\eta)/\ln\ln(1/\eta)]^{1/4}} .
```

Indeed take the exponent on the right as $`\delta`$ with $`c_C>0`$ sufficiently small. A support of size at most $`p^\delta`$ has a peak at least $`p^{-\delta}`$, and $`\ln(1/\delta)\sim\frac12\ln(1/\eta)`$ as $`\eta\downarrow0`$.

## How many angular profiles the filter must distinguish

For each sufficiently small fixed $`H>0`$ and arbitrarily large even degree $`d`$, there are at least

```math
         \exp\big(c H\ln(1/H)d/\ln d\big)                               \tag{3}
```

distinct monic real reciprocal polynomials with constant coefficient one, log Mahler measure at most $`H`$, and circular angular counting discrepancy bounded by an absolute constant on every interval. For every integer $`L\in[T,2T)`$, their folded exterior filters are pairwise separated in supremum norm on $`|z|=e^{-1/d}`$ by an absolute constant. Each polynomial has discriminant of modulus at least one. This discriminant bound holds simultaneously after raising its entire root set to each integer power $`1\le q\le c\ln d/H`$, for an absolute $`c>0`$. The construction concerns real polynomials. Equation (3) gives a lower bound on classes for a method that codes the exterior filter by fixed supremum precision using these archimedean restrictions.

Choose a large odd prime $`N`$ and, by Bertrand's postulate, an odd prime $`k`$ between $`c_0 H N/\ln N`$ and $`3c_0 H N/\ln N`$, with a sufficiently small absolute $`c_0>0`$. Put $`d=N+k`$, $`T=\lfloor(\ln d)/16\rfloor`$, and $`a=3T/d`$. Start from all $`N`$th roots of unity and choose $`k`$ of their angles. Choose the angle zero and one angle within $`1/(10k)`$ of each $`2\pi j/k`$, taking the choices in opposite pairs. For the positive angles offer choices spaced by at least $`A T/d`$, with a fixed large absolute $`A`$. Each interval contains at least $`c_1/H`$ choices for a constant $`c_1>0`$, since the $`N`$th-root mesh is $`2\pi/N=o(T/d)`$ and $`k\asymp H d/\ln d`$. Distinct candidate sites in different intervals are also at least $`A T/d`$ apart for small $`H`$. There are $`(k-1)/2`$ independent choices. This gives (3).

At every chosen angle replace the root $`u`$ by the pair $`e^a u,e^{-a}u`$. The resulting multiset is invariant under conjugation and inversion. The roots are distinct, their product is one, and their number is even. Their log Mahler measure is $`ka\le H`$. Their angular list consists of the regular $`N`$-gon and one additional list within $`1/(10k)`$ of the regular $`k`$-gon, which gives the asserted counting discrepancy.

At a common folding parameter $`L`$, the filter zeros have radius $`s=e^{L/d-a}\lt e^{-1/d}`$ and lie at the conjugates of the chosen angles. The constant $`|v|`$ of each exterior factor is at least one. Compare two choices and take the zero corresponding to an unmatched angle. At this point a normalized factor from the competing filter, with angular separation $`b`$, has squared modulus

```math
       \frac{s^2|1-e^{ib}|^2}{(1-s^2)^2+s^2|1-e^{ib}|^2}
             =\left(1+\frac{(1-s^2)^2}{s^2|1-e^{ib}|^2}\right)^{-1}.
```

The candidate angles are $`A T/d`$ separated and $`1-s^2\ll T/d`$. Ordering the competing angles on either side shows that the log modulus of their product is at least $`-C A^{-2}\sum_{j\ge1}j^{-2}`$. The competing filter therefore has modulus bounded below by an absolute constant at that zero. The maximum modulus principle transfers this separation to the sampled circle. Allowing each polynomial to choose $`L`$ only partitions this separated family into at most $`T`$ subfamilies.

## The discriminants after powering

Fix $`1\le q\le c\ln d/H`$. For large $`N`$ this is below both primes $`N,k`$. Taking $`q`$th powers permutes the $`N`$ base angles and the $`k`$ reference angles separately. The powered selected angles remain distinct and are within $`q/(10k)`$ of distinct regular $`k`$-gon angles. Let $`V_q^2`$ denote the squared absolute Vandermonde of just these $`k`$ points on the unit circle. Then

```math
               V_q^2\ge k^k\exp(-Ckq\ln N).                            \tag{4}
```

Indeed for two reference points at cyclic index distance $`b`$ the chord has length at least $`4b/k`$. For $`b\ge C' q`$ the perturbed chord is at least $`(1-Cq/b)`$ times the original, with $`Cq/b\le1/2`$. There are at most $`k`$ pairs at each distance. Summing log losses costs $`O(kq\ln k)`$. For the remaining $`O(kq)`$ pairs, being distinct $`N`$th roots gives perturbed chord at least $`4/N`$, at cost $`O(kq\ln N)`$. The squared reference Vandermonde is $`k^k`$.

For points on two different rays one has $`|r u-t v|\ge\sqrt{rt}\,|u-v|`$. The radial factors cancel after multiplication across any pair of rays, since the radius product at each ray is one. The cross-ray part of the squared discriminant is thus at least $`N^N N^{2k} V_q^2`$. The first factor is the regular $`N`$-gon discriminant. Each extra point contributes $`N^2`$ against the base points on other rays by differentiation of $`X^N-1`$, and comparisons between pairs of extra points supply $`V_q^2`$. The $`k`$ same-ray factors contribute $`(e^{qa}-e^{-qa})^{2k}\ge(c'/N)^{2k}`$. Together with (4) this gives

```math
     \ln |\mathrm{disc}|\ge N\ln N-Ckq\ln N-O(k).
```

Since $`k\ll HN/\ln N`$, an absolute sufficiently small $`c`$ in the upper bound on $`q`$ makes this positive for all the stated powers. Thus this family also meets simultaneous discriminant lower tests on a growing power window. One arithmetic restriction detects the example immediately. Its unchanged angles include a primitive $`N`$th root, so an integral polynomial with that root would contain every primitive $`N`$th root. At the selected nonzero angles the original circle roots have been removed. The angular profiles also survive sufficiently small conjugation-symmetric perturbations of the neutral angles: all the finitely many powered discriminants above are strictly larger than one, the exterior filters stay fixed, and moving each angle by less than $`1/d`$ preserves bounded discrepancy. The neutral angles can thus all be chosen outside the roots of unity. A sharper count for integral polynomials could still exploit Galois constraints.
