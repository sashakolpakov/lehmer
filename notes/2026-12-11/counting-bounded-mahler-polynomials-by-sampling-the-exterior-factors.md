# Counting bounded Mahler polynomials by sampling the exterior factors

Fix a real number $`M\ge1`$. Let $`N(d,M)`$ count the positive-leading-coefficient integer polynomials of degree at most $`d`$ with Mahler measure at most $`M`$. Then

```math
                         \ln N(d,M)\ll_M \frac{d}{\ln(2d)}.             \tag{1}
```

The estimate includes arbitrary multiplicities and leading coefficients. We use the folded-root energy estimate and the powered filter from the [proof of the subexponential census](a-subexponential-count-of-bounded-mahler-polynomials-and-slow-prime-field-multipliers.md#amplifying-the-accuracy-of-one-coarse-classification). The improvement comes from recording the exterior factors at an angular resolution that depends on their distance from the circle.

## The estimate needed from the powered filter

Start with squarefree polynomials $`P`$ of one fixed degree $`d`$ and one leading coefficient $`a\le M`$. For $`0\le L\le(\ln d)/8`$ write $`R=e^{L/d}`$ and $`v=\alpha/R`$ for each root $`\alpha`$ of $`P`$. Set

```math
       A_P(z)=\prod_{|v|>1}\frac{1-vz}{1-z/\bar v},\qquad \rho=e^{-1/d}.
```

For each fixed $`L`$, it suffices to classify the functions $`A_P`$ so that the supremum distance between members of a class on $`|z|=\rho`$ is at most a fixed $`\epsilon(M)>0`$. Within any such class the powered filter distinguishes the polynomials using at most $`\exp(O_M(d^{11/16}\sqrt{\ln(2d)}))`$ descriptions. The estimate in the linked proof holds throughout the indicated range of $`L`$. Its energy is bounded by $`C_Md(\ln(2d)+L)`$, the trace encoding costs at most $`O_M(e^L d^{1/16}\sqrt{d(\ln(2d)+L)})`$ in the logarithm, and the error in recovering a Newton trace decreases uniformly since $`e^{-L}\ge d^{-1/8}`$. We may decrease $`\epsilon(M)`$ and assume $`0\lt\epsilon(M)\le1`$.

## Sample one group of factors on a circle

Let $`G(z)`$ be the product for a group of $`r`$ exterior roots, and assume $`\prod |v|\le M`$. Write $`\xi=1/v`$ for the zero of a factor, $`\theta_\xi=\arg\xi`$ and $`w_\xi=1-\rho|\xi|`$. Fix $`0\lt h\le1`$ such that $`w_\xi\ge c h`$ for every factor, with $`c>0`$ absolute. Take $`J=\lceil 2\pi/h\rceil`$ equal angular intervals with length $`\ell=2\pi/J`$. For $`0\lt\eta\le1`$, the products can be classified so that same-class functions differ everywhere on $`|z|=\rho`$ by at most $`\eta`$. When $`r\ge1`$, the logarithm of the number of classes is at most

```math
       C_M \frac r\eta\left(\ln\left(2+\frac{J\eta}{r}\right)
                                   +\ln(2+1/\eta)\right).              \tag{2}
```

For $`r=0`$ the product is one. To see the angular resolution needed when $`r\ge1`$, the factor divided by $`|v|`$ is a Blaschke factor times a complex number of modulus one. Its modulus is at most one in the disk. Its angular derivative on the sampled circle has modulus

```math
  \frac{\rho(1-|\xi|^2)}{|1-\rho|\xi|e^{i(\theta-\theta_\xi)}|^2}
       \ll \frac{w_\xi}{w_\xi^2+\mathrm{dist}(\theta,\theta_\xi)^2},
```

where the distance is the shorter angular distance. Indeed the numerator is at most $`2w_\xi`$. For $`0\le b\le1`$ and $`|t|\le\pi`$, the squared modulus $`|1-be^{it}|^2=(1-b)^2+2b(1-\cos t)`$ is bounded below by an absolute constant times $`(1-b)^2+t^2`$. This follows from $`1-\cos t\gg t^2`$ for $`b\ge1/2`$, and from $`1-b\ge1/2`$ otherwise.

On each interval $`I`$ the displayed kernel has supremum at most a constant times its infimum, because its width $`w_\xi`$ is at least $`c h`$ and the distance varies by at most $`h`$. Its integral on the full circle is bounded absolutely. The product rule, with the other normalized factors bounded by one, therefore gives

```math
  W_I=\ell\sup_{\theta\in I}|\partial_\theta G(\rho e^{i\theta})|,
             \qquad \sum_I W_I\ll_M r.                                \tag{3}
```

Record $`b_I=\lfloor 16W_I/\eta\rfloor`$ for each interval. Sample that interval at the left endpoints of $`1+b_I`$ equal subintervals. Every point is within $`\eta/16`$ in function value of its preceding site. The number $`B=\sum_I b_I`$ of additional sites is at most $`C_M r/\eta`$. The number of such site profiles is at most $`\binom{J+\lfloor C_Mr/\eta\rfloor}{\lfloor C_Mr/\eta\rfloor}`$.

Round the initial sampled value on a square grid of mesh $`\eta/32`$. At each successive site keep the stored value until its distance from the sampled value exceeds $`\eta/4`$. At that site record a new rounded value. Each update uses at least $`\eta/4-\eta/16`$ of variation since the previous recorded site. By (3) the total number of updates is at most $`U=\lfloor C'_M r/\eta\rfloor`$. Their positions among $`J+B`$ sites have at most $`\binom{J+B+U}{U}`$ possible records. Each new rounded value, including the initial one, has $`O_M((1+1/\eta)^2)`$ possibilities. At all angles the error from the last stored value is at most $`\eta/4+\eta/16`$. A common record gives distance less than $`\eta`$ between the functions, including on the final subinterval before the circle closes. The binomial estimates and the recorded values give (2).

## Choose the folding radius and the groups together

Take $`T=\lfloor(\ln d)/16\rfloor`$ and work with $`d`$ large enough that $`T\ge2`$. Choose $`L`$ uniformly from the integers $`T,\ldots,2T-1`$. For each folded root write $`\Delta=d\ln|\alpha|-L>0`$. Use one group for $`\Delta>T`$, called the far group below. Put $`m=\lfloor\log_2 T\rfloor`$, $`t_i=2^{-i}T`$ and group the remaining roots by $`\Delta`$.

- For $`0\le i\lt m`$, take $`t_i/2\lt\Delta\le t_i`$.
- For $`i=m`$, take $`0\lt\Delta\le t_m`$. Here $`1\le t_m\lt2`$.

All the angular samples use the same radius $`\rho`$. In a group with index $`i`$, use $`h_i=t_i/d`$ and $`J_i=\lceil2\pi/h_i\rceil`$. For a nonterminal group, $`|\xi|=e^{-\Delta/d}`$ gives $`w_\xi\ge1-e^{-t_i/(2d)}\gg h_i`$. For the terminal group, $`w_\xi\ge1-e^{-1/d}\gg t_m/d`$, even if $`\Delta`$ is arbitrarily small. The far group can take $`h=T/d`$, since $`w_\xi\ge1-e^{-T/d}`$.

The number of roots that can be folded for any of these choices of $`L`$ is at most $`d\ln M/T`$, by $`\sum_\alpha\ln^+|\alpha|\le\ln M`$. For each such root, group $`i`$ allows at most $`t_i+1`$ integer values of $`L`$, including in the terminal group. Consequently, writing $`r_i`$ for its population and $`D=d/T`$, we have

```math
            \mathbb E_L r_i\ll_M 2^{-i}D,\qquad
            J_i\ll 2^i D.                                               \tag{4}
```

The far group has at most $`D\ln M`$ roots at every $`L`$ and has $`O(D)`$ base intervals.

Take $`\eta_i=\eta_*/(i+1)^2`$ for index $`i`$, and $`\eta_*`$ for the far group, where $`\eta_*>0`$ is fixed so that $`M^2(1+\sum_{i\ge0}(i+1)^{-2})\eta_*\le\epsilon(M)`$. If two polynomials agree on all group records then their full products differ by at most $`\epsilon(M)`$ on the sampled circle. Indeed, telescope the difference of the products. In each summand the partial product from each polynomial is bounded by the product of its exterior moduli, at most $`M`$.

For a fixed $`J`$ the function $`x\mapsto x\ln(2+J/x)`$, extended at zero by zero, is increasing and concave. Apply Jensen's inequality to (2) with $`x=r_i/\eta_i`$. From (4), the expected logarithmic cost of group $`i`$ is at most

```math
                 C_{M,\eta_*} D\,2^{-i}(i+1)^3.                        \tag{5}
```

For example, insert $`x_*=C_{M,\eta_*}2^{-i}D(i+1)^2`$ as an upper bound for the expected $`x`$. Then $`\ln(2+J_i/x_*)\ll_M i+1`$, and $`\ln(2+1/\eta_i)\ll_{\eta_*}1+\ln(i+1)`$. The far group costs $`O_{M,\eta_*}(D)`$ by (2) and monotonicity. Summing (5) shows that for each polynomial some choice of $`L`$ has total logarithmic class bound $`O_M(D)`$.

Record this choice and the sizes of the groups. Their logarithmic cost is $`O((1+\ln T)\ln(d+1))`$. For any fixed choice and size vector kept by the preceding bound, the product of the class counts is at most $`\exp(O_M(D))`$. Summing over choice and size records preserves this estimate. Using the powered filter inside each class adds $`O_M(d^{11/16}\sqrt{\ln(2d)})`$ to the logarithm. This proves (1) at fixed degree and leading coefficient for squarefree polynomials.

## Degrees, multiplicities and prime-field reductions

There are at most $`\lfloor M\rfloor`$ positive leading coefficients to sum over. Summing the squarefree count through degree $`d`$ preserves (1), since $`t/\ln(2t)`$ is increasing for $`t\ge2`$ and the extra logarithmic cost is at most $`\ln(d+1)`$.

For general polynomials record the positive content and the product of all distinct positive-leading primitive irreducible factors. Both have measure at most $`M`$. With $`K=\lfloor\ln d\rfloor`$ the squarefree count just proved bounds the number of possible labels of degree at most $`K`$ by $`\exp(O_M(K/\ln(2K)))=d^{o_M(1)}`$. Their multiplicities cost at most $`d^{o_M(1)}\ln(d+1)`$ in the logarithm. Among the known higher-degree labels there are at most $`\lfloor d/K\rfloor`$ coordinates and their multiplicities sum to at most $`\lfloor d/K\rfloor`$. Their logarithmic cost is at most $`\ln\binom{2\lfloor d/K\rfloor}{\lfloor d/K\rfloor}=O(d/\ln(2d))`$. This proves (1) with multiplicity.

At width $`n=\lfloor C\ln p\rfloor`$, the prime-field applications of the powered-filter census each use at most $`O_C(\ln p)`$ modular roots of each bounded-measure source of degree $`O_C(\ln p)`$. Substitution of (1) bounds their count by $`\exp(O_{C,M}(\ln p/\ln\ln p))`$. The dyadic-mean and exceptional-prime estimates hold for $`0\lt\delta\lt\min(1/2,C\ln 2)`$, and the every-prime peak estimate holds for sufficiently small fixed $`\delta>0`$, with the order and binary-atom thresholds stated in the [prime-field application](a-subexponential-count-of-bounded-mahler-polynomials-and-slow-prime-field-multipliers.md#apply-the-count-to-a-single-cyclic-group).
