# The information in a random companion in a primitive zero part

Let a fixed signed word on $`m`$ sites admit a nonempty family of $`Z`$ complete partitions into primitive zero sums. Suppose every part counted has at least $`g\ge3`$ sites. Choose a partition $`\Pi`$ uniformly, a site $`I`$ uniformly and independently of it, and a companion $`J`$ uniformly among the other sites in its part. Write $`B_i`$ for the part of $`i`$. Using natural logarithms, the following finite bound holds.

```math
 \frac{\ln Z}{m}\le I(\Pi;J\mid I)+\eta_g,
 \qquad
 \eta_g=\frac{\ln(g-1)}{g-2}+\frac{\ln g}{g}.
```

Here $`I(\Pi;J\mid I)`$ is conditional mutual information, the decrease in uncertainty about the sampled companion when the partition is revealed. In particular the left side can only be large if the **probabilities** of the pairs occurring in complete partitions give enough uncertainty. A union of individually possible edges can have arbitrarily high degree at the fixed Lehmer number. [Example with complete primitive partitions at minus Lehmer's number](large-successor-degree-in-every-order-at-lehmers-number.md)

Let $`p_{ij}=\Pr(J=j\mid I=i)`$ and $`H(p_i)=-\sum_j p_{ij}\ln p_{ij}`$. The estimate equivalently bounds the geometric mean of the effective numbers of companions, where the effective number at site $`i`$ is $`\exp H(p_i)`$:

```math
 \exp\!\left(\frac1m\sum_i H(p_i)\right)
 \ge e^{-\eta_g} Z^{1/m}
       \exp\!\bigl(\mathbb E\ln(|B_I|-1)\bigr).
```

The last factor is the uncertainty in choosing a companion that would remain even if the partition were known exactly. This inequality applies to every family of set partitions satisfying the size condition.

## Encoding the partition by a permutation

Given $`\Pi`$, choose a uniform cyclic ordering of the sites in each part, independently between parts. The successor map $`\sigma`$ is a permutation whose cycles identify the original parts. Its row marginals are precisely $`p_{ij}`$. As there are $`(s-1)!`$ cyclic orders on $`s`$ distinct sites,

```math
      H(\sigma)=\ln Z+\mathbb E\sum_{B\in\Pi}\ln((|B|-1)!).
```

Reveal the rows of $`\sigma`$ in an independent uniform random order, obtained by giving every row an independent uniform priority in $`[0,1]`$. With some rows revealed, let $`A_i`$ denote the unused columns when row $`i`$ is reached. Use the probability vector $`p_i`$ restricted and renormalized to $`A_i`$ to predict its choice. This prediction assigns positive probability to every possible realized choice. Nonnegativity of relative entropy and the conditional entropy chain rule give

```math
     H(\sigma)\le\sum_i H(p_i)+
                  \sum_i \mathbb E\ln\!\left(\sum_{j\in A_i}p_{ij}\right).
```

Condition on the permutation and on row $`i`$ having priority $`t`$. Its true column remains unused. Every other column remains unused with probability $`1-t`$. For $`x=p_{i,\sigma(i)}`$, Jensen's inequality bounds the corresponding expected logarithm, averaged in $`t`$, by

```math
 \int_0^1\ln(x+(1-t)(1-x))\,dt
       =-1+\frac{x\ln(1/x)}{1-x}.
```

The fraction increases on $`0<x<1`$, and every atom is at most $`1/(g-1)`$. Consequently $`H(\sigma)\le\sum_i H(p_i)-m+m\ln(g-1)/(g-2)`$. This uses the random row order from the entropy proof of Brégman's theorem with the actual marginal probabilities as predictors. [Random row reveal in the proof of Brégman's theorem](https://academicweb.nd.edu/~dgalvin1/pdf/bregman.pdf#page=1)

For each $`s\ge g`$, the bound $`\ln((s-1)!)\ge(s-1)(\ln(s-1)-1)`$ and monotonicity of $`(\ln s)/s`$ on $`s\ge3`$ give

```math
 \frac{\ln((s-1)!)}s\ge\ln(s-1)-1-\frac{\ln g}{g}.
```

Subtract the cyclic-order entropy. The two terms of size $`m`$ cancel. Finally $`H(J\mid I,\Pi)=\mathbb E\ln(|B_I|-1)`$. This proves the claim. The argument also holds with $`H(\Pi)`$ in place of $`\ln Z`$ for any distribution on the family.

On the exponents themselves put $`L_i=\mathbb E[|e_J-e_i|\mid I=i]`$. Given $`i`$, the signed integer displacement determines $`J`$. Its sign costs at most $`\ln 2`$ nats. Its positive magnitude has entropy at most $`\ln L_i+1`$ by comparison with the geometric distribution of mean $`L_i`$, including the point mass when $`L_i=1`$. Hence

```math
 \exp\!\left(\frac1m\sum_i\ln L_i\right)
   \ge \frac{e^{-\eta_g}}{2e} Z^{1/m}
              \exp\!\bigl(\mathbb E\ln(|B_I|-1)\bigr).
```

The same inequality holds for distances measured in the ranks of any ordering of the occupied sites. It bounds a geometric mean across sites, so a single long edge alone gives no such conclusion.

The coefficient of the information term is sharp already for cyclic lists. For prime $`s`$ take $`s^2`$ copies of the element 1 in $`C_s`$. Its conformal primitive parts have exactly $`s`$ sites. The family of all such partitions has $`Z=(s^2)!/((s!)^s s!)`$. The unconditional companion at a given site is uniform on the other $`s^2-1`$ sites and the conditional companion is uniform on $`s-1`$, so the information equals $`\ln(s+1)`$. Stirling's formula gives $`s^{-2}\ln Z=\ln s+O((\ln s)/s)`$. This example has repeated entries and uses the stated explicit width.

## The power-list constraint on these probabilities

For native signed powers $`v_i=\epsilon_i\alpha^{e_i}`$ define $`r_i=\mathbb E[1/(|B_i|-1)]`$, and put $`P=(p_{ij})`$ with zero diagonal. Then

```math
 M=P+\mathop{\mathrm{diag}}(r_i)
       =\mathbb E\sum_{B\in\Pi}\frac{\mathbf1_B\mathbf1_B^{\mathsf T}}{|B|-1},
 \qquad Mv=0 .
```

Indeed each part's signed sum vanishes. The real symmetric matrix $`M`$ is positive semidefinite and kills the vector of signed powers at every conjugate of $`\alpha`$. The matrix $`P`$ is symmetric and stochastic, and its spectrum is contained in $`[-1/(g-1),1]`$. The lower endpoint follows from positivity of $`M`$ and the upper endpoint from stochasticity. In a prime group the information estimate applies directly to the same sampling procedure. The native matrix identities apply when the counted partitions lift to an algebraic unit.

There is also a scalar constraint on the signed exponent differences. Write $`G_B(X)=\sum_{i\in B}\epsilon_iX^{e_i}`$, and $`\bar r=m^{-1}\sum_i r_i`$. Then

```math
 T(X)=\bar r+\mathbb E[\epsilon_I\epsilon_J X^{e_J-e_I}]
     =\frac1m\mathbb E\sum_{B\in\Pi}
                 \frac{G_B(X)G_B(X^{-1})}{|B|-1}.
```

The constant coefficient is exactly $`\bar r`$ because the exponents are distinct. On the unit circle $`T`$ is nonnegative. For the uniform law on the finite family it is a rational Laurent polynomial divisible by $`P_{\alpha}(X)P_{\alpha}(X^{-1})`$, where $`P_\alpha`$ is the minimal polynomial. This follows term by term from $`G_B(\alpha)=0`$. Thus at a reciprocal source the signed displacement law has a double zero at each conjugate, including the neutral conjugates.

For a family of witnesses in the finite cyclic formulation write $`n=\lfloor\log_2p\rfloor`$ and $`h=n^{-1}\ln K`$, where $`K`$ counts ordinary binary subset sums of the first $`n`$ powers. At $`Z\ge(1/(22h))^n`$ and $`g\to\infty`$ the estimate gives

```math
 I(\Pi;J\mid I)\ge \frac nm\ln\frac1{22h}-o(1).
```

In particular the geometric mean effective number of possible companions must exceed the geometric mean number inside one part by a factor of at least $`(1-o(1))(1/(22h))^{n/m}`$. This subtracts the uncertainty due purely to large part sizes. An upper bound on the information that excludes this rate for the actual power-list families remains open. [Primitive-partition lower bound and prime quantifiers](https://github.com/1337isnot1337/solved-conjectures/pull/1332)
