# Which cyclotomic spectra can approximate the first power traces of a small unit

Let a nontorsion unit $`\alpha`$ have degree $`d`$, log Mahler measure $`H>0`$ and conjugates $`e^{u_i+\mathrm i\theta_i}`$. Assume distinct conjugates have nontorsion ratios. This holds for every Salem number. Let $`C`$ be any monic product of cyclotomic polynomials of degree $`n`$, allowing repeated factors and the empty product. Write $`c_m=\sum_{C(\zeta)=0}\zeta^m`$ with multiplicities. Each $`c_m`$ is real. Put $`1\le t\le 1/H`$ and assume $`t`$ is sufficiently large. For a Salem number write $`S_m=\sum_{|z_i|=1}z_i^m`$ for its compact conjugates. For every fixed $`A>0`$, uniformly over $`n\le Ad`$ and for $`J=\lceil C_A d/t^{1/3}\rceil`$,

```math
       \sum_{m=1}^J\frac{|S_m-c_m|^2}{m}\gg d t^{1/3},\qquad
       \sum_{m=1}^J\frac{|S_m-c_m|^2}{m^2}\gg_A t^{2/3}.                \tag{1}
```

There is no restriction on the conductors of the cyclotomic factors. At $`t=1/H`$ these estimates use just $`O_A(dH^{1/3})`$ frequencies. For fixed $`0<\beta<1/3`$, choosing $`J=\lceil d/t^\beta\rceil`$ gives

```math
       \sum_{m=1}^J\frac{|S_m-c_m|^2}{m}\gg_\beta d t^{1/3}\ln t
       \qquad\big(n\le c_\beta d\,t^{1/3-\beta}\ln t\big).              \tag{2}
```

The factor $`c_\beta>0`$ in the allowed degree can be taken sufficiently small. Thus a single genuine cyclotomic spectrum cannot account for the short-frequency mass at a small Salem number. In every signature (1) and (2) hold with $`|S_m-c_m|^2`$ replaced by $`\mathbb E_s|S_m(s)-c_m|^2`$, where $`S_m(s)=\sum_i e^{\mathrm im(\theta_i+s u_i)}`$ and $`s`$ has the standard Cauchy distribution. These assertions apply directly to complex algebraic units. No hypothesis on prime reductions or GRH is used.

## A finite Fourier inequality from the integral resultant

Put $`f(x)=\ln|1-e^{2\pi\mathrm ix}|`$ on the circle in turns. Its nonconstant Fourier coefficients are $`-1/(2|m|)`$. The Carneiro–Vaaler extremal trigonometric majorant $`U_J\ge f`$ of degree $`J`$ has mean $`a=\ln2/(J+1)`$ and real coefficients $`-1/(2m)\le\widehat U_J(m)\le0`$ for $`1\le m\le J`$. As $`U_J-f`$ is nonnegative with integral $`a`$, its Fourier coefficients have magnitude at most $`a`$. Therefore $`b_m=-2\widehat U_J(m)`$ lies in $`[0,1/m]`$, and $`b_m\ge1/m-2a\ge1/(2m)`$ for $`m\le J/3`$. [Carneiro and Vaaler, Theorem 1.5](https://arxiv.org/pdf/0809.4050#page=9)

For $`|w|\le1`$ the Poisson extension of the majorant gives

```math
          \ln|1-w|\le a-\sum_{m=1}^J b_m\,\mathop{\rm Re}(w^m).
```

Inside the disk the extension of $`f`$ is $`\ln|1-w|`$, as follows by its Fourier series. On the boundary use the original inequality, including its logarithmic singularity. Take $`w=e^{-|u_i|+\mathrm i\theta_i}\bar\zeta`$ and sum over both sets of roots. Since $`\ln|e^{u_i+\mathrm i\theta_i}-\zeta|=\max(u_i,0)+\ln|1-w|`$, and the resultant of the minimal polynomial and $`C`$ is a nonzero integer, this yields

```math
       \sum_{m=1}^J b_m\,\mathop{\rm Re}(R_m\overline{c_m})
                 \le nH+dn\,\frac{\ln2}{J+1},\qquad
       R_m=\sum_i e^{-m|u_i|+\mathrm im\theta_i}.                         \tag{3}
```

The standard Cauchy characteristic function is $`e^{-|v|}`$, so $`R_m=\mathbb E_s S_m(s)`$. Write $`T_m=\mathbb E_s|S_m(s)|^2`$. Expanding the squared distance with weights $`b_m`$ and applying (3) gives

```math
 \sum_{m=1}^J \frac{\mathbb E_s|S_m(s)-c_m|^2}{m}
 \ge \frac12\sum_{m\le J/3}\frac{T_m}{m}
             +\sum_{m=1}^J b_m |c_m|^2-2nH-2dn\frac{\ln2}{J+1}.         \tag{4}
```

At a Salem unit $`R_m=S_m+2e^{-mH}`$ and $`T_m-|R_m|^2=2(1-e^{-2mH})\le2`$. One may therefore replace the random vector on the left by $`R_m`$ at a cost at most $`2\sum_{m\le J}1/m`$. Replacing $`R_m`$ next by $`S_m`$ costs at most $`2(\sum_{m\le J}1/m)^{1/2}`$ in the square root of the left side, by the triangle inequality. Since $`J=O_A(d)`$ in (1) and $`J=O(d)`$ in (2), these losses are negligible relative to the respective lower bounds.

More generally if only $`e`$ conjugates lie off the unit circle, removing those terms from $`S_m(s)`$ changes the square root of the weighted residual by at most $`e(\sum_{m\le J}1/m)^{1/2}`$, uniformly in $`s`$ and the reference. Thus the deterministic compact-conjugate assertion (1) also holds whenever $`e^2\ln(2d)=o(dt^{1/3})`$. The corresponding assertion in (2) permits $`e^2\ln(2d)=o(dt^{1/3}\ln t)`$. These sufficient conditions impose no local occupancy assumption on the reference.

The compressed trace theorem gives $`\sum_{m\le j}T_m/m\gg d t^{1/3}`$ once $`j\ge C_0 d/t^{1/3}`$. In (1), choose $`C_A`$ large enough that $`\lfloor J/3\rfloor`$ exceeds this threshold and the term $`2dn\ln2/(J+1)`$ costs less than one quarter of the resulting lower bound. The remaining term $`2nH`$ is at most $`2Ad/t`$. Dividing by $`J`$ proves the second estimate. For (2) apply the same theorem at $`\lfloor J/3\rfloor`$ with any fixed $`\beta'`$ strictly between $`\beta`$ and $`1/3`$. This supplies $`\gg_\beta d t^{1/3}\ln t`$, and the indicated degree bound makes the errors smaller. The floors are harmless as $`t\le1/H\ll(\ln(2d))^3`$ by Dobrowolski. [Compressed frequencies, formula (7) and its consequences](a-lower-bound-for-the-abel-sum-at-each-scale-of-a-small-unit.md#how-many-initial-frequencies-suffice)

## The degree cost in the full Abel sum

At the longer scale $`L=dt`$ put $`\rho=e^{-2/L}`$ and define $`\|v\|_L^2=\sum_{m\ge1}\rho^m|v_m|^2/m`$. For a second cyclotomic product $`D`$ write $`c(D)`$ for its power-sum vector. In this norm one has

```math
 \mathbb E_s\|S(s)-c(C)+c(D)\|_L^2
 \ge \mathbb E_s\|S(s)\|_L^2+\|c(C)-c(D)\|_L^2
        -2n(H+d/L)-2d\ln\|D\|_\infty .                                 \tag{7}
```

Here $`\|D\|_\infty`$ is its maximum modulus on the unit circle. For the numerator use $`|1-\rho w|\ge\sqrt\rho|1-w|`$ and sum the log power series over all folded points and all roots of $`C`$, exactly as in (3). The cross term with the denominator enters with opposite sign and is bounded by summing $`\ln|D(\rho e^{-|u_i|+\mathrm i\theta_i})|`$, each term at most $`\ln\|D\|_\infty`$. The full Abel lower bound is $`\mathbb E_s\|S(s)\|_L^2\gg d t^{1/3}\ln t`$. Consequently a model that halves this squared mass requires either $`n\gg d t^{4/3}\ln t`$ or $`\ln\|D\|_\infty\gg t^{1/3}\ln t`$. For a denominator that is a product of $`v`$ complete cycles $`X^j-1`$, its logarithmic maximum is at most $`v\ln2`$, independent of the cycle lengths. For Salem numbers replacing the random signal by $`S_m`$ in the residual lower bound has negligible cost by the same variance and triangle bounds used for (4), with $`\sum_m\rho^m/m=O(\ln(2+dt))`$. The established angular discrepancy from arbitrary cyclotomic quotients is an $`L^1`$ bound for logarithmic potentials and permits quotients of unbounded degree and norm. [Earlier cyclotomic-quotient estimate](../../solved-conjectures/research/lehmer-mahler-measure/angular-discrepancy-from-all-cyclotomic-divisors-for-small-reciprocal-units.md)

## Comparing the counting functions and matching the angles

For a finite list $`X`$ of angles in turns let $`D_X(x)`$ be the mean-zero version of $`\#(X\cap[0,x))-|X|x`$. The second inequality of (1) and Parseval give, at $`t=1/H`$,

```math
                 \|D_{\rm compact}-D_C\|_2\gg_A H^{-1/3}.                \tag{5}
```

Indeed the squared norm equals $`(2\pi^2)^{-1}\sum_{m\ge1}|S_m-c_m|^2/m^2`$. The all-signature version is the root-mean-square over $`s`$ for $`D_{\{(\theta_i+s u_i)/(2\pi)\}}-D_C`$. This comparison subtracts the entire counting function of the reference, even if the reference itself has large discrepancy from the regular polygon.

For an angular matching assume $`n=d-2`$ in the Salem case. If at most $`B`$ reference angles occupy any arc of length $`1/n`$, and $`\sigma`$ is the RMS shortest angular displacement in any bijection, then

```math
            B\big(n\sigma+(n\sigma)^2\big)\gg H^{-2/3}.                 \tag{6}
```

To see this, let $`N(x)`$ count the shortest matching arcs containing $`x`$. The signed indicator sum of these oriented arcs is a primitive of the difference of the two atomic counting measures, up to sign. Centering it produces the required counting-function difference and decreases its squared norm. Among the $`N(x)`$ reference endpoints of arcs crossing $`x`$, at most $`2B(j+1)`$ have distance at most $`j/n`$ for $`j\ge1`$. Ordering these distances gives $`N(x)^2\ll B\sum_{i:\,x\in I_i}(1+n\|x-x_i\|)`$, with $`x_i`$ the corresponding reference endpoint. Integration along each shorter arc of length $`\ell_i`$ costs $`\ell_i+n\ell_i^2/2`$. Sum and apply Cauchy–Schwarz to obtain (6). The argument includes coincident reference angles. For the primitive $`q`$th roots one can take $`B\le1+q/\varphi(q)`$ by their spacing. Earlier separation at a primorial conductor takes advantage of its specific prime factors. [Primorial matching estimate](../../solved-conjectures/research/lehmer-mahler-measure/separation-from-primitive-roots-at-bounded-mahler-measure.md)

## Deterministic angular transport in other signatures

For a general unit compare the $`d`$ ordinary angles at $`s=0`$ to a reference of $`n=d`$ roots satisfying the same local occupancy bound $`B`$. For fixed $`B`$ and all sufficiently small $`H`$ the conclusion (6) holds with $`n=d`$ and an absolute implied constant. Put $`t=1/H`$, $`J=\lceil C_1 d/t^{1/3}\rceil`$ with a large absolute $`C_1`$ and $`\rho=e^{-1/J}`$. In the full Hilbert norm with weights $`\rho^m/m`$, integration of the usual logarithm series shows that

```math
 \langle R,c\rangle\le nH+dn/(2J).
```

The quantity on the left is real. Indeed $`|1-\rho w|\ge\sqrt\rho|1-w|`$ for $`|w|\le1`$, so the logarithmic sum at the contracted folded points costs at most $`dn/(2J)`$ beyond the nonzero integral resultant in (3).

For $`v>0`$ the derivative of $`\ln|C(e^{-v+\mathrm i\theta})|`$ equals $`-n/2+\tfrac12\sum_{C(\zeta)=0}P_{e^{-v}}(\theta-\arg\zeta)`$, where $`P_r(u)=(1-r^2)/|1-re^{\mathrm iu}|^2`$. For $`0<v\le1`$ the kernel is $`O(v/(v^2+\|u/(2\pi)\|^2))`$. There are at most $`O(B)`$ reference points in every annular interval of width $`1/d`$ on the circle, so the central interval and the remaining decreasing sum contribute at most $`O(B(1/v+d))`$. For $`v\ge1`$ the sum is $`O(d)`$. Integrating between $`1/J`$ and $`1/J+|u_i|`$ and using $`\sum_i|u_i|=2H`$ gives

```math
 \langle S(0),c\rangle\le nH+dn/(2J)+O(B(d+J)H).
```

The earlier lower bound on the first $`J`$ frequencies of the ordinary angular sums implies $`\|S(0)\|^2\gg d t^{1/3}`$, since $`\rho^m\ge e^{-1}`$ through $`J`$. Choose $`C_1`$ sufficiently large and then $`t`$ sufficiently large in terms of $`B`$. Expanding the difference gives $`\|S(0)-c\|^2\gg d t^{1/3}`$. As $`m\rho^m\le J`$ at every frequency, Parseval now proves the analogue of (5) for the actual unrotated angles. The matching argument gives (6). [Compressed mass of the unrotated conjugate angles](a-lower-bound-for-the-abel-sum-at-each-scale-of-a-small-unit.md#how-many-initial-frequencies-suffice)

The estimates give angular and degree obstructions for a cyclotomic explanation of the observed mass. A lower bound for $`H`$ independent of the degree, or coverage of the half-determinant at every required prime multiplier, remains open.
