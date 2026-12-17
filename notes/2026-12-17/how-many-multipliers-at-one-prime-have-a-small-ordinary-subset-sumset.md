# How many multipliers at one prime have a small ordinary subset sumset?

Let $`p`$ be prime, $`n=\lceil\log_2p\rceil`$, and $`x\in\mathbb F_p^\times`$. For independent fair bits $`B_j`$ put $`Z_x=\sum_{j=0}^{n-1}B_jx^j`$, $`Y_n(x)=|\mathop{\mathrm{supp}}Z_x|`$ and $`a_n(x)=-\ln\max_z\Pr(Z_x=z)`$. Fix $`\lambda>0`$. For every sufficiently large prime, uniformly over sufficiently small $`s>0`$, put $`v=\ln(1/s)`$. Then

~~~math
 \ln\!\left(1+\#\{x:\mathop{\mathrm{ord}}_p(x)\ge\lambda n,
                         \ a_n(x)\le ns\}\right)
 \ll_\lambda \frac{ns^2}{\ln n}\sqrt{\frac{\ln v}{v}}.                \tag{1}
~~~

In particular (1) counts every eligible multiplier with $`Y_n(x)\le e^{ns}`$, since its largest endpoint probability is at least $`1/Y_n(x)`$.

For every sufficiently small fixed $`\kappa>0`$, take any set $`T\subseteq\mathbb F_p^\times`$ of cardinality at least $`\exp(\kappa n/\ln n)`$. At every sufficiently large prime depending on $`\kappa`$, all but a fraction at most $`\exp(-\kappa n/(2\ln n))`$ of $`T`$ satisfy

~~~math
 \frac{\ln Y_n(x)}n\ge\frac{a_n(x)}n>
 c\sqrt\kappa\left(\frac{\ln(1/\kappa)}{\ln\ln(1/\kappa)}\right)^{1/4} \tag{2}
~~~

with an absolute $`c>0`$. This applies with no order restriction on the members of $`T`$.

## Counting irreducibles with a varying measure cap

For $`D\ge1`$ and $`0<u\le1/2`$, let $`N(D,u)`$ count the monic irreducible integer polynomials $`P`$ of degree at most $`D`$ with $`P(0)\ne0`$, no root of unity, and $`\ln M(P)\le u`$. Here $`\ln M(P)=\sum_{P(z)=0}\ln^+|z|`$. Then, with an absolute implied constant,

~~~math
                 \ln(1+N(D,u))\ll\frac{Du\ln(e/u)}{\ln(2D)}.          \tag{3}
~~~

Fix a large degree $`d`$. Each candidate is squarefree. Use the [exterior-factor sampling estimate, (2)–(4)](../2026-12-11/counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md) with its analytic filter fixed at $`M=2`$, independently of $`u`$. Put $`T_0=\lfloor(\ln d)/16\rfloor`$, $`Q=d/T_0`$, and choose $`L`$ uniformly among the integers from $`T_0`$ to $`2T_0-1`$. A root $`z`$ is folded when $`d\ln|z|>L`$. At most $`Qu`$ roots can be folded for any such $`L`$, since their positive log moduli sum to at most $`u`$ even before selecting $`L`$.

Partition the folded roots according to $`d\ln|z|-L`$. The far group exceeds $`T_0`$. For $`0\le i<m=\lfloor\log_2 T_0\rfloor`$ use $`(2^{-i-1}T_0,2^{-i}T_0]`$, and use $`(0,2^{-m}T_0]`$ for the terminal group. A potentially folded root belongs to group $`i`$ for at most $`2^{-i}T_0+1`$ choices of $`L`$. Thus its population $`r_i`$ satisfies $`\mathbb E r_i\ll 2^{-i}Qu`$, and the far group has size at most $`Qu`$. The angular sample counts from the cited estimate are $`J_i\ll2^iQ`$ and $`J_{\rm far}\ll Q`$.

Set $`\epsilon_i=\epsilon_*/(i+1)^2`$, with a fixed $`\epsilon_*`$ as in that proof. For $`r`$ roots, accuracy $`\epsilon`$ and $`J`$ intervals, the logarithmic sampling cost is at most a constant times

~~~math
 y\ln(2+J/y)+y\ln(2+1/\epsilon),\qquad y=r/\epsilon,
~~~

interpreted as zero at $`r=0`$. The first term is increasing and concave in $`y`$. Jensen's inequality and the bound on $`\mathbb E r_i`$ give expected cost $`O(2^{-i}Qu(i+1)^2[\ln(e/u)+i])`$. For the far group the cost is $`O(Qu\ln(e/u))`$ with $`\epsilon=\epsilon_*`$. Summing shows that each polynomial admits a choice of $`L`$ with total cost $`O(Qu\ln(e/u))`$. The choice and group sizes cost another $`O((1+\ln T_0)\ln(d+1))`$, and the fixed-cap filter adds $`O(d^{11/16}\sqrt{\ln(2d)})`$.

Every nonempty large-degree class has $`u\gg(\ln\ln d/\ln d)^3`$, so its sampling term $`du\ln(e/u)/\ln(2d)`$ absorbs both overhead bounds. The finitely many smaller degrees contribute at bounded cost whenever nonempty, since the cap $`M<2`$ permits only finitely many such polynomials and their log measures are positive. Sum over degrees using the eventual increase of $`d/\ln(2d)`$. If any degree through $`D`$ contributes and $`D`$ is large, the same lower bound for $`u`$ with $`D`$ in place of $`d`$ holds by eventual monotonicity and the bounded-degree observation. Hence the cost $`\ln(D+1)`$ of summing is also absorbed. This proves (3). [Voutier's degree–height bound](https://arxiv.org/abs/1211.3110)

## Applying the census at a single prime

Write $`F(v)=v^{3/2}/\sqrt{\ln v}`$. Each multiplier in (1) is a reduction root of a nontorsion monic irreducible unit polynomial with $`\deg P\le C_\lambda ns/F(v)`$ and $`\ln M(P)\le C_\lambda s`$. The [prime-field largest-atom estimate, (2)](../2026-12-11/how-many-high-order-multipliers-have-a-small-binary-set-at-one-prime.md#the-degree-and-height-of-a-factor-at-a-slow-multiplier) gives these bounds at floor width $`n-1`$ for odd primes. The largest atom cannot increase on appending a bit, so at width $`n-1`$ the rate is at most $`ns/(n-1)\le2s`$. The order hypothesis persists, and replacing $`s`$ by $`2s`$ changes $`F(\ln(1/s))`$ by an absolute bounded factor.

Take $`D=\lfloor C_\lambda ns/F(v)\rfloor`$, with the constant large enough for every witness, and $`u=C_\lambda s\le1/2`$. An empty list contributes zero to (1). Otherwise the degree–height bound through $`D\le C_\lambda n`$ forces $`v=O_\lambda(\ln\ln n)`$. Thus $`\ln(2D)\asymp_\lambda\ln n`$ by the defining formula for $`D`$. Each listed polynomial supplies at most $`D`$ roots, and $`\ln(D+1)`$ is absorbed as in (3). That estimate gives

~~~math
 \ln(1+D N(D,u))\ll_\lambda
 \frac{ns^2 (1+v)}{F(v)\ln n}
 \ll_\lambda \frac{ns^2}{\ln n}\sqrt{\frac{\ln v}{v}},
~~~

which proves (1). To get (2) use $`\lambda=1`$ and take $`s`$ equal to its right-hand side. As $`\kappa\downarrow0`$, $`v\sim\frac12\ln(1/\kappa)`$. Choosing $`c`$ small bounds the right side of (1), including its implied constant, by $`\kappa n/(4\ln n)`$. There are at most $`\sum_{j<n}j<n^2`$ further elements of order below $`n`$. For large $`p`$ at fixed $`\kappa`$, the combined number of exceptions is at most $`\exp(\kappa n/(2\ln n))`$. Division by $`|T|`$ proves the claimed fraction. The estimate bounds the number of slow multipliers at a prime. Determining how often an individual slow multiplier can occur remains open.

## Counting primes as the order approaches the square root

Take $`\lambda=1`$, write $`Q=2^{n-1}`$ and let $`V=ns^2\sqrt{\ln v/v}/\ln n`$. For any real $`Y\ge n`$, the number of pairs $`(p,x)`$ with $`Q<p<2Q`$, $`n\le\mathop{\rm ord}_p(x)\le Y`$ and $`a_n(x)\le ns`$ is at most

~~~math
                       C e^{CV}(Y+sY^2)/n .                              \tag{4}
~~~

Indeed the list just constructed has sum of degrees at most $`\exp(CV)`$ and each member has log measure at most $`Cs`$. For every integer $`1\le k\le Y`$ and every listed $`P`$, the nonzero integer resultant with $`T^k-1`$ has log absolute value at most $`d_P\ln2+k\ln M(P)`$. Every pair counted in (4) occurs at its order $`k`$ and at some listed polynomial. Distinct common roots over the same prime supply separate factors of $`p`$ in the integer determinant, since the cokernel of multiplication by $`T^k-1`$ on $`\mathbb F_p[T]/(P)`$ maps onto one copy of $`\mathbb F_p`$ for each such root. Summing the log norm bounds and dividing by $`\ln Q`$ proves (4). [Resultant count with root multiplicity](../2026-12-15/ordinary-subset-sum-growth-through-orders-above-the-square-root.md#a-single-list-for-the-entire-interval-of-primes)

With an absolute $`K`$ sufficiently large, take $`Y=\sqrt Q\exp(-KV)`$. The relative proportion of primes in the dyad with any exception in this order range is $`O(e^{-V})`$, by (4) and the prime number theorem. If $`Y<n`$ or the polynomial list is empty, there are no such exceptions. For the linear term in (4) use $`e^{CV}Y/Q=Q^{-1/2}e^{-(K-C)V}`$, and for the quadratic term use $`e^{CV}sY^2/Q=s e^{-(2K-C)V}`$. Orders above this range remain relevant to the density question.
