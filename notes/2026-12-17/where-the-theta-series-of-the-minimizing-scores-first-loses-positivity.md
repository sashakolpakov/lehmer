# Where the theta series of the minimizing scores first loses positivity

Take $`n_j=2^{j+5}`$ for $`j\ge1`$. Let $`G_n`$ be the minimum of $`2^{\deg P}\|P^{[n]}\|_1`$ over minimal polynomials of nontorsion algebraic units. The powered polynomial retains root multiplicities and the norm sums absolute coefficients. Divide $`G_{n_j}`$ by the score of the degree-ten Lehmer polynomial at the same width to get $`r_j`$. Alternatively, for any $`\lambda>0`$ use $`r_j=\min(1,G_{n_j}e^{-\lambda n_j})`$. In both cases put $`r_0=1`$ and define

~~~math
 K(z,t)=1+2\sum_{j\ge1}r_j e^{-\pi j^2t}\cos(2\pi jz),\qquad t>0 .
~~~

When all ratios equal one, Jacobi inversion expresses $`K`$ as a sum of positive Gaussians. Suppose $`J`$ is the first index with $`r_J<1`$. After this loss either choice of ratios satisfies $`r_{J+s}\le4^{1-2^s}`$ for $`s\ge1`$. For the benchmark this follows from arithmetic persistence. For the threshold it follows from $`G_{2n}\le G_n^2/4`$ by root squaring and the degree lower bound two. [Score ratios and Jacobi inversion](../2026-12-15/jacobi-inversion-and-three-fourier-moments-for-the-first-graeffe-drop.md) · [Jacobi transformation](https://dlmf.nist.gov/20.7.E32)

Write $`T_J=\sup\{t>0:\min_z K(z,t)<0\}`$ and $`N(t)=\int_0^1\max(0,-K(z,t))\,dz`$. For $`J\ge2`$ a negative value exists. For a late first drop there are two scales,

~~~math
 T_J=\frac1{2J}+O\!\left(\frac{\ln J}{J^2}\right),\qquad
 N(t)=\frac{2}{\pi^2}e^{-\pi J^2t}\ln J+O(1).                         \tag{1}
~~~

The second error is absolute and uniform in all $`t>0`$. The sign first changes at height asymptotic to $`1/(2J)`$ as the height decreases. A fixed fraction strictly between zero and one of the limiting negative mass appears at height of order $`J^{-2}`$. Both estimates are uniform in the size of the first decrease.

## A positive-gap test allowing a growing negative part

Use the threshold ratios and put $`N_\lambda=\sup_{t>0}N(t)`$. For $`h=\inf_P\ln M(P)>0`$, all ratios are one and $`N_\lambda=0`$ for $`0<\lambda\le h`$. If $`h=0`$, the score limit $`\ln G_n/n\to0`$ gives a first drop $`J_\lambda`$ for every $`\lambda>0`$. The degree-height bound $`\ln G_{n_j}/n_j\gg(\ln j/j)^3`$ gives $`J_\lambda\gg\lambda^{-1/3}\ln(1/\lambda)`$ as $`\lambda\downarrow0`$. Indeed $`J_\lambda\to\infty`$ and the inequality at its first crossing gives $`J_\lambda\gg\lambda^{-1/3}\ln J_\lambda`$. Formula (1) therefore gives

~~~math
 N_\lambda\ge
 \frac{2}{3\pi^2}\ln(1/\lambda)+\frac{2}{\pi^2}\ln\ln(1/\lambda)-O(1).  \tag{2}
~~~

Even an upper bound $`N_\lambda\le(2/(3\pi^2))\ln(1/\lambda)+O(1)`$ along one sequence $`\lambda\downarrow0`$ would prove a positive gap. This allows negative values and an unbounded integral of their magnitudes. An independent upper bound for the minimizing scores at this scale remains open. [Degree-height input](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#quantitative-consequence-if-the-gap-vanishes)

## The integrated negative part

After a loss $`K(\cdot,t)`$ tends uniformly to a continuous function as $`t\downarrow0`$, by the summable ratio bound. For $`J\ge2`$ its mean and first cosine moment both equal one. If the function were nonnegative, its integral against $`1-\cos(2\pi z)`$ would be strictly positive, a contradiction. At positive heights $`K(\cdot,t+s)=K(\cdot,t)*\Theta(\cdot,s)`$, where $`\Theta`$ is the unweighted Jacobi series with integral one. Convolution with this strictly positive kernel preserves positivity and decreases $`N(t)`$. Thus the negative heights form precisely the interval $`(0,T_J)`$.

Put $`w(x)=e^{-\pi tx^2}`$ and let $`D_{J-1}`$ be the Dirichlet kernel with frequencies $`|j|\le J-1`$. Subtract $`w(J)D_{J-1}`$ from $`K`$. The terms with $`|j|\ge J`$ have bounded total absolute coefficient sum. For the remaining terms take $`a_j=w(j)-w(J)`$ for $`0\le j<J`$, and $`a_j=0`$ for $`j\ge J`$. The even trigonometric series with these coefficients has integral norm at most $`\sum_{j\ge0}(j+1)|a_j-2a_{j+1}+a_{j+2}|`$. Indeed two summations by parts expand it in Fejér kernels of integral norm one with these signed coefficients.

For $`t\le1`$, the terms with $`j\le J-2`$ cost at most $`2\int_0^\infty(1+x)|w''(x)|\,dx=O(1+\sqrt t)`$ by the integral second-difference formula. The endpoint costs $`J(w(J-1)-w(J))=O(1)`$ because $`x|w'(x)|`$ is uniformly bounded and $`J\ge2`$. For $`t\ge1`$ the Gaussian series and $`w(J)\ln J`$ are bounded. Hence $`\|K(\cdot,t)\|_1=w(J)\|D_{J-1}\|_1+O(1)`$ uniformly. The classical Lebesgue constant is $`(4/\pi^2)\ln J+O(1)`$. Since $`K`$ has integral one, $`N(t)=(\|K(\cdot,t)\|_1-1)/2`$, proving the second part of (1). [Dirichlet kernel and its Lebesgue constant](https://encyclopediaofmath.org/wiki/Lebesgue_constants)

## The height of the first negative value

Let $`t=c/J`$. Jacobi inversion gives $`\Theta(z,t)=t^{-1/2}\sum_{\ell\in\mathbb Z}\exp(-\pi(z-\ell)^2/t)`$, so its minimum is at least $`t^{-1/2}\exp(-\pi/(4t))`$. The missing Fourier tail has absolute value at most $`2e^{-\pi cJ}/(1-e^{-2\pi c})`$. At $`c=1/2`$, the positive lower bound exceeds this upper bound for every $`J\ge4`$. More precisely take $`c=1/2-A\ln J/J`$ for fixed $`0<A<1/(4\pi)`$. The ratio of the lower bound to the tail bound is at least a positive constant times $`J^{1/2-2\pi A+o(1)}`$. At these heights $`K`$ is positive for all sufficiently large $`J`$.

For the reverse direction choose fixed $`A>3/(4\pi)`$ and use $`c_0=1/2-A\ln J/J`$ and $`c_1=c_0+1/J`$. Write $`u_s=1-r_{J+s}`$. At $`z=1/2`$ the missing tail divided by $`2(-1)^Je^{-\pi cJ}`$ is

~~~math
 B_J(c)=\sum_{s\ge0}(-1)^s u_s e^{-\pi c(2s+s^2/J)} .
~~~

The possibly tiny $`u_0`$ drops out of the derivative, whereas $`u_1\ge3/4`$. Uniformly on $`[c_0,c_1]`$, the first derivative term from $`s=1`$ has lower limit at least $`(3\pi/2)e^{-\pi}`$. The sum of the absolute values of the remaining terms has upper limit at most $`2\pi\sum_{s\ge2}s e^{-\pi s}`$. These comparisons follow by domination by a polynomial times a fixed geometric sequence. The first constant exceeds the second, by summing the geometric derivative with $`e^{-\pi}<1/20`$. Thus $`B_J'(c)`$ is bounded below by a positive constant. At one of the two parameters $`|B_J(c)|\gg1/J`$.

At $`z=1/2-1/(2J)`$ the same normalized missing tail is $`-B_J(c)+O(J^{-2})`$, using $`|1-\cos(\pi s/J)|\le\pi^2s^2/(2J^2)`$ termwise. At one of the two points the missing tail is therefore positive and at least a constant times $`e^{-\pi cJ}/J`$. At either point the Poisson sum is at most $`O(\sqrt J)\exp(-\pi J(1/2-1/(2J))^2/c)`$ by summing outward from the nearest integers. Its ratio to the lower bound on the missing tail is $`O(J^{3/2-2\pi A+o(1)})=o(1)`$. Hence $`K`$ is negative at this height. This proves the first part of (1). In fact the normalized correction $`J^2(1/(2J)-T_J)/\ln J`$ lies asymptotically between $`1/(4\pi)-o(1)`$ and $`3/(4\pi)+o(1)`$.
