# The near-maximal count on a single multiplicative orbit interval

Fix $`0<\kappa<1`$. Let $`p`$ be prime, let $`y_1,\ldots,y_L`$ be distinct residues, $`L\ge2`$, and put

~~~math
 H(t)=\left|L^{-1}\sum_{j=1}^L e_p(t y_j)\right|^2,\qquad
 F(u)=p^{-1}\#\{t\in\mathbb F_p:H(t)\ge u\}.
~~~

Here $`e_p(v)=\exp(2\pi i v/p)`$. Let $`z,a\in\mathbb F_p^\times`$ and let $`I`$ be any interval of consecutive exponents of length between $`p^\kappa`$ and the order of $`z`$. Write $`F_I(u)`$ for the proportion of $`s\in I`$ with $`H(az^s)\ge u`$.

**Theorem.** Along $`L^4\ln(2L)=o(\ln p)`$ there is a constant $`c_\kappa>0`$ such that uniformly in all these choices,

~~~math
 \sup_{0\le u\le1}|F_I(u)-F(u)|\ll_\kappa
       \exp(-c_\kappa\ln p/L^3).
 \tag{1}
~~~

At $`u=(1-1/L)^2`$ the same bound, with a decreased $`c_\kappa`$, holds for $`|F_I(u)/F(u)-1|`$. This covers the sharp threshold including equality. The sampling multiplier $`z`$ is independent of the tested residues. One may use the first $`\lceil p^\kappa\rceil`$ powers of any primitive root simultaneously for all lists.

## A uniform estimate for the boundary

Let $`J=\lfloor (p-1)^{1/L}\rfloor`$. Divide the $`L`$-torus of turns into $`J^L<p`$ equal coordinate boxes. Two of the $`p`$ phase vectors $`(ty_j/p)_j`$ lie in the same box. Their difference supplies a nonzero scalar $`v`$ such that the centered integer representatives $`b_j`$ of $`v y_j`$ satisfy $`|b_j|\le p/J`$. They are distinct. Form the continuous function

~~~math
 f(\theta)=\left|L^{-1}\sum_j \exp(2\pi i b_j\theta)\right|^2.
~~~

The values on the grid $`\theta=t/p`$ reproduce the full distribution exactly. Moreover $`|f'|\le4\pi p/J`$, $`f(0)=1`$, and $`\int_0^1 f=1/L`$ by orthogonality. For any real $`u`$, $`\sup|f-u|\ge(1-1/L)/2\ge1/4`$.

The trigonometric polynomial $`f-u`$ has at most $`1+L(L-1)`$ distinct frequencies. The measurable Turán–Nazarov inequality on $`[0,1]`$ gives $`|\{\theta:|f(\theta)-u|\le w\}|\le C(4w)^{1/[L(L-1)]}`$ for $`0<4w<1`$. Indeed the global supremum is bounded by the supremum on a measurable set times $`(C/|E|)^{m-1}`$ for an $`m`$-term trigonometric polynomial. Cover each qualifying grid point by its adjacent interval of length $`1/p`$. For any $`h>0`$ with $`4(h+4\pi/J)<1`$ this yields

~~~math
 \Pr_t\{|H(t)-u|\le h\}
   \le C[4(h+4\pi/J)]^{1/[L(L-1)]}.
 \tag{2}
~~~

[Turán–Nazarov inequality, Theorem 2.1](https://arxiv.org/pdf/1206.1657#page=3) · [Nazarov's original theorem](https://www.mathnet.ru/eng/aa397)

## Transfer to the orbit with the same threshold

Bourgain's incomplete geometric-sum estimate gives a $`0<\delta<1`$ depending only on $`\kappa`$ such that each nonconstant additive character of $`az^s`$ has interval average at most $`p^{-\delta}`$ in absolute value. A starting exponent and a nonzero frequency are absorbed into $`a`$. Use the theorem at $`\kappa/2`$ and decrease $`\delta`$ to absorb constants. [Bourgain, Theorem 3.2](https://www.numdam.org/item/10.1016/j.crma.2004.06.013.pdf#page=5)

On the full phase torus let $`h_0(w)=|L^{-1}\sum_j\exp(2\pi i w_j)|^2`$. Its Lipschitz constant in coordinate sup distance is at most $`4\pi`$. Write $`D=\lfloor p^{\delta/(4L)}\rfloor`$. Smooth an indicator $`1_{h_0\ge v}`$ by convolution with the product of $`L`$ probability Fejér kernels of order $`D`$. Call the result $`P_v`$. The kernel in one coordinate assigns at most $`C/\sqrt D`$ mass outside distance $`D^{-1/2}`$, by the bound $`C/(D\|w\|^2)`$ there. Put $`d_0=4\pi/\sqrt D`$ and $`e_0=CL/\sqrt D`$. At each point

~~~math
 1_{h_0\ge v+d_0}-e_0\le P_v\le 1_{h_0\ge v-d_0}+e_0 .
~~~

The Fourier coefficients of $`P_v`$ have absolute sum at most $`(2D+1)^{L/2}`$ by Parseval and Cauchy–Schwarz, since $`0\le P_v\le1`$ and there are at most $`(2D+1)^L`$ frequencies. On the phase vectors at $`t=az^s`$ a Fourier mode with index $`m`$ is the additive character at $`\sum_jm_jy_j`$. A zero residue contributes equally to both averages. Thus replacing the global mean of $`P_v`$ by its interval mean costs at most $`p^{-\delta}(2D+1)^{L/2}\le p^{-\delta/2}`$ for sufficiently large $`p`$.

Using both $`P_{u-d_0}`$ and $`P_{u+d_0}`$ now sandwiches $`F_I(u)`$ between $`F(u+2d_0)-2e_0-p^{-\delta/2}`$ and $`F(u-2d_0)+2e_0+p^{-\delta/2}`$. Formula (2) controls the total boundary contribution with $`h=2d_0`$. Since $`J\ge p^{1/L}/3`$ and $`D\ge p^{\delta/(4L)}/2`$ eventually, that contribution is $`O(\exp(-c_\kappa\ln p/L^3))`$. The same bound absorbs $`e_0`$ and the discrepancy error. This proves (1).

For the relative estimate, partition the phase torus into $`K^L`$ boxes with $`K=\lceil 5\sqrt L\rceil`$. Two independent uniform phase vectors have probability at least $`K^{-L}`$ of falling in the same box. Their difference is a uniform phase vector, and on the box event the real part of its phase sum is at least $`L(1-2\pi^2/K^2)\ge L-1`$. Hence $`F((1-1/L)^2)\ge K^{-L}`$. Our width assumption ensures $`L\ln K=o(\ln p/L^3)`$, proving the claim.

## Every residue is a product of two near-maximal frequencies

Let $`A`$ be the actual near-maximal frequencies for the list, at $`u=(1-1/L)^2`$, and put $`F=|A|/p`$. For every $`v\ne0`$, every $`a\ne0`$ and every orbit interval in the theorem,

~~~math
 \frac{\#\{s\in I:az^s\in A,\ v/(az^s)\in A\}}{|I|}
     =F^2\left(1+O_\kappa(\exp(-c_\kappa\ln p/L^3))\right).
~~~

In particular $`v`$ has a product representation by two nonzero near-maximal frequencies with the first factor in any of these intervals. The formula counts ordered representations, since the first factors in one interval are distinct.

Indeed under two independent uniform test residues the joint probability is $`F^2`$. Under the prescribed trajectory the two test residues are $`az^s`$ and $`(v/a)z^{-s}`$. Each nontrivial two-dimensional additive character has interval mean at most $`p^{-\delta}`$ in absolute value for some $`\delta=\delta(\kappa)>0`$. Apply Bourgain's Theorem 3.2 to $`z,z^{-1}`$, omitting a coordinate with zero coefficient. Both orders are at least $`p^\kappa`$ and their quotient has order at least $`p^\kappa/2`$. Use $`\kappa/2`$ as the size exponent.

Repeat the smoothing proof in the product of two phase tori. Use the product functions $`P_{u\pm d_0}(w)P_{u\pm d_0}(w')`$, choosing $`D=\lfloor p^{\delta/(8L)}\rfloor`$. They lie in $`[0,1]`$, and their Fourier coefficient absolute sums are at most $`(2D+1)^L`$. The two pointwise sandwiches give joint indicator errors at most $`2e_0`$ since all factors lie in $`[0,1]`$. The comparison to the independent test measure costs at most $`p^{-\delta}(2D+1)^L`$. The probability of either boundary under independent testing is at most the sum of the two bounds (2). The resulting absolute error is $`O_\kappa(\exp(-c_\kappa\ln p/L^3))`$. Since $`F^2\ge K^{-2L}`$, it is also a relative error with a decreased constant. The same proof permits different lists in the two factors.

## Consequences for ordinary sums of successive powers

Let $`n=\lceil\log_2p\rceil`$, $`L=\lfloor\log_2 n\rfloor`$, $`y_j=x^{j-1}`$ and $`\mathrm{ord}_p(x)\ge n`$. Write $`Y_m(x)`$ for the number of distinct sums of subsets of the first $`m`$ powers. Evaluate all tails in this paragraph at $`(1-1/L)^2`$. The global Gaussian slice bound and (1) give, on **every** orbit interval as above,

~~~math
 -\ln F_I\ge(1-o(1))\ln Y_L(x)
           \ge(1-o(1))\frac{L}{n}\ln Y_n(x).
~~~

In particular the unconditional upper bound is

~~~math
 F_I\le\exp\left[-(9/4-o(1))L
                        (\ln\ln L/\ln L)^3\right].
~~~

For the constant, the proof of the slice bound lifts the full width-$`L`$ binary partition at any colliding prefix to a nontorsion unit of degree below $`L`$. Its log measure $`H`$ satisfies Louboutin's lower bound $`(9/4-o(1))(\ln\ln L/\ln L)^3`$, by eventual monotonicity and bounded-degree finiteness. The native log support per site is bounded below by an increasing function of $`H`$ asymptotic to $`H`$ at zero. A collision-free prefix has $`Y_L=2^L`$. These alternatives give the displayed bound uniformly. [Gaussian slice bound and exact lifting of the prefix](an-upper-bound-for-the-low-prime-cycle-spectrum-from-distinct-ordinary-subset-sums.md#uniform-relative-error-on-consecutive-powers) · [Degree-height constant, Smyth §4.2](https://webhomes.maths.ed.ac.uk/~chris/papers/Smyth240707.pdf#page=5)

For the positive-exponent problem one can prescribe $`z=x`$, $`a=1`$, $`I=[0,\lceil p^{1/3}\rceil)`$ on just the order interval $`\sqrt p<\mathrm{ord}_p(x)\le(p-1)/2`$ on a density-one set of primes. Bounding the proportion of starts with $`|\sum_{j<L}e_p(x^{s+j})|\ge L-1`$ by $`e^{-cL}`$ there for some $`c>0`$ suffices for the global problem. By (1) the global count satisfies the test there with every fixed smaller exponent, and the one-order-interval theorem then applies. The reverse implication also holds with every smaller exponent. In particular the supremal exponents agree. The remaining uniform exponential scarcity of those windows along that one trajectory is open. [Order interval and density-one reduction](../2026-12-14/one-order-interval-for-near-maximal-exponential-sums.md)
