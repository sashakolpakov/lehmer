# Which roots can occur in a typical collision of ordinary prime words?

Let $`n=\lceil\log_2p\rceil`$ at a prime $`p`$. Draw two independent fair binary words $`U,V`$ of length $`n`$ and regard $`F=U-V`$ as a polynomial in its position variable $`T`$. For $`F\ne0`$ and a nonzero root $`y`$ of its reduction in the algebraic closure of $`\mathbb F_p`$, write $`m_y`$ for its multiplicity and $`r_y`$ for its multiplicative order. Set $`A=\lceil\ln n\rceil`$ and define

~~~math
 K_p(F)=\sum_{\substack{y:\ F(y)=0,\ y\ne0
           \\ m_y\ge 2A\ \text{or}\ \varphi(r_y)\ln n\lt\ln p}}m_y^2 .
~~~

**Theorem.** For every fixed $`\kappa>0`$ there is $`c_\kappa>0`$ such that at every sufficiently large prime

~~~math
            \Pr\{F\ne0,\ K_p(F)\ge\kappa n\}\le e^{-c_\kappa n}.       \tag{1}
~~~

All the roots in the sum may be chosen after observing the word pair. They can belong to different finite extensions. For any $`x\in\mathbb F_p^\times`$, let $`Y_n(x)`$ count the distinct ordinary subset sums of its first $`n`$ powers. If even an $`e^{-o(n)}`$ fraction of its colliding fair word pairs have the property in (1), then $`Y_n(x)\ge e^{(c_\kappa-o(1))n}`$. Indeed the probability of a collision is at least $`1/Y_n(x)`$ by Cauchy–Schwarz. If $`Y_n(x)=e^{o(n)}`$, the conditional probability in question is at most $`e^{-(c_\kappa-o(1))n}`$. The zero polynomial itself has probability $`2^{-n}`$ before conditioning.

On a sequence of slow multipliers, a typical collision must have $`o(n)`$ total squared multiplicity in the displayed ranges, in conditional probability. Its roots can still be simple and of large order. A proof of a positive uniform growth rate in this case is open.

## Bounding the effect of reduction on root multiplicities

Strip the initial power of $`T`$ and normalize the leading sign of a nonzero $`F`$. Write the resulting monic unit polynomial as $`W=\prod_i P_i^{a_i}`$ over the rationals. Its Mahler measure satisfies $`M(W)\le\|W\|_2\le\sqrt n`$ by Jensen and Parseval. A constant host has no roots. Put $`b_y=\max\{a_i:\overline P_i(y)=0\}`$, using zero when this set is empty. Then

~~~math
         E:=\sum_{y\ne0}(m_y-b_y)\le\frac{2n\ln n}{\ln p}.             \tag{2}
~~~

For each $`j`$ take the squarefree layer $`S_j=\prod_{a_i\ge j}P_i`$. The excess in (2) is the sum over all layers of their degrees minus their numbers of distinct residue roots in the algebraic closure. Each such loss is at most $`v_p(\mathrm{disc}(S_j))`$. The kernel dimension of multiplication by $`S'_j`$ modulo $`(p,S_j)`$ is at least the loss, and each lost rank costs a factor $`p`$ in the nonzero integer determinant. At degree $`s_j`$, Hadamard on the Vandermonde matrix gives $`|\mathrm{disc}(S_j)|\le s_j^{s_j} M(S_j)^{2s_j-2}`$. Now $`\sum s_j=\deg W\lt n`$ and $`M(S_j)\le\sqrt n`$. This proves (2) simultaneously over all roots. [Squarefree layers and their discriminants](../../research/lehmer-mahler-measure/how-many-derivatives-distinguish-all-binary-power-words.md#accounting-for-multiplicity-at-every-prime)

Write $`a(r)`$ for the exponent of the cyclotomic factor $`\Phi_r`$ in $`W`$. A residue root of order $`r`$ has multiplicity at least $`a(r)`$, since $`p\nmid r`$. If it has larger multiplicity, the Hasse derivative $`W^{[a(r)]}`$ vanishes at that root modulo $`p`$. Over the complex numbers this derivative is nonzero at every primitive $`r`$th root. Its norm at a primitive $`\zeta_r`$ is a nonzero integer with

~~~math
 \ln\left|N_{\mathbb Q(\zeta_r)/\mathbb Q}
                     W^{[a(r)]}(\zeta_r)\right|
          \le (a(r)+1)\varphi(r)\ln n.                                 \tag{3}
~~~

Indeed the sum of absolute derivative coefficients is at most $`\binom{n}{a(r)+1}\le n^{a(r)+1}`$. Each distinct overshooting root costs a factor $`p`$ in (3), by the kernel dimension of multiplication by this derivative modulo $`(p,\Phi_r)`$. This counts roots in the algebraic closure with their full residue-field degrees. For $`\varphi(r)\ln n\lt\ln p`$, no overshoot can occur if $`a(r)=0`$. For the other orders in this range, summing (3) gives at most $`2n\ln n/\ln p`$ overshooting roots in total, since $`\sum_r a(r)\varphi(r)\lt n`$.

## Counting common factors without prescribing their roots

Take $`C=\prod_r\Phi_r^{a(r)}`$, $`B=\prod_i P_i^{\lfloor a_i/A\rfloor}`$, and $`G=\mathrm{lcm}(C,B^A)`$ over the integers, with monic normalization. Each divides $`W`$. Write $`K(G)`$ for the sum of the squared complex root multiplicities of $`G`$.

At a high-multiplicity root $`m_y\ge2A`$ put $`b'_y=A\lfloor b_y/A\rfloor`$. If $`b_y\ge A`$ then $`b_y\le 2b'_y`$. Otherwise $`m_y\le2(m_y-b_y)`$. Consequently the Euclidean norm of the high multiplicity vector is at most $`2\sqrt{K(G)}+2E`$. Indeed, assign each $`b'_y>0`$ to a factor $`P_i`$ attaining $`b_y`$. At most $`\deg P_i`$ distinct residue roots can be assigned to it, and each of its complex roots occurs at least $`b'_y`$ times in $`G`$.

Among roots in the order range with $`m_y\lt2A`$, those of multiplicity exactly $`a(r_y)`$ contribute at most $`K(C)\le K(G)`$, since there are $`\varphi(r)`$ primitive roots of each order. Each overshooting root costs at most $`4A^2`$ in the squared sum. By (2) and (3), at the original width this gives

~~~math
                   K_p(F)\le9K(G)+O((\ln n)^3).                       \tag{4}
~~~

The list of possible $`G`$ has size $`\exp(o(n))`$ before any bits are drawn. Both $`C`$ and $`B`$ have degree at most $`n`$, and $`M(C)=1`$, $`M(B)^A\le M(W)\le\sqrt n`$. The bounded-Mahler-measure count gives $`\exp(O(n/\ln n))`$ possible monic integer polynomials of degree at most $`n`$ and measure at most $`e`$, including repeated factors. This bound applies to both entries of the pair. [Bounded-measure counting theorem](../2026-12-11/a-subexponential-count-of-bounded-mahler-polynomials-and-slow-prime-field-multipliers.md)

If $`K_p(F)\ge\kappa n`$ and $`n`$ is sufficiently large in terms of $`\kappa`$, then $`K(G)\ge\kappa n/10`$. For each fixed such $`G`$, the probability that $`G\mid U-V`$ over the integers is the collision probability of the two words in $`\mathbb Z[T]/G`$. Its negative logarithm is at least $`cK(G)\ln(1+n/K(G))`$ for an absolute $`c>0`$. The function $`u\ln(1+n/u)`$ increases for $`u>0`$. Summing this probability over the entire list proves (1). One may take $`c_\kappa=c'\kappa\ln(1+1/\kappa)`$ for a sufficiently small absolute $`c'>0`$, with the starting width depending on $`\kappa`$. [Collision entropy with multiplicities, inequality (1)](../../research/lehmer-mahler-measure/how-every-root-multiplicity-affects-the-entropy-of-a-binary-word.md)

## Every repeated root, including double zeros of large order

Remove the order restriction and put $`J_p(F)=\sum_{y\ne0}m_y(m_y-1)`$. For each fixed $`\kappa>0`$ there is $`b_\kappa>0`$ such that, at every sufficiently large prime,

~~~math
 \Pr\{F\ne0,\ J_p(F)\ge\kappa n\}
       \le \exp\!\left(-b_\kappa\,\frac{n}{(\ln n)^{1/3}}\right).       \tag{5}
~~~

There is an exponential bound $`e^{-b'_\kappa n}`$ for the same event if $`F\bmod2`$ has no divisor $`H^2`$ with $`\deg H\ge\lambda_\kappa n/\lceil(\ln n)^{1/3}\rceil`$, for a suitable $`\lambda_\kappa>0`$. The reduction modulo two uses the integer coefficients of the particular bit difference. Thus even if repeated roots vary over all orders from collision to collision, a fixed positive fraction with $`J_p(F)\ge\kappa n`$ forces $`Y_n(x)\ge\exp(b_\kappa n/(\ln n)^{1/3}-O(1))`$. The additional square-divisor test on those pairs gives an exponential lower bound.

For the proof, $`s\mapsto\sqrt{s(s-1)}`$, assigned zero at zero, is $`\sqrt2`$-Lipschitz on the nonnegative integers. This follows from concavity for $`s\ge1`$ and the difference at one. Equation (2) and the same assignment of $`b_y`$ to native factors give

~~~math
 \sqrt{J_p(F)}
       \le \sqrt{\sum_i(\deg P_i)a_i(a_i-1)}+\sqrt2 E .
~~~

Hence $`J_p(F)\ge\kappa n`$ implies that the native sum is at least $`\kappa n/2`$ eventually. Set $`t=\lceil(\ln n)^{1/3}\rceil`$ and $`s_2=\sum_i(\deg P_i)\lfloor a_i/2\rfloor`$. If $`s_2\ge\lambda n/t`$, the raw polynomial $`F\bmod2`$ has a monic square divisor whose square root has degree at least $`\lambda n/t`$. This raw reduction has independent uniform binary coefficients, since each is the XOR of the two sampled bits. For a fixed monic polynomial of degree $`j`$ with $`2j\le n`$, divisibility by its square has probability $`2^{-2j}`$. There are $`2^j`$ such candidates, so the probability of this branch for nonzero $`F`$ is at most $`2^{1-\lceil\lambda n/t\rceil}`$.

Otherwise the contribution of $`a_i\lt t`$ to the native sum is at most $`2t s_2\lt2\lambda n`$. Choose $`\lambda\le\kappa/8`$. For $`B_t=\prod_i P_i^{\lfloor a_i/t\rfloor}`$, the factor $`B_t^t`$ has $`K(B_t^t)\ge\kappa n/16`$. Its possible bases have degree at most $`3s_2/t\le3\lambda n/t^2`$ and log Mahler measure at most $`(\ln n)/(2t)`$. At any large degree $`s`$, the uniform Dubickas–Konyagin count bounds the logarithm of the number with measure at most $`R`$ by $`2s\ln R+4\sqrt s`$. To cover degrees up to $`s`$, pad with powers of $`T-1`$ and record the original degree. Taking $`s=\lceil3\lambda n/t^2\rceil`$ gives at most $`\exp(3\lambda n+o(n))`$ candidates. Each $`B_t^t`$ of the indicated mass divides the random difference with probability at most $`e^{-c'_\kappa n}`$ by the native entropy bound. Choose $`3\lambda<c'_\kappa/2`$. This gives the exponential bound on the second branch and proves (5). [Dubickas and Konyagin, equation (5)](https://matwbn.icm.edu.pl/ksiazki/aa/aa86/aa8643.pdf#page=4)

The same count strengthens (1) at fixed $`\kappa`$. Its high-multiplicity threshold $`2\lceil\ln n\rceil`$ may be replaced by $`2\lceil L_\kappa\sqrt{\ln n}\rceil`$ for a sufficiently large constant $`L_\kappa`$. Use $`A=\lceil L_\kappa\sqrt{\ln n}\rceil`$ in (4), which still has error $`O_\kappa((\ln n)^3)`$. Now $`\deg B\le n/A`$ and the uniform count gives $`\ln\#\{B\}\le n\ln n/A^2+o(n)`$. The list of cyclotomic parts is still subexponential. Taking $`L_\kappa`$ large absorbs the cost into the native entropy exponent.

## Extending the order range on density-one primes

For every fixed $`0<\theta<1/2`$, one may include **every** root of order at most $`p^\theta`$ in the sum in (1) on a set of primes of relative density one, at a cost of at most $`p^{-1+2\theta+o(1)}`$ in the probability bound. This rate accounts for multiplicities and for all those orders together. The random experiment still uses the original word positions.

Work in a dyad $`X=2^{n-1}\lt p\lt2X`$, with $`R=(2X)^\theta`$. For each fixed nonzero signed difference, a prime with an overshooting root at any $`r\le R`$ divides the nonzero norm in (3) for that order. Omitting orders divisible by the characteristic is harmless. Summing log norms over all orders through $`R`$ costs at most $`O((R^2+n)\ln n)`$, since $`\sum_{r\le R}\varphi(r)\le R^2`$ and $`\sum_r a(r)\varphi(r)\lt n`$. This bounds the number of exceptional primes for that difference by $`O((R^2+n)\ln n/\ln X)`$. Averaging over the fair word differences and the primes of the dyad gives mean overshoot probability $`X^{-1+2\theta+o(1)}`$ by the prime number theorem. Markov's inequality with multiplier $`\exp(\sqrt{\ln X})`$ gives the same exponent at relative density one. Without an overshoot, every additional squared multiplicity is counted by $`K(C)`$ and the bound (4) still applies, charging each honest cyclotomic root just once. This proves the assertion.
