# Reciprocal root multiplicities in one ordinary prime collision

Let $`n=\lceil\log_2 p\rceil`$ at a prime $`p`$. Let $`U,V`$ be independent fair binary words of length $`n`$ and regard $`F=U-V`$ as an integer polynomial in the site variable $`T`$. For $`F\ne0`$ write $`m_y`$ for the multiplicity of $`y\ne0`$ in its reduction over $`\overline{\mathbb F}_p`$, using zero if it is not a root. Fix an integer $`q\ge1`$, and for $`p\nmid q`$ set

~~~math
 K_{p,q}^{\rm inv}(F)=
   \sum_{y:\,m_y>0}
     \max_{\lambda^q=1}\min(m_y,m_{\lambda/y})^2 .
~~~

For every fixed $`\kappa>0`$ there is $`c_{\kappa,q}>0`$ such that at all sufficiently large primes

~~~math
 \Pr\{F\ne0,\ K_{p,q}^{\rm inv}(F)\ge\kappa n\}\le
                \exp(-c_{\kappa,q}n).                                \tag{1}
~~~

All degrees, orders and multiplicities of the roots are allowed. In particular at $`q=1`$, the sum of $`m_y^2`$ over the union of **all** norm-one subgroups of $`\mathbb F_{p^{2r}}^\times`$ over $`\mathbb F_{p^r}`$, $`r\ge1`$, is bounded by the same statistic. Indeed $`y^{p^r}=1/y`$ there and Frobenius preserves multiplicities. More generally this applies to all $`y`$ for which $`y^{1+p^r}`$ has order dividing $`q`$ for at least one $`r`$. The maximum in the definition allows different partners for different roots.

For any $`x\in\mathbb F_p^\times`$, let $`Y_n(x)`$ count the distinct sums of subsets of its first $`n`$ powers. If a fraction $`\eta`$ of the independent fair pairs conditioned on $`F(x)=0`$ satisfy the event in (1), then $`Y_n(x)\ge\eta\exp(c_{\kappa,q}n)`$. This follows from $`\Pr(F(x)=0)\ge1/Y_n(x)`$. Whether such a condition, or an alternative exponential lower bound, holds at every required multiplier remains open.

## An equation independent of the remaining bits

It suffices to handle each fixed $`\lambda\in\overline{\mathbb F}_p`$ of order $`a\mid q`$ separately, with threshold $`\kappa/q`$, by bounding the maximum by a sum. In this proof absorb this fixed threshold into $`\kappa`$. Lift $`\lambda`$ to a primitive complex $`a`$th root $`\zeta`$ by choosing a reduction of $`\mathbb Z[\zeta]`$ at $`p`$ taking $`\zeta`$ to $`\lambda`$. Set $`L=\lfloor n/2\rfloor`$. Extend both words by a fixed zero at site $`2L`$ if $`n`$ is even, so in either parity all sites lie in $`[0,2L]`$. Consider

~~~math
 H_0(T)=F(T)-\zeta^{-L}T^{2L}F(\zeta/T).
~~~

On the pairs of sites $`L-j,L+j`$, with $`1\le j<L`$ a multiple of $`a`$, expose only their bit differences, separately for $`U`$ and for $`V`$. Expose all other bits. The two coefficients of $`H_0`$ on such a pair are opposite signed differences of coefficients of $`F`$, since $`\zeta^j=1`$. This exposure therefore determines $`H_0`$. Each exposed difference of two $`U`$ bits equal to zero leaves one independent fair common bit. Outside the listed pairs every bit is fixed, including the central and boundary sites. If $`H_0=0`$, both coefficients of $`F`$ agree on every listed pair. This happens with probability at most $`(3/8)^{\lfloor(L-1)/a\rfloor}`$ since two independent difference digits agree with probability $`3/8`$.

For $`H_0\ne0`$ take the norm product of its Galois conjugates over $`\mathbb Q`$, remove its initial power of $`T`$ and divide by integer content, with positive leading sign. The resulting primitive integer polynomial $`H`$ has degree $`O_q(n)`$ and log Mahler measure $`O_q(\log(2n))`$. Indeed the coefficients of each conjugate of $`H_0`$ have magnitude at most two, and Jensen and Parseval bound its Mahler measure by $`2\sqrt{2L+1}`$. Both extreme nonzero coefficients of the norm product have absolute value at most $`2^{\varphi(a)}`$, so its leading coefficient, lowest nonzero coefficient and content are prime to all sufficiently large $`p`$. If $`H`$ is constant the same conclusions apply. For any nonzero $`y`$ the multiplicity of $`y`$ in $`\overline H`$ is at least $`\min(m_y,m_{\lambda/y})`$. Substitution $`T\mapsto\lambda/T`$ is unramified at $`y`$, and the chosen factor $`H_0`$ reduces to the difference of two polynomials vanishing to at least that order.

Let $`W`$ be $`F\ne0`$ trimmed to monic unit form, and let $`G=\gcd(W,H)`$ be monic over $`\mathbb Q`$. For a characteristic-zero polynomial $`G`$ write $`K(G)=\sum_\beta k_\beta^2`$ and $`v(G)=\#\{\beta:k_\beta>0\}`$, where $`k_\beta`$ are its complex root multiplicities. Then

~~~math
 \left(\sum_{y\ne0}\min(m_y,m_{\lambda/y})^2\right)^{1/2}
             \le \sqrt{K(G)}+O_q(\log(2n)).                           \tag{2}
~~~

To see this factor $`WH`$ into primitive irreducibles and record multiplicities $`u_i,h_i`$ in the two factors. At each residue root choose a factor attaining the largest $`u_i+h_i`$ among those reducing to zero there. The combined excess of the two residue multiplicities over $`u_i,h_i`$ has sum $`O_q(\log(2n))`$ over $`y`$. Indeed the squarefree layers of $`WH`$ have total degree $`O_q(n)`$, log Mahler measure $`O_q(\log(2n))`$ and leading coefficients prime to $`p`$. On each layer the loss of distinct residue roots is bounded by the $`p`$-adic valuation of its discriminant. Hadamard's discriminant bound and $`\log p\asymp n`$ give the asserted sum. This works for primitive layers of arbitrary leading coefficient prime to $`p`$, using the resultant with their derivative over $`\mathbb Z_{(p)}`$. Thus the smaller residue multiplicity is at most $`\min(u_i,h_i)`$ plus the excess. At most $`\deg P_i`$ roots are assigned to factor $`P_i`$. Combining these estimates in the Euclidean norm proves (2). [Squarefree layers and fixed divisors](paired-root-multiplicities-in-collisions-of-ordinary-prime-words.md) · [Discriminant estimate](which-roots-can-occur-in-a-typical-collision-of-ordinary-prime-words.md#bounding-the-effect-of-reduction-on-root-multiplicities)

Conditionally on the exposure there are only $`\exp(o_q(n))`$ possibilities for $`G`$, uniformly in $`H`$. To count them, for each fixed $`D`$ the primitive factors of degree at most $`D`$ and measure at most $`\mathrm e`$ have bounded coefficients and belong to a fixed finite set. There are $`O_q(\log n)`$ other distinct factors of measure above $`\mathrm e`$ and $`O_q(n/D)`$ of degree above $`D`$. Thus there are $`k=o_q(n)`$ distinct factors. For $`k>0`$ their exponents $`h_i`$ give $`\prod_i(1+h_i)\le(1+O_q(n)/k)^k=\exp(o_q(n))`$ possible monic divisors. Every possible $`G`$ is a monic integer unit polynomial because it divides $`W`$.

## Independent common bits near the center

It remains to estimate the conditional probability that $`G\mid F`$ for each such fixed $`G`$ with $`K(G)\ge\kappa n/2`$. This threshold follows from (2) for large $`n`$ on the event in (1) with one specified partner. Put $`J=\lfloor\min(\kappa,1)n/1024\rfloor`$. Among the pairs at distances $`j\le J`$ divisible by $`a`$, the number whose two $`U`$ bits agree is binomial with parameters $`\lfloor J/a\rfloor`$ and $`1/2`$. Outside an event of probability $`\exp(-c_{\kappa,q}n)`$ at least a quarter of these pairs leave a common $`U`$ bit. This condition depends only on the initial exposure, so it applies to the entire divisor list at once. Fix all remaining bits except these common $`U`$ bits. Their contributions are independent fair choices of the vectors

~~~math
      b_j=T^{L-j}+T^{L+j}\quad\bmod G.
~~~

Divisibility prescribes a single value of their sum.

If $`v(G)\ge\kappa n/4`$, at least $`v(G)/(2a)`$ distinct values $`\beta^a+\beta^{-a}`$ occur among the roots $`\beta`$ of $`G`$. For $`j=a\ell`$, $`b_j/\beta^L`$ evaluated at $`\beta`$ is a monic polynomial of degree $`\ell\ge1`$ in $`\beta^a+\beta^{-a}`$, by the recurrence for $`z^\ell+z^{-\ell}`$. The distinct degrees are at most $`J/a`$, below the number of evaluation points. This gives linear independence and costs a factor $`1/2`$ in the maximum atom for every free common bit.

Otherwise $`K(G)-v(G)\ge\kappa n/4`$. For a complex polynomial $`h`$ of degree at most $`t`$ with prescribed zeros $`\beta`$ of multiplicity $`k_\beta`$ in the closed unit disk, the repeated-zero bound gives

~~~math
 |h(0)|^2\le\lVert h\rVert_2^2
 \exp\!\left(-t^{-1}\sum_{|\beta|\le1}
    \lfloor k_\beta/2\rfloor(\lfloor k_\beta/2\rfloor+1)\right).
~~~

Use either $`G`$ or its monic reciprocal, choosing the orientation for which the sum is at least $`(K(G)-v(G))/8`$. This uses $`\lfloor k/2\rfloor(\lfloor k/2\rfloor+1)\ge(k^2-1)/4`$ at every root. [Repeated-zero inequality (2)](../../research/lehmer-mahler-measure/how-every-root-multiplicity-affects-the-entropy-of-a-binary-word.md#retaining-each-round-of-a-repeated-zero)

Order the free pairs by increasing $`j`$. In any real linear relation $`\sum_{i\le j}a_i b_i=0`$ modulo $`G`$ involving these free pairs, remove the common factor $`T^{L-j}`$. The resulting polynomial $`h`$ of degree at most $`2j`$ satisfies $`T^{2j}h(1/T)=h(T)`$, so it vanishes to the required orders for either orientation of $`G`$. Its constant term is $`a_j`$ and $`\lVert h\rVert_2^2=2\sum_i|a_i|^2`$. Consequently

~~~math
 |a_j|^2\le 2\exp\!\left(-\frac{K(G)-v(G)}{16j}\right)
                  \sum_{i\le j}|a_i|^2
              \le \tfrac12\sum_{i\le j}|a_i|^2 .                     \tag{3}
~~~

Here $`j\le J`$. This bound holds regardless of which preceding pairs left a free bit.

For clarity, (3) implies a fixed gain in collision entropy at every step. The squared length of the projection of the new coordinate unit vector onto the kernel of the column map $`a\mapsto\sum_i a_i b_i`$ is at most $`1/2`$. Projecting instead onto its row space gives squared length $`\ell\ge1/2`$. Normalize that projection by $`\ell`$ to have new coordinate 1. Its other squared coordinates sum to $`1/\ell-1\le1`$. Since it lies in the row space these coordinates are the values $`u(b_i)`$ of a real linear functional with $`u(b_j)=1`$. For the differences of two independent choices of the previous common bits let $`\nu`$ be their endpoint law. The tilted-atom bound gives $`\nu(b_j)/\nu(0)\le \exp(-1/(2\sum_{i<j}u(b_i)^2))\le e^{-1/2}`$, with zero ratio if the denominator vanishes. The collision probability after adding the new bit is $`(\nu(0)+\nu(b_j))/2`$. Iterating makes the collision probability exponentially small in the number of free pairs, and the maximum atom is bounded by its square root. [Tilted-atom inequality for sums of signed differences](../../research/lehmer-mahler-measure/when-a-modular-binary-collision-is-already-an-algebraic-collision.md#bounding-each-projected-atom-relative-to-the-zero-atom)

In both cases the cost for the required coset is $`\exp(-c'_{\kappa,q}n)`$ uniformly over the possible $`G`$. Summing over $`\exp(o_q(n))`$ divisors and adding the two exceptional exposure probabilities proves (1).
