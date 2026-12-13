# Prime strides for sources with bounded least power degree

Write $`S_m(z)`$ for the sums of subsets of the first $`m`$ powers, starting at $`1`$, and $`c_m(z)`$ for the probability that two independent fair words have the same sum. Let $`n=\lfloor\log_2 p\rfloor`$. Fix $`D`$ and $`\varepsilon>0`$. Consider reductions $`y\in\mathbb F_p^\times`$ of nontorsion algebraic units $`\beta`$ with

```math
 [\mathbb Q(\beta):\mathbb Q]\le n,\qquad H(\beta)=\ln M(\beta)\le\tfrac12\ln n,
 \qquad \min_{s\ge1}[\mathbb Q(\beta^s):\mathbb Q]\le D.                \tag{1}
```

Outside a density-zero set of primes, simultaneously at all such marks, at least $`\varepsilon/(1+\varepsilon)-o(1)`$ of the primes $`q\in[U,2U]`$, with $`U=(1+\varepsilon)\ln n`$, satisfy

```math
             c_m(y^q)\le 2^{-m}+\frac{(\ln p)^{O_{D,\varepsilon}(1)}}p
                   \qquad(1\le m\le n).                               \tag{2}
```

Here the fraction is relative to the number of primes in the indicated interval. Thus at natural width the number of distinct sums is at least $`p/(\ln p)^{O_{D,\varepsilon}(1)}`$. For $`m\le(1-\varepsilon')\log_2p`$ with fixed $`\varepsilon'>0`$, at least $`(1-o(1))2^m`$ sums are distinct. At $`U=(1-\varepsilon)\ln n`$, with $`0<\varepsilon<1`$, there are examples of least power degree ten at a positive proportion of primes for which **every** prime stride in the interval has at most $`p^{\log_2\tau+o(1)}`$ distinct sums, where $`\tau=1.17628\ldots`$ is Lehmer's Salem number. These results concern ordinary binary words at each powered multiplier.

## An exact formula for every stride

Take $`s`$ realizing the least power degree and put $`K=\mathbb Q(\beta^s)`$, $`F=K(\mu_\infty)`$ and $`l=[F(\beta):F]`$. The field $`F`$ contains all $`s`$-th roots of unity, so $`F(\beta)/F`$ is Galois. Its automorphisms multiply $`\beta`$ by exactly the group $`\mu_l`$. Hence $`\gamma=\beta^l\in F`$. Given $`k\ge1`$, put $`g=\gcd(k,l)`$, $`j=k/g`$ and $`b=l/g`$. The orbit of $`\beta^k`$ over $`F`$ has size $`b`$, and $`(\beta^k)^b=\gamma^j`$. It follows that its degree over $`\mathbb Q(\gamma^j)\subset F`$ is also $`b`$. Splitting the $`m`$ positions modulo $`b`$ therefore gives the exact identities

```math
 \begin{aligned}
 |S_m(\beta^k)|&=\prod_{i=0}^{b-1}|S_{m_i}(\gamma^j)|,\\
 c_m(\beta^k)&=\prod_{i=0}^{b-1}c_{m_i}(\gamma^j),\qquad
 m_i=\#\{0\le h\lt m:h\equiv i\pmod b\}.
 \end{aligned}
```

Empty tapes have one sum and collision probability one. The first $`b`$ powers form a basis over the smaller field, and separate input bits occur in the different coordinates. In particular the binary sums at $`\beta^k`$ are all distinct at every width exactly when the sums at $`\gamma^{k/\gcd(k,l)}`$ have that property.

Because $`[\mathbb Q^{\mathrm{ab}}(\gamma):\mathbb Q^{\mathrm{ab}}]\le D`$, the relative height lower bound of Amoroso and Zannier gives $`h(\gamma)\ge c_D>0`$ for the absolute logarithmic Weil height. For the infinite abelian field one can first take a finite cyclotomic subfield over which the minimum relative degree is attained; the bound is uniform in this subfield. Since $`\gamma`$ is a nontorsion unit, its largest conjugate modulus is at least $`\exp h(\gamma)`$. Whenever $`j\ge\ln 2/c_D`$ the highest differing bit dominates the lower bits at that conjugate. Thus the full native binary word at $`\beta^k`$ is injective for all widths. This depends on the reduced exponent $`k/\gcd(k,l)`$. The primes larger than this fixed constant that can fail all divide $`l\le[\mathbb Q(\beta):\mathbb Q]\le n`$. [Amoroso and Zannier, relative Dobrowolski bound](https://www.numdam.org/item/ASNSP_2000_4_29_3_711_0.pdf)

In a prime interval $`[U,2U]`$ at most $`\ln n/\ln U`$ of its primes divide $`l`$. The prime number theorem gives $`(1+o(1))U/\ln U`$ primes there. This proves the asserted fraction of native injective strides.

There is a separate elementary bound when one demands that $`\mathbb Q(\beta^q)=\mathbb Q(\beta)`$ itself. Let $`d=[\mathbb Q(\beta):\mathbb Q]`$. For $`q\in[U,2U]`$ prime, write $`e_q=[\mathbb Q(\beta):\mathbb Q(\beta^q)]`$. For $`e_q=q`$, the product $`A`$ of those distinct primes divides $`d`$. If $`1<e_q<q`$, taking the norm of $`\beta`$ down to $`\mathbb Q(\beta^q)`$ and using Bézout on $`e_q,q`$ gives an element of the smaller field with $`q`$-th power $`\beta^q`$. Its quotient with $`\beta`$ is a primitive $`q`$-th root of unity in $`\mathbb Q(\beta)`$. The compositum of those cyclotomic fields has degree $`B=\prod(q-1)`$ dividing $`d`$. For $`U>2`$, no prime in this interval divides another prime minus one: the least possible positive even multiple of the former exceeds the latter minus one. Thus $`AB\mid d`$ and

```math
   \sum_{\substack{U\le q\le2U\text{ prime}\\ e_q\gt1}}\ln q
          \le \ln d+O(1/\ln U).
```

This last assertion uses no restriction on the least power degree. [Norm argument for prime degree drops](../../solved-conjectures/research/lehmer-mahler-measure/one-stride-for-independent-binary-choices-in-a-prime-cycle.md#degree-preserving-primes)

## Transferring the simultaneously free strides to the prime

For each dyad $`[X,2X)`$, the number of algebraic numbers satisfying (1), including their conjugates for the possible widths, is $`n^{O_D(1)}`$. To see this, let $`E=\mathbb Q(\beta)`$, $`e=[E:K]`$ and $`\eta=N_{E/K}(\beta)`$. Then $`\eta^s=\beta^{es}`$, so $`\beta^e/\eta`$ is a root of unity in $`E`$. Its order $`t`$ is at most $`2n^2`$, since its degree is at most $`n`$ and $`\varphi(t)^2\ge t/2`$. Further $`h(\eta)=e h(\beta)`$, and $`\eta\in K`$ has degree at most $`D`$ and $`H(\eta)\le H(\beta)\le\frac12\ln n`$. The coefficient of order $`i`$ of its monic polynomial of degree $`d'`$ is bounded by $`\binom{d'}i\sqrt n`$. Hence there are $`n^{O_D(1)}`$ possible $`\eta`$. Enumerate $`e\le n`$, $`t\le2n^2`$, and all roots of $`T^{et}-\eta^t`$ to cover every $`\beta`$ in the assertion. The eligible subfamily retains the original degree and measure bounds.

Take any catalogue member and any of its injective prime strides in the stated interval. For a difference $`G`$ of two independent width-$`m`$ fair words, whenever $`G\ne0`$, the norm of $`G(\beta^q)`$ is a nonzero integer with logarithmic absolute value at most $`n\ln(2m)+qmH(\beta)`$. A nonidentical modular collision forces the prime to divide this integer at any reducing conjugate. Summing over $`m\le n`$, over the $`O(\ln n)`$ candidate strides, and over the catalogue above, the sum over dyadic primes of the resulting hit probabilities is $`(\ln X)^{O_{D,\varepsilon}(1)}`$. Markov's inequality permits a larger constant power of $`\ln X`$ in the numerator of (2) while losing at most $`O(X/(\ln X)^2)`$ primes. This works simultaneously for every indicated reduction and width.

## Recovering the radical index from collision probabilities

The same norm argument works at **every** $`k\le n^2`$, including $`1`$, after retaining only the differences $`G`$ for which $`G(\beta^k)\ne0`$. The logarithmic norm bound is now $`n\ln(2m)+kmH(\beta)`$, still polynomial in $`n`$. Thus, enlarging the fixed power of the logarithm, at all retained primes and every indicated width there is a common error bound $`R_p=(\ln p)^{O_D(1)}/p`$ with

```math
                  0\le c_m(y^k)-c_m(\beta^k)\le R_p
                         \qquad(1\le k\le n^2).
```

For every divisor $`k\mid l`$ one has $`|S_m(\beta^k)|\le|S_m(\beta)|`$ and $`c_m(\beta^k)\ge c_m(\beta)`$. In this case both lists factor into lanes at $`\gamma`$, with $`b=l/k`$ and $`l`$ lanes respectively. For each class modulo $`b`$, split its length into the $`k`$ lengths of the classes modulo $`l`$ lying above it. The support size at $`\gamma`$ is submultiplicative under consecutive blocks. The collision probability is supermultiplicative, since equality in every disjoint block forces equality in the combined word. Multiplying the resulting inequalities proves both assertions. Also, if $`r(z)`$ is the smallest degree of a nonzero signed relation at $`z`$, or infinity if none exists, the basis decomposition gives $`r(\beta^k)=b\,r(\gamma^j)`$: each congruence class of exponents has to vanish separately, and substituting $`T^b`$ into a shortest relation attains the bound.

Suppose that at some measured width $`m\le n`$ the marked source has $`c_m(y)>2(2^{-m}+R_p)`$. Take $`J=\max(2,\lceil\ln2/c_D\rceil)`$. For each prime $`q\le n`$, define $`\widehat v_q`$ to be the largest $`a\ge0`$ with $`q^a\le n^2`$ and $`c_m(y^{q^a})\ge c_m(y)/2`$. For $`v_q=v_q(l)`$, all $`a\le v_q`$ pass by the divisor inequality. Every $`a>v_q`$ with $`q^{a-v_q}\ge J`$ fails, by native injectivity at the reduced exponent and the transfer estimate. It follows that the finite-field integer $`\widehat l=\prod_{q\le n}q^{\widehat v_q}`$ satisfies

```math
        l\mid\widehat l,\qquad
        \widehat l/l\ \mid\ \prod_{q\lt J\text{ prime}}q^{\lceil\log_q J\rceil-1}.
```

Thus the observed counts recover exactly every prime-power factor of $`l`$ at primes at least $`J`$. The ambiguity in the remaining factor depends only on the least power degree bound $`D`$. The same observable works for every eligible choice of the lift of $`y`$.

With a varying least power degree one still obtains $`p^{1-o(1)}`$ support at the successful strides in this logarithmic interval whenever $`D=o(\ln n/(\ln\ln n)^4)`$. The relative bound with rational ground field gives $`J=O(D(\ln(2D))^4)`$, so $`J=o(U)`$ eventually. The coefficient enumeration above has logarithmic size $`O(D^2+D\ln n+\ln n)=o(n)`$, uniformly with the stated upper bound on $`D`$ over a dyad. The norm sums remain $`p^{o(1)}`$, and the same Markov argument makes the additive error $`p^{-1+o(1)}`$ outside a density-zero set. [Amoroso and Delsinne, Theorem 1.3](https://www.esi.ac.at/preprints/esi1848.pdf#page=4)

## A family that fails at every tested prime stride

Let $`n_0=\lfloor\log_2 X\rfloor`$, $`U_0=(1-\varepsilon)\ln n_0`$, and take $`a`$ to be the product of all primes in $`[U_0-1,2U_0+1]`$. Padding by one covers both possible dyadic widths, and the prime number theorem gives $`\ln a=(1+o(1))U_0`$, so $`a=n_0^{1-\varepsilon+o(1)}=o(n_0)`$. A positive fraction of the primes in the dyad split in the normal closure of $`\mathbb Q(\tau)`$. A split prime with a reducing root of order at most $`(2X)^{1/3}`$ divides the product of the nonzero norms of $`\tau^h-1`$ through this cutoff; the logarithm of the product is $`O(X^{2/3})`$. Discard them. By Brun–Titchmarsh the proportion of dyadic primes with $`\gcd(a,p-1)>1`$ is $`O(\sum_{q\mid a}(q-1)^{-1})=O(1/\ln U_0)`$. The remaining split primes still have positive proportion. [Brun–Titchmarsh inequality, Theorem 3.9](https://personal.science.psu.edu/rcv4/personal/Publications/MNTI/07.0_pp_76_107_Principles_and_first_examples_of_sieve_methods.pdf#page=15)

Choose a reducing root $`z`$ of $`\tau`$ there and take $`y^a=z`$. The order of $`y`$ is the same as that of $`z`$. The root $`y`$ lifts to some $`\beta^a=\tau`$ at the same place. Its degree is at most $`10a\le n`$ eventually and $`H(\beta)\le\ln\tau`$. Its least power degree is exactly ten. Indeed every positive power of $`\tau`$ has degree ten: if two conjugates have equal $`j`$-th powers, an automorphism sending one to $`\tau`$ sends the other to a different conjugate of modulus $`\tau`$, whereas only $`\tau`$ has that modulus. Thus every $`\mathbb Q(\beta^h)`$ contains the degree-ten field $`\mathbb Q(\tau^h)`$, and $`h=a`$ realizes equality. [Degree-ten Salem source](https://www.maths.ed.ac.uk/~chris/papers/Salem_survey290115.pdf)

For $`q=1`$ and for every prime $`q\in[U,2U]`$, put $`b=a/q`$. Then $`(y^q)^b=z`$. Splitting a length-$`n`$ word modulo $`b`$ bounds its support by a product of $`b`$ native counts at $`\tau`$ of lengths $`\lfloor n/b\rfloor`$ or $`\lceil n/b\rceil`$. The length-$`u`$ native count is at most $`C(2+u)^{10}\tau^u`$ by lattice counting in the conjugate coordinates of $`\mathbb Z[\tau]`$; just one embedding expands. Consequently

```math
   \ln|S_n(y^q)|\le n\ln\tau+O\big(b\ln(2+n/b)\big)=n\ln\tau+o(n)
```

uniformly for the entire list, including the source. This proves the claimed lower example. For any fixed $`\lambda>0`$ one can also determine the sharp fraction for $`U=\lambda\ln n`$. Set $`U_0=\lambda\ln n_0`$ and multiply primes from the padded interval in increasing order, stopping when the next factor would give $`a>n_0/(\ln n_0)^2`$ or all factors have been used. This includes at least a fraction $`\min(1,1/\lambda)-o(1)`$ of the primes in the actual interval: if the product stops early its logarithm is $`(1+o(1))\ln n_0`$, and each factor has logarithm $`(1+o(1))\ln U_0`$. Endpoint padding affects only $`O(1)`$ primes. The construction at $`\tau`$ applies simultaneously to all selected factors, since $`a=o(n_0)`$ and the reciprocal-prime sum has the same upper bound. Conversely the bound on $`\ln l`$ and the uniform prime transfer give (2) at a fraction at least $`\max(0,1-1/\lambda)-o(1)`$ at every mark satisfying (1). Thus these fractions are sharp already at $`D=10`$. Using the golden ratio in place of $`\tau`$ gives the same optimal fractions at least power degree exactly two, with the larger upper bound $`p^{\log_2((1+\sqrt5)/2)+o(1)}`$ on the unsuccessful strides. Its second conjugate has modulus less than one, giving the same degree and counting arguments. Least power degree one would require a rational nontorsion unit. At $`\lambda=1`$ the example leaves room for $`o(U/\ln U)`$ successful primes; below one it excludes every prime in the interval.

## What a fixed finite list can detect

There is a pointwise obstruction at every prime. For any $`y,n,k`$,

```math
      |S_n(y^k)|\le |S_{kn}(y)|\le |S_n(y)|^k,\qquad
      c_n(y^k)\ge c_{kn}(y)\ge c_n(y)^k.
```

Keeping only positions divisible by $`k`$ gives the first comparison in each pair, since adding independent digits cannot increase the collision probability. Splitting the long word into $`k`$ consecutive blocks gives the second comparisons. Consequently positive uniform growth somewhere on a fixed list immediately implies positive uniform growth at the original multiplier, with a loss of at most its largest stride in the exponent.

Let $`J`$ be any fixed finite list of positive strides containing $`1`$, and put $`s(\alpha)=\inf_{t\ge1}t^{-1}\ln|S_t(\alpha)|`$ for a fixed nontorsion algebraic unit $`\alpha`$. For every $`\nu>0`$, a positive proportion of primes in each sufficiently large dyad have a mark $`y`$ of order greater than $`p^{1/3}`$ such that

```math
         \max_{k\in J}\ln|S_n(y^k)|\le n(s(\alpha)+\nu).             \tag{3}
```

Take $`a`$ to be the least common multiple of $`J`$ and fix one root $`\beta^a=\alpha`$. Split primes in its normal closure provide a reducing $`y`$, and the preceding norm argument removes low-order images of $`\alpha`$. Choose a block size $`t`$ with $`\ln|S_t(\alpha)|/t<s(\alpha)+\nu/2`$. Submultiplicativity bounds the support at each length $`u`$ by $`\exp(u(s(\alpha)+\nu/2)+t\ln2)`$. Splitting modulo $`a/k`$ in each test proves (3) once $`n`$ is large. With the known correspondence between the infimum of the native rates and the prime threshold for a single stride, (3) shows that **every fixed list containing stride one has exactly the same worst support exponent as stride one**. The inclusion of stride one supplies the other inequality. [Single-stride threshold](when-one-square-increases-the-original-binary-support-past-a-fixed-power-of-the-prime.md#the-exact-support-exponent-measured-by-the-boundary)
