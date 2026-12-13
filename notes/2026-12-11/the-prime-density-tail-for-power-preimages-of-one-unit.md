# The prime-density tail for power preimages of one unit

Fix a nontorsion algebraic unit with monic irreducible polynomial $`P`$ of degree $`D`$. For a prime $`p`$ and a positive integer $`T_p`$, let $`U_p`$ count the pairs $`(a,y)`$ with $`1\le a\le T_p`$, $`y\in\mathbb F_p^\times`$ and $`P(y^a)=0\bmod p`$. Each distinct power preimage is therefore counted at least once. Take $`T_p=\lfloor c\ln p\rfloor`$ for any fixed $`c>0`$. As $`R\to\infty`$, the upper relative density of primes with $`U_p\ge R T_p`$ is at most

```math
      \exp\!\left[-\left(\frac{2}{\ln2}-o_P(1)\right)
                                   (\ln R)\ln\ln R\right].               \tag{1}
```

The same estimate holds for upper dyadic relative density, and more generally whenever $`1\le T_p\le (\ln p)^{1+o(1)}`$. The prime-density limit is taken with the source and $`R`$ fixed. A fixed finite list of sources has the same leading upper exponent for its total count, since one source then contributes at least the total divided by the list size.

## Truncating divisors of the subgroup index

For each scalar root $`x`$ of $`P`$ modulo $`p`$, let $`I_x=(p-1)/\mathrm{ord}_p(x)`$. Put $`S_p(t)=\#\{x:t\mid I_x\}`$. In a cyclic group the number of solutions of $`y^a=x`$ equals $`g=\gcd(a,p-1)`$ if $`g\mid I_x`$ and zero otherwise. Since $`g=\sum_{t\mid g}\varphi(t)`$, summing over exponents gives

```math
 \frac{U_p}{T_p}\le
   \sum_{x}\sum_{\substack{t\le T_p\\t\mid I_x}}\frac{\varphi(t)}t
       \le \sum_x\#\{t\le T_p:t\mid I_x\}.                              \tag{2}
```

Write $`\mathbb E_X`$ for the uniform mean over primes $`X<p\le2X`$ and take $`Y=c_P\ln X/\ln\ln X`$ with a sufficiently small constant. The cyclotomic splitting bound gives

```math
              \mathbb E_X S_p(t)\ll_P\frac1{t\varphi(t)}
                        \qquad(1\le t\le Y).                            \tag{3}
```

Indeed each root counted by $`S_p(t)`$ supplies $`t`$ roots of $`P(X^t)`$ and $`p\equiv1\pmod t`$. Its degree-one primes in the root fields of $`P(X^t)`$ split on adjoining the $`t`$th roots of unity. There are boundedly many such fields, the relative cyclotomic degrees are $`\gg_P\varphi(t)`$, and the effective prime-ideal upper bound is uniform through $`Y`$. Formula (3) also applies to any fixed positive integer $`t`$ once $`X`$ is large enough. [Uniform splitting estimate, with both parameters equal to the divisor](../../solved-conjectures/research/lehmer-mahler-measure/how-many-exceptional-multipliers-come-from-power-preimages.md#the-prime-mean-through-every-fixed-power-of-the-logarithm)

Fix $`K\ge2`$. The probability that some prime $`q\in(K,Y]`$ divides $`I_x`$ for any root $`x`$ is $`O_P(1/K)`$ by (3) and the union bound. For $`Y<q\le\max_{X<p\le2X}T_p`$ it suffices that $`p\equiv1\pmod q`$. Brun–Titchmarsh bounds the dyadic probability by $`O(1/(q-1))`$, uniformly over this polylogarithmic range. Mertens' theorem for the reciprocal primes shows that the sum on the indicated interval is $`o(1)`$, since the logarithms of both endpoints have ratio at most $`1+o(1)`$ when the interval is nonempty. [Reciprocal-prime estimate at this window](../../solved-conjectures/research/lehmer-mahler-measure/the-exact-prime-mean-of-binary-power-preimages.md#removing-the-large-divisors-of-the-exponent)

For each fixed positive integer $`L`$, the upper dyadic density that some $`q\le K`$ prime has $`q^{L+1}\mid I_x`$ for any root is at most $`C_P\sum_{q\le K}1/(q^{L+1}\varphi(q^{L+1}))`$ by (3). This tends to zero as $`L\to\infty`$ with $`K`$ fixed. Set $`M=\prod_{q\le K}q^L`$ over primes. Outside these two exceptional events all the divisors counted in (2) divide $`\gcd(I_x,M)`$. Thus it remains to bound the moments of the ordinary divisor count $`\tau(\gcd(I_x,M))`$, uniformly in both truncations.

## Moments over prime divisors and prime powers

For any real $`r\ge1`$ write $`g_r=\tau^r*\mu`$, where the power is pointwise and the star is Dirichlet convolution. This is multiplicative and nonnegative, with $`g_r(q^j)=(j+1)^r-j^r`$. At each fixed $`M`$, equation (3) and the divisor identity give

```math
 \limsup_{X\to\infty}\mathbb E_X\sum_{x}\tau(\gcd(I_x,M))^r
       \le C_P\sum_{t\mid M}\frac{g_r(t)}{t\varphi(t)}
       \le C_P\prod_q\left(1+\frac{q}{q-1}
                    \sum_{j\ge1}\frac{(j+1)^r-j^r}{q^{2j}}\right).      \tag{4}
```

An elementary bound for the logarithm of the product is $`O(r\ln(2r)2^{r/2})`$ with an absolute constant. For $`q>2^{r/2+1}`$ use $`(j+1)^r\le2^{rj}`$ to bound each logarithm by $`O(2^r/q^2)`$. The sum over these primes is $`O(2^{r/2})`$ even when extended to all integers of that size. For each smaller prime the local factor is at most $`1+2\sum_{j\ge1}(j+1)^r4^{-j}\le(Cr)^r`$. For the last inequality maximize $`(j+1)^r2^{-j}`$ and sum the remaining geometric series. There are at most $`2^{r/2+1}`$ such primes.

At most $`D`$ roots occur at a prime. Outside the discarded events, (2) implies some root has $`\tau(\gcd(I_x,M))\ge R/D`$ if $`U_p\ge RT_p`$. Apply Markov's inequality to the sum in (4). First take the dyadic upper limit in $`X`$, then let $`L\to\infty`$ and finally $`K\to\infty`$. The upper dyadic density is at most

```math
            C_P(D/R)^r\exp\!\left(Cr\ln(2r)2^{r/2}\right).
```

For sufficiently large $`R`$ take $`r=\lfloor(2/\ln2)(\ln\ln R-3\ln\ln\ln R)\rfloor`$. The positive term in the exponent is then $`o(\ln R)`$. The term $`-r\ln(R/D)`$ proves (1). A bound on upper dyadic relative density gives the same bound on upper relative density by summing dyads and discarding a terminal interval of arbitrarily small relative prime mass.

## The moment constant and the second term of the density bound

Denote the Euler product on the right of (4), without $`C_P`$, by $`\mathcal E_r`$. The prime number theorem gives the sharp leading constant for this product:

```math
       \ln\mathcal E_r=(\pi+o(1))\frac{X_r}{\ln X_r},\qquad
                          X_r=2^{r/2},\quad r\to\infty .                \tag{5}
```

Indeed the primes $`q\le X_r^{0.95}`$ contribute $`O(r\ln(2r)X_r^{0.95})=o(X_r/\ln X_r)`$, by the local bound above. On the other primes, the contribution of all terms with $`j\ge2`$ to the sum of logarithms is $`O(3^r X_r^{-2.85})=o(X_r/\ln X_r)`$. The ratio of successive majorants $`(j+1)^r/q^{2j}`$ for $`j\ge2`$ is at most $`(4/3)^r/q^2=o(1)`$, and $`\sum_{q>X_r^{0.95}}q^{-4}=O(X_r^{-2.85})`$. Replacing the first term $`(2^r-1)/(q(q-1))`$ by $`X_r^2/q^2`$ costs $`O(X_r^{0.1}+1)`$ after summation. Adding the smaller primes back into this comparison series costs $`O(rX_r^{0.95})`$. Consequently $`\ln\mathcal E_r`$ equals $`\sum_q\ln(1+X_r^2/q^2)+o(X_r/\ln X_r)`$.

Write $`\pi(t)`$ for the number of primes up to $`t`$. Partial summation makes the last prime sum equal to

```math
               \int_0^\infty\frac{2\pi(X_r u)}{u(1+u^2)}\,du .
```

The part with $`u<X_r^{-1/2}`$ is $`O(\sqrt{X_r})`$ by $`\pi(t)\le t`$. Above that cutoff the prime number theorem gives pointwise limiting integrand $`2/(1+u^2)`$ after division by $`X_r/\ln X_r`$, and a constant multiple of the same function dominates it. Its integral is $`\pi`$, proving (5).

Define the moments with the empirical variable capped before taking the prime limit,

```math
 m_r=\lim_{B\to\infty}\limsup_{X\to\infty}
           \mathbb E_X\min(U_p/T_p,B)^r .
```

For every $`r\ge1`$, one has $`m_r\le C_P D^{r-1}\mathcal E_r`$. On the retained event in the truncation argument, apply $`(\sum_x a_x)^r\le D^{r-1}\sum_x a_x^r`$ to (2) and use (4). The discarded event costs at most $`B^r`$ times its probability. Let $`L\to\infty`$, then $`K\to\infty`$, while $`B`$ is fixed. The resulting bound allows $`B\to\infty`$. In particular

```math
             \limsup_{r\to\infty}r\,2^{-r/2}\ln m_r
                                \le \frac{2\pi}{\ln2}.                   \tag{6}
```

The same inequality applies to the moments of any limiting distribution, by first integrating the bounded continuous function $`\min(v,B)^r`$. For a source with all $`P(T^a)`$ irreducible the limiting distribution at the stated logarithmic windows is already known. The least-common-multiple estimate below permits removal of the cap for each fixed moment order. [Limiting distribution of the normalized arithmetic count](../../solved-conjectures/research/lehmer-mahler-measure/the-exact-prime-mean-of-binary-power-preimages.md#the-arithmetic-normalization-at-a-single-prime)

Finally let $`a_0=(\ln2)/2`$, $`S=\ln R`$, and take the real moment order $`r=a_0^{-1}(\ln S+\ln\ln S-\ln(\pi a_0))`$. Then (5) gives $`\ln\mathcal E_r=(1+o(1))S/a_0`$. The fixed root multiplicity costs only $`O_P(r)=o(S)`$. If $`\overline\delta_R`$ denotes the upper dyadic relative density in (1), Markov's inequality sharpens it to

```math
       \ln\overline\delta_R
       \le -\frac{S}{a_0}
           \left(\ln S+\ln\ln S-1-\ln(\pi a_0)+o_P(1)\right).          \tag{7}
```

## Removing the cap in the empirical moments

For each fixed real $`r\ge1`$ the ordinary empirical moments satisfy

```math
       \limsup_{X\to\infty}\mathbb E_X(U_p/T_p)^r
                       =m_r\le C_P D^{r-1}\mathcal E_r .                \tag{8}
```

First take a fixed integer $`k\ge1`$, put $`T=\max_{X<p\le2X}T_p`$ and raise the last sum in (2) to the $`k`$th power. Use the factor $`D^{k-1}`$ to pass to the sum of separate powers over the roots. Each ordered tuple of $`k`$ divisors of an index $`I_x`$, all at most $`T`$, has least common multiple $`m\le T^k`$. All prime powers exactly dividing $`m`$ are at most $`T`$. The number of tuples with this least common multiple is at most $`g_k(m)`$, since at a prime power $`q^j`$ in $`m`$ at least one of the $`k`$ valuations must equal $`j`$. Thus it suffices to sum $`g_k(m)\mathbb E_X S_p(m)`$ over these $`m`$.

For $`m\le Y=c_{P,k}\ln X/\ln\ln X`$ one has (3), with its constant depending only on $`P`$, by choosing $`c_{P,k}\le c_P`$. These terms contribute at most $`C_P\mathcal E_k`$. In the remaining range use the two-parameter splitting estimate at $`m\le T^k\le(\ln X)^{k+1}`$. For every divisor $`s\mid m`$ with $`s\le Y`$, it gives

```math
                \mathbb E_X S_p(m)\ll_{P,k}\frac1{s\varphi(m)} .         \tag{9}
```

Here $`c_{P,k}`$ may be decreased in terms of the fixed $`k`$. [Two-parameter splitting estimate through polylogarithmic exponents](../../solved-conjectures/research/lehmer-mahler-measure/how-many-exceptional-multipliers-come-from-power-preimages.md#the-prime-mean-through-every-fixed-power-of-the-logarithm)

Write $`m=vu`$ with all prime factors of $`v`$ at most $`Y`$ and those of $`u`$ greater than $`Y`$. If $`v\le Y<m`$, take $`s=v`$. Since $`T<Y^2`$ eventually, the prime-power restriction makes $`u`$ squarefree, with all prime factors in $`(Y,T]`$. The contribution is bounded by a constant depending on $`P,k`$ times

```math
       \mathcal E_k
       \left[\prod_{Y\lt q\le T}\left(1+\frac{2^k-1}{q-1}\right)-1\right]
                  =o_{P,k}(1).
```

If $`v>Y`$, put $`B=(\ln(2T^k))^{2^k+2}`$. This case requires $`T^k>Y`$, and $`B^2\le Y`$ eventually. Select a divisor $`s\mid v`$ in $`[B,Y]`$ by taking a prime factor there if one exists. Otherwise multiply prime factors, with multiplicities, until first reaching $`B`$, which keeps the product below $`B^2`$. Equation (9) bounds this contribution by

```math
            \ll_{P,k} B^{-1}\sum_{m\le T^k}\frac{g_k(m)}{\varphi(m)}
            \ll_{P,k} B^{-1}(\ln(2T^k))^{2^k-1}=o_{P,k}(1).
```

For the second inequality the local factor at prime $`q`$ is bounded by $`1+(2^k-1)/(q-1)+O_k(q^{-2})`$. This follows by summing the higher prime powers with the fixed polynomial weight $`(j+1)^k`$. Mertens' theorem bounds the product of these factors. Thus the integer $`k`$th empirical moments have limit superior at most $`C_P D^{k-1}\mathcal E_k`$, with a constant independent of $`k`$ in this surviving term.

Given any real $`r\ge1`$, take an integer $`k>r`$. The contribution to the $`r`$th moment from $`U_p/T_p>B_0`$ is at most $`B_0^{r-k}\mathbb E_X(U_p/T_p)^k`$. Sending $`B_0\to\infty`$ after the prime limit proves (8). In particular the constant in (6) bounds the uncapped empirical moments with the prime limit taken before $`r\to\infty`$. A bound for the total over an unbounded family of unrelated sources still requires control of how often those sources contribute at the same prime.
