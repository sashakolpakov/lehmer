# A tail test for the number of slow binary multipliers

Let $`n_p=\lfloor\log_2p\rfloor`$ and $`K_n(y)=|\{\sum_{j=0}^{n-1}b_j y^j:b_j\in\{0,1\}\}|`$ in $`\mathbb F_p`$. For $`u>0`$ put
```math
 W_p(u)=\frac1{n_p}\#\{y\in\mathbb F_p^\times:
          \mathrm{ord}_p(y)>p^{1/3},\quad K_{n_p}(y)\le e^{u n_p}\}.
```
Write $`d_u(R)`$ for the lower relative density among primes of $`W_p(u)\ge R`$. All statements below also hold for the lower limiting proportion in dyads $`X<p\le2X`$. In the asymptotic formula $`R`$ grows after taking the prime-density limit.

If one fixed nontorsion algebraic unit has log Mahler measure less than $`u`$, then
```math
     d_u(R)\ge
       \exp\left[-\left(\frac{2}{\ln2}+o(1)\right)
                         \ln R\,\ln\ln R\right]
                    \qquad(R\to\infty).                                  \tag{1}
```
Every sufficiently slow measured binary word at one large prime also gives (1) for $`u>h+C_\kappa e^{-c_\kappa/h}`$, where its measured rate is $`h`$ and its order is at least $`\kappa n_p`$. The proof in this case first lifts the word to a fixed unit. [Transfer from one measured support](how-often-a-slow-binary-sum-at-one-prime-forces-many-at-other-primes.md)

Consequently Lehmer's conjecture is equivalent to the following assertion about finite cyclic groups. For some $`u>0`$ and some $`\eta>0`$ there are unbounded $`R`$ such that
```math
    d_u(R)\le
    \exp\left[-\left(\frac{2}{\ln2}+\eta\right)
                                  \ln R\,\ln\ln R\right].                  \tag{2}
```
For instance an upper bound $`d_u(R)\le \exp(-3\ln R\ln\ln R)`$ along any unbounded sequence would suffice. Failure of Lehmer gives a unit as in (1) for every $`u>0`$. Conversely under Lehmer there is a fixed $`u>0`$ for which the primes counted even at one multiplier have density zero. This last direction follows from the published binary-sum criterion, taking the prime-count exponent to be $`1/2`$. Its logarithms are base two. Going from $`n_p`$ sites to all degrees through $`\log_2p`$ appends at most one binary digit and costs at most a factor of two, absorbed by choosing $`u`$ smaller than the published exponent times $`\ln2`$. The order here exceeds its order threshold for large primes. [Breuillard and Varjú, Theorem 4(c)](https://arxiv.org/pdf/1810.13363#page=3)

## Forcing many divisors of the subgroup index

Fix a nontorsion unit $`\beta`$ with log measure $`H<u`$ and degree $`D`$. Write $`P`$ for its minimal polynomial. There is a fixed $`t>0`$ such that at every large prime $`\ell`$, if $`P(x)=0`$ in $`\mathbb F_\ell`$ and $`z^a=x`$ for some $`a\le t n_\ell`$, then $`K_{n_\ell}(z)\le e^{u n_\ell}`$. Indeed every sufficiently long native binary word at $`\beta`$ has log support per digit below $`u`$, by packing the conjugate coordinates in small boxes. Partition the positions at $`z`$ by their residue class modulo $`a`$, so that each class gives a sufficiently long word at $`x`$. Outside a prime set of density zero every such $`x`$ has order above $`\ell^{2/5}`$ by the norm-product estimate. Thus distinct exponents cannot give the same $`z`$ for a fixed $`x`$. [Proof of both estimates](how-often-a-slow-binary-sum-at-one-prime-forces-many-at-other-primes.md#distinct-multipliers-at-each-target-prime)

Let $`M`$ be the product of the first $`k`$ primes. Choose one complex $`M`$th root of $`\beta`$ and set $`E=\mathbb Q(\beta^{1/M},\zeta_M)`$. Its degree over $`\mathbb Q`$ is at most $`D M\varphi(M)`$. A degree-one prime of $`E`$ above $`\ell`$ suffices to find a root $`x`$ of $`P`$ that is an $`M`$th power in $`\mathbb F_\ell^\times`$, together with all $`M`$th roots of unity. The primes with a degree-one place have density $`\delta_M\ge1/[E:\mathbb Q]\ge1/(DM^2)`$, since the mean number of fixed embeddings under Frobenius is one. Omit the finitely many primes dividing $`M`$ or ramifying. In the cyclic group, $`M`$ then divides both $`\ell-1`$ and the index of $`\langle x\rangle`$.

For each $`s\mid M`$ use exponents $`a=sv`$ with $`v\le t n_\ell/s`$ and $`(v,\ell-1)=1`$. Then $`\gcd(a,\ell-1)=s`$. The equation $`z^a=x`$ has exactly $`s`$ solutions. Each has order at least the order of $`x`$. The value of $`s`$ is recovered from $`a`$, and we already know that the sets of roots for different $`a`$ are disjoint.

At each of the $`2^k`$ fixed scales $`t/s`$, apply the prime estimate for the fraction of such $`v`$ that are coprime to $`\ell-1`$. Discard at most $`\delta_M/(2\cdot2^k)`$ in upper density per scale. On primes of lower density at least $`\delta_M/2`$, the normalized count of $`z`$ from this one $`x`$ is at least
```math
         \frac{c\,t\,2^k}{\ln(2+\ln(4\cdot2^k/\delta_M))}.
                                                                            \tag{3}
```
The floor functions cost a factor tending to one with all scales fixed. This estimate uses the same prime for every divisor. [Coprime exponents, equation (3)](how-often-a-slow-binary-sum-at-one-prime-forces-many-at-other-primes.md#how-many-exponents-are-coprime-to-the-order-of-the-prime-field)

Since $`\ln M=(1+o(1))k\ln k`$ by the prime number theorem, the denominator in (3) is $`O_\beta(\ln(2k))`$. In particular the attainable $`R`$ is at least $`c_\beta 2^k/\ln(2k)`$, with lower density at least $`1/(2DM^2)`$. For each sufficiently large $`R`$ choose the smallest $`k`$ for which this last explicit threshold exceeds $`R`$. Then $`k=(\ln R+O_\beta(\ln\ln\ln R))/\ln2`$ and $`\ln(2DM^2)=(2+o(1))k\ln k`$. This proves (1). The threshold for the prime asymptotic may depend on $`R`$. The leading coefficient already occurs among power preimages of any single fixed source.

## The next term in the tail

There is a sharper version of (1). Put $`Y=\ln R`$ and $`b=(\ln2)/2`$. For the same lower prime densities,
```math
       -\ln d_u(R)\le
       \frac{Y}{b}\left(\ln Y+\ln\ln Y-1-\ln(\pi b)+o(1)\right).
                                                                            \tag{5}
```
For the distinct preimages of one fixed source at any fixed positive multiple of the logarithmic width, the companion upper estimate gives the same expression in the other direction. Replacing the normalization by a fixed multiple shifts $`Y`$ by a constant and changes the right side by $`o(Y)`$. The equality at this precision is for one source. The lower density of *all* slow multipliers can be larger. [Matching upper estimate, equation (7)](the-prime-density-tail-for-power-preimages-of-one-unit.md)

To prove (5), sample all roots of $`P`$ at each prime, giving each a weight of one in the prime average. Its total limiting mass is one. If $`I`$ is the subgroup index of such a root and $`m`$ is fixed, the limiting mass of $`m\mid I`$ is $`1/[K(\mu_m,\beta^{1/m}):K]`$ for $`K=\mathbb Q(\beta)`$. For squarefree $`m`$, with $`w_q=1/(q(q-1))`$, it lies between $`\prod_{q\mid m}w_q`$ and $`C_\beta\prod_{q\mid m}w_q`$. The first bound follows by the elementary degree upper bound, the second by the uniform splitting estimate for the fixed source. [Mean over roots and its lower bound](how-large-the-prime-moments-of-one-family-of-power-preimages-must-be.md) · [Uniform upper bound, equation (3)](the-prime-density-tail-for-power-preimages-of-one-unit.md#truncating-divisors-of-the-subgroup-index)

Fix $`q_0`$ large enough that $`C_\beta\sum_{q>q_0}w_q\le 1/2`$. For each large integer $`k`$ use the finite set $`\mathcal Q`$ of primes between $`q_0`$ and $`k^3`$. For every prescribed subset $`A\subseteq\mathcal Q`$, the limiting mass where $`A`$ is **exactly** the set of primes of $`\mathcal Q`$ dividing $`I`$ is at least $`\frac12\prod_{q\in A}w_q`$. To see this, subtract from the lower bound for the divisibility by the product of $`A`$ the sum of the upper bounds for the events that one additional prime also divides $`I`$. These exact patterns are disjoint for a marked root, and dividing total mass by $`D`$ converts it to a lower prime density.

Set $`F(x)=\prod_{q\in\mathcal Q}(1+x^2 w_q)`$. Consider independent auxiliary indicators with success probabilities $`x^2w_q/(1+x^2w_q)`$. These indicators are used only to sum the explicit weights of patterns. Choose $`x`$ to give them mean total $`\mu=k+2k^{2/3}`$, possible by strict monotonicity once $`|\mathcal Q|>\mu`$. The prime number theorem gives
```math
           x\sim (2/\pi)k\ln k,\qquad \ln F(x)\sim2k .
```
Indeed at any $`x=c k\ln k`$ with fixed $`c>0`$, the mean is asymptotic to $`(\pi/2)x/\ln x`$ and $`\ln F(x)`$ to $`\pi x/\ln x`$. In the scaled variable $`v=q/x`$, the kernels are $`1/(1+v^2)`$ and $`\ln(1+v^{-2})`$, with integrals $`\pi/2`$ and $`\pi`$. The two limits follow by restricting first to a fixed compact subinterval of $`(0,\infty)`$. Beyond $`A x`$ both tails are $`O(x/(A\ln x))`$ by partial summation. Below $`\delta x`$ a dyadic sum for $`\sqrt x\le q\le\delta x`$ bounds the logarithmic kernel by $`O(\delta(1+|\ln\delta|)x/\ln x)`$, and smaller primes contribute $`O(\sqrt x\ln x)`$. The mean kernel has a smaller contribution there. Using $`w_q`$ in place of $`q^{-2}`$ gives the same compact limits. The cutoffs $`q_0`$ and $`k^3`$ lie outside each fixed scaled interval for large $`k`$. Taking $`c`$ on either side of $`2/\pi`$ brackets the selected $`x`$, and monotonicity gives the two assertions.

The independent total has variance at most $`\mu`$. With probability tending to one its size $`j`$ lies between $`k`$ and $`k+4k^{2/3}`$. Under this auxiliary law, pattern $`A`$ of size $`j`$ has probability $`x^{2j}\prod_{q\in A} w_q/F(x)`$. Consequently the actual lower prime density $`\delta_k`$ of seeing some index with at least $`k`$ of the prescribed prime divisors satisfies
```math
 \ln\delta_k\ge
   \ln F(x)-2(k+4k^{2/3})\ln x-O_\beta(1)
   =-2k\left(\ln k+\ln\ln k-1-\ln(\pi/2)+o(1)\right).
```
All divisibility tests involve a fixed finite set before taking the prime limit, so $`\delta_k`$ is in fact a Chebotarev density.

Let $`L`$ be the product of the primes in $`\mathcal Q`$. Apply the coprime-exponent estimate simultaneously at every scale $`t/s`$ for $`s\mid L`$, discarding at most $`\delta_k/2`$ of the primes in total. The denominator in the count per divisor is $`O(\ln k)`$, since $`\ln(2^{|\mathcal Q|}/\delta_k)=O_\beta(k^3+k\ln k)`$. On a remaining prime choose one root with at least $`k`$ of the prescribed prime divisors in its index. Its $`2^k`$ available divisors give at least $`c_\beta t\,2^k n_\ell/\ln k`$ distinct preimages, by the same cyclic-group count as in (3). Choosing the smallest $`k`$ reaching the specified $`R`$ gives $`k=(Y+O_\beta(\ln\ln Y))/\ln2`$. Substitution proves (5).

## The same criterion on directed Cayley graphs of linear diameter

Use the directed graph on $`\mathbb F_p`$ with the $`n=n_p`$ positive steps $`1,y,\ldots,y^{n-1}`$. Write $`D_+(y)`$ for its diameter and
```math
  g_+(y)=1-\max_{j\ne0}\left|\frac1n\sum_{i=0}^{n-1}
                          \exp(2\pi\mathrm{i}j y^i/p)\right|
```
for the absolute spectral gap of the directed walk. If Lehmer fails, then for each $`u>0`$ there are fixed $`C_u,c_u>0`$ such that **all three lower bounds** (1), (4) and (5) hold for the normalized count restricted by
```math
                         D_+(y)\le C_u n,\qquad g_+(y)\ge c_u/n .           \tag{6}
```
The constants are chosen before the tail threshold or moment order grows. Thus the equivalence (2) persists if its count is restricted to $`D_+(y)\le n\omega(n)`$ and $`g_+(y)\ge1/(n\omega(n))`$ for any prescribed $`\omega(n)\to\infty`$. A directed graph with these $`n`$ generators always has diameter at least an absolute constant times $`n`$, by counting the $`\binom{n+k}{k}`$ coefficient vectors of total cost at most $`k`$.

Take a nontorsion unit of log measure less than $`u/2`$ and replace it by its norm to the stable power field. The resulting $`\beta`$ has unchanged log measure and no two distinct conjugates have root-of-unity quotient. Put $`\gamma=-\beta^2`$. Its log measure is twice that of $`\beta`$ because $`\mathbb Q(\beta^2)=\mathbb Q(\beta)`$. No conjugate of $`\gamma`$ is positive real. Such a conjugate would require a purely imaginary conjugate of $`\beta`$, whose quotient with its distinct complex conjugate would be $`-1`$. The monic minimal polynomial $`P`$ of $`\gamma`$ is consequently positive on $`[0,\infty)`$.

There is a multiple $`J=(1+X)^kP`$ whose coefficients are all positive integers. For a short proof let $`f(s,t)`$ be the degree-$`D`$ homogenization of $`P`$, which has positive minimum on $`s+t=1`$ in the closed nonnegative quadrant. The coefficient of $`s^j t^{m-j}`$ in $`(s+t)^{m-D}f`$, divided by $`\binom{m}{j}`$, is
```math
        \sum_{i=0}^{D} P_i\frac{(j)_i(m-j)_{D-i}}{(m)_D}
                       =f(j/m,1-j/m)+O_P(1/m)
```
uniformly in $`0\le j\le m`$, by expanding the falling factorials. Large $`m`$ gives the assertion. Write $`d_J=\deg J`$ and $`L=J(1)`$.

Choose the fixed $`t>0`$ from the binary upper bound at $`\gamma`$ small enough that $`1/t\ge2(d_J+1)`$. Restrict all preimage exponents to $`tn/2\le a\le tn`$. Every coprime-exponent estimate above holds on this interval with an absolute factor loss. Indeed on $`(T/2,T]`$ the same fixed-prime sieve gives $`T Z_Y/2+O_Y(1)`$, and the normalized loss from larger prime factors is at most twice the previous reciprocal sum. Apply it at $`T=tn/s`$ in each divisor class. The resulting constant loss changes neither tail formula nor the moment limit. In the moment proof the factor loss is raised to the moment order, adding only $`O(r)`$ to the logarithm.

Outside a prime set of density zero, every $`y`$ arising at these exponents from $`P(y^a)=0`$ has signed diameter at most $`C_{\gamma,t}n`$ and lazy signed gap at least $`c_{\gamma,t}/n`$. The estimates hold simultaneously at those $`y`$. In each class of sites modulo $`a`$ there are at least $`d_J+1`$ sites. Each site $`i`$ belongs to a consecutive block within its class of $`d_J+1`$ sites, on which the relation $`J(y^a)=0`$ holds after shifting. Subtract one occurrence of $`y^i`$ from the relation. The other $`L-1`$ positive generators now sum to $`-y^i`$. Replace each negative step on a signed path by these positive steps to get the asserted directed diameter. [Logarithmic exponents, Hankel determinants and signed diameter](logarithmic-power-preimages-have-polylogarithmic-additive-diameter.md)

For the absolute gap, fix a nontrivial character $`\chi`$, set $`z_i=\chi(y^i)`$ and let $`w`$ be the phase of their mean. A zero mean already gives absolute gap one at this character. Otherwise put $`\rho=1-|n^{-1}\sum_i z_i|`$, so $`\sum_i|z_i-w|^2=2n\rho`$. The $`a`$ disjoint blocks on the sites $`b,b+a,\ldots,b+d_J a`$ for $`0\le b<a`$ include one on which the squared errors sum to at most $`2n\rho/a=O_t(\rho)`$. On this block the product of phases with the positive exponents from $`J`$ equals one. Telescoping therefore gives $`|1-w^L|=O_{J,t}(\sqrt\rho)`$. Hence
```math
                  \frac1n\sum_{i\lt n}|z_i^L-1|^2=O_{J,t}(\rho).
```
The character $`\chi^L`$ is nontrivial for $`p>L`$. At this character the same squared average is at least four times the lazy signed gap, proving $`g_+(y)\gg_{\gamma,t}1/n`$. This yields (6) for every selected preimage, including those furnishing the rare large counts.

There is a quantitative reason to retain the dependence of $`C_u`$ on the rate. For any set of $`n`$ additive generators and positive diameter $`D_+`$, expand the low $`k`$ bits of every nonnegative coefficient on a path and keep its remaining quotient. The sum of all quotients is at most $`\lfloor D_+/2^k\rfloor`$. Thus
```math
              p\le K_n(y)^k\binom{n+\lfloor D_+/2^k\rfloor}{n}
                           \qquad(k\ge1).                                 \tag{7}
```
In particular every fixed bound $`D_+\le Cn`$ forces a positive binary growth rate depending on $`C`$. More explicitly, if $`h=n^{-1}\ln K_n(y)`$ is sufficiently small, take $`k=\lfloor(\ln2-h)/h\rfloor`$. Since $`\ln p\ge n\ln2`$, the binomial factor in (7) must contribute at least $`nh`$ in logarithm. Its entropy bound with $`s=D_+/(n2^k)`$ gives $`(1+s)\ln(1+s)-s\ln s\ge h`$, hence $`s\gg h/\ln(1/h)`$ by monotonicity near zero. It follows for every such multiplier that
```math
            \frac{D_+(y)}{n}\gg
            \frac{h}{\ln(1/h)}\exp\left(\frac{(\ln2)^2}{h}\right).
```
The restricted tail test allows the diameter constant to grow at least this fast as the measured rate decreases.

## A criterion using prime moments

Define $`m_r(u)=\sup_{L\ge1}\liminf_{X\to\infty}\mathbb E_{X<p\le2X}\min(W_p(u),L)^r`$, the mean over primes in the dyad with a fixed cutoff before passing to the limit. For every fixed $`u`$ above a nontorsion unit's log measure, counting intersections of divisibility conditions gives the stronger lower bound
```math
       \liminf_{r\to\infty} r\,2^{-r/2}\ln(1+m_r(u))
                                \ \ge\ \frac{2\pi}{\ln2}.                 \tag{4}
```
Integer moment orders suffice. For a fixed root whose subgroup index is divisible by a squarefree $`M`$, every divisor contributes a different class of exponents to (3). In the $`r`$th power, summing over the primes allowed to divide $`M`$ gives local factors at least $`1+(2^r-1)/(q(q-1))`$. The leading logarithm of their product comes from $`q`$ comparable to $`2^{r/2}`$, with constant $`\int_0^\infty \ln(1+v^{-2})\,dv=\pi`$. [Moment lower bound and order of the cutoffs](how-large-the-prime-moments-of-one-family-of-power-preimages-must-be.md)

Thus a strict improvement on the right of (4) at one positive rate would also prove Lehmer. Under Lehmer the bounded-cutoff means at a sufficiently small rate all vanish by the published criterion above. The upper bound matching (1) for preimages of one fixed unit gives the scale of the obstruction. The count $`W_p(u)`$ ranges over all high-order multipliers, and a sufficiently strong upper tail for that count remains open. [Upper tail for a fixed unit](the-prime-density-tail-for-power-preimages-of-one-unit.md)
