# How large the prime moments of one family of power preimages must be

Fix a nontorsion algebraic unit $`\beta`$ with minimal polynomial $`P`$ of degree $`D`$. Put $`n_p=\lfloor\log_2 p\rfloor`$, fix $`t>0`$ and take $`T_p=\lfloor t n_p\rfloor`$. For each root $`b`$ of $`P`$ in $`\mathbb F_p`$, count the **distinct** elements $`z\in\mathbb F_p^\times`$ of order greater than $`p^{1/3}`$ such that $`z^a=b`$ for some $`1\le a\le T_p`$. Let $`W_p`$ be the largest such count over the roots, divided by $`T_p`$. Set $`W_p=0`$ when there are no roots or $`T_p=0`$. Thus a single root at each prime suffices.

For any nonnegative sequence $`Y_p`$ and real $`r\ge1`$ define its lower prime moment by
```math
 {\cal M}_r(Y)=\sup_{B>0}\liminf_{X\to\infty}
      \frac{\sum_{X\lt p\le2X}\min(Y_p,B)^r}{\pi(2X)-\pi(X)}.
```
Then
```math
 \liminf_{r\to\infty}\frac{r}{2^{r/2}}\ln {\cal M}_r(W)
                       \ \ge\ \frac{2\pi}{\ln 2}.                           \tag{1}
```
The same bound holds for averages over primes up to $`X`$ and for lower moments taken without the cap. Counting all distinct preimages of all roots or counting pairs $`(a,z)`$ can only increase the moment. The cap in (1) allows direct comparison with upper estimates for bounded observables. [Upper bounds for the same power preimages](the-prime-density-tail-for-power-preimages-of-one-unit.md)

## The mean number of roots with prescribed index divisibility

Write $`I_p(b)=(p-1)/\mathrm{ord}_p(b)`$. For every fixed $`M\ge1`$ put $`K=\mathbb Q(\beta)`$ and $`E_M=K(\zeta_M,\beta^{1/M})`$. Let $`S_p(M)`$ count roots $`b`$ of $`P`$ with $`M\mid I_p(b)`$. For either prime average,
```math
 \lim_{X\to\infty}\mathbb E_p S_p(M)
       =\frac{1}{[E_M:K]}\ge\frac{1}{M\varphi(M)}.                         \tag{2}
```
Outside finitely many primes, the roots correspond to the degree-one primes of $`K`$ over $`p`$. In a cyclic group, $`M\mid I_p(b)`$ is equivalent to having $`M\mid p-1`$ and an $`M`$th root of $`b`$. These conditions make $`X^M-b`$ split into distinct linear factors. Since $`E_M`$ is the splitting field of $`X^M-\beta`$ over $`K`$, such a prime contributes exactly $`[E_M:K]`$ degree-one primes of $`E_M`$ over $`p`$. Every degree-one prime upstairs occurs in this count. Their mean number over rational primes is one by Chebotarev and Burnside's lemma, applied to the transitive action on the embeddings of $`E_M`$. Adjoining the roots of unity and then one radical gives the degree bound in (2). [Chebotarev density theorem](https://math.mit.edu/classes/18.785/2021fa/LectureNotes28.pdf)

## Distinct preimages for all divisors of a finite product

Fix a squarefree integer $`L\ge2`$ and write $`\tau(L)`$ for its number of divisors. For any $`0<\eta<1`$ there is a set of primes of upper dyadic density at most $`\eta`$ outside which every $`s\mid L`$ satisfies, for all sufficiently large $`p`$,
```math
 \#\{u\le T_p/s:(u,p-1)=1\}\ge\frac{T_p}{2sF},\qquad
 F=C\ln\!\big(2+\ln(2\tau(L)/\eta)\big).                                  \tag{3}
```
Indeed, apply the coprime-exponent estimate to each fixed interval of length $`\lfloor(t/s)n_p\rfloor=\lfloor T_p/s\rfloor`$ with exceptional upper density at most $`\eta/\tau(L)`$, then take the union. The factor two absorbs the floor. The estimate follows on dyads from inclusion-exclusion for finitely many small prime divisors of $`p-1`$, Brun–Titchmarsh for the omitted divisors, and the moment bound for the finite product. Its constant is independent of the fixed scale $`t/s`$. [Coprime-exponent estimate (3)](how-often-a-slow-binary-sum-at-one-prime-forces-many-at-other-primes.md#how-many-exponents-are-coprime-to-the-order-of-the-prime-field)

Outside an additional set of density zero, every root has order greater than $`p^{2/5}`$. A prime $`X\lt p\le2X`$ violating this divides the product of the nonzero norms $`N_{K/\mathbb Q}(\beta^j-1)`$ over $`j\le(2X)^{2/5}`$. Its log absolute value is $`O_\beta(X^{4/5})`$, which proves the claim. Fix a remaining prime and a root $`b`$. For each $`s\mid\gcd(I_p(b),L)`$, take all exponents $`a=su`$ counted in (3). Then $`\gcd(a,p-1)=s`$ and the equation $`z^a=b`$ has exactly $`s`$ roots since $`s\mid I_p(b)`$. Each has order at least that of $`b`$. Distinct $`s`$ give distinct exponents by the gcd identity. A common preimage for any two different exponents would have order at most $`T_p\lt p^{2/5}`$. Consequently
```math
 W_p\ge\frac{\tau(\gcd(I_p(b),L))}{2F}.
```

Set $`\eta=1/(2D L^2)`$. The excluded primes contribute at most $`D\eta`$ to the upper mean of any $`S_p(M)`$. For $`M\mid L`$ this is at most half the lower bound in (2). On the remaining primes the maximum over roots bounds their sum divided by $`D`$. A cap $`B=\tau(L)`$ retains this lower bound on $`\min(W_p,B)^r`$ for every root. For squarefree $`J`$ one has $`\tau(J)^r=\sum_{M\mid J}(2^r-1)^{\omega(M)}`$, where $`\omega(M)`$ counts its prime factors. Expanding and applying (2) to the finitely many terms gives
```math
 {\cal M}_r(W)\ge \frac{(2F)^{-r}}{2D}
    \sum_{M\mid L}\frac{(2^r-1)^{\omega(M)}}{M\varphi(M)}
  = \frac{(2F)^{-r}}{2D}
    \prod_{q\mid L}\left(1+\frac{2^r-1}{q(q-1)}\right).                   \tag{4}
```
The product runs over primes. It follows from expanding a sum of nonnegative weights and using the degree bound separately at each divisor. Relations among the division fields are allowed.

## The leading constant in the Euler product

Set $`x=2^{r/2}`$ and take $`L`$ to be the product of all primes $`q\le x^2`$. For fixed $`r`$ this is a fixed field calculation before the prime limit. Since $`\ln L\le x^2\ln(x^2)`$ and $`\tau(L)\le L`$, the loss $`r\ln(2F)+\ln(2D)`$ in (4) is $`O_D(r\ln(r+2))`$.

Replacing $`(x^2-1)/(q(q-1))`$ by $`x^2/q^2`$ changes the logarithm of each factor by $`O(1/q+1/x^2)`$, hence changes the sum through $`x^2`$ by $`O(\ln x)`$. Extending the latter sum to all primes costs $`O(x^2\sum_{j>x^2}j^{-2})=O(1)`$. Integration by parts gives
```math
 \sum_q\ln(1+x^2/q^2)
   =\int_2^\infty \pi(s)\frac{2x^2}{s(s^2+x^2)}\,ds
   \sim \frac{x}{\ln x}\int_0^\infty\frac{2}{1+v^2}\,dv
   =\frac{\pi x}{\ln x}.                                                   \tag{5}
```
Indeed $`s\le\sqrt x`$ contributes $`O(\sqrt x)`$ by $`\pi(s)\le s`$. For $`s=xv\ge\sqrt x`$ the rescaled integrand is $`2(\pi(xv)\ln x/(xv))/(1+v^2)`$. The prime number theorem gives pointwise convergence to $`2/(1+v^2)`$ for $`v>0`$. The bound $`\pi(s)\ll s/\ln s`$ supplies an integrable majorant throughout this range. Inserting (5) in (4) and using $`\ln x=(r/2)\ln 2`$ proves (1). The dyadic estimates also give the natural lower prime mean by summing dyads. [Prime number theorem](https://dlmf.nist.gov/27.12#E4)

## Application to the count of slow multipliers

Let $`H=\ln M(\beta)`$ and fix any $`u>H`$. Write $`K_j(z)`$ for the size of the set of binary subset sums of $`1,z,\ldots,z^{j-1}`$. The native conjugate box estimate $`K_j(\beta)\le(C(j+1))^D e^{jH}`$ gives an integer $`J`$ with $`K_j(\beta)\le e^{ju}`$ for all $`j\ge J`$. Take $`t=1/(2J)`$ above. If $`z^a=b`$ for $`a\le T_p`$, splitting positions by their residue modulo $`a`$ gives words in $`b`$ of lengths at least $`J`$. Reduction at the corresponding degree-one prime only decreases each native support. Multiplication of their cardinality bounds yields $`K_{n_p}(z)\le e^{n_p u}`$. [Native box estimate and the decomposition by exponent](how-often-a-slow-binary-sum-at-one-prime-forces-many-at-other-primes.md#distinct-multipliers-at-each-target-prime)

Let $`X_p(u)`$ be the number of all $`z`$ of order greater than $`p^{1/3}`$ satisfying this support bound, divided by $`n_p`$. Then $`X_p(u)\ge (T_p/n_p)W_p\ge (t/2)W_p`$ for all sufficiently large $`p`$. The fixed factor changes the log moment by at most $`O_t(r)`$ in the lower estimate. Thus (1) holds for $`X_p(u)`$ whenever a nontorsion algebraic unit has log Mahler measure below $`u`$. This gives a necessary lower bound on the prime moments for a hypothetical sequence of Mahler measures tending to one.

## The density tail from the convex transform of the prime sum

For $`R=e^S`$ let $`\underline\delta(R)`$ and $`\overline\delta(R)`$ be the lower and upper dyadic relative densities of $`W_p\ge R`$. Define the convergent prime sum
```math
        G(r)=\sum_q\ln(1+2^r/q^2),\qquad G'(r_0)=S.
```
For large $`S`$ there is a unique such $`r_0\ge1`$. Both densities satisfy
```math
   \ln\underline\delta(e^S),\ \ln\overline\delta(e^S)
         =G(r_0)-r_0 S + O_{P,t}(S^{0.996}).                              \tag{6}
```
The same statement holds for natural prime densities interpreted as lower and upper limits, and for the distinct union over roots or the count of all preimage pairs divided by $`T_p`$. For the full slow-multiplier count $`X_p(u)`$ the expression on the right of (6) gives a lower bound, up to the stated error, whenever $`H\lt u`$.

To prove (6), write $`V_p`$ for any of the preimage counts between $`W_p`$ and the normalized number of pairs. All moment estimates above hold for real $`r\ge1`$, since the expansion $`\tau(J)^r=\sum_{M\mid J}(2^r-1)^{\omega(M)}`$ uses nonnegative real weights. Equations (4) and (5) before the prime-number asymptotic show, with $`x=2^{r/2}`$,
```math
 G(r)-O_{P,t}(r\ln(r+2))
 \le\ln\liminf_{X\to\infty}\mathbb E_X V_p^r
 \le\ln\limsup_{X\to\infty}\mathbb E_X V_p^r
 \le G(r)+O_{P,t}(x^{0.97}).                                              \tag{7}
```
For the upper inequality the fixed-source estimate compares the uncapped moment with the Euler product allowing all prime powers. Primes $`q\le x^{0.95}`$ contribute $`O(r\ln(2r)x^{0.95})`$ to its logarithm. At larger primes powers of exponent at least two contribute $`O(3^r x^{-2.85})`$, and the linear prime terms differ from the corresponding terms of $`G`$ by $`O(x^{0.1}+1)`$. The omitted small primes of $`G`$ cost $`O(r x^{0.95})`$. These errors and the root multiplicity factor give (7). Uniform integrability at each fixed real order follows from the upper estimate at a larger integer order, so the uncapped empirical moments in (7) are available before $`r`$ varies. [Euler product comparison and bounds before capping](the-prime-density-tail-for-power-preimages-of-one-unit.md#the-moment-constant-and-the-second-term-of-the-density-bound) · [Removing the cap](the-prime-density-tail-for-power-preimages-of-one-unit.md#removing-the-cap-in-the-empirical-moments)

Termwise differentiation on compact intervals is justified by $`\sum_q q^{-2}<\infty`$. It gives
```math
 G'(r)=(\ln2)\sum_q\frac{x^2}{x^2+q^2}
       \sim \frac{\pi\ln2}{2}\frac{x}{\ln x},\qquad
 0\lt G''(r)=(\ln2)^2\sum_q\frac{x^2q^2}{(x^2+q^2)^2}\le(\ln2)G'(r).
```
For the asymptotic apply partial summation to $`1/(1+v^2)`$ as in (5). The normalized integral over $`q\ge\sqrt x`$ has majorant $`C v^2/(1+v^2)^2`$ and limit $`\int_0^\infty 2v^2/(1+v^2)^2\,dv=\pi/2`$. Smaller arguments contribute $`O(\sqrt x)`$ before normalization. Thus $`G'`$ increases to infinity and $`r_0=O(\ln S)`$. Markov's inequality at $`r_0`$ and the upper half of (7) bound the upper log density by $`G(r_0)-r_0 S+O_{P,t}(S^{0.98})`$.

For the lower bound set $`\Delta=S^{0.995}`$ and choose $`r`$ with $`G'(r)=S+\Delta`$. Again $`r=O(\ln S)`$ and $`2^{0.97r/2}=O(S^{0.98})`$. Choose $`v=c\Delta/S`$ with a sufficiently small absolute $`c>0`$. On $`[r-v,r+v]`$ the displayed derivative bound gives $`G''\ll S`$ by integration of $`G''/G'\le\ln2`$. If $`V_p\lt e^S`$, its contribution to the $`r`$th moment is bounded by $`e^{vS}V_p^{r-v}`$. If $`V_p>e^{S+2\Delta}`$, it is bounded by $`e^{-v(S+2\Delta)}V_p^{r+v}`$. Taking upper prime means and applying (7) bounds each outer contribution by
```math
 \exp\!\left(G(r)-v\Delta+O(Sv^2)+O_{P,t}(S^{0.98})\right)
       \le \exp\!\left(G(r)-c'\Delta^2/S\right).
```
Here $`\Delta^2/S=S^{0.99}`$. Subtracting these upper means from the lower mean in (7) leaves at least half of $`\exp(G(r)-C_{P,t}r\ln(r+2))`$ in the interval $`e^S\le V_p\le e^{S+2\Delta}`$. Each prime there contributes at most $`e^{r(S+2\Delta)}`$. Hence the lower log density is at least $`G(r)-rS-O_{P,t}(r\Delta+r\ln(r+2))`$. Convexity makes $`G(r_0)-r_0 S`$ the minimum of $`G(v)-vS`$, so replacing $`r`$ by $`r_0`$ in this last main term preserves the lower bound. The remaining error is $`O_{P,t}(S^{0.996})`$. This proves (6).

Finally $`X_p(u)\ge(t/2)W_p`$ for the choice of $`t`$ in the preceding section. Changing $`S`$ by the fixed amount $`\ln(2/t)`$ changes the minimum in (6) by $`O_t(\ln S)`$, by evaluating at the two minimizers, both $`O(\ln S)`$. This proves the asserted lower bound for all slow multipliers from the fixed witness.
