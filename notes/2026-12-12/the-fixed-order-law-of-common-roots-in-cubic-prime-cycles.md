# The law of common roots through logarithmic order in cubic prime cycles

At width $m$, take all primes $P\le p<2P$ with $P=m^3$. Call a pair $(p,x)$ eligible if $x\in\mathbb F_p^\times$ has multiplicative order greater than $m^{4/3}$. For three independent ordinary fair binary words an eligible pair is a hit if their three evaluations at $x$ agree modulo $p$. Write $Y$ for the number of hit pairs, $Y'$ for the number of occupied primes, and set

```math
              \lambda_m=\sum_{P\le p<2P}\frac{\#\{x:(p,x)\text{ eligible}\}}{p^2}
                           \sim\frac{\log 2}{3\log m}.
```

For either count $W=Y,Y'$ and every fixed $j\ge1$,

```math
           \Pr(W=j)\sim\frac{\lambda_m^j}{j!},\qquad
           \Pr(W\ge j)\sim\frac{\lambda_m^j}{j!}.                            \tag{1}
```

In fact the total variation distance to the Poisson distribution of parameter $\lambda_m$ is $O_A((\log m)^{-A})$ for each fixed $A>0$. The underlying random set of hit labels agrees in total variation with independent Bernoulli labels to within $\exp[-c\log m\log\log m]$. This follows from uniform multiplicative estimates for all joint occurrences through order $b\log m$, for an absolute $b>0$. The much farther tail $Y'\ge m$ has an exponential rate equal to the infimum of the native three-word rates. Showing this infimum is positive remains open. [Adaptive cubic-prime score and its tail](how-much-common-agreement-three-words-can-collect-over-all-small-primes.md)

## A fixed tuple at distinct primes

Choose eligible marks at $k$ distinct primes, where $k$ is fixed, and put $Q=\prod_i p_i$. Their multipliers are components of one unit $\theta\bmod Q$. For the additive character of frequency $a$ the phase of digit $j$ is $a\theta^j/Q$ modulo one. At $a\ne0$ reduce to the conductor $q=Q/\gcd(a,Q)$ and a numerator coprime to $q$.

Bourgain and Chang's Corollary 4.5 bounds a sum of $t$ consecutive geometric phases by $t^{1-\eta}$ for some $\eta>0$ when $q$ has boundedly many prime factors, every projected order modulo a prime divisor exceeds $q^\delta$, $t>q^\delta$ and the coefficient is a unit. We use it with $t=m$ and, for example, $\delta=1/(10k)$. Every projected order is greater than $m^{4/3}>m$ and $q^\delta\le (2m^3)^{1/10}<m$. A translated start multiplies the character coefficient by a unit. The same bound holds uniformly for the additive frequencies $ha$ for $1\le h<P$, since $h$ is then coprime to the conductor. All constants can be chosen over the finitely many numbers of active primes through $k$. [Bourgain and Chang, Corollary 4.5, equations (4.18)–(4.19)](https://math.ucr.edu/~mcc/paper/122%20NewExp.pdf#page=42)

Erdős–Turán now gives interval discrepancy $O_k(m^{-c_k})$ for the phases, using harmonics up to a small fixed power of $m$. Each independent fair digit contributes a Fourier factor of modulus $|\cos(\pi a\theta^j/Q)|$. Clip its logarithm below at $-\log(2Q)$. As $q$ is odd, every point of its grid has distance at least $1/(2q)$ from a half integer, and the clipping agrees with the actual factors. The clipped function has variation $O(\log Q)$ and integral $-\log2+O(1/Q)$ by integration near its single logarithmic zero on the unit circle. The one-dimensional bounded-variation discrepancy inequality gives for every nontrivial Fourier coefficient of the joint endpoint law $\mu$

```math
                 |\widehat\mu(a)|=2^{-m+o_k(m)},                              \tag{2}
```

uniformly over all choices of the eligible marks. In particular the joint law is pointwise uniform up to additive error $2^{-m+o_k(m)}$. [Erdős–Turán discrepancy inequality, Theorem 1.1.23](https://pure.manchester.ac.uk/ws/portalfiles/portal/224503987/FULL_TEXT.PDF#page=36)

There is also a two-sided exponent for the positive deviation of the triple coincidence probability from its uniform value. Let $e_u=Q\mu(u)-1$. Then $\max|e_u|\le Q2^{-m+o_k(m)}=o(1)$ and $\sum_u e_u=0$. Expanding the cube and applying Parseval gives

```math
 Q^2\sum_u\mu(u)^3-1=(3+o(1))\frac1Q\sum_u e_u^2
           =(3+o(1))\sum_{a\ne0}|\widehat\mu(a)|^2 .
```

Because $Q$ grows only polynomially in $m$, (2) yields uniformly

```math
                        \sum_u\mu(u)^3-Q^{-2}=4^{-m+o_k(m)}.                 \tag{3}
```

## Bounded sums of powers separate every pair

Put $t=\lfloor\sqrt m\rfloor$. There is an absolute integer $K\ge2$ such that every pair of distinct eligible labels simultaneously attains every pair of additive residues as the evaluations of a polynomial of degree less than $t$ with nonnegative integral coefficients summing to at most $K$. The polynomial may depend on the residues. Its coefficients allow repeated monomials.

For labels at distinct primes let $J$ be uniform on the integers $0\le J<t$ and consider the pair of evaluations of $T^J$. Every nonzero frequency of this probability measure has modulus at most $m^{-\sigma}$ for an absolute $\sigma>0$ and all sufficiently large $m$. Indeed the conductor divides the product of two primes and is at most $4m^6$. Apply Bourgain and Chang's Corollary 4.5 with $\delta=1/40$. Both the interval length and each active order exceed the conductor to this power. Reduction to the conductor handles single-coordinate frequencies.

Now take distinct $x,y$ at one prime $p$, with $r=\mathop{\rm ord}(y/x)$. A character has phases $(b x^j+c y^j)/p$. For $r>p^{1/40}$, the two-base incomplete exponential sum theorem, or its scalar case for a character with only one active coordinate, gives the same power-saving bound for the evaluations of $T^J$. Here both individual orders and $t$ also exceed $p^{1/40}$. [Bourgain, *Mordell type exponential sum estimates*, Theorem 3.2](https://www.numdam.org/item/10.1016/j.crma.2004.06.013.pdf#page=5)

When $2\le r\le p^{1/40}$, choose two independent random integers $J_0,J_1$ uniform on their respective classes $j=0,1\pmod r$ inside $[0,t)$. Take the evaluations of $T^{J_0}+T^{J_1}$. At least one of $b+c$ and $bx+cy$ is nonzero for every nontrivial character, by the determinant $y-x$. In that class the scalar theorem applies with base $x^r$ of order at least $\mathop{\rm ord}(x)/r>p^{1/40}$ and length at least $\lfloor t/r\rfloor>p^{1/40}$. Independence makes the two Fourier factors multiply. Thus in all three configurations every nontrivial frequency has modulus at most $m^{-\sigma}$ after choosing the smallest of finitely many positive exponents.

Take a fixed integer $L>7/\sigma$ independent copies and add their evaluations. Each nontrivial frequency now has modulus at most $m^{-7}$, while the group size is at most $4m^6$. Fourier inversion gives positive probability to every specified value for all sufficiently large $m$. This proves the interpolation assertion with $K=2L$. Only the auxiliary interpolators can have digits greater than one. The random words whose coincidences are counted always have independent fair binary digits.

## Simultaneous readings through logarithmic order

Choose $k$ pairwise distinct eligible labels $(p_i,x_i)$, allowing repeated primes. On their product of additive groups any nonzero character has phases

```math
                        u_j=\sum_i a_i x_i^j/p_i\pmod 1.
```

Choose $i$ with $a_i\ne0$. For each other label $h$, the two-label result supplies an interpolation polynomial as above evaluating to one at $i$ and zero at $h$. Their product $C(T)=\sum_{l=0}^D c_l T^l$ has $C(x_i)=1$, annihilates the other labels, $D\le(k-1)t$ and $\sum_l |c_l|\le K^{k-1}$. The evaluations take place at their respective primes. For $k=1$ take $C=1$. Therefore

```math
     \sum_l c_l u_{j+l}=a_i x_i^j/p_i\pmod 1,
     \qquad
     \sum_{j\lt m-D}\|a_i x_i^j/p_i\|^2
         \le K^{2(k-1)}\sum_{j\lt m}\|u_j\|^2,                             \tag{4}
```

where the norm is distance to the nearest integer. The second inequality follows by the triangle inequality on the circle and weighted Cauchy–Schwarz, followed by summation in $j$. For $D\le m/2$ the left side is at least $c m$ by the one-mark exponential-sum bound and $`1-\cos(2\pi v)\le2\pi^2\|v\|^2`$. From $`|\cos(\pi u)|\le\exp(-2\|u\|^2)`$, every nonzero Fourier coefficient of the ordinary binary law has modulus at most $\exp[-c m/K^{2(k-1)}]$ with absolute $c>0$. The pointwise relative error from uniform is bounded by this quantity times the group size, which is at most $(2m^3)^k$.

In particular for every fixed $k$ the relative pointwise error is $O(e^{-c_k m})$. Choose a fixed $b$ with $0<b<1/(4\log K)$. When $k\le b\log m$, we have $D\le m/2$, $K^{2(k-1)}\le\sqrt m$, and the logarithm of the group size is $O((\log m)^2)$. The probability of a triple hit at every marked position is consequently

```math
         \left(\prod_{i=1}^k p_i^{-2}\right)
                   \left(1+O(e^{-c'\sqrt m})\right),
                    \qquad 1\le k\le b\log m.                                \tag{5}
```

Here the constants are uniform in both $k$ and the marks. The precise exponent in (2)–(3) applies to fixed $k$ at distinct primes.

## Fixed factorial moments and the Poisson law

Give each eligible label $u=(p,x)$ the weight $w_u=p^{-2}$. Summing over the dyad gives $\lambda_m=\sum w_u$. At each prime the number of excluded multipliers is $O(m^{8/3})$ by the sum of $\varphi(s)$ through $s\le m^{4/3}$. Thus the prime number theorem and partial summation give the asymptotic displayed at the start. Write $(Y)_k=Y(Y-1)\cdots(Y-k+1)$. Summing (5) over ordered distinct labels gives for every fixed $k\ge2$

```math
    \mathbb E(Y)_k=\lambda_m^k
       +O_k(P^{-2}\lambda_m^{k-1})+O_k(e^{-c_k\sqrt m}\lambda_m^k).         \tag{6}
```

In replacing the distinct-label sum by the full product, a specified repeated label costs at most $\lambda_m^{k-2}\sum_u w_u^2\le P^{-2}\lambda_m^{k-1}$. For $k=1$ only the second error in (6) is necessary. The probability that two hits occur in any single prime is at most $O(\sum_p p^2 p^{-4})=O(1/(P\log P))$ by (5) for $k=2$. This couples the counts $Y,Y'$ with at most that failure probability.

For completeness, fixed factorial moments for the occupied-prime count itself obey $\mathbb E(Y')_k\sim\lambda_m^k$. To check this despite the unbounded possible values on a double-hit event, write $N_p$ for the hit count at $p$. In the sum over ordered distinct primes, replacing $\prod_p N_p$ by $\prod_p\boldsymbol 1_{N_p>0}$ costs at most the sum over one chosen prime $r$ of $\binom{N_r}{2}\prod_{p\ne r} N_p$. By (5) at $k+1$ and summation, this costs $O_k(\lambda_m^{k-1}/(P\log P))$. Omitting prime tuples with repeated primes from the unrestricted product $\lambda_m^k$ costs at most $O_k(\lambda_m^{k-2}/(P\log P))$ when $k\ge2$.

For every fixed integer $J$, the alternating binomial expansion of the probability of exactly $j$ hits, truncated after $J\ge j$ intersections, has error at most $\binom{J+1}{j}\mathbb E\binom Y{J+1}$. This follows by applying the alternating partial sums of $(1-1)^{s-j}$ to each $s\ge j$ after multiplication by $\binom{s}{j}$. The probability above $J$ is also bounded by $\mathbb E\binom Y{J+1}$. A Poisson variable of mean $\lambda_m$ has factorial moments $\lambda_m^k$ and obeys the same inequalities. Summing the finitely many errors through $J$ and using (6) bounds the total variation distance by $O_J(\lambda_m^{J+1}+1/P)$, including for $Y'$ by the coupling. This proves (1) and the stated estimate to every fixed logarithmic order.

At order $k=\lfloor b\log m\rfloor$, equation (5) gives $\mathbb E(Y)_k\le 2\lambda_m^k$. Factorial Markov now bounds $\Pr(Y'\ge m)\le\Pr(Y\ge m)$ by $2\lambda_m^k/(m)_k\le\exp[-(b+o(1))(\log m)^2]$. The published degree-dependent lower bound for Mahler measure combined with the deterministic common-factor implication in the linked score note already gives the stronger unconditional upper bound $\exp[-c m(\log\log m/\log m)^3]$ in this tail. Equations (1)–(6) concern the ordinary distribution and the uniformity of simultaneous observations through logarithmic order. They leave the target uniform exponential rate undecided. [Deterministic common-factor implication and the exact far-tail exponent](how-much-common-agreement-three-words-can-collect-over-all-small-primes.md)

## The locations of the observed hits

For the **entire random set** of hit labels, comparison with independent Bernoulli labels of probabilities $w_u$ gives total variation distance at most $\exp[-c\log m\log\log m]$, with an absolute $c>0$. This allows a test to use the identities of the primes and their multipliers. To prove it take $J=\lfloor b\log m\rfloor-1$. For an exact proposed set $S$ of size at most $J$, use inclusion–exclusion over all labels outside $S$, stopping at unions of size $J$. The remainder is bounded by the sum of the intersection probabilities over size-$`(J+1)`$ supersets of $S$. When summed over every such $S$, this costs at most $2^{J+1}\mathbb E\binom Y{J+1}$, and the same bound holds for the independent model with its own moment. The difference of all the retained terms costs at most the sum, for $1\le k\le J$, of $2^k$ times the total absolute error in the size-$`k`$ inclusion probabilities. By (5) this is at most $O(e^{-c'\sqrt m})\sum_{k=1}^J (2\lambda_m)^k/k!$. The two tails above $J$ are bounded by their $`(J+1)`$st binomial moments. Every binomial moment of order $h\le J+1$ is at most $2\lambda_m^h/h!$ by (5), for both models. In total the error is $O(e^{-c'\sqrt m}+(2\lambda_m)^{J+1}/(J+1)!)$, giving the claimed bound. In particular the projected occupied-prime set is within the same error of independent prime indicators with probabilities $1-\prod_{x\text{ eligible}}(1-p^{-2})$.

Write $n_p$ for the number of eligible labels at prime $p$ and let $S_2=\sum_u w_u^2$. This comparison also gives the exact leading constants in the Poisson approximation for both counts. Couple each Bernoulli label with a Poisson count of the same mean. The chance of disagreement at a label is at most $w_u(1-e^{-w_u})\le w_u^2$ by the one-coordinate probability mass functions. Thus the total variation distance from $Y$ to a Poisson variable of mean $\lambda_m$ is at most $S_2$ plus the superpolynomially small comparison error. For the independent Bernoulli sum $B$, the probability of one hit is $\prod_u(1-w_u)\sum_u w_u/(1-w_u)$. Expanding the two factors gives $e^{-\lambda_m}(1-S_2/2+o(S_2))$ and $\lambda_m+S_2+o(S_2)$, respectively. Hence $\Pr(B=1)-e^{-\lambda_m}\lambda_m\sim S_2$. Since $n_p/p\to1$ uniformly, prime number theorem partial summation gives

```math
   d_{\rm TV}(Y,\mathop{\mathrm{Pois}}(\lambda_m))
       \sim S_2=\sum_p n_p p^{-4}\sim\frac{3}{8P^2\log P}.                  \tag{7}
```

For the occupied count let $B'$ count the occupied primes in the independent Bernoulli model and write $V=\sum_p\binom{n_p}{2}p^{-4}$. The probability of $B'\ne B$ is at most $V$. The probability of exactly two marked successes at one prime and zero elsewhere is $(1+o(1))V$, since the contribution of every such pair lies between $w_u w_v(1-\lambda_m)$ and $w_u w_v$. Therefore $\Pr(B'=1)-\Pr(B=1)\sim V$. The Bernoulli comparison, (7) and $S_2=o(V)$ give both inequalities needed for

```math
   d_{\rm TV}(Y',\mathop{\mathrm{Pois}}(\lambda_m))
        \sim V\sim\frac1{4P\log P}.                                         \tag{8}
```

For each fixed $b_0<b$ the two probability asymptotics in (1) hold uniformly for integers $1\le j\le b_0\log m$. Indeed the independent Bernoulli count has factorial moment of order $j$ between $\lambda_m^j(1-\binom j2\max w_u/\lambda_m)$ and $\lambda_m^j$, by sampling $j$ independent labels with probabilities proportional to $w_u$ and bounding any duplicate. The independent occupied-prime count obeys the same estimate with weights $s_p=1-(1-p^{-2})^{n_p}$ and their sum $\lambda'_m=\lambda_m+O(V)$, for which $\max s_p\le 1/P$ and $(\lambda'_m/\lambda_m)^j=1+o(1)$ uniformly in this range. For either count $`B_*`$ the quantity $`\mathbb E\binom{B_*}j`$ upper bounds $`\Pr(B_*\ge j)`$. Subtracting $`(j+1)\mathbb E\binom{B_*}{j+1}`$ gives a lower bound on $`\Pr(B_*=j)`$. The relative error from that subtraction is $O(\lambda_m)$. Finally the actual set-valued comparison error is at most $\exp[-(2b+o(1))\log m\log\log m]$ from the factorial in its displayed bound. This is uniformly $o(\lambda_m^j/j!)$ for $j\le b_0\log m$.

Conditional on exactly $j$ hits, uniformly permute their labels. Their joint law differs by $o(1)$ in total variation from $j$ independent draws with probabilities $w_u/\lambda_m$, uniformly for $1\le j\le b_0\log m$. The unconditional comparison with independent Bernoulli labels costs $o(\lambda_m^j/j!)$. In the latter model the ordered labels conditioned on their number are independent draws with weights proportional to $w_u/(1-w_u)$ conditioned on distinctness. The probability of a repeated draw is $O(j^2\max w_u/\lambda_m)=o(1)$ and changing the sampling weights back to $w_u$ costs $O(j\max w_u)=o(1)$.

In particular, for one such draw, use the representative $1\le x<p$. The pair $(p/P,x/p)$ converges in law to independent coordinates with densities $1/(s\log2)$ on $1\le s\le2$ and one on $[0,1]$. For fixed $1\le l<u\le2$ and $0\le v<w\le1$, each prime $lP\le p<uP$ has $(w-v)p+o(p)$ eligible representatives in $[vp,wp)$, uniformly by the bound for low orders. Partial summation gives the normalized weight of the rectangle tending to $(w-v)\log(u/l)/\log2$. The same description holds jointly for all the observed hits conditional on their number being the fixed value $j$.

As a finite check of the separating polynomial in (4), take the labels $(11,2),(11,9),(13,2)$. The binary polynomials $T^7+T^5+T^4+1$ and $T^6+T^3+T^2+T$ each take value one at the first label. They vanish at the second and third labels respectively, and their product therefore has evaluations $(1,0,0)$. At width 18 exact convolution of the binary endpoint law fills all $11^2\cdot13=1573$ residues. The three-word probability is $3646885703/9007199254740992$, obtained by cubing and summing the endpoint multiplicities before dividing by $8^{18}$. This checks the repeated-prime construction at finite size.

## Frequencies supported entirely at one prime

For fixed $k$ distinct eligible multipliers at a common prime, the sharp uniform bound on the largest nontrivial Fourier coefficient is $2^{-m/k+o_k(m)}$. This identifies the role of torsion ratios in slowing Fourier decay. For $k=2$ the exact answer is $2^{-(1-1/r)m+o(m)}$, uniformly for $r=\mathop{\rm ord}(y/x)$. When $r\le p^{1/40}$, split into classes modulo $r$ as in the interpolation argument. At most one class can give an identically zero phase, and a character can be chosen to annihilate exactly one. Every remaining class satisfies the scalar theorem at every nonzero harmonic, so the clipped logarithm used in (2) averages to $-\log2+o(1)$ uniformly over these classes. If $r>p^{1/40}$ the same argument applies to the original two-base sum and $1/r=o(1)$. Thus, by the cube and Parseval identity leading to (3), the triple coincidence excess over $p^{-4}$ has size $4^{-(1-1/r)m+o(m)}$.

For general fixed $k\ge2$, keep the active coordinates of a nontrivial character. Choose a positive $\epsilon$ from a finite list depending only on $k$ so that none of the pairwise ratio orders belongs to $(p^\epsilon,p^{2k\epsilon}]$. Indeed take $\binom k2+1$ successive disjoint intervals with exponents growing by the factor $2k$, with all upper endpoints below $1/(100k)$. Join indices whose ratio order is at most $p^\epsilon$, and choose a spanning forest of this graph. The least common multiple $R$ of its edge orders is at most $p^{(k-1)\epsilon}$, with $R=1$ allowed. Within a component all ratios have order dividing $R$. Between components the ratio orders exceed $p^{2k\epsilon}$.

On each residue class $j=l+Ru$, the field phase is a sum over components $C$ with base $x_C^R$ and coefficient $c_C(l)=\sum_{i\in C}a_i x_i^l$, where $x_C$ is any representative multiplier of $C$. Discard components with zero coefficient. All remaining bases and cross-ratios have order greater than $p^\epsilon$ after raising to the power $R$, and the lengths are at least $\lfloor m/R\rfloor>p^\epsilon$. If at least one component remains, Bourgain's Theorem 3.2 at each nonzero harmonic, followed by the clipped-log argument in (2), gives mean $-\log2+o_k(1)$ for the log modulus of the digit factor on that class. When all the components vanish the log modulus is zero.

For a component of size $d$, its sequence $c_C(l)$ cannot have $d$ consecutive zeros. The corresponding $d$ equations have a Vandermonde determinant times nonzero powers of the distinct bases. Moreover its zero indicator is periodic modulo $R$ since multiplication by $x_C^R$ shifts $l$ by $R$. At least a fraction $1/d\ge1/k$ of the residue classes therefore survive. The cumulative rounding loss from incomplete residue classes is $O(R)=o(m)$, proving the asserted upper bound. To attain its exponent, take a prime $p\equiv1\pmod k$, its $`k`$th roots of unity and all their products with a primitive root $x$. These $k$ labels are eligible for large $p$, since each has order at least $(p-1)/k$. For the all-ones character the phase vanishes except on multiples of $k$, where the scalar estimate shows mean $-\log2+o(1)$. Taking $m=\lfloor p^{1/3}\rfloor$ ensures $m^3\le p<2m^3$ for large $p$. This realizes the exponent $1/k$.
