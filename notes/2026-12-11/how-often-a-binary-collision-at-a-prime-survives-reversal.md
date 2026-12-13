# How often a binary collision at a prime survives reversal

Let $n=\lfloor\log_2 p\rfloor$. Draw two independent uniform binary words of length $n$, let $W$ be their difference polynomial and put $K=1/\Pr(W(x)=0)$. Write $S_n(x)$ for the set of all their possible single-word sums. Reversing a word replaces its evaluation at $x$ by $x^{n-1}$ times its evaluation at $x^{-1}$. Consider the directly observable fraction
```math
              R=\Pr(W(x^{-1})=0\mid W(x)=0).
```

On a single set of primes of relative natural density one, the following statements hold for all $x$ of order greater than $n^2$. Write $D=\sqrt p/(\sqrt{\ln p}\ln\ln p)$.

1. If $K\le D$, then either $1-R\le Kp^{-1+o(1)}$ or $R\le Kp^{-0.71018+o(1)}$. In the first case, with conditional probability at least $1-Kp^{-1+o(1)}$, every contiguous interval of the difference word simultaneously gives the same zero/nonzero answer at $x$ and $x^{-1}$. The two cases here refer to the two labels in the proof. In particular, observing $p^{-0.21}\le R\le 1-p^{-0.49}$ implies $|S_n(x)|\ge K>D$ for sufficiently large $p$.
2. A **single** pair of binary words that agrees at $x$ and disagrees on reversal implies $|S_n(x)|\gg p^{0.40357}$, irrespective of how rarely that pair occurs. A family of primes of density $2/3$ has examples with $|S_n(x)|\ll p^{0.405686}$. Thus an exponent larger than $\log_2\theta=0.40568523\ldots$ is impossible here, where $\theta$ is the positive root of $T^3-T-1$.
3. On those cubic examples, $R=p^{-\gamma+o(1)}$ with $0.40538751<\gamma<0.40538753$. The two readings are detectably dependent even at the exponential scale. Their joint collision probability divided by the product of their two marginal collision probabilities grows as $p^{\delta+o(1)}$, where $0.00029370<\delta<0.00029371$.

## Passing from a modular zero to polynomial divisibility

The averaged inverse at $K\le D$ supplies a monic irreducible unit polynomial $P$ with $P(x)=0$ modulo $p$, degree below $n$, and Mahler measure below $38/25$. The eligible catalogue contains $\exp(O(n/\ln n))$ polynomials on the binary dyad. Cyclotomic labels are excluded at the stated order since $\varphi(j)<n$ implies $j<n^2$ for large $n$, whereas a modular root of $\Phi_j$ has order dividing $j$. [Averaged inverse and catalogue](the-half-width-threshold-for-two-readings-of-one-binary-word.md#a-sharp-one-third-threshold-for-the-original-multiplier)

For a length-at-most-$`n`$ signed polynomial $V$ with $P\nmid V$, its nonzero integer resultant has log absolute value at most $n\ln n+n\ln(38/25)$. A false modular zero at a root of $P$ charges a dyadic prime divisor of this integer. For each draw test both orientations of every contiguous interval of $W$, trimming its starting position. Summing over all intervals, orientations and catalogue entries gives expected total charge $\exp(O(n/\ln n))$ over the dyad. Markov's inequality, with threshold $2^{-n}\exp(A n/\ln n)$ for a sufficiently large fixed $A$, deletes $o(2^n/n)$ primes. At each remaining prime the probability of **any** false positive is $E\le p^{-1+o(1)}$. Native zeros always reduce to zero. This single exceptional event works for all the marked roots and has conditional probability at most $KE$ given $W(x)=0$.

Let $`P^*`$ be the monic reciprocal of $P$. If $`P=P^*`$, divisibility of every interval word by $P$ is invariant under its reversal, including for words with zeros at either end. This proves the first alternative. If $`P\ne P^*`$, successful readings in both directions imply $`PP^*\mid W`$ off the exceptional event. The next estimate bounds this native probability.

## A Gaussian bound for the joint native collision

Let $Q$ be any monic unit polynomial and $M=M(Q)$, allowing reducible $Q$. Write $\Theta(s)=\sum_{j\in\mathbb Z}e^{-sj^2}$ and take $s=15/16$. At any width $n$ we have
```math
 \Pr(Q\mid W)\le
 \left[\sqrt{s/\pi}\exp\!\left(\tfrac32(1/s-1)^2\right)
                   \Theta(sM^2)\right]^n .                            \tag{1}
```

Indeed take $|t|\le\pi$. Differentiation gives $\tan u\ge u+u^3/3$ for $0\le u<\pi/2$, hence $\cos^2(t/2)\le\exp(-t^2/4-t^4/96)$. Maximizing the quadratic in $t^2$ gives
```math
 \cos^2(t/2)\le e^{(3/2)(1/s-1)^2}e^{-t^2/(4s)} .
```
Poisson summation bounds the final Gaussian by $\sqrt{s/\pi}\sum_j e^{-sj^2}e^{ijt}$. This last Fourier series is positive. Integrate the product of the majorants over characters of the additive lattice $\mathbb Z[T]/Q$ to extract the zero coefficient. The sum over integer words in the relation lattice has mass at most $\Theta(sM^2)^{(n-\deg Q)_+}$ by the triangular Gaussian bound. The proof of that bound uses the integral cofactors and the outer factor of $Q$ on the circle and applies verbatim to a monic product. Since $\Theta\ge1$, this proves (1). [Triangular Gaussian bound and its proof](../../solved-conjectures/research/lehmer-mahler-measure/an-outer-factor-bound-for-signed-relations-and-dissociated-powers.md#a-triangular-gaussian-sum)

For $`Q=PP^*`$ we have $M=M(P)^2\ge\theta^2$ by Smyth's theorem. The negative binary logarithm of the bracket in (1) at $M=\theta^2$ exceeds $0.71018$. Since $2^n\asymp p$, adding $E$ and dividing by $1/K$ proves the second alternative. [Smyth's nonreciprocal bound](https://doi.org/10.1112/blms/3.2.169) · [Numerical enclosures with certified tails](verify_plastic_reversal_collisions.py)

## What one failure forces at the original multiplier

It suffices to consider $|S_n(x)|\le p^{9/20}$. On a density-one prime set the exact-partition sieve then supplies a marked unit $\alpha$ whose ordinary binary partition equals the modular partition on all words of width $n$. In the sieve the native support is at most twice the modular support before exact transfer, so the degree is at most $(9/20)n+O(1)$ by the independence of an initial power basis (a degree at least $n$ would give $2^n$ words). The order condition above excludes a cyclotomic label. A single failure forces the polynomial of $\alpha$ to be nonreciprocal, since a zero at $\alpha$ of a reciprocal minimal polynomial always gives the reversed modular zero. [Exact partition sieve](the-plastic-lower-bound-at-every-signed-two-site-multiplicative-relation.md#the-sharp-ordinary-support-bound-on-a-density-one-set-of-primes)

If $M(\alpha)>\theta$, the isolation theorem of Dixon and Dubickas gives $M(\alpha)>1.32497$. The finite Gaussian collision estimate on two groups of progressions gives, after dropping its nonnegative rank term,
```math
 \frac1n\log_2 |S_n(\alpha)|\ge
 \tfrac12\log_2\!\left(\Theta(1/2)/\Theta(M(\alpha)^4/2)\right)>0.40357.
```
Here the two groups come from the stabilized power field in the cited estimate, so it applies at every degree and width. [Dixon and Dubickas, Theorem 15](https://people.math.carleton.ca/~jdixon/Mahler.pdf#page=19) · [Finite Gaussian estimate, equation (3)](../../solved-conjectures/research/lehmer-mahler-measure/what-one-slow-binary-endpoint-costs-on-every-subset-of-its-sites.md#a-finite-bound-retaining-the-rank-in-each-arithmetic-progression)

In the equality case Smyth's classification gives, after conjugation and inversion, $\alpha^k=\pm\theta$ for some $k\ge1$. The relative degree is $k$ by the height identity and $M(\alpha)=M(\theta)$. Splitting the positions modulo $k$ therefore multiplies the lane support sizes. Reversal preserves cardinality under inversion, and complementing the odd bits preserves cardinality under sign change. At $\theta$, each length-$`m`$ lane has at least $\theta^m$ distinct sums. Indeed the interval $[0,(\theta-1)^{-1}]$ is covered by its two images $(I+b)/\theta$, $b=0,1$. Iterate and compare the lengths of the distinct translated copies. This proves the asserted lower bound also in the equality case. [Equality classification](https://cmuc.karlin.mff.cuni.cz/pdf/cmuc0404/dubickas.pdf#page=4)

## Counting both readings at the plastic number

Write $P=T^3-T-1$ and take a root $x$ modulo $p$. For all sufficiently large such primes, divisibility of the whole word by $P$ is the exact test for a modular return, since $n^3\theta^{n-1}<p$. Independently apply the same bound to the reversed word. Thus a simultaneous return is exactly divisibility by $`PP^*`$, while $W=P$ itself witnesses failure of reversal for large $p$. The cubic gives high-order roots on a prime set of density $2/3$, and its scalar support is $O(\theta^n)$ by its one expanding conjugate, two contracting conjugates, and discreteness of its order lattice. Each fixed-size box in the embedding space has bounded occupancy. [Prime density and cubic support](short-multiplicative-relations-between-two-bit-sums-force-ordinary-binary-growth.md#an-explicit-exponent-for-a-relation-between-the-first-two-sums)

For $Q=P$ or $`PP^*`$ read the difference digits from high to low in $\mathbb Z[T]/Q$. An edge takes $z$ to $Tz+c$ with weights $1,2,1$ for $c=-1,0,1$. If a prefix can still finish at zero, then at every expanding complex root $u$ its absolute value is at most $1/(|u|-1)$, by the geometric bound for the suffix. At contracting roots all reachable prefixes are bounded by $1/(1-|u|)$. The two squarefree polynomials have no unit-circle roots. The embedding bounds and discreteness give a finite set of possible returning states. The verifier prunes using certified expanding-root enclosures, then retains the reachable states with a directed path back to zero. A pruned state provably cannot belong to a return.

The resulting adjacency matrices have respectively 179 and 8,415 states. Each is strongly connected and the origin loop makes it primitive. If their Perron roots are $\lambda_1,\lambda_2$, the scalar and joint return probabilities are asymptotic to positive constants times $(\lambda_i/4)^n$. The verifier certifies
```math
 3.01951905264<\lambda_1<3.01951905266,\qquad
 2.27983790959<\lambda_2<2.27983790962 .
```
It applies the positive-vector bounds to $A^{223}\mathbf 1$ with exact integer arithmetic. Consequently $\gamma=\log_2(\lambda_1/\lambda_2)$, and equality of the two marginal collision laws by word reversal gives $\delta=\log_2(4\lambda_2/\lambda_1^2)$. As an independent finite-field check, at $p=9239$, $x=21$ direct enumeration of all $2^{13}$ words gives 298,184 ordered colliding pairs and 8,896 pairs surviving reversal, exactly the two matrix counts. [Reproduce the certificates](verify_plastic_reversal_collisions.py)

Reciprocal units of measure below $\sqrt2$, including Lehmer's degree-ten example, have $R=1$ at every sufficiently large reducing prime. The same fixed-degree norm argument applies to every word, and the support bound $O_\alpha(n^{\deg\alpha}M(\alpha)^n)$ puts these examples below $D$. The reversal alternatives thus leave the general reciprocal case open.
