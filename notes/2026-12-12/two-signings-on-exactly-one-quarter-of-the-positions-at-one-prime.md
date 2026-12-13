# Two signings on exactly one quarter of the positions at one prime

Let $m$ run through the multiples of eight. Choose a uniform prime $p\in[2^{m-1},2^m)$ and independently choose exactly $m/4$ distinct positions $J$ uniformly from $[0,m)$. At each chosen position take two independent fair signs $\epsilon_i,\eta_i$. Let $Q_m$ be the probability of a common zero in the following test:

```math
 \exists x\in\mathbb F_p^\times,\quad \mathop{\mathrm{ord}}_p(x)>m^{4/3},\qquad
      \sum_{i\in J}\epsilon_i x^i=\sum_{i\in J}\eta_i x^i=0\pmod p .
```

Lehmer's conjecture is equivalent to $Q_m\le e^{-cm}$ for some absolute $c>0$ at all sufficiently large such widths. Each signing compares two ordinary disjoint subset sums. Equivalently, independently assign each of the $m/4$ positions one of two colors and one sign; require the signed sum in each color to vanish at the same $x$. To see the equivalence, partition by whether $\epsilon_i=\eta_i$, and add and subtract the displayed sums in odd characteristic.

There is a version involving only ordinary subsets of equal size. At width $m=32j$, draw four uniformly random pairwise disjoint labeled sets $A,B,C,D$ of $2j$ positions each. The two subset-sum equalities $A(x)=B(x)$ and $C(x)=D(x)$ at one eligible multiplier also have width-exponentially small probability exactly when Lehmer's conjecture holds. Here $A(x)=\sum_{i\in A}x^i$ and similarly for the other sets. Both the sizes and disjointness are exact at every width.

At a fixed nontorsion unit $\alpha$ of sufficiently small logarithmic Mahler measure $H$, the exact-layer probability that both signs return has a width exponent $2H+O(e^{-c_0/H})$, with absolute constants. The width limit is taken separately for each unit. The use of exactly $m/4$ sites with $m$ divisible by eight guarantees an even size.

## Which exact weights can be joined

Let $W$ consist of zero and the sizes of supports of all nonzero signed polynomials with coefficients in $`\{-1,0,1\}`$ vanishing at $\alpha$. By placing two relations on disjoint consecutive blocks, $W$ is closed under addition. If there is any such relation $D$ of weight $w$, remove its initial monomial. Its degree $b$ is positive. The relation $D\pm X^bD$, with sign chosen to cancel the shared endpoint, has weight $2w-2$. Therefore $g=\gcd(W)$ divides both $w$ and $2w-2$, and $g\mid2$. For $H<\log2$ a relation exists by the native binary endpoint count.

Fix any positive $k_0\in W$. The attainable residues of $W$ modulo $k_0$ form a subgroup of the finite cyclic group; this follows by adding any element until zero recurs. They are exactly the multiples of $g$ modulo $k_0$. For each such residue $i$, fix one returning signed block with weight $j_i$ in that residue, using the empty block for zero. For any sufficiently large even $k$, the needed residue has a representative and $k-j_i$ is a nonnegative multiple of $k_0$. The lengths and weights of these finitely many auxiliary blocks may depend on the source and $k_0$.

## Counting at a prescribed even weight

Write $\theta=1/4$ and $s_J$ for the fraction of signings on $J$ returning at $\alpha$. For every $v$ in a fixed compact interval around $\theta$ inside $(0,1/2)$, on $n$ sites with independent occupancy probability $v$ we have

```math
 \mathbb E_v s_J\ge e^{-nH-O_\alpha(\log(2n))},\qquad
 \mathbb E_v s_J^2\le e^{-2nH+C nH e^{-c_1/H}}.                       \qquad (1)
```

The first inequality uses the disagreement of two independent Bernoulli-$`b`$ words, $2b(1-b)=v$, and the bound on the number of native endpoints. The second uses the binomial truncation with $r$ nearest $1/(2H)$ and cutoff $\lfloor vr/2\rfloor$. The Chernoff and Gaussian exponents there are bounded away from zero over the chosen compact interval. [Biased first and second moments](how-many-positions-remain-when-returning-signs-are-abundant.md#the-exact-count-on-the-lower-density-side)

Let $a_m$ be the mean of $s_J^2$ on the exact weight $k=\theta m$. By (1) at $v=\theta$ and the lower bound $\Pr_\theta(|J|=k)\gg m^{-1/2}$, we have $`a_m\ll\sqrt m\,e^{-2mH+C mH e^{-c_1/H}}`$.

For the opposite estimate put $\eta=e^{-c_1/(4H)}$ and $v=\theta+3\eta$, taking $H$ sufficiently small. By (1) and Paley–Zygmund, the event $s_J\ge\tfrac12\mathbb E_v s_J$ has probability at least $e^{-C nH e^{-c_1/H}-O_\alpha(\log(2n))}$. The probability that the weight differs from $vn$ by more than $\eta n$ is at most $2e^{-2\eta^2 n}$. Consequently, for all sufficiently large $n$ one weight $k_0$ with $|k_0/n-v|\le\eta$ has a family $\mathcal B$ of masks satisfying

```math
   |\mathcal B|\ge e^{n(h(v)-C'\eta)},\qquad
                  s_J\ge e^{-n(H+\eta)}\quad(J\in\mathcal B).
```

Indeed on the weight interval each mask has biased probability at most $\exp[-n h(v)+O(n\eta)]$; dividing by the number of possible weights costs at most $n+1$. Here $h$ is binary entropy in nats. Fix one such $n,k_0$ and family for this source. In particular $k_0\in W$ and $k_0/n\in[\theta+2\eta,\theta+4\eta]$.

For any large $m\in8\mathbb N$, use the residue of its even weight $k=m/4$ and take $L=(k-j_i)/k_0$ successive blocks independently from $\mathcal B$. Append the fixed auxiliary block for $i$, then pad the mask with zeros. These fit for every sufficiently large $m$ since $Ln/m\to\theta/(k_0/n)<1$ and the auxiliary lengths are bounded at this fixed source and $n$. The resulting masks are all distinct, have exact weight $k$, and have $s_J\ge 2^{-j_i}e^{-Ln(H+\eta)}$ by concatenating returning signings. Dividing their contribution to the second moment by $\binom m k\le e^{m h(\theta)}$ gives

```math
   \liminf_{m\in8\mathbb N,\ m\to\infty} \frac1m\log a_m
     \ \ge\ -h(\theta)
      +\frac{\theta}{k_0/n}\big(h(v)-C'\eta-2(H+\eta)\big)
     \ \ge\ -2H-C''\eta .
```

The constants are absolute because the densities stay in a fixed compact subinterval of $(0,1/2)$. The unnormalized counts $\binom m k a_m$ are supermultiplicative along $m\in8\mathbb N$ by concatenation. They are positive on all sufficiently large such widths by the construction. Subadditivity of the negative logarithm and $m^{-1}\log\binom m k\to h(\theta)$ prove existence of the exponent. Together these estimates give

```math
        2H-C H e^{-c_1/H}\ \le\lim_{m\in8\mathbb N,\ m\to\infty}
             -\frac1m\log a_m\ \le\ 2H+C''e^{-c_1/(4H)} .
```

## Transfer to the prime test

Expose the support and the first signing. After removing a monomial, its polynomial has degree below $m$ and leading and constant coefficients $\pm1$. Every irreducible factor is therefore an algebraic unit after normalizing its leading sign. At large widths no cyclotomic factor gives an eligible root: the order of such a root divides its cyclotomic index, and $\varphi(j)>m$ for every $j>m^{4/3}$ once $m$ is sufficiently large. For the latter elementary estimate use $\varphi(j)\gg_\epsilon j^{1-\epsilon}$ with any fixed $\epsilon<1/4$, or use the stronger usual lower bound. There are at most $m$ remaining rational factors.

If Lehmer's gap holds, let $h_0>0$ be a common lower bound on their log measures. The probability of the second signing vanishing at a fixed one of those factors, conditional on the first signing and the support, is at most $e^{-c(h_0)|J|}$. Indeed signs are a translated and doubled fair binary sum, and the arbitrary-mask maximum-atom bound with $r=1$ gives this uniformly in the degree and spacing of the sites: its scalar exponent is at least $\log(D_{1/2}/D_{e^{-h_0}/2})>0$. Union over the candidate factors gives a bound $m e^{-c(h_0)m/4}$. [Arbitrary-mask estimate, equation (3)](../../solved-conjectures/research/lehmer-mahler-measure/what-one-slow-binary-endpoint-costs-on-every-subset-of-its-sites.md#a-finite-bound-retaining-the-rank-in-each-arithmetic-progression)

If a factor $F$ of the first signing does not divide the second polynomial $V$, each prime where they share a scalar root divides their nonzero integral resultant. The sum of the log absolute resultants over these $F$ is $O(m\log(2m))$: individually the norm bound is $m^{\deg F} M(F)^{m-1}$, their degrees sum to at most $m$, and their measures multiply to at most the measure of the first polynomial, at most $\sqrt m$. Averaging over $m$-bit primes bounds the probability of such an accidental root by $O(m\log(2m)2^{-m})$. This proves exponential decay under the gap.

Conversely, fix any nontorsion unit of sufficiently small log measure $H$. A positive fraction, depending on the unit, of the $m$-bit primes have a scalar root of its minimal polynomial of order exceeding $m^{4/3}$ at every sufficiently large width. This follows from the fixed number field prime ideal theorem for degree-one primes, after charging small orders to the norms of $\alpha^j-1$ for $j\le m^{4/3}$. For each such prime any pair of native returns at that unit succeeds in the prime test. Independence gives $Q_m\gg_\alpha a_m$. Thus any $H\to0$ sequence would force $-m^{-1}\log Q_m\to0$ along the multiples of eight. Existence of a positive exponential rate in this explicit finite-group test remains open. [Degree-one prime count and order cutoff](three-ordinary-subset-sums-at-one-random-prime.md#three-estimates-for-the-probability)

## A finite probability bound before taking a gap

Let $h_m$ be the minimum log Mahler measure of a nontorsion algebraic unit of degree at most $m$. For every fixed $0<\epsilon<1$, there are $C_\epsilon,c_\epsilon>0$ such that both prime tests above satisfy

```math
  Q_m\le C_\epsilon m^{C_\epsilon}
      \left(e^{-2(1-\epsilon)m h_m}+e^{-c_\epsilon m}\right).
```

For the balanced test use its own permitted widths and its own success probability on the left. In particular both probabilities are unconditionally bounded by $\exp[-c m(\log\log m/\log m)^3]$ for large widths, using the degree-dependent lower bound on Mahler measure. Replacing this vanishing factor in the exponent by a positive constant is the outstanding step. [Dobrowolski's bound and a proof by Cantor and Straus](https://matwbn.icm.edu.pl/ksiazki/aa/aa42/aa4219.pdf)

Here is how the count of candidate factors enters. For any fixed low-measure cutoff, the number in degree $d$ is at most $\exp[O(d/\log(2d))]$. A specified monic candidate $F$ of degree $d$ conditions both signs through the same support: native vanishing implies $F\bmod2$ divides its indicator polynomial. Under independent occupancy $1/4$, the high $m-d$ indicator bits determine the low $d$ bits uniquely when this divisibility holds. Their probability is at most $(3/4)^d$. Passing to the exact layer costs $O(\sqrt m)$. [Bounded-measure polynomial count](../2026-12-11/bounded-mahler-polynomial-count-for-the-prime-stride-proof.md)

Put $a=\log(4/3)$ and choose a small $b>0$ with $(1-b)^2\ge1-\epsilon$. In addition to the parity bound, (1) gives a bound $O(\sqrt m)e^{-2(1-b)mH}$ for each $F$ of log measure $H$ below a sufficiently small fixed cutoff. The minimum of these two bounds is at most their weighted geometric mean, which is $O(\sqrt m)\exp[-ba d-2(1-b)^2mH]$. The factor $e^{-bad}$ sums against the catalogue in every degree with a bounded total depending only on $b$ and the cutoff. All factors above the cutoff together have probability $m e^{-c_\epsilon m}$ by exposing the first signing and using the prescribed-mask estimate on the second. Adding accidental primes gives the displayed inequality. Conditioning on equal label counts changes it by a polynomial factor. This use of the parity condition preserves the leading coefficient two in front of small $h_m$.

## Four disjoint subsets of exactly the same size

Label each occupied position in the two-color description as $A,B,C,D$ according to its color and sign, so the return equations become $A(\alpha)=B(\alpha)$ and $C(\alpha)=D(\alpha)$. With $k=m/4$ occupied sites there are $T_m=\binom m k 4^k$ equiprobable configurations before imposing equal sizes. The balance event of $k/4$ sites of each label has probability $b_m=k!/(4^k((k/4)!)^4)$, which is polynomially small in $m$ when $4\mid k$. Denote by $a_m^{\rm bal}$ the native return probability conditional on balance.

At width $n=8j$ one type of four label counts contains at least $T_n a_n/(n+1)^4$ successful configurations by pigeonhole. Take four independent choices from this same family. Cycle the labels by the permutation $A\mapsto C\mapsto B\mapsto D\mapsto A$ zero, one, two and three times respectively, then concatenate the four blocks. Each permutation preserves the two equalities, including a possible interchange of their sides. Each label occurs exactly $n/4$ times in the full word. The construction is injective since the block endpoints and applied permutations are fixed. Thus for $m=4n=32j$,

```math
  \frac{(T_n a_n/(n+1)^4)^4}{T_m}
      \le a_m^{\rm bal}\le \frac{a_m}{b_m}.
```

Stirling's bounds give $\log T_{4n}=4\log T_n+O(\log n)$. Consequently the balanced native exponent at $m=32j$ equals the preceding exact-layer exponent at $n=8j$ for each sufficiently small fixed source. Under a uniform Mahler gap, imposing balance in the prime test costs at most $1/b_m$. Conversely the fixed-source lower bound at a positive fraction of primes applies to every balanced native solution. This proves the stated equivalence with four disjoint equal-sized sets.

For a finite balanced example, take $m=32$, $p=2263569983$ and $x=1313$. The integer $p=x^3-x-1$ is prime and the multiplicative order of $x$ is $1131784991$. The disjoint sets $`A=\{0,4\}`$, $`B=\{2,3\}`$, $`C=\{5,9\}`$, $`D=\{7,8\}`$ give common residues $1725283$ for the first pair and $6902444$ for the second. Algebraically the first difference is $(T-1)(T^3-T-1)$ and the second is its translate by five positions. In a separate exhaustive check of the two-sign experiment at $m=16$, exactly $12$ out of the $1820$ four-position masks had a signing vanishing at the golden ratio. Each had exactly two such signings. Both scalar roots $1391,31381$ modulo $32771$ reproduced the return set on every mask, giving a two-sign probability of $3/29120$ at either specified root.

The fixed-distance graph of the binary cube gives a subsequent comparison directly at every prime, with an upper bound of $2H$ on the native exponent for every sufficiently small fixed source. The rank estimate also sharpens the finite factor search. [Prime-by-prime comparison](a-fixed-distance-cube-bound-for-balanced-subset-sums-at-each-prime.md) · [Degree and log measure of the common factors](which-degrees-can-account-for-a-slow-four-subset-prime-return.md)
