# An Abel average predicts the last power coset

## A statistic with no unknown exceptional set

Let $n$ be large, $X=2^n$, $b=\lfloor n^{1/4}\rfloor$. For each prime $`X/2<p\le X`$ use all pairs $q,x$ with

* $q$ a prime divisor of $p-1$ and $\sqrt n\le\ell=\ln q\le2\sqrt n$,
* $`x\in\mathbb F_p^\times`$ of order at least $n$ with **one binary collision** in the first $b$ positions. This means $`|Y_b|<2^b`$ for $`Y_m=\sum_{i=0}^{m-1}\{0,x^i\}`$.

For each of the $q$ multiplicative cosets $C$ of $`(\mathbb F_p^\times)^q`$ let $`\tau_C`$ be the first $m$ with $`Y_m\cap C\ne\varnothing`$. Write $`\tau=\max_C\tau_C`$ and $`P_m=q^{-1}\#\{C:\tau_C\le m\}`$. Set $`Y_0=\{0\}`$ and evaluate the Abel average

```math
 \boxed{\displaystyle
     A=(1-r)\sum_{m\ge0}r^m P_m
       =\frac1q\sum_C r^{\tau_C},\qquad r=e^{-1/\ell}.}                \tag{1}
```

The equality follows by summing geometric tails. All hitting times are at most $p-1$ because addition of $`\{0,x^i\}`$ increases the size of any nonempty proper subset of $`\mathbb F_p`$ by at least one.

For each prime take the maximum of $-\ln A$ over the eligible pairs and separately the maximum of $\tau/\ell$, using zero for an empty list. Order the primes from largest to smallest for each statistic separately. Let $`U_n,V_n`$ be the respective values at position $`\lceil\pi_n/n\rceil`$, where $`\pi_n`$ counts the primes in the interval. Thus no prior identification of good primes enters either statistic.

**Theorem.** There is an absolute implied constant such that

```math
        \boxed{\displaystyle
                0\le V_n-U_n\ll\frac1{\ln n}.}                        \tag{2}
```

More precisely let $s(\alpha)$ be the limiting log count per position of binary words at a nontorsion algebraic unit $\alpha$, counting distinct values. Write $`s_b`$ for the least such rate among units satisfying a nonzero signed relation of length at most $b$, with coefficients in $`\{-1,0,1\}`$. Then

```math
 \begin{aligned}
 U_n&=1/s_b+O(n^{-1/4}\ln^4 n),
 \\ V_n&=1/s_b+O(1/\ln n).
 \end{aligned} \tag{3}
```

If $`s_b\le(\ln2)/136`$ the second error improves to $O(n^{-1/6}(\ln n)^{10/3})$. In this range both errors are summable on dyadic $n$.

Both statistics converge in the extended reals to $`1/\inf_\alpha s(\alpha)`$. In particular, uniform exponential growth of ordinary subset sums is equivalent to the following assertion using only the finite groups above.

> There is a constant $a>0$ such that for arbitrarily large $n$, at fewer than $`\lceil\pi_n/n\rceil`$ primes is there an eligible pair with $`A<a`$.

The assertion remains open. The content of (2) is that the averaging can be reversed even for a target of mass $1/q$. Without further structure one could postpone one target arbitrarily while keeping (1) large.

## Which units can occur

Trim the signed difference giving a collision and factor over the integers. Since $x\ne0$, one irreducible factor vanishes at $x$. Its ends have modulus one. A cyclotomic factor of degree below $b$ has order at most $`2b^2<n`$ by $\varphi(j)^2\ge j/2$, so cannot work. Thus $x$ is a reduction of a nontorsion algebraic unit $\alpha$ of degree $d\le b$. There are at most $`b\,3^b`$ possible units and $H=\ln M(\alpha)\le\ln(b)/2$ by Jensen and the coefficient norm of the signed word. Use this list with cost $W=4b$ in the [family estimate (3)](all-intervals-of-power-cosets-from-additive-doubling.md#a-version-for-families-of-lifts). Its discriminant deletion ensures a degree-one place and its other deletions allow the indexing by $x^j$ at every eligible reduction.

Put $`S_m^*=\ln|Y_m(\alpha)|`$. Subadditivity gives $`s=s(\alpha)=\inf_m S_m^*/m`$. Uniformly,

```math
       ms\le S_m^*\le ms+O(d\ln(2m)),\qquad
       \min(H,u)\le s\le H,\qquad u=(\ln2)/68.                       \tag{4}
```

To prove the first estimate consider pairs $`a,c\in Y_m(\alpha)`$ giving the same $a+\alpha^m c$. The difference of any two possible values of $c$ has magnitude at most $2m$ in every embedding. Inside the unit circle use $c$ directly, outside use the difference of the first terms divided by $\alpha^m$. Distinct algebraic integers have sup distance at least one over the embeddings by the norm. Packing in the product of real lines and complex planes gives at most $(1+4m)^d$ choices, with $a$ determined by $c$. Hence $`S_{2m}^*\ge 2S_m^*-d\ln(1+4m)`$. Iterate on doubles and divide by length to obtain the upper error in (4).

For the bound $s\le H$, scale each coordinate at a conjugate $z$ by $`\max(1,|z|)^{-m}`$. The coordinate bounds are $m$ and separation is at least $e^{-mH/d}$ by the norm. Packing gives $`S_m^*\le mH+d\ln(1+2m)`$. The same proof gives $mH+d\ln(1+4m)$ for the log size of $`Y_m(\alpha)+Y_m(\alpha)`$.

For the lower bound in (4), fix $\alpha,m$ and reduce at a sufficiently large completely split prime of its splitting field. Avoid primes dividing the norms of $\alpha^i-1$ through $m$, and the nonzero resultants of the minimal polynomial with **all other** monic irreducible unit polynomials of degree at most $m$ and log measure at most $u$. This list is finite by the coefficient bounds. Such primes exist by the [prime ideal theorem](../2026-12-20/prime-ideal-counts-at-exponential-degrees.md) in the fixed splitting field. If $`S_m^*\le um`$, the [one-in-sixty-eight bound](../2026-12-19/the-original-binary-count-at-the-one-in-sixty-eight-cutoff.md#a-bound-at-every-prime) gives a lift with log measure at most $`S_m^*/m`$ whose minimal polynomial must be that of $\alpha$. This proves (4) for every nontorsion unit. The [degree lower bound](../2026-12-21/the-second-term-in-the-fourth-root-bound.md) gives $s\gg 1/\ln^3 n$ on our list.

## The Abelian estimate for a typical target

All subsequent individual estimates hold simultaneously outside $O(X\exp(-(\ln n)^2))$ rational primes. We only need $m=O(\sqrt n\ln^3 n)$, so $`S_m^*\le m\ln2=o(n)`$ and the native count is preserved by the [norm deletions](all-intervals-of-power-cosets-from-additive-doubling.md#reduction-and-multiplicative-energy).

For $`N=|Y_m|-1`$ let $`N_C`$ count distinct sums in coset $C$. If $`\ln N\ge\ell+C_0 b`$ for a sufficiently large absolute $`C_0`$, then

```math
                          P_m\ge 1-e^{-b}.                           \tag{5}
```

Here is a proof with no union over targets. Sample degree-one places of $`\mathbb Q(\alpha,\mu_q)`$ as in the [two-test argument](all-intervals-of-power-cosets-from-additive-doubling.md#only-two-splitting-tests-per-fourier-term), now without conditioning. For two nonzero native values their quotient is either torsion or has height $O(n^3)$ and cannot be a $`q`$th power by the height lower bound. For each value at most $2d^2$ partners give torsion. Otherwise the probability of equal labels is $q^{-1}(1+O(X^{-1/50}))$ by the single radical test. Expanding the squares gives

```math
          \mathbb E\sum_C(N_C-N/q)^2
               \ll d^2N+X^{-1/50}N^2/q .
```

Every missing coset contributes $(N/q)^2$. Thus failure of (5) has probability $O(e^b(d^2q/N+X^{-1/50}))$. Converting this probability to primes costs the factor $O(Xd/(nq))$ as in the family estimate. Summing over $q$ with $\sum 1/q\ll n$, over widths and the $b3^b$ candidates proves (5).

By (4), choose a sufficiently large absolute $K$ and let

```math
          m_-=\left\lfloor\frac{\ell-Kb\ln n}{s}\right\rfloor,\qquad
          m_+=\left\lceil\frac{\ell+Kb}{s}\right\rceil .
```

Then $`P_{m_-}\le e^{-b}`$ by counting and $`P_{m_+}\ge1-e^{-b}`$ by (5). From (1),

```math
 (1-e^{-b})e^{-m_+/\ell}\le A\le e^{-b}+e^{-m_-/\ell}.
```

Since $1/s\ll\ln^3 n$, the additive $e^{-b}$ is negligible even relative to the main term. Taking logs gives the individual estimate

```math
                  -\ln A=\frac1s+O(n^{-1/4}\ln^4 n).                 \tag{6}
```

## The Tauberian step for the last target

Always $-\ln A\le\tau/\ell$. To go back, we prove the individual bounds

```math
 \boxed{\displaystyle
   \frac{\tau}{\ell}\le
      \begin{cases}
       1/s+O(n^{-1/6}(\ln n)^{10/3}), & H\le u,
       \\ 1/s+O(1/\ln n),& u\lt H<0.4,
       \\ 2/0.34+o(1),& H\ge0.4 .
      \end{cases}}                                                   \tag{7}
```

The last line is strictly below $`1/s_b`$ for large $n$. Indeed the [degree-ten example in Smyth's survey](https://webhomes.maths.ed.ac.uk/~chris/papers/Smyth240707.pdf#page=2) gives $`s_b\le H_{\rm example}<0.163`$ by (4) and its signed polynomial.

**Small log measure.** Here $s=H$. Take $`m=\lceil(\ell+K_1(n\ln n)^{1/3})/s\rceil`$. With $`S=\ln(|Y_m|-1)`$, (4) gives $S\sim\ell$ and $`S-\ell\ge K_1(n\ln n)^{1/3}-1`$. The sumset bound after (4) gives $`G=\ln(|Y_m+Y_m|/|Y_m|)=O(b\ln n)`$. Thus the [interval theorem (3)](all-intervals-of-power-cosets-from-additive-doubling.md#a-version-for-families-of-lifts) applies with $R=1$, $B=\ell$, $L\le2G+O(\ln n)$, and $W=4b$, on taking $`K_1`$ sufficiently large. Indeed $S\ell/n=O(1)$. Every target occurs by $m$. Dividing by $\ell$ and using $1/s\ll\ln^3 n$ gives the first line.

**Intermediate log measure.** Take $`m=\lceil(\ell+K_2\sqrt n/\ln n)/s\rceil`$. We have $s\ge u$, so $m=O(\sqrt n)$, with an absolute bound independent of the fixed $`K_2`$ for all sufficiently large $n$. Here the multiplicative energy excess $L$ in the interval theorem satisfies

```math
                               L\ll\sqrt n/\ln n.                    \tag{8}
```

Indeed every product $w$ of two nonzero native readings has log absolute norm at most $2mH+2d\ln m=O(\sqrt n)$. Its principal ideal has at most $\exp(O(\sqrt n/\ln n))$ ideal divisors. For prime ideals of norm at most $n^{1/8}$ there are at most $d n^{1/8}$ possibilities, each with $O(\sqrt n+1)$ possible exponents. The sum of exponents above this cutoff is $O(\sqrt n/\ln n)$, so these contribute at most two to the power of that sum.

For each ideal divisor, any two readings generating it have ratio a unit of height $O(n^3)$. The logs of absolute values of these units lie in archimedean dimension at most $d$. The [height packing bound](all-intervals-of-power-cosets-from-additive-doubling.md#counting-the-tuples-that-survive-centering) gives at most $\exp(O(d\ln n))$ such units. Thus the maximum number of ordered representations of a product is $\exp(O(\sqrt n/\ln n))$. Multiply by the number of ordered pairs to get (8). Now $S\sim\ell$ and $`S-\ell\ge K_2\sqrt n/\ln n-1`$. The same interval theorem gives every singleton for sufficiently large $`K_2`$, proving the second line.

**Large log measure.** The [Gaussian collision estimate (7)](../2026-12-18/an-early-return-in-one-pair-of-ordinary-binary-words.md#two-rates-with-different-degree-cutoffs) gives $s\ge I(0.4)>0.34$, since collision probability is at least the reciprocal of the support size. At width $`m=\lceil(2\ell+K_3 b)/s\rceil`$ use the separate singleton estimate $S\ge2\ell+C W$ in the family theorem. This proves the last line.

## Reaching the required fraction of primes

For the upper bounds in (3), the fraction of discarded primes is $o(1/n)$, so (6) and (7) suffice. When $`s_b\le u/2`$ the latter two lines of (7) stay strictly below $`1/s_b`$ by (4). For lower bounds choose one minimizing unit in the list at $b$. We show it occurs at $`\gg\pi_n/b`$ primes with a suitable $q$. It is important here that the field can vary with $n$.

Let $F=\mathbb Q(\alpha)$ and sample its degree-one places of rational prime norm in $(X/2,X]$. Count divisors $q$ as above of $p-1$ by the variable $Z$. The minimal polynomial discriminant has log absolute value $O(b\ln(2b))=o(\sqrt n)$ by Hadamard. Thus all the primes $q$ used here are unramified in $F$. For $l=q$ or $q q'$ with distinct primes in the range, $`[F(\mu_l):F]=\varphi(l)`$. In the first step this follows from total ramification in the prime cyclotomic field. For the second, adjoining the first roots of unity preserves unramifiedness at the second prime. A degree-one place splits completely precisely when $l\mid p-1$. Degrees and log discriminants are $X^{o(1)}$ by the tower formula with $T^l-1$.

The [uniform prime ideal count](../2026-12-20/prime-ideal-counts-at-exponential-degrees.md) in these fields gives probabilities $(1+O(X^{-1/50}))/\varphi(l)$. Partial summation of the ordinary prime number theorem gives $`\sum_q 1/(q-1)=\ln 2+o(1)`$ over the indicated range. Consequently

```math
              \mathbb E Z=\ln2+o(1),\qquad
              \mathbb E Z^2=\ln2+(\ln2)^2+o(1).
```

Cauchy–Schwarz gives a positive fraction of the places, hence $`\gg\pi_n/d`$ distinct rational primes. Exclude the previous bad primes and the polynomially many divisors of the nonzero norms of $\alpha^j-1$ through $j=n$. The latter log norms are at most $d\ln2+nH$. Each remaining reduction is eligible since the signed relation reduces to a binary collision. This supplies more than $`\lceil\pi_n/n\rceil`$ primes, and (6) gives the lower bound for $`U_n`$. The pointwise comparison $-\ln A\le\tau/\ell$ gives $`U_n\le V_n`$, finishing (2) and (3).

Finally $`s_b`$ decreases to $`\inf_\alpha s(\alpha)`$, since every unit with rate below $\ln 2$ has a binary collision at some finite width. By (4) this infimum is positive exactly when the positive log measures have a uniform gap. The [ordinary minimum argument](../2026-12-19/a-single-power-and-a-tauberian-bound-for-the-minimum-ordinary-support.md#lifting-the-counts-and-comparing-widths) gives the equivalence with uniform exponential growth. In fact the forward implication from the gap follows at once from the one-in-sixty-eight bound, and in the opposite direction a fixed small unit has reductions at arbitrarily large bit lengths of order at least $n$ with log count at most $`nH+O_\alpha(\ln n)`$ by the same prime count and packing. This proves the claimed finite-group test.
