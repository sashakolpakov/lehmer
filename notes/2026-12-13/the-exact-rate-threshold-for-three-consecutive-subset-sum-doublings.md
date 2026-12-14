# The exact rate threshold for three consecutive subset-sum doublings

Put $n=\lceil\log_2p\rceil$, and write $Y_m(x)$ for the number of distinct ordinary binary subset sums on $1,x,\ldots,x^{m-1}$ in $C_p$. For a nontorsion algebraic unit $\alpha$ write $h(\alpha)=\inf_{m\ge1}m^{-1}\ln Y_m(\alpha)$, using equality in $\mathbb Q(\alpha)$. By concatenation the infimum is the limit. Let $N_3(p)$ count multipliers of order above $\sqrt p$ with $Y_{2m}(x)>Y_m(x)^{3/2}$ at all three widths $m=n,2n,4n$. Then the following are equivalent:

1. Every nontorsion algebraic unit has $h(\alpha)\ge h_0=(\ln2)/6$.
2. For some fixed $D>0$, the lower limit of the proportions of primes $X<p\le2X$ with $N_3(p)>D\ln p$ equals zero.

In the first case $N_3(p)=0$ outside $O(X^{0.677})$ primes of every sufficiently large dyad. In the second alternative, a single unit with $h(\alpha)<h_0$ supplies $N_3(p)>D\ln p$ on a positive proportion of every sufficiently large dyad for **each** fixed $D$. Equality in the native rate floor belongs to the first case. Whether this explicit floor holds remains open.

At every retained prime a failure gives a monic irreducible reciprocal unit polynomial $P$, marked by $P(x)=0$, of degree $d<n$. Its root $\alpha$ satisfies

```math
 \begin{aligned}
  Y_{4n}(\alpha)&\le(1+O(1/n))Y_{4n}(x)<(1+O(1/n))p^{2/3},
  \\ 4n(h_0-h(\alpha))&\ge
       \ln\!\frac{2^{1/6}}{2(2^{1/6}-1)}-o(1)=1.522331\ldots-o(1),
  \\ (4n-d)(h_0-h(\alpha))&\ge d(\ln(3/2)-h_0)-O(1/n),
  \\ \ln M(\alpha)&\lt h_0+7.2\cdot10^{-8},\qquad M(\alpha)<1.12246213 .
 \end{aligned}                                                        \tag{1}
```

Thus $1<M(\alpha)<2^{1/6}$ is sufficient to produce failures through its native support rate, and the height ceiling for a source of any surviving failure is within $7.2\cdot10^{-8}$ in logarithmic units. The exact dividing quantity proved here is $h(\alpha)$.

## Sampling at the first width

The successive failures and $Y_{8n}(x)\le p$ imply

```math
         Y_n(x)\lt p^{8/27},\qquad Y_{2n}(x)\lt p^{4/9},\qquad Y_{4n}(x)\lt p^{2/3}.       \tag{2}
```

Use the first of these caps to identify candidate polynomials before using the last to estimate the support. For each of the at most two possible widths $n$ in the dyad take the difference $W$ of two independent fair words, conditioned to be a nonzero polynomial. With $M_1=(2X)^{8/27}$, the frequent-factor sampling lemma supplies a dyad-wide list of monic irreducible factors with $\Pr(P\mid W)\ge1/(4M_1)$. Outside $X^{16/27+o(1)}$ dyadic primes every marked input in (2) has some factor in this list.

Indeed the unconditioned modular return probability is at least $1/Y_n(x)$ and $\Pr(W=0)$ before conditioning is $2^{-n}$. At a common modular return, two independently sampled nonzero words assigned different integral factors force a prime divisor of the resultant of these factors. The averaged discriminant bound summed over prime-root pairs is $O(\ln(2n))$ for the product of the return probability and its excess over the largest individual marked factor probability. A mark at which every factor probability is less than $1/(4M_1)$ costs $\gg M_1^{-2}$. The factor $T$ cannot mark a nonzero input. The other factors are units since a trimmed signed word has both extreme coefficients of modulus one. A cyclotomic factor has order at most $2n^2$ by $\varphi(m)^2\ge m/2$ and cannot mark these inputs. [Frequent-factor sampling, equation (3)](../../research/lehmer-mahler-measure/counting-small-binary-supports-at-a-fixed-positive-exponent.md#a-short-list-of-factors-on-the-full-window)

Even the list bound $4nM_1$ gives a power saving in the next step since $8/27+2/3=26/27<1$. For the smaller exceptional count, let $H=\ln M(P)$ and $z=d/n$ for a nontorsion list member. The native fair collision rate is at most $w+o(1)$, where $w=(8/27)\ln2$, because divisibility by $P$ suffices for a return. Conditioning on all but the initial independent basis positions gives $z\le8/27+o(1)<1/3$. With $\Theta(t)=\sum_{j\in\mathbb Z}e^{-t j^2}$ put

```math
 C_r(H)=\ln\Theta(e^{2rH}/r),\qquad A_r(H)=[C_r(0)-C_r(H)]/r .
```

The finite Gaussian estimate at $r=3$ gives $A_3(H)+z C_3(H)\le w+o(1)$. Poisson summation gives $A_3(0.21)>0.2098>w$, hence $H<0.21$ by monotonicity. Smyth's nonreciprocal bound now makes $P$ reciprocal. For $H\le0.21$ we have $A_3(H)\ge H-0.000151$ and $C_3(H)\ge c_3-3H$, with $c_3=\tfrac12\ln(3\pi)>1.1215$. It follows that for sufficiently large $X$,

```math
      zH\le \frac{z(0.2056-1.1215z)}{1-3z}<0.0136 .
```

The last inequality follows from the negative discriminant of $1.1215z^2-0.2464z+0.0136$. The reciprocal polynomial count at fixed log-measure cap $H'$ is at most $\exp((H'/2+o(1))d)$ in degree $d$. Apply it on a sufficiently fine fixed mesh of $H$ caps and use $0.0136/(2\ln2)<0.01$. This leaves at most $X^{0.01}$ candidate polynomials for all large $X$. The initial primes discarded by the sampling lemma were already counted. [Gaussian rank estimate and reciprocal count](../../research/lehmer-mahler-measure/how-many-multipliers-can-have-binary-support-below-the-lehmer-number-threshold.md#finding-one-label-before-preserving-every-endpoint)

## Comparing normalized samples at the long width

For each remaining candidate, sample independently and uniformly from its distinct native endpoints at width $4n$, using one word representative per endpoint. Denote their number by $V$. At a reducing root $x$, writing $m'=Y_{4n}(x)$, the probability of two **different** native endpoints merging is at least $1/m'-1/V$. Each nonzero native difference has norm with log at most $d\ln(4n)+4nH$. Summing its number of possible dyadic prime-root zeros costs $O(\ln(2n))$ from this bound divided by $\ln X$. Distinct roots above a single prime have separate norm cost by the Chinese remainder theorem. Averaging over representative pairs proves the same estimate for their total excess collision probability summed over all prime-root pairs.

If $m'<p^{2/3}$ and $V>(1+1/n)m'$, the excess probability exceeds $1/((n+1)(2X)^{2/3})$. Over all candidates such a violation costs at most $X^{2/3+0.01+o(1)}$ dyadic primes. Together with the first stage this is $O(X^{0.677})$. One can also make the candidate unique in this list by deleting at most $X^{0.02+o(1)}$ primes using the pairwise resultants. This uniqueness concerns the sampled list. The multiplicative support comparison at $4n$ does not require preservation of each word inequality. [Normalized sampling from unequal native values](../../research/lehmer-mahler-measure/one-shared-digit-in-binary-subset-sums.md#the-prime-field-count-at-its-critical-exponent)

Write $q=e^{h(\alpha)}$. Counting a shared digit between consecutive blocks gives

```math
 Y_j(\alpha)\ge F_j(q)=
       \frac{q^{j+1}-(2-q)^{j+1}}{2(q-1)} .
```

Here $q>1$ and $F_j$ is increasing for $q\in[1,2]$. Put $q_0=e^{h_0}$. Since $q_0^{4n}\ge p^{2/3}$ and $F_{4n}(q_0)/q_0^{4n}\to q_0/[2(q_0-1)]>1$, the support comparison strictly excludes $h(\alpha)\ge h_0$. More precisely, on a sequence with $4n(h_0-h(\alpha))$ bounded we have $q\to q_0$, and the same ratio with $q$ in place of $q_0$ tends to the same constant. This proves the first rate deficit in (1), uniformly by the subsequence criterion. Sharing an entire independent power basis gives $Y_{4n}(\alpha)\ge(3/2)^d e^{(4n-d)h(\alpha)}$, which proves the degree-dependent deficit. Finally $h(\alpha)\ge A_5(H)$ by letting the native width grow. At $h=h_0+7.2\cdot10^{-8}$ the Poisson summation loss $h-A_5(h)$ is at most $2e^{-Y}/[5(1-e^{-3Y})]$ with $Y=5\pi^2e^{-10h}>15.54$. This is below $7.2\cdot10^{-8}$, so $A_5(h)>h_0$. Monotonicity proves the height assertion. [One shared digit and the finite-width formula](../../research/lehmer-mahler-measure/one-shared-digit-in-binary-subset-sums.md) · [Shared-basis bound, equation (1)](../../research/lehmer-mahler-measure/bounded-degree-at-the-critical-binary-growth-rate.md)

## From one strict rate violation to many finite ones

Suppose an arbitrary nontorsion unit $\gamma$ has $h(\gamma)< h_0$. Let $I$ be the content of its class in the free part of the unit group of $K=\mathbb Q(\gamma)$. For $\gcd(b,I)=1$, each $\beta^b=\gamma$ has relative degree $b$: taking the relative norm over $K$ shows $b\mid I[K(\beta):K]$. Thus the block interpolations in the short-preimage count apply at this same $\gamma$, including when its class is imprimitive. For all $b\le cn$ coprime to $I$, with $c>0$ sufficiently small, the finite comparison estimate then gives $Y_{2m}(x)>Y_m(x)^{3/2}$ at every integer $n\le m\le4n$ for all reducing roots, outside a dyadic set of negligible prime proportion. Indeed the strict margin needed for the last comparison is $4(3/2)h(\gamma)<\ln2$.

In the primorial sieve for the count take a primorial omitting the finitely many primes dividing $I$, and also remove those primes from the allowed cofactors of the exponent. The fixed small-prime wheel already makes this removal if its cutoff exceeds the prime divisors of $I$. Every divisor of the chosen primorial remains available. Its number of divisors divided by the log of its largest prime is unbounded, so the count still exceeds $D\ln p$ at positive lower dyadic proportion for every fixed $D$. Orders may exceed $p^{1/2+\eta(p)}$ for any function $\eta(p)\downarrow0$. This proves the converse without needing to control the support rate of a primitive generator extracted from $\gamma$. [Uniform estimates on short preimages and their dyadic count](how-many-multipliers-have-nearly-maximal-growth-at-several-consecutive-doublings.md)

More generally, fix $1<s<2$ and $J\ge1$ with $s^{-J}+s^{-1}<1$. At a failure of all $J$ comparisons one has $Y_n(x)<p^{s^{-J}}$ and $Y_{2^{J-1}n}(x)<p^{1/s}$. The crude list size $X^{s^{-J}+o(1)}$ suffices in the same proof. The two samplers together exclude $X^{s^{-J}+s^{-1}+o(1)}$ primes. The inclusive native floor for this test is exactly $(\ln2)/(2^{J-1}s)$. The strict side produces the same logarithmic multiplicity of failures by the coprime-exponent construction.
