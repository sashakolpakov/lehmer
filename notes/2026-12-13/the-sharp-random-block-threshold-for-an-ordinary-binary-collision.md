# The sharp random-block threshold for an ordinary binary collision

Fix a nontorsion algebraic unit $\alpha$ admitting a nonzero signed polynomial relation. Let $w$ be the smallest possible number of its nonzero coefficients among relations with coefficients in $`\{-1,0,1\}`$. Write $s=\lim_{l\to\infty}l^{-1}\ln|S_l(\alpha)|$ for its ordinary binary growth rate. Given any integers $F=F(n)\to\infty$ with $F\le n$, set $h=\lfloor n/F\rfloor$ and tile the first $Fh$ positions with $F$ disjoint intervals of length $h$. Choose $k$ of these intervals uniformly without replacement. A collision means that two distinct binary choices on their union give the same sum of powers.

There is a positive-relative-density set of primes $p$ with marks $x$ of order greater than $\sqrt p/(\ln p)^2$ whose full binary support has $\ln|S_n(x)|=ns+o(n)$ at $n=\lceil\log_2 p\rceil$. At every one of the constructed marks, the probability of a collision for this random block experiment satisfies

```math
 \Pr(\text{collision})\longrightarrow
 \begin{cases}
 0 & k/F^{1-1/w}\to0,
 \\ 1 & k/F^{1-1/w}\to\infty .
 \end{cases}                                                           \tag{1}
```

When $k\asymp F^{1-1/w}$ there is a family of $M_F\asymp_\alpha F$ distinct forbidden $w$-subsets of the slot indices, defined below. The count $Z$ of those subsets present in the sample has a Poisson approximation in total variation with its exact finite-size mean

```math
               \lambda_F=M_F\frac{(k)_w}{(F)_w},\qquad
               \Pr(\text{collision})=1-e^{-\lambda_F}+o(1),             \tag{2}
```

where $(v)_j=v(v-1)\cdots(v-j+1)$. The mean may depend on how the arithmetic configurations meet the block boundaries. The approximated count is the number of distinct contained $w$-subsets, with every pair of words or choice of signs using the same $w$ slots contributing to a single event.

## Ruling out new modular coincidences on all the required sites

Use the high-order radical construction over dyads $X=2^{n-1}<p<2X$. Its prime index $q=o(n)$ tends to infinity, $\beta^q=\alpha$, and $1,\beta,\ldots,\beta^{q-1}$ are independent over $\mathbb Q(\alpha)$. Its parameter can grow sufficiently slowly that $\ell=n/q\to\infty$ and $\ell=F^{o(1)}$ on these dyads. The construction provides the claimed prime density, order and full ordinary binary rate. The modular mark $x$ is a scalar reduction of $\beta$. [Prime index selection and preservation of the binary growth rate](when-a-shrinking-annulus-contains-only-the-constant-character-at-a-slow-power-list.md#choosing-all-the-radicals-on-the-same-primes)

Exclude further primes as follows. Consider every signed polynomial of width $n$ with at most $w$ nonzero sites in each residue class modulo $q$. The total number is at most

```math
        \left(\sum_{a=0}^{w}2^a\binom{\lceil n/q\rceil}{a}\right)^q
                        =\exp(O_w(q\ln(2+n/q)))=X^{o(1)}.
```

If the value at $\beta$ is nonzero, its absolute norm is a positive integer of logarithm at most $q[\mathbb Q(\alpha):\mathbb Q]\ln n+n\ln M(\alpha)$. This follows by bounding each embedding of the signed word and using $M(\beta)=M(\alpha)$, which follows from the degree-$`q`$ extension and $\beta^q=\alpha$. Only polynomially many dyadic primes per value can divide that norm. There are at most $n$ candidate $q$. Removing the union of all these prime divisors costs $X^{o(1)}$ primes and covers every reducing root of every retained index. At each remaining prime every signed difference in this class vanishes at $x$ exactly when it vanishes at $\beta$. No restriction on the locations of its occupied sites within $[0,n)$ was made.

## A finite collection of signed patterns at the base unit

Write $d=[\mathbb Q(\alpha):\mathbb Q]$ and $H=\ln M(\alpha)>0$. Normalize a signed relation of weight $w$ at the base unit to have smallest exponent zero and exponents $0=a_1<\cdots<a_w$. Minimality of $w$ makes every proper nonempty subsum nonzero. For the gap $g=a_{i+1}-a_i$, divide the upper subsum by $\alpha^{a_{i+1}}$ to get a nonzero algebraic integer. At embeddings of modulus at most one its absolute value is at most $w$. At all other embeddings it equals the divided negative lower subsum, of absolute value at most $w|\sigma\alpha|^{-g}$. Its positive integer absolute norm is at most $w^d e^{-gH}$. Hence $g\le d\ln(w)/H$. This leaves finitely many normalized support patterns depending only on $\alpha$. Retain the supports permitting at least one signed relation. [Native gap bound for a modular power relation](../../solved-conjectures/research/lehmer-mahler-measure/what-a-gap-in-a-modular-power-relation-forces.md#pointwise-bounds-at-every-prime)

For each retained pattern and each integer $s_0\ge0$ for which all the positions $s_0+qa_i$ are below $Fh$, put the $w$ slot indices

```math
                \left\{\left\lfloor(s_0+qa_i)/h\right\rfloor:
                                1\le i\le w\right\}
```

in the forbidden family. Discard duplicate sets of indices. Here $Fh\ge n/2$ and $q/h\ge F/\ell\to\infty$, so the slots of a pattern are distinct. Each set in this family gives a genuine modular collision since the corresponding signed native relation at $\beta$ reduces.

The resulting $w$-uniform hypergraph has bounded vertex degree, with bound depending only on the base unit. Indeed for a fixed pattern and anchor slot $j=\lfloor s_0/h\rfloor$ there are at most $w$ possible sets of slot offsets from $j$. As $s_0$ runs through that slot, an offset changes only when one of the $w-1$ positive terms crosses its one possible block boundary. Thus the forbidden sets are translations of boundedly many discrete shapes, each with $w$ elements. Any prescribed vertex lies in at most $w$ translates of any one shape. In particular $M_F=O_\alpha(F)$. Conversely one fixed pattern, anchored at $s_0=jh$, gives $F-O_\alpha(q/h+1)=(1-o(1))F$ different sets, since their least elements are distinct. A greedy selection therefore gives a matching with $\gg_\alpha F$ pairwise disjoint forbidden sets.

In fact if $\mathcal R$ denotes the finite set of normalized supports, then

```math
                  \frac{M_F}{F}=\sum_{I\in\mathcal R}|I\bmod h|+o(1).   \tag{3}
```

Write $s_0=jh+t$ with $0\le t<h$. For one pattern $I$ each distinct nonzero residue $-qa\bmod h$ with $a\in I$ contributes exactly one change of the sorted offsets as $t$ increases. The coordinates are nondecreasing, so every change gives a new shape. Including the initial shape gives $|qI\bmod h|=|I\bmod h|$ because $q$ is prime and $h<q$. Distinct normalized patterns have different exponents in at least one sorted position. Their slot offsets in that position differ by at least $q/h-2>0$ eventually. Their shapes therefore remain distinct even after allowing translations, since all have least offset zero. Away from the last $O_\alpha(q/h+1)=o(F)$ anchor slots every shape occurs. This proves (3). For $k\sim cF^{1-1/w}$ and $h\to\infty$, the limit in (2) is consequently $1-\exp(-w|\mathcal R|c^w)$; for any fixed $h$ use the sum in (3) instead.

## Why longer relations contribute a vanishing probability at the threshold

For every slot, its positions modulo $q$ form a cyclic interval of length $h<q$. At most $O(1+n/q)=O(\ell)$ other slots have an intersecting interval modulo $q$. To see this, their starting positions are on the grid $jh$. Inside each consecutive range of $q$ integer starts, intersection restricts that start modulo $q$ to an arc of at most $2h-1$ values. Even if the arc wraps, at most an absolute constant of the grid points in each range can qualify. There are $O(1+n/q)$ ranges covering all starts.

If some class modulo $q$ meets more than $w$ chosen slots, there is a set of $w+1$ sampled slots whose residue intervals all intersect the first one. There are at most $O_w(F\ell^w)$ such sets before sampling. Each is selected with probability $(k)_{w+1}/(F)_{w+1}\le(k/F)^{w+1}$, interpreted as zero for $k<w+1$. For $k=O(F^{1-1/w})$ the union bound is

```math
            O_w\big(F\ell^w(k/F)^{w+1}\big)=F^{-1/w+o(1)} .
```

On the complementary event the universal modular sieve applies to every possible signed difference of the selected sites. A native vanishing splits by residue classes modulo $q$ over the power basis. Each nonempty class has at most $w$ signed terms and therefore exactly $w$ by minimality. Its translated exponents form one of the normalized patterns already listed. Thus the collision event and $Z\ge1$ are identical except on an event of probability $o(1)$ throughout the entire subcritical and critical range. This also handles collisions whose total weight across multiple classes grows with $n$.

## The transition in the number of occupied forbidden sets

Always $\mathbb EZ=\lambda_F$. The subcritical bound follows from $M_F=O(F)$ and Markov. For the supercritical bound restrict to the matching of size $\gg_\alpha F$. Its expected number of occupied sets is $\gg_\alpha F(k/F)^w\to\infty$. Two disjoint fixed $w$-sets have nonpositive occupancy covariance under fixed-size sampling, as follows by conditioning on the first set being present. Thus the variance is at most the mean. Chebyshev's inequality gives an occupied forbidden set with probability tending to one, and its collision is unconditional. This direction requires no bound on the number of selected positions in a residue class.

At the critical scale, the exact means stay bounded above and away from zero. For a fixed positive integer $t$, the disjoint ordered $t$-tuples of distinct forbidden sets contribute $\lambda_F^t+o(1)$ to the factorial moment $\mathbb E(Z)_t$. Indeed there are $M_F^t+O_{\alpha,t}(F^{t-1})$ such tuples by bounded vertex degree, and each has inclusion probability $(k)_{wt}/(F)_{wt}\sim(k/F)^{wt}$. In a nondisjoint tuple of distinct edges, let $c$ denote the number of connected components of its edge-intersection graph. There are $O_{\alpha,t}(F^c)$ choices by selecting one initial edge per component and adjoining intersecting edges through boundedly many possibilities. The union contains at least $cw+1$ vertices, since some component has at least two distinct edges. Its occupancy probability is at most $(k/F)^{cw+1}=O_{\alpha,t}(F^{-c-1/w})$. The total contribution of these tuples tends to zero. Along any subsequence on which $\lambda_F$ converges, the factorial moments therefore converge to those of the corresponding Poisson law. This law is moment determinate. On the nonnegative integers, pointwise convergence to a probability mass function gives convergence in total variation, by first truncating the tails. Subsequence compactness and continuity of Poisson laws imply (2) for the moving finite-size means.

## The two numerical intensities at Lehmer's number

For the degree-ten Salem number of Lehmer the crossover is exactly $F^{4/5}$. A reciprocal nontorsion unit admits no signed relation on four or fewer distinct powers. For Lehmer's unit there is a five-term signed multiple $1-T^5-T^6-T^7+T^{12}$ of its minimal polynomial. The full binary exponent on the constructed primes is $s/\ln2=0.23423252\ldots$. [Four-term exclusion and the two block thresholds](when-collisions-between-two-binary-blocks-determine-the-shift.md) · [Five-term multiple at Lehmer's number](../2026-12-11/how-many-fourier-phases-can-be-tested-at-a-mark-that-loses-endpoint-pairs.md)

There are exactly six normalized signed patterns of weight five, with the sign at zero taken positive. Each row below lists the four positive exponents with the sign of its coefficient attached.

| First | Second | Third | Fourth |
| ---: | ---: | ---: | ---: |
| $-5$ | $-6$ | $-7$ | $12$ |
| $-4$ | $-5$ | $-13$ | $15$ |
| $-3$ | $-7$ | $-11$ | $14$ |
| $-3$ | $-6$ | $-18$ | $19$ |
| $-2$ | $-10$ | $-11$ | $15$ |
| $-1$ | $-13$ | $-16$ | $19$ |

For completeness, Lehmer's polynomial is negative at $7/6$, and its largest real root is above $7/6$. The exact inequality $(7/6)^{110}>5^{10}$ and the native gap bound place every consecutive gap below $110$. It suffices to enumerate all exponent quadruples through $440$. The verifier reduces each power modulo the monic polynomial, collecting ten integer coefficients. It evaluates those coefficient vectors at a fixed integer larger than five times their largest absolute entry. The evaluation of any signed sum of five vectors is zero exactly when every coordinate is zero, by repeated reduction modulo this integer. Matching pairs with opposite total after including the constant term enumerates all distinct four-exponent choices in increasing order. [Exact enumeration of the six patterns](verify_minimal_five_term_patterns_at_lehmers_unit.py)

The six rows have distinct supports. Thus when $k\sim cF^{4/5}$, the collision probability tends to **$`1-e^{-30c^5}`$ for $h\to\infty$** and **$`1-e^{-6c^5}`$ for $h=1$**. Formula (3) gives the intensity for every intermediate fixed width. Along hypothetical units of Mahler measure tending to one, the factor gap for signed five-term polynomials forces $w\ge6$ whenever a signed relation exists. Their corresponding threshold exponent $1-1/w$ in (1) is at least $5/6$. [Gap for factors of signed five-term polynomials](../../solved-conjectures/research/lehmer-mahler-measure/a-uniform-gap-for-factors-of-signed-five-term-polynomials.md)
