# The collision law on random subsets of prescribed power bases

Choose any $L$ disjoint intervals of $d$ consecutive powers of a nonzero algebraic number of degree $d$. In block $i$ retain each site with probability $\theta_i$, independently. Conditional on the retained sites $J$, put independent fair bits on them and let $E(J)$ be minus the natural logarithm of their endpoint collision probability. Set

```math
 b(k)=-\log\left(4^{-k}\binom{2k}{k}\right),\qquad b(0)=0.
```

There is a coupling with $d$ labeled boxes, each receiving an independent Bernoulli increment of parameter $\theta_i$ at stage $i$. If their final counts are $K_1,\ldots,K_d$, the coupling preserves the number selected at each stage and satisfies

```math
                    E(J)\ \ge\ \sum_{a=1}^d b(K_a)                         \tag{1}
```

almost surely. The same claim holds conditional on any prescribed block counts, when the retained subsets are independently uniform given those counts. It therefore also holds for a uniform sample of prescribed total size. The comparator attains equality for repeated identical bases. Its entropy is that of the actual independent binary digits after the sites are sampled. The box increments across labels are dependent if one fixes the block counts.

## A deterministic bound for each list

Use a vector list $D$ over $\mathbb Q$, and let $r_t(D)$ be the maximum size of a sublist partitionable into $t$ linearly independent sets, with $r_0=0$. Write $\gamma_t=b(t)-b(t-1)=\log(2t/(2t-1))$. Then

```math
       E(D)\ \ge\ \sum_{t\ge1}(\gamma_t-\gamma_{t+1})r_t(D).             \tag{2}
```

Zero columns may be removed. Among sublists of the remaining columns take one with maximum size divided by rank and include every column in its span. Divide by this span and repeat on the nonzero images. Let $s_i$ be the rank of the piece in the corresponding quotient and $\lambda_i$ its size divided by $s_i$. The $\lambda_i$ decrease weakly. A denser subset in the next quotient would give a denser union before quotienting.

In piece $i$, the constant vector with entries $1/\lambda_i$ is a convex combination of basis indicators. Indeed it has sum $s_i$ and its sum over any subset is at most the rank there. For any linear functional, order its coefficients decreasingly. The greedy basis meets each prefix in its rank, so summation by parts bounds the functional on the constant vector by its value on that basis. Convex separation proves the assertion.

For a finite family of rational vectors one may work on the compact character group of the additive lattice they generate. The collision characteristic factor at phase $z$ is $f(z)=\cos^2(\pi z)$. On any independent set the phases are independent and uniform on $\mathbb R/\mathbb Z$. If $p_B$ are the basis weights just constructed, then

```math
 \int\prod_e f_e=\int\prod_B\left(\prod_{e\in B} f_e^{\lambda_i}\right)^{p_B}
 \ \le\ \left(\int_0^1 f(z)^{\lambda_i}\,dz\right)^{s_i}.
```

The energies of these successive quotient pieces add as lower bounds. For a split at a subspace $V$, condition on the difference contributions from outside $V$. Their sum must vanish modulo $V$, and the independent difference inside $V$ has its largest mass at zero, by Cauchy–Schwarz on translates of the original endpoint law. This bounds the return probability by the product of the two return probabilities.

The function $x\mapsto-\log\int f^x$ is increasing and concave for $x\ge0$ by Hölder. Its values at integers are $b(t)$, so it dominates their piecewise linear interpolation $\sum_{t\ge1}(\gamma_t-\gamma_{t+1})\min(x,t)$. Finally $r_t(D)\le\sum_i s_i\min(\lambda_i,t)$. Indeed the initial pieces of density at least $t$ contribute at most $t$ times the rank of their common span to any union of $t$ independent sets. The remaining pieces contribute at most their total number of columns. This proves (2).

## Coupling all the ranks

This step works for any $L$ prescribed bases in a common $d$-dimensional vector space. For an occurrence $e$ of a column $v_e$ give it its own indeterminate $T_e$. Use the stacked column $(v_e,T_e v_e,\ldots,T_e^{t-1}v_e)$ over the rational function field in all the $T_e$. The usual rank of the stacked columns on any sublist is $r_t$. In a minor, expanding by the $t$ row blocks assigns each column to a row block. Distinct assignments give distinct monomials; the coefficient is a signed product of the corresponding ordinary minors. Thus a nonzero minor is exactly an independent partition with row minors chosen in each block.

Suppose $J$ is the current list, and $B$ is the next complete basis. In a fixed order scan $B$ for columns increasing its stacked rank after $J$ and all earlier scanned columns. Write $D_t\subset B$ for the successes. Then $D_t\subset D_{t+1}$, because projecting the longer stacks to their first $t$ blocks preserves the old stacks. Its size obeys

```math
  |D_t|=r_t(J\cup B)-r_t(J)\ \ge\ d+r_{t-1}(J)-r_t(J).
```

The inequality assigns $B$ its own independent set beside $t-1$ independent sets from $J$. Every sublist of $D_t$ raises rank by its size modulo $J$.

Now order $B$ so that each $D_t$ is a prefix. In the box process order the $d$ labels by increasing current occupancy. Use the same vector of selection indicators in these two orders. Given the past, it is exchangeable within the new block, so the correct conditional law is preserved on both sides. If $r'_t=\sum_a\min(K_a,t)$ before the step, the box rank increases by the selected count in the first $h'_t=d+r'_{t-1}-r'_t$ entries. The original rank increases by at least the selected count in the first $|D_t|$. Provided all $r_s(J)\ge r'_s$, the difference $h'_t-|D_t|$ is at most $(r_t-r'_t)-(r_{t-1}-r'_{t-1})\le r_t-r'_t$. Thus any shortage is covered by the previous surplus. Starting at zero gives $r_t(J)\ge r'_t$ simultaneously for all $t$, after every block. Formula (2) gives (1), since the interpolation at the integer $K_a$ is $b(K_a)$.

For independent sitewise probabilities that vary even within one block, sort that block's probabilities increasingly onto the box labels in increasing order of occupancy. This gives an adaptive box comparator for which (1) still holds. In the original prefix order the probabilities have some other permutation. Its cumulative selected counts dominate those in increasing-probability order under a coupling preserving the total. For an adjacent swap of two probabilities, condition on their total. When exactly one succeeds, putting the higher probability first increases the chance of an earlier success, and for the other totals the counts coincide. Successively coupling the swaps gives all prefix inequalities. The rank argument above uses only these inequalities and equality of totals.

## Ordinary subset sums under the same coupling

Write $S(J)$ for the support. Under exactly the same coupling,

```math
        |S(J)|\ \ge\ \prod_{a=1}^d(1+K_a)                              \tag{3}
```

in characteristic zero. In characteristic $p$, cap the right side at $p$. At original width $n=\lfloor\log_2 p\rfloor$ the cap is inert because $\prod_a(1+K_a)\le 2^{|J|}\le p$. Repeated bases attain equality in characteristic zero and at the original width on an independent finite-field basis.

Indeed the number of distinct sums is at least the number of independent sublists, capped at $p$ in characteristic $p$. Delete one nonzero column $v$ and partition the deletion support into cosets of its linear span. Each occupied fiber gains at least one point after union with its translate by $v$, unless it contains an entire additive orbit of $v$. Such a finite orbit is impossible in characteristic zero; in characteristic $p$ the cap has already been attained if this occurs. The occupied cosets form the subset sums in the quotient. Induction now gives the claim by partitioning the independent sublists according to whether they contain $v$. Zero columns can be dropped.

In one of the quotient pieces above, the span of any independent $k$-set contains at most $\lambda_i k$ columns. Thus there are at least $\binom{s_i}{k}\lambda_i^k$ independent $k$-subsets, by counting ordered independent choices. Independent selections in successive quotient pieces form an independent selection in the original list. The number of independent sublists is consequently at least $\prod_i(1+\lambda_i)^{s_i}$. Apply the same concave interpolation to $x\mapsto\log(1+x)$ in (2) and use the coupled ranks. This proves (3).

## Sparse sampling and all continuous times

With independent Bernoulli sampling let $\lambda=\sum_i\theta_i$ and let $K$ be a sum of independent Bernoullis of these parameters. The mean comparator is $`d\,\mathbb E b(K)`$. For every $s>0$ and $u\ge0$ the coupling bounds the lower tail by

```math
     \Pr(E(J)\le u)\ \le\ e^{su}\,[\mathbb E e^{-s b(K)}]^d.
```

It also compares the real positive moments of $2^{|J|}\exp[-E(J)]$, because it preserves $|J|$. For independent uniform fixed-size sampling of $m_i$ entries per block, the same mean formula uses $\theta_i=m_i/d$. For a uniform sample of $m$ entries among $Ld$, the one-label count in the mean formula is hypergeometric with population $Ld$, $L$ marked and $m$ draws.

At small $\lambda$, the expected conditional deficit from one independent bit per retained site is at most

```math
 d\left[\log(3/2)\sum_{i\lt j}\theta_i\theta_j+O(\lambda^3)\right].
```

Indeed $k\log2-b(k)$ vanishes for $k=0,1$ and is $\log(3/2)$ for $k=2$. The contribution from $k\ge3$ and the error in replacing $\Pr(K=2)$ by $\mathbb E\binom K2$ are $O(\mathbb E[K(K-1)(K-2)])=O(\lambda^3)$. At large $\lambda$, Stirling and concentration give $\mathbb E b(K)=\tfrac12\log(\pi\lambda)+o(1)$. If $\max\theta_i\to0$ and $\lambda$ tends to a finite positive constant, the comparator transitions through $\mathbb E b(\mathrm{Poisson}(\lambda))$ per dimension, by the generating function and uniform integrability. These statements describe the sharp general basis comparison.

The same coupling works **simultaneously at all continuous times** for symmetric Poisson jumps on the selected sites. At each site the jump process has additive Fourier factor $f_\tau(z)=\exp[-\tau(1-\cos(2\pi z))]$ for its return probability. Replace $b(k)$ by

```math
 b_\tau(k)=-\log\int_0^1 f_\tau(z)^k\,dz
           =\tau k-\log I_0(\tau k),
```

where the integral defines the stated modified Bessel expression. The symmetric compound Poisson law has nonnegative characteristic function, whence maximum mass at zero. Hölder again makes $b_\tau$ concave, so the deterministic proof works. The ranks and their coupling are independent of $\tau$. The same holds for the return of the difference of two independent such walks after doubling the one-walk jump time.

## A strict expected gain for nontorsion power bases

For two intervals with independent Bernoulli intensities $a,b$, suppose the transition matrix between their bases has two disjoint invertible $r$-column minors on a common $r$-row set $I$. For two separated bases of a nontorsion algebraic unit one may take $r>d/48$ by the commutator and two-minor bounds. [Rank distance for multiplication by a separated power](../../solved-conjectures/research/lehmer-mahler-measure/why-two-adjacent-power-bases-exceed-three-to-the-degree.md#a-quantitative-bound-for-two-bases)

Beyond the expected box bound in (1), the native expected collision energy gains at least $r a(1-a)b(1-b)\log(3/2)$. The native expected log support gains at least $r a(1-a)b(1-b)\log(4/3)$ beyond (3).

To check this, write $M$ for the matrix of the second basis in the first. Condition on its retained column set $B$, of size $k$. Let $s,t$ be the ranks of $M_{I,B},M_{I^c,B}$, with $h=s+t-k$. The combined row span has dimension $k$. Extend $s$ independent rows from $I$ to a full row basis $D$ using $k-s$ elements of a chosen $t$-row basis from $I^c$. The $h$ omitted members of that latter basis are independent. Extend these $h$ rows to a basis by $k-h$ rows $C\subset D$. Modulo the span of $C$, both the omitted rows and $D\setminus C$ are disjoint $h$-bases. In two independently thinned bases at rate $q$ the mean rank is at least $(2q-q^2)h$, by the coupling at $t=1$. The retained rows in $C$ contribute another $q(k-h)$ in expectation. Thus retaining rows at rate $q=1-a$ gives expected rank at least $qk+q(1-q)h$ in the matrix of retained second-basis columns. Further, $\mathbb Es\ge(2b-b^2)r$ by the two column minors, $\mathbb Et\ge b(d-r)$ by a single row-complement minor, and $\mathbb Ek=bd$. Hence $\mathbb Eh\ge b(1-b)r$.

In the union of the two sampled blocks, the rank is the number of retained first-basis columns plus the rank of the second-basis columns projected on the omitted first-basis rows. Its expected excess above the box rank at $t=1$ is therefore at least $G=r a(1-a)b(1-b)$. At $t\ge2$ all retained columns fit in $t$ independent sets already. Substitution in the interpolation proves both strict bounds.

This excess also propagates after further blocks. At rate $u$, expected rank at $t$ is at least $(1-u)\mathbb E r_t+u(d+\mathbb E r_{t-1})$ by the augmentation argument; equality holds in the box model. Consequently the final expected excess at $t$ is at least $G\Pr(K'=t-1)$, where $K'$ is the independent sum of the remaining Bernoulli parameters. For either function $b$ or $k\mapsto\log(1+k)$, the final surplus above its box comparison is at least $G\mathbb E[\gamma_{K'+1}-\gamma_{K'+2}]$, with $\gamma$ the successive increments of the chosen function. The two special blocks may be placed first because their order in the subset sum is immaterial.

## At the prime and at original width

Over a finite field of characteristic $p$, the same argument uses uniform scalar phases in $p^{-1}\mathbb Z/\mathbb Z$. Independent vectors over the coefficient field have independent such phases on the additive character group. A subspace over that field is an additive subgroup, so the quotient step still applies. If $L<p$, every integer moment of the fair collision factor through order $L$ equals the circle moment, by Fourier expansion of $\cos^{2t}(\pi z)$. Every density $\lambda_i$ is at most $L$, since the full list is the union of $L$ independent sets. Use the interpolation on $[0,L]$, retaining the final summand $\gamma_L\min(x,L)$ after the terms $t<L$. Thus (1) holds with exactly the same $b$.

One can use the support statement unconditionally on the following finite model, even without a native lift or prescribed conjugate marks. In $\mathbb F_p^n$ take the span $R$ of all signed difference vectors of original binary words with equal endpoints at $x$. Project the coordinate vectors to $\mathbb F_p^n/R$. This quotient preserves equality and inequality of the endpoints of every pair of original binary words, including every mask. Indeed all observed difference vectors belong to $R$, and $R$ lies in the kernel of evaluation at $x$. Thus the deterministic inequality (2), the count by independent subsets, and the sampled-basis comparison whenever bases are available can be used directly on this matroid. The number of independent subsets of any rank-$`d`$ matroid on $n$ columns is at most $\sum_{j=0}^d\binom{n}{j}$. For $d=o(n)$, even certifying every one of these subsets as independent yields only $\exp(o(n))$ from that particular counting bound.

In particular, suppose every signed difference on the prescribed original prime sites vanishing at $x$ also vanishes at $d$ distinct nonzero marks in a finite extension of $\mathbb F_p$. Joint evaluation of the powers at these marks gives a basis in every length-$`d`$ interval by the Vandermonde determinant. A collision at $x$ is a joint collision, hence its probability is no greater, on every realized mask. Formula (1) transfers in the stated direction. On a slow prime endpoint an alternative is to use the single marked native lift and subtract the existing error proportional to the realized $|J|$. [Native comparison for every prime mask](../../solved-conjectures/research/lehmer-mahler-measure/what-one-slow-binary-endpoint-costs-on-every-subset-of-its-sites.md#the-prime-and-the-original-endpoint-probabilities)

There is a precise limitation at the full width. For $L$ complete bases $r_t=d\min(L,t)$ irrespective of how the bases are positioned. The complete rank statistic in (2) thus gives only $`d\,b(L)`$ for the unthinned list. When $d=o(Ld)$ and $L\to\infty$ this is $o(Ld)$. Distinct directions alone also permit nearly aligned behavior on all sampling scales. Take even $d\ge4$, $u=(1,\ldots,1)$, and a balanced $`a\in\{\pm1\}^d`$. The unimodular matrix $T=I+ua^{\mathsf T}$ has $T^b e_i=e_i+b a_i u$. These $Ld$ integral rays are pairwise distinct: modulo the line of $u$ the images of the coordinate vectors are pairwise nonproportional, and within a single coordinate their images fix the proportionality as one. For every fixed mask, the endpoint is the vector of aligned coordinate totals plus $Z u$, where the integer $Z$ satisfies $|Z|\le dL(L-1)/2$. Within each aligned fiber Cauchy–Schwarz over the possible values of $Z$ shows that the actual collision probability is at least the aligned probability divided by $1+dL(L-1)$. Thus the upper discrepancy in entropy is at most $\log(1+dL(L-1))$, even with no repeated rays. This construction is a unipotent linear map, while multiplication by a number in a field has additional algebraic restrictions. For ordinary supports the same example gives the upper bound $(1+dL(L-1))\prod_a(1+K_a)$ by simply counting all pairs of aligned totals and $Z$. The unrestricted exponential growth problem for the original powers remains open.
