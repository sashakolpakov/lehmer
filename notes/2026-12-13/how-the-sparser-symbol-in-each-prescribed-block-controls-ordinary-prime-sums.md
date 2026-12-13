# How the sparser symbol in each prescribed block controls ordinary prime sums

Put $m=\lceil\log_2p\rceil$, $F=F(m)=(\ln m/\ln\ln m)^3$, and take a multiplier $x$ of order greater than $2m^2$ in the prime field. Split the first $n=q\lfloor m/q\rfloor$ powers into consecutive blocks of $q$ sites, with $2\le q\le m$. Independently in each block $j$ choose a uniform subset of exactly $k_j$ sites, where $1\le k_j<q$. Write $Y$ for its sum over all blocks, $E=-\ln\max_y\Pr(Y=y)$ and

```math
 k_0=\min_j\min(k_j,q-k_j),\qquad \rho=k_0/q.
```

There is an absolute $c>0$ such that at every sufficiently large prime and simultaneously for every eligible multiplier and profile,

```math
                  E\ge c\,\frac{n}{\max(F,1/\rho)} .                      \qquad (1)
```

Thus every profile retains the full degree-dependent lower order $n/F$ once both symbols have frequency at least $1/F$ in every block. The coefficient can be identified when that frequency times $F$ tends to infinity. Let

```math
 \mathcal D=\liminf_{\deg\alpha\to\infty}F(\deg\alpha)\ln M(\alpha)
```

over nontorsion algebraic units. Along every sequence with $q\to\infty$ and $\rho F\to\infty$,

```math
                       \liminf \frac{F E}{n}\ge\mathcal D\ge\frac94.       \qquad (2)
```

For any prescribed schedules satisfying these conditions, the liminf over all primes of the minimum over eligible multipliers equals $\mathcal D$. This remains true for profiles chosen after seeing $p,x$ when the density condition holds uniformly over the choices under consideration and there is a profile at each eligible mark. All Rényi entropies, including the logarithm of the support, obey these same lower and extremal statements. The normalization counts exactly the $n$ sites used. The unused portion of the first $m$ sites can be a fixed fraction when $q$ is comparable to $m$. The earlier single-pair bound already gives the sharp coefficient at $q=o(F)$ without any density condition beyond $1\le k_j<q$. [Single-pair theorem, native estimate and reduction](two-positions-per-block-suffice-for-many-distinct-sums-in-a-prime-cycle.md)

## A finite-group bound retaining every block weight

Let $b=b_m(x)$ be the largest size of a set of sites in $[0,m)$ on which all binary subset sums are distinct. Whenever the order of $x$ exceeds $q$, there is an absolute constant with

```math
 E\gg\sum_j\min\bigl(\min(k_j,q-k_j),qb/m\bigr)
       \gg\min(b,\rho n).                                                \qquad (2a)
```

This estimate itself needs only character orthogonality on the prime cycle. At the original high-order marks the known rank estimate $b\gg m/F$ gives (1), and gives the stronger sum of $\min(k_j,q-k_j,q/F)$ over the blocks. [All-prime degree-dependent rank and the common-gap estimate](two-positions-per-block-suffice-for-many-distinct-sums-in-a-prime-cycle.md#a-direct-finite-group-estimate-in-terms-of-the-dissociated-rank)

First take any $q$ unit complex numbers $u_i$, and let $\phi_k$ be the mean of the products over uniform $k$-subsets. Put $k'=\min(k,q-k)$, $R=|q^{-1}\sum_i u_i|$, and $T=k'(1-R^2)$. We claim $|\phi_k|\le e^{-cT}$ with absolute $c>0$. Complementation preserves the modulus, so use $k'$ selected sites. For large $T$, put $a=k'/q$ and $N=q a(1-a)$. Taking the coefficient corresponding to exactly $k'$ successes under independent Bernoulli choices and integrating its absolute value gives

```math
 |\phi_k|\le C\sqrt{1+N}\, e^{-N(1-R)}
       \int_{-\pi}^{\pi}e^{-NR(1-\cos s)}\,\frac{ds}{2\pi}
 \le C'\sqrt{1+N(1-R)}\,e^{-N(1-R)} .
```

Indeed the binomial mass at its integer mean is at least $c'/\sqrt{1+N}$ by Stirling's inequalities. Each factor satisfies $|1-a+aze^{is}|\le\exp[-a(1-a)(1-\Re(ze^{is}))]$ for $|z|=1$. Center the angle on the mean and use $1-\cos s\ge 2s^2/\pi^2$ for $|s|\le\pi$. The integral is at most $C/\sqrt{1+NR}$, and $(1+N)/(1+NR)\le1+N(1-R)$. Since $T/4\le N(1-R)\le T$, this proves the claim above a fixed absolute threshold.

Below that threshold, sample $k'$ disjoint pairs uniformly and pick one endpoint of each by a fair bit. These choices make a uniform $k'$-subset. Write $s_{ij}=|u_i-u_j|^2/4$ and let $S$ be its sum over the sampled pairs. Conditional on the pairs the product mean has modulus at most $e^{-S/2}$. We have $\mathbb E S=qT/(2(q-1))$ and $\mathbb E S^2\le\mathbb E S+6(\mathbb E S)^2$. For two sampled pairs their joint law is that of two uniform independent pairs conditioned to be disjoint, an event of probability at least $1/6$ for $q\ge4$. When $q<4$ only one pair is sampled. Now $1-e^{-S/2}\ge cS/(1+S)$ and Cauchy–Schwarz gives $\mathbb E[S/(1+S)]\ge (\mathbb E S)^2/(\mathbb E S+\mathbb E S^2)$ when $\mathbb E S>0$. This yields $1-|\phi_k|\gg T$ on the remaining bounded range, including the trivial bound at $T=0$.

For a character $\chi$ apply the claim on block $j$ with $u_i=\exp(2\pi i\chi(x^{qj+i}))$. The variance $1-R^2$ equals $q^{-2}\sum_{a,b}(1-\Re(u_a\overline u_b))$. Keep the pairs $(i,i+s)$ with $0\le i<l$ and $1\le s\le l=\lfloor q/2\rfloor$. Jensen's inequality uses one common gap $s$ in the exponential across all blocks. For fixed $s$, the scalar $1-x^s$ is nonzero and can be absorbed into the character. Fourier inversion therefore bounds the peak by

```math
 \int\exp\!\left(-\sum_{i\in U}v_i\sin^2(\pi\chi(x^i))\right)d\chi,
 \quad U=\{qj+i:0\le i\lt l,\ 0\le j\lt n/q\},\qquad
 v_{qj+i}=c_1\min(k_j,q-k_j)/q .
```

Here $l/q\ge1/3$ allows an absolute $c_1$. Write $V=(2m-1)/b$ and replace $v_i$ by $t_i=\min(v_i,1/V)$, enlarging the integral. The translated dissociated-set estimate with site weights gives

```math
 \log\int\exp\!\left(\sum_{i\in U}\lambda_i\cos(2\pi\chi(x^i))\right)d\chi
                        \le\frac V2\sum_{i\in U}\lambda_i^2 .
```

To see the weighted form, use all $2m-1$ shifts of a dissociated $b$-set as in the single-pair argument. Each site of $U$ occurs in $b$ translates. Apply Hölder to their equal-weight geometric mean, putting $V\lambda_i$ in each factor. On a single translate, the product of the exponential chords integrates to $\prod_i\cosh(V\lambda_i)$ by signed dissociation, and $\ln\cosh z\le z^2/2$. Taking $\lambda_i=t_i/2$ bounds the log peak by $-\frac12\sum_i t_i+\frac V8\sum_i t_i^2\le-\frac38\sum_i t_i$. There are $l$ sites per block and $n\ge m/2$, giving both inequalities in (2a). [Translated dissociated sets and the common-gap argument](two-positions-per-block-suffice-for-many-distinct-sums-in-a-prime-cycle.md#a-direct-finite-group-estimate-in-terms-of-the-dissociated-rank)

## Pure subblocks and their occupancy

Fix an integer $2\le t\le q/2$. Tile the first $tM$ positions by $M=\lfloor n/t\rfloor$ consecutive intervals of length $t$. Keep the index set $G$ of intervals lying entirely inside one prescribed block. There are at most $n/q-1$ crossing intervals, and fewer than $t$ untiled sites remain. Hence $|G|\ge M/2$ and $t|G|\ge n(1-t/q)$.

Reveal how many selected positions lie in each kept interval and reveal the exact choices on all remaining sites. Conditional on this information the choices within the kept intervals are independent and uniform at their respective weights. Call an interval active if its weight is strictly between zero and $t$, and let $J\subseteq G$ be the random set of active indices. An inactive interval contributes only a known translation.

For every specified $D\subseteq G$ the probability that all its intervals are inactive is at most $\eta^{|D|}$, where $\eta=2\exp(-t\rho/2)$. To prove this, first assign each interval one of the two states, full or empty. In a prescribed block of weight $k_j$, the probability that $b$ designated intervals are empty is at most $(1-tb/q)^{k_j}$. This follows by sampling the selected sites without replacement. Complementation gives the corresponding bound on full intervals with $q-k_j$ in place of $k_j$. The probability of their joint requirements is at most the geometric mean of the two bounds. Multiply across the independent prescribed blocks and sum over the at most $2^{|D|}$ assignments. Consequently at every $a\ge0$,

```math
  \mathbb E e^{-a|D\cap J|}
       \le e^{-a|D|}\bigl(1+(e^a-1)\eta\bigr)^{|D|}.                    \qquad (3)
```

Expand the product of $1+(e^a-1)\mathbf1_{i\notin J}$ over $i\in D$. This bound takes account of the conditioning on an exact weight within each prescribed block.

## Detecting the rank of the entire power list

Write $b_l(z)$ for the largest size of a set of the first $l$ powers of $z$ on which all binary subset sums are distinct. If $t\rho$ exceeds a sufficiently large absolute constant, then

```math
                           b_m(x)\le C t E.                              \qquad (4)
```

To see this, set $z=x^t$ and take a maximizing set of $b_M(z)$ indices in $[0,M)$. Slide this set through all shifts from $1-M$ to $M-1$ and intersect with $G$. The total size of the intersections is $b_M(z)|G|$. Each intersection remains dissociated since shifting indices multiplies every evaluation by the same nonzero scalar. Some $D\subseteq G$ is therefore dissociated and has size at least $b_M(z)/4$.

At the revealed counts, a uniform nontrivial layer in each active interval has a mixture representation. Choose a uniform unordered pair of sites, choose $k-1$ other sites uniformly off the pair, and use a fair bit to select one of the paired sites. Here $k$ is the revealed weight of that interval. Permutation invariance gives exactly the uniform $k$-subset. For fixed pairs and frozen sites the peak is unchanged by the contribution of the frozen sites. The peak of the mixture is at most the mean of those conditional peaks.

The finite-field pair estimate applies to any mask of interval indices. In its Fourier proof average the absolute cosine from each pair and use convexity to replace the independent pairs by one common pair. Since $x^a-x^b\ne0$ for two distinct sites inside an interval, rescaling the character gives an integral of factors $1-\theta\sin^2(\pi\chi(z^i))$ for $i\in J$, with absolute $\theta>0$. Dropping all factors outside $D\cap J$ and using signed dissociation gives the upper bound $(1-\theta/2)^{|D\cap J|}$. All these upper bounds concern the largest conditional mass, including when the maximizing endpoint varies with the revealed information. Apply (3) with $a=-\ln(1-\theta/2)$ to get $E\gg |D|$ if $\eta$ is sufficiently small. Partitioning the original $m$ sites into at most four consecutive intervals of length at most $tM$ and then splitting into classes modulo $t$ gives $b_m(x)\le4t b_M(z)$. Indeed $n\ge m/2$ and $tM\ge n/2$. This proves (4). [Pair integral and dissociated factors](two-positions-per-block-suffice-for-many-distinct-sums-in-a-prime-cycle.md#detecting-low-dissociation-with-the-random-pairs)

## The all-prime lower bound

If $tE/m$ is sufficiently small, (4) and the lattice filtration at the measured rank give a single marked nontorsion unit $\alpha$, of degree $d\le m$, and a cutoff $W\gg m/(tE)$. On any mask of $s$ sites the number of distinct native binary endpoints in each modular fiber is at most $\exp(s\epsilon_W)$, where $\epsilon_W=C(1+W)e^{-2W}$. This estimate holds for every mask at the same $\alpha$. [Rank filtration and mask ambiguity estimate](../../solved-conjectures/research/lehmer-mahler-measure/how-many-algebraic-sources-can-explain-a-small-dissociated-rank.md#a-lattice-cutoff-from-the-measured-rank)

At the revealed counts apply the native pair estimate to the arbitrary set $J$ of active interval indices. The proof on consecutive indices gives the same inequalities with the number of intervals replaced by $|J|$: the product of nonnegative character factors is taken only at indices in $J$. The residue-class decomposition and Hölder inequality keep these indices, and the reflected Gaussian lattice estimate explicitly allows gaps. Put $H=\ln M(\alpha)$, $e=[\mathbb Q(\alpha):\mathbb Q(\alpha^t)]$ and $r=\min(e,t-1)$. For any $0<h\le H$, the mean native peak of the restricted pair choices is at most $\exp(-a_0 |J|)$, where one may use

```math
 a_0=c_0\min(rt h/e,1),\qquad
 a_0=(r/e)t h\bigl(1-C_0 e^{-c_0/(th)}\bigr)\quad\text{for small }th .
```

The constants are absolute, and $r/e\ge1-1/t$. Each realization of the pairs uses a mask of $2|J|$ sites, so its modular peak is at most $\exp(2|J|\epsilon_W)$ times its native peak. This estimate holds also when $J$ is empty. The other digits are fixed at this stage and their two translations do not affect the peaks. Averaging pairs, frozen bits, and then the first revealed information proves

```math
              e^{-E}\le \mathbb E \exp[-(a_0-2\epsilon_W)|J|].            \qquad (5)
```

[Native pair estimate with a lower measure bound](two-positions-per-block-suffice-for-many-distinct-sums-in-a-prime-cycle.md#a-pair-in-each-block-at-an-algebraic-unit) · [Reflected Gaussian bound on arbitrary sites](../../solved-conjectures/research/lehmer-mahler-measure/what-one-slow-binary-endpoint-costs-on-every-subset-of-its-sites.md#a-finite-bound-retaining-the-rank-in-each-arithmetic-progression)

For (1) take $t=\lceil K\max(F,1/\rho)\rceil$ with a sufficiently large absolute $K$. When $q<2t$ the original pair theorem gives $E\gg n/\max(F,q)\gg n/\max(F,1/\rho)$, since the uniform prescribed layer is a mixture of these pair choices. Otherwise the tiling above applies and $\eta$ is bounded by an arbitrarily small absolute constant by choice of $K$. If $tE/m$ exceeds a fixed small positive constant, (1) follows directly. In the other case $W$ is as large as any prescribed fixed absolute constant by decreasing that cutoff. Every such marked unit has $H\ge1/F$ for large $m$, by the uniform degree bound recalled below. Use $h=1/F$ in the first formula for $a_0$. Since $t\ge F$ and $r/e\ge1/2$, $a_0$ is bounded below by a positive absolute constant. In (5) take $a=a_0-2\epsilon_W$ bounded below by a smaller positive absolute constant. Equation (3) with $D=G$ gives $E\gg |G|\gg n/t$, as required.

## The arithmetic coefficient

For every fixed $0<A<\mathcal D$, all nontorsion units of degree at most $m$ satisfy $H\ge A/F(m)$ for all sufficiently large $m$. Indeed $F$ is eventually increasing, the defining liminf bounds all sufficiently large degrees, and bounded degrees have a positive lower bound by finiteness at bounded measure. Louboutin's estimate gives $\mathcal D\ge9/4$. [Degree-scale lower bound and primary reference](two-positions-per-block-suffice-for-many-distinct-sums-in-a-prime-cycle.md#passing-the-pairs-through-reduction)

Assume $q\to\infty$, $R=\rho F\to\infty$, and put $t=\lceil F/\sqrt R\rceil$. Then $t\to\infty$, $t/F\to0$ and $t\rho\to\infty$. If $q<\sqrt{tF}$, we have $q=o(F)$ along all such indices. The single-pair theorem already gives the lower bound $A-o(1)$ after multiplication by $F/n$, since $q=o(m)$ implies $n/m\to1$. At the remaining indices $t/q\to0$, so $|G|t/n\to1$. It suffices to consider subsequences with $FE/n$ bounded. Equation (4) gives $tE/m=O(t/F)$, and hence $W\gg F/t$ and $\epsilon_W=o(t/F)$. Apply (5) with $h=A/F$. The second formula for $a_0$ gives $a=a_0-2\epsilon_W=(1-o(1))tA/F$. Since $a\to0$ and $\eta\to0$, (3) yields

```math
 E\ge |G|\bigl(a-\ln(1+(e^a-1)\eta)\bigr)
              \ge (1-o(1))|G|a=(A-o(1))n/F .
```

Letting $A$ increase gives (2), including when $\mathcal D=+\infty$.

For the opposite extremal inequality when $\mathcal D<\infty$, choose units of degrees $d\to\infty$ with $F(d)H\to\mathcal D$. The degree-scale reduction theorem supplies eligible marks at primes with $\ln p=d(\ln d)^4+O(1)$. Every prescribed profile is contained in the full binary cube on its $n$ measured sites. Its log support is therefore at most $nH+d\ln(2+4n)$ by the native norm packing estimate. Here $n\ge m/2$, $F(m)\sim F(d)$, and $F(m)d\ln(2+4n)/n\to0$. All the claimed entropies are bounded above by this log support, proving the extremal equality. The factor $F(m)$ still grows with degree and this leaves the uniform Mahler gap open. [Degree-scale reductions and support bound](../2026-12-12/the-dobrowolski-constant-in-long-ordinary-words-at-every-prime.md#choosing-reductions-at-the-degree-scale)

## How much of the binomial count survives for sparse choices

For a direct collision estimate put $b=b_m(x)$, $r_j=\min(k_j,q-k_j)$, $[u]_+=\max(u,0)$, and $H_2(Y)=-\ln\Pr(Y=Y')$ for an independent copy $Y'$. There is an absolute $C$ such that

```math
 H_2(Y)\ \ge
 \ \sum_j\left[\ln\binom q{r_j}-r_j\ln(Cm/b)\right]_+.                    \qquad (6)
```

At eligible primes $m/b\ll F(m)$. Thus if $\ln(q/\max_j r_j)/\ln F(m)\to\infty$, both the collision entropy and the log number of distinct residues are $(1-o(1))\sum_j\ln\binom q{k_j}$. For example, in a single block of length $m$ this includes all exact weights $k\le m^{1-\delta}$ for each fixed $\delta>0$ (and their complements). The upper bound is the logarithm of the number of digit words. Formula (6) also keeps the positive contributions of sparse blocks in a mixed profile.

Here is the counting argument. Put $L=\lfloor q b/(8m)\rfloor$. In any chosen set of blocks with $1\le r_j\le L/2$, draw a uniform $L$-element alphabet from that block. Choose $r_j$ sites uniformly from this alphabet. Complement the resulting set inside the whole block when the prescribed weight is $q-r_j$. In the other blocks reveal the whole random subset. The mixed law is the original uniform prescribed layer by permutation invariance. Given the alphabets and the revealed blocks, there are $N=\prod_j\binom L{r_j}$ equiprobable words, the product being over the chosen blocks. The collision probability times $N$ is the average number of words in the endpoint fiber of a uniform reference word under this conditional law.

A specified signed difference from a reference word to a second word contains equally many plus and minus sites in each block, say $h$ of each. For an uncomplemented block the minus sites must be selected in the reference and the plus sites must be available, unselected alphabet sites. Complementation exchanges the two conditions. Averaging over alphabet and reference gives probability $(r_j)_h(L-r_j)_h/(q)_{2h}$, where $(a)_h=a(a-1)\cdots(a-h+1)$. For $1\le h\le r_j$ the denominator is at least $(q/2)^{2h}$ since $L\le q/8$. The probability is at most $(4r_jL/q^2)^h$. Different blocks are independent. Any admissible signed difference determines at most one alternative word for a fixed reference and vanishes at $x$ when the two endpoints agree.

On each site in a chosen block use $t_i=2\sqrt{r_jL}/q$, and set the other $t_i$ to zero. All $t_i\le1/2$. Summing over signed returns, including zero and dropping the balance requirement, bounds $N$ times the averaged conditional collision by

```math
 Z(\boldsymbol t)=\sum_{\sum_i a_i x^i=0,\ a_i\in\{-1,0,1\}}
                         \prod_{i:a_i\ne0} t_i
 \le \exp\left(\frac{2(2m-1)}b\sum_i t_i^2\right).
```

To verify the inequality, integrate the product of the nonnegative factors $1+2t_i\cos(2\pi\chi(x^i))$, majorize by an exponential, and use the dissociated translates with multiplicity $b$. On a translate use the chord of the exponential separately at parameter $2(2m-1)t_i/b$ at site $i$, then $\cosh z\le e^{z^2/2}$. The calculation works with a different $t_i$ at every site. [Translate bound and signed-return integral](two-positions-per-block-suffice-for-many-distinct-sums-in-a-prime-cycle.md#a-direct-finite-group-estimate-in-terms-of-the-dissociated-rank)

Convexity of the squared $\ell^2$ norm bounds the collision probability of the mixed law by the averaged conditional collision. Since $mL/(bq)\le1/8$, we have $H_2(Y)\ge\sum_j(\ln\binom L{r_j}-C_1r_j)$ over the chosen blocks. For $r_j\le L/2$ the ratio of the two binomial counts at $q$ and $L$ is at most $(2q/L)^{r_j}$. When $L\ge2$, $q/L\le16m/b$. If $r_j>L/2$, the bound $\binom q{r_j}\le(\mathrm e q/r_j)^{r_j}$ makes its term in (6) vanish for a sufficiently large absolute $C$. The same conclusion for all blocks follows if $L<2$. Choose only the blocks with positive terms in (6). This proves the estimate.

The largest endpoint can have a different rate even for three selected sites. Let $\alpha$ be a root of $X^3+X+1$. This irreducible monic unit polynomial has a real root strictly between $-1$ and $0$, so $\alpha$ is nontorsion. At every reducing prime and each reducing root $x$, the $m-3$ distinct triples $`\{i,i+1,i+3\}`$ for $0\le i<m-3$ all sum to zero. Eligible such primes occur arbitrarily far out by degree-one prime supply for this fixed field, after discarding the primes dividing the norms of $\alpha^j-1$ through the order cutoff. On these marks the min-entropy of the uniform triple is at most $2\ln m+O(1)$, while (6) gives collision entropy $(3-o(1))\ln m$. [Eligible reductions](../2026-12-12/the-dobrowolski-constant-in-long-ordinary-words-at-every-prime.md#choosing-reductions-at-the-degree-scale)

There is also an obstruction with just **one selected site per block**, even when $q$ is a power of $m$ up to a bounded factor. Let $\beta$ be a root of $T^3-T^2+1$, an irreducible unit polynomial of discriminant $-23$ with a root in $(-1,0)$. It satisfies $1+\beta+\beta^5=0$. At primes $p\equiv5\bmod 276$ the cubic has nonsquare discriminant and hence exactly one root $y$ in the prime field. Indeed quadratic reciprocity gives $( {-23}/p)=(5/23)=-1$ in this progression. For odd unramified primes a squarefree cubic has nonsquare discriminant exactly when Frobenius transposes two roots. Primes in this progression have positive density, while among primes in any large dyad the divisors of the nonzero norms of $\beta^i-1$ for $i\le 2\lceil\log_2(2p)\rceil^2$ number only polynomially many in $\ln p$ (use the upper endpoint of the dyad for the cutoff). Hence we can require $y$ to have order greater than $2m^2$.

Fix $0<\delta<1$, choose a power $q=3^a$ between $m^\delta/3$ and $m^\delta$, and take the unique $x$ with $x^q=y$. Since $p\equiv2\bmod3$, taking $`q`$th powers preserves order. Index the blocks from zero. The triples of block indices $`\{3j,3j+1,3j+5\}`$ lying in $[0,w)$ are disjoint, since the three offsets have distinct residues modulo three. They cover all but a bounded number of blocks. For any common prescribed weight $k$, choose the same local $k$-subset on the three blocks of each triple. Its total contribution vanishes because $1+y+y^5=0$. Fix the leftover blocks. One residue therefore has at least $\bigl(\binom qk\bigr)^{w/3-O(1)}$ representatives, giving min-entropy at most $(2w/3+O(1))\ln\binom qk$. For $k=1$, (6) simultaneously gives collision entropy $(1-o(1))w\ln q$.
