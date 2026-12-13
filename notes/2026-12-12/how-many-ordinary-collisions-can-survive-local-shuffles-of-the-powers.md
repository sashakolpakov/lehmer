# How many ordinary collisions can survive local shuffles of the powers?

Let $n=\lfloor\log_2p\rfloor$, let $x\in\mathbb F_p^\times$ have order at least $2n$, and let $Y$ count the distinct binary subset sums of the first $n$ powers of $x$. Sample two independent fair binary words conditioned on having the same sum. In each consecutive block, apply the same independent uniform permutation to both words. Write $s$ for the probability, over the conditioned pair and the shuffles, that their sums still agree.

There is an absolute choice of blocks of length at most $2\lceil\log_2 n\rceil+4$ with the following implication. For each fixed $A>0$ and all sufficiently large $n$,
```math
        s\ge n^{-A}
        \quad\Longrightarrow\quad
        \ln Y\ge n\ln 2-O_A((\ln n)^2).                            \tag{1}
```
In particular a polynomial survival probability forces almost one bit of ordinary support growth per position. With just the disjoint pairs of consecutive sites as blocks the same assumption gives
```math
                \ln Y\ge \lfloor n/2\rfloor\ln(8/3)-O_A((\ln n)^2).
                                                                        \tag{2}
```
These are bounds on the original single reading. Both estimates apply when full digit reversal preserves every collision. Along every hypothetical sequence with $\ln Y=o(n)$, survival under the indicated local shuffles is at most $\exp[-c n(\ln\ln n/\ln n)^3]$, even for the pair blocks.

## A fixed spectral interval for adjacent swaps

On signed differences with their unconditioned product law let $T_j$ interchange sites $2j$ and $2j+1$ for $0\le j<M$, where $M=\lfloor n/2\rfloor$. The $T_j$ are commuting self-adjoint involutions. Write $h$ for the indicator of an ordinary return, $\rho=\mathbb Eh$, and set
```math
    \Delta=\frac{1}{2M}\sum_{j\lt M}(I-T_j),\qquad
    \mu_h(I)=\frac{\|{\bf1}_I(\Delta)h\|_2^2}{\rho}.
```
This is a probability measure on $[0,1]$. For $J$ the number of unequal pairs of difference digits let $f=h{\bf1}_{J\ge M/4}$, and use the same denominator $\rho$ in $\mu_f$. Let $R$ be the dissociated rank of the $M$ powers of $x^2$. Then
```math
  1/Y\le\mu_f(\{0\})+2e^{-9M/32},\qquad
  \mu_f([0,1/16])\le e^{-R/512}.
```
For the full return vector and every $\epsilon>0$,
```math
      \mu_h\big(\{|\lambda-5/16|>\epsilon\}\big)
      \le 2e^{-\epsilon^2R/8}+2Y e^{-2\epsilon^2 M}.
```
In particular on any sequence with $\ln Y=o(n)$ and the stated order, the mass outside every fixed open interval around $5/16$ is $O_\epsilon(\exp[-c_\epsilon n(\ln\ln n/\ln n)^3])$. Here the all-prime rank bound at $x^2$ applies at the half-width. [Dissociation estimate](../../solved-conjectures/research/lehmer-mahler-measure/binary-subset-sums-on-arbitrary-masks-of-geometric-powers.md)

Consequently, in the high-order prime formulation of Lehmer it suffices to prove that the mass at the single eigenvalue zero is at most $e^{-c n}$ for some absolute $c>0$. Conversely, a uniform positive exponent for $Y$ implies $\mu_f([0,1/16])\le e^{-c'n}$ for some fixed $c'>0$, since splitting the sites by parity and using the shattering bound below then give $R\gg M$. The same equivalence holds on a density-one set of primes and may be restricted to the marks where only identity and full reversal preserve every binary collision. [Restricted finite-field criterion](which-position-permutations-preserve-all-ordinary-binary-collisions.md#descent-and-the-prime-criterion) · [Published finite-field formulation, Theorem 4](https://arxiv.org/pdf/1810.13363#page=3)

To prove the estimates, condition first on a swap orbit, fixing the unordered digits in every pair and any unpaired last digit. The conditional law gives independent fair orientations on its $J$ unequal pairs. In these coordinates $h$ is the indicator of one specified value of a sum of independent binary choices. Its increments are $(1-x)x^{2j}$ times signs and magnitudes $1$ or $2$. On this cube the Walsh character indexed by a set $S$ of active coordinates has eigenvalue $|S|/M$ for $\Delta$. On each orbit admitting a return, give $S$ probability proportional to the squared Walsh coefficient of $h$. In the spectral measure $\mu_h$ these orbit laws mix with the original orbit distribution conditioned on a return, by Parseval. The measure $\mu_f$ omits the orbits with $J<M/4$.

The mass at zero has a direct formula in the prime cycle. For each orbit $\tau$ let $b_\tau$ be its probability under the unconditioned difference law, $j_\tau$ its number of unequal pairs, and $q_\tau$ the fraction of its $2^{j_\tau}$ orientations whose weighted sum vanishes modulo $p$. Projection onto the constants on each orbit gives

```math
       \mu_f(\{0\})=
       \frac{\sum_{\tau:\,j_\tau\ge M/4}b_\tau q_\tau^2}
            {\sum_\tau b_\tau q_\tau}.
```

Whenever a set $D$ of active increments has distinct binary sums, the random membership bits on $D$ in $S$ are independent and fair under the orbit spectral law. Indeed, hold all orientations outside $D$ fixed. On $D$ the indicator of a return is zero or is supported at a single point. Every partial Walsh coefficient on $D$ then has the same absolute value for this choice outside $D$. Parseval on the remaining coordinates makes the total spectral mass for $S\cap D=A$ equal for all $A\subseteq D$.

On every orbit retained by $f$, at least $M/8$ active pairs have a common absolute increment multiplier. Intersect these with a translate of a largest dissociated set of the powers of $x^2$. Averaging over the $2M-1$ shifts, as below, gives a dissociated subset of size $r=\lceil R/16\rceil$. The marginal identity gives the finite upper bound $\mu_f([0,k/M])\le2^{-r}\sum_{j=0}^{\min(k,r)}{r\choose j}$ for nonnegative integers $k$.

Take a largest dissociated set of exponent indices in the length-$`M`$ list of powers of $x^2$ and its translates by the $2M-1$ shifts from $1-M$ through $M-1$. Intersect each translate separately with the active indices of magnitude one and magnitude two. Each of the resulting $N=2(2M-1)$ sets $D$ has distinct signed binary sums since a common scaling and individual sign changes preserve dissociation. Every active index belongs to exactly $R$ of these sets. By Hölder's inequality with $N$ equal exponents and the fair-bit identity,
```math
  \mathbb E_{\rm orbit}\exp(u(|S|-J/2))
   \le\prod_D \cosh(uN/(2R))^{|D|/N}
   \le\exp\big(u^2JN/(8R)\big)
```
for all real $u$. Thus each one-sided tail at distance $w>0$ from $J/2$ has probability at most $\exp[-2Rw^2/(JN)]$ for $J>0$. On the truncated orbits, $|S|/M\le1/16$ lies at least $M/16$ below the mean in cardinality units, giving the fixed-interval bound because $JN\le4M^2$. For the full measure, $J$ before conditioning is binomial with parameters $M,5/8$. The conditional probability of $|J/M-5/8|>\epsilon$ is at most $2Y e^{-2\epsilon^2M}$, since $1/\rho\le Y$. On the other orbits apply the two tails with $w=\epsilon M/2$. An orbit with $J=0$ has $S$ empty deterministically and satisfies the centered estimate as well.

Finally constants lie in the kernel of $\Delta$. Before conditioning the probability of $J<M/4$ is at most $\delta=e^{-9M/32}$ by the same binomial bound. Therefore $`\mu_f(\{0\})\ge (\max(0,\rho-\delta))^2/\rho\ge\rho-2\delta`$. Since $1/Y\le\rho$, this proves the first displayed inequality. For square-stable units of small positive logarithmic Mahler measure $H$ at widths with $d\ln(2n)=o(nH)$, the mass in every shrinking interval $[0,a_n]$ is $\exp[-(1+o(1))nH]$, including the zero eigenspace. [Sharp exponent from adjacent pair shuffles](the-mahler-exponent-of-the-zero-sector-for-adjacent-swaps.md)

## An estimate for one prescribed signed difference

Put $M=\lfloor n/2\rfloor$. Partition the first $2M$ sites into consecutive even blocks of lengths $L_1,\ldots,L_b$. Leave a possible final site fixed. Write $D_i$ for the difference of the bits at position $i$. Before conditioning, the $D_i$ are independent with probabilities $1/4,1/2,1/4$ at $-1,0,1$. For a fixed vector $D$ let $K$ count, over all the blocks, the entries different from a most frequent value in their own block. Ties may be resolved arbitrarily. Let $R$ be the maximum size of a set of sites with distinct binary sums among $1,x^2,\ldots,x^{2M-2}$. There is an absolute $c>0$ such that for every target $u$,
```math
 \Pr_\sigma\!\left(\sum_i D_{\sigma(i)}x^i=u\right)
                  \le 2\exp(-cRK/M).                                 \tag{3}
```
The conditional law of the original difference does not enter (3).

First distribute the entries uniformly within each block. Pair successive sites starting at the first site of every block, and let $B$ count pairs of distinct entries. Within a block of length $L$ and multiplicities $r_a$, the expected contribution to $B$ is $(L^2-\sum_a r_a^2)/(2(L-1))$, at least half its minority count. The event $B<K/4$ has probability at most $e^{-K/128}$ for $K>0$. For a proof, label the minority entries and reveal just their positions, uniformly without replacement inside each block. The remaining entries all have the majority value. Interchanging two possible placements of the next label bijects the completions by a transposition of sites. It changes $B$ by at most two. The $K$ conditional-mean martingale differences are thus bounded in absolute value by two. Azuma's inequality and $\mathbb E B\ge K/2$ give the displayed tail.

Now flip the two entries of each adjacent pair independently with probability one half. The full permutation is still uniform within each block. Given the first shuffle, every unequal pair supplies a fair binary choice with increment $(1-x)x^{2j}$ times one of $\pm1,\pm2$. At least $B/2$ pairs have the same absolute multiplier. In any selection of $h$ positions of the $M$ powers of $x^2$ there are at least $hR/(2M-1)$ positions with distinct binary sums. Translate a largest such set through all $2M-1$ shifts meeting the interval. The intersections with the selection have total size $hR$, and multiplying by a common power preserves distinctness. Reversing signs of individual generators translates their binary sumset. Fixing all flip bits except these independent positions bounds the probability of any prescribed result by $2^{-BR/(2(2M-1))}$. Combining with the martingale bound proves (3), for example with $c=1/128$. [Mask estimate for geometric powers](../../solved-conjectures/research/lehmer-mahler-measure/binary-subset-sums-on-arbitrary-masks-of-geometric-powers.md)

## Counting the exceptional differences

Let $\rho$ be the unconditioned collision probability. Cauchy–Schwarz gives $Y\ge1/\rho$. Put $q_L=2^{-L}(1+2^{1-L})$, the unconditioned probability that all $L$ differences on one block are equal, and let
```math
               k=\min\left(2M,\left\lceil
                        \frac{128M}{R}\ln\frac4s\right\rceil\right).
```
Given any original collision with $K>k$, its chance of surviving the shuffle is at most $s/2$ by (3). Hence the unconditioned probability of $K\le k$ is at least $\rho s/2$. For any vector with $K\le k$, choose a block-constant vector from which it differs on at most $k$ sites. A change of one digit increases its probability by a factor at most two and admits at most two replacement values. Summing over centers, positions and changes gives the finite inequality
```math
   Y\ \ge\ \frac{s}{2}
    \left(\prod_{j=1}^b q_{L_j}\;
            \sum_{a=0}^k {2M\choose a}4^a\right)^{-1}.                 \tag{4}
```
The possible last site was integrated freely. All of (3) and (4) also hold for arbitrary widths, primes greater than two and $x\ne0,1$.

For (1) take the smallest even $L\ge\log_2 n$. Partition into blocks of size $L$ and merge any even remainder into the last full block. For sufficiently large $n$ their lengths lie between $L$ and $2L-2$ and $\prod q_{L_j}\le 2^{-2M}\exp(O(1))$. For (2), every $L_j=2$ and $q_2=3/8$.

At the asserted orders the all-prime dissociation bound on the half-word at $x^2$ gives $R\gg M(\ln\ln n/\ln n)^3$. In fact its order is at least $n$ and its width is at most $\log_2p$. Thus $s\ge n^{-A}$ first gives $k=O_A(\ln n (\ln n/\ln\ln n)^3)=o(n/\ln n)$. The logarithm of the binomial sum in (4) is $o(n)$, yielding a positive absolute linear lower bound on $\ln Y$ in both constructions. This improves the rank estimate in the same word. In fact $Y\le2|S_M(x^2)|^2$ by splitting into even and odd sites. The shattering bound gives $|S_M(x^2)|\le\sum_{j\le R}{M\choose j}$, forcing $R\gg M$ after the first estimate. Now $k=O_A(\ln n)$, and the binomial sum has logarithm $O_A((\ln n)^2)$. Substitution proves (1) and (2). [Dissociated rank and binary shattering](../../solved-conjectures/research/lehmer-mahler-measure/binary-subset-sums-on-arbitrary-masks-of-geometric-powers.md#support-size-and-dissociation)

More generally, for either construction $\ln(1/s)=o(R)$ implies $k=o(n)$. The binomial sum is then $e^{o(n)}$. This forces $\ln Y\ge M\ln(8/3)-o(n)$ in (2), or $\ln Y\ge n\ln2-o(n)$ in (1). Quantitatively, if $\ln Y=o(n)$, a sufficiently small absolute multiple of $R$ as an upper bound for $\ln(4/s)$ contradicts (4) for large $n$. Consequently $s\le e^{-c'R}$ there.

## A second moment independent of the dissociated rank

For the untruncated indicator $g$ of every ordinary return, let $\mu_g$ be its spectral probability measure for the same adjacent-swap operator, normalized by $\rho$. Then

```math
   \int(\lambda-5/16)^2\,d\mu_g(\lambda)
                    \ll\frac{1+\ln Y}{M}.                             \tag{7}
```

In particular, on any sequence with $\ln Y=o(n)$ the measure converges to a point mass at $5/16$. The lower estimate in (6) still forces $e^{-o(n)}$ mass at the single eigenvalue zero on that sequence. Thus weak convergence of the spectrum seen by the return indicator cannot by itself supply the needed exponential tail.

Indeed $I-2\Delta=M^{-1}\sum_jT_j$. Given an ordinary return, write $v$ for the fraction of adjacent pairs with equal difference digits. The first moment of $I-2\Delta$ against $\mu_g$ is exactly $\mathbb E(v\mid\mathrm{return})$, since swapping one unequal pair changes the sum. Its second moment samples two swaps independently with replacement. Both inactive swaps preserve the sum. Pairs of nonzero changes can cancel in at most $4M$ ordered pairs of distinct sites, since each increment has the form $(1-x)x^{2j}$ times one of four nonzero signed coefficients and the $x^{2j}$ are distinct. Repeating the same site costs at most another $M$ choices. The second moment differs from $\mathbb E(v^2\mid\mathrm{return})$ by at most $5/M$. Unconditionally $Mv$ is binomial with parameters $M,3/8$. Integrating its squared-deviation tail after multiplying the Hoeffding bound by the conditioning cost $1/\rho\le Y$ gives $\mathbb E((v-3/8)^2\mid\mathrm{return})\ll(1+\ln Y)/M$. The two moment identities prove (7).

## A sparse partial reversal at the same prime

For a second experiment, pair site $i$ with site $n-1-i$ for $i<M$. Swap each reflected pair independently with probability $t$. Write $s_\mathrm{ref}(t)$ for the conditional survival probability. On any sequence with $\ln Y=o(n)$ and order at least $2n$, at each fixed real $z\ge0$,
```math
             s_\mathrm{ref}(z/M)\longrightarrow e^{-5z/8}.             \tag{5}
```
If every collision survives full reversal then $s_\mathrm{ref}(1-t)=s_\mathrm{ref}(t)$ for every $t$. Thus (5) applies also near full reversal at those marks.

Indeed let $J$ count reflected pairs with distinct difference digits. Unconditionally $J$ is binomial with parameters $M,5/8$. Conditioning on a collision costs a factor of at most $Y=e^{o(n)}$, so $J/M\to5/8$ in conditional probability by the binomial tail bound. For each active pair put $a_i=(D_i-D_{n-1-i})(x^{n-1-i}-x^i)$. These are nonzero under the order assumption. Any given nonzero value occurs at most eight times. There are four choices of the signed digit difference; for each choice the equation in $y=x^i$ is quadratic since $x^{n-1-i}=x^{n-1}/y$. The residues $x^i$ are distinct.

The empty selection from these $J$ pairs preserves the collision with probability $(1-z/M)^J$. Conditional on selecting exactly $h\ge1$ active pairs, choose their indices in random order. Given the first $h-1$, at most eight of the remaining $J-h+1$ choices can complete a zero sum. At fixed $z$ the number selected is tight uniformly in $M$, while $J\to\infty$ in conditional probability. Hence all nonempty selections contribute $o(1)$ and bounded convergence proves (5). Complementing all the swap choices gives the same collision answer under exact reversal invariance, proving the symmetry.

At the prime $503$, the mark $52$ has width eight and $222$ ordinary sums. Full reversal preserves every collision. Uniform shuffles of the adjacent pairs have survival probability $545/656$, and uniform shuffles within the two blocks of four have survival probability $4649/5904$. Independently swapping reflected pairs with probability $1/8$ or $7/8$ gives the same survival probability $19697/20992$. The verifier computes the local shuffle answers both by permuting ordinary words and by enumerating the signed differences with prescribed digit counts on each block. [Exact small-prime enumeration](verify_local_shuffle_survival.py)
