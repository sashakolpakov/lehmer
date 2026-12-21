# The cumulative loss of information about the first bit

## A rational test at two widths

Let $p$ be an odd prime of bit length $n$ and let $x$ have order at least $n$ modulo $p$. For each $j\ge1$ and residue $y$, let $u_j(y),v_j(y)$ count the subsets of $[0,j)\cap\mathbb Z$ whose powers of $x$ sum to $y$, respectively containing and omitting position zero. Use the rational number

~~~math
       Q_j(p,x)=2^{-j}\sum_{y:u_j(y)+v_j(y)>0}
                  \frac{(u_j(y)-v_j(y))^2}{u_j(y)+v_j(y)} .
~~~

Fix an integer $R\ge2$. At each $n\ge R$ put

~~~math
      v_R(n)=\min_{p,x}
         \left(Q_{\lfloor n/R\rfloor}(p,x)-Q_{Rn}(p,x)\right)\ge0 ,
~~~

using all eligible pairs of that bit length. The difference is four times the increase in optimal mean squared prediction error for the first bit when independent extra powers are added to the sum. Each of the two counts uses one ordinary binary word length.

**Theorem.** Exactly one of the following alternatives holds.

1. The numbers of distinct ordinary sums at length $n$ are bounded below by $\exp(cn)$ for an absolute $c>0$ at every sufficiently large eligible input. Then for some fixed $R$ we have $\liminf_n v_R(n)>0$.
2. Uniform exponential growth fails. Then for **every** fixed $R$,

~~~math
                 \sum_{n=R}^N v_R(n)=O_R(\ln N).                     \tag{1}
~~~

In particular it suffices for uniform growth to prove the following inequality for one fixed $R$,

~~~math
      \boxed{\displaystyle
            \limsup_{N\to\infty}\frac1{\ln N}
                    \sum_{n=R}^N v_R(n)=+\infty .}                   \tag{2}
~~~

The same equivalence holds with $N$ replaced by the Abel parameter, in the form

~~~math
       \limsup_{z\uparrow1}
          \frac{\sum_{n\ge R}v_R(n)z^n}{\ln(1/(1-z))}=+\infty .
                                                                        \tag{3}
~~~

One may also restrict the minimum to orders above $p^{0.49}$, starting sufficiently late. The conclusion in the second case even holds with the minimum replaced by an upper bound valid for a positive proportion of primes in each sufficiently large dyad, using a suitable multiplier at each of them. No estimate of the form (2) is proved here.

## From rational counts to a conditional variance

Let $Y_j$ be the sum chosen by $j$ independent fair bits, $B$ the first bit, and $H_j$ the Shannon entropy of $Y_j$ in nats with $H_0=0$. Define

~~~math
        d_i=H_{i+1}-H_i=\mathsf I(B;Y_{i+1}) .
~~~

The equality holds since removing the first bit leaves $i$ independent sites scaled by $x$. Both $d_{j-1}$ and $Q_j$ are nonincreasing in $j$. Indeed let $b_j=\Pr(B=1\mid Y_j)$. For $k\ge j$ the sum $Y_k$ adds independent noise to $Y_j$, whence $b_k=\mathbb E[b_j\mid Y_k]$. Thus

~~~math
 \begin{aligned}
      Q_j&=\mathbb E(2b_j-1)^2,
           &Q_j-Q_k&=4\mathbb E(b_j-b_k)^2,
      \\ d_{j-1}-d_{k-1}
        &=\mathsf I(B;Y_j\mid Y_k)
           &=\mathbb E\,D_{\rm KL}
             (\mathop{\mathrm{Ber}}(b_j)\Vert\mathop{\mathrm{Ber}}(b_k)).
 \end{aligned}                                                        \tag{4}
~~~

Giving the last $k-j$ bits together with $Y_k$ recovers $Y_j$ and gives the same posterior $b_j$. In particular the second line is precisely the extra information gained by revealing these distant bits given the full modular sum.

For the binary relative entropy the second derivative in its first parameter is at least four, giving

~~~math
    \tfrac12(Q_j-Q_k)\le d_{j-1}-d_{k-1}
       \le h_2\!\left(\tfrac12\sqrt{Q_j-Q_k}\right),                   \tag{5}
~~~

where $h_2$ denotes binary entropy. For the right side use $|h_2(u)-h_2(v)|\le h_2(|u-v|)$ by concavity and symmetry, then Jensen and Cauchy–Schwarz. The mean absolute difference is at most $1/2$ by (4).

If uniform growth holds, $H_n\ge c_0 n$ for some $c_0>0$ by the [support and entropy comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md). For $j=\lfloor n/R\rfloor$ and $k=Rn$ monotonicity gives

~~~math
      d_{j-1}\ge\frac{H_n-H_{j-1}}{n-j+1}
                         \ge c_0-\frac{\ln2}{R},\qquad
      d_{k-1}\le\frac{\ln p}{k}\le \frac{\ln2}{R}
~~~

for sufficiently large fixed $R$. This proves the first assertion by (5).

## Why the opposite bound is logarithmic

If growth fails, take a fixed nontorsion unit $\beta$ of degree $d$ with log Mahler measure $0<H<(\ln2)/(2R)$. Indeed along any sequence of vanishing log support per site, the [first-slope comparison and lift](the-full-mask-transition-at-the-original-width.md#comparing-the-first-slope-with-the-collision-count) provide units of log measure tending to zero. Fix one of these units once $R$ is chosen.

At every sufficiently large bit length a positive proportion of primes have an eligible reduction of this unit, even with order above $p^{0.49}$, by the [prime count](a-geometric-number-of-blocks-at-one-prime.md#choosing-reductions-that-attain-the-bound). All equalities through length $Rn$ agree with those at $\beta$, since the absolute norm of a nonzero difference is at most $(Rn)^d e^{RnH}<p$. Thus the same sequence of entropy increments at **one fixed unit** bounds the losses for all sufficiently large $n$.

Write $h=\lim_{j\to\infty} H_j(\beta)/j=\lim_i d_i(\beta)$ by monotonicity. We have

~~~math
          0\le H_j(\beta)-jh\le d\ln(8j).                             \tag{6}
~~~

Every pair of consecutive length-$`j`$ readings is determined by their combined sum up to at most $(2j+1)^d$ possibilities, by the [embedding packing argument (5)](../2026-12-17/the-first-width-of-an-ordinary-residue-at-the-measured-support-rate.md#the-native-support-and-its-rate). Indeed divide the first reading by $\beta^j$. In embeddings where $|\beta|\ge1$ the resulting differences have modulus at most $j$ by the first block. In embeddings where $|\beta|<1$ they equal differences of the second readings up to sign and have the same bound. Distinct normalized first readings differ by a nonzero algebraic integer since $\beta$ is a unit. Its maximum embedded modulus is at least one by its norm. Packing balls of radius $1/2$ around these points in the real space of dimension $d$ gives the claim.

The conditional entropy of the pair given its sum is therefore at most $d\ln(2j+1)$. Hence $2H_j(\beta)-H_{2j}(\beta)\le d\ln(2j+1)$. Iterating at doubled lengths and summing the geometric weights proves (6).

For each sufficiently large $n$, (5) now gives

~~~math
       0\le v_R(n)\le 2(d_{\lfloor n/R\rfloor-1}(\beta)-h).
~~~

Each increment on the right occurs at most $R$ times. The sum of the first $J$ excess increments equals $H_J(\beta)-Jh$. By (6) the total through $N$ is at most $2Rd\ln(8N)+O_R(1)$. This proves (1). The bound also gives

~~~math
           v_R(n)\ll_R\frac{\ln n}{n},\qquad
           \liminf_{n\to\infty} n v_R(n)<\infty
~~~

in this case, using monotonicity for the first assertion and harmonic summation for the second.

Finally (1) bounds the Abel series by $O_R(1+\ln(1/(1-z)))$ by summation by parts and Jensen on a geometric index. In the positive case a suitable $R$ gives growth at least a constant times $1/(1-z)$. This proves (3). The argument leaves a dichotomy between a positive cost at every sufficiently large bit length for some $R$, and a cumulative logarithmic cost for every $R$.

## Only the conjugates on the circle enter the logarithm

The argument gives a quantitative restriction on any unit $\beta$ satisfying $0<H<(\ln2)/R$, with the higher cutoff still ensuring the norm estimate through $Rn$ for all sufficiently large $n$. Let $d_0$ count its conjugates of modulus one, counting both members of each complex pair. Then

~~~math
       \boxed{\displaystyle
       \sum_{n=R}^N v_R(n)\le R d_0\ln N+O_{\beta,R}(1).}             \tag{7}
~~~

In particular even unbounded partial sums would rule out every such unit with no conjugate on the circle.

For the proof write $A,B'$ for the readings of two independent length-$`j`$ words and $Y=A+\beta^j B'$. Given $Y$, only $Z=\beta^{-j}A$ needs to be specified. In an embedding $\sigma$ with $|\sigma\beta|>1$, the diameter of the possible values of $\sigma Z$ is at most $1/(|\sigma\beta|-1)$ by the geometric sum. For $|\sigma\beta|<1$ use $Z=\beta^{-j}Y-B'$ to bound this diameter by $1/(1-|\sigma\beta|)$. In the remaining embeddings the **unconditional** variance $\mathbb E|\sigma Z-\mathbb E\sigma Z|^2$ is $j/4$ by independence.

Use real coordinates and one real and one imaginary coordinate for each conjugate pair. The lattice given by the integer span of the first $d$ powers of $\beta$ has fixed positive covolume in this space by the Vandermonde determinant. It contains $Z$ because $\beta^{-1}$ belongs to $\mathbb Z[\beta]$. Add independent uniform noise on a bounded fundamental parallelepiped. Conditional differential entropy after this addition equals the original conditional discrete entropy plus the log covolume, by disjointness up to sets of measure zero. The differential entropy is bounded above by the sum of the scalar Gaussian upper bounds $`\tfrac12\ln(2\pi e\,\mathrm{Var})`$ for the conditional coordinates. This follows from nonnegativity of relative entropy against the product of the matching Gaussians.

Average over $Y$ and apply Jensen. Each coordinate off the circle costs $O_\beta(1)$ by the conditional diameter bound. Each of the $d_0$ real coordinates on the circle costs at most $\tfrac12\ln j+O_\beta(1)$, since mean conditional variance is at most unconditional variance and the independent noise adds bounded variance. Thus

~~~math
       2H_j(\beta)-H_{2j}(\beta)
          =\mathsf H(Z\mid Y)\le(d_0/2)\ln j+O_\beta(1).
~~~

Doubling gives $H_j(\beta)-jh\le(d_0/2)\ln j+O_\beta(1)$ and the argument after (6) proves (7).

## The exact threshold in the longer width

We can separate the two width parameters. Let $`h_*`$ be the [infimum of Shannon entropy rates](a-geometric-number-of-blocks-at-one-prime.md#the-abel-minimum-and-the-individual-widths) of the ordinary readings at nontorsion units. Define $`T_*=(\ln2)/h_*`$ with value $+\infty$ if $`h_*=0`$. For real $T>0$ and integer $D>1/T$ use

~~~math
          v_{D,T}(n)=\min_{p,x}
             \left(Q_{\lfloor n/D\rfloor}-Q_{\lfloor Tn\rfloor}\right)
~~~

for sufficiently large $n$. In this section restrict the order to be above $n^2$, or alternatively above $p^{0.49}$.

* For $`T<T_*`$ every fixed $D>1/T$ satisfies $\sum_{n\le N}v_{D,T}(n)=O_{D,T}(\ln N)$.
* For $`T>T_*`$ some fixed $D>1/T$ gives $\liminf_n v_{D,T}(n)>0$.

Thus the infimum of the $T$ permitting superlogarithmic growth for some $D$ is exactly $`T_*`$. In particular a proof of superlogarithmic growth at a specified $T$ would imply $`h_*\ge(\ln2)/T`$. No claim at equality is needed.

### Below the threshold

Fix a nontorsion unit $\beta$ of Shannon rate $h<(\ln2)/T$. We may lack the norm bound for simultaneous transfer of every word at width $k=\lfloor Tn\rfloor$. Instead we show that the mean Shannon entropy loss at reduction there is exponentially small. Use the [random degree-one ideal experiment](a-geometric-number-of-blocks-at-one-prime.md#choosing-reductions-that-attain-the-bound). For the self-information $I_k$ of the realized algebraic value and a fixed $\eta>0$ with $T(h+2\eta)<\ln2$ we have

~~~math
     \Pr(I_k>k(h+\eta))\le e^{-c n}
~~~

for some $c>0$ and all large $n$. Indeed choose a fixed block length $l$ with $H_l(\beta)/l<h+\eta/2$. The sum of the independent block informations, each bounded by $l\ln2$, plus a bounded remainder dominates $I_k$. The bounded independent sum inequality gives the estimate.

The chance that two fixed distinct values merge is $O_{\beta,T}(n2^{-n})$. Conditional on the realized algebraic value, Jensen's inequality for the log ratio of its reduced mass to its original mass gives

~~~math
      0\le H_k(\beta)-\mathbb E H_k(x)
         \le \mathbb E\ln(1+C_{\beta,T}n2^{-n}e^{I_k})
         \le e^{-c'n}.
~~~

Use $I_k\le k\ln2$ on the exceptional event. Some eligible reduction has loss at most twice this bound, since the order restriction removes a vanishing fraction of ideals. At every shorter width the loss is at most that at width $k$. Indeed reduction is a deterministic function of the algebraic sum and data processing applies to the information it gives about the first bit, so the difference of the two entropy sequences is nondecreasing. Consequently at this reduction $d_{k-1}(x)\ge h-2e^{-c'n}$ while $d_{j-1}(x)\le d_{j-1}(\beta)$ for $j=\lfloor n/D\rfloor$. Equation (5) and the summation of (6) prove the logarithmic bound. The refinement (7) likewise holds with $D$ replacing $R$ in its coefficient and an additive constant depending on $\beta,D,T$.

### Above the threshold

We first prove a short width estimate. For each small fixed $\epsilon>0$, $u=\lfloor\epsilon n\rfloor$ and $w=(\ln p)/(3u)$, uniformly at our restricted orders,

~~~math
                 H_u(x)/u\ge h_*-O((1+w)e^{-2w}).                    \tag{8}
~~~

Here are details to ensure that a constant fraction of $n$ is allowed. Use the [minimizing spans](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans) of the integral evaluation kernel at threshold $w$. At lengths $a$ between $u$ and $2u$ a minimizing lattice has log determinant at most $aw<\ln p$ by testing the zero lattice. Thus it has positive codimension, and all integer points in its real span already vanish modulo $p$. Indeed a nontrivial evaluation there would give the kernel index $p$ in that integer span.

If the greatest-rank minimizing span at $u$ is nonzero, its codimension weakly decreases through $2u$ and is equal at some two consecutive widths $a,a+1$. At width $a$ the span therefore consists of all fitting multiples of one primitive polynomial $P$ with $P(x)=0$, by the [consecutive width argument](../../research/lehmer-mahler-measure/lifting-small-binary-supports-at-logarithmic-width-at-every-prime.md#following-the-congruence-lattice-as-the-word-grows). If the span at $u$ is zero, use $a=u$ directly in the next step.

Pad the first $u$ bits to length $a$ and project off the minimizing span. In any one modular fiber there are at most $\exp(O(u(1+w)e^{-2w}))$ distinct projections. For completeness, their differences lie in the projected kernel $\Gamma$, for which $e^{-w}\Gamma$ has every nonzero sublattice of covolume at least one by the minimizing property. The points lie in a ball of radius $\sqrt u/2$ about the projected cube center. With $s^2=e^{2w}/(4e(w+1))$, the [Gaussian mass bound (4.6)](https://arxiv.org/pdf/2610.29238#page=19) and the maximum of the translated Gaussian sum at the lattice give an upper count

~~~math
       \exp\!\left(\frac{\pi u}{4s^2}\right)
           \left(1-e^{-e^{2w}/(2e s^2)}\right)^{-2u}.
~~~

The maximum property follows by Poisson summation since all Fourier coefficients are nonnegative. This proves the asserted count.

If projections within each fiber distinguish the binary words, the conditional entropy of the word given its reading is at most the log of this bound. This gives (8) since $`h_*\le\ln2`$. Otherwise the span is nonzero and $P$ divides a nonzero signed word difference. Some irreducible factor vanishing at $x$ is monic with unit constant term up to sign, by removing initial zeros from that difference. It cannot be cyclotomic since the totient of the order exceeds $2u$ for large $n$. A root of this factor is a nontorsion unit. Its reading is determined by the projection because equal projections imply a difference divisible by $P$. Hence the entropy of that reading is at most $H_u(x)$ plus the log count just proved. It is at least $`u h_*`$, establishing (8).

Finally take $\epsilon$ small so that the error in (8) is less than one third of $`h_*-(\ln2)/T`$. Choose $D$ sufficiently large that $j=\lfloor n/D\rfloor$ is below $u$ and $(j-1)\ln2/u$ costs less than another third of this difference. Then

~~~math
      d_{j-1}\ge\frac{H_u-H_{j-1}}{u-j+1},\qquad
      d_{\lfloor Tn\rfloor-1}\le\frac{\ln p}{\lfloor Tn\rfloor}.
~~~

The gap stays positive. By (5) so does $v_{D,T}(n)$, completing the threshold proof.
