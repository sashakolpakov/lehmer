# The leading collision exponent at exactly balanced composition

Let $`P`$ be the minimal polynomial of a nontorsion algebraic unit $`\alpha`$ of degree $`d`$, and put $`H=\log M(P)`$. Choose disjoint ordered sets $`U,V\subset\{0,\ldots,N-1\}`$ of size $`\lfloor N/4\rfloor`$ uniformly. Let $`D_N^{\rm ord}`$ be the probability that $`\sum_{i\in U}\alpha^i=\sum_{i\in V}\alpha^i`$. With absolute implied constants, for sufficiently small $`H>0`$ and $`d\log(2N)\le NH^3`$,

```math
                    -\log D_N^{\rm ord}=NH+O(NH^2).                 \tag{1}
```

For $`N=p`$ prime let $`D_p`$ denote the corresponding probability in $`\mathbb Z[\zeta_p]/(P(\zeta_p))`$. Let $`E_p`$ be the success probability for a uniform noncrossing perfect matching on a uniform support of size $`2\lfloor p/4\rfloor`$, with every left endpoint positive. If $`H\to0`$ and $`L=\log(3d)`$, a proportion tending to one of primes in $`[dL^{10},2dL^{10}]`$ satisfy

```math
                 -\log D_p=pH+O(pH^2),\qquad
                 -\log E_p=pH+O(pH^2).                              \tag{2}
```

The exponent in these fixed-composition counts has the same leading coefficient as the exponent for independent subsets. This holds in every signature and also gives the upper bound on $`-\log D_p`$ for every prime satisfying the size condition in (1). [Prime-period estimate for the independent cube](counting-integer-cube-pairs-in-a-prime-period-ideal.md#passing-to-the-finite-prime-period-quotient).

## The ordinary collision and its support tilts

For a length $`l`$ word take independent digits with probabilities $`(1/4,1/2,1/4)`$ on $`(-1,0,1)`$. Write $`Z=\sum_{j<l}\xi_j\alpha^j`$ and $`S=\#\{j:\xi_j\ne0\}`$. At $`d\le l\le N`$,

```math
                 \Pr(Z=0)\ge \exp(-lH-B),\qquad B=C_0d\log(2N)      \tag{3}
```

for an absolute $`C_0`$. The difference word comes from two independent fair binary words, so Cauchy–Schwarz bounds its zero probability below by the inverse of the number of binary evaluations. In the Minkowski embedding of $`\mathbb Z[\alpha]`$, translate a fundamental parallelepiped of the power basis to each distinct evaluation. At the embedding $`z`$, these disjoint tiles have coordinates of absolute value at most $`(l+d)\max(1,|z|)^{l-1}`$. Their joint volume is at most $`(C N)^d e^{(l-1)H}`$, using disks at the complex places. Each tile has volume $`2^{-r_2}\sqrt{|\mathop{\mathrm{disc}} P|}\ge 2^{-d/2}`$, giving (3).

Write $`\Pr_u`$ for the symmetric ternary law with single-sign probability $`u`$. We use the following upper bound for its zero atom, throughout $`1/6\le u\le1/3`$,

```math
                   \Pr_u(Z=0)\le \exp(-lH+C l\eta+C).              \tag{4}
```

In every signature one may take $`\eta=H^3`$ with absolute constants. On the entire circle its characteristic function satisfies

```math
 \big|1-2u(1-\cos t)\big|
          \le 1-(1-\cos t)/3=(2+\cos t)/3 .
```

For the upper side this uses $`2u\ge1/3`$. For the lower side use $`(2u+1/3)(1-\cos t)\le2`$. The right side is the characteristic function of the digit with single-sign probability $`1/6`$. Integrate the product over the dual torus of the ordinary additive lattice. The modulus comparison at every digit bounds the target zero probability by the zero probability of that comparison digit. Its Gaussian comparison gives (4) with cubic rate loss. [Fixed ternary comparison, inequality (1)](biased-binary-differences-and-the-largest-polynomial-residue-class.md).

## Choosing two long blocks and a correction block

The following argument uses (3) and (4) with $`\Delta=\eta+B/N`$, where $`\Delta/H`$ is sufficiently small. It gives

```math
        -\log D_N^{\rm ord}\le NH+O\!\left(N\sqrt{H\Delta}\right).  \tag{5}
```

Let $`v`$ be an integer of the same parity as $`N`$ within two of $`N\sqrt{\Delta/H}`$, and put $`m=(N-v)/2`$. Thus $`m\asymp N`$, and $`v\ge d`$ since $`B\ge d\log(2N)`$ and $`N\Delta\ge B`$. Constants below may depend on those in (4). All lengths and frequencies used below are valid once $`H`$ and $`\Delta/H`$ are sufficiently small and $`N`$ is sufficiently large; the size condition in (1) ensures these ranges as $`H\to0`$.

Under the fair difference law, $`S`$ is binomial with parameters $`m,1/2`$. Multiplying the word probability by $`e^{\theta(S-m/2)}`$ and normalizing changes the single-sign probability to $`u=e^\theta/[2(1+e^\theta)]`$. For $`|\theta|\le\log2`$ this belongs to $`[1/6,1/3]`$, and the normalizing moment is $`\cosh(\theta/2)^m\le e^{m\theta^2/8}`$. Applying (4) after tilting, with $`\theta=\pm4\epsilon`$, gives

```math
 \Pr\big(Z=0,\ |S-m/2|\ge m\epsilon\big)
       \le 2\exp\big(-mH+C m\eta+C-2m\epsilon^2\big).
```

Take $`\epsilon=K\sqrt{\Delta}`$ with a fixed $`K`$ sufficiently large for (3) and (4). Since $`N\Delta\ge B`$ and $`m\asymp N`$, the tail is at most half the lower bound (3). There are at most $`(m+1)^2`$ pairs of positive and negative counts. Some exact pair $`(a,b)`$ with $`|a+b-m/2|\le m\epsilon`$ therefore contributes joint zero probability at least $`e^{-mH-B}/[2(m+1)^2]`$.

Use this type in the first $`m`$ sites and type $`(b,a)`$ in the next $`m`$ sites, requiring ordinary zero in each. Negating the digits preserves the probability and the zero event. Each sign now occurs $`a+b`$ times. On the last $`v`$ sites require $`t'=\lfloor N/4\rfloor-a-b`$ copies of each sign, so

```math
                  t'/v=1/4+O\big((1+m\epsilon)/v\big)
                       =1/4+O(\sqrt H).
```

The probability of this exact composition under the independent fair differences is at least $`\exp[-O(vH+\log(2v))]`$. Indeed Stirling's formula incurs $`O(\log(2v))`$ in the logarithm, and the relative entropy of the three proportions $`(x,1-2x,x)`$ against $`(1/4,1/2,1/4)`$ is $`O((x-1/4)^2)`$ near $`x=1/4`$. Conditional on these counts, all disjoint signed sets of the specified sizes have equal probability.

The power-law comparison for disjoint subset sums applies uniformly whenever $`.24v\le t'\le.26v`$. In its proof replace $`t=\lfloor v/4\rfloor`$ by $`t'`$. The repeated graph uses $`3t'`$ sites. With graph parameter $`s\ge16`$ its fixed weight is at most $`1.5t'\le.39v`$, and its weight plus spare sites is at least $`v-1.5t'-t'/(2s)>.60v`$. This contains the whole required central weight interval. Taking the small absolute collision threshold smaller if necessary ensures $`t'\ge2s`$. By (3) the ordinary independent collision on these $`v`$ sites has cost at most $`vH+B`$. Here $`B/v=O(\sqrt{H\Delta})`$, so the threshold holds. The conditional probability of ordinary zero in this correction block is at least $`\exp[-O(vH+B+1)]`$. [Power-law proof and its graph parameters](a-power-law-for-the-fixed-balanced-cube-collision.md#embedding-the-edges-at-the-prescribed-difference-size).

Concatenating the three independently chosen blocks preserves ordinary zero. The joint cost of zero and the prescribed global composition is at most $`2mH+O(vH+B+\log(2N))`$ in the negative logarithm. Conditioning on the global composition increases this lower probability bound since the constructed event already has that composition. As $`vH\asymp N\sqrt{H\Delta}`$ and $`B\le N\Delta`$, this gives (5). Conversely the unconditional zero probability is at least its central type probability times $`D_N^{\rm ord}`$. That type probability is comparable to $`1/N`$, so (4) gives $`-\log D_N^{\rm ord}\ge NH-O(N\eta+\log(2N))`$. Substituting $`\eta=H^3`$ and $`B/N=O(H^3)`$ proves (1).

Ordinary zero implies zero in the prime-period quotient at every prime. At the good one-layer primes the unconditional native collision has rate $`H+O(H^3)`$, which gives the other direction of (2) by the same central type probability. Dobrowolski's bound gives $`d\log(2p)/p=o(H^3)`$ in the stated window. The cycle-rotation inequalities change the log probability by at most $`O(\log p)`$ for the noncrossing matching. [Prime window and Dobrowolski estimate](counting-integer-cube-pairs-in-a-prime-period-ideal.md#passing-to-the-finite-prime-period-quotient). [Noncrossing rotations](one-balanced-subset-sum-count-for-the-cube-collision.md#a-noncrossing-matching-on-the-full-cycle).

For Salem inputs, the upper atom bound for each fixed Dyck pattern and the lower bound (2) on their average imply that a fraction at least $`\exp[-O(pH^2)]`$ of all patterns have a support that attains zero. [Counting patterns with a zero placement](endpoint-slides-in-a-fixed-sign-pattern.md#counting-the-matching-patterns-that-admit-a-zero-placement).

## A bounded number of contracting roots

For fixed $`s`$ contracting conjugates counted with multiplicity, take $`T=d^2e^{4/H}`$. For all but at most $`d/2`$ primes in $`[T,2T]`$, both rates in (2), divided by $`p`$, equal $`H+O_s(H e^{-c_s/H})`$ for some $`c_s>0`$. In particular, for a Salem number one may take $`c_1=1/6`$.

To see this, the same common characteristic-function envelope satisfies

```math
           (2+\cos t)/3\le \exp[-2t^2/(3\pi^2)]
                             \qquad(-\pi\le t\le\pi).
```

This follows from $`1-\cos t\ge2t^2/\pi^2`$. The discrete Gaussian comparison on a block therefore applies with variance factor $`\rho=8/(3\pi^2)`$, uniformly over all tilts in (4). For $`s`$ fixed it gives $`\eta=H e^{-c'_s/H}`$ with $`c'_s>0`$; decrease this constant to at most one when needed. In the scalar case the Gaussian lattice exponent is multiplied by $`\rho`$, so one can take $`c'_1=(\pi^2/8)\rho=1/3`$. A final incomplete block of length $`O(1/H)`$ in (4) costs $`O(1)`$ in the logarithm, by dropping its Fourier moduli before comparison. This whole comparison can be integrated on the dual torus of $`\mathbb Z[\alpha]`$, where the comparison word is tested first for ordinary zero and then in the contracting space. [Block comparison and its scalar exponent](a-single-binary-layer-at-exponential-accuracy-in-prime-period-quotients.md#a-scalar-choice-with-an-explicit-exponent). [Variance rescaling for Fourier moduli](a-single-binary-layer-at-exponential-accuracy-in-prime-period-quotients.md#every-prescribed-ordered-sign-sequence).

In this window $`d\log(2p)/p=o(\eta)`$. For example, after division by $`\eta`$ it is bounded by an absolute constant times $`(\log(2d)+1/H)e^{-(4-c'_s)/H}/(dH)`$. Equation (5) gives the claimed rate loss with $`c_s=c'_s/2`$. The independent native cube bound and the rotation factors supply the opposite bounds. [Native estimate and exceptional primes](a-single-binary-layer-at-exponential-accuracy-in-prime-period-quotients.md#native-periods).
