# Which walks of future binary steps fit inside the past?

Let $`x\ne0`$ belong to a field. Write $`S_j`$ for the subset sums of $`1,x,\dots,x^{j-1}`$, let $`Y_j=|S_j|`$, and write
```math
 V_j=x^{-j}S_j=\left\{\sum_{i=1}^j b_i x^{-i}:b_i\in\{0,1\}\right\}.
```
These normalized sets grow by inclusion, starting at $`V_0=\{0\}`$. Subsequent blocks of $`k`$ bits add the set $`S_k`$ to $`V_j`$, and $`|V_j+S_k|=Y_{j+k}`$.

Fix positive block widths $`k_1,\ldots,k_t`$. At step $`i`$ one may choose any displacement $`d_i\in S_{k_i}-S_{k_i}`$. Write $`T`$ for the set of partial sums of the chosen steps, including zero. The number of translates of this walk in $`V_j`$ means the number $`N_j(T)`$ of starts $`v`$ with $`v+T\subseteq V_j`$. Put $`K=\max_i k_i`$ and let $`s>1`$ be the unique real solution of
```math
                          \sum_{i=1}^t (s^{k_i}-1)=1.
```

**Finite growth certificate.** At every prime and every multiplier, absence of even one prescribed walk of those widths from $`V_n`$ gives
```math
 Y_n\ge Y_a s^{n-a-K+1},\qquad 0\le a\le n-K+1 .
```
In particular, test the three points $`0,1+x+x^2,2+2x+x^2`$. If they have no common translate in $`V_n`$, the ordinary sums grow by this bound with $`K=3`$ and $`s=1.174559410\ldots`$, the root of $`s^3+s^2=3`$. Checking only that $`2+2x+x^2\notin V_n-V_n`$ also suffices. All steps and the count use the original multiplier.

**Sharp threshold at one real expanding conjugate.** Fix an algebraic unit $`1<\lambda<2`$ all of whose other conjugates have modulus at most one. This includes Salem and Pisot units in this interval. On the list of widths above, every choice of steps has a translate in the native $`V_n`$ for all sufficiently large $`n`$ if and only if
```math
                         \sum_i(\lambda^{k_i}-1)<1 .
```
In the permitted range, for every fixed such walk,
```math
 \log N_n(T)=n\log\lambda+O_{\lambda,k_1,\ldots,k_t}(\log(2n)).
```
The same sharp threshold and count hold at the natural width $`n=\lfloor\log_2 p\rfloor`$ of every sufficiently large degree-one reduction of $`\lambda`$. For both Pisot and Salem units each permitted walk occupies a positive fraction of all starts. For Pisot units the logarithmic count above also has a bounded error. Constants in these statements depend on the fixed source and widths.

## Translation bounds at a single width

Since $`d_i`$ is a difference of two block endpoints, $`V_j`$ and $`V_j+d_i`$ have a union of size at most $`Y_{j+k_i}`$, after a common translation. A start in $`V_j`$ that leaves $`V_j`$ on step $`i`$ for the first time maps injectively to one of at most $`Y_{j+k_i}-Y_j`$ escaping points. Therefore
```math
               N_j(T)\ge (t+1)Y_j-\sum_i Y_{j+k_i}.
```
The same argument on a rooted tree counts starts containing the whole tree when its oriented edges have the specified displacement widths. Charge a failing start to an edge from a present parent to a missing child, in any fixed traversal.

Monotonicity gives $`N_j(T)\le N_n(T)`$ for $`j\le n`$. Put $`q=N_n(T)`$. For $`j\le n-K`$ this implies $`\sum_i(Y_{j+k_i}-q)\ge(t+1)(Y_j-q)`$. With weights $`s^{k_i}/(t+1)`$, which sum to one, the numbers $`(Y_j-q)/s^j`$ consequently have this property: some successor $`j+k_i`$ has value at least the current one. Start at $`a`$ and advance until reaching an index between $`n-K+1`$ and $`n`$. If $`Y_a>q`$, then $`Y_n-q\ge s^{n-a-K+1}(Y_a-q)`$. In particular, for $`a<n-K+1`$,
```math
 N_n(T)\ge \frac{L Y_a-Y_n}{L-1},\qquad L=s^{n-a-K+1}.
```
When $`Y_a\le q`$ the displayed bound also holds since $`Y_n\ge Y_a`$. Taking $`q=0`$ proves the certificate. As a result, any known upper bound on $`Y_n`$ and lower bound on $`Y_a`$ yield a count of actual starts, even when the intermediate increments are unknown.

For a fixed multiplier in any field the exponential support rate $`h=\lim_j j^{-1}\log Y_j`$ exists by subadditivity and $`Y_a\ge e^{ah}`$. For any fixed list whose root satisfies $`\log s>h`$, the count therefore has the full rate $`\lim_n n^{-1}\log N_n(T)=h`$. Indeed choose $`a=\lfloor(1-\eta)n\rfloor`$ with fixed $`0<\eta<1`$. Then $`L Y_a/Y_n\to\infty`$ since the lower exponential rate of this ratio is at least $`\eta(\log s-h)>0`$. For large widths $`N_n(T)\ge Y_a/2`$ and $`N_n(T)`$ is a positive integer. Let $`\eta`$ decrease to zero. This argument also applies when $`h=0`$. An archimedean obstruction proves sharpness for the real sources below.

## Attainment and obstruction

At the real embedding, $`V_n(\lambda)`$ lies in an interval of length $`(1-\lambda^{-n})/(\lambda-1)`$. Choose every step to be the all-ones future block $`\sum_{i=0}^{k_j-1}\lambda^i`$. Their total span is $`\sum_j(\lambda^{k_j}-1)/(\lambda-1)`$. When the sum in the threshold is at least one, this one walk fails for every finite $`n`$, including at equality.

For the converse the native ordinary count satisfies
```math
        \lambda^j/C_\lambda\le Y_j\le C_\lambda(1+j)^u\lambda^j
```
where $`u`$ is the number of unit-modulus conjugates, counted with multiplicity. Consecutive real endpoints of $`S_j`$ have gaps at most one: the next translated copy starts no farther than one past the previous maximum, and the claim follows by induction. The span of $`S_j`$ gives the lower bound. For the upper bound the expanding coordinate is $`O_\lambda(\lambda^j)`$, the strictly contracting coordinates are bounded, and the neutral coordinates are $`O(j)`$. In the embedding box two distinct algebraic integers cannot occupy the same cell of side $`1/3`$ since the absolute norm of their difference is a positive integer. Counting cells proves the bound.

When $`\sum_i(\lambda^{k_i}-1)<1`$ one has $`s>\lambda`$. In the lower estimate for $`N_n(T)`$ take $`a=n-m`$ with $`m=\lceil C\log(2n)\rceil`$ and $`C>u/\log(s/\lambda)`$, increasing $`m`$ by a fixed constant if necessary. Then $`L Y_a\ge2Y_n`$ eventually and $`N_n(T)\ge Y_a/2`$. The upper bound $`N_n(T)\le Y_n`$ proves the claimed exponent. If $`u=0`$ one can take $`m`$ fixed, giving a positive fraction. For either type of unit, once a translate occurs at width $`m_0`$, append arbitrary common tails. This gives $`N_n(T)\ge Y_{n-m_0}\ge Y_n/Y_{m_0}`$ at every larger width. This last bound holds over any field, since the normalized endpoints at the two widths concatenate. Only finitely many choices of steps occur for the prescribed widths, and the estimates are uniform over them.

For a fixed unit, a nonzero integral difference of two ordinary endpoints at width $`n`$ has norm at most $`n^d\lambda^n`$ for $`d=[\mathbb Q(\lambda):\mathbb Q]`$. Comparing differences with any fixed partial sum of future displacements after multiplying by $`\lambda^n`$ changes this bound to $`O_{\lambda,k}((n+1)^d\lambda^{n+K})`$. It is below $`p`$ eventually at the stated width. Thus endpoints and every test of membership in the walk agree with their native counterparts, with the same start used throughout. This also transfers the failure at equality. [Native lifting of ordinary words](which-position-permutations-preserve-all-ordinary-binary-collisions.md#descent-and-the-prime-criterion)

## Lehmer's degree-ten example

At Lehmer's number $`\lambda=1.1762808\ldots`$, all walks with widths $`(3,1,1)`$ fit, and the number of starts has the full exponential rate $`\log\lambda`$. The widths $`(3,2)`$ admit the three-point obstruction above. These comparisons follow from $`47/40<\lambda<1177/1000`$ by rational arithmetic. With each width equal to one the maximum length of a run of consecutive integers in a translate inside $`V_n`$ is eventually exactly $`\lceil1/(\lambda-1)\rceil=6`$, counting vertices. This follows by using the all-positive walk and the real span bound.

An explicit width-thirty witness attains the six-point run. Read the following as signs at powers $`\lambda^{-1},\ldots,\lambda^{-30}`$, with 1 denoting the positive sign. The strings `111111111111100111011011001010`, `111011100110101111111111101000`, and `001111100011111111111111110000` give $`5,3,1`$ respectively. Complementing gives $`-1,-3,-5`$. Adding the common sum of the thirty powers and dividing by two turns all six into ordinary binary endpoints at integer spacing one. [Exact remainders and six-by-six rectangles](how-full-end-runs-constrain-ordinary-salem-word-fibers.md#six-consecutive-ordinary-endpoints-at-width-thirty)

For a finite certificate take $`p=2^{89}-1`$, $`x=73305401628558440997814828`$, and $`n=88`$. The modular root selects the degree-one map from $`\mathbb Z[\lambda]`$ to $`\mathbb F_p`$. A pair at displacement $`2+2x+x^2`$ in $`V_{88}`$ would give an integral polynomial vanishing at $`x`$ whose nonzero evaluation at $`\lambda`$ has absolute norm at most $`93^{10}(1177/1000)^{90}<p`$. Nonvanishing follows from the real span bound. Hence the walk has no translate in the normalized width-88 prefix. Directly counting the first thirteen powers gives $`Y_{13}=7658`$. The certificate then yields
```math
 Y_{88}\ \ge\ 7658\,s^{73}>966{,}000{,}000 .
```
This bound uses one missing displacement and the width-thirteen count. The verifier checks the strict margin using rational arithmetic and tests the general finite inequalities by direct enumeration. [Prime and root certificate](../2026-12-09/how-forward-and-reversed-integer-readings-bound-the-original-binary-collisions.md) · [Exact check](verify_future_walks_in_the_past.py)

In general a candidate for arbitrarily small positive growth must accommodate every fixed list of such future displacements in its normalized past. Ruling out that simultaneous occurrence uniformly over the eligible multipliers remains open. For the known degree-ten source the finite test already detects a rate within $`0.0015`$ in natural logarithm of the asymptotic rate $`\log\lambda`$.
