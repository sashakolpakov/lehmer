# Sampling close pairs in a heavy subset-sum fiber

At every prime $p$, the number of nonzero multipliers $x$ for which the **whole** prefix $1,x,\ldots,x^{m-1}$ has a residue of nonempty dyadic weight greater than one is
```math
                         O(2^{3m/4}).
```
A nonempty subset $S$ gives its sum weight $2^{-|S|}$. The implied constant is absolute and every multiplicative order is allowed. In particular, at $m=\lceil\log_2 p\rceil$ the number of exceptions is $O(p^{3/4})$. For every fixed $c<4/3$ and $m=\lfloor c\log_2p\rfloor$, all but $o(p)$ multipliers have at least $(3/2)^m-1$ distinct nonempty sums from the full prefix. At the shorter width $a=\lfloor\log_2\lceil\log_2p\rceil\rfloor$ the number of multipliers whose largest passing set has size at most $r<a$ is $O(2^{3r/4})$, by applying the bound to the first $r+1$ sites. A uniform positive fraction at the worst eligible multiplier remains open. [Earlier pair count](counting-multipliers-with-a-failing-weighted-subset-prefix.md)

## A layer of equal-size subsets

Inside a failing prefix choose an inclusion-minimal failing mask $I$ and a fiber of nonempty representations of total weight greater than one. If two of its words have size at most $m/20$, their difference gives a nonzero signed polynomial of degree below $m$ on at most $m/10$ sites. There are at most $2^{(h(1/10)+1/10)m}$ times a polynomial in $m$ such differences, where $h$ denotes binary entropy in bits. Each has at most $m-1$ roots modulo $p$. This exponent is below $0.57$.

Otherwise, after discarding at most one word of weight at most $1/2$, some layer of $t>m/20$ sites contains a family $\mathcal F$ of $M>2^t/(2m)$ different words in this fiber. For any particular signed difference between two of them, write $k$ for the number of positive positions, also the number of negative positions. Its common parts are $(t-k)$-sets with the same sum on a proper submask of $I$, which passes by minimality. Hence the difference occurs at most $2^{t-k}$ times as an ordered pair of words. This includes $t=k$, when the only common part is empty.

## Relative density at a closer distance

Put $N=\binom mt$. On the full layer of all $t$-sets, the number of ordered pairs at Hamming distance $2k$ is
```math
        P_k=N\binom tk\binom{m-t}k
          =\binom m{2k}\binom{2k}k\binom{m-2k}{t-k}.
```
Let $\mathcal A$ be any family on this layer. Suppose that every nonempty subfamily of $\mathcal A$ has mean pair distance at most $V$, for two independent uniform draws. If $M|\mathcal A|/N\ge 2(m+1)$, there exists $1\le 2k\le V+1$ at which the number of ordered pairs in $\mathcal F$ is at least
```math
                      \frac{P_k}{2m(m+1)}\left(\frac{M}{N}\right)^2.
```

Indeed, randomly permute the coordinates of $\mathcal A$ and intersect the resulting family with $\mathcal F$. Its size $Z$ has mean $M|\mathcal A|/N$. At least $Z^2/(m+1)$ of its ordered pairs have distance at most $V+1$ by Markov's inequality, since one can take $V\le m$. Removing the $Z$ identical pairs and using $\mathbb E Z^2\ge(\mathbb E Z)^2$ leaves at least $(\mathbb E Z)^2/(2(m+1))$ expected distinct pairs. Pick a distance contributing at least $1/m$ of these. The survival probability of any fixed pair at this distance is the same, by coordinate symmetry, and is at most $|\mathcal A|^2/P_k$. Division proves the claim.

Assign each failing multiplier one such layer, family and distance. For fixed $t,k$, the total number of its pairs summed over assigned multipliers is at most $(m-1)\binom m{2k}\binom{2k}k 2^{t-k}$ by the signed polynomial bound. Dividing by the density estimate and using $M>2^t/(2m)$ bounds the number of assigned multipliers by
```math
               O(m^5)\,\frac{\binom{m}{t}^{\!2} 2^{-t-k}}
                                     {\binom{m-2k}{t-k}}.                 \tag{1}
```
Put $u=t/m$ and $v=2k/m$. The binary logarithm of (1) divided by $m$ is at most $E(u,v)+O(\ln(m+1)/m)$, where
```math
 E(u,v)=2h(u)-u-v/2-(1-v)h\!\left(\frac{u-v/2}{1-v}\right).
```
For fixed $u$, this is increasing in $v$ throughout the feasible interval, with endpoints interpreted by continuity. Its interior derivative is $-1/2-(1/2)\log_2((u-v/2)(1-u-v/2)/(1-v)^2)\ge 1/2$ by the arithmetic-geometric mean inequality.

## Two blocks with different occupation densities

Taking the whole layer as $\mathcal A$ permits $V=2mu(1-u)$. Indeed the mean distance on any subfamily with inclusion probabilities $p_i$ equals $2\sum_i p_i(1-p_i)$, and $\sum_i p_i=t$. At $v=2u(1-u)$ the exponent is $h(2u(1-u))-u^2$. For example this follows by writing the entropy $2h(u)$ of two independent Bernoulli bits as the entropy of their difference and their common part. This bound is below $0.70$ for $u\le0.10$ and below $0.740$ for $u\ge0.51$. Increasing the distance cutoff by $O(1/m)$ in these normalized exponents costs $o(1)$ uniformly, by continuity of entropy on the closed probability simplex.

For the remaining layers choose $0<q<\min(u,1-u)$ with $h(q)>h(u)-u$. Partition the positions into blocks of sizes $b$ and $m-b$, with $b/m$ as close as possible to $(u-q)/(1-2q)$. Take $\mathcal A$ to consist of the $t$-sets occupying the first block with density $1-q$ up to rounding its prescribed count to an integer. The resulting density on the other block is $q+O(1/(m-b))$. The two binomial coefficients give
```math
                 \log_2|\mathcal A|=m h(q)+O(\ln(m+1)).
```
Concavity of $s(1-s)$ separately on each block gives $V=2m q(1-q)+O(1)$ on every subfamily. Since $M>2^t/(2m)$, the positive entropy slack permits the pair estimate. Uniform rounding bounds hold when the two blocks have sizes bounded below by a fixed fraction of $m$ and $q$ is bounded away from zero and $1/2$.

For all $0.10\le u\le0.51$ one can choose $q$ with
```math
 h(q)>h(u)-u+1/2000,\qquad E(u,2q(1-q))<0.748 .
```
Here is a reproducible rational certificate. Divide the range into intervals $[j/1000,(j+1)/1000]$. Choose the smallest positive multiple of $1/1000$ whose certified lower entropy exceeds the certified upper maximum of $h(u)-u$ on the interval by $1/2000$. The maximum occurs at the interval point closest to $1/3$. For this fixed $q$, set $v=2q(1-q)$, bound $h(u)$ above by its maximum on the interval, and bound the last entropy in $E$ below by its smaller endpoint value. Across all 410 intervals the largest upper bound is less than $0.747579$. The script checks the entropy inequalities with rational arithmetic using the positive series for $\ln y$ in powers of $(y-1)/(y+1)$ on $[1,2]$ and a geometric remainder bound. Every chosen $q$ is strictly below both $u$ and $1-u$ throughout its interval, giving uniform block sizes and entropy slack. [Exact interval certificate](verify_constant_weight_fiber_exponent.py)

Summing (1) over $O(m^2)$ choices of layer and distance leaves the limiting exponent below $0.748$. The margin to $3/4$ absorbs the polynomial and rounding factors for all sufficiently large $m$, and enlarging the implied constant covers bounded widths.

## How sparse a relation must occur in each individual failure

Let $q_0$ be the unique root of $h(q_0)=\log_2(3/2)$ in $(0,1/2)$ and set $\sigma=2q_0(1-q_0)=0.241198\ldots$. In **any abelian group**, a failing mask on $m$ sites contains a nontrivial signed relation using at most
```math
                          \sigma m+O(\log(m+1))
```
of those sites. Consequently, for any sequence of failing lists whose minimum signed relation size is $s\to\infty$, every inclusion-minimal failing mask has at least $(1/\sigma-o(1))s$ positions. If a whole list has largest passing size $r$ smaller than its length, one of its sublists on at most $r$ sites generates every remaining entry as a signed sum of at most $\sigma(r+1)+O(\log(r+2))$ distinct entries.

For the distance estimate, two words of size at most $m/20$ give the result immediately. In the other case take the large layer as above. Choose $q=q_0+C\log_2(m+1)/m$, with a sufficiently large constant $C$, at all sufficiently large widths. Since $h(u)-u\le\log_2(3/2)$, the positive derivative $h'(q_0)$ gives enough slack to compensate the polynomial factors in $M$ and in the binomial estimates for $|\mathcal A|$. For $q\le u\le1-q$ use the two-block family. Rounding each block size and count costs $O(\ln(m+1))$ in its log cardinality and $O(1)$ in its mean distance, also when a block has bounded size. To see this, choose the integer block counts within a constant of their prescribed fractional counts, keeping total $t$ and both counts feasible. For a block of size $b$ and target density $q$ or $1-q$, the entropy estimate $\log_2\binom bi=b h(i/b)+O(\ln(b+1))$ is uniform. The target densities belong to a fixed compact subinterval of $(0,1)$, so changing $i$ by $O(1)$ changes this entropy term by $O(1)$ for large $b$. For a block of size zero its contribution vanishes. If $u<q$ or $u>1-q$, take the whole layer, which already has $2u(1-u)\le2q(1-q)$. In either case the relative-pair estimate provides a pair of different words within the required distance. This step uses only equality of their group sums.

For the final assertion choose an integer cutoff $s_0=\lceil\sigma(r+1)+C'\log(r+2)\rceil$ covering the distance estimate at size $r+1$. Grow a sublist avoiding every signed relation of size at most $s_0$ until it is maximal with this property. It cannot reach $r+1$ sites since any such mask fails. Adding any omitted entry creates a short relation involving the new site. Solving for that entry gives the claimed expression. A separate estimate exploits the excess of $r$ over the largest dissociated size when the two ranks are close. [Sparse expressions from a prescribed dissociated mask](a-sparse-signed-span-for-every-power-when-the-weighted-rank-is-small.md)
