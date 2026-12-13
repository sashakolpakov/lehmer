# Which short returns can occur in the six-class denominator

For a prime $p$, set $n=\lceil\log_2p\rceil$, $a=\lfloor\log_2n\rfloor$ and take $x$ of multiplicative order at least $n$. Write $\Sigma_b(z)$ for the subset sums of $1,z,\ldots,z^{b-1}$. For $2\le k\le a$, put $m=\lfloor a/k\rfloor$, $B=\Sigma_m(x^k)$ and $S=\Sigma_{km}(x)$. Suppose $|S|^4\le|B|^5$. The binary equalities on these sites agree with those at a nontorsion algebraic unit $\alpha$ satisfying $\mathbb Q(\alpha^k)=\mathbb Q(\alpha)$. Write $d=\deg\alpha$, $H=\ln M(\alpha)$ and $u_k=5\ln2/(4k)$. [Finite sumset test and lifting theorem](a-single-sumset-test-on-the-residue-classes-of-the-original-powers.md#what-a-failed-comparison-implies-at-the-original-width)

For $k=6$ and $H\ge u_6$, **every set of at most 14 denominator sites in a block of length at most $m/3$ has distinct subset sums**. Without a restriction on the span, one can retain more than $`98\%`$ of the denominator sites so every eight retained sites have distinct subset sums. There is also an arithmetic progression of more than 549,000 denominator sites whose entire binary cube has distinct sums. If the source has at most six expanding conjugates, the entire denominator has distinct subset sums. These conclusions restrict failures in the narrow interval $2^{5/24}\le M(\alpha)<1.1553551$. Whether the six-class test can fail anywhere remains open. [Measure and degree cutoffs](measure-and-degree-cutoffs-for-the-six-class-sumset-test.md)

## The loss in binary support from one translated relation

Consider the first $m$ powers of a nonzero element $z$ of any field. A signed return is a nonzero word with coefficients in $`\{-1,0,1\}`$ whose value at $z$ is zero. Let $s$ be the number of its nonzero coefficients and $\ell$ the distance between its extreme sites plus one. For $\ell\le m$ put $N=m-\ell+1$. Then
```math
 \delta_m(z):=\ln2-\frac{\ln |\Sigma_m(z)|}{m}
       \ \ge\ \frac{N}{4m\left(2^s+\binom{s}{2}\right)}.                 \tag{1}
```
Only the proportion of shifts that fit enters (1). The occupied sites can have any gaps.

Take one lexicographically least binary representative of each sum. Every set shattered by these representatives has distinct subset sums. Indeed, the later side of a collision on the set cannot occur in a representative, since one could replace it while preserving the outside digits. The number of representatives is at most the number of shattered sets. Thus $|\Sigma_m(z)|/2^m$ is at most the probability that a fair random mask contains none of the $N$ translates of the support $T$ of the return. Translate $T$ to start at zero. [Counting shattered sets](how-many-dissociated-subsets-a-passing-weighted-mask-contains.md#counting-one-binary-representative-per-sum)

For $h>0$ put $v(h)=|T\cap(T+h)|$. For $1\le j\le s$,
```math
               \sum_{h>0}\binom{v(h)}j\le\binom{s}{j+1}.
```
Each term counts a pair $U,U+h$ of $j$-subsets of $T$. Map the pair to the $(j+1)$-subset made of $\min U$ and all of $U+h$. The least element identifies $\min U$. Removing it recovers $U+h$, and the difference of the two minima recovers $h$. Summing over $j$ gives $\sum_{h>0}(2^{v(h)}-1)\le2^s-1-s$.

Write $A_i$ for the event that the mask contains translate $i$. Their total expected count is $\mu=N2^{-s}$. Let $\Delta$ be the sum of $\Pr(A_i\cap A_j)$ over unordered distinct overlapping translates. There are at most $\binom{s}{2}$ positive shifts with overlap. Counting at most $N$ pairs per shift gives
```math
 \frac{\Delta}{\mu}\le 2^{-s}\sum_{h:v(h)>0}2^{v(h)}
             \le 1+2^{-s}\binom{s}{2}=:L_s ,
```
where the sum runs over positive shifts. Independently keep each event with probability $q=1/(2L_s)$, using a private Bernoulli coordinate. The sum of the probabilities of the kept events is $q\mu$, and the overlapping-pair sum is $q^2\Delta$. Janson's inequality bounds the probability of avoiding the kept events by $\exp(-q\mu+q^2\Delta)\le\exp(-\mu/(4L_s))$. Avoiding all the original events implies avoiding the kept ones. This proves (1). [Zhao, Theorem 8.1.2, with ordered pairs in the statement](https://ocw.mit.edu/courses/18-226-probabilistic-methods-in-combinatorics-fall-2022/mit18_226_f22_lec16-17.pdf#page=2)

For any list of $m$ group elements there is also a deletion bound. Choose a maximal collection of pairwise disjoint supports of signed returns of size at most $s$. If it has $t$ members, the random-mask bound above is at most $(1-2^{-s})^t$ by independence. Deleting their union hits every return of size at most $s$. The fraction of sites deleted is at most
```math
           \frac{s\delta_m}{-\ln(1-2^{-s})}\le s2^s\delta_m.               \tag{2}
```
Here $\delta_m$ uses the binary support of the given list. This argument needs no translations.

## Applying the finite-width loss to a failed comparison

Let $A_t$ be the finite-width theta bound, so $\ln|S|/(km)\ge A_t(H)$ for each integer $t\ge1$. Taking logarithms of the failed comparison gives
```math
    A_t(H)\le u_k-\frac{5}{4k}\delta_m(x^k).
```
The function $A_t$ increases. At $k=6$ and $H\ge u_6$ the explicit estimate $u_6-A_4(u_6)<1/500000$ therefore gives $\delta_m(x^6)<24/(5\cdot500000)$. If $s\le14$ and $\ell\le m/3$, (1) would give at least $(2/3)/(4(2^{14}+91))$, strictly larger. A collision on any 14 of the indicated sites would yield a return of weight at most 14. For $s=8$, (2) deletes a fraction less than $8\cdot2^8\cdot24/(5\cdot500000)<1/50$. [Theta bound and rational numerical certificate](measure-and-degree-cutoffs-for-the-six-class-sumset-test.md#upper-bound-at-one-finite-width)

There is an all-width measure consequence even without $H\ge u_6$. Every six-class failure has $H<\ln(1.1553551)$ and $H-A_4(H)<1/500000$ throughout this interval by the theta estimate. Consequently a return of weight $s$ and span $\ell$ in the denominator forces
```math
 H < u_6+\frac1{500000}
           -\frac{5(m-\ell+1)}{96m\left(2^s+\binom{s}{2}\right)} .
```
For example, weight at most ten and span at most $m/2$ give $H<u_6-1/45000$, by cross multiplication.

For general $k$ with $H\ge u_k$, choose $t$ nearest to $1/(2u_k)$, bounded below by one. The theta bound has error at most $2e^{-Y}/[t(1-e^{-3Y})]$ with $Y=\pi^2te^{-2tu_k}$. As $k$ tends to infinity, $Y=\pi^2/(2\mathrm e u_k)+O(u_k)$ by Taylor expansion at its maximum. Thus
```math
 \delta_m(x^k)\ll \exp\!\left(-\frac{2\pi^2 k}{5\mathrm e\ln2}\right).
```
For any fixed $0<\varepsilon<1$, (1) now forces every signed return of span at most $(1-\varepsilon)m$ to have weight at least $2\pi^2k/(5\mathrm e(\ln2)^2)-O_\varepsilon(1)$. For any fixed positive $c$ smaller than that linear coefficient, (2) rules out all returns of weight at most $ck$ on a set obtained by deleting an exponentially small fraction of sites.

## A fully dissociated progression in the same denominator

Let $G(\alpha)=\lim_b b^{-1}\ln|\Sigma_b(\alpha)|$ and let $r$ be the number of expanding conjugates of $\alpha$, counting both members of a nonreal pair. At every failed comparison the shared-position bound gives
```math
 \ln2+(km-1)G(\alpha)\le\ln|S|\le km u_k.
```
Since $u_k<\ln2$, it follows that $G(\alpha)<u_k$. Suppose now $H\ge u_k$. A collision between two binary words at $\alpha^D$ forces $G(\alpha)$ to be at least the sum of the largest $\min(D,r)$ logarithms of expanding moduli. For $D\ge r$ this is $H$, a contradiction. Thus the powers of $\alpha^D$ have distinct binary subset sums at **every native width** whenever $D\ge r$. The projection theorem used here comes from a signed return making the two first-digit pieces of the contracting attractor meet. Taking sums of paths in distinct residue classes gives positive projected volume in the selected conjugate coordinates. [Shared-position bound](../../research/lehmer-mahler-measure/the-exact-binary-cutoff-on-a-salem-division-line.md) · [Path projection at an arbitrary stride](a-five-fourths-sumset-test-on-a-squaring-cycle.md#testing-several-conjugate-moduli-with-one-extra-subset-count)

It follows that for every $v\ge\lceil r/k\rceil$, **each** residue class modulo $v$ of the denominator sites has distinct binary sums. In the prime field this holds through the original width by equality of the binary partitions. Equivalently, a return whose occupied denominator indices all lie in one residue modulo $v$ requires $r>kv$. In particular, if $r\le k$ then $|\Sigma_j(\alpha^k)|=2^j$ for every $j$. In this case $G(\alpha)<u_k$ implies the same unit strictly fails the comparison at every sufficiently large native width.

At $k=6$ the source is reciprocal, so $r\le d/2$. Take $v=\lceil d/12\rceil$. The degree and width bounds $d\ge56$ and $6m>333333d$ imply
```math
  \frac{m}{v}>\frac{333333}{6(1/12+1/56)}>549000 .
```
The indices $0,v,2v,\ldots$ below $m$ give the claimed progression. Its proportion of the denominator is allowed to decrease with $d$. [Degree, reciprocity and width at the cutoff](measure-and-degree-cutoffs-for-the-six-class-sumset-test.md)

There is a separate guarantee for positions with unequal gaps. Since $\beta=\alpha^k$ generates the same field, its conjugates are the $`k`$th powers of the distinct conjugates of $\alpha$, with no repetitions. One has modulus at least $\exp(kH/r)$. Any set of denominator indices whose consecutive gaps are at least $\lceil4r/5\rceil$ has all binary sums distinct. Indeed, $kH\ge(5/4)\ln2$ ensures that consecutive moduli in this embedding increase by a factor of at least two. The term of highest degree in any signed word on these sites strictly dominates the sum of the moduli of the lower terms.
