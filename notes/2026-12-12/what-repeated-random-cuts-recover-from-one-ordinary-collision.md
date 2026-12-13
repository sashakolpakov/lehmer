# What repeated random cuts recover from one ordinary collision

Let $n=\lfloor\log_2p\rfloor$, $x\in\mathbb F_p^\times$ and $s_i=x^i$ for $0\le i<n$. Write $S$ for the ordinary subset sums of these sites, $\rho$ for the probability that two independent fair words agree, and $E=-\ln\rho$. A random cut means taking the first $\lfloor n/2\rfloor$ sites in a uniformly random ordering. Given an ordinary collision, let $P_r$ be the probability that the two words also agree on each of $r$ independent random cuts. The input words and site values are the same for all cuts.

Let $R$ be the maximum number of the $n$ sites on which all binary sums are distinct, and put $\delta=R/(2n-1)$. For all sufficiently large $n$, an absolute $c>0$ gives
```math
 0\le n\ln2+\ln P_r-E\le n\ln(1+e^{-c\delta r})
                  \qquad(r\ge0).                                    \tag{1}
```
Thus a measured lower bound on simultaneous splitting proves the original support bound $\ln |S|\ge n\ln2+\ln P_r-n\ln(1+e^{-c\delta r})$. If $\delta r\to\infty$, the error divided by $n$ tends to zero. If $c\delta r-\ln n\to+\infty$, the error in the **total** logarithm tends to zero. In the latter regime, with probability tending to one over the cuts, the original endpoint and the $r$ cut endpoints together distinguish every binary word.

When $`\mathop{\mathrm{ord}}_p(x)\ge n`$, the all-prime rank bound gives $\delta\gg(\ln\ln n/\ln n)^3$. In particular $O((\ln n)^4/(\ln\ln n)^3)$ random middle cuts suffice for full separation at every such prime, with a sufficiently large absolute constant. For a fixed positive rank fraction the answer is $O(\ln n)$ and some fixed algebraic sources require logarithmically many. [All-prime rank bound on the original sites](../../solved-conjectures/research/lehmer-mahler-measure/binary-subset-sums-on-arbitrary-masks-of-geometric-powers.md)

## A single cut of a prescribed difference

Fix a nonzero signed difference $`w=(w_i)\in\{-1,0,1\}^n`$ of two words with the same endpoint. Let $`k=|\mathop{\mathrm{supp}}(w)|`$ and let $\theta(w)$ be its probability of vanishing on a random middle cut. Any $k$-site mask contains at least $\delta k$ dissociated sites. Indeed translate a maximum dissociated set through all $2n-1$ shifts which can meet the mask. The sum of the intersection sizes is $Rk$ and each intersection is dissociated, since translating multiplies every power by a common scalar.

Take $a$ of these sites with $a\le\lfloor n/2\rfloor$. Their signed site values are still dissociated, because changing signs translates the binary sums. After fixing all membership bits outside these $a$ sites, at most one assignment completes the cut to a zero sum. Write $m=\lfloor n/2\rfloor$. Counting possible outside patterns with a compatible cardinality gives
```math
 \theta(w)\le
 \frac{\sum_{j=0}^a\binom{n-a}{m-j}}{\binom nm}
 \le C(a+1)2^{-a}.                                                   \tag{2}
```
The last inequality uses the bounds $\binom{l}{\lfloor l/2\rfloor}\asymp 2^l/\sqrt{l+1}$ and $a\le n/2$. Also, at least two of the $n$ signed site values $w_i s_i$ differ. If all were the same nonzero value their total could not vanish, since $n<p$. Those two sites are split by the cut with probability $2m(n-m)/(n(n-1))$. Conditional on splitting them and fixing the other sites, at most one of their two orientations works. This gives an absolute upper bound smaller than one for $\theta(w)$. Taking $a$ as large as allowed and combining with (2) yields
```math
                         \theta(w)\le e^{-c\delta k}.                \tag{3}
```

The unconditioned probability of the prescribed difference $w$ is $2^{-n-k}$. Summing over signed differences and accounting for the zero difference gives the identity
```math
 T_r:=2^n\rho P_r=
  1+\sum_{\substack{w\ne0\\\sum_i w_i s_i=0}}
                       2^{-|\mathop{\mathrm{supp}}(w)|}\theta(w)^r.      \tag{4}
```
There are at most $\binom nk 2^k$ signed words of weight $k$. Consequently $T_r\le(1+e^{-c\delta r})^n$, proving (1). For full separation, the probability that any nonzero returning signed word survives is at most $(1+2e^{-c\delta r})^n-1$ by the union bound. No independence between different possible word differences is needed.

One can also remove the conditioning cost from the large differences. For $0<\alpha<1/2$ write $h_2(\alpha)=-\alpha\ln\alpha-(1-\alpha)\ln(1-\alpha)$. Then
```math
              P_r\le e^{-c\alpha\delta n r}
                         +\exp[E-n(\ln2-h_2(\alpha))].               \tag{4a}
```
Indeed (3) applies throughout the conditional event $k\ge\alpha n$. For its complement, the unconditioned distance of the two masks is binomial with parameters $n,1/2$ and conditioning costs at most $e^E$. At every mark with order at least $n$ and $E/n\le\ln2-\eta$, choose $\alpha$ with $h_2(\alpha)<\eta/2$. Even one uniformly ordered middle cut has average separate-match probability at most $\exp[-c_\eta n(\ln\ln n/\ln n)^3]$ for all sufficiently large $n$. Conversely, if this probability is $\exp[-o(n(\ln\ln n/\ln n)^3)]$ along a high-order sequence, then $E/n\to\ln2$. For any number of orders, an observation $P_r\ge2e^{-c\alpha\delta nr}$ gives the direct lower bound $\ln|S|\ge n(\ln2-h_2(\alpha))+\ln(P_r/2)$.

There is a corresponding estimate within a specified endpoint fiber of cardinality $M$. For two independent uniform words in this fiber the probability of passing all $r$ cuts is at most $e^{-c\alpha\delta n r}+M^{-1}\sum_{j\le\alpha n}\binom nj$. Once the first word is chosen, the sum counts all potential alternatives within that Hamming distance, including the word itself.

## A local collision forces a logarithmic number of random cuts

Suppose a fixed interval of $\ell$ sites supports a nonzero signed relation with $k$ occupied positions. By translation it occurs on $M=\lfloor n/\ell\rfloor$ disjoint intervals of the original word. With $m=\lfloor n/2\rfloor$, put
```math
          b_{n,k}=\frac{\binom{n-k}{m}+\binom{n-k}{m-k}}{\binom nm}.
```
For fixed $k$, $b_{n,k}=2^{1-k}(1+O_k(1/n))$. It is the probability that a random middle cut contains all of the occupied positions in one copy or contains none. For a fair input word, a given copy admits the switch between its two complementary patterns on the occupied positions with probability $2^{1-k}$. If the copy also passes this all-or-none test at each cut, changing its pattern preserves all observed sums.

Let $J$ count these independently switchable copies for the sampled word and cuts. Each realization has at least $2^J$ words with identical observations. The mean of its observed fiber size is exactly $T_r$. Jensen's inequality yields the complementary bound
```math
         \ln T_r\ge(\ln2)\,M\,2^{1-k} b_{n,k}^{\,r}.                 \tag{5}
```
For $r=O(\ln n)$ one also has $`\mathop{\mathrm{Var}}J/(\mathbb E J)^2\le1/\mathbb EJ+O_k(r/n)`$, since the membership pattern on any fixed $2k$ positions of a random middle cut has every prescribed outcome of probability $2^{-2k}(1+O_k(1/n))$. Thus when $\ln n-(k-1)r\ln2\to+\infty$ and $\ell,k$ are fixed, a typical input word still admits a diverging number of disjoint switches. Full separation and even additive accuracy in (1) fail at these cut counts.

For example, at a reduction of the golden ratio, $1+x=x^2$ is such a relation with $k=\ell=3$. At every sufficiently large reducing prime the original $\lfloor\log_2p\rfloor$ sites have positive dissociated fraction. Natively the even powers are dissociated by domination in the real embedding, since the square of the golden ratio exceeds two. Every nonzero signed difference has absolute norm at most $n^2((1+\sqrt5)/2)^n<p$ at large $n$, so reduction preserves this conclusion. Here (1) and (5) bound the required order of the cut count from both sides.

## The next term counts the shortest signed relations

Now choose the prefix length of each random ordering independently from $`\mathop{\mathrm{Bin}}(n,1/2)`$. Equivalently, retain each site independently with probability $1/2$. Use the same definitions of $P_r,T_r,\theta(w)$ for this cut law. In any list in an abelian group let $g\ge3$ be the minimum support size of a nonzero returning signed word, and let $A_g$ be the number of these words of weight $g$, including both orientations. Then
```math
 0\le T_r-1-2^{-g}A_g (2^{1-g})^r
                   \le (2^n\rho-1-2^{-g}A_g)\,2^{-gr}.              \tag{6}
```
In particular the leading rate of $P_r/P_\infty-1$ is $2^{1-g}$ and its leading coefficient is $2^{-g}A_g$, where $P_\infty=2^{-n}/\rho$. At power sites $`\mathop{\mathrm{ord}}_p(x)\ge2n`$ ensures $g\ge3$ whenever a nontrivial return exists.

Indeed the only submasks with zero sum on a returning word of minimum weight are the empty and full masks, so its one-cut probability is exactly $2^{1-g}$. For any heavier returning word, fix the cut outside some $g+1$ occupied positions. Any two accepting patterns on those positions must have Hamming distance at least $g$, since their difference is a signed return. For three binary patterns of length $g+1$, the sum of their three pairwise distances is at most $2(g+1)<3g$. At most two patterns can work, so the one-cut probability is at most $2/2^{g+1}=2^{-g}$. Substitution in (4) proves (6). More generally, fixing the cut outside any $a$ occupied positions bounds $\theta(w)$ by $2^{-a}$ times the maximum size of a binary length-$`a`$ code of minimum distance $g$.

This next term also supplies a direct bound at the original mark. Every endpoint fiber has minimum distance at least $g$. Packing binary Hamming balls about its words gives $\rho^{-1}\ge\sum_{j\le(g-1)/2}\binom nj$. At geometric sites, knowledge of $g$ also improves the number of middle cuts sufficient for exact recovery to
```math
             r\ge C\delta^{-1}\ln(1+n\delta/(g-1)).                  \tag{6a}
```
Indeed, any $g-1$ sites are dissociated, so the proof of (3) gives $\theta(w)\le\exp[-c\max(g-1,\delta k)]$ for every returning difference of weight $k$. If necessary retain only half the dissociated sites to use (2), which only changes the absolute constant. Union-bound the $\binom nk 2^k$ potential differences. The maximum of $k\ln(2en/k)/\max(g-1,\delta k)$ on $1\le k\le n$ occurs at $\min(n,(g-1)/\delta)$ up to integer rounding. A sufficiently large absolute $C$ in (6a) makes each term at most $(2en/k)^{-2k}$, whose sum for $k\ge g$ tends to zero. Thus a minimum distance proportional to the width yields exact recovery with a bounded number of cuts.

These estimates quantify which information the cuts provide at one mark. A uniform exponential support gap still requires a uniform lower bound on the measured splitting probability at the relevant number of cuts, or another input about the original fibers.

## What distinct coefficients alone guarantee

Consider any $n$ sites distinct up to sign in $\mathbb F_p$, with $p\ge 2^n$. Without using their order or dissociated rank, the ordinary endpoint and $r$ independent random middle-cut endpoints determine a uniform input word with probability $1-o(1)$ if, for any fixed $\eta>0$,
```math
     r\ge\left(\tfrac23(\ln2-E/n)+\eta\right)\frac n{\ln n}.         \tag{7}
```
Both the word and the cuts are random here. The coefficient $2/3$ at $E/n\to0$ is sharp for general lists of distinct sites.

First, for any nonzero returning difference of weight $k$, the middle-cut probability satisfies $\theta(w)\ll k^{-3/2}+p^{-1}$. The number of its occupied sites retained by the cut is hypergeometric and lies in $[k/5,4k/5]$ except with probability $O(e^{-ck})$. Given this number $l$, its retained sites form a uniform $l$-subset of the $k$ distinct signed values. By complementation assume $l\le k/2$. Pair the first $2l$ entries of a random ordering, then independently take one member of each pair. This gives the required uniform subset. Among the first $\lfloor k/16\rfloor$ pairs, retain differences distinct up to sign greedily. After revealing the first member of any such pair, at most $2\lfloor k/16\rfloor$ of the remaining possible partners are forbidden. Consequently at least $ck$ pairs are retained except with exponentially small probability, by comparison with independent Bernoulli successes of probability $1/2$. Conditional on all pairs, the independent orientations of the retained pairs contribute fair Bernoulli sums on distinct nonzero differences.

For $b$ distinct nonzero coefficients $v_i$ in $\mathbb F_p$ the maximum atom of such a Bernoulli sum is $O(b^{-3/2}+p^{-1})$. For completeness set $`L(t)=\{h:\sum_i\|hv_i/p\|^2\le t\}`$ using distance to the nearest integer. Orthogonality of the distinct characters gives $|L(c_0b)|\le4p/b$ at small absolute $c_0$, by taking the real part of the sum of these characters. For $l=\lfloor\sqrt{c_0b/t}\rfloor\ge1$, the $l$-fold sumset of $L(t)$ lies in $L(c_0b)$. Cauchy–Davenport gives $|L(t)|/p\le p^{-1}+C\sqrt t/b^{3/2}$ when $b>4$ and $0<t\le c_0b$. Fourier inversion bounds the atom by the mean of $`\exp(-2\sum_i\|hv_i/p\|^2)`$. Integration proves the bound, after increasing the constant for bounded $b$.

Put $K=\lfloor n/(\ln n)^3\rfloor$. For differences of weight at most $K$, their total contribution to $T_r-1$ is at most $\sum_{k=1}^K\binom nk(1-c)^r=o(1)$ by the two-site split bound in the proof of (2). For larger weights it is at most $`2^n\rho\, [C(K^{-3/2}+p^{-1})]^r=o(1)`$ by (7). Thus the expected number of alternative inputs is $o(1)$.

For sharpness take sites $1,\ldots,n$ and $p>n(n+1)/2$. The ordinary support is polynomial in $n$, and the sum on any fixed cut has variance $O(n^3)$ as an integer-valued variable. Its Shannon entropy is at most $(3/2)\ln n+O(1)$ by adding independent uniform noise on a unit interval and using the Gaussian upper bound at fixed variance. Joint entropy of the observations is at most the sum of these bounds, also conditional on any input-independent choice of cuts. Recovering a uniform word with probability $1-o(1)$ requires $(1-o(1))n\ln2$ joint entropy by the elementary entropy bound for decoding error. This forces the coefficient claimed in (7).
