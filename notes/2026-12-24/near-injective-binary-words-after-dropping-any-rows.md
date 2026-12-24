# Near-injective binary words after dropping any rows

## One sample for every set of surviving rows

Consider a prime $p$ of $n$ bits, $n=2^j$, and $x$ of order at least $n$ modulo $p$. Put

~~~math
 A_n(x)=\sum_{i=0}^{n-1}\{0,x^i\},\qquad S=\ln|A_n(x)|,\qquad s=S/n.
~~~

Use the [retained near-minimizers](independent-binary-readings-at-many-powers-of-one-multiplier.md#a-cartesian-product-inside-the-joint-image). Thus if $`s_j`$ is the minimum of $s$ at this length, take indices with $`i^3s_i\ge j^3s_j`$ for $`j<i\le2j`$, and assume $`s_j\to0`$ and $`s\le(1+O(1/j))s_j`$. Write $\alpha$ for the lifted unit, $H$ for its log Mahler measure, $X=S-nH$ and $`e_t=[\mathbb Q(\alpha):\mathbb Q(\alpha^t)]`$.

Use integers $m,r$ with

~~~math
                S=o(m),\qquad m\le n,\qquad rX=o(S).
~~~

Choose a uniform ordering of the $m$ columns $0,\ldots,m-1$, and let $`V_k`$ be the first $k$ columns. Use up to $r$ rows with **distinct** positive integer strides $`t_j`$. A row has $m$ sites in arithmetic progression in $[0,n)$. Its columns can run in either direction. The intervals from first to last site of the rows must be pairwise disjoint. Retain any subset $J$ of the rows. Put

~~~math
                M_J=mH\sum_{j\in J} t_j/e_{t_j}.
~~~

For $`B\subseteq V_k`$ take independent fair bits on $B$, zero on the other columns. Write this **same word** on each retained row, optionally complementing a whole row. Sum the powers of $x$ at all the ones, with zeros outside these rows. Call the result $`Z_{B,J}\in A_n(x)`$. Given the ordering and layout let $D$ denote any of min-entropy (the negative logarithm of the largest atom), Shannon entropy in nats or log support of this random sum.

**Theorem.** With probability tending to one over the ordering, simultaneously for every layout, every $J$ and all $0\le b\le k\le m$ with $k\ge1$,

~~~math
 \boxed{\displaystyle
    \min_{\substack{B\subseteq V_k\\ |B|=b}} D(Z_{B,J})
         =\frac bk\min(k\ln2,M_J)+o(S).}                            \tag{1}
~~~

In particular the full $k$-bit input has largest fiber of log size $`\max(0,k\ln2-M_J)+o(S)`$. The minimum in (1) permits the deleted columns to depend on the entire layout and sample. Taking the earliest $b$ of the sampled columns in their original numerical order attains the bound up to $o(S)$.

The [code on disjoint progressions](repeating-a-single-binary-word-on-disjoint-progressions.md#a-code-inside-the-ordinary-subset-sums) uses a source interval of length $O(S)$. Here the interval is longer but the number of free bits can match $S/\ln2$ to relative error tending to zero. We also obtain the entire loss as rows and columns are dropped.

## Reading the sampled word modulo one polynomial

For stride $t$ and orientation $\sigma=\pm1$, let $`P_{\sigma t}`$ be the minimal polynomial of $\alpha^{\sigma t}$. Its log measure is $`H_t=tH/e_t`$ in either orientation. The distinct absolute strides give distinct irreducible polynomials, since their roots have different absolute logarithmic heights $tH/\deg\alpha$. Set

~~~math
              Q_J=\prod_{j\in J} P_{\sigma_j t_j},\qquad
              h_J=\ln M(Q_J)=M_J/m.
~~~

Disjointness gives $`(m-1)\sum_{j\in J}t_j\le n`$. Thus $`h_J\le nH/(m-1)=o(1)`$ and $`M_J\le(1+o(1))S`$. We use the [powered factor estimates (3)–(5)](independent-binary-readings-at-many-powers-of-one-multiplier.md#the-cost-of-the-powered-factors). In particular

~~~math
         H\sim s,\qquad X\ll S/\ln n,\qquad
         s\gg(\ln\ln n/\ln n)^3,\qquad \deg\alpha=o(X).
~~~

Each $`t_j\le n/(m-1)\le 1/s`$ eventually. The singleton norm test there identifies equal binary readings at $`x^{t_j}`$ with equal readings at $`\alpha^{t_j}`$. For negative strides reverse the word and multiply by a fixed power. The position shift and the possible complement are invertible affine changes to the row reading. Consequently the tuple of ordinary row readings has exactly the same fibers as the integer polynomial of the input word modulo $`Q_J`$, by coprimality and monic division.

At any length $v\le m$ a single stride gives log support at most

~~~math
                             v H_t+O(X).                            \tag{2}
~~~

Indeed the powered estimate gives $`E_{P_t}(n)\ll X`$ for the shift excess, since $t\le1/s$ and $tH=o(1)$. Use its monotonicity and the [zonotope bound (1)](../2026-12-22/the-volume-of-a-recurrence-zonotope-from-the-shift-excess.md#a-uniform-bound-at-every-width) at $v$ if $`v\ge\deg P_t`$. Otherwise use $v\ln2$. Reversing a whole interval preserves the bound.

## Lower bound after erasing columns and adding rows

Fix $\epsilon>0$. For $`M_J\ge\epsilon S`$, apply the [random alphabet estimate for the whole polynomial](../2026-12-22/the-critical-sample-size-after-the-last-whole-block.md#the-random-alphabet-estimate-for-the-whole-polynomial) to $`Q_J`$ in the integral remainder ring. Its only scale requirements are $`h_J\to0`$ and $`mh_J\to\infty`$. The [largest fiber estimate (2)](../2026-12-20/the-largest-fiber-after-choosing-the-digits-on-a-random-set.md#the-largest-mass) therefore applies at scale $`M_J`$. In particular for $`k_0`$ nearest to $`M_J/\ln2`$, on a uniform $`k_0`$-set the largest fiber of the row tuple has log size at most $\epsilon S$ except with probability $`\exp(-\Omega_\epsilon(S))`$. Indeed $`k_0\le m`$ eventually, and one can take a smaller fixed tolerance in that estimate since $`M_J\le 2S`$.

Here is the [subset argument (8)](../2026-12-20/the-largest-fiber-after-choosing-the-digits-on-a-random-set.md#every-subset-of-the-observed-set) in these coordinates. For $`k\le k_0`$ fixing extra input bits to zero embeds any fiber on $B$ into one on $`V_{k_0}`$. For fixed $`k>k_0`$, given $`V_k`$ choose an offending $B$ if one exists. Pass to a uniform $`k_0`$-subset $U$ of $`V_k`$. If the negative log peak on $B$ is $`R_B`$, freezing the bits outside $U$ in a largest fiber gives a fiber on $U$ of log size at least

~~~math
                           |B\cap U|\ln2-R_B .
~~~

The overlap has mean $`k_0|B|/k`$ and variance at most $`k_0`$. If $`R_B<(|B|/k)M_J-3\epsilon S`$, this contradicts the $`k_0`$-set bound with conditional probability at least one half for large lengths. Unconditionally $U$ is a uniform $`k_0`$-set, so the failure probability for this $k$ remains exponentially small in $S$.

These estimates are uniform over $`M_J\ge\epsilon S`$. Otherwise one could choose violating polynomials along a subsequence satisfying the same hypotheses at scale $`M_J\asymp_\epsilon S`$. There are only $\exp(o(S))$ choices of layouts, retained rows and $k$, since the logarithm of their number is $O((1+n/(m-1))\ln n)=o(S)$. Smaller $`M_J`$ give the lower bound to error $\epsilon S$ trivially.

Finally, given one ordinary output, at most $\exp(O(rX))$ row tuples can produce it by the [block fiber bound (1)](ordinary-binary-words-on-many-separated-blocks.md#the-cost-of-each-gap) applied to the containing intervals. Every row is a binary word on its interval, regardless of its orientation or complement. Adding the probabilities of these tuples loses $o(S)$ in negative log peak. This proves the lower side of (1) for each fixed tolerance, hence with a uniform $o(S)$ error in probability.

## Matching loss and exact decoding

For an arbitrarily small fixed $\epsilon>0$, simultaneously for all $k\ge\epsilon S$ the empirical fractions of $`V_k`$ in all initial intervals differ from their length fractions by at most $\epsilon$ with probability tending to one. This follows from the hypergeometric tail bound and a union bound over at most $m^2$ pairs. Thus the earliest $b$ sampled columns fit in an initial interval of length $v\le m(b/k+\epsilon)+1$. By (2) applied to these columns the tuple has log support at most

~~~math
                   \min\{b\ln2,\ v h_J+O(rX)\}.
~~~

Fixed bits outside the interval add a translation. The ordinary sum is determined by the tuple. For $`k<\epsilon S`$ the input bound suffices. This proves the upper side of (1), since negative log peak is at most Shannon entropy, which is at most log support.

For $k\ln2\asymp S$ one can now choose $\exp(k\ln2-o(S))$ words on $`V_k`$ distinguishable from one ordinary sum for **all** layouts and surviving row sets with $`M_J\ge k\ln2-o(S)`$, using any prescribed vanishing relative tolerance. The decoder need not be told the layout or surviving rows. One may also erase any $o(k)$ columns. Indeed (1) bounds the number of original words producing each answer for any fixed choices by $\exp(o(S))$, including all extensions at erased columns. The number of possible erasure sets is $\exp(o(k))$, and the layout count above also costs $\exp(o(S))$. Join two words if they can give a common answer, even under different choices. The maximum degree is $\exp(o(S))$, so greedy selection gives the assertion.

One can first fix the values of the input word at every $x^t$ for $1\le t\le h$ provided $mh^2 H+hX=o(S)$. Indeed this implies $hH=o(1)$ and $h\le1/s$ eventually. By (2) the tuple of these short readings has log support $o(S)$, so restricting to a largest common fiber before the greedy selection costs only $o(S)$.

Equation (1) still holds when the word is uniform on this final code and all bits outside $B$ are set to zero before copying the word. Indeed each output probability increases by at most the reciprocal density of the code, which is $\exp(o(S))$. The upper bound on support for the earliest columns persists under restriction. Thus the same code also attains the stated worst-case entropy after losing a positive fraction of the rows and columns.

For instance at an exact minimizer take $m=\lceil S\sqrt{\ln(1/s)}\rceil$, $r=\lfloor\min(s^{-1/3},\sqrt{\ln n})\rfloor$ and $T=\lfloor n/(rm)\rfloor$. Then $T\to\infty$, $r=o(T)$ and $rX=o(S)$. The [symmetric choice of strides](repeating-a-single-binary-word-on-disjoint-progressions.md#selecting-rows-of-the-required-total-length) supplies $r$ distinct $`t_j\in[T/2,3T/2]`$ of sum $rT$ with all $`e_{t_j}=1`$. All rows fit and $`M_{\rm all}\sim S`$. Thus $k$ nearest to $S/\ln2$ works even after losing any prescribed $o(r)$ rows, with the low readings fixed through $h=r$.

## Many choices of the fixed readings

One can also accommodate a prescribed set $F$ of positive strides at most $n/(m-1)$ with

~~~math
            |F|X=o(S),\qquad U=m\sum_{t\in F}H_t=O(S).
~~~

Take $k$ nearest to $(S+U)/\ln2$ and use only layouts whose surviving strides avoid $F$. With probability tending to one over the sample there are $\exp(U-o(S))$ or more different tuples

~~~math
           Y=\left(\sum_{i\in V_k}e_i x^{ti}\right)_{t\in F},
~~~

each admitting its own code of $\exp(S-o(S))$ words with that fixed tuple. A uniform word of this code satisfies $`D(Z_{V_k,J})=M_J+o(S)`$ simultaneously for every surviving row set and layout under consideration. Exact decoding without knowing the layout holds whenever $`M_J\ge S-o(S)`$, again with any prescribed vanishing relative tolerance.

Indeed apply the largest fiber bound to $`Q_J\prod_{t\in F}P_t`$ at scale $`M_J+U`$ and pass from the rows to their sum as before. The new log measure is still $o(1)$ and the factors are distinct. Since $k\ln2=S+U+O(1)$, the negative log peak of $`(Y,Z_{V_k,J})`$ for uniform input bits is at least $`M_J+U-o(S)`$, including for empty $J$. As before, scales $o(S)$ need only the trivial lower bound. By (2) the log support of $Y$ is at most $U+o(S)$. At least half the probability is therefore on tuples of mass $\exp(-U+o(S))$, by discarding masses below half the reciprocal of the support size and using the peak bound for empty $J$. On each such fiber the conditional negative log peak of the ordinary sum is at least $`M_J-o(S)`$, and its log support is at most $`M_J+O(rX)`$ by (2).

Apply the same greedy selection on each fiber for the layouts with $`M_J\ge S-o(S)`$. The resulting code retains a fraction $\exp(-o(S))$ of the fiber, so all the conditional entropy bounds persist to error $o(S)$, including for the smaller row sets. The result controls the fraction of the original log support recoverable from shared bits. A uniform positive lower bound on $s$ remains open.
