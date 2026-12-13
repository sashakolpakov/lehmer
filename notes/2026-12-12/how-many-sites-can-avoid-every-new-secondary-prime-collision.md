# How many sites can avoid every new secondary prime collision

Let $\alpha$ be a nontorsion algebraic unit of degree $d$, and let $H=\log M(\alpha)$. On a mask $`J\subseteq\{0,\ldots,n-1\}`$ write $S_J(z)$ for the set of ordinary binary sums of the listed powers of $z$. At any reduction $y$ of $\alpha$ in $\mathbb F_q$, call a mask faithful if equality at $y$ gives exactly the same partition of its binary words as equality at $\alpha$. Let $`m_*`$ be the largest size of a faithful mask. These comparisons also concern the partition of a primary cycle whenever it is faithful to the native partition on the full width. All logarithms are natural.

## A cardinality threshold in all signatures

Write $`h_*=\inf_{b\ge1}b^{-1}\log|S_{[0,b)}(\alpha)|`$. Then
```math
 \max\{0,\min\{n,\lfloor(\log q-d\log n)/H\rfloor\}\}
 \le m_*\le\min\{n,(\log q)/h_*\}.
```
Indeed a nonzero native difference of two words on the first $m$ sites has nonzero integral norm at most $n^d\exp((m-1)H)$. A reduction identifying the two words would make $q$ divide that norm. This gives the lower bound. Every mask satisfies $`\log|S_J(\alpha)|\ge|J|h_*`$ by applying the fractional covering inequality for translates of $J$ on arbitrarily long intervals. A faithful mask has at most $q$ different native sums. The finite-word atom estimate gives $`h_*\ge I(H)`$, where $I(H)=H+O(H^2)$ as $H\to0$. Hence if $H\to0$, $d\log n=o(nH)$, and $\log q/(nH)\to a\in(0,1)$, then $`m_*/n\to a`$. This holds for every compatible secondary root, without requiring any equidistribution among the $q$ residues. [Fractional covering of arbitrary masks](../../solved-conjectures/research/lehmer-mahler-measure/binary-subset-sums-on-arbitrary-masks-of-geometric-powers.md#support-size-and-dissociation) · [Finite-word atom estimate and its expansion](../../solved-conjectures/research/lehmer-mahler-measure/total-variation-cutoff-at-degree-one-primes-of-a-fixed-algebraic-unit.md)

## A clipped-gap inequality at a real expanding conjugate

Suppose $\beta>1$ is a real conjugate of $\alpha$, set $h=\log\beta$ and $L=(\log2)/h$, and write a nonempty mask as $j_1<\cdots<j_m$. Then
```math
 \log|S_J(\alpha)|\ge \log2+\sum_{i=1}^{m-1}\min\{\log2,h(j_{i+1}-j_i)\}
 = h\,\mathop{\mathrm{Leb}}\!\left(\bigcup_{j\in J}[j,j+L]\right).
```
Set $v_1=1$, $v_{i+1}/v_i=\min(2,\beta^{j_{i+1}-j_i})$ for $1\le i<m$, and $v_{m+1}=2v_m$. Greedily subtract the weights $v_m,\ldots,v_1$ from a target in $[0,v_{m+1})$, subtracting a weight whenever possible. After processing $v_i$ the remainder belongs to $[0,v_i)$, since beforehand it was below $v_{i+1}\le2v_i$. For a given output word all its targets belong to one interval of length one, by the bound on the final remainder. There are therefore at least $v_{m+1}$ different greedy words.

For any such word its selected weights below $i$ sum to strictly less than $v_i$. Since $\beta^{j_k-j_i}\le v_k/v_i$ for $k<i$, its selected original powers below $i$ sum to strictly less than $\beta^{j_i}$. At the largest bit where two greedy words differ, the word with a zero cannot make up the difference using lower digits. The two original sums are distinct. Taking logs of the product for $v_{m+1}$ proves the inequality. It also applies with $h=\log|\beta|$ when $\beta<-1$, by complementing the bits at odd exponents, which translates the entire signed subset-sum set. The bound attains $2^m$ whenever all consecutive gaps are at least $L$.

The same bound has a direct formulation in a prime cycle, with no height or lifting hypothesis. Let $g_1,\ldots,g_m$ be any nonzero generators of $C_p$, with $p$ odd. For any nonzero multiplier $t$ arrange the absolute least representatives of $tg_i$ as $0<a_1\le\cdots\le a_m\le(p-1)/2$. Then
```math
 \log|S(g_1,\ldots,g_m)|\ge
   \mathop{\mathrm{Leb}}\!\left(\bigcup_{i=1}^m[\log a_i,\log a_i+\log2]\right).
```
Indeed complementing bits with negative representatives translates the subset sums. Apply the same greedy construction with ratios $a_{i+1}/a_i$. Lower selected terms in each greedy word sum to strictly less than $a_m$, so the full positive representative sum is below $2a_m<p$. All these integer distinctions survive reduction. Maximizing the length of the union over $t$ gives a cyclic certificate computed from the original generators.

A single such multiplier can miss exponential growth for unrestricted lists. To see the quantitative loss, take $m=\lfloor(\log_2 p)/3\rfloor$ independent uniformly random nonzero residues. With probability tending to one all $2^m$ sums are different. Indeed each nonzero signed relation holds with probability at most $1/(p-1)$ by conditioning on one participating coordinate, so the union bound costs at most $3^m/(p-1)$. Yet with probability tending to one, simultaneously for all $t$, the displayed certificate is $O(\sqrt m)$. Partition the possible magnitudes into dyadic bins $((p/2)2^{-l-1},(p/2)2^{-l}]$ for $l\ge0$. If at least $2k$ bins are occupied, at least $k$ independent coordinates must be at most $(p/2)2^{-k}$ for that fixed $t$. The probability for a specified coordinate is at most $2^{1-k}$, so the probability for some $t$ is at most $p\binom mk2^{k(1-k)}$. This tends to zero for $k=\lceil3\sqrt m\rceil$. Each occupied bin contributes at most $2\log2$ to the length of the union. Thus any proof from one dilation and magnitude scales must exploit the consecutive geometric ordering in an essential way.

## The shape of maximal faithful Salem masks

Assume now $1<\beta<2$ is a Salem number, so $h=H$, and $0\le D=(\log q-d\log n)/H\le n$. Every nonempty faithful mask of maximum cardinality satisfies
```math
 (L-1)+\sum_{i\lt m}\min\{j_{i+1}-j_i-1,L-1\}
 =\mathop{\mathrm{Leb}}(J+[0,L])-|J|
 \le d\log n/H+1.
```
Indeed its expanded length is at most $(\log q)/H$, and its cardinality is at least $\lfloor D\rfloor$. Fill every interior gap with fewer than $L-1$ missing integer sites. This fills at most $d\log n/H+1$ sites. The resulting union has at most $1+(d\log n+H)/(\log2-H)$ intervals, because each unfilled gap contributes $L-1$. The same statements for a faithful mask of size at least $`m_*-u`$ hold upon adding $u$ to the expansion budget. Thus, for $H$ bounded away from $\log2$, a maximizing mask is a union of $O(1+d\log n)$ intervals with at most $O(1+d\log n/H)$ deletions. Specifying the interval endpoints and the deleted positions costs $O((1+d\log n/H)\log(2n))$ nats. This statement concerns all maximizing masks, including those chosen after inspecting the secondary cycle.

A different consequence concerns sparse random masks along $H\to0$, $nH\to\infty$. Retain each site independently with probability $cH$, for fixed $c>0$. For $u$ between $L$ and $n-1$, the indicator that $u\in J+[0,L]$ has expectation $1-(1-cH)^{L+O(1)}$. Indicators separated by more than $L$ are independent. Thus the expanded length has variance $O(n(L+1))$, and its ratio to $n$ converges in probability to $1-2^{-c}$. The number of selected sites is $(c+o(1))nH$ in probability. For any $a<1-2^{-c}$, with probability tending to one the *same mask* has more than $\exp(anH)$ native ordinary sums. It therefore contains a new collision at each compatible $q\le\exp(anH)$, even when the roots and primes are chosen after the mask. The two witnessing words may depend on the prime. This counts independent sites and gives structure at the secondary scale $nH$. A field-independent lower bound for $H$ remains open.


The shape theorem also holds for full radical extensions, with a common stride in place of ordinary intervals. Suppose $\alpha^b=\beta$ for a Salem number $\beta$ and $[\mathbb Q(\alpha):\mathbb Q(\beta)]=b$. Then $\log M(\alpha)=\log\beta=H$. For each residue $r\bmod b$ define $`J_r=\{(j-r)/b:j\in J,\ j\equiv r\bmod b\}`$ using $0\le r<b$. The $b$ sums on these masks are recoverable separately from the native sum because $1,\ldots,\alpha^{b-1}$ are independent over $\mathbb Q(\beta)$. Consequently
```math
   \log|S_J(\alpha)|=\sum_r\log|S_{J_r}(\beta)|
                 \ge H\sum_r\mathop{\mathrm{Leb}}(J_r+[0,L]).
```
For a maximizing faithful mask, subtract $|J|$ from the sum of expanded lengths. The same budget $d\log n/H+1$ bounds the total excess across all lanes. Each nonempty lane contributes $L-1$ for its first occupied component, and every unfilled gap after the same filling rule contributes another $L-1$. It follows that at most $(d\log n+H)/(\log2-H)$ progressions of stride $b$, with at most $d\log n/H+1$ deletions in total, suffice for the entire mask. This also holds for a Pisot unit in place of $\beta$ whenever $1<\beta<2$. For the random-mask conclusion above, boundary segments across all lanes have total length $O(bL)$ and variance remains $O(n(L+1))$ by independence across lanes. Thus the same threshold $1-2^{-c}$ applies whenever $b=o(nH)$, as follows from $d\log n=o(nH)$.
