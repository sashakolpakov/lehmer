# A full signed box around a typical ordinary prime endpoint

Let $y\ne0$ belong to a prime field, and put $A=S_n(y)=\{\sum_{i<n}e_i y^i:e_i\in\{0,1\}\}$ and $K=|A|$. With independent fair bits let $Y=\sum_{i<n}e_i y^i$. For any $u>0$, except with probability at most $e^{-u}$, there are at least $2^n e^{-\log K-u}$ masks $I\subseteq\{0,\ldots,n-1\}$ for which
\[
        Y+\left\{\sum_{i\in I}d_i y^i:d_i\in\{-1,0,1\}\right\}\subseteq A .
\]
All sites of each mask can change simultaneously. There is such a mask of size at least $n/2-\sqrt{n(\log K+u+1)/2}$. If $\log K=o(n)$ and $u\to\infty$, $u=o(n)$, its translated box contains at least $K^{1/4-o(1)}$ distinct endpoints. These bounds use the original multiplier at stride one and hold without any condition on its multiplicative order.

Write $F_a$ for the binary words evaluating to $a$. A fair endpoint has $|F_Y|\ge 2^n e^{-u}/K$ except with the stated probability, by summing the probabilities of the at most $K$ exceptional endpoints. The number of masks shattered by $F_a$ is at least $|F_a|$. For the induction proving this fact, split the family by its last bit into $F_0,F_1$ on $n-1$ sites. The shattered masks omitting the last site include the union of the two shattered-mask families. Those including it contain the common masks with that site appended. The two counts add to at least $|F_0|+|F_1|$ by induction. A shattered mask admits every assignment on its sites at that fixed endpoint. For prescribed $d_i$, begin with a representative whose digits are one on the negative entries and zero on the positive ones, then change those bits. This produces the entire centered box. A uniform half-mask has probability at most $e^{-2v^2/n}$ to have fewer than $n/2-v$ sites, yielding the size assertion.

More generally, consider any list $\mathcal E$ of nonempty masks fixed before sampling the pin. The same $I$ can satisfy
\[
 \left||I\cap E|-|E|/2\right|\le
 \sqrt{|E|(\log K+u+\log(2|\mathcal E|)+1)/2}
 \qquad (E\in\mathcal E).
\]
Indeed the uniform half-mask fails these tests with probability strictly below the cube density of the shattered masks. Taking all intervals gives local density $1/2+o(1)$ on intervals of lengths much larger than $\log K+u+\log n$.

The half-site threshold is sharp for the Salem candidate class. Let $\beta$ be a fixed Salem number with $\beta<2$, and let $\zeta$ be one of its conjugates of modulus one. If any translate of the full signed box on $I$ is contained in $S_n(\beta)$, the widths of the two sets in the complex embedding give
\[
 f(\theta)=\sum_{i<n}(1-2\mathbf1_I(i))\,|\operatorname{Re}(e^{i\theta}\zeta^i)|\ge0
 \qquad\text{for every }\theta .
\]
The width of a finite set is its maximum real projection minus its minimum, and widths add under Minkowski addition. Integration gives $2|I|\le n$. In fact $2|I|<n$ whenever $n>0$. If equality held then the nonnegative continuous $f$ would vanish identically. Every even Fourier coefficient of $|\cos\theta|$ is nonzero, forcing $\sum_i (1-2\mathbf1_I(i))\zeta^{2ki}=0$ for $0\le k<n$. The numbers $\zeta^{2i}$ are distinct, since $\zeta$ is not a root of unity, contradicting Vandermonde invertibility. More quantitatively the coefficient of order $2k$ gives
\[
 \left|\sum_{i<n}(1-2\mathbf1_I(i))\zeta^{2ki}\right|
             \le(4k^2-1)(n-2|I|),\qquad k\ge1,
\]
using $|\widehat f(2k)|\le\widehat f(0)$ and the Fourier coefficients of $|\cos\theta|$. The same constraints hold at every sufficiently large reducing prime at $n=\lfloor\log_2p\rfloor$. The modular center is an ordinary sum by taking the zero perturbation. Fix one such native representative. For every ternary perturbation choose an ordinary representative of its translate. The difference then has coefficient bound two and absolute norm at most $C_\beta(2n)^{d-2}\beta^n<p$ eventually, so every required equality lifts.

## Distinct points in the box

For an arbitrary $m$-site mask $I$ one has
\[
                    \log |S_I(y)|\ge\frac{m}{2n-1}\log K .
\]
Choose one uniform endpoint and take its lexicographically first representative $W$. On every mask $E$, the restriction $W|_E$ is the lexicographically first representative of its own partial sum on $E$, since a smaller equal-sum restriction would improve $W$. Thus $H(W|_E)\le\log|S_E(y)|$, where the entropy here is that of the restricted word. Over $-n<s<n$, the sets $(I+s)\cap[0,n)$ cover each original site exactly $m$ times and have support size at most $|S_I(y)|$ by scaling with $y^s$. Shearer's entropy inequality now gives $m\log K\le(2n-1)\log|S_I(y)|$. The signed box contains a translate of $S_I(y)$, proving the distinct-point bound.

At an odd prime the same box also contains a proper centered binary cube of dimension at least $mb/(2n-1)$, with $b$ the largest number of original sites whose binary subset sums are all distinct. Indeed, take a maximizing site set $B$. Averaging $|I\cap(B+s)|$ over the same shifts gives $mb/(2n-1)$. Restricting a translate of $B$ preserves its binary independence. On this intersection use the two digits $-1,1$ inside the box and zero elsewhere. Two different assignments cannot agree because two is invertible and the binary sums are distinct. Thus the subexponential-support hypothesis gives a dimension of at least $(1/4-o(1))b$ around almost every fair pin.

There is also a **proper centered ternary progression of dimension at least $c m b/(2n-1)$**, with an absolute $c>0$ at every odd prime. From the binary-independent sites just found, proportional higher-degree independence retains a fixed positive fraction with no nonzero relation whose coefficients have absolute value at most two. The hypotheses hold since their additive characters and their doubles are both binary-independent, and the additive group has no two-torsion. Any coincidence of two ternary assignments would give such a relation. All the resulting values already lie in the translated box around the pin. [Finite proportional extraction, including the digit-width dependence](how-many-permutations-of-one-prime-power-list-recover-every-binary-word.md#extracting-positions-with-a-wider-digit-alphabet) · [Hare and Yang, Proposition 2](https://arxiv.org/pdf/1808.03128#page=5)

## A proper progression at small Salem sources

Fix a Salem number $\beta$ with $0<h=\log\beta\le1/100$, and sample fair words at its native ordinary endpoint or at any sufficiently large reducing prime $p$ at $n=\lfloor\log_2 p\rfloor$. Except with probability $\exp(-nh+O_\beta(\log(2n)))$, that endpoint is the center of a proper signed ternary progression in the original binary support with
\[
           3^m\ \text{distinct ordinary values},\qquad
           m=\left\lfloor\frac n{\lceil(\log 3)/h\rceil+20}\right\rfloor .
\]
In particular the logarithm of its size is at least $nh-O(nh^2)-O(1)$ with absolute constants. For each fixed source this is an asymptotic width statement. The error in the exceptional probability can depend on its degree.

The native scalar packing bound gives $K\le C_\beta(2n)^{d-2}e^{nh}$, where $d=\deg\beta$. Therefore, outside endpoint probability $K e^{-2nh}$, the fraction of masks shattered by its fiber is at least $e^{-2nh}$. Test a uniform mask on an infinite fair sequence. Greedily retain an occupied site, then test the sites starting $g=\lceil(\log3)/h\rceil$ positions later. The numbers of failures before the successive successes are independent geometric variables $G_j$ with $\Pr(G_j=k)=2^{-k-1}$ for $k\ge0$. The first $m$ successes fit into $[0,n)$ when $\sum_{j=1}^m G_j\le 20m$, by the definition of $m$. Since $\mathbb E(3/2)^{G_j}=2$, failure has probability at most
\[
             \exp[-m(20\log(3/2)-\log2)] .
\]
For fixed $h\le1/100$ and all large $n$ this is strictly smaller than $e^{-2nh}$, because $20\log(3/2)-\log2>2(\log3+21/100)$. Some shattered mask therefore contains $m$ such sites.

Consecutive positive real weights on these sites increase by a factor at least three. In a difference of two ternary words the last nonzero digit times its weight strictly exceeds the sum of all earlier possible magnitudes, by the finite geometric series with coefficient bound two. Every ternary tuple thus gives a distinct point of the box. At a reducing prime, a nonzero difference on these sites has absolute norm at most $C'_\beta(2n)^{d-2}e^{nh}<p$ eventually. This retains all $3^m$ distinct points. The ambient support log size is $nh+O_\beta(\log(2n))$: taking sites spaced by $\lceil(\log2)/h\rceil$ alone gives a weaker lower bound, while the full positive scalar attractor is an interval for $\beta<2$ and gives $K\ge\beta^n$ by its fixed-width length comparison. The progression size therefore retains a fraction $1-O(h)$ of the ambient support exponent. A source-independent positive lower bound for that exponent remains open.

## One fixed progression at many ordinary centers

For any odd-prime sequence with $\log K=o(n)$ and $b\ge1$, there are a fixed center set $U$ and a single proper centered ternary progression $P$ on original sites satisfying
\[
      U+P\subseteq S_n(y),\qquad |U|\ge 2^{b/2-1},\qquad
                   \dim P\ge c\, b^2/\log(2K)
\]
for an absolute $c>0$ and all sufficiently large widths. The center set consists of ordinary occupied values. Translates by different centers may overlap.

To show this, set $k=\lceil 2\log_2 K/b\rceil$ and $\theta=1-2^{-1/k}$. For a pin $a$ write $\pi_a=|F_a|/2^n$. A union of $k$ independent $\theta$-masks has the uniform half-mask law. Whenever this union is shattered by $F_a$, all $k$ individual masks are shattered. Thus a $\theta$-mask is shattered at $a$ with probability at least $\pi_a^{1/k}$. Averaging also over the independent fair pin gives
\[
       \mathbb E_I\Pr_Y(I\text{ is shattered at }Y)
             \ge \sum_a\pi_a^{1+1/k}\ge K^{-1/k}.
\]
The probability that $|I|<\theta n/2$ is at most $e^{-\theta n/8}<K^{-1/k}/2$ eventually: $k\theta\ge(\log2)/2$, while both $\log K$ and $k$ are $o(n)$. Some fixed mask meeting the size condition therefore has fair center mass at least $K^{-1/k}/2$. Each individual pin has mass at most $2^{-b}$ by conditioning on the digits outside a largest binary-independent set. This gives the stated cardinality of $U$. The proportional ternary extraction on this fixed $I$ gives dimension $\gg\theta b\gg b^2/\log(2K)$.

For the fixed small Salem sources above, as $h\downarrow0$ the same argument gives a stronger pair of bounds,
\[
 \log|U|\ge nh(1-O(\sqrt h))-O_\beta(\log(2n)),\qquad
 \log|P|\ge nh(1-O(\sqrt h))-O(1).
\]
These hold with absolute constants in the $O(\sqrt h)$ terms, in the limit of large $n$ first at each source. Use instead $k=\lceil h^{-1/2}\rceil$ and a $\theta$-mask at the same $\theta=1-2^{-1/k}$. Retain occupied sites spaced by $g=\lceil\log(3)/h\rceil$. The extra waits $G_j$ now have success probability $\theta$. At $s=-\log(1-\theta/2)\ge\theta/2$, their exponential moment is $2-\theta\le2$. With $m=\lfloor n/(g+\lceil10/\theta\rceil)\rfloor$, the probability that $m$ such sites fail to fit is at most $\exp[-(5-\log2)m]$. Here $m\log3\ge nh(1-O(\sqrt h))-O(1)$. Since $\log K\le nh+O_\beta(\log(2n))$, the bad-mask probability is less than $K^{-1/k}/2$ for every sufficiently small fixed $h$ at all sufficiently large $n$. Choose one good $I$ of center mass at least $K^{-1/k}/2$. Its $m$ spaced sites give the same proper progression $P$ at all those centers. Taking sites at spacing $\lceil\log(2)/h\rceil$ in the original word gives $b\ge\lfloor n/\lceil\log(2)/h\rceil\rfloor$. The bound $|U|\ge 2^{b-1}K^{-1/k}$ proves the claim. The norm bound above transfers properness to the stated prime reductions.

In particular the five-digit support on those $m$ sites satisfies $|P-P|\le K^2/|U|$ by Ruzsa's triangle inequality and $U+P\subseteq S_n(y)$. Thus increasing the digits on this proper ternary progression from three to five costs only $O(\sqrt h)nh+O_\beta(\log(2n))$ in log cardinality. This specifies the additive compression forced at one common set of centers.

There is an exact consequence for the relations on these same generators $a_1,\ldots,a_m$. Set $D=\log(|P-P|/3^m)$ and choose a maximal subset $J$ on which switching to four consecutive digits preserves injectivity when all other sites use three. The resulting mixed box is a translate of a subset of the five-digit image. Hence $|J|\le D/\log(4/3)$. For every $i\notin J$ there is a relation $\sum_v c_v a_v=0$ with $c_i=3$, with $|c_v|\le3$ on $J$, and with $|c_v|\le2$ at all other positions. Indeed adding the fourth digit also at $i$ creates a collision by maximality. A coefficient of magnitude less than three at $i$ would already have been a difference of two assignments in the injective mixed box. Change the overall sign if needed. Thus one exceptional set of size $O(\sqrt h)m+O_\beta(\log(2n))$ suffices for all these ternary carries.
