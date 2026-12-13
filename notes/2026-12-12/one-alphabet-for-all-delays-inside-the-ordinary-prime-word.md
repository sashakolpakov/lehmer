# One alphabet for all delays inside the ordinary prime word

Let $S_n(x)$ be the ordinary binary subset sums of $1,x,\ldots,x^{n-1}$. At an original short-prefix minimizing prime $2^n<p<2^{n+1}$ write $\alpha$ for the native unit that gives exactly the same labeled word partition, $d$ for its degree and $H=\log M(\alpha)$. Suppose these marks follow a sequence on which $H\to0$. For $0\le L\le n-\sqrt n$ write $N=n-L$. Fix $0<c<\pi/2$ and let $r$ be the largest power of two at most $c/(H\log(1/H))$.

There is **one** alphabet $B\subseteq S_N(x)$, chosen before any shifts are specified, with
```math
 \log |B|=(1+o(1))NH .
```
For every $t\le r-1$, every $0\le h_i\le L$, and every choice of signs, the original $n$ sites admit disjoint masks on which one can independently write translates of $\pm x^{h_i}B$. Thus a translate of each sum
```math
                 \sum_{i=1}^t \pm x^{h_i}B
```
is contained in $S_n(x)$. The masks and translations may depend on the shifts and signs. Every combination of the $t$ letters uses ordinary digits zero and one. In particular, if the shifts are grouped into integer polynomials $P_1,\ldots,P_b$ of degrees at most $L$ with combined coefficient absolute sum at most $r-1$, then a translate of $\sum_j P_j(x)B$ fits in the ordinary word. All individual choices of shifts, their repetitions, and the polynomials are covered by the same $B$.

The factor $N=n-L$ is sharp. If $B_0\subset S_n(x)$ and a translate of $x^L B_0$ also lies in $S_n(x)$, then at every sufficiently large original mark
```math
       \log |B_0|\le (n-1-L)_+ H+d\log(4n+1).
```
Thus even the single largest delay imposes the leading loss attained by the simultaneous construction. The result concerns the actual minimizing marks in every signature. It strengthens the common-alphabet construction for which the weights were prescribed before choosing the alphabet. [Minimizing prime and original word partition](one-ordinary-multiplier-per-width-with-half-the-bits-in-each-block.md) · [Common alphabets for prescribed weights](how-many-copies-of-one-alphabet-fit-in-a-single-ordinary-power-word.md)

## Finding the period without a restriction on conjugate ratios

For a dyadic integer $q$ put $e_q=[\mathbb Q(\alpha):\mathbb Q(\alpha^q)]$. On doubling $q$, this degree either stays fixed or doubles by the quadratic equation over the field of the next power. Thus $q/e_q$ starts at one, either stays fixed or doubles, and tends to infinity because $e_q\le d$. Select the first $q$ with $q/e_q=r$ and put $e=e_q$. Then $q=re\le rd$ and the unit $v=\alpha^q$ has $\log M(v)=rH$ by the absolute height formula. The first $e$ powers of $\alpha$ form a basis over $\mathbb Q(v)$.

Use the first $N'=q\lfloor N/q\rfloor$ sites. In every period of $q$ sites make $r$ consecutive groups of $e$ positions. For $0\le j<r$ let $A_j$ be the native ordinary endpoint set from the sites congruent to $je,\ldots,(j+1)e-1\bmod q$. Put $m=N'/q$. The basis over $\mathbb Q(v)$ makes the $e$ contributions in each group independent as field coordinates. Consequently
```math
 |A_j|=|S_m(v)|^e,\qquad \log |A_j|\ge (N'/r)R(rH).
```
Here $R(s)$ is the known degree-uniform lower bound for the ordinary support rate at log measure $s$. For every fixed $c'<\pi/2$, it satisfies $R(s)\ge s-O_{c'}(e^{-c'/s})$ as $s\downarrow0$. The finite-width lower bound follows by submultiplicativity at the single unit $v$. [Finite-width support bound and exponential error, equations (1) and (6)](../2026-12-11/when-all-strides-follow-the-original-growth-rate-on-the-same-binary-word.md)

## A large common alphabet on the unshifted groups

Map $\prod_{j=0}^{r-1} A_j$ to its $r-1$ differences $a_j-a_0$. Each difference lies in the signed embedding box of width $N$ with coordinate moduli at most $2N\max(1,|\sigma\alpha|)^{N-1}$. Its number of lattice points is at most $(4N+1)^d e^{(N-1)H}$ by packing balls of radius one half in the maximum norm over the real and complex embeddings. Distinct integers in the order are at distance at least one by the nonzero integral norm. One fiber supplies fixed $c_j$ with $c_0=0$ and a set $B\subseteq A_0$ with $c_j+B\subseteq A_j$. In that fiber $a_0$ determines the entire tuple. Hence
```math
 \log|B|\ge NH-N\big(rH-R(rH)\big)
                  -O\big(rd\log(2N)+q\big).
```
Here $0\le N-N'<q$ and $R(s)\le\log 2$. Choose $c<c'<\pi/2$. The first error divided by $NH$ tends to zero since $rH\le c/\log(1/H)$ gives $e^{-c'/(rH)}\le H^{c'/c}$. The marks have $d\le\log n$ and $H\gg 1/d$ by the house theorem, so the other errors are $o(NH)$ uniformly for $N\ge\sqrt n$. The ordinary embedding box supplies the matching upper bound. The labeled full-width reduction preserves these letters and all the prescribed native realizations. [Uniform house bound](https://arxiv.org/abs/1912.12545)

## Disjoint encodings after arbitrary shifts

For the requested shifts $h_i$, take their least residues $u_i$ modulo $e$ and reorder the requests by nondecreasing $u_i$. Number them $i=0,\ldots,t-1$. Assign the $`i`$th request the interval of output residues
```math
          ie+u_i,\ldots,(i+1)e+u_i-1\pmod q .
```
The endpoints increase in this order, and the next interval starts strictly beyond the last occupied residue. The last interval ends below $q$ since $t\le r-1$. Subtracting $h_i$ from the start gives a multiple of $e$ modulo $q$, so this interval is the translate by $h_i$ of one of the original groups. Shifting any of its source words gives a binary encoding of $\alpha^{h_i}(c_j+B)$ on the assigned residues. All physical sites are below $N+L=n$. Although two requests may choose the same source group, their physical output sites are disjoint. Complementing all digits of a chosen source mask realizes a translate of its negative. This proves the simultaneous assertion. If the requested shifts are all congruent modulo $e$, all $r$ requests fit by using every interval in the rotated partition of the residue cycle.

## The upper bound for a single delay

Lift each $b\in B_0$ and its translated image $c+x^L b$ to their unique native ordinary values $b'$ and $w_b$. Choose $`b_*`$ as a base point. If
```math
      (w_b-w_{b_*})-\alpha^L(b'-b_*')
```
were nonzero its norm would be at most $(2n)^d e^{(n-1+L)H}<p$. Here $L\le n-1$, and the original short minima eventually satisfy $H<\log(13/10)$, giving $2H<\log2$ with a fixed margin. Reduction gives zero, so the expression vanishes. In every expanding embedding the native differences of the $b'$ have modulus at most $n|\sigma\alpha|^{n-1-L}$ by comparison with the differences of the $w_b$. In every other embedding the differences of the original $b'$ already have modulus at most $n$. Packing the resulting box as above proves the claim. [Height ceiling at the original minimizing marks](counting-ordinary-sums-over-arithmetic-progressions-at-the-minimizing-multipliers.md)

## What the number of independent choices measures

For example take $L=\lfloor n/2\rfloor$ and fix any $0<\eta<1/2$. Define $t_n$ as the largest number of independently encodable terms with the simultaneous property above, requiring $|B|\ge |S_n(x)|^\eta$ and a single alphabet for all the requests. This is a statistic of the original finite word and masks. In the zero-delay test, each of the $t_n$ disjoint sets of sites has at least $\log_2|B|$ positions, hence
```math
       t_n\le \frac{n\log 2}{\eta\log |S_n(x)|}.
```
If Lehmer holds, the minimizing supports have positive exponential rate and $t_n$ stays bounded. If Lehmer fails, the minimizing marks have $H\to0$ and $\log |S_n(x)|=(1+o(1))nH$ by the same ordinary rate and box estimates. Our construction yields $t_n\ge r-1\to\infty$. Thus a uniform bound on the number of these independently encodable delayed terms would settle the original question. Proving such a bound remains open.
