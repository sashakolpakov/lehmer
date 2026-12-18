# The largest fraction of square phase energy at an ordinary power

Let $p$ be an odd prime, $n=\lceil\log_2p\rceil$, $x\in\mathbb F_p^\times$, and put $t_i(h)=\langle hx^i/p\rangle$ in centered turns. Define the rational number
~~~math
        \Lambda_n(x)=\max_{h\ne0,\ 0\le j\lt n}
          \frac{t_j(h)^2}{\sum_{i=0}^{n-1}t_i(h)^2}.
~~~
Let $W_n$ be the fair binary sum on these powers and $Y_n(x)$ its number of possible values. At every prime and multiplier,
~~~math
                \ln Y_n(x)\ge H(W_n)\ge c n\Lambda_n(x)                 \tag{1}
~~~
with an absolute $c>0$. Every frequency enters the maximum, regardless of its Fourier magnitude. If $x$ reduces a root of a fixed nontorsion algebraic unit polynomial minimal over $\mathbb Q$, of Mahler measure $1<M<2$, then at all its reducing primes
~~~math
                        \Lambda_n(x)\longrightarrow 1-M^{-2}.           \tag{2}
~~~
This is uniform even for varying monic irreducible unit polynomials $P$ with $M(P)\le 2-\eta$ for fixed $\eta>0$, provided $\lVert P\rVert_2^2(\deg P)\ln n=o(n)$. The approximation is in absolute error. In particular (1) certifies exponential ordinary growth whenever a single centered row keeps a fixed positive fraction of its energy at one site. A uniform source of such rows for the putative slow multipliers remains open.

## Sampling bits and allowing a different character at each site

For arbitrary generators $z_1,\ldots,z_N$ of a finite abelian group, write $t_{hj}$ for the centered turns of character $h$ at $z_j$. Define
~~~math
 w_i=\max_{h:\,t_{hi}\ne0}
      \left(\sum_j\min\!\left(1,\,t_{hj}^2/t_{hi}^2\right)\right)^{-1},
~~~
using zero for an empty maximum. The entropy of their fair binary sum is at least $c_0\sum_i w_i$ with absolute $c_0>0$. Choose a maximizing character separately for each site of positive weight. By raising it to the power $\lceil1/(4|t_{hi}|)\rceil$, its new phases $s_j$ have $|\sin(\pi s_i)|\ge1/\sqrt2$ and
~~~math
 \sin^2(\pi s_j)\le C\min(1,t_{hj}^2/t_{hi}^2)
~~~
with, for example, $C=\pi^2$. Indeed the new target before centering has absolute value in $[1/4,3/4]$, and the multiplying integer is at most $1/|t_{hi}|$.

Retain sites independently with probabilities $w_i/(4C)$. For a fixed mask the entropy of the retained fair sum is at most that of the original, since adding independent bits cannot decrease entropy. In the chain rule for the retained bits' information about their sum, reveal them in decreasing $w_i$ order. Conditional on earlier bits, the magnitude of half the difference of the two conditional character means for bit $i$ is $|\sin(\pi s_i)|$ times the product of $|\cos(\pi s_j)|$ over later retained sites. This bounds their total variation distance below. The information supplied by a fair bit is at least half the squared total variation by Pinsker's inequality. Averaging the squared product over the independent later masks gives
~~~math
       \prod_{j\ {\rm later}}\left(1-\frac{w_j}{4C}\sin^2(\pi s_j)\right)
       \ge 1-\frac{w_i}{4C}\sum_j\sin^2(\pi s_j)\ge\frac34 .
~~~
The event that $i$ is selected is independent of this product. Summing gives $c_0=3/(64C)$.

For powers choose a maximizing pair $(h,j)$ in $\Lambda_n$. Use the direction from $j$ with the longer remaining segment, including $j$ itself. It supplies a prefix of length $m\ge n/2$, in the forward or reversed order, with first term $t_j$, and with total squared energy at most that of the full row. For the forward direction use the powers $1,x,\ldots,x^{m-1}$, the initial character $hx^j$, and reveal bits from left to right. For the reverse direction use multiplier $x^{-1}$ at the same initial character. This reversed word gives the same entropy as a length-$`m`$ forward word by dilation and permutation. In either direction at site $i$ translate the initial character by the inverse $`i`$th power of the chosen multiplier. All later sites then read the same tail starting just past the original peak. Use constant selection probability $\Lambda_n/(4C)$ in the preceding proof. The sum of the later clipped squared phases before amplification is at most $1/\Lambda_n$, uniformly at every site. It follows that $H(W_n)\ge c_0m\Lambda_n$, proving (1) with $c=c_0/2$. [Earlier contrast estimate at a fixed total logarithmic loss](a-degree-independent-loss-before-binary-fourier-phases-can-wrap.md#a-single-finite-field-frequency-and-ordinary-growth)

For example let $\sum b_i T^i$ be any integral relation at $x$ supported within the word, of coefficient length $B=\sum |b_i|$. If its evaluation on any translated centered phase row inside the word has a nonzero integer carry, then $\max_i|t_i|\ge1/B$. Equation (1) gives $n^{-1}\ln Y_n\ge c/(B^2\sum_i t_i^2)$. This holds simultaneously for every relation, with unrestricted span and arbitrary signature.

## Predicting a peak through arbitrary integer carries

Let $P$ be a monic irreducible unit polynomial of degree $d$, and write $D_j$ for the Gram determinant of the coefficient vectors of $P,TP,\ldots,T^{j-1}P$, with $D_0=1$. For $m>d$ put
~~~math
                     b_m=1-D_{m-d-1}/D_{m-d}.
~~~
This is the maximum of $|u_0|^2/\sum_{i<m}u_i^2$ over nonzero real words satisfying $P(S)u=0$, where $S$ is the forward shift. Indeed such words form the kernel of the matrix of the $m-d$ recurrence rows. The squared norm of the projection of the first coordinate vector onto its kernel is one minus the contribution of the projection onto the row span. Only the first row has a nonzero first entry, of magnitude one. The first entry of the inverse row Gram matrix is its first principal cofactor $D_{m-d-1}$ divided by $D_{m-d}$. Reversing the normalized unit polynomial gives the same determinants by reflecting both rows and columns.

Put $A=\lVert P\rVert_2^2$, $M=M(P)$, $H=\ln M$, and assume $P(x)=0\bmod p$. For integers $k\ge d$ with $J=\lfloor(n-1)/(2k)\rfloor\ge1$ one has
~~~math
                       \Lambda_n(x)\le\max\{b_{k+1},\,A/(4J)\}.         \tag{3}
~~~
Choose a centered row and one of its largest sites. Take the direction in which at least $(n-1)/2$ sites follow it. In the reverse direction use the reversed unit polynomial. The next $J$ disjoint blocks of $k$ entries obey the polynomial recurrence modulo one. Each block with an inhomogeneous row over the reals contains a nonzero integer value of $P(S)t$. Cauchy–Schwarz forces the squared energy of that block to be at least $1/A$. If every block has this property, the whole row has energy at least $J/A$, while the peak contributes at most $1/4$.

Otherwise choose a block on which every supported recurrence is homogeneous. It is the restriction of a real solution $u$ which extends back to the peak. Using the unit endpoint to solve successively backwards gives $u_i\equiv t_i\bmod1$ throughout this extension. If $u$ agrees with $t$ everywhere back to the peak, the first $k+1$ sites from the peak give its energy fraction at most $b_{k+1}$. Otherwise let $i$ be the last mismatch before the block. Then $|u_i|\ge1/2$, and the following $k$ entries are the actual centered values. With $b=b_{k+1}$ the projection inequality on these $k+1$ sites gives
~~~math
           \sum_{l=1}^k t_{i+l}^2\ge (b^{-1}-1)u_i^2
                             \ge(b^{-1}-1)t_{\rm peak}^2 .
~~~
These $k$ sites are strictly after the peak even when $i$ is the peak itself. This proves (3). In particular the cost of one wrap still enforces the sharp prediction bound on any earlier peak.

## The lower bound at a reducing prime

For $n>d$ put $`R=(d/2)\sqrt n\,(M^{n-1}/p)^{1/d}`$. The finite native-to-prime character approximation in the reference gives
~~~math
              \Lambda_n(x)\ge
         \left(\frac{(\sqrt{b_n}-4R)_+}{1+4R}\right)^2 .              \tag{4}
~~~
In fact choose a real solution to the recurrence on $n$ sites with squared norm one and first value $\sqrt{b_n}$, attaining the projection bound. Dividing it by four gives in turns a native character on the powers of a root $\alpha$ of $P$. The first $d$ sites prescribe the character on the integral power basis of $\mathbb Z[\alpha]$ and all later sites follow by the recurrence. The trace transference estimate approximates its native angles through the word by a prime-field character with Euclidean error at most $R$ in turns after choosing lifts. The published bound in the linked research note is in radians and must be divided by $2\pi$. Centering the approximation can only decrease its Euclidean norm, and its first distance to the nearest integer is at least $\sqrt{b_n}/4-R$ by the triangle inequality on the circle. When this is positive the character is nonzero. These facts give (4). [Trace transference, equation (3)](../../research/lehmer-mahler-measure/how-much-of-the-first-bit-a-single-character-detects.md)

For $K=m-d\ge1$ the finite prediction estimate gives
~~~math
  H\le\frac12\ln\frac{D_K}{D_{K-1}}
       \le H+\frac{(d-1)H+(d/2)\ln(K+d)}{K}.
~~~
It follows that $b_m\ge1-M^{-2}$ at every $m>d$. If $k\ge2d$ and $H$ is bounded then $b_{k+1}\le 1-M^{-2}+O(d\ln(k+1)/k)$. [Gram determinant estimate](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md)

Take $k=\lfloor\sqrt{nd\ln n/A}\rfloor$. Under $A d\ln n=o(n)$ we have $k/d\to\infty$, $k=o(n)$, and the two errors $d\ln(k+1)/k$ and $A/J$ are $O(\sqrt{A d\ln n/n})$. If $M\le2-\eta$ then $R=o(1)$ uniformly since $d\ln n=o(n)$ and $\ln(p/M^{n-1})\gg_\eta n$. Equations (3) and (4) give (2) with absolute error
~~~math
                 O\left(R+\sqrt{A d\ln n/n}\right).
~~~
This conclusion uses the actual centered rows over each prime, including those with integer recurrence errors and those whose Fourier amplitude is arbitrarily small.

## A finite cyclic test with the exact limiting constant

At sufficiently large primes put
~~~math
 n=\lceil\log_2p\rceil,\qquad
 L=\left\lfloor\frac{\ln n}{4\ln2}\right\rfloor,\qquad
 m=\left\lfloor\frac{\ln p}{\ln L}\right\rfloor.
~~~
Keep the multipliers $x$ of order at least $n$ for which the first $L$ powers give fewer than $2^L$ ordinary subset sums. On these marks compute $\Lambda_m(x)$ by the same definition with $m$ sites. Writing $`h_*`$ for the infimum of the log Mahler measures of all nontorsion algebraic units gives
~~~math
      \liminf_{\substack{p\to\infty\\ x\ {\rm kept}}}\Lambda_m(x)
                             = 1-e^{-2h_*}.                            \tag{5}
~~~
The lower limit is over pairs, omitting primes without marks. In particular a fixed positive lower bound for this rational statistic on all sufficiently large kept pairs would give a uniform gap. On the entire range $\Lambda_m(x)\le1/2$ the same mark satisfies
~~~math
         \big|\Lambda_n(x)-\Lambda_m(x)\big|\le n^{-1/4+o(1)},\qquad
         \frac{\ln Y_n(x)}n\ge c\big(\Lambda_m(x)-n^{-1/4+o(1)}\big).    \tag{6}
~~~
The errors are uniform. These tests use neither a cutoff on Fourier magnitudes nor a search for an auxiliary relation once the early collision is known.

Indeed trim a signed difference giving the early collision to have both endpoint coefficients of absolute value one. Choose a monic irreducible factor $P$ vanishing at $x$ on reduction. Its degree is at most $L$ and, by Jensen and Parseval for the signed difference, $M(P)\le\sqrt L$. Its constant coefficient has absolute value one. A cyclotomic factor of degree $d$ has order at most $2d^2$ by the elementary bound $\varphi(t)\ge\sqrt{t/2}$, so the mark's order excludes it. The coefficient bound $\lVert P\rVert_1\le2^d M(P)$ gives $A\le4^L L\le n^{1/2}L$.

Apply (3) and (4) at width $m$. Since $M(P)^m\le\sqrt p$, the transference error is smaller than any fixed inverse power of $n$. The earlier choice of $k$, with $n$ replaced by $m$, gives $d\ln(k+1)/k+A/J\le n^{-1/4+o(1)}$. In the determinant bound the term $dH/k$ obeys that same estimate since $H\le(\ln L)/2\le\ln(k+1)$. Thus $\Lambda_m(x)=1-M(P)^{-2}+O(n^{-1/4+o(1)})$. When $\Lambda_m(x)\le1/2$ this forces $M(P)<3/2$ for all sufficiently large primes. Applying the estimates at $n$ now gives (6). These arguments work for every marked factor of the chosen relation.

The same uniform estimate implies the lower bound in (5). For the reverse bound fix any nontorsion unit $\alpha$ with $M(\alpha)<2$. Its native support at width $l$ is at most $(C l)^{\deg\alpha}M(\alpha)^{l-1}$, hence it has a fixed signed collision. At infinitely many rational primes the minimal polynomial admits a root, by Schur's theorem on prime divisors of polynomial values. Every such root is a kept mark for large $p$. Indeed an order $j<n$ would force $p$ to divide the nonzero norm of $\alpha^j-1$, of absolute value at most $2^{\deg\alpha}M(\alpha)^j<p$. Also $L$ eventually contains the fixed collision. Applying (3) and (4) directly to this fixed polynomial gives $\Lambda_m(x)\to1-M(\alpha)^{-2}$. The infimum can be approached with $M(\alpha)<2$, since examples below two exist. This proves (5). [Native support bound](ordinary-subset-sums-without-bounded-additive-completions-on-a-salem-family.md#growth-at-an-individual-source-and-at-moving-indices)


## Precision at longer collision widths

More generally let $L$ be any integer function tending to infinity with $\sqrt L\ln L=o(\ln n)$, and keep $m=\lfloor\ln p/\ln L\rfloor$. This includes $L=\lfloor(\ln n)^{2-\epsilon}\rfloor$ for every fixed $0<\epsilon<2$. On precisely the same marks defined using this $L$, (5) and (6) hold with the stronger error $n^{-1+o(1)}$ in both the finite measurement of $1-M(P)^{-2}$ and the comparison to the full width on the low-reading range.

Here is a coefficient estimate for a marked factor of an early collision. Reflect the conjugates $\alpha_i$ of $P$ inside the closed unit disk by using $w_i=\alpha_i$ there and $w_i=1/\overline{\alpha_i}$ outside. Put $r=e^{-1/d^2}$. The pairwise inequality
~~~math
 |1-\overline w_iw_j|\ge
 \frac{|\alpha_i-\alpha_j|}
      {\max(1,|\alpha_i|)\max(1,|\alpha_j|)}
~~~
follows from $|1-\bar u v|\ge |u-v|$ for points of the disk in the two same-side cases, with equality in the folded comparison when the roots are on opposite sides. Taking the product off the diagonal uses the nonzero integer discriminant. Smoothing with $`|1-rz|\ge\sqrt r\,|1-z|`$ for $|z|\le1$ costs $O(1)$ in its logarithm. The diagonal terms cost at most $d\ln(1/(1-r))$. Expanding the smoothed logarithms therefore gives
~~~math
 \sum_{j\ge1}\frac{r^j}{j}\left|\sum_i w_i^j\right|^2
                      \ll d(\ln(2d)+H).
~~~
On the unit circle, $|P(z)|=M(P)\prod_i|1-w_i\bar z|$. Smooth each factor at $v=e^{-1/d}$ at total log cost at most $1/2$. Cauchy–Schwarz on its log series and $\sum_{j\ge1}(v^2/r)^j/j\ll\ln(2d)$ give
~~~math
   \ln\lVert P\rVert_2\le\ln\max_{|z|=1}|P(z)|
        \le H+O\!\left(1+\sqrt{d(\ln(2d)+H)\ln(2d)}\right).
~~~
Since $d\le L$ and $H\le(\ln L)/2$, this gives $\ln A\ll\sqrt L\ln(2L)=o(\ln n)$. [Discriminant and reflected-power estimates](the-first-prime-hecke-coefficient-after-a-drop-in-the-ordinary-scores.md)

At width $w=m$ use $k=\lfloor w/[4(A+1)(\ln(3L))^4]\rfloor$. Then $k=n^{1-o(1)}$ and $d\ln w/k=n^{-1+o(1)}$. Write $a=1-M(P)^{-2}$. Voutier's bound $H>2/(\ln(3d))^3$ gives $a\gg(\ln(3L))^{-3}$. Consequently the second term $A/(4J)$ in (3) is less than $a$ for all sufficiently large marks. The first term is at most $a+n^{-1+o(1)}$ by the determinant estimate. The lower-bound error in (4) still decays faster than any fixed inverse power of $n$ since $L$ is polylogarithmic and $M(P)^m\le\sqrt p$. On the range $\Lambda_m\le1/2$, we again have $M(P)<3/2$ and the same argument applies with $w=n$. This proves the improved estimates uniformly for each stated width function. [Voutier, Corollary 2](https://arxiv.org/pdf/1211.3110#page=4)
