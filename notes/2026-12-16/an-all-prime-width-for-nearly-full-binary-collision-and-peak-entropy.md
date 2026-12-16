# An all-prime width for nearly full binary collision and peak entropy

Put $Q=\ln p$, $D=(\ln Q/\ln\ln Q)^3$, and assume $x\in\mathbb F_p^\times$ has order $r\ge\lceil\log_2p\rceil$. Let $\nu_m$ be the distribution of $\sum_{j<m}\epsilon_j x^j$ for independent fair bits. At every sufficiently large prime, uniformly over these multipliers, the following are upper bounds for the required widths:

$$
\begin{aligned}
\sum_z\nu_m(z)^2&=p^{-1+o(1)}
&&\text{by }m=(8e/(9\pi)+o(1))QD\ln D,\\
\max_z\nu_m(z)&=p^{-1+o(1)}
&&\text{by }m=(16e/(9\pi)+o(1))QD\ln D.
\end{aligned}
$$

In each case the exponent loss can be taken $O(1/\ln D)$. In particular every fixed collision or peak threshold $p^{-\delta}$ with $0<\delta<1$ is attained at all sufficiently large primes. The sharper width of order $QD$ for those thresholds remains open uniformly. For support size alone a smaller logarithmic loss was already known. [All-prime support bound](how-many-disjoint-binary-blocks-match-a-larger-digit-alphabet.md) · [The fixed Gaussian-scale question](the-degrees-and-theta-series-at-a-long-binary-reaching-width.md#a-fixed-gaussian-scale-on-the-stable-quotients)

## The finite estimate for a stable prefix

Let $L_j=\{z\in\mathbb Z^j:\sum_{i<j}z_ix^i=0\bmod p\}$. Suppose every nonzero sublattice of $e^w L_j^*$ has Euclidean covolume at least one in its span. Put $A_2(m)=\sum_z\nu_m(z)^2$ and $A_1(m)=\max_z\nu_m(z)$. For $h\in\{1,2\}$ and each positive integer $l$,

$$
p A_h(lj)\le\left(1-\exp\left[-\frac{h\pi l}{4e^{1+2w}}\right]\right)^{-j}.
\tag{1}
$$

Indeed write $F(\xi)=\prod_{i<j}|\cos(\pi\xi x^i/p)|$. Each successive block gives the same function at a scalar multiple of $\xi$. Fourier inversion with absolute values for $h=1$, or Parseval for $h=2$, followed by Hölder on the $l$ permuted copies yields $p A_h(lj)\le\sum_{\xi} F(\xi)^{hl}$. Write $v_\xi$ for the centered coordinatewise representative of $\xi(1,x,\ldots,x^{j-1})/p$ modulo $\mathbb Z^j$. These are distinct points of $L_j^*$. The bound $|\cos(\pi u)|\le e^{-\pi^2\|u\|_{\mathbb R/\mathbb Z}^2/2}$ follows by integrating $\tan z\ge z$ on $0\le z<\pi/2$. The sum is therefore bounded by the Gaussian mass at scale $\sqrt{2e^{2w}/(h\pi l)}$ of the weakly stable lattice $e^wL_j^*$. Corollary 4.4 of Letwin, Reis and Rothvoss bounds the scale-$s$ mass in rank $j$ by $(1-e^{-1/(2es^2)})^{-j}$, proving (1). [The spectral comparison and equation (4.6)](https://arxiv.org/pdf/2610.29238#page=19)

## A slope cutoff tending to zero

First assume $\varphi(r)>Q\ln Q$. Fix $A>4/9$, put $N=\lceil A QD\rceil$, and set $w=2/\ln Q$. Some $j\le N$ has $e^wL_j^*$ weakly stable.

For the proof, if all $j\le N$ fail, truncate the stable filtration of each $L_j$ at log-slope $w$ and let $q_j$ be the remaining codimension. Its positivity is exactly failure of the dual condition. Integrality gives nonnegative slopes, hence $q_j\le b=\lfloor Q/w\rfloor<N/2$. The two isometric maps padding a coefficient vector at opposite ends preserve its low space, so $q_j$ decreases weakly after $j>b$. At the last equal positive adjacent pair $j,j+1$, write $q_j=q_{j+1}=q$. Subsequent strict drops imply $j\ge N-q$. The low space at $j$ consists of the shifts of a primitive integer polynomial $P$ of degree at most $q$, marked at $x$. Its covolume is at least $M(P)^{j-q}$ and its high quotient has determinant greater than $e^{wq}$. This is the last-equal-pair argument at the indicated real cutoff. [Derivation and shift determinant](../../research/lehmer-mahler-measure/the-mahler-threshold-for-logarithmic-diameter-in-a-prime-cycle.md#the-determinant-at-the-last-equal-pair)

Thus $Q>(N-2q)\ln M(P)+wq$. Since $w>2Q/N$, this forces $\ln M(P)<Q/N$. Choose an irreducible factor $F$ marked at $x$. Its degree $d\le Q/w<\varphi(r)$ excludes a cyclotomic factor: at a prime $p$ a root of a reduced cyclotomic polynomial has order its original order with the $p$-part removed, so its totient is at most the degree. Its leading and constant coefficients have absolute value one for large $p$, since $M(F)\le M(P)< e^{Q/N}<2$ and the mark is nonzero. The Dobrowolski–Louboutin bound for nontorsion algebraic units gives $\ln M(F)\ge(9/4-o(1))/D$ uniformly here. Indeed $d\le Q\ln Q$ implies $(\ln d/\ln\ln d)^3\le (1+o(1))D$ for unbounded $d$; bounded $d$ has a fixed gap. This contradicts $A>4/9$. [Louboutin's asymptotic coefficient in Voutier's account](https://arxiv.org/pdf/1211.3110#page=2)

With the certified prefix, use (1) at

$$
l=\left\lceil\frac{4 e^{1+2w}}{h\pi}(\ln D+\ln\ln D)\right\rceil.
$$

It gives $\ln(pA_h(lj))=O(j/(D\ln D))=O_A(Q/\ln D)$. Convolution with any unused positions can only decrease either statistic. The corresponding leading width coefficient can approach $4eA/(h\pi)$, and $A$ can approach $4/9$ from above. A diagonal choice of $A\downarrow4/9$, bounded for example by one, leaves the probability error uniform.

## The remaining orders and the fixed-scale bound

If $Q<\varphi(r)\le Q\ln Q$, use the full period $j=r$. Its largest log-slope is at most $Q/\varphi(r)<1$, so $eL_r^*$ is weakly stable. Also $r=O(Q\ln Q\ln\ln Q)$ by the totient bound. At $l=C\ln(rQ)$ formula (1) with $w=1$ gives $pA_h(lr)\le 1+O(1/Q)$ for sufficiently large absolute $C$. This width is $o(QD)$. At $\varphi(r)\le Q$, the all-prime periodic mixing bound already gives the same conclusion for both statistics at $Q(\ln Q)^{2e^\gamma\ln2+o(1)}=o(QD)$. [Full-period determinant bound](a-divisor-cut-upper-bound-for-the-first-binary-width-at-every-prime.md#the-largest-quotient-determinant) · [Periodic mixing at small totient](pointwise-binary-mixing-at-small-totient-orders.md)

At fixed $l$ the logarithm of the upper bound in (1) is a positive constant times $j$ even when $w\to0$. For $j/Q$ as large as order $D$ this exceeds the allowed $(1-\delta)Q$. Dualizing the full normalized theta ratio additionally divides by the integer-lattice factor $\theta(1/s)^j$, where $\theta(1/s)=1+O(e^{-\pi s^2})$ at large $s$. The weakly stable Gaussian bound per dimension still has correction of order $e^{-s^2/(2e^{1+2w})}$ there. The sharp comparison with the integer theta function at a fixed scale would give the stronger order-$QD$ estimate. Formula (1) supplies the stated unconditional widths without that comparison.

## A word with exactly one third plus signs and one third minus signs

There is an all-prime pointwise consequence for the prescribed signed composition. At width

$$
m=(2\pi e/(9\ln3)+o(1))QD\ln D
$$

choose uniform disjoint $U,V\subset\{0,\ldots,m-1\}$ of size $\lfloor m/3\rfloor$. The largest probability of any value of $\sum_{i\in U}x^i-\sum_{i\in V}x^i$ is $p^{-1+o(1)}$, with exponent loss still $O(1/\ln D)$.

For independent uniform letters in $\{-1,0,1\}$ the characteristic function is $g(u)=(1+2\cos(2\pi u))/3$. It satisfies $|g(u)|\le\exp(-4\ln3\,\|u\|_{\mathbb R/\mathbb Z}^2)$. Indeed on $0\le u\le1/3$ one has $0\le g(u)=1-\tfrac43\sin^2(\pi u)\le e^{-16u^2/3}$. On $1/3\le u\le1/2$ its absolute value is at most $1/3$, and the inequality is an equality at $u=1/2$. At a stable prefix the same Hölder and Gaussian argument therefore replaces $h\pi/(4e^{1+2w})$ in (1) by $4\ln3/(2\pi e^{1+2w})$ for the pointwise peak. This gives the displayed width in the large-totient range. For the other orders the full-period Gaussian proof uses just a positive constant in this one-digit Fourier bound, so the widths there remain $o(QD)$. Finally, the specified composition has probability $\gg1/(m+1)$ under the independent letters by Stirling's bounds. Conditioning multiplies the pointwise bound by at most $O(m+1)=\exp(o(Q/\ln D))$. This controls the balanced signed word at the displayed longer width. Its pointwise estimate on the original $\lceil\log_2p\rceil$ positions remains open.
