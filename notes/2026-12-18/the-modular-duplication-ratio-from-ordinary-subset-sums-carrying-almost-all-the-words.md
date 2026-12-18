# The modular duplication ratio from ordinary subset sums carrying almost all the words

For $0<\delta<1$ let $B_{n,\delta}(x)$ be the least number of distinct endpoints carrying probability at least $1-\delta$ for a uniform binary word on $1,x,\ldots,x^{n-1}$. This number can be read from the ordinary partition of the $2^n$ subsets by sorting its fiber sizes. Write $\mathsf H_n(x)$ for the Shannon entropy of the same endpoint, with natural logs. At a width $m$ let $G_m=\min_P 2^{\deg P}\lVert P^{[m]}\rVert_1$, raising roots with multiplicity and taking the minimum over minimal polynomials of nontorsion algebraic units.

**Finite-width theorem.** Suppose $G_m<e^{ms}$ with $0<s\le\ln2$. Take any minimizing polynomial $P$, of degree $d$, and a root $\alpha$. Let $x$ be its image under any homomorphism $\mathbb Z[\alpha]\to\mathbb F_p$. For $n\ge m$ one has
~~~math
\begin{aligned}
 \mathsf H_n(x)&< ns
   &&\text{if }\quad \frac nm\ge\frac12\log_2\!\left(\frac{2\pi e}{3}\,n\right),
 \\ \ln B_{n,\delta}(x)&< ns
   &&\text{if }\quad \frac nm\ge
    \frac12\log_2\!\left(2\pi e\,n\left(1+\sqrt{\frac{\ln(1/\delta)}{2d}}\right)^2\right).
\end{aligned}
\tag{1}
~~~
Both use the exact same threshold $s$ at the prime. The second estimate allows $\delta=n^{-A}$ at cost $\tfrac12\log_2\ln n+O_A(1)$ beyond $\tfrac12\log_2 n$, uniformly even at bounded degree. With $\delta=\exp(-n^\theta)$ for fixed $0<\theta<1$, $n/m\ge(1+\theta)(\log_2 n)/2+O(1)$ suffices. The earlier bound for the entire support through about $2n/\log_2 n$ uses a positive additive margin between the rates. [Full-support estimate](../2026-12-17/discriminants-and-the-length-of-a-score-prefix-certified-by-ordinary-subset-sums.md)

## Proof in the power basis

Let $C$ be the $d$ by $n$ matrix whose columns are the powers $1,\alpha,\ldots,\alpha^{n-1}$ in the first $d$ powers as basis. Write $H=\ln M(P)$, $`D=|\mathop{\mathrm{disc}} P|`$, and $V=CC^{\mathsf T}$. Since $d\ln2+mH\le\ln G_m<ms$, we have $d<m\le n$. The identity block gives $V\ge I_d$. Left multiplying $C$ by the Vandermonde matrix of the embeddings and bounding the Euclidean norm of each resulting row by $\sqrt n\max(1,|\sigma\alpha|)^{n-1}$ gives
~~~math
              \sqrt{\det V}\le n^{d/2} e^{(n-1)H}/\sqrt D.
~~~
This is Hadamard's inequality on the Gram matrix, and $D\ge1$.

Write $Z=Cb$ for the random native endpoint with independent uniform bits $b$. Its covariance is $V/4$. Independently add uniform noise on the centered unit cube. Its differential entropy equals the discrete entropy of $Z$ because the cube translates have disjoint interiors and volume one. The Gaussian entropy bound at covariance $V/4+I_d/12\le V/3$ gives
~~~math
        \mathsf H(Z)\le \tfrac d2\ln(2\pi e/3)+\tfrac12\ln\det V .
~~~
Together with $nH+nd(\ln2)/m<ns$ this proves the first inequality of (1). Reduction of the endpoints cannot increase their Shannon entropy.

For the covering estimate put $L=2V^{-1/2}(Z-\mathbb E Z)$, a linear image of independent uniform signs. For any real vector $t$,
$\mathbb E\exp(\langle t,L\rangle)\le e^{\lVert t\rVert^2/2}$ by multiplying $\cosh z\le e^{z^2/2}$ across the sites. Integrating against a standard Gaussian in $t$ after rescaling gives
$\mathbb E e^{u\lVert L\rVert^2/2}\le (1-u)^{-d/2}$ for $0<u<1$. If $v=\ln(1/\delta)$, optimizing Markov's inequality gives $\Pr(\lVert L\rVert>\sqrt d+\sqrt{2v})\le e^{-v}$. Indeed at squared radius $d(1+w)^2$ the optimized log bound is $-(d/2)((1+w)^2-1-2\ln(1+w))\le-dw^2/2$.

Center a unit cube on each integral endpoint in this ellipsoid. Under $2V^{-1/2}$ every centered unit cube has radius at most $\sqrt d$, since $V\ge I_d$. Hence their total volume is at most
~~~math
 \frac{\sqrt{\det V}}{2^d}\,
  \mathrm{vol}(\mathbb B^d)\,(2\sqrt d+\sqrt{2v})^d
 \le \sqrt{\det V}\,
       \left[\sqrt{2\pi e}\left(1+\sqrt{v/(2d)}\right)\right]^d .
~~~
The ball-volume bound follows by comparing its volume with the standard Gaussian integral on the ball of radius $\sqrt d$. The number of these endpoints is at most this last expression. They carry probability at least $1-\delta$ before and after reduction. Substitution of the determinant and score bounds proves (1).

## A lower bound at a threshold read from one prime interval

Fix $\gamma,A>0$ and $0<\eta<1/4$. For large $W$ put $K=\lceil(1+\gamma)W\ln W\rceil$ and take the least integer $n\ge K$ satisfying
~~~math
 \frac nK\ge\tfrac12\log_2\!\left(
            2\pi e\, n(1+\sqrt{A\ln(n)/2})^2\right),\qquad X=2^{n-1}.
~~~
This gives $n\sim(1+\gamma)W(\ln W)^2/(2\ln2)$ by monotonic growth of $n/\ln n$. For every prime $X<p<2X$ put
~~~math
 b(p)=\min_{\mathop{\mathrm{ord}}_p(x)>p^{1/2-\eta}}
                         \frac{\ln B_{n,n^{-A}}(x)}n .
~~~
The minimum is nonempty since a prime field has a generator. Let $t$ be the smaller of $s_0$ and the $`\lfloor X^{1-\eta}\rfloor`$th smallest of the values $b(p)$, counting distinct primes including ties. Here $s_0>0$ is a sufficiently small constant depending on $\eta$.

Retain the odd $m$ with $G_m\ge e^{tm}$ in $S$. Use
~~~math
 U(q)=q^{-1}\prod_{m\in S}(1-q^m)^{24},\qquad
 R_t(q)=\frac{(U(q)+16)^3U(q^2)^2}{U(q)(U(q^2)+256)^3} .
~~~
Then, unconditionally for every sufficiently large $W$,
~~~math
           S\supseteq\{m\le K:m\text{ odd}\},\qquad
           |\ln R_t(e^{-1/W})|\ll_\gamma W^{-\gamma}.
           \tag{2}
~~~
In particular $R_t$ is at least $\exp(-C_\gamma W^{-\gamma})$ at this height. This estimate tests the unmodified prime threshold, including when $t$ varies or an order statistic has ties.

If $t=0$ the full odd product gives (2). Otherwise a first omission $m\le K$ at this threshold would give $d\le tm/\ln2$ and $H<t\le s_0$. Write $A_0=(d+1)\ln(2n)$. The displayed scales imply $A_0/n\le C s_0+o(1)$ with an absolute $C$. The effective prime ideal theorem and order sieve in the generating field give at least $X\exp(-C_1A_0)$ distinct rational primes in the dyad having a reduction of order greater than $\sqrt p\exp(-C_1A_0)$, provided $n\ge C_2 A_0$. The constants are absolute for $H\le1$. This follows by applying the relative-error prime ideal theorem including a possible exceptional zero, removing ideals of residue degree above one, then counting small orders by the norm of $\prod_{j\le T}(\alpha^j-1)$ with $T=\lfloor\sqrt{2X}\exp(-C_3 A_0)\rfloor$. [Uniform prime and order estimates](the-height-at-which-modular-duplication-detects-an-ordinary-score-omission.md#a-lower-bound-from-one-prime-interval-at-the-natural-binary-width) · [Thorner and Zaman, Theorem 1.1](https://arxiv.org/pdf/1803.02823#page=2)

Choose $s_0$ sufficiently small in terms of $\eta$ for both exponents to beat the prescribed bounds strictly. Formula (1) then gives $b(p)<t$ at more than $X^{1-\eta}$ primes, contradicting the rank of $t$. All missing factors are therefore past $K$. Their total log weight relative to the full modular product at $q=e^{-1/W}$ is $O((1+W)e^{-K/W})=O(W^{-\gamma})$, and the weight at $q^2$ is smaller. The two rational functions of $U$ in the duplication formula have log derivatives bounded in magnitude by two on the positive axis. The full modular ratio equals one, proving (2). The Shannon version uses the first condition in (1) in defining $n$ and the ordinary Shannon entropy in place of $\ln B$ in $b(p)$.

The estimate establishes a cusp bound at this finite-group threshold for every height. A positive lower bound on these thresholds along an unbounded set of heights would give a positive uniform gap, since any fixed unit of smaller measure omits all sufficiently large indices. Such a lower bound remains open.

## The sharp lower-order term in the prime threshold

Put $F(u)=(\ln u/\ln\ln u)^3$ for large $u$ and let $\mathcal D$ be the lower limit of $F(d)\ln M(P)$ over nontorsion unit polynomials of degree $d\to\infty$. This is an extended real number. The prime order statistic in (2) satisfies
~~~math
                      \liminf_{W\to\infty} F(W)t(W)=\mathcal D\ge9/4 .
                      \tag{3}
~~~
In particular for **every fixed positive $c<9/4$**, the prefix and cusp lower bound in (2) hold at every sufficiently large $W$ and every $0<s\le c(\ln\ln W/\ln W)^3$. The coefficient in (3) is the optimal one for this finite-group threshold. A larger threshold can still give a lower bound for the cusp. [Louboutin's bound as stated by Smyth, section 4.2](https://www.maths.ed.ac.uk/~chris/papers/Smyth240707.pdf#page=5)

For the lower bound it suffices to consider any sequence of tested marks where $F(n)\ln B_{n,n^{-A}}(x)/n$ stays bounded. The collision probability $C_n(x)$ of two independent fair words obeys $C_n(x)\ge(1-n^{-A})^2/B_{n,n^{-A}}(x)$ by Cauchy–Schwarz. Thus $g=-\ln C_n(x)/n=O(1/F(n))$. Set $l=\lfloor n/(8\ln n)\rfloor$. Since adding independent bits cannot increase the collision probability, $-\ln C_l(x)\le ng=o(l)$. There is a collision of distinct words at width $l$ since otherwise $-\ln C_l(x)=l\ln2$.

Choose an irreducible monic factor $P$ of such a signed difference that vanishes at $x$ after reduction. The trimmed word is monic up to sign with constant coefficient $\pm1$. Its Mahler measure is at most $\sqrt l$ by Jensen and Parseval. Thus $P$ is a unit polynomial, $d<l$ and $H=\ln M(P)\le(\ln l)/2$. A cyclotomic factor of degree $d$ would have conductor at most $2d^2$, precluded by the order of $x$ for all sufficiently large $p$. Indeed $k\le2\varphi(k)^2$ by the prime-power formula. For any two width-$`l`$ words colliding at $x$ with difference polynomial $E$, a nonzero norm of $E(\alpha)$ would be divisible by $p$ and its log modulus at most $d\ln l+(l-1)H<\ln p$. Thus the complete width-$`l`$ partitions agree.

The native maximum-atom bound at a unit of log measure $H$ gives $-\ln C_l(\alpha)\ge l I(H)$, where $I$ is increasing, positive on $(0,\infty)$ and $I(H)/H\to1$ as $H\downarrow0$. Therefore $I(H)\le ng/l=o(1)$ and $H=o(1)$. Now every nonzero width-$`n`$ difference norm has log modulus at most $d\ln n+(n-1)H\le n/8+o(n)<\ln p$. The entire width-$`n`$ partition agrees too, and $g\ge I(H)=(1-o(1))H$. Here $d\to\infty$ by finiteness in bounded degree and measure. Since $F$ is eventually increasing, $F(n)\ge F(d)$ and the collision lower bound for $B$ proves the required lower limit at every such mark. The cap $s_0$ is asymptotically above every constant multiple of $1/F(n)$ and $F(n)\sim F(W)$. [Native maximum-atom bound](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

For the reverse inequality assume $\mathcal D<\infty$ and take $P$ of increasing degree $d$ with $F(d)H\to\mathcal D$. Choose $W=d(\ln d)^4$, so that $n\asymp d(\ln d)^6$, $F(W)\sim F(d)$ and $F(W)d\ln(2n)/n=o(1)$. The prime ideal and order estimate used above supplies $X^{1-o(1)}$ distinct dyadic primes admitting a root of order at least $p^{1/2-o(1)}$. At each of these roots even the entire support has size at most $\exp(nH+d\ln(2n))$ by the integral zonotope estimate. Hence the rank defining $t$ is reached by that rate and $\liminf F(W)t(W)\le\mathcal D$. This proves (3). For the Shannon version the same lower proof uses Shannon entropy at least collision entropy, while the same full-support upper bound applies.
