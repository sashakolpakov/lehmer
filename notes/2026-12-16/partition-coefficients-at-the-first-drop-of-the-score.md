# Partition coefficients at the first drop of the score

The reciprocal Euler product of the score selects ordinary integer partitions. Its logarithmic derivative is the score Lambert series. The modular benchmark determines how accurately *every coefficient* of the selected product can be recovered from one real evaluation, uniformly over which part sizes were omitted. For the positive-gap question this gives a test on prescribed dyadic scales with critical proportion $1/e$.

## A coefficient and a real evaluation

Fix a prime $\ell$. Write $A=\{m\ge1:\ell\nmid m\}$ and $p_S(N)=[q^N]\prod_{m\in S}(1-q^m)^{-1}$ for any $S\subseteq A$. Thus $p_S(N)/p_A(N)$ is the probability that a uniform $\ell$-regular partition of $N$ uses only parts in $S$. Put $\delta=1-1/\ell$, $a=\pi\sqrt{\delta/6}$, and $t=a/\sqrt N$. Then, as $N\to\infty$,

```math
 \sup_{S\subseteq A}\left|
 \frac{p_S(N)}{p_A(N)}-\prod_{m\in A\setminus S}(1-e^{-tm})\right|\longrightarrow 0.       \tag{1}
```

The product on the right is the quotient of the two partition functions evaluated at $q=e^{-t}$. The error is absolute. The set of omitted parts may vary arbitrarily with $N$.

Indeed the full product equals $q^{-(\ell-1)/24}\eta(\ell z)/\eta(z)$ with $q=e^{2\pi iz}$. The fixed-level regular partition asymptotic gives $p_A(N)\sim C_\ell N^{-3/4}\exp(2a\sqrt N)$ for a positive constant $C_\ell$. For every $\ell$, eta inversion gives the full product at $q=e^{-z}$ asymptotic to $\ell^{-1/2}\exp(a^2/z)$ throughout every fixed sector $|\Im z|\le C\Re z$ as $z\to0$. Adjoining a part one makes the coefficients weakly increasing, so the coefficient form of Ingham's theorem applies. Consequently the ratio $p_A(N-v)/p_A(N)$ is $(1+o(1))e^{-tv}$ uniformly for $0\le v\le C\sqrt N\log N$ at any fixed $C$. Taylor's remainder in the exponential is $O_C((\log N)^2/\sqrt N)$. The ratio is also $O_\ell(e^{-tv})$ for all $v\ge0$, with negative indices counted as zero. For $v\le N/2$ use the concavity of the square root and the bounded prefactor. For $N/2<v\le N$ strict concavity supplies a further $\exp(-c_\ell\sqrt N)$ which absorbs the polynomial prefactor, including $v=N$. [Ingham's theorem with the sector condition, Theorem 1.1](https://arxiv.org/abs/1910.03036) · [The regular partition eta quotient and the fixed-level asymptotic](https://arxiv.org/html/2603.19691v1)

For a finite set $F$ of distinct eligible parts, the probability that every one occurs is exactly $p_A(N-\sum_{m\in F}m)/p_A(N)$, by deleting one copy of each. Write $D=A\setminus S$ and $\Lambda=\sum_{m\in D}e^{-tm}$. Parts above $U=3t^{-1}\log(1/t)$ can be discarded with $o(1)$ error both for the true law and for independent indicators with probabilities $e^{-tm}$, by the global ratio bound and a geometric series. For the remaining parts the elementary symmetric sum of order $j$ in the independent probabilities agrees with the corresponding sum of joint inclusion probabilities up to a relative $o_j(1)$ for each fixed $j$, since $jU=O_j(\sqrt N\log N)$.

On any sequence with bounded $\Lambda$, the Bonferroni inequalities for avoidance in both laws now agree up to $o(1)$. Indeed the order-$j$ independent sum is at most $\Lambda^j/j!$, so the two truncations of opposite parity can be made arbitrarily close. On a sequence with $\Lambda\to\infty$, the number of distinct omitted part sizes occurring up to $U$ has mean $(1+o(1))\Lambda$ and variance at most $o(\Lambda^2)+O(\Lambda)$ by the same one- and two-part estimates. Its avoidance probability tends to zero, as does the independent product. Applying these two cases to subsequences proves (1).

## The level-31 parity and the scale of a late drop

For the minimal polynomial $P$ of a nontorsion algebraic unit, let $P^{[m]}$ have the $m$th powers of the roots of $P$ with multiplicity and let $L$ be the sum of absolute coefficients. Set $G_m=\min_P 2^{\deg P}L(P^{[m]})$. The parity $c_m=(G_{64m^6}/1024)\bmod 2$ selects $S=\{m:c_m=1\}$. At the degree-ten benchmark $S=A$ at $\ell=31$. After a first drop the first missing eligible part $M$ satisfies $A\cap[1,M)\subseteq S\subseteq A\cap[1,bM)$ with $b=(17/6)^{1/6}$. The period 31 arises from the orders of the roots of the benchmark polynomial modulo two. Its Lambert series, including the constant $5/4$, is $(31E_2(31z)-E_2(z))/24$. [Arithmetic parity and transition interval](../2026-12-15/how-a-first-drop-changes-a-positive-fraction-of-the-modular-coefficients.md) · [Level from reduction modulo two](../2026-12-15/a-level-31-modular-unit-for-the-first-graeffe-drop.md)

For any fixed $b\ge1$ and any such prefix and cutoff, (1) takes the form

```math
 \frac{p_S(N)}{p_A(N)}=\exp\left(-\sum_{m\in A\setminus S}e^{-tm}\right)+o(1).          \tag{2}
```

If $\Lambda$ is bounded then the omitted tail starting at $\lceil bM\rceil$ gives $\Lambda\ge (\delta/t+O_\ell(1))e^{-tbM}$. Hence $e^{-tM}=o(1)$ and $\sum_{m\in D}e^{-2tm}\le e^{-tM}\Lambda=o(1)$. If $\Lambda\to\infty$, both expressions tend to zero. The full selector has exact ratio one.

For a sharp cutoff $S=A\cap[1,M)$ the intensity is $(\delta/t+O_\ell(1))e^{-tM}$. Thus if $tM-\log(\delta/t)\to s\in\mathbb R$, the ratio tends to $\exp(-e^{-s})$. The first $N$ at which the ratio is at most $1/2$ satisfies $tM=W(\delta M/\log 2)+o(1)$ as $M\to\infty$, where $W(v)e^{W(v)}=v$. The continuous comparison function is decreasing with $N$ and changes by $o(1)$ between consecutive integers at this scale. Formula (2) is uniform, so the first crossing is trapped between the two comparison crossings at $1/2\pm\epsilon$ for every fixed $\epsilon>0$. For the parity selector with its unspecified transition bits, inclusion between the two sharp cutoffs gives the rigorous interval for the first half-mass index $N_{1/2}$,

```math
 (1-o(1))\,a^2\left(\frac{M}{\log M}\right)^2
 \ \le N_{1/2}\le
 (b^2+o(1))\,a^2\left(\frac{M}{\log M}\right)^2.                         \tag{3}
```

This is a scale estimate conditional on a late first omission. The unrestricted largest-part Gumbel law has a classical weighted-partition counterpart. Formula (1) also allows holes inside the transition interval. [Mutafchiev on largest parts of weighted partitions](https://doi.org/10.1017/S0963548313000047)

## A dyadic coefficient test for a positive gap

For this application fix $\ell=2$, so $A$ consists of all positive odd integers, $\delta=1/2$ and $a=\pi/\sqrt{12}$. Write $H_P=\log M(P)$, $h=\inf_P H_P$, and take $T=2^j$. Fix $0<u\le\log 2$. Set

```math
 u_T=\min\left(u,\min_{m\in A,\ m\le T}\frac{\log G_m}{m}\right),\qquad
 S_T=\{m\in A:G_m\ge e^{m u_T}\},\qquad
 N_T=\operatorname{round}\left(\frac{a^2 T^2}{W(T/2)^2}\right).
```

Let $R_T=p_{S_T}(N_T)/p_A(N_T)$. The denominator and the scales $T,N_T$ are prescribed independently of all polynomials. The numerator involves only scores of widths at most $N_T$. Then

```math
 \liminf_{j\to\infty}R_{2^j}\ \ge e^{-1}\quad\text{for every }u,
 \qquad
 h>0\quad\Longleftrightarrow\quad
 \text{for some }u>0\text{ in the stated range},\quad
 \liminf_{j\to\infty}R_{2^j}>e^{-1}.                                    \tag{4}
```

If $h>0$, any $u\le h$ gives $R_T=1$ identically. In the gapless case the lower bound in (4) is attained along a subsequence, with the entire transition profile described below. Proving a strict inequality in (4) from the arithmetic of the scores is open.

Every odd part through $T$ is included by definition. At $N_T$, with $t=a/\sqrt{N_T}$, one has $tT-\log(\delta/t)=o(1)$. The sharp prefix therefore gives the lower bound. Also $G_m\ge e^{m h}$ for every $m$, which proves the positive-gap implication.

For the converse introduce only in the proof the lower envelope

```math
 v(T)=\min_P\left(H_P+\frac{(\deg P)\log 2}{T}\right),
```

and choose a minimizer of least degree $d(T)$. There are finite coefficient boxes at bounded degree and measure, so the minimum is attained. Testing a fixed polynomial gives $v(T)\downarrow h$ and $d(T)=O(T)$. For every minimizer at $2T$,

```math
 0\le v(T)-v(2T)\le \frac{d(2T)\log 2}{2T}.
```

If $h=0$, there are arbitrarily large dyadic $T$ with $d(T)\ge\sqrt T$. Otherwise summing this inequality over the dyadic tail gives $v(T)=O(T^{-1/2})$. Voutier's degree bound and $d(T)=O(T)$ give $v(T)\gg (\log T)^{-3}$, a contradiction. Small fixed degrees have a positive minimum by finiteness. [Voutier's degree bound](https://arxiv.org/abs/1211.3110)

Assume $h=0$ and take this subsequence. The cap $u$ is eventually inactive because $m^{-1}\log G_m\to h$ even along the odd indices. Indeed $2^d e^{mH_P}\le2^dL(P^{[m]})\le4^d e^{mH_P}$, and one may test any fixed $P$. For $m\le T$ the lower bound gives $m^{-1}\log G_m\ge v(T)$, hence $u_T\ge v(T)$. Every selected part is therefore also selected at the threshold $v(T)$. At $v(T)$ there are no survivors for $m>2T$, by the upper score bound applied to its minimizing polynomial.

To control the interval $(T,2T]$, fix that minimizer of degree $d\ge\sqrt T$ and put $E_m=\log L(P^{[m]})-mH_P\ge0$. The discriminant and gcd estimate for the mean excess gives

```math
 \frac{1}{T d}\sum_{T<m\le2T} E_m
 \ll\frac{\log(2d)}d+
 \sqrt{\frac{(2H_P+1+\log(4dT))\log(2d)\log(2T)}{d}}
 \ll\frac{(\log T)^{3/2}}{\sqrt d}.
```

Here the mean gcd on the interval is $O(\log(2T))$ by summing $\sum_{k\mid\gcd(m,n)}\varphi(k)$. The height $H_P$ is bounded by a fixed competitor. For a survivor with $m>T+T/(\log T)^2$, testing this polynomial gives $E_m\ge (m/T-1)d\log2\ge d\log2/(\log T)^2$. Markov's inequality bounds the number of such survivors by $O(T(\log T)^{7/2}/\sqrt d)$. Adding the shorter interval shows that $S_T$ has $o(T/\log T)$ members past $T$. This step uses the unrestricted arithmetic minimum. [Discriminant estimate, equation (5)](where-the-odd-index-score-selector-ends-in-a-moving-window.md#a-finite-gcd-bound-and-relative-accuracy-near-the-square-root-of-the-degree)

For any sequence of sizes $N$ with $t=a/\sqrt N$ and $tT-\log(\delta/t)\to s\in\mathbb R$, one has $t\sim (\log T)/T$. The total independent intensity removed from the sharp omitted tail by all extra survivors is $o(T/\log T)e^{-tT}=o(1)$. The remaining intensity consequently tends to $e^{-s}$. Applying (2) gives $p_{S_T}(N)/p_A(N)\to\exp(-e^{-s})$ along the selected dyadic subsequence. At the prescribed $N_T$ this is $e^{-1}$, proving (4).
