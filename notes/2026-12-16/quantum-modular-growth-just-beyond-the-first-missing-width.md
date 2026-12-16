# Quantum modular growth just beyond the first missing width

For the ordinary Graeffe scores set $a_m=(\ln G_m)/m$ and $h=\inf_P\ln M(P)$. Fix $u>0$. At each width $t$ use the threshold $\lambda_t=\min(u,a_1,\ldots,a_t)$ and the prescribed root of unity of order

~~~math
 N=N_t=\lfloor16(t+1)/15\rfloor,\qquad \zeta_N=e^{2\pi i/N}.
~~~

Set $E_m(q)=\prod_{j=1}^m(1-q^j)$ and take the finite sum

~~~math
 V_t=1+\sum_{\substack{1\le m<N_t\\a_m\ge\lambda_t}}E_m(\zeta_{N_t}).
~~~

The original threshold product determines every coefficient used by this transform. Indeed for $F(q)=\prod_{m\in S}(1-q^m)$, put $b_k=-[q^k]qF'(q)/F(q)$. The logarithmic derivative gives $b_k=\sum_{m\mid k}m\mathbf1_S(m)$, so Möbius inversion recovers $\mathbf1_S(m)=m^{-1}\sum_{d\mid m}\mu(m/d)b_d$. Thus the quantum modular transform retains exactly the decisions encoded in the Euler product. The raw integer series $\sum_{m\ge1}G_m q^m$ has a separate obstruction to being an integral-weight meromorphic modular form on a finite-index subgroup. [Obstruction for the raw scores](why-the-integer-score-series-has-no-meromorphic-modular-model.md)

Define $B_T=\max_{T\le t<2T}N_t^{-1}\ln(1+|V_t|)$ for positive integer $T$. Then the limit exists at every fixed threshold:

~~~math
 \lim_{T\to\infty} B_T=
 \begin{cases}
 0,&u\le h,\\
 A,&u>h,
 \end{cases}
 \qquad A=-\int_0^{1/16}\ln(2\sin(\pi y))\,dy
       \ \ge\ \frac{1+\ln(8/\pi)}{16}>0.                               \tag{1}
~~~

In the first case the full Kontsevich–Zagier quantum modular sum has magnitude $N_t^{3/2}+O(1)$. In the second, *every* sufficiently large interval $[T,2T)$ contains a width giving $\exp((A+o(1))N_t)$. The factor $16/15$ in the evaluation order is independent of the scores. Any upper bound on $\liminf B_T$ strictly below $A$, at one positive $u$, would therefore give the arithmetic conclusion $h\ge u$. Uniformly subexponential growth would suffice. Neither upper bound is known for any unrestricted positive threshold. [Score definition and quantum modular normalization](the-first-negative-fishburn-coefficient-of-the-graeffe-scores.md) · [Zagier's cusp asymptotic, Example 3, equation (25)](https://people.mpim-bonn.mpg.de/zagier/files/qmf/fulltext.pdf#page=10)

## The size of the first missing summand

Write $M=t+1$. The first $t$ widths all satisfy the selection inequality. Let $Z_{\rm full}$ be the unfiltered sum through $N-1$. At the specified root the ratios in the possible missing tail satisfy

~~~math
 \frac{|E_{m+1}(\zeta_N)|}{|E_m(\zeta_N)|}
     =2\sin(\pi(N-m-1)/N)\le 2\sin(\pi/16)<2/5
       \qquad (M\le m<N-1).
~~~

In particular the entire defect has modulus at most $5|E_M|/3$. If $a_M<\lambda_t$, its first term is present in the defect and the reverse triangle inequality gives modulus at least $|E_M|/3$. Both estimates allow any choices of subsequent widths. From $E_{N-1}(\zeta_N)=N$ one gets

~~~math
 |E_M(\zeta_N)|=\frac{N}{\prod_{j=1}^{N-M-1}2\sin(\pi j/N)},\qquad
                       \frac{\ln |E_M(\zeta_N)|}{N}\longrightarrow A.    \tag{2}
~~~

The upper summation endpoint divided by $N$ tends to $1/16$. Subtract $\ln(j/N)$ inside the logarithmic sum, use ordinary Riemann sums for the continuous difference, and use Stirling's formula for the subtracted logarithms. The bound on $A$ follows by $2\sin(\pi y)\le2\pi y$. The quantum modular asymptotic for $Z_{\rm full}$ now gives an upper limit $A$ over all widths, with the full exponential rate along every sequence on which $M$ is omitted.

There is also an exact, finite illustration of this scale change. If $M$ is the first missing width, the defect vanishes at every root of order at most $M$ and equals $M+1$ at every primitive root of order $M+1$. At $N=M+2$ its value at $\zeta_N$ is $N/(1-\zeta_N^{-1})+eN$ with $e=0$ or $1$ according as $M+1$ is retained or omitted. The imaginary part already has magnitude $(N/2)\cot(\pi/N)$. Thus one further step in the denominator gives quadratic size, above the full sum's order $N^{3/2}$.

## Why every dyadic interval detects a drop above the infimum

For a degree $d$ polynomial with log measure $H$, its score lies between $2^d e^{mH}$ and $4^d e^{mH}$. Hence $\inf_m a_m=h$ and $a_m>h$ for every finite $m$. For every $j\ge1$ and $k\ge2$, take a polynomial attaining $G_j$ and use

~~~math
 \|P^{[kj]}\|_1\le\|P^{[j]}\|_1^k,\qquad
              a_{kj}\le a_j-(1-1/k)d\ln2/j<a_j .                       \tag{3}
~~~

The norm inequality follows by multiplying $P^{[j]}(\omega z)$ over the $k$th roots of unity $\omega$. Up to sign this is $P^{[kj]}(z^k)$, and the coefficient norm is submultiplicative. Score minima exist since all candidate scores are positive integers.

For $u\le h$, full selection holds identically. If $u>h$, then for all sufficiently large $T$, the minimum through $T$ lies strictly below $u$. Suppose it is attained at $j\le T$. The multiple $kj$ with $k=\lfloor T/j\rfloor+1$ lies in $(T,2T]$. By (3) at least one index $M$ in that interval sets a new strict record. At $t=M-1$, one has $a_M<\lambda_t$, so (2) gives the required lower bound on $B_T$. Together with the upper bound this proves (1).

## An average over widths also suffices

Put $A(s)=-\int_0^s\ln(2\sin(\pi y))\,dy$. If $u>h$, then at least $T/64-O(1)$ of the widths $T\le t<2T$ satisfy

~~~math
        N_t^{-1}\ln(1+|V_t|)\ge A(1/32)-o(1).                         \tag{4}
~~~

In particular the dyadic mean of $N_t^{-1}\ln(1+|V_t|)$ has limit inferior at least $A(1/32)/64>0$. For $u\le h$ the same mean tends to zero. An arithmetic upper bound below this positive constant on a subsequence of dyadic means would be enough.

To see this, apply the strict-record argument at $U=\lfloor65T/64\rfloor$. It gives a record $M\in(U,2U]$ with $a_M<\min(u,a_1,\ldots,a_{M-1})$. For every integer $t\in[31M/32,M)$, this width $M$ is omitted at threshold $\lambda_t$. Also $N_t\ge31M/30-O(1)$, so $(N_t-M-1)/N_t\ge1/32$ for sufficiently large $T$. The first omitted summand after $t$ can occur anywhere up to $M$. All possible tail ratios are below $2/5$, so that summand has magnitude at least $|E_M(\zeta_{N_t})|$, and the actual defect has magnitude at least one third of it. The product complement in (2), retaining its first $\lfloor N_t/32\rfloor$ factors in the denominator and using that all remaining factors are less than one, proves (4).

The intersection of $[31M/32,M)$ with $[T,2T)$ has length at least $T/64-O(1)$. For $M\le2T$ the length is at least $\min(M-T,M/32)$. For $M>2T$ it is at least $2T-(31/32)(130/64)T>T/64$. This proves the count and the mean bound independently of where the next record occurs.
