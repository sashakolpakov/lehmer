# Which prime-power tests can hold for a smooth circle measure?

The integral Frobenius resultants in Section 20 of *Weighted subset sums of powers in a prime cyclic group* impose numerical inequalities on pairs of trace vectors. There are smooth, positive, asymptotically uniform probability densities obeying those inequalities for **every pair of powers up to a growing cutoff**, together with all the individual powered norm bounds. Their negative block correlations still exceed the proposed $3d$ limit. Their moments can even satisfy the prime-power trace congruences at all primes up to a constant times $\ln d$. This identifies a distinction between the full integral polynomial and the following numerical consequences of integrality.

Use a measure of mass $d$, with real cosine moments $m_n$. Set $r=e^{-1/d}$, $D_n=r^n/n$ and $v_a(n)=\sqrt{D_n}m_{an}$ for $n\ge1$. Project with $Q=I-P$ off the primitive cyclotomic order vectors through $H=\lfloor\exp((\ln d)^{1/3})\rfloor$, as in the manuscript. Put $K=\lfloor (\ln\ln d)/200\rfloor$. For any fixed $C\ge 2$ the construction below gives, uniformly for integers $1\le a<b\le K$,
```math
 d^{-1}\langle Qv_a,Qv_b\rangle=
 \begin{cases}
   -(C+o(1))a\ln(2p),& b=a p^j,\quad p\text{ prime},\quad j\ge1,
   \\ o(1),&\text{otherwise}.
 \end{cases}
```
The same statement holds without the projections, with exact zero in the second case. In particular all 21 primes between 101 and 199 eventually give a signed average below $-3d$, and $C$ can be made arbitrarily large. For every $k\ge1$ one also has $`\|v_k\|^2=o(d\ln d)`$ uniformly. Thus the comparison meets even the numerical norm ceiling at $\tau=0$ and the correlation upper bounds supplied by the congruence of the two power polynomials modulo $p^{v_p(a)+1}$ when $b/a$ is a power of $p$. Indeed $a\ge v_p(a)+1$. For actual integral power polynomials, each elementary symmetric coefficient at $up^i$ is a power sum at $p^i$ of the products of the corresponding $`u`$th powers of roots. The integral power-sum congruences give the indicated modulus by telescoping, and the coprime polynomials have resultant divisible by $p^{(v_p(a)+1)d}$. The cloud here is a continuous density. It supplies neither conjugates of an algebraic unit nor their nonzero integer resultants.

## Realizing the moments

Let $L$ be the least common multiple of $1,\ldots,K$. For every prime power $u=p^j\le K$, $j\ge1$, choose a different prime $h_u$ between $K$ and $4K$. The number of eligible indices is $\pi(K)+O(\sqrt K\ln K)$, so the prime number theorem supplies enough markers. Write $f_u=Lh_u$ and $p(u)=p$. With $W=(\ln d)/100$ put
```math
    B=L^2\prod_{p\le W,\ p\ {\rm prime}}p^2 .
```
Let $M_u$ be the nearest multiple of $B$ to $\sqrt{Cd f_u\ln(2p(u))}$. The prime number theorem gives $\ln L=(1+o(1))K$ and $\ln B=(1+o(1))(2K+2W)$, so the relative rounding errors tend uniformly to zero. Set $m_{f_u}=M_u$ and $m_{u f_u}=-M_u$, and set all other positive-frequency moments to zero. These frequencies are distinct since each carries its private prime $h_u>K$. The even density with respect to normalized Haar measure
```math
  d+2\sum_{\substack{u\le K\\u\ {\rm prime\ power}}}
       M_u(\cos(f_u\theta)-\cos(u f_u\theta))
```
realizes exactly these moments. Dividing by $d$ gives uniform convergence to one, since there are at most $K$ summands and $\max M_u\ll_C\sqrt{dLK\ln(2K)}$.

For each prime $p\le W$, every $j\ge1$ and every positive $v$ coprime to $p$, the integer moments satisfy
```math
         m_{p^jv}\equiv m_{p^{j-1}v}\pmod{p^j}.
```
Indeed the $p$-adic valuation of every occupied index is at most $2v_p(L)+1$, since $u\mid L$ and each marker is a prime. All the moments are multiples of $p^{2v_p(L)+2}$. When $j>2v_p(L)+2$ both entries are zero.

## All pairings and the projection

When $a,b\le K$, a product $m_{an}m_{bn}$ with $a<b$ can be nonzero only on the same private prime, since $a,b$ are too small to supply or remove any $h_u$. Its only possibility is $b=au$ for one of our prime powers $u$ and $n=f_u/a$, an integer since $a\mid L$. Hence the unprojected pairing equals $-M_u^2 r^{f_u/a} a/f_u$. All the indices used are $\le S=4K^2 L=(\ln d)^{1/200+o(1)}$, so the announced asymptotic is uniform. For any positive $k$, summing squares and using $D_n\le1$ gives
```math
         d^{-1}\|v_k\|^2\le 2d^{-1}\sum_u M_u^2
                    \ll_C LK^2\ln(2K).
```

For clarity, write $D$ for the diagonal matrix of the $D_n$. The Gram bound $`G\succeq c(\ln d)\mathop{\mathrm{diag}}(\varphi(m))`$ at this cutoff and the primitive-root Fourier coefficients $c_m(n)$ give
```math
 \mathop{\mathrm{tr}}(PD)\ll\frac1{\ln d}\sum_{m\le H}\frac1{\varphi(m)}
       \sum_{n\ge1}\frac{c_m(n)^2}{n^2}
 \ll\frac{(1+\ln H)^2}{\ln d}\ll(\ln d)^{-1/3}.
```
The inner sum is $\zeta(2)2^{\omega(m)}\varphi(m)/m$ by the Ramanujan divisor formula, and $2^{\omega(m)}$ is at most the divisor count. Let $E$ project onto the first $S$ frequencies. The trace of $EPE$ is at most $2S\mathop{\mathrm{tr}}(PD)$ since $D_n\ge1/(2S)$ there. Every $v_k$ is supported on these frequencies. Positivity bounds the operator norm of $EPE$ by its trace, giving
```math
    \sup_{k\ge1}d^{-1}\|Pv_k\|^2
       \ll_C (\ln d)^{-1/3} S LK^2\ln(2K)=o(1).
```
Cauchy–Schwarz now transfers the pairings through $Q$. The manuscript's exact cancellation on every small root grid also holds, by the definition of $Q$. The sum of the negative parts over frequency blocks is at least minus their signed sum, so the one-sided bound fails for these measures. [Gram bound and cyclotomic projection](how-much-prime-power-trace-energy-survives-the-cyclotomic-projection.md#removing-the-small-cyclotomic-orders) · [Random-cloud benchmark](which-prime-correlations-survive-projection-off-small-cyclotomic-orders.md) · [Degree cost in an auxiliary-polynomial certificate](the-degree-cost-of-an-auxiliary-polynomial-bound-on-the-circle.md)

## How many exact moments of a single irreducible unit can agree?

On the subsequence $d=2^t$, one can realize the entire initial segment of the prescribed integer moments as the **ordinary** power sums of the conjugates of a single reciprocal algebraic unit of degree $d$. Every positive power of that unit still has degree $d$. More precisely, set $`f_* =\min_u f_u`$ and $`N=\lfloor W\rfloor f_*=(\ln d)^{1+1/200+o(1)}`$. There exists such a unit $\alpha$ with
```math
          \sum_{i=1}^d \alpha_i^j=m_j\quad(1\le j\le N),
       \qquad \ln M(\alpha)\ll_C(\ln d)^2 .
```
In particular its absolute logarithmic height tends to zero. The construction gives no upper bound tending to zero for its **logarithmic measure**, which is $d$ times that height. The projected statistic uses folded roots and all frequencies; the equality above specifies raw traces only.

Write $P_W=\prod_{p\le W}p$. Eventually all the distinct marker primes are below $W$. Every occupied index $j=f_u$ or $uf_u$ divides $L^2P_W$. It follows that $m_j/j$ is an integer multiple of $P_W$. Consider the formal series
```math
           \exp\!\left(-\sum_{j\ge1}(m_j/j)X^j\right).
```
Its coefficient at each degree from 1 to $N$ is an integer multiple of $P_W$. Indeed at most $\lfloor W\rfloor$ factors from the exponential can enter, since the smallest nonzero index is $`f_*`$. For $1\le i\le W$, the number $P_W^i/i!$ is an integer multiple of $P_W$ because $v_p(i!)<i$ and every prime dividing $i!$ is at most $W$. Use these initial coefficients as the first $N$ coefficients after the leading one in a monic integer polynomial $g_c(T)$ of degree $d$, and reflect them to the low end to make $g_c$ reciprocal with constant coefficient one. At degrees $d/2-1,d/2+1$ set the coefficients equal to two. At degree $d/2$ take any integer $c$ divisible by four. Fill the remaining positions with zeros. These ranges are disjoint for large $d$. The formal logarithm, or Newton's identities, gives precisely the required first $N$ power sums.

All the intermediate coefficients are even and $g_c(1)\equiv2\bmod4$. Since $d$ is a power of two, $g_c(T+1)\equiv T^d\bmod2$. Eisenstein's criterion gives irreducibility. A cyclotomic polynomial has $`j`$th power sum of magnitude at most $\gcd(j,n)\le j$ at primitive order $n$, whereas $M_u>f_u$ for all large $d$. Thus these irreducibles have infinite-order roots.

To preserve degree under every power, write $T^{-d/2}g_c(T)=F(T)+c$. A ratio $\zeta\ne1$ of two conjugates can have finite order only if $[\mathbb Q(\zeta):\mathbb Q]\le d^2$, so its order is at most $2d^4$ by the elementary totient bound. The Laurent polynomial $F(T)-F(\zeta T)$ is nonzero because its coefficient at degree one is $2(1-\zeta)$. After clearing negative powers its degree is at most $d$. Each common zero of $F(T)+c$ and $F(\zeta T)+c$ therefore forbids only one value of $c$, and there are $O(d^9)$ forbidden values in total, by counting roots of unity of all the indicated orders. Choose a multiple of four of size $O(d^9)$ outside this set. The coefficient sum of $g_c$ is at most $\exp(O_C((\ln d)^2))$. Indeed the coefficients used from the exponential have total absolute value at most $\sum_{i\le W}(\sum_j|m_j/j|)^i/i!$, with $\sum_j|m_j/j|\le d^{1/2+o(1)}$. The circle maximum bounds the measure and proves the stated estimate.
