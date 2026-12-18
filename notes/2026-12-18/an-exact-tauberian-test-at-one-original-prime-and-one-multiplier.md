# An exact Tauberian test at one original prime and one multiplier

Fix a prime $p$, put $n=\lceil\log_2 p\rceil$ and take one multiplier $x$ of order at least $n$. For independent fair bits $B_i$ put
~~~math
        Y_r=\sum_{i=0}^{r-1}B_i x^i,\qquad X_i=2B_i-1,\qquad
        s_r=\mathsf H(Y_r),\qquad s_0=0 .
~~~
Entropy uses natural logarithms. All lengths in this note use the same prime and the same multiplier.

For $k\ge1$ group the words of length $k+1$ with a given sum into a two-by-two table $A$ according to $(B_0,B_k)$. Write $L$ for its positive total. **Keep the table only when each row and each column contains at least $L/16$ words.** There is no condition on individual cells. Put
~~~math
             D_k=\frac{16}{2^{k+1}}\sum_{A\ {\rm kept}}
                                      \frac{(\det A)^2}{L^3}.
~~~
This is the mean squared conditional covariance of $X_0,X_k$ on the retained tables, with zero contribution from the others. The covariance in each table is $4\det A/L^2$, and the table has probability $L/2^{k+1}$.

**Theorem.** The following assertions are equivalent, with the stated inequalities required at every sufficiently large prime and every eligible multiplier.

1. For an absolute $\delta>0$, the first $n$ powers have at least $e^{\delta n}$ distinct ordinary subset sums.
2. For an absolute $c>0$, the Abel sum satisfies
~~~math
                  \sum_{k\ge1}(1-e^{-k/n})D_k\ge c .                     \tag{1}
~~~
3. For an absolute integer $K\ge2$, one interval suffices,
~~~math
                       \sum_{k=\lceil n/K\rceil}^{Kn}D_k\ge 1/K .        \tag{2}
~~~

In particular (2) is a finite inequality involving only integer word counts. The same equivalences hold if every table is kept. We prove the equivalences, an unconditional lower bound on a wider interval, and a [finite polynomial test using only lengths through $n$](#a-finite-polynomial-through-the-original-width). The fixed interval lower bound remains open.

## A comparison valid through any horizon

Take any $T\ge m\ge1$ and define
~~~math
 Q_T=\mathbb E[\mathbb E(X_0\mid Y_T)^2],\qquad
 F_m=mQ_T+\sum_{k=1}^{T-1}\min(k,m)D_k .
~~~
A fiber at width $T$ with $u$ words starting with zero and $v$ starting with one contributes $(u-v)^2/(2^T(u+v))$ to $Q_T$.

We will prove
~~~math
                       s_m/64\le F_m\le 2s_m .                           \tag{3}
~~~
It holds at every nonzero multiplier in a field. Write $i_r=s_r-s_{r-1}=\mathsf I(B_0;Y_r)$, using the translated, rescaled shorter word left after conditioning on $B_0$. Let $d_k$ denote the mutual information of the two bits in the random table at $Y_{k+1}$. Given the last bit, the sum determines $Y_k$, and the last bit is independent of the preceding word. Hence
~~~math
             \mathbb E d_k=i_k-i_{k+1},\qquad
             s_m=m i_T+\sum_{k=1}^{T-1}\min(k,m)\mathbb E d_k .          \tag{4}
~~~

## Stopping at an unbalanced table

For $0<a<1/2$ let $h(a)=-a\ln a-(1-a)\ln(1-a)$. We claim that for each $1\le j<T$,
~~~math
  \sum_{k=j}^{T-1}
    \mathbb E[d_k\mathbf1_{\{\text{some row proportion below }a\}}]
                       \le \frac{h(a)}{\ln2}\,i_j .                    \tag{5}
~~~
Reveal the bits backwards starting with the sum. At width $r$ the information available is $\mathcal F_r=\sigma(Y_r,B_r,\ldots,B_{T-1})$. Moving to width $r-1$ reveals $B_{r-1}$. Put
~~~math
      q_r=\Pr(B_0=1\mid\mathcal F_r)=\Pr(B_0=1\mid Y_r),
      \qquad U_r=\ln2-h(q_r).
~~~
Here $h(0)=h(1)=0$. Independence gives the second expression for $q_r$, and $\mathbb E U_r=i_r$. The conditional expected increment of $U$ from $r$ to $r-1$ is exactly $d_{r-1}$ by the entropy chain rule.

Stop at the first $r$ in decreasing order $T,\ldots,j+1$ where $\min(q_r,1-q_r)<a$. Let $E_r$ be the event of stopping there and $\pi=\sum_r\Pr(E_r)$. Each $E_r$ belongs to $\mathcal F_r$. Every term on the left of (5) is charged at or after the stop in this order. Since all $d_k$ are nonnegative, the left side is at most
~~~math
        B=\sum_{r=j+1}^T
             \mathbb E[\mathbf1_{E_r}(U_j-U_r)] .
~~~
Indeed on $E_r$ we can include every step from $r$ down to $j$, then telescope in expectation. At the stop $U_r\ge\ln2-h(a)$, while $0\le U_j\le\ln2$. Consequently
~~~math
          B\le\pi h(a),\qquad
          i_j\ge B+\pi(\ln2-h(a)).
~~~
Eliminating $\pi$ gives (5), also when there is no stop.

Reversing each word of length $k+1$ and rescaling its sum by $x^{-k}$ transposes the table and changes the multiplier to $x^{-1}$. All entropies $s_j$, hence $i_j$, agree at the two multipliers. This proves the same bound for columns. Summing (5) and its column version over $1\le j\le m$, using an empty sum at $j=T$, shows that the discarded part of (4) is at most
~~~math
                         \frac{2h(a)}{\ln2}s_m .                        \tag{6}
~~~

For the comparison on individual tables let $c$ be the conditional covariance and $u,v$ the conditional means of the two signs. Pinsker's inequality applied to the sign product gives $c^2\le2d_k$. On kept tables the chi-squared divergence against the product law gives
~~~math
             d_k\le\frac{c^2}{(1-u^2)(1-v^2)}
                       \le \frac{c^2}{(4a(1-a))^2}.
~~~
Also $i_T\le Q_T\le 2i_T$ by the same divergence bounds against the fair bit. Now apply (4) and (6) with $a=1/16$. The lower comparison factor is at least
~~~math
           (4a(1-a))^2\left(1-\frac{2h(a)}{\ln2}\right)>\frac1{64},
~~~
using $h(a)\le a\ln(1/a)+a$ and $\ln2>2/3$. This proves (3). Including every table preserves both inequalities.

## The mass and its location

Return to $\mathbb F_p$. By (4), $i_T$ decreases, so $Q_T\le 2 i_T\le 2\ln p/T$. Taking $T\to\infty$ in (3) gives
~~~math
        \frac{s_m}{64m}
          \le \sum_{k\ge1}\min(1,k/m)D_k
          \le \frac{2s_m}m .                                           \tag{7}
~~~
In fact the same proof using (5) from $j$ alone gives
~~~math
                   i_j/64\le\sum_{k\ge j}D_k\le2i_j .                   \tag{8}
~~~
Indeed $\sum_{k\ge j}\mathbb E d_k=i_j$ and the two discarded tails together cost at most $2h(a)i_j/\ln2$.

For fixed $p$ the laws of $Y_m$ converge to uniform. For each nontrivial additive character the modulus of each bit's Fourier factor is at most $\cos(\pi/p)<1$ because $x^i\ne0$. Thus $s_m\to\ln p$. Multiplying (7) by $m$ and taking the limit by monotone convergence gives
~~~math
 \frac{\ln2}{64}\le\sum_{k\ge1}D_k\le2\ln2,\qquad
 \frac{\ln p}{64}\le\sum_{k\ge1} kD_k\le2\ln p .                         \tag{9}
~~~
The first inequalities use $m=1$. Both the total mass and the scale of the first moment are therefore known. The question is whether a fixed positive amount of mass lies at indices comparable to $n$.

For $t\ge0$ the factor $1-e^{-t}$ is between $(1-e^{-1})\min(1,t)$ and $\min(1,t)$. Thus (1) is equivalent to a positive uniform lower bound on $s_n/n$. In (7) at $m=n$, the part with $k<\lceil n/K\rceil$ costs at most $2\ln2/K$ by (9). The part with $k>Kn$ costs at most $2\ln p/(Kn)\le2\ln2/K$. Consequently
~~~math
       \sum_{k=\lceil n/K\rceil}^{Kn}D_k
                 \ge \frac{s_n}{64n}-\frac{4\ln2}{K}.                  \tag{10}
~~~
If $s_n/n$ has a positive lower bound, (10) proves (2) for a sufficiently large fixed $K$. Conversely (2) gives $s_n/n\ge1/(2K^2)$ by the upper bound in (7).

## From entropy to the number of distinct sums

A uniform lower bound for $s_n/n$ gives the same lower bound for the natural logarithm of the support divided by $n$. Conversely let $b$ be the maximum size of a position set with all subset sums distinct. Conditioning on the other bits gives $s_n\ge b\ln2$. Choosing the first word in lexicographic order at each sum gives a family of size at most $\sum_{j=0}^b\binom nj$ by the Sauer bound. Indeed, on a shattered set two patterns of equal sum would let us replace the later pattern by the earlier one, contradicting the choice. Thus $s_n/n\to0$ along any sequence implies subexponential support there. This finishes the equivalence.

## A finite polynomial through the original width

Use (3) at horizon $T=n$. Put
~~~math
      J_m=\sum_{k=1}^m kD_k,\qquad w_m=\frac{J_m}{m F_m}\quad(1\le m\lt n),
      \qquad Z_{p,x}(z)=\sum_{m=1}^{n-1}w_m z^m .
~~~
All coefficients are rational and $0\le w_m\le1/m$. The denominator is positive by (3). At every $1\le M\le n$,
~~~math
          \left| Z_{p,x}(e^{-1/M})-\ln\frac{M\ln2}{s_M}\right|<7.        \tag{11}
~~~
At $M=n$ the ordinary value $Z_{p,x}(1)$ has error below six. Thus (2) is equivalent to boundedness of $\sup_{p,x} Z_{p,x}(z)$ as $z\uparrow1$. Positivity lets the suprema over $0<z<1$ and over inputs commute.

For the proof, extend $F_m$ to real $t\in[1,n]$ by the same minimum formula. On $m<t<m+1$ we have $F_t-t F'_t=J_m$, so
~~~math
            \ln\frac{M F_1}{F_M}
              =\int_1^M\frac{F_t-tF'_t}{tF_t}\,dt .
~~~
On each such interval $F_m\le F_t\le(t/m)F_m$. The integral on the interval lies between $w_m m/(m+1)$ and $w_m$. The total error in replacing the integral by $\sum_{m<M} w_m$ is at most $\sum_{m<M}1/(m(m+1))<1$.

This also gives the Tauberian step for the polynomial. Below $M$ the loss from inserting $e^{-m/M}$ is at most $\sum_{m<M}1/M<1$. From $M$ onward the added tail is at most
~~~math
                  \sum_{m\ge M}\frac{e^{-m/M}}{M}
                    =\frac{e^{-1}}{M(1-e^{-1/M})}<1 .
~~~
These errors have opposite signs. Thus the partial sum and the Abel value differ by less than one uniformly. By (3) and $s_1=\ln2$, the difference between the logarithm of the ratio in the integral and $\ln(M\ln2/s_M)$ is at most $\ln128$. Since $2+\ln128<7$, this proves (11). At $M=n$ no Abel comparison is needed for $Z_{p,x}(1)$, leaving error below $1+\ln128<6$.

## How often can a large value occur?

By the endpoint comparison, $Z_{p,x}(1)\ge t$ implies $s_n/n\le e^{6-t}\ln2$. The negative logarithm of the largest residue probability divided by $n$ is at most $s_n/n$. Taking $s=e^{6-t}\ln2$ in the [prime-field count (1)](counting-slow-ordinary-multipliers-with-a-power-saving-at-every-prime.md) proves, for $t\ge t_0$ and sufficiently large primes,
~~~math
    \#\{x:\mathop{\rm ord}_p(x)\ge n,\ Z_{p,x}(1)\ge t\}
          \le \exp\!\left(Cn\,t^{1/4}e^{-9t/4}\right).                   \tag{12}
~~~
The [lift (4) in that proof](counting-slow-ordinary-multipliers-with-a-power-saving-at-every-prime.md#transferring-the-largest-probability) and [Dobrowolski's bound](https://arxiv.org/pdf/1211.3110#page=2) give $s_n/n\gg(\ln\ln n/\ln n)^3$ for large $n$. Indeed either $s_n/n$ is bounded below by the fixed cutoff of that lift or we have a nontorsion unit of degree at most $n$ and log measure $O(s_n/n)$. The Dobrowolski comparison function decreases for sufficiently large degrees, and bounded degrees at bounded measure give only finitely many such units. In particular
~~~math
                    Z_{p,x}(1)\le 3\ln\ln n-3\ln\ln\ln n+O(1).
~~~
Also (10) gives (2) with $K=\lceil C'(\ln n/\ln\ln n)^3\rceil$ for a sufficiently large absolute $C'$. The remaining problem is to replace this growing $K$ by a constant. At every fixed $t$ the right side of (12) still grows with $n$. Thus that estimate does not exclude exceptional multipliers at any fixed threshold.
