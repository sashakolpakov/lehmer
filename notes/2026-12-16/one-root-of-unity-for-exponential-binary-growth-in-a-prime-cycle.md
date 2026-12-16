# One root of unity for exponential binary growth in a prime cycle

In $\mathbb F_p$ fix $x$ of multiplicative order at least $n=\lceil\log_2p\rceil$. Let $Y_m$ count the distinct sums of subsets of $1,x,\ldots,x^{m-1}$. With $N=n+1$, $\zeta_N=e^{2\pi i/N}$ and $0<\lambda\le\ln2$, form the cyclotomic integer

~~~math
 Z_{p,x,\lambda}=1+\sum_{\substack{1\le m\le n\\ \ln Y_m\ge\lambda m}}
                      \prod_{r=1}^m(1-\zeta_N^r).                         \tag{1}
~~~

The modulus is taken in this specified complex embedding. At every sufficiently large prime the following implication holds with an absolute error constant:

~~~math
       |Z_{p,x,\lambda}|\ge1
          \quad\Longrightarrow\quad
       \ln Y_n\ge\lambda\big((n+1)/2-O(\ln n)\big).                      \tag{2}
~~~

Conversely, if $\ln Y_n\ge a n$ and $0<\lambda\le a/2$, then (1) is exactly the full Kontsevich–Zagier value, whose modulus is $N^{3/2}+O(1)$. Thus a uniform positive exponential rate on any prescribed family of eligible prime-field inputs is equivalent to finding one positive $\lambda$ for which (1) has modulus at least one throughout that family at all sufficiently large primes. The same statement holds on a specified set of primes of relative density one. This criterion uses only the original consecutive powers and a root of unity of prescribed order.

## A bound for every selection in the first half of the product

Write $E_m(q)=\prod_{r=1}^m(1-q^r)$, $h_N=\lfloor N/2\rfloor$ and $L_N=h_N-10\lceil\ln N\rceil$. Uniformly for every $S\subseteq[1,L_N]$ containing $1,2$, put $Z=1+\sum_{m\in S}E_m(\zeta_N)$. Then

~~~math
             |Z|^2=1-2(2\pi/N)^2+O(N^{-3})<1                           \tag{3}
~~~

for all sufficiently large $N$. The first two products determine the strict sign.

Indeed $|E_m|/|E_{m-1}|=2\sin(\pi m/N)$ for $m\le h_N$. Up to $\lfloor N/12\rfloor$ this is bounded by $2\sin(\pi/12)<1$, and $|E_3|=O(N^{-3})$. All terms from $3$ to $\lfloor N/12\rfloor$ therefore cost $O(N^{-3})$ in total. The product of all $N-1$ nonzero factors is $N$. Pairing conjugate factors shows $|E_{h_N}|=\sqrt N$ at odd $N$ and $\sqrt{2N}$ at even $N$. From $\lceil N/3\rceil$ to $h_N$ the ratios are at least $\sqrt3$. Summing backwards gives $O(\sqrt N\,(\sqrt3)^{-10\lceil\ln N\rceil})=O(N^{-4})$ through $L_N$ on this interval. Between $\lfloor N/12\rfloor$ and $\lceil N/3\rceil$ the products first decrease and then increase. Both endpoint products are exponentially small by the preceding estimates, so the whole intervening sum is exponentially small. These bounds allow arbitrary deletions. With $\theta=2\pi/N$, the remaining terms give

~~~math
 1+(1-e^{i\theta})+(1-e^{i\theta})(1-e^{2i\theta})
       =1-i\theta-3\theta^2/2+O(\theta^3).
~~~

Taking the squared modulus proves (3).

For (2), $Y_1=2$ and $Y_2=4$ since $x\ne0,1,-1$ for the stated orders at large $p$. Thus $1,2$ are retained. If $|Z_{p,x,\lambda}|\ge1$, some retained width exceeds $L_N$. By monotonicity $\ln Y_n\ge\lambda L_N$. For the converse, dividing a word into blocks of width at most $m$ gives $Y_n\le Y_m^{\lceil n/m\rceil}$. Hence $\ln Y_m\ge am/2$ for every $m\le n$ under the assumed full-width bound. All terms through $N-1$ occur. The full value has the claimed modulus by Zagier's expansion at $1/N$. [Zagier, Example 3, equation (25)](https://people.mpim-bonn.mpg.de/zagier/files/qmf/fulltext.pdf#page=10)

## A prescribed denominator for the first-drop scores

Let $a_m=\ln G_m/m$ for the ordinary Graeffe scores, with $h$ the infimum of the logarithmic measures. Fix $u>0$. From widths through $T$ set $\lambda_T=\min(u,a_1,\ldots,a_T)$, $S_T=\{m:a_m\ge\lambda_T\}$ and

~~~math
 N_T=4(T+1)+40\lceil\ln(4(T+1)+2)\rceil,\qquad
 V_T=1+\sum_{m\in S_T,\ m<N_T}E_m(\zeta_{N_T}).
~~~

Then $h>0$ if and only if for some $u>0$, $|V_T|\ge1$ for all sufficiently large $T$. If $u\le h$ is positive, every width is retained and $|V_T|=N_T^{3/2}+O(1)$. In the zero-gap case (3) holds for $V_T$ along an infinite subsequence for **every** fixed $u>0$.

Indeed $\inf_m a_m=h$ by the inequalities $2^d e^{mH}\le2^d\|P^{[m]}\|_1\le4^d e^{mH}$ for a polynomial of degree $d$ and log measure $H$. Each $a_m>0$. In the zero-gap case there are infinitely many new strict record minima $a_M<\min(u,a_1,\ldots,a_{M-1})$. Put $T=M-1$. A polynomial witnessing $a_M<\lambda_T$ obeys $M(\lambda_T-H)>d\ln2$. Its upper score bound then omits all widths $m\ge2M$. Since $L_{N_T}\ge2M$ for large $T$, the inclusion required by (3) follows. No record need be located to define $V_T$ at any width. [Definition of the scores and their Fishburn coefficients](the-first-negative-fishburn-coefficient-of-the-graeffe-scores.md)

The unresolved arithmetic inequality in the prime cycle is $|Z_{p,x,\lambda}|\ge1$ in the specified embedding for one uniform positive $\lambda$. The integer norm multiplies the values over all primitive embeddings. A lower bound for that product alone gives no lower bound at $e^{2\pi i/(n+1)}$.
