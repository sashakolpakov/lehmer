# An exact information benchmark for the Abel polynomial

Use the ordinary walk $`Z_j=\sum_{l=1}^j x^{I_l}`$ with independent uniform indices on $[0,n)$, for a multiplier of order at least $n$ in the field of an $n$-bit prime. Let $`V_j=\mathsf H(Z_j)`$ in bits and $`K=\min\{j\ge1:V_j\le j\}`$. The [Abel test](from-one-increment-of-the-unlabelled-walk-to-the-full-binary-count.md#a-single-abel-value-with-no-extra-term) asks for a fixed lower bound on

~~~math
       D=\sum_{j=1}^K (1-e^{-j/K})p_j,\qquad
       p_j=(V_j-V_{j-1})/V_K .
~~~

Here we give a benchmark for each coefficient separately and a quantitative inverse estimate from this single evaluation. The result measures the entropy lost when the full vector of multiplicities is replaced by its sum in the field.

## The coefficient bound

Write $`N_j`$ for the vector of multiplicities of the $n$ indices in the first $j$ draws. Put $`C_j=\mathsf H(N_j)`$ and $`C_0=V_0=0`$. Then

~~~math
 \begin{aligned}
       a_j&=C_j-C_{j-1}
           =\log_2(n/j)+\mathbb E\log_2(1+\mathrm{Bin}(j-1,1/n)),
       \\ a_j-V_Kp_j&=\mathsf I(I_1;N_j\mid Z_j)\ge0 .
 \end{aligned}                                                       \tag{1}
~~~

Indeed each increment is the information about the first index in the corresponding observation, since disclosing that index leaves a translate of the experiment with one fewer draw. Given the counts, the law of the first index is $`N_j/j`$. The count of its own index is one plus the indicated binomial variable. Finally the sum is a function of the counts. Both increment sequences are nonincreasing by data processing.

Interpolate $V,C$ linearly at noninteger arguments. Let $T$ be the first real time when $`C(T)=V_K`$, and define

~~~math
      F(t)=V(t)/V_K,\quad G(t)=\min(C(t)/V_K,1),
      \quad q_j=G(j)-G(j-1),\quad
      D_*=\sum_{j=1}^K(1-e^{-j/K})q_j .
~~~

Thus $q$ fills the earliest coefficients to their caps in (1), stopping at total mass one. The difference $G-F$ increases weakly up to $T$ and decreases weakly afterwards. In particular with $\delta=1-F(T)$ and $z=e^{-1/K}$ we have the finite identities

~~~math
 \boxed{\begin{aligned}
    \tfrac12\sum_{j=1}^K|p_j-q_j|
       &=\max_{j\in\{0,\ldots,K\}}(G(j)-F(j))\le\delta,
    \\ D-D_*&=(1-z)\sum_{j=0}^{K-1} z^j(G(j)-F(j))\ge0 .
 \end{aligned}}                                                      \tag{2}
~~~

The first uses the single change of sign in the differences. The second is summation by parts. The maximum differs from $\delta$ by at most $`a_1/V_K`$. Up to $T$ the summands $G(j)-F(j)$ are exactly $`\mathsf H(N_j\mid Z_j)/V_K`$. After $T$ they are the fractions of the entropy still to come.

## A finite inverse bound

If $T=K$ then $p=q$. Otherwise let $`b=T F'_+(T)`$, so $0\le b\le1-\delta$ by concavity. The tangent at $T$ bounds $F$ from above at all times. Consequently

~~~math
 \boxed{\displaystyle
 D-D_*\ge\min_{0\le v\le 1-\delta}
     (1-z)\sum_{j=0}^{K-1}z^j
       \big[G(j)-1+\delta-v(j/T-1)\big]_+ .}                        \tag{3}
~~~

Here $`[y]_+=\max(0,y)`$. This uses only $`n,K,V_K`$ and the missing fraction $\delta$. It is a finite piecewise linear minimization in one variable. In particular it applies at a single prime without assumptions on algebraic lifts.

## The cost of a missing fraction

Write $L=\ln(n/K)$ and suppose $K/n\to0$. Along any subsequence on which $\delta\to d$,

~~~math
 \boxed{\displaystyle
  \liminf LD\ \ge\ \ln2\,\left(\tfrac12+
    \begin{cases}
         2d^2 & 0\le d\le 1/2,
         \\ d/(2(1-d)) & 1/2\lt d\lt1,
         \\ +\infty & d=1 .
    \end{cases}\right)}                                             \tag{4}
~~~

For example, losing a quarter of the count entropy at $T$ increases the lower bound by a factor of $5/4$. A loss of half doubles it.

To prove this, the [all-prime lower bound for the crossing](from-one-increment-of-the-unlabelled-walk-to-the-full-binary-count.md#the-tauberian-direction) gives $K/L\to\infty$ and $\ln n=o(K)$. Also $`K-1<V_K\le K`$. Summing (1) gives

~~~math
       C_j\ln2=j\ln(n/j)+j+O(\ln(2j)+j^2/n)
                   \quad(1\le j\le K).
~~~

Here the binomial term in nats is at most $(j-1)/n$ per step. Thus $T\sim(\ln2)K/L$ and $G(uT)\to\min(u,1)$ for each fixed $u\ge0$. By summation by parts for $`D_*`$ and integration on $0\le u\le1$, we have $`LD_*\to(\ln2)/2`$.

Pass to a subsequence attaining the lower limit in (4) and with $b\to v$. Use the bound in (3) at the actual tangent slope $b$, before minimizing. On $0\le j\le RT$ for fixed $R$ the weights $z^j$ tend uniformly to one. With $u=j/T$, integrate the step functions there and let $R$ increase. We obtain

~~~math
  \liminf L(D-D_*)\ge\ln2\left(
        \int_0^1[d-(1-v)(1-u)]_+\,du
       +\int_1^\infty[d-v(u-1)]_+\,du\right).
~~~

For $d>0$ the second integral is infinite at $v=0$. Otherwise for $`0<v\le1-d`$ the sum is $d^2/(2v(1-v))$. This is minimized at $v=\min(1/2,1-d)$. The case $d=0$ uses (2). This proves (4).

### What equality determines

If $LD\to(\ln2)/2$ then $\delta\to0$. In particular the **whole coefficient law** has total variation distance $o(1)$ from the uniform law on the first $\lfloor T\rfloor$ indices. Indeed (2) gives this for comparison with $q$. For $q$ itself, $`Tq_{\lfloor uT\rfloor}\to1`$ by (1), uniformly on every closed subinterval of $`0<u<1`$. The total mass one handles the ends.

The conditional entropy of the counts given the sum is then $o(K)$, uniformly up to $\lfloor T\rfloor$. Also for each fixed $`0<\epsilon<1/2`$,

~~~math
     \max_{\epsilon T\le j\le(1-\epsilon)T}
           \mathsf I(I_1;N_j\mid Z_j)=o(L).
~~~

Indeed $F(uT)$ converges uniformly to $\min(u,1)$ on compact intervals by (2) and the bound on $\delta$. Secants to either side at a fixed distance bound its rescaled slopes by concavity, giving $`T p_j\to1`$ uniformly in this range. Apply (1). This explains the rigidity behind the [sampling law after restricting the available positions](the-transition-on-every-sparse-set-of-available-positions.md#a-sparse-sampling-law).

The open step is a lower bound on $D$ independent of $L$. Even a fixed positive missing fraction strictly below one in (4) would leave a bound of order $1/L$.
