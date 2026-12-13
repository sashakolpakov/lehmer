# Integer relations and the angular cost of successive prime readings

Let $U,V$ be independent fair binary words of width $m$, viewed as polynomials of degree below $m$. Read each word at nonzero marks $y_i$ in prime fields $\mathbb F_{q_i}$, for $1\le i\le k$. The primes may repeat. Write $P_i$ for the probability of agreement at the first $i$ marks and $Q_i=\prod_{j=1}^i q_j$, with $P_0=Q_0=1$. All logarithms are natural.

For each $i$, take a nonempty finite family of nonzero integer polynomials $R$ of degree below $m$ vanishing at all earlier marks. Give them weights $\lambda_R>0$. The coefficients may have arbitrary size. Write $`\|t\|`$ for distance to the nearest integer and put

```math
 B_i=\max_{|z|=1}\sum_R\lambda_R|R(z)|^2,\qquad
 A_i(a)=\frac{\pi^2}{B_i}\sum_R\lambda_R
          \sum_{j=0}^{m-1-\deg R}
             \left\|\frac{aR(y_i)y_i^j}{q_i}\right\|^2
       \quad (a\in\mathbb F_{q_i}).
```

Each numerator inside the distance is a residue modulo $q_i$ and can use any integer representative. Define the mean over nonzero secondary characters by
$M_i=(q_i-1)^{-1}\sum_{a\ne0}\exp[-A_i(a)]$. Then

```math
 P_k\le \frac{1}{Q_k}
     +\sum_{i=1}^k \frac{Q_{i-1}(q_i-1)}{Q_k}\,M_i .                 \tag{1}
```

The coefficient of $M_i$ counts exactly the characters of the product group whose last nonzero coordinate is $i$, divided by $Q_k$. In particular, if every $M_i\le e^{-A}$, then $P_k\le Q_k^{-1}+(1-Q_k^{-1})e^{-A}$. Suppose equality of two words at a native mark $z$ implies equality at all the $y_i$, as happens for reductions of $z$. Its collision entropy $E_m(z)$ and set of distinct endpoints $S_m(z)$ satisfy

```math
          \log|S_m(z)|\ge E_m(z)\ge\min(\log Q_k,A)-\log2.             \tag{2}
```

Thus a linear lower bound follows if both the total logarithmic modulus and the measured exponents are linear in the word length. A construction providing such readings for every high-order candidate at its natural width remains open.

## Angular cost of one secondary character

Fix $i$ and a frequency $a$ in the $`i`$th field. For any choice of preceding frequencies $h_l\in\mathbb F_{q_l}$, take real representatives $v_t\in[-1/2,1/2]$ of the joint phases

```math
             \sum_{l\lt i}\frac{h_l y_l^t}{q_l}
                       +\frac{a y_i^t}{q_i}\pmod1,
             \qquad 0\le t\lt m .
```

Write $R(T)=\sum_u r_uT^u$. At every translate fitting in the word, $\sum_u r_uv_{j+u}$ is congruent modulo one to $aR(y_i)y_i^j/q_i$. This uses integrality of the coefficients and $R(y_l)=0$ for each $l\lt i$. Extend $v$ by zero outside the word. Parseval on the unit circle, applied to all translates on the integer line, gives

```math
 \sum_R\lambda_R\sum_{j=0}^{m-1-\deg R}
       \left\|\frac{aR(y_i)y_i^j}{q_i}\right\|^2
 \le \sum_R\lambda_R\sum_{j\in\mathbb Z}
       \left|\sum_u r_u v_{j+u}\right|^2
 \le B_i\sum_{t=0}^{m-1}v_t^2 .
```

The joint Fourier coefficient of the word difference is $\prod_{t=0}^{m-1}\cos^2(\pi v_t)$. On $[-1/2,1/2]$ one has $\cos^2(\pi v)\le e^{-\pi^2v^2}$, by integrating $\tan u\ge u$ on $[0,\pi/2)$. The joint coefficient therefore lies in $[0,e^{-A_i(a)}]$ for **every** choice of the preceding frequencies. Summing over the product dual gives (1). Cauchy–Schwarz applied to the native endpoint masses gives the first inequality in (2). The parity version of the angular argument uses the half-integer phases of a binary linear form. [Integer relations and binary parity readings](when-an-integer-relation-conflicts-with-the-boolean-kernel-of-one-slow-word.md)

Equivalently, averaging only over the preceding frequencies bounds the unnormalized conditional Fourier coefficient at $a$. If $D_i=U(y_i)-V(y_i)$, Fourier inversion and the triangle inequality give

```math
 \max_{v\in\mathbb F_{q_i}}
  \left|q_i\Pr(D_i=v\mid\text{agreement at earlier marks})-1\right|
  \le \frac{(q_i-1)M_i}{P_{i-1}} .                                   \tag{3}
```

Keeping the zero frequency exact yields $P_i\le P_{i-1}/q_i+(1-1/q_i)M_i$. Iteration gives the same weights as (1). Conditions on the individual $A_i(a)$ can be weakened to their exponential mean. For instance, if at most a fraction $\delta_i$ of the nonzero characters have $A_i(a)\lt t_i$, then $M_i\le\delta_i+(1-\delta_i)e^{-t_i}$. One may optimize the family and its weights separately at each frequency before averaging.

## Hamming weight modulo three after a binary sum agrees modulo a prime

Take $P$ large, $P\le p\le2P$ prime and $m=\lceil16\log P\rceil$. The first reading is the binary integer modulo $p$, at $x=2$. The second is the Hamming weight modulo three, at $y=1$ in $\mathbb F_3$. The polynomial $T-2$ vanishes at $x$, has squared maximum $9$ on the unit circle and evaluates to $-1$ at $y$. For either nonzero frequency modulo three, each of the $m-1$ translated phases has distance $1/3$ from an integer. The primary collision probability is at least $1/p$ by Cauchy–Schwarz. Hence (3) gives, for every such prime,

```math
 \max_{v\in\mathbb F_3}
 \left|3\Pr\bigl(U(1)-V(1)=v\bmod3\mid U(2)=V(2)\bmod p\bigr)-1\right|
 \le 2p\exp\!\left(-\frac{\pi^2(m-1)}{81}\right)
 \ll P^{1-16\pi^2/81}.
```

The exponent is less than $-0.949$. At all but a vanishing fraction of these primes, **every** nonzero signed primary return in the same window occupies more than $m/128$ sites. Indeed, writing $H(t)=-t\log t-(1-t)\log(1-t)$ and $t=1/128$, the number of nonzero signed candidate polynomials with at most $tm$ occupied sites is bounded by

```math
 \sum_{j=1}^{\lfloor tm\rfloor}\binom mj2^j
 \le \exp\bigl(m[H(t)+t\log2]+O(\log m)\bigr)
 \le P^{0.818}\quad\text{for sufficiently large }P.
```

Here $16[H(t)+t\log2]=0.817657622\ldots$. Every candidate has a nonzero value at $2$ by dominance of its highest occupied power, and its absolute value is below $2^m$. At most $m\log2/\log P=O(1)$ primes in the dyad can divide it. The total number of exceptional primes is $o(P/\log P)$. One can simultaneously require the order of two modulo $p$ to exceed $P^{1/3}$, since the logarithm of the product of $2^j-1$ over $1\le j\le P^{1/3}$ is $O(P^{2/3})$. There are $\asymp P/\log P$ primes in the dyad by the prime number theorem.

In this example the two-term integer relation proves a power saving even where every signed witness in the window uses a positive proportion of the positions. The chosen width is $16\log P+O(1)$. At $m=\lfloor\log_2p\rfloor$ the binary integer reading at $2$ is injective, so primary agreement there forces Hamming-weight difference zero. [The conditional comparison using signed witnesses](how-one-signed-relation-changes-the-joint-collision-rate.md)
