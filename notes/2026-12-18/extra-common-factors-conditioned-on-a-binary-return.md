# Extra common factors conditioned on a binary return

Use the [Sylvester nullity experiment](the-nullity-of-a-binary-return-and-its-reversal.md). For two independent fair binary polynomials $U,V$ of length $m$ write $F=U-V$. For $F\ne0$ remove its initial monomial and normalize the leading sign to obtain $B$. Write $G=\gcd(B,B^\vee)$, monic over the integers, where $B^\vee=T^{\deg B}B(T^{-1})$. Success means $G$ has a nontorsion root. At width $n$ give length $m\le n$ weight $w_{n-m}=(3/4)^{n-m}/(n-m+1)^2$ and condition on success. Write $D_n=\deg G$ and $C_n$ for the total unnormalized success weight.

For any monic unit polynomial $Q$ write
~~~math
       Y_t(Q)=\#\{U\bmod Q:U\text{ binary of length }t\},
       \qquad q_m(Q)=\Pr(Q\mid F).
~~~
Congruences here are over the integers. In $q_m$ the zero difference is included. Write $\Pr_Q$ for probability conditional on $Q\mid F$, including the zero difference unless explicitly excluded.

## A bound uniform in the existing factor

Fix $0<\beta<\ln(3/2)$. In a successful sample put
~~~math
   T_\beta=\min\{t\ge1:\ Y_t(Q)\le e^{\beta t}
       \text{ for some monic reciprocal divisor } Q\mid G
          \text{ with a nontorsion root}\},
~~~
using infinity if necessary. Then for every $1\le t\le n$,
~~~math
 \boxed{\displaystyle
    \Pr\left(D_n\ge t,\ T_\beta\le t\right)\le C_\beta e^{-c_\beta t}.}     \tag{1}
~~~
In fact we bound the probability of $D_n\ge t$ and $T_\beta\le D_n$. Thus an upper quantile estimate on the first width with small support at **one** successful divisor controls the median of the full nullity. Neither the remaining factors nor their multiplicities have to be restricted.

For instance, if at $n=2^j$ the probability of $T_\beta\le Cn/j^5$ is at least $0.51$ for all sufficiently large $j$, the [median criterion (5)](the-nullity-of-a-binary-return-and-its-reversal.md#how-much-nullity-can-accumulate) gives a positive gap. We do not prove that quantile estimate.

### What the first block must specify

For any monic $G$ with unit constant coefficient, any monic divisor $Q$ of $G$ and $1\le k\le\deg G<m$,
~~~math
              q_m(G)\le 2^{-k}Y_k(Q)\,q_{m-k}(Q).                      \tag{2}
~~~
Indeed expose the first $k$ bits of $U$ and leave the corresponding prefix of $V$ hidden. For each of the $Y_k(Q)$ possible residues of that hidden prefix, the two independent tails must have a specified difference modulo $Q$, since $T^k$ is invertible there. Its probability is at most $q_{m-k}(Q)$ by Cauchy–Schwarz. Once the tails are exposed, divisibility by $G$ determines the entire hidden prefix uniquely if possible, as two distinct prefixes differ in degree below $\deg G$. It costs exactly $2^{-k}$ to guess a prescribed prefix. This proves (2).

For a given $G$ of degree $D\ge t$ in the event, fix one witness $Q$ and $l\le D$ to $Y_l(Q)\le e^{\beta l}$ before sampling any words. Set $k=l\lfloor D/l\rfloor$, so $D/2\le k\le D$ and $Y_k(Q)\le e^{\beta k}$ by concatenation. The weight inequality
~~~math
                w_{n-m}\le(k+1)^2(4/3)^k w_{n-(m-k)}
~~~
and (2) give
~~~math
 \sum_{D\lt m\le n}w_{n-m}q_m(G)
 \le (k+1)^2 e^{-(\ln(3/2)-\beta)k}
                     \left(C_n+\sum_{i=1}^n w_{n-i}2^{-i}\right).
~~~
Every nonzero multiple of the reciprocal $Q$ succeeds, which accounts for the $C_n$ term. The error is $O((3/4)^n)=o(C_n)$ by the [rate bound below $0.163$](the-exponential-rate-of-one-binary-return-and-its-reversal.md#squaring-after-a-weighted-sum-over-widths).

For $M(G)\le50$ there are $\exp(o(D))$ candidates in degree $D$ by the [bounded-measure count](../2026-12-11/counting-bounded-mahler-polynomials-by-sampling-the-exterior-factors.md), including all multiplicities. Sum over $D\ge t$. For $M(G)>50$ the [large-measure bound (3)](the-nullity-of-a-binary-return-and-its-reversal.md#counting-full-common-divisors-of-large-measure) gives total weight $O(e^{-0.21n})$ after convolution, exponentially small relative to $C_n$. This proves (1).

With a prescribed $Q$ at just one length, (2) and $q_m(Q)\ge q_{m-k}(Q)/Y_k(Q)$ similarly give
~~~math
             \Pr_Q(G_0\mid F)
                 \le 2^{-k}Y_k(Q)^2                                  \tag{3}
~~~
for any prescribed monic multiple $G_0$ of $Q$ of degree in $[k,m)$. The next argument also controls small excess degrees for a fixed factor.

### One arithmetic way to bound the first width

Take $\beta=0.39$. For any irreducible nontorsion reciprocal divisor $Q\mid G$ with $H=\ln M(Q)\le0.23$ and degree $d$, set
~~~math
        \rho(Q)=\frac{d\ln d-\ln|\mathrm{disc}(Q)|}{2d}+H .
~~~
Then $T_\beta\ll d(1+\rho(Q))$. In particular, at every sufficiently large width $n$,
~~~math
 \Pr\big(D_n\ge t,\ \exists Q\text{ as above with }
                       d(1+\rho(Q))\le c t\big)\ll e^{-c't}
                 \qquad (1\le t\le n) .
~~~
Thus a single irreducible divisor with small discriminant loss controls even the other factors and their multiplicities.

Indeed $\rho\ge0$ by Hadamard on the Vandermonde matrix. Use the [zonotope argument for carries](splitting-the-active-bits-in-an-overlap-of-two-binary-returns.md#a-carry-bound-retaining-the-discriminant) on the entire set of ordinary sums. For $l\ge d$, add one fundamental parallelepiped in the first $d$ powers around each distinct binary sum. These translates have disjoint interiors and lie in the sum of the $l$ binary segments and the $d$ fundamental segments. Each determinant in the volume formula has row norm at the root $z$ at most $\sqrt d\max(1,|z|)^{l-1}$. The fundamental volume in the same embedding coordinates is $|\mathrm{disc}(Q)|^{1/2}$, with the same change of real coordinates in numerator and denominator. Consequently
~~~math
           \ln Y_l(Q)\le (l-1)H+d(\rho(Q)-H)+\ln\binom{l+d}{d}.
~~~
Taking $l=\lceil C d(1+\rho(Q))\rceil$ with a sufficiently large absolute $C$ proves the assertion since $\ln\binom{l+d}d\le d\ln(\mathrm e(l+d)/d)$. Apply (1).

## The limiting common divisor at a fixed factor

Fix a monic irreducible reciprocal polynomial $Q$ of a nontorsion unit with $H=\ln M(Q)<0.20$. Let $J$ be the monic gcd of **all nonzero signed multiples** of $Q$, with signed coefficients in $`\{-1,0,1\}`$. Such multiples exist since the [collision rate bound (4)](the-exponential-rate-of-one-binary-return-and-its-reversal.md#estimates-at-one-divisor) gives
~~~math
                  q_m(Q)\ge e^{-mH}(2+4m)^{-\deg Q}>2^{-m}
~~~
for all sufficiently large $m$. We may remove any initial monomial. The family of trimmed multiples is stable under reversal up to sign, so $J$ is reciprocal up to sign and $Q\mid J\mid G$ whenever $F\ne0$ and $Q\mid F$.

At a single length $m$, condition on $Q\mid F$ and $F\ne0$. For positive constants depending on $Q$ we have
~~~math
 \boxed{\begin{aligned}
    \Pr(G\ne J)&\le C_Q m^{-1/2},
    \\ \Pr(\deg(G/J)\ge r)&\le C_Q e^{-c_Q r} \qquad(r\ge1),
    \\ \Pr(G/J\text{ has a nontorsion root})
         &\le C_Q\exp\left(-c_Q m
                     \left(\frac{\ln\ln m}{\ln m}\right)^3\right)
                                    \qquad(m\text{ sufficiently large}).
 \end{aligned}}                                                       \tag{4}
~~~
These conclusions do not assume $J=Q$. The constants here need not be uniform as $Q$ varies.

### Independent switches after conditioning

Choose finitely many trimmed signed multiples $B_1,\ldots,B_a$ with gcd $J$. Such a list exists by starting with one and reducing the gcd degree whenever possible. For the moment use just one $B_i=B_0$ of length $l$, realized as a difference $A-A'$ of distinct binary blocks. Split the word into $N=\lfloor m/l\rfloor$ full blocks of length $l$ and a remainder. Call a full block active when at least one of the two words has that block equal to $A$ or $A'$.

In this argument condition on $Q\mid F$, allowing $F=0$. For every prescribed set $I$ of block indices,
~~~math
     \Pr_Q(\text{no active block in }I)
                           \le(1-4^{1-l})^{|I|}.                       \tag{5}
~~~
Impose the exclusions one block at a time. The previous exclusions apply separately and identically to $U,V$, so before imposing the return the two restricted words are still independent with the same law and all their blocks independent. Removing the current block, let $q'$ be the collision probability of the remaining sum modulo $Q$. The unrestricted current block can only decrease it by convolution. But with probability $4^{1-l}$ both current blocks are in $`\{A,A'\}`$, in which case their difference vanishes modulo $Q$ and the return probability is $q'$. This gives the claimed conditional activity lower bound at each exclusion.

Consequently among any $b$ prescribed full blocks at least $c_l b$ are active except with conditional probability $\le e^{-c_l b}$, decreasing $c_l>0$ if needed. Indeed if $Z$ is their active count, expand $2^{-Z}$ as the product over those blocks of $(1+{\bf1}_{\rm inactive})/2$. By (5) its conditional expectation is at most $(1-4^{1-l}/2)^b$, and Markov's inequality suffices.

Reveal each block except for the fair choice between $A$ and $A'$ whenever the block belongs to that pair. The event $Q\mid F$ is determined by the revealed data. Thus the hidden choices remain independent fair bits even after conditioning. Retain one such choice per active block, revealing any others. Modulo any fixed polynomial $G_0$ with unit constant coefficient, the remaining random sum representing $F$ is a translate of the fair subset sum on
~~~math
                      T^{li} B_0 \bmod G_0
                          \quad(i\text{ active},\ 0\le i\lt N).          \tag{6}
~~~
A negative sign is absorbed by complementing the corresponding bit.

### Bounds for an individual candidate

Suppose $G_0$ is monic with unit constant coefficient, $J\mid G_0$, $G_0\ne J$, of degree $D<m$. Choose $B_0$ from the fixed list such that $G_0\nmid B_0$. Put $R=G_0/\gcd(G_0,B_0)$ of degree $r_0\ge1$. Linear relations in (6) over the rationals are precisely the relations of the steps $T^{li}$ modulo $R$. Let $h$ be the dimension of the cyclic span of these steps over all $i\ge0$. Then
~~~math
            h\ge r_0/l,\qquad r_0\ge D-\deg B_0 .
~~~
The first bound follows from independence of the steps with $li<r_0$. In fact **any** $h$ consecutive steps are independent by the first dependence relation and invertibility of multiplication by $T^l$.

We claim
~~~math
        \Pr_Q(G_0\mid F)\le
                        C_Q m^{-1/2} e^{-c_Q D}.                     \tag{7}
~~~
If $h>N/4$, use the first $\min(h,N)$ blocks. Except with probability $e^{-c_l N}$, at least $c_l N$ independent switches remain, giving a peak at most $2^{-c_lN}$. This proves (7) in that range since $l$ is fixed and $D<m$.

For $h\le N/4$, set $u=\lfloor h/2\rfloor$. Reserve the first $u$ blocks and project the cyclic span off their step span, equivalently take the quotient by their rational span. Among each group of $h$ consecutive later blocks at least $h-u$ steps survive, since the original $h$ are independent. Thus at least a fixed positive fraction of $N$ later steps survive before the active set is revealed. Except with probability $e^{-c_lN}$, at least $c_l N$ of these are active. Their projected sum has largest atom $O_l(N^{-1/2})$. Apply a real linear functional nonzero on every surviving step, complement bits to obtain positive steps and use Sperner's theorem on each level set. The first $u$ choices do not affect this projection. After all later bits are exposed the remaining active bits among those first $u$ sites are forced by independence. Thus if $Z$ of the reserved sites are active, the conditional peak for a fixed revealed pattern is at most $O_l(N^{-1/2})2^{-Z}$ on the good patterns. Average using the bound on $\mathbb E(2^{-Z})$ after (5). Since $u\ge (D-\deg B_0)/(2l)-1$, this proves (7).

If $G_0/J$ has a nontorsion root $\alpha$, choose $B_0$ attaining the minimum order at this root among the fixed list. Then $R(\alpha)=0$. Evaluate the steps modulo $R$ at $\alpha$, obtaining the powers of the nontorsion unit $\alpha^l$. Except with probability $e^{-c_l N}$ the active set has cardinality at least $c_l N$. By the [entropy estimate on any dense set of sites (3)](splitting-the-active-bits-in-an-overlap-of-two-binary-returns.md#dense-and-sparse-sets-of-active-sites), the negative log peak on these sites is at least a constant times the collision entropy at length $N$ for $\alpha^l$. The [one-factor lower bounds (4)–(5)](the-exponential-rate-of-one-binary-return-and-its-reversal.md#estimates-at-one-divisor) give collision entropy at least $cN(\ln\ln m/\ln m)^3$, since $\deg(\alpha^l)\le m$ and the finite-width rate is at least its infimum. This proves a second bound for the left side of (7), of the form
~~~math
                     C_Q\exp\left(-c_Q m
                             (\ln\ln m/\ln m)^3\right).               \tag{8}
~~~

### Summation

The conditional cost of $M(G)>50$ is $O_Q(e^{-c_Q m})$ by the large-measure bound already used and $H<0.20$. For the remaining possibilities there are $\exp(o(D))$ choices in degree $D$. Sum (7) over all such $G_0\ne J$ to get the first two assertions of (4). For the third sum the geometric mean of (7) and (8), retaining an exponential saving in $D$ to absorb the catalogue. Conditioning also on $F\ne0$ costs a factor $1+o(1)$ by the displayed lower bound on $q_m(Q)$. This proves (4).
