# When an integer relation forces exponential growth of one binary word

Let $p$ be a prime, $x\in\mathbb F_p^\times$, and $F(u)=\sum_{j=0}^{n-1}u_jx^j$ for $`u\in\{0,1\}^n`$. Put $`K=|S_n(x)|=|\mathrm{im}\,F|`$. Form the binary linear space $C$ spanned by $u\oplus v$ for all pairs with $F(u)=F(v)$. An integer relation may use the same site more than once. Its reduction modulo two can then fall outside $C$.

Suppose $c(x)=0$ for an integer polynomial $c$ of degree $w<n$, and set $M_c=\max_{|z|=1}|c(z)|$. Let $B$ count the shifts $T^i\bar c$ outside $C$, for $0\le i<n-w$, identifying binary polynomials of degree below $n$ with their coefficient vectors. If $c\ne0$, then
```math
                  \log K\ \ge\ \frac{\pi^2 B}{8M_c^2}.                 \tag{1}
```
If the observed binary partition has a nonzero signed return of span $t$ and even one translate of $\bar c$ outside $C$, then
```math
                  \log K\ \ge\ \frac{\pi^2}{4M_c^2}
                         \left\lfloor\frac{n-w}{t}\right\rfloor.      \tag{2}
```
Here a signed return is a nonzero relation with coefficients in $`\{-1,0,1\}`$, and its span is the difference between its extreme occupied indices. There is no restriction on the order of $x$ or the relation between $p$ and $n$. In particular bounded $M_c,t$ and $n-w\ge\epsilon n$ turn one such translate into a positive exponential lower bound at the original input.

## A weighted bound for integer relations

Let $U,V$ be independent uniform binary words, $Q=\Pr(F(U)=F(V))$, and define
```math
          \eta_\ell=\mathbb E[(-1)^{\ell\cdot(U\oplus V)}
                                     \mid F(U)=F(V)].
```
For an integer matrix $A$ with $n$ columns whose rows are relations modulo $p$, give the rows weights $\lambda_h\ge0$. Let $`G=A^{\mathsf T}\mathop{\mathrm{diag}}(\lambda) A`$, and assume $G\ne0$. Write $`b(\ell)=\sum_{h:\,\bar A_h\cdot\ell=1}\lambda_h`$. For every binary $\ell$,
```math
         0\le Q\eta_\ell\le
          \exp\!\left(-\frac{\pi^2 b(\ell)}{4\|G\|_{\mathrm{op}}}\right).
                                                                    \tag{3}
```
In particular, averaging the *syndrome weight* $b(\ell)$ over $\ell\in C^\perp$ gives
```math
            \log K\ge -\log Q\ge\frac{\pi^2}{8\|G\|_{\mathrm{op}}}
                         \sum_{h:\,\bar A_h\notin C}\lambda_h .       \tag{4}
```

Indeed, orthogonality of characters and independence of the two words give
```math
 Q\eta_\ell=\frac1p\sum_{\xi\in\mathbb F_p}
       \prod_{j\lt n}\cos^2\!\left(\pi\Big(\frac{\xi x^j}{p}
                                             -\frac{\ell_j}{2}\Big)\right).
```
Take the fractions modulo one, and let $r_j\in[-1/2,1/2]$ represent their differences from $\ell_j/2$. Each coordinate $(Ar)_h$ lies in $\mathbb Z-(A\ell)_h/2$. Thus $`b(\ell)/4\le r^{\mathsf T}G r\le\|G\|_{\mathrm{op}}\sum_jr_j^2`$. On this interval $\cos^2(\pi r)\le e^{-\pi^2r^2}$, by integrating $\tan u\ge u$ on $[0,\pi/2)$. This proves (3). For $\ell\in C^\perp$, $\eta_\ell=1$. A row outside $C$ pairs to one with half of $C^\perp$, so some $\ell$ gives at least half the total weight of those rows. Finally $Q\ge1/K$ by Cauchy–Schwarz.

For (1), give unit weight to the rows formed by the shifts of $c$. Zero-extension of $r$ and Parseval on the circle bound the sum of squared correlations by $M_c^2\sum_jr_j^2$. More generally, if all fitting shifts of each polynomial $c_s$ receive weight $\lambda_s$, the operator norm in (4) is at most $\max_{|z|=1}\sum_s\lambda_s|c_s(z)|^2$. This permits a joint test on a family of relations.

To prove (2), choose $\ell\in C^\perp$ that detects the given translate and let $z_i=\ell\cdot(T^i\bar c)$ for $0\le i<n-w$. Translate the signed return so its polynomial $D$ has degree $t$ and constant coefficient $\pm1$. Every fitting shift of $\bar D$ is a collision mask. By commuting the two correlations, $\sum_{j=0}^t\bar D_j z_{i+j}=0$ for $0\le i<n-w-t$. Both end coefficients of $\bar D$ are one, so any $t$ consecutive zeroes propagate in both directions through the whole sequence. Some $z_i$ is one. Hence each disjoint block of length $t$ contains a one. Equation (3) now gives (2).

## Odd relations and seven-term tests

If all measured binary collisions have even Hamming distance, choose $\ell=(1,\ldots,1)$. Every integer relation $c$ with odd $c(1)$ gives $b(\ell)=n-w$ for its shifts. Therefore
```math
                 \log K\ge \frac{\pi^2(n-w)}{4M_c^2}.                \tag{5}
```
If $q<1/2$ is the observed probability of odd Hamming distance conditional on a collision, (5) holds with $\log(1-2q)$ added to the right. As a simple exact check, $x=2$ and $2^n\le p$ give $C=0$, and $c=T-2$ gives (5) with $M_c=3$.

There are genuine high-order inputs with small support that omit every signed Boyd seven-term relation in a growing range of slopes. Take the degree-twenty Salem unit $\alpha=1.25333065\ldots$ with minimal polynomial $P=T^{20}-T^{18}-T^{15}-T^5-T^2+1$. Since $P(1)=-2$, evaluation at one modulo two defines a homomorphism $\mathbb Z[\alpha]\to\mathbb F_2$. Every sum of an odd number of signed powers of $\alpha$ maps to one and is nonzero, including repetitions. [Degree-twenty polynomial and its dyadic root](../../solved-conjectures/research/lehmer-mahler-measure/prescribing-finitely-many-roots-in-characteristic-two.md)

Fix $0<\kappa<1/3$. On a positive-density set of primes there is a reduction $x$ of $\alpha$ with order greater than $(\log p)^2$, with $K\le p^{0.325768}$ at $n=\lfloor\log_2p\rfloor$, and with all signed Boyd packets absent for all $1\le a\le b\le p^\kappa$. Indeed the completely split primes in the normal closure have positive density. For each dyad $Y<p\le2Y$, omit primes dividing $N(\alpha^j-1)$ for $1\le j\le(\log(2Y))^2$ and the norms of the seven-term values for all the tested slopes and signs. These norms are nonzero. For a packet $f$ with exponents at most $2(a+b)$ the bound $|N(f(\alpha))|\le7^{20}\alpha^{2(a+b)}$ counts at most $O(Y^\kappa/\log Y+1)$ dyadic primes per packet. There are $O(Y^{2\kappa})$ packets and $O((\log Y)^4)$ possible exceptional order primes, giving a density-zero exclusion. Distinct native binary sums lie in the fixed Minkowski lattice of $\mathbb Z[\alpha]$, in a box of side $O(\alpha^n)$ at the exterior embedding, bounded width at the contracting embedding, and widths $O(n)$ at the remaining eighteen real coordinates. Cover by translates of unit boxes to get $K\ll_\alpha n^{18}\alpha^n$ also after reduction. Now $\log_2\alpha=0.32576707\ldots$. [Chebotarev density theorem](https://encyclopediaofmath.org/wiki/Chebotarev_density_theorem) · [The seven-term family and its growth bound when present](a-lower-bound-for-one-binary-support-satisfying-boyds-seven-term-relation.md)

The same native example omits every integer relation of odd augmentation. At its natural prime-field width every signed binary return, and every integer relation of any fixed bounded coefficient cost, lifts through all sufficiently large reducing primes. Indeed the absolute norm of a nonzero evaluation of cost $L$ is at most $L^{20}\alpha^{n-1}$, which is below $p$ even for $L=n$ when $p$ is large. Thus (5) identifies a sufficient way to handle absence of odd binary returns, and the positive-density example identifies the remaining obstruction. A general lower bound for inputs where every bounded integer test is compatible with the observed binary code remains open.

There is also an exact limitation for (1) and (4) at any fixed algebraic unit whose monic minimal polynomial $P$ is itself signed and has $M(P)<2$. For $n>\deg P$, every fitting shift of $P$ is a binary return. Those shifts span every multiple of $\bar P$ of degree below $n$ over $\mathbb F_2$. At the natural width, every integer relation of any fixed bounded cost $L$ lifts through all sufficiently large reducing primes, by the norm bound $L^{\deg P} M(P)^{n-1}<p$. Its characteristic-zero polynomial is divisible by the monic $P$ in $\mathbb Z[T]$. Thus every such row lies inside $C$ after reduction modulo two, and its contribution to the numerator in (4) vanishes. This includes the degree-ten Lehmer unit.
