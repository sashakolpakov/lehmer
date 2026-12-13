# One ordinary multiplier per width with half the bits in each block

Write $K_m(x)$ for the number of subset sums of $1,x,\ldots,x^{m-1}$. For nontorsion algebraic units put $b_m=\min_\alpha K_m(\alpha)$ and let $`h_*=\inf_\alpha\lim_{m\to\infty}m^{-1}\ln K_m(\alpha)`$. Then $`m^{-1}\ln b_m\to h_*`$. Indeed at each unit the block decomposition makes its normalized limit its infimum, and testing each fixed unit bounds the limit superior for the minima. The question is whether $`h_*>0`$. [Finite minima and the growth exponent](../../solved-conjectures/research/lehmer-mahler-measure/the-smallest-geometric-subset-sum-in-a-prime-cycle.md) · [Published growth comparison, Theorem 1](https://arxiv.org/pdf/1810.13363#page=1)

Fix any integer block length $1\le L(n)\le n$ tending to infinity, as slowly as desired. For every sufficiently large integer $n$ there is a deterministic choice of one prime $2^n<p_n<2^{n+1}$ and one multiplier $x_n$ of order greater than $\sqrt{p_n}/\ln n$. The choice uses only modular tests and subset sums on at most $\ln n$ positions. Partition the $n$ positions into successive blocks of length $L(n)$ and a possible shorter last block. Let $B_n$ be the set of endpoints using exactly $\lfloor m/2\rfloor$ bits in every block of length $m$. Then
```math
        \lim_{n\to\infty}\frac{\ln |B_n|}{n}
        =\lim_{n\to\infty}\frac{\ln K_n(x_n)}{n}=h_* .
```
In particular, a fixed $c>0$ and infinitely many widths with $|B_n|\ge e^{cn}$ suffice for Lehmer's conjecture. One can fix $L(n)=\lceil\ln\ln(n+3)\rceil$ from the outset. No asymptotic lower bound with a positive constant $c$ is known from this argument.

## Choosing the prime and the short prefix

Set $u_n=\lfloor\min(\ln n,\sqrt{L(n)})\rfloor$. For $1\le w\le u_n$, test the monic polynomials of degree less than $w$ with coefficients in $`\{-1,0,1\}`$ and nonzero constant coefficient. A dyadic prime passes if all these polynomials split over its prime field, allowing repeated roots, and every root of order $q$ satisfies at least one of
```math
                  \varphi(q)\lt w,\qquad q>\sqrt p/\ln n .
```
Take the largest $w=w_n$ with at least one passing prime and choose the least such prime. Choose the least positive representative $x_n$ minimizing $K_w(x)$ over the residues of order greater than $\sqrt{p_n}/\ln n$. There is always such a residue for large $n$, since the multiplicative group is cyclic. At $w=1$ there are no roots to test.

Each fixed $w$ passes at a positive proportion of primes in every sufficiently large dyadic interval. The simultaneous splitting field is fixed, so the Chebotarev theorem for its identity class gives an asymptotic proportion equal to the reciprocal of its degree. For torsion roots the order is unchanged outside finitely many primes and its totient is less than $w$. For each nontorsion root $\alpha$, a prime giving order at most $Q=2^{(n+1)/2}/\ln n$ divides one of the nonzero norms of $\alpha^j-1$ with $1\le j\le Q$. Their product has logarithm $O_\alpha(Q^2)$ since each norm has logarithm at most $d\ln 2+j\ln M(\alpha)$, where $d$ is its degree. This excludes $O_w(2^n/(n(\ln n)^2))$ primes, a vanishing fraction of the dyad. Hence $w_n\to\infty$. The growing fields need no uniform prime-distribution estimate. [Chebotarev theorem, including the dyadic error term for a fixed field](https://aareyanmanzoor.github.io/assets/articles/lagarias-odlyzko-dyslexic.pdf#page=5)

## What a short minimizer guarantees at full width

For every passing prime and large $n$, the minimum on the short prefix is exactly $b_w$. To see the lower bound, take any eligible $x$ with a collision and choose a signed word difference that vanishes there. Strip its initial power and normalize the sign. Some monic irreducible factor over the integers reduces to zero at $x$, giving a unit $\alpha$ reducing to $x$. Its degree is less than $w$ and $M(\alpha)\le\sqrt w$ by Jensen and Parseval on the signed host. It is nontorsion since a cyclotomic factor of degree below $w$ has order at most $2w^2$, using $\varphi(q)^2\ge q/2$, and $p>\sqrt p/\ln n>2w^2$ uniformly for large $n$. Any nonzero difference at $\alpha$ of two width-$`w`$ words has absolute norm at most $w^w(\sqrt w)^w<p$ uniformly. Thus every equality of these words at $x$ is an equality at $\alpha$. The collision-free case gives $2^w\ge b_w$.

For the reverse inequality the case $b_w=2^w$ follows from the lower bound. Otherwise a unit attaining $b_w$ has a collision and hence its minimal polynomial divides a signed host on these positions. Complete splitting gives a reduction $x$ in the prime field. If this had $\varphi(q)<w$, then $q\le2w^2$, and $p$ would divide a nonzero norm bounded by $2^w(\sqrt w)^{2w^2}<p$, uniformly for $w\le\ln n$. The order test therefore gives $q>\sqrt p/\ln n$. Reduction and the short norm bound give equality.

For all sufficiently large $w$, $b_w<2^{w/4}$. Indeed the classical degree-ten Salem unit of measure $1.176281\ldots<2^{1/4}$ gives an upper bound strictly below $2^{1/4}$ on the limiting base of growth. [Lehmer's polynomial and its support rate](../../solved-conjectures/research/lehmer-mahler-measure/counting-multipliers-in-one-interval-of-binary-subset-sum-sizes.md#interpolating-between-native-support-sizes)

Choose a native unit $\alpha_n$ lifting the short minimizer as above. The published binary growth comparison gives $0.44\min(\ln 2,\ln M(\alpha_n))\le \ln b_w/w\le(\ln 2)/4$. Hence $\ln M(\alpha_n)\le(25/44)\ln 2$. At full width a nonzero native difference has absolute norm at most $n^w 2^{25n/44}<p_n$. Every equality of **labeled** full words is therefore identical at $x_n$ and $\alpha_n$. In particular the same holds on any collection of constrained words. The block decomposition at length $w$ gives the explicit sandwich
```math
               b_n\le K_n(x_n)\le b_w^{\lfloor n/w\rfloor}2^{n\bmod w}.
```
Both sides have limiting normalized logarithm $`h_*`$. Testing a large short-prefix minimum at an isolated width would give only an upper bound on $`h_*`$. [Published constant in Theorem 1](https://arxiv.org/pdf/1810.13363#page=2)

## The loss from fixing the weight of every block

For any algebraic unit $\alpha$ of degree $d$, split a word at position $a$ into segments of lengths $a,b$. If an endpoint has two representations $U+\alpha^a V=U'+\alpha^a V'$, the difference $v=V-V'$ is an algebraic integer. At conjugates of modulus at most one it has modulus at most $b$. At expanding conjugates use $v=\alpha^{-a}(U'-U)$ to bound its modulus by $a$. Nonidentical algebraic integers in this box are at least one apart in the maximum over embeddings because their difference has nonzero integral norm. Comparing volumes of disjoint open balls of radius $1/2$ in the real embedding space (with disks in the complex coordinates) bounds the number of possibilities by $(1+2\max(a,b))^d$. Fixing one decomposition, each possible $v$ determines the other decomposition as a pair of endpoints. The multiplicity bound applies also when the allowed segment words are restricted.

Inside a block of length $2t$ choose one representative per endpoint of a $t$-word. Group the representatives by their number of ones. The number of ordered pairs of representatives of equal weight is at least $K_t(\alpha)^2/(t+1)$ by Cauchy-Schwarz. Complement the second word so the concatenation has exactly $t$ ones. The carry bound above limits the number giving any one endpoint to $(1+2t)^d$, and $K_{2t}\le K_t^2$. For an odd block append a zero and use $K_{2t+1}\le 2K_{2t}$. Singletons satisfy the same bounds directly.

Now join the restricted blocks by neighboring pairs in a binary tree balanced by the number of leaves, padding with empty blocks to a power of two. At every join divide the product of the child counts by the bound on its multiplicity. There are $b=\lceil n/L(n)\rceil$ original blocks. At a level with at most $k$ nodes the total spans are at most $n$, so by concavity the logarithmic loss is at most $d k\ln(1+2n/k)$. Summing at dyadically decreasing $k\le2b$ gives $O(db\ln(2+n/b))$, since $\sum_{j\ge0}(j+1)2^{-j}<\infty$. The single-block losses obey the same bound. The unrestricted product of block counts bounds $K_n$ above. Thus, with an absolute implied constant,
```math
           0\le \ln K_n(\alpha)-\ln |B_n(\alpha)|
              \ll d b\ln(2+n/b).
```
Here $d<w\le\sqrt{L(n)}$ and $n/b\ge L(n)/2$, so the loss per position is $O(\ln(2+L(n))/\sqrt{L(n)})=o(1)$. Full-width equality of labeled words transfers the estimate to the prescribed prime field.

For this construction one also has an unconditional, degree-dependent lower bound. The published growth comparison and Dobrowolski's estimate give $\ln K_n(x_n)/n\gg (\ln\ln(3w)/\ln(3w))^3$. The block loss divided by $n$ is $O(\ln(2+L)/\sqrt L)$, which is of smaller order uniformly since $w\le\sqrt L$ and $w\to\infty$. Consequently the same lower bound, with a smaller absolute constant, holds for $\ln |B_n|/n$. Removing the dependence on $w$ would settle the conjecture. [Dobrowolski's measure bound](https://doi.org/10.4064/aa-34-4-391-401)


For the specific choice $L=\lceil\ln\ln(n+3)\rceil$, eventual monotonicity of $(\ln\ln t)/\ln t$ and $w\le\sqrt L$ give the explicit consequence
```math
         \ln |B_n| \gg n
             \left(\frac{\ln\ln\ln\ln n}{\ln\ln\ln n}\right)^3.
```
This is a bound for the selected sequence. Its normalized right side still tends to zero. Shorter prefix caps allow slower convergence in both the upper and lower estimates.

## A fixed pair length already detects positivity

At every prime and every $x\ne0,1$, there is also a direct bound using exactly one position in each adjacent pair. At width $2m$ these sums form a translate of $(x-1)S_m(x^2)$. The unrestricted set is $S_m(x^2)+xS_m(x^2)$ by splitting into even and odd positions. Writing $P_{2m}$ for the paired set gives
```math
                 \sqrt{K_{2m}(x)}\le |P_{2m}|\le K_{2m}(x).
```
At odd width append a zero at the last position and use $K_{2m+1}\le2K_{2m}$. For the **same** prescribed multipliers one consequently has $`h_*/2\le\liminf n^{-1}\ln|P_n|\le\limsup n^{-1}\ln|P_n|\le h_*`$. Thus a fixed positive exponential rate on infinitely many widths of the one-per-pair test also suffices. The factor-of-two comparison itself holds in every prime field without a lift or order estimate. Recovering the exact unrestricted exponent on blocks whose lengths tend to infinity uses the carry bound above.

As finite examples, take nine positions per block, allowing a shorter final block. At the three widths below the prefix cap is three, and the minimizing residue satisfies $x^2+x-1=0$. The first two coordinates of each integral endpoint were computed in the basis $1,x$, using $x^2=1-x$. Reduction was injective on the entire unrestricted endpoint set in all three examples.

| Width | Selected prime | Multiplier | Order | Unrestricted endpoints | Endpoints with the prescribed weights |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 21 | 2097169 | 234275 | 43691 | 46367 | 22413 |
| 22 | 4194409 | 749395 | 1398136 | 75024 | 42128 |
| 23 | 8388841 | 1280530 | 2796280 | 121392 | 69314 |
