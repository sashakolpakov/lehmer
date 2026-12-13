# Which factor two ordinary binary collisions recover

Let $P$ be the monic minimal polynomial of a nontorsion algebraic unit $\alpha$, with degree $d$ and $H=\log M(P)$. At width $n$ take independent uniform binary words $U,V$ and write $D=U-V$ as an integer polynomial. A collision is the event $P\mid D$, equivalently $U(\alpha)=V(\alpha)$. At a prescribed prime where the labeled binary partition transfers, one can sample precisely this law by conditioning on equality of the two ordinary prime-field sums. A zero difference is allowed when sampling.

Fix any nonzero first collision $D_1$ and sample a fresh $D_2$ from this conditional law. Let $G$ be the monic gcd, omitting its power of $T$. On any hypothetical sequence of prescribed short-prefix minimizing marks with $H\to0$, for each fixed $\epsilon>0$,
```math
 \Pr\left(\log M(G/P)>(2/3+\epsilon)H^2\right)
       \le \exp\bigl(-[\epsilon+o(1)]nH^2\bigr).
```
The bound concerns the sum of logarithmic measures of every extra factor, with multiplicity. Consequently almost every such pair of collisions either isolates $P$ after cyclotomic factors are removed, or supplies a nontorsion unit of logarithmic measure at most $(2/3+\epsilon)H^2$. The estimate is uniform in the choice of the first collision. [Native partition at the marked prime](one-ordinary-multiplier-per-width-with-half-the-bits-in-each-block.md)

There is an exact isolation statement at much shorter widths on a sequence of degree records. If Lehmer's conjecture fails, there are units $\alpha$ of degrees $d\to\infty$ attaining the minimum logarithmic measure at their degree, with $H\to0$, for which the width $m=\lceil d(\log(2d))^4\rceil$ suffices. For any nonzero first collision at that width, a fresh random collision yields $P$ as the entire noncyclotomic part of $G$, simply, with probability at least $1-\exp(-(1-o(1))mH)$. In particular two independently sampled ordinary collisions do this with the same probability. The same estimates hold for the two differences of three independent binary words conditioned to share one ordinary endpoint. This gives a finite counting criterion using just three fair masks, specified below.

## Counting the factors that a second collision can keep

Let $K_n=|S_n(\alpha)|$ and let $\rho_n=\Pr(P\mid D)$. Cauchy–Schwarz gives $\rho_n\ge1/K_n$. The archimedean box estimate gives $K_n\le(2n+1)^d e^{(n-1)H}$. Indeed at an embedding $\sigma$ every word has magnitude at most $n\max(1,|\sigma\alpha|)^{n-1}$, and the maximum norm separates distinct algebraic integers by at least one. Disjoint open radius-$`1/2`$ balls give the estimate by comparing volumes of boxes at real and complex embeddings.

For a monic integral polynomial $F$ with constant coefficient a sign and $s=\log M(F)>0$, put $v=\sqrt{1-e^{-2s}}$ and
```math
 I(s)=v\,\mathop{\rm arctanh}(v)-s .
```
The maximum probability of any one binary word remainder modulo $F$ is at most $e^{-nI(s)}$. In particular the same upper bound holds for its collision probability. This bound includes reducible polynomials and repeated factors. The function is increasing, and $I(s)=s-2s^2/3+O(s^3)$ at zero. [Gaussian bound on a binary remainder and its Taylor expansion](../../solved-conjectures/research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber)

If $F$ is any monic divisor of $D_1$ with $P\mid F$ and $F(0)=\pm1$, then
```math
 \Pr(\{F\mid D_2\}\mid\{P\mid D_2\})\le K_n e^{-nI(\log M(F))}.
```
In this formula the first divisibility denotes the event and the second the conditioning. It also bounds the probability of the zero polynomial on the left when that event occurs.

The number of choices of $F$ has logarithm $O(n^{2/3}\log(2n))$, uniformly in $D_1$. After stripping powers of $T$ and a sign, the first difference is monic with integral unit constant coefficient and has $\log M(D_1)\le(\log n)/2$ by Jensen and Parseval. List all its noncyclotomic irreducible factors $Q_i$ with multiplicity. The house theorem gives $\log M(Q_i)\gg1/\deg Q_i$, and $\sum_i\deg Q_i<n$. Cauchy–Schwarz bounds the length of this list by $O(\sqrt{n\log(2n)})$. Its choices in a divisor cost at most one bit per occurrence. If $D_1$ has $t$ distinct cyclotomic factors, their total degree is at least $\sum_{j=1}^t\sqrt{j/2}$, using $\varphi(k)\ge\sqrt{k/2}$ and arranging the orders increasingly. Hence $t=O(n^{2/3})$ and the possible multiplicities of each in the divisor are at most $n+1$. This proves the count. [Dimitrov's house theorem](https://arxiv.org/abs/1912.12545)

At the prescribed marks, $d\le\log n$ and $H\gg1/d$. Both $d\log(2n+1)$ and the logarithm of the number of divisors are $o(nH^2)$. For $s=H+(2/3+\epsilon)H^2$ the Taylor expansion gives $I(s)=H+\epsilon H^2+O_\epsilon(H^3)$. Apply the conditional bound to every possible $F$ with $\log M(F)>s$. If the gcd violates the claim, its own divisor value is included. The resulting union bound proves the first assertion. A repeated copy of $P$ would already contribute $H$, which exceeds the allowed excess along the stated sequence.

## Choosing record degrees where all competing factors are too large

For degree bound $b$, write $\eta_b$ for the minimum of $\log M(Q)$ over minimal polynomials of nontorsion units with degree at most $b$, taking $b\ge2$. The minimum exists by finiteness at bounded degree and measure. Dobrowolski's bound gives
```math
 \eta_b\gg \left(\frac{\log\log(3b)}{\log(3b)}\right)^3 .
```
Let $b_{j+1}=\lceil b_j(\log(2b_j))^4\rceil$ from any $b_1\ge2$. Then $\log b_j=O(j^2)$ since the increment in $\log b_j$ is $O(\log\log(3b_j))$, and induction with a sufficiently large quadratic majorant applies. Thus $\eta_{b_j}$ is bounded below by a fixed negative power of $j$. It follows that $\limsup_j \eta_{b_{j+1}}/\eta_{b_j}=1$. Otherwise the sequence would eventually decay at least geometrically. [Dobrowolski's lower bound](https://doi.org/10.4064/aa-34-4-391-401)

If Lehmer fails, choose a subsequence with ratio tending to one and let $P$ attain $H=\eta_{b_j}$. Its degree $d$ tends to infinity and it also attains $\eta_d$. Every nontorsion unit of degree at most $m=\lceil d(\log(2d))^4\rceil\le b_{j+1}$ has log measure at least $(1-o(1))H$. The preceding degree bound also gives $d\log(2m+1)=o(mH)$, hence $\log K_m\le(1+o(1))mH$. As $H\to0$, there is a nonzero collision because $K_m<2^m$.

For any nonzero first collision whose noncyclotomic part has an extra irreducible candidate $Q$, the second difference can retain that candidate jointly with $P$ only if $PQ\mid D_2$. This includes $Q=P$ when $P^2\mid D_1$. All candidates have degree at most $m$, hence $I(H+\log M(Q))\ge (2-o(1))H$. There are at most $m$ candidate factors of $D_1$. Their total conditional failure probability is at most $m K_m e^{-(2-o(1))mH}=e^{-(1-o(1))mH}$. The probability of a zero first difference in an independent conditional draw is $2^{-m}/\rho_m\le K_m 2^{-m}$, absorbed by the same bound. This proves the isolation claim. For each fixed such source the count can be realized on the first $m$ ordinary sites of arbitrarily large split primes, since each nonzero native difference has absolute norm at most $m^d e^{(m-1)H}$.

## An exact small example of the conditional count

Take $P=T^2-T-1$, $Q=T^6-T^3-1$ and the fixed signed first difference $D_1=PQ$. Its coefficients in increasing order are $1,1,-1,1,1,-1,-1,-1,1$, so it is a genuine binary difference. Modulo two, $Q$ is the ninth cyclotomic polynomial and is irreducible since two has multiplicative order six modulo nine. It is therefore an additional irreducible nontorsion factor.

At width 16 there are exactly 1,310,464 ordered pairs of binary words colliding modulo $P$ and 67,648 modulo $PQ$. Of each count, 65,536 are identical pairs. Conditioned on a nonzero $P$-collision the probability of retaining the extra factor is thus $2112/1244928$. These counts follow by starting with one zero remainder of multiplicity one. At site $j$ add the current multiplicities to their translate by $T^j$ in the power basis modulo the relevant polynomial. After all 16 sites the sum of the squared multiplicities gives the ordered pair count. The respective support sizes are 4,180 and 64,488.

## Three ordinary words sharing a single endpoint

Let $U_0,U_1,U_2$ be independent fair binary words, put $D_i=U_i-U_0$ for $i=1,2$, and write $\mu(y)$ for the ordinary endpoint distribution at $\alpha$. The probability that $j$ independent words share an endpoint is $\rho_j=\sum_y\mu(y)^j$. Cauchy–Schwarz gives $\rho_2\ge1/K_n$ and $\rho_3\ge\rho_2^2$. In particular $\rho_2/\rho_3\le K_n$.

Reveal $U_0,U_1$. On the event that $D_1$ is a nonzero $P$-collision, for each proposed divisor $F$ the chance that $D_2$ is divisible by $F$ is at most $e^{-nI(\log M(F))}$. Indeed the required remainder of the still independent $U_2$ is now specified by $U_0$. The preceding union bounds apply before conditioning on the third word. To condition on all three sharing their endpoint, multiply the bounds by at most $\rho_2/\rho_3\le K_n$, just as for the two independent collisions. The possibility $D_1=0$ has conditional probability $2^{-n}\rho_2/\rho_3\le 2^{-n} K_n$, and the same holds for $D_2=0$. This proves both preceding probability estimates in the shared-endpoint model. In particular, if $H\to0$ at the original minimizers, with probability $1-\exp(-[\epsilon+o(1)]nH^2)$ the actual three binary words at that endpoint give nonzero differences whose gcd has total excess at most $(2/3+\epsilon)H^2$.

At width $m$ sample the three masks without choosing a prime or unit and without conditioning. Let $r_m$ be the probability that both differences are nonzero and that their monic gcd, after removing $T$ and all cyclotomic factors, is a single nonconstant irreducible polynomial with multiplicity one. Then Lehmer's conjecture is equivalent to $r_m\le e^{-c m}$ for some $c>0$ and all sufficiently large $m$.

Indeed under a Lehmer gap every noncyclotomic factor $Q$ of the first nonzero difference has $\log M(Q)\ge c_0>0$. After revealing $U_0,U_1$ the probability that $D_2$ contains any such factor is at most $m e^{-m I(c_0)}$ by a union bound. Conversely at the record widths above, the three words collide at $P$ with probability $\rho_3\ge K_m^{-2}\ge e^{-(2+o(1))mH}$. Conditional on that event the two differences are nonzero and the gcd isolates $P$ with probability tending to one. Therefore $r_m\ge e^{-(2+o(1))mH}$ along the subsequence. Unconditionally the same upper argument and Dobrowolski give $r_m\le\exp[-c m(\log\log(3m)/\log(3m))^3]$ for large $m$. Classical work on common zeros for Bernoulli polynomials treats a different coefficient law, including roots of unity. Here the random inputs are literal differences of ordinary binary sums and the statistic isolates one noncyclotomic factor. The uniform exponential bound for this statistic is open. [Kozma and Zeitouni on common roots](https://arxiv.org/abs/1109.2316) · [Related criterion using a polynomial and its reversal](../../solved-conjectures/research/lehmer-mahler-measure/when-a-random-polynomial-shares-a-root-with-its-reversal.md)

It suffices even to test one prescribed degree at one width. For every $d\ge2$ let $m(d)=\lceil d(\log(2d))^4\rceil$ and count only the triples at $m(d)$ for which the single simple irreducible factor has degree exactly $d$. Uniform exponential decay in $m(d)$ for this event is equivalent to Lehmer. The upper proof applies to this subevent, and the converse uses the degree-$`d`$ minimizing factor itself at exactly $m(d)$.

## A finite-group estimate at a prescribed factor degree

At arbitrary width $m$ and degree $1\le d\le m$ put $B=\lfloor m/d\rfloor$. For three fair masks the probability that their differences have a common monic integral factor of degree $d$ and unit constant coefficient is at most $(C B^{-1/2})^d$ for an absolute $C$. If one requires a reciprocal monic factor of even degree $d$ and constant coefficient one, the bound improves to $(C B^{-3/4})^d$. Reducible factors and zero differences may be included in these upper bounds. The record factors above are reciprocal for large $d$ by Smyth's theorem, so the second estimate applies to the narrow degree criterion if it is restricted to reciprocal factors. This restriction preserves the equivalence. [Smyth's nonreciprocal measure bound](https://doi.org/10.1112/blms/3.2.169)

Indeed take an integer $q\ge2$ and work over $R=(\mathbb Z/q)[T]/(F)$ for a monic polynomial of degree $d$ with unit constant coefficient modulo $q$. In the power basis the additive group is $(\mathbb Z/q)^d$. Multiplication by $T^d$ permutes its characters. For a single block of $d$ consecutive bits, the joint Fourier transform of the two differences at a pair of characters $a,b$ has modulus at most
```math
 L(a,b)=\prod_{i=1}^d |\cos(\pi a_i/q)\cos(\pi b_i/q)|.
```
The two factors come from $U_1,U_2$. The common $U_0$ provides a third cosine product of modulus at most one. Each subsequent full block composes $L$ with an invertible transformation of the pair of characters, and the final partial block has transform of modulus at most one. Fourier inversion and Hölder over the $B$ full blocks bound the triple collision probability in $R$ by
```math
 \left(q^{-1}\sum_{j=0}^{q-1}|\cos(\pi j/q)|^B\right)^{2d}
 \le (q^{-1}+C_0 B^{-1/2})^{2d}.
```
For the final inequality bound the cosine power by $`\exp(-c B\|j/q\|^2)`$ and compare the decreasing Gaussian sum on each side of zero with its integral. There are at most $q^d$ possible monic $F$ modulo $q$. In the reciprocal even-degree case only $d/2$ coefficients are free. A union bound with $q=\max(2,\lceil\sqrt B\rceil)$ gives both asserted estimates.

This estimate loses the distinction between cyclotomic and noncyclotomic factors. For example when $m=Bd$, the common reciprocal factor $T^d+1$ occurs with probability at least $(c/B)^d$ for an absolute $c>0$. In each residue class of sites modulo $d$, the remainder of a word in that coordinate is a sum of $B$ fair bits with alternating signs. Complementing the negatively signed bits turns it into a binomial random variable plus a constant, independently across all $d$ residue classes. If $p_k$ are its masses, a central interval of $O(\sqrt B)$ values carries at least half the total mass by Chebyshev, and Hölder on that interval gives $\sum_k p_k^3\gg1/B$. The three words agree in all coordinates with the product probability claimed. Thus an upper bound uniform over all reciprocal factors, retaining the cyclotomic cases, cannot have a fixed positive exponential rate in $m$ throughout $B\to\infty$.
