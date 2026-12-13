# A collision at a Chebyshev trace forces the Fibonacci count at the original multiplier

Let $C_0=2$, $C_1=T$, and $C_{m+1}=TC_m-C_{m-1}$. Thus $C_m(b+b^{-1})=b^m+b^{-m}$. Write $S_n(x)$ for the ordinary binary subset sums of $1,x,\ldots,x^{n-1}$ and $F_0=0,F_1=1$ for the Fibonacci numbers. Put $n=\lfloor\log_2p\rfloor$. Fix $A>0$ and $0<\delta<1/2$ with
```math
  H_2(\delta)+\delta < 1-\log_2\varphi,\qquad
  \varphi=(1+\sqrt5)/2,
```
where $H_2$ is binary entropy in bits. For example $\delta=0.044$ works.

On one set of primes of relative natural density one, at every sufficiently large prime, take any $`x\notin\{0,1,-1\}`$ in the prime field and any integer $2\le m\le n^A$. If two binary words of length $n$ at $C_m(x)$ agree and differ at between one and $\delta n$ sites, then
```math
                         |S_n(x)|\ge F_{n+3}-1.                         \tag{1}
```
Equality occurs precisely at the roots of $T^2-T-1$ or $T^2+T-1$ among these marks. At either quadratic, every $m$ with $5\nmid m$ gives a three-site witness for large $n$. These marks exist at primes of relative density $1/2$. No size or order assumption on the transformed sumset is needed.

## The characteristic-zero obstruction

Call a nonzero number a root of a signed word when it annihilates a nonzero polynomial with coefficients in $`\{-1,0,1\}`$. Every such number is a unit and all its conjugates have modulus strictly between $1/2$ and $2$. Strip the lowest monomial and compare the largest term with its geometric tail, also applying the comparison to the reversal.

Suppose $y$ and $C_m(y)$ are both roots of signed words, $m\ge2$, and $M(y)\le7/4$. We prove that $y$ is one of
```math
                      1,-1,\quad \varphi,-\varphi,\varphi^{-1},-\varphi^{-1}.     \tag{2}
```

For $m=2$ let $\eta=y^2$ and $z=\eta-2$. Both are units. At each embedding put $r=|\eta|$ and $q=|z|$. The parallelogram identity gives
```math
       \frac{|\eta-1|^2}{|\eta-2|^2}=\tfrac12+\frac{r^2-2}{2q^2}
                    \le \tfrac38\max(1,r)^4 .
```
For $r^2\le2$ use $q\le2$ to get $(r^2+2)/8$. For $r^2\ge2$ use $q\ge1/2$ and $2r^2-7/2\le 3r^4/8$. Unless $y^2=1$, the product of the left sides is at least one since the denominator is a unit. Hence $(3/8)^d M(y)^8\ge1$ with $d=\deg y$, forcing $d\le4$.

For $m=3$, $C_3(y)=y(y^2-3)$, so $y^2-3$ is a unit. At a conjugate of modulus $u$, $|y^2-3|\max(1,u)^5\ge2$. For $u\le1$ use $3-u^2$. For $1\le u\le\sqrt2$ use that $(3-u^2)u^5$ is increasing. For $u\ge\sqrt2$ use $|C_3(y)|\ge1/2$. Taking norms gives $2^d\le M(y)^5$ and again $d\le4$.

For $m\ge4$, for each conjugate $y_i$ choose $b+b^{-1}=y_i$ with $|b|\ge1$. The bound $|C_m(y_i)|\le2$ implies $\ln|b|\le a/m$ for $a=\ln(1+\sqrt2)$. Thus $`|\mathrm{Im}\,y_i|\le2\sinh(a/m)<9/20`$. Put $\eta=y_i^2$, $r=|\eta|$, $c=\cos\arg\eta$, $v=r+r^{-1}$. Then $c\ge1-81/(200r)$, $16/49\le r\le49/16$ and
```math
 \frac{|(1-\eta)(1-\eta+\eta^2)|^2}{r^3}
       =(v-2c)(v^2-3+4c^2-2vc)
       <(21/50)^2\max(r,1/r)^5 .
```
The last polynomial inequality is certified on 647 rational rectangles in $(r,t)$, using $c=1-(81/(200r))(1-t)$ for $0\le t\le1$. The certificate uses endpoint bounds for each factor and bisects intervals until the inequality is strict. Taking square roots and norms gives $1\le(21/50)^d M(y)^{10}$ unless $y^2$ is a root of $(1-T)(1-T+T^2)$. Those zeros already have $d\le4$. Thus $d\le6$. [Rational rectangle certificate](verify_chebyshev_annulus_degree.py)

The integer census now enumerates the monic irreducible units of measure at most $7/4$ in these degrees. It tests the necessary unit and annulus conditions for $m=2,3$ and the strip condition for $m\ge4$. In degrees one through six there are respectively $2,5,8,26,56,136$ eligible irreducibles before the trace tests. The only surviving polynomials are $T\pm1$, $T^2-T-1$ and $T^2+T-1$, with no linear survivor at $m=3$. The verifier enumerates coefficient prefixes by Newton identities, rejects large measures by root squaring and checks root radii by exact Schur recursion. [Reproduce the census](verify_low_degree_chebyshev_signed_hosts.py)

For the golden roots one may write $y=b+b^{-1}$ with $b$ primitive of order five or ten. The values of $C_m(y)$ are golden precisely when $5\nmid m$, and otherwise they are $\pm2$. The values for $y=\pm1$ are $\pm1$ when $3\nmid m$ and otherwise $\pm2$. These statements also follow by the recurrence modulo the listed polynomials.

If $C_m(y)=0$, then $b^{2m}=-1$ and $y$ is totally real. A nonzero totally real root of a signed word belongs to (2). Indeed, at every conjugate $w$, $v=w-w^{-1}$ is real with $|v|\le3/2$. The polynomial $v(v^2-1)(v^2-2)$ has modulus strictly below one throughout this interval, as the stronger rectangle estimate in the next note shows. Integrality forces a zero. At $v^2=2$, $w^4-4w^2+1=0$, and this quartic distinguishes all binary words. Its root field is $\mathbb Q(\sqrt2,\sqrt3)$: $w-w^{-1}=\pm\sqrt2$, $w+w^{-1}=\pm\sqrt6$, and $w$ belongs to the same biquadratic field. The even and odd powers are independent over $\mathbb Q(w^2)=\mathbb Q(\sqrt3)$, and $w^2$ has conjugate $2+\sqrt3>2$. The other zeros give (2). None of (2) has a zero Chebyshev trace. [The thin-strip estimate](when-two-separated-trace-indices-cannot-both-have-slow-binary-growth.md)

## Comparing the other sources with the golden ratio

If $y$ distinguishes all binary words, its support has size $2^n$. Otherwise the preceding classification handles $M(y)\le7/4$. At $M(y)>7/4$ the finite scalar Gaussian bound gives
```math
        |S_n(y)|\ge 1/\Pr(U(y)=V(y))
                  \ge \big(\Theta(1)/\Theta((7/4)^2)\big)^n,
        \qquad \Theta(s)=\sum_{j\in\mathbb Z}e^{-s j^2}.
```
This is the one-group collision estimate with its nonnegative rank term discarded. The base is strictly larger than $\varphi$ by a fixed amount; the certificate checks the strict comparison with rational bounds on the exponential series. [Finite Gaussian estimate](../../solved-conjectures/research/lehmer-mahler-measure/what-one-slow-binary-endpoint-costs-on-every-subset-of-its-sites.md#a-finite-bound-retaining-the-rank-in-each-arithmetic-progression) · [Rational comparison](verify_chebyshev_annulus_degree.py)

At a golden root the native count is exactly $G_n=F_{n+3}-1$. For $\varphi$ replace adjacent ones with a one at the next higher empty site, carrying the top two of a maximal run. This preserves both the value at $\varphi$ and the integer value with site weights $F_{j+2}$, and terminates since each carry removes one bit. Words without adjacent ones distinguish both evaluations, as their maximum finite legal lower tail is strictly smaller than the next leading weight (for the Fibonacci weights it is that weight minus one). The two partitions therefore coincide. The subset sums of the first $n$ Fibonacci weights fill the integer interval through $F_{n+3}-2$. Inversion reverses a word up to a nonzero scalar, and sign change complements its odd bits up to translation, so the same count holds at all four roots. Equivalently this is the two-term case of the multinacci count. [Full finite count](../../solved-conjectures/research/lehmer-mahler-measure/removing-every-bounded-signed-relation-from-a-small-mahler-measure-witness.md#an-unconditional-pair-for-every-prescribed-number-of-binary-positions)

## Transferring one witness to the original multiplier

For a fixed binary dyad let $V$ range over the nonzero signed differences of weight at most $\delta n$. There are at most $2^{n(H_2(\delta)+\delta+o(1))}$ such words. Factor $V(C_m(T))$ over the rationals, for every allowed $m$, retaining each monic irreducible factor $P$ (normalize the leading sign). At a witnessed mark some factor vanishes modulo $p$. The number of factors per word and the logarithms of their measures are polynomial in $n$: $\deg(V(C_m))<nm$ and the coefficient one-norm of $C_m$ is at most $2^{m+1}$ by its recurrence. If $P$ is $T$ or $T\pm1$, its marked residue is excluded.

For a root of each remaining nongolden factor the native support contains $L=2G_n$ distinct endpoints for all sufficiently large $n$, uniformly by the strict exponential margin. Choose one word per endpoint for $L$ of them. For distinct representatives their difference has nonzero resultant with $P$, with log absolute value at most $(\deg P)\ln n+n\ln M(P)$. Average the dyadic prime divisors of these resultants over independent uniform representatives, charging only pairs with distinct representatives. The total expected charge per label is polynomial in $n$. This counts a prime once when it divides a given resultant, covering every marked root there. If the modular support has at most $G_n$ points, the probability of a modular collision between distinct representatives is at least $1/G_n-1/L=1/(2G_n)$ by Cauchy–Schwarz. The total number of exceptional primes on the dyad is therefore at most
```math
  G_n\,2^{n(H_2(\delta)+\delta+o(1))}\,n^{O_A(1)}=o(2^n/n).
```
This gives the strict inequality at every remaining nongolden mark. At a golden reduction, all the native differences of unequal endpoints survive at every sufficiently large prime: their nonzero norms are bounded by $n^2\varphi^n<p$. The splitting condition away from five is $p\equiv\pm1\pmod5$. A three-site binary collision at each signed golden reading follows from its quadratic. The density and the asserted equality cases in (1) follow.

A general high-order multiplier can have an injective or nearly injective transformed reading. The theorem gives a sharp lower bound when the specified single collision is present.
