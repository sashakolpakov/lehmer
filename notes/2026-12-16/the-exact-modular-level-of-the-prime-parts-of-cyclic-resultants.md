# The exact modular level of the prime parts of cyclic resultants

For a nontorsion algebraic unit $\alpha$ of degree $d$, let $P$ be its minimal polynomial, $H=\ln M(P)$, and $R_n=|\operatorname{Norm}(\alpha^n-1)|$. These positive integers measure the values at one of the polynomials obtained by raising the conjugates to the $n$th power. Fix a rational prime $\ell$. Form the generating function of their valuations

~~~math
 V(n)=v_\ell(R_n),\qquad A(q)=\prod_{n\ge1}(1-q^n)^{24V(n)},\qquad q=e^{2\pi i z}.
~~~

There is an integer $u$ such that $q^u A(q)/A(q^\ell)$ is a meromorphic modular form of weight $12d$. Its least level on a group $\Gamma_0(N)$ is an explicit integer $N_\ell(P)$. The form determines every $V(n)$, including those arising from high prime powers. At two its level satisfies

~~~math
                    N_2(P)\,H\ \ge\ \tfrac14 d\ln 5.                 \tag{1}
~~~

Consequently every competitor of degree $d\ge20$ with $N_2(P)\le 12d/5$ loses to the degree-ten benchmark at **every** Graeffe width. The minimum over the benchmark and any collection of these competitors has exactly the level-31 generating function described below. The level of the form of an arbitrary competitor can exceed this range.

## The finite discriminant quotient

Let $a_t=v_\ell(|\operatorname{Res}(P,\Phi_t)|)$, where $\Phi_t$ is the cyclotomic polynomial. Put $a_{t/\ell}=0$ for $\ell\nmid t$. Define

~~~math
 b_t=a_t-a_{t/\ell},\qquad
 w(n)=V(n)-\mathbf1_{\ell\mid n}V(n/\ell)=\sum_{t\mid n}b_t .
~~~

Here and below the term multiplied by the indicator is taken as zero when $\ell\nmid n$. The divisor identity follows by factoring $X^n-1$. The integers $w(n)$ are nonnegative since $\alpha^{n/\ell}-1$ divides $\alpha^n-1$ in the ring of integers when $\ell\mid n$.

Only finitely many $b_t$ are nonzero, and $\sum_t b_t=d$. To see this, for each prime ideal $\mathfrak p\mid\ell$ of $\mathbb Q(\alpha)$ let $r$ be the multiplicative order of the residue of $\alpha$, $e=v_{\mathfrak p}(\ell)$ its ramification index for the integer-normalized valuation, and $f$ its residue degree. Put $s_j=v_{\mathfrak p}(\alpha^{r\ell^j}-1)$ for $j\ge0$, with $s_{-1}=0$. The local valuation of $\alpha^n-1$ is zero unless $r\mid n$. At $n=r\ell^j v$ with $\ell\nmid v$ it equals $s_j$, by factoring the power difference. Thus this place contributes $f(s_j-s_{j-1})$ to $a_{r\ell^j}$ and zero at every other index, by uniqueness of divisor inversion.

In the expansion of $(1+t)^\ell-1$ the end terms have valuations $e+s$ and $\ell s$ when $v_{\mathfrak p}(t)=s>0$. All intermediate terms have valuation greater than $e+s$. Hence $s_{j+1}=\ell s_j$ below $s_j=e/(\ell-1)$, $s_{j+1}=s_j+e$ above it, and at equality $s_{j+1}\ge\ell s_j$. Define $B$ to be the least nonnegative integer with $\ell^B>d/(\ell-1)$. Since $e\le d$ and $s_0\ge1$, we have $s_B>e/(\ell-1)$. For $j\ge B+1$ the contribution to $a_{r\ell^j}$ is exactly $fe$. Its successive differences telescope to $fe$. Summing over the places proves both assertions about $b_t$ and bounds its support by the indices $r\ell^j$ with $0\le j\le B+1$. This argument also gives $V(n)=O_{P,\ell}(1+\ln n)$, so the products converge for $|q|<1$.

Write $\Delta(z)=q\prod_{k\ge1}(1-q^k)^{24}$. The divisor identity gives

~~~math
 u=\sum_t t b_t,\qquad
 F_{\ell,P}(z)=q^u\frac{A(q)}{A(q^\ell)}
       =\prod_t\Delta(tz)^{b_t},\qquad
 N_\ell(P)=\operatorname{lcm}\{t:b_t\ne0\}.
~~~

This gives modularity on $\Gamma_0(N_\ell(P))$ and weight $12d$. Poles at cusps are allowed. The Euler exponents of $q^{-u}F_{\ell,P}$ uniquely recover $w(n)$ by successively removing the factor of smallest remaining degree. Then $V(n)=\sum_{j=0}^{v_\ell(n)}w(n/\ell^j)$. [Modular transformation of the discriminant via the eta function](https://dlmf.nist.gov/23.18.E5)

To prove minimality, apply inversion at the cusp zero. Up to a nonzero constant the weight-$12d$ transform is $\prod_t\Delta(z/t)^{b_t}$. If the original form has level $L$ on $\Gamma_0(L)$, the logarithmic derivative of this transform has period $L$. Its summands are constant multiples of $(b_t/t) E_2(z/t)$, since the logarithmic derivative of $\Delta$ is $2\pi i E_2$. At the largest remaining $t$, the term of frequency $1/t$ is nonzero and comes only from that summand. Uniqueness of Fourier coefficients forces $t\mid L$. Subtract this periodic summand and proceed in decreasing order of $t$. Thus $N_\ell(P)\mid L$. This proof also applies if the proposed transformation has a constant multiplier.

For example $T^2-T-1$ and $T^2-3T+1$ have the same reduction modulo two. With $\phi=(1+\sqrt5)/2$ their respective roots are $\phi$ and $\phi^2$. Two is inert, the residue order is three, and $\phi^3-1=2\phi$, $\phi^3+1=2(\phi+1)$. The two forms are $\Delta(3z)^2$ and $\Delta(3z)^4/\Delta(6z)^2$. Their respective levels are three and six. The difference records the extra power of two in $R_3$ for the second polynomial.

## A level bound that excludes a first drop

Write $N=N_\ell(P)$. At each multiple of $N$, the divisor formula gives $w(kN)=\sum_t b_t=d$. In particular $V(N)\ge d$. Since $R_N\le 2^d e^{NH}$, this already gives $NH\ge d\ln(\ell/2)$ at every odd prime.

For $\ell=2$ we also have $V(2N)\ge2d$ and $V(4N)-V(2N)=d$. The two integers $U=R_{2N}$ and $W=R_{4N}/R_{2N}$ therefore satisfy $U\ge2^{2d}$ and $W\ge2^d$. The two-sign inequality gives

~~~math
 U^{2/d}+W^{2/d}\le4 e^{4NH/d}.
~~~

Indeed, take the conjugates raised to the power $2N$ and replace each exterior value $z$ by $1/\bar z$. The products of $|1-z|$ and $|1+z|$ on the resulting list are $U e^{-2NH}$ and $W e^{-2NH}$. Hölder's inequality and $|1-z|^2+|1+z|^2\le4$ in the closed disk give the bound. The left side is at least $20$, proving (1). [Earlier two-sign inequality](../2026-12-14/two-cyclic-resultants-bound-the-real-salem-pair.md) · [Earlier measure bound for a full return modulo two](../../research/lehmer-mahler-measure/ramification-weighted-residue-orders.md)

Let $C_m(P)=2^d\|P^{[m]}\|_1$, where $P^{[m]}$ has the $m$th powers of the conjugates as its roots, with multiplicity. The usual coefficient estimates give $2^d e^{mH}\le C_m(P)\le 4^d e^{mH}$. Let $P_0$ be the degree-ten Lehmer polynomial and $\tau=M(P_0)<1.1763$. If $N_2(P)\le12d/5$, then $M(P)\ge5^{5/48}>1.1763$. For $d\ge20$ this gives $C_m(P)>C_m(P_0)$ at every positive $m$. For $d\ge20$ the same conclusion holds whenever $d\ln(\ell/2)>N_\ell(P)\ln\tau$ at one odd prime.

For the minimum $G_m$ over $P_0$ together with these excluded competitors, let $c_j=(G_{64j^6}/1024)\bmod2$. Since $G_m=C_m(P_0)$, all the roots of $P_0$ modulo two having order 31 yields $c_j=\mathbf1_{31\nmid j}$. The product $q^{-5}\prod_{j\ge1}(1-q^j)^{4c_j}$ therefore equals $(\eta(z)/\eta(31z))^4$. With the minimum over **all** competitors the same conclusion would require control of those with larger levels at every prime. [Benchmark parity calculation and the unrestricted alternative](../2026-12-15/a-level-31-modular-unit-for-the-first-graeffe-drop.md)

## A strict improvement from integrality at the two extremal phases

There is an absolute positive correction in (1), valid for the exact level of every nontorsion unit. Put $K=1024$ and write

~~~math
 C=\frac{\ln 5}{4}+\frac{\ln(6/5)}{2(5K+2)}.
~~~

Then $N_2(P)\ln M(P)\ge Cd$. Consequently a candidate of degree $d\ge20$ loses to the benchmark at every width whenever $N_2(P)/d<C/\ln\tau$. The same estimate holds with any positive integer $k$ in place of the level provided $v_2(R_{2k})\ge2d$ and $v_2(R_{4k}/R_{2k})\ge d$.

Indeed let $z=\alpha^{2k}$ and $f(Z)=(1-Z)^4(1+Z)$. The two valuations give $|\operatorname{Norm} f(z)|\ge512^d$. At $Z=e^{i\theta}$ put $v=(1+\cos\theta)/2$. Then $|f(Z)|=32(1-v)^2\sqrt v$, with unique maximizing value $v=1/5$ and maximum $m=512/5^{5/2}$. The two complex points above this value are the roots of $Q(Z)=5Z^2+6Z+5$. Neither root is an algebraic integer, since $Q$ is primitive, irreducible over the rationals and has leading coefficient five. Hence $Q(z)$ is a nonzero algebraic integer and its absolute norm is at least one. The same quadratic occurs in the Dubickas–Mossinghoff auxiliary polynomial. Here the arithmetic input consists just of the two resultant valuations, even when the root reductions have different orders and ramification. [Auxiliary polynomial for a partial residue period](applying-auxiliary-polynomials-to-partial-residue-periods.md#the-dyadic-constant)

On the unit circle $|Q(Z)|=20|v-1/5|$. The negative second derivative of $\ln |f(Z)|$ in $v$ is $2/(1-v)^2+1/(2v^2)$. Its minimum is $(2^{1/3}+2^{-1/3})^3>8$, by differentiation. Taylor's inequality around the maximum and the maximum of $x\exp(-4Kx^2)$ for $x\ge0$ give

~~~math
 \|f^K Q\|_\infty
 \le m^K\frac{20}{\sqrt{8eK}}<\frac{m^K}{6}.
~~~

The last inequality follows from $e>2$. For a polynomial $A$ of degree $s$, applying the maximum principle to $A$ and its reversal gives $|A(Z)|\le\|A\|_\infty\max(1,|Z|)^s$. Apply this at all conjugates of $z$ to $A=f^K Q$, of degree $5K+2$. It gives

~~~math
       512^{Kd}\le |\operatorname{Norm} A(z)|
       <(m^K/6)^d M(P)^{2k(5K+2)}.
~~~

Taking logarithms gives the asserted correction. It uses the arithmetic impossibility of the extremal phases and holds uniformly without a search over candidates. The unrestricted problem still permits $N_2(P)/d$ to grow.

## A level at three that excludes a strict improvement

At three the exact level satisfies the stronger bound

~~~math
               \frac{N_3(P)}{d}\ln M(P)
               \ \ge\ \frac1{24}\ln\frac{3^{17}}{220}.
                                                                    \tag{3}
~~~

In particular $N_3(P)\le 17d/5$ gives $M(P)>11763/10000$. Every such competitor of degree at least twenty loses to the degree-ten benchmark at every width. The proof uses two readings of the local modular form. The same conclusion holds with $N_3(P)$ replaced by **any** positive $k$ with $V(k)\ge d$ and $V(3k)-V(k)\ge d$, where $V(n)=v_3(R_n)$.

Indeed at $k=N_3(P)$ the divisor expansion gives $w(k)=w(3k)=d$, hence both valuation bounds. Put $\beta=\alpha^k$ and take the polynomial

~~~math
                 F(Z)=(1-Z)^{12}(1+Z+Z^2)^5(1+Z)^2 .
~~~

All its zeros are roots of unity. The absolute norms of the first two distinct factors at $\beta$ are $R_k$ and $R_{3k}/R_k$. Each is divisible by $3^d$, and the absolute norm of $1+\beta$ is a positive integer. Thus $|N_{\mathbb Q(\alpha)/\mathbb Q}F(\beta)|\ge 3^{17d}$.

For $u=\cos\theta$, the absolute value on the unit circle equals

~~~math
          [2(1-u)]^6 |1+2u|^5\,2(1+u).
~~~

It vanishes at $u=-1,-1/2,1$. Its other extrema satisfy $24u^2+17u-5=0$ by logarithmic differentiation. The two roots lie in $[-93190,-93189]/100000$ and $[223,224]/1000$. On the first interval the expression is bounded by $(3.86380)^6(0.86380)^5(0.13622)<218$. On the second it is bounded by $(1.554)^6(1.448)^5(2.448)<220$. These terminating decimals are rational bounds. Applying the maximum modulus principle to $F$ and to its reversal gives $|F(z)|\le220\max(1,|z|)^{24}$. Taking the product over the conjugates gives (3), with $k$ in place of the level under the two valuation hypotheses. The benchmark comparison is the exact integer inequality $`3^{85}10000^{408}>220^5\,11763^{408}`$.

One valuation gives a separate test. If $V(3k)\ge2d$, apply the two-sign inequality above to $1-\alpha^{3k}$ and $1+\alpha^{3k}$. Their absolute norms are at least $9^d$ and $1$, respectively. This gives $kH/d\ge\ln(41/2)/6$. Thus $k\le31d/10$ already gives $M(P)>11763/10000$, since $`41^5\,10000^{93}>2^5\,11763^{93}`$. These tests leave open the possible winners outside their ranges.

There is also a condition involving only the reduction of $P$ modulo three. Write $u=\deg\gcd(\bar P,T^k-1)/d$ and $v=\deg\gcd(\bar P,(T^k-1)^2)/d$. In the residue algebra $\mathbb F_3[T]/(\bar P)$ these gcd degrees are the nullities of multiplication by $1-T^k$ and by $1+T^k+T^{2k}$, respectively. The latter polynomial reduces to $(T^k-1)^2$. Each nullity bounds below the three-adic valuation of the corresponding nonzero integral determinant, by Smith normal form. Keeping the two contributions to the norm of $F$ proves

~~~math
                  24(k/d)H\ge (12u+5v)\ln3-\ln220 .
~~~

Since $v\ge u$, already $k\le3d$ and $u\ge11/12$ exclude a drop at every width for $d\ge20$. The strict benchmark comparison follows from the integer inequality

~~~math
                3^{187}10000^{864}>220^{12}11763^{864}.
~~~

The unused fraction of the degree can have arbitrary residue orders, and the gcds count multiplicities.

## Combining primes with different levels

For $J\ge2$ define $K_J(t)=\sum_{1\le k<J,\ t\mid k}(J-k)$. For every $P$,

~~~math
 \frac{J(J^2-1)}6 H
 \ \ge\ d\sum_{\ell}\ln\ell\sum_{i\ge0} K_J(\ell^i N_\ell(P))
                 -\frac{dJ}{2}\ln J .                                \tag{2}
~~~

For $N_\ell(P)\mid k$, the reconstruction formula for $V(k)$ contains $1+v_\ell(k/N_\ell(P))$ summands equal to $d$. The remaining terms are nonnegative. Every contributing prime divides some $R_k$ with $k<J$, so the prime sums are finite. Apply these valuation bounds to $\prod_{k=1}^{J-1}R_k^{J-k}$. The polynomial $\prod_{k=1}^{J-1}(1-Z^k)^{J-k}$ has degree $J(J^2-1)/6$ and supremum at most $J^{J/2}$ on the unit circle, by the Vandermonde determinant on $1,Z,\ldots,Z^{J-1}$ and Hadamard's inequality. The maximum principle applied inside the circle and to the reversed polynomial outside gives (2) after taking its norm at $\alpha$. [Earlier Vandermonde estimate for residue kernels](../2026-12-15/a-measure-bound-from-two-coefficients-of-the-parity-kernel-form.md)

For $t\le J/2$ the sum $K_J(t)$ is at least $J^2/(2t)-J/2\ge J^2/(4t)$, by writing $J/t$ as its integer and fractional parts. Taking $J=d\ge2$ in (2) gives

~~~math
 H\ \ge\ \frac{3d^2}{2(d^2-1)}
 \left(\sum_{N_\ell(P)\le d/2}\frac{\ln\ell}{N_\ell(P)}
                       -\frac{2\ln d}{d}\right).
~~~

In particular any sequence with $d\to\infty$ and $M(P)\to1$ must have this sum of logarithms divided by levels tending to zero. A uniform positive lower bound for the sum would suffice for a positive gap. No such lower bound follows from the individual modular transformation laws.

## Local ramification at the exact level and growth of ordinary subset sums

The exact modular level constrains where the two-adic valuations can concentrate. It also gives a sufficient test for exponential growth at a prescribed prime-field multiplier using only a positive fraction of the degree. The criterion requires that this fraction have a common multiple of its local levels of size comparable to the degree.

Group the places $v$ of $\mathbb Q(\alpha)$ above two by the multiplicative order $r$ of the residue of $\alpha$. Let $d_v=e_v f_v$ be the local degree, $d_r=\sum_{v:\,r_v=r}d_v$, and $m_r$ the number of places of that order. Define
~~~math
 h_r=\max\{j\ge0:b_{r2^j}\ne0\},\qquad L_r=r2^{h_r}.
~~~
The set in the maximum contains zero since $a_r>0$. The least level is the least common multiple of the $L_r$. The local valuation calculation above gives
~~~math
 a_{r2^s}=d_r\qquad(s\ge h_r).
~~~
Indeed these valuations receive contributions only from places of order $r$. Beyond $h_r$ their successive differences vanish and their eventual value is $d_r$.

Take $k$ divisible by $L_r$ and put $b=v_2(k)$. Normalize $v(2)=1$. Then for **every** place of order $r$,
~~~math
 v(\alpha^k-1)\ge 2^{-D_r},\qquad
 D_r=\min\left\{m_r-1,\ \max\left(0,1+\max_{v:\,r_v=r}v_2(e_v)-b\right)\right\}.
 \tag{4}
~~~
In particular $\alpha^k-1$ is divisible by two in the local integer ring if its residue order occurs at just one place. The same conclusion holds throughout the class if $2^b$ divides none of its ramification indices.

To prove (4), set $t_{v,i}=v(\alpha^{2^i k}-1)$ for $i\ge0$. The local increments at each step have the exact mean
~~~math
 \sum_{v:\,r_v=r}d_v(t_{v,i+1}-t_{v,i})=a_{r2^{b+i+1}}=d_r .
~~~
The odd factor of $k/(r2^b)$ leaves the valuations unchanged. Factoring the difference of squares shows that the increment is $t_{v,i}$ if $t_{v,i}<1$, is one if $t_{v,i}>1$, and is at least one if $t_{v,i}=1$. Suppose some $t_{v,0}<2^{-j}$ for $j\ge0$. For each $0\le i\le j$ this place has $t_{v,i}=2^it_{v,0}<1$. Equality of the mean forces another place of the **same** residue order to contribute an increment strictly exceeding one. There $t_{v',i}=1$. A given place reaches one at most once, so these $j+1$ places are distinct and differ from the original place. Moreover $2^{b+i}$ divides the ramification index of the place compensating at step $i$. Indeed to reach exactly one after $b+i$ squarings from $\alpha^r$, its starting valuation must be $2^{-(b+i)}$, since every earlier valuation is less than one and doubles. This lies in $e_{v'}^{-1}\mathbb Z$. Thus $m_r\ge j+2$ and $b+j\le\max_{v':\,r_{v'}=r}v_2(e_{v'})$. Choosing $j=D_r$ contradicts at least one inequality, proving (4).

Here is an explicit improvement for $k=N_2(P)$. Put $\eta=d^{-1}\sum_r d_r2^{-D_r}$. Then
~~~math
 \frac{kH}{d}>\frac{(36+4\eta)\ln2-\ln12500}{44}.
 \tag{5}
~~~
Use the degree-$44$ polynomial $F(T)=(T^2-1)^{16}(T^2+1)^4(5T^4+6T^2+5)$, whose circle supremum is strictly below $12500$. The first two factors at $\beta=\alpha^k$ give at least $32d+4d$ powers of two in the norm by the two exact-level readings at $2k$ and $4k$. The last factor at $\beta=1+y$ has expansion $16+32y+36y^2+20y^3+5y^4$, of valuation at least $4\min(1,v(y))$. Its roots have square $(-3\pm4i)/5$, so none is an algebraic integer. Apply (4) and take norms to get the stated lower bound by the maximum principle. [Auxiliary polynomial and circle bound](applying-auxiliary-polynomials-to-partial-residue-periods.md#the-dyadic-constant)

If $k\le5d/2$ and $\eta\ge17/20$, (5) gives $M(P)>11763/10000$, as follows from $2^{197}10000^{550}>12500^5\,11763^{550}$. For example the fraction condition holds if at least seven tenths of the degree belongs to classes with a single place and each remaining class has at most two places. If $\eta=1$, the exclusion extends to $k\le51d/20$ by $2^{200}10000^{561}>12500^5\,11763^{561}$. Both cases exclude a first drop at every width for $d\ge20$. Arbitrary wild ramification is permitted in the single-place classes.

For an estimate that works when the full level is large, take **any** positive $k$. Let $\delta=d^{-1}\sum_{r:L_r\mid k}d_r$. Given $0<\delta_0\le\delta$, fix an integer $J\ge2$ such that $\ln J/(J-1)\le\delta_0\ln2/2$. If $k\le A d$ for a fixed $A>0$, then
~~~math
 H\ge c,\qquad c=\frac{3\delta_0\ln2}{2A(J+1)}>0.
 \tag{6}
~~~
For any $j\ge1$, the valuation of $R_{kj}$ contributed by one selected class is at least $d_r$: its last increment in the divisor sum equals $a_{r2^{v_2(kj)}}=d_r$. Thus the norm of $\prod_{j=1}^{J-1}(1-\alpha^{kj})^{J-j}$ is at least $2^{\delta dJ(J-1)/2}$. The Vandermonde circle bound used above gives the upper bound $J^{dJ/2}M(P)^{kJ(J^2-1)/6}$. Taking logarithms and dividing by $dJ(J-1)/2$ proves (6). In particular along any sequence with $H\to0$, the supremum of $\delta$ over all $k\le A d$ tends to zero for each fixed $A$.

For the application in $\mathbb F_p$, put $n=\lceil\log_2p\rceil$, $s=\lfloor\log_2 n\rfloor$, and let $Y_j(x)$ count the distinct ordinary binary sums of the first $j$ powers of $x$. Assume $\operatorname{ord}_p(x)\ge n$ and $Y_s(x)\le e^{s/4}$. The short-prefix theorem supplies the nontorsion irreducible factor $P$ vanishing at $x$ modulo $p$ and gives $\ln Y_n(x)/n\ge(1-e^{-2H})/2$ at every sufficiently large prime under these hypotheses. Thus if its local levels satisfy the hypotheses of (6), the original multiplier has $Y_n(x)\ge\exp(n(1-e^{-2c})/2)$. Under either explicit exclusion following (5), the exponent in this last expression can instead be taken to be $(1-(10000/11763)^2)/2$. A uniform lower bound for the fraction of the marked degree captured at some $k=O(d)$ remains open. [Short-prefix theorem and native binary lower bound](the-first-drop-as-a-ratio-of-two-theta-coefficient-counts.md#what-a-short-binary-collision-supplies)

## A Salem family with quadratic lower bounds on every local level

Let $Q(T)=T^3-T-1$, $Q^*(T)=1-T^2-T^3$, and $F_m(T)=T^mQ(T)-Q^*(T)$ for $m\ge8$. There are irreducible reciprocal factors $P_m\mid F_m$ with degrees $d_m\to\infty$ and measures between Lehmer's number $\tau$ and the plastic number. At **each** rational prime $\ell$ and for **each** integer $k\ge1$, the local degree of the conjugates of a root of $P_m$ with residue order dividing $k$, counting multiplicity, is strictly less than

~~~math
                             6+\sqrt{12k}.                              \tag{7}
~~~

Consequently $N_\ell(P_m)>(d_m-6)^2/12$ whenever $d_m>6$. At every $k\le A d_m$ the proportion of degree captured by divisibility of local levels tends to zero, uniformly even in $\ell$, for each fixed $A$. This family satisfies power stability and the proper-subfield norm condition of dyadic winners. Its measures never improve on $\tau$. A small-level capture theorem for actual winners would need an additional property.

Indeed $Q$ is the Pisot cubic with one exterior root $\theta\in(1,4/3)$ and two nonreal roots of modulus $\theta^{-1/2}$. On the unit circle $|Q|=|Q^*|>0$. For $0<r<1$, Rouché gives exactly one root of $T^m Q-rQ^*$ outside the circle, counted with multiplicity. By continuity, $F_m$ has at most one exterior root. Now $F_8=(T-1)P_0$ for the degree-ten benchmark, and $F_m(\theta)=-Q^*(\theta)=\theta(\theta+1)>0$. For $1<z<\theta$, $F_{m+1}(z)-F_m(z)=z^m(z-1)Q(z)<0$. Since $F_8$ has its exterior root $\lambda_8=\tau<\theta$, induction produces one exterior root $\lambda_{m+1}\in(\lambda_m,\theta)$. Its limit is $\theta$ because $Q(\lambda_m)=\lambda_m^{-m}Q^*(\lambda_m)\to0$. This is Salem's construction for the plastic seed. [Smyth, *Seventy years of Salem numbers*, Section 3](https://www.maths.ed.ac.uk/~chris/papers/Salem_survey290115.pdf#page=6)

Antireciprocity of $F_m$ gives $1/\lambda_m$ as its sole interior root. The minimal polynomial $P_m$ of $\lambda_m$ is a unit polynomial, so it contains this interior root and is reciprocal. Other irreducible factors of $F_m$ are cyclotomic by Kronecker. Degree two is impossible since $\lambda_m+1/\lambda_m$ lies strictly between two and three. Thus $\lambda_m$ is Salem and $M(P_m)=\lambda_m$. The strictly increasing roots of bounded measure have unbounded degrees tending to infinity by bounded-degree finiteness. The unique dominant conjugate precludes a root-of-unity quotient of distinct conjugates, by sending one of them to $\lambda_m$ under a Galois automorphism.

In $K=\mathbb Q(\lambda_m)$ let $\iota$ send $\lambda_m$ to its inverse. If a subfield contains some $y$ with $\iota(y)\ne y$, only the identity embedding of $K$ extends the distinguished embedding of that subfield. The other real embedding moves $y$, and a nonreal embedding $\sigma$ satisfies $\sigma(\iota(y))=\overline{\sigma(y)}$, so cannot fix the real value $y$. The number of extensions forces the subfield to be $K$. Hence every proper subfield is contained in the fixed field of $\iota$ and the relative norm of $\lambda_m$ to it is one. [Necessary subfield norms of winners](../2026-12-15/a-logarithm-free-dyadic-degree-test-from-graeffe-coefficients.md#every-winner-improves-on-all-units-through-half-its-degree)

For (7), reduce all polynomials modulo $\ell$. The cubics $Q,Q^*$ are coprime in every characteristic since $Q^*\equiv-T(T+1)\pmod Q$ and $Q(0)=Q(-1)=-1$. The cubic $Q$ always has a simple root: its derivative is $-1$ in characteristic three, and a triple root in any other characteristic would have to be zero by the quadratic coefficient. The polynomial

~~~math
 TQ F_m'-(mQ+TQ')F_m=(mQ+TQ')Q^*-TQ(Q^*)'
~~~

has degree at most six and is nonzero at a simple root of $Q$. It follows that $\deg\gcd(F_m,F_m')\le6$. In particular total multiplicity in excess of the number of distinct roots is at most six, even if $\ell$ divides a root multiplicity.

Let $S$ be the squarefree part of $\gcd(P_m,T^k-1)$ and let $D=\deg S$. For $D>0$, $T$ is a unit of order dividing $k$ in the quotient by $S$, and $R=Q^*/Q$ equals $T^m$ there. As rational functions, $T$ and $R$ are multiplicatively independent: the valuation at a root of $Q$ first detects the exponent of $R$, then the valuation at zero detects the exponent of $T$. Take $J=\lfloor D/6\rfloor$ and $I=D-3J$. The $I(J+1)$ functions $T^i R^j$, $0\le i<I$, $0\le j\le J$, remain distinct modulo $S$. Clearing the common invertible denominator $Q^J$ gives distinct polynomials of degree at most $I-1+3J=D-1$. Their images all belong to the group of size at most $k$ generated by $T$. Hence $k\ge I(J+1)>D^2/12$. Restoring multiplicities costs at most six. Over an algebraic closure the reductions of the characteristic-zero conjugates carry exactly these multiplicities, and a place of local degree $e_v f_v$ contributes that many conjugates. This proves (7), also when $D=0$. Every residue order divides $N_\ell(P_m)$ by the local-level formula, giving the claimed level bound.

There is a direct positive bound for the original prime-field binary word on this family. Let $n=\lceil\log_2 p\rceil$, $x\in\mathbb F_p^\times$, and $\operatorname{ord}_p(x)\ge n$. Then at **every** prime,

~~~math
       F_m(x)=0\pmod p,\quad 8\le m\le34n
             \quad\Longrightarrow\quad Y_n(x)>e^{n/55}.             \tag{8}
~~~

For $n\le255$ successive addition of a nonzero two-point set gives $Y_n(x)\ge n+1>e^{n/55}$. At $n\ge256$ suppose $g=(\ln Y_n(x))/n\le1/55$. The fixed-scale inverse theorem gives a nontorsion unit $\alpha$ with minimal polynomial $P$ vanishing at $x$ modulo $p$, degree $d<n$, log measure $H$, and bounds $d\ln2/n\le g+10^{-7}$ and $(1-e^{-2H})/2\le g+10^{-7}$. Thus $H<0.0186$ and $d\ln6/n<0.048$. For the former bound use $1-e^{-2(0.0186)}\ge2(0.0186)-2(0.0186)^2>2(1/55+10^{-7})$. Since all nontorsion factors of $F_m$ have log measure at least $\ln\tau>0.0186$, $F_m(\alpha)\ne0$. The reductions may land on a cyclotomic factor of $F_m$; the same resultant still applies because $\alpha$ is nontorsion. Its nonzero absolute norm is divisible by $p$ and

~~~math
  \frac{\ln p}{n}\le \frac{d\ln6}{n}+\frac{m+3}{n}H
       <0.048+(34+3/256)0.0186<0.681
       <(255/256)\ln2<\frac{\ln p}{n},
~~~

using $\|F_m\|_1\le6$ and $p>2^{n-1}$. This proves (8). The same argument with the small-growth inverse $d/n,H=O(g)$ gives some positive exponent for every fixed range $8\le m\le A n$. [The all-prime fixed-scale inverse, equation (1)](../2026-12-15/a-short-relation-test-for-exponential-subset-growth-at-every-prime.md#a-common-integer-factor-for-short-modular-relations) · [Small-growth inverse, equation (1)](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md)
