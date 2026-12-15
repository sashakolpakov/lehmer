# A sharp bound for ordinary subset sums from the shortest collision on any tested stride

Let $p$ be a prime, $n=\lceil\log_2 p\rceil$, $a=\lfloor\log_2 n\rfloor$ and $x\in\mathbb F_p^\times$ of multiplicative order at least $n$. Write $Y_t(x)$ for the number of distinct sums of subsets of $1,x,\ldots,x^{t-1}$. Search for a nonzero polynomial $W$ with coefficients in $`\{-1,0,1\}`$, degree $m<a$, and $W(x^k)=0$ for any positive integer $k$ with $km\le\ln p/\ln a$. Equivalently, two distinct binary words agree at stride $k$ within $m+1$ positions. Choose the smallest such $m$, or put $m=a$ if there is none. Put $B=\max(8,m)$.

Let $\lambda=1.1762808182\ldots$ be the exterior root of $L=T^{10}+T^9-T^7-T^6-T^5-T^4-T^3+T+1$. Define $u_\tau(v)=\ln v/(\tau+\ln\ln v)$ for $\tau\ge8$, and $u_\infty(v)=\ln v$. At **every sufficiently large prime and every eligible multiplier**, simultaneously for $1\le t\le a$ and $8\le\tau\le\infty$,

~~~math
         Y_t(x)\ \ge\ 2\exp\!\left((t-1)\ln\lambda
               \left[\frac{u_\tau(10)}{u_\tau(B)}\right]^3\right).   \tag{1}
~~~

For example at $\tau=\infty$ the constant in the exponent is $(\ln10)^3\ln\lambda=1.98207334\ldots$ divided by $(\ln B)^3$. At $\tau=8$ it decays only as $(\ln\ln B/\ln B)^3$ for large $B$. The coefficient $\ln\lambda$ in (1) is **best possible for every one of these weights**, even after restricting to any prescribed density-one set of primes. The result gives an exponential rate independent of $p$ on each class $B\le B_0$. Proving a positive rate independent of $B_0$ remains open.

## The sharp comparison in characteristic zero

Let $\beta$ be a nontorsion algebraic unit and $H=\ln M(\beta)$. Submultiplicativity of the ordinary word counts gives $s(\beta)=\lim_{t\to\infty} t^{-1}\ln Y_t(\beta)$. The shared-digit bound and the largest-atom estimate give

~~~math
 Y_t(\beta)\ge 2e^{(t-1)s(\beta)},\qquad
 s(\beta)\ge I(H)=z\mathop{\rm arctanh}(z)-H
     \ge (1-e^{-2H})/2,\qquad z=\sqrt{1-e^{-2H}}.
~~~

Here $I$ increases strictly. The upper bound $s(\beta)\le H$ follows by counting lattice points in the conjugate-coordinate box of all words. At a positive Salem root $1<\theta<2$ equality holds. Indeed the real sets of binary sums start at zero, end at $(\theta^t-1)/(\theta-1)$, and have consecutive gaps at most one. Induction uses the union with the translate by $\theta^t$ and $\theta^t-(\theta^t-1)/(\theta-1)\le1$. This gives the matching lower rate. [Largest-atom and entropy estimate](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber) · [Shared-digit inequality](../../research/lehmer-mahler-measure/one-shared-digit-in-binary-subset-sums.md) · [Lattice upper bound](the-two-dilate-minimum-and-the-unrestricted-binary-growth-problem.md#why-taking-larger-primes-as-strides-recovers-the-infimum)

Let $b=\min_{k\ge1}[\mathbb Q(\beta^k):\mathbb Q]$ be the stable degree. Choose $j$ attaining the minimum, $E=\mathbb Q(\beta^j)$, $e=[\mathbb Q(\beta):E]$ and $\gamma=N_{\mathbb Q(\beta)/E}(\beta)$. Then $\gamma^j=\beta^{je}$, and every power of $\gamma$ generates $E$ since every power of $\beta^j$ does. The height power law gives $\ln M(\gamma)=H$. In particular we can apply the following height bounds to a unit of degree $b$ all of whose powers preserve degree. [Stable-degree descent](the-rational-degree-series-at-bounded-stable-degree.md)

We claim that

~~~math
      s(\beta)\,\left[\frac{u_\tau(\max(8,b))}{u_\tau(10)}\right]^3
                    \ge\ln\lambda.                                    \tag{2}
~~~

If $b\le9$ and $M(\gamma)\ge1.3$, use $(\ln8)^3 I(\ln1.3)>1.983>(\ln10)^3\ln\lambda$. For $v<10$ the ratio $u_\tau(v)/u_\tau(10)$ is at least its limit $\ln v/\ln10$. At $M(\gamma)<1.3$, Smyth's theorem excludes nonreciprocals. The small-degree census leaves just the degree-eight Salem polynomial $P_8=T^8-T^5-T^4-T^3+1$, up to reflection. Write $\theta_8=1.280638\ldots$ for its positive exterior root. The irreducible polynomial for $\gamma$ cannot be a power substitution, by degree stability. The unit $\beta$ lies on the rational multiplicative line of $\theta_8$ up to conjugation and torsion, since $\gamma^j=\beta^{je}$. In its real field $\theta_8$ is primitive modulo torsion. Otherwise, after choosing signs, it would be a proper power of a real unit in that field. This unit would have degree eight and measure at most $\sqrt{\theta_8}<7/6$, excluded by the degree census. The Salem line theorem for $\theta_8<\sqrt2$ gives $s(\beta)\ge\ln\theta_8$, and $(\ln8)^3\ln\theta_8>1.983$. [Boyd, Table 1](https://doi.org/10.1090/S0025-5718-1980-0583514-9) · [Smyth's nonreciprocal bound](https://doi.org/10.1112/blms/3.2.169) · [Salem line theorem](../../research/lehmer-mahler-measure/the-exact-binary-cutoff-on-a-salem-division-line.md)

For $10\le b\le55$ the exact stable-degree bound $s(\beta)\ge\ln\lambda$ gives (2), since $u_\tau$ increases. In higher degree a nonreciprocal $\gamma$ has measure above $1.3$ and is already covered by the atom bound. For the remaining even degrees $b\ge56$ the finite coefficient and tail estimates below give

~~~math
  s(\beta)\left[\frac{u_8(b)}{u_8(10)}\right]^3
       \ge \frac{1-e^{-2H}}{2}\left[\frac{u_8(b)}{u_8(10)}\right]^3
       >\frac{1.983}{(\ln10)^3}>\ln\lambda .
~~~

For $v>10$ the ratio $u_\tau(v)/u_\tau(10)$ increases with $\tau$, giving (2) for the entire range. [Sharp stable-degree binary bound through 55](a-56-position-collision-forces-sharp-binary-growth.md) · [Certificate of the numerical comparisons](verify_first_collision_weighted_binary_growth.py)

For the bounds from 56 through 8192 insert the certified heights $h_b$ from the confluent Vandermonde estimate in place of $H$. For each dyad $[v,2v]$ starting at $v=8192,16384,32768$ use the same determinant with multiplicity 11 at power one and multiplicity one at the first 30 primes. Evaluate the negative size term at $2v$, the field discriminant lower bound at $v$, and the increasing weight at $v$. For $b\ge65536$ Voutier gives $H>h=(\ln\ln b/\ln b)^3/4$. Here $h<0.02$ and $I(H)\ge h/(1+2h)>h/1.04$. After weighting, the remaining comparison increases with $\ln\ln b$ and the endpoint 65536 suffices. [Confluent determinant formula and bounds in degrees at least 56](a-confluent-determinant-bound-for-the-logarithmic-degree-weight.md#the-bounds-in-degrees-at-least-56) · [Voutier's effective theorem](https://arxiv.org/pdf/1211.3110#page=3) · [Reproducible interval checks](verify_first_collision_weighted_binary_growth.py)

## Transfer and optimality in the prime field

If the original width-$`a`$ words are all distinct then $Y_t=2^t$ and (1) holds even at its largest required rate, for $B=8$. Otherwise take a signed difference of two equal words, remove its initial monomial, and choose a monic irreducible factor $P$ reducing to zero at $x$. Its degree $d<a$, its constant coefficient has modulus one, and $M(P)\le\sqrt a$ by the coefficient square norm. Its roots are nontorsion because a cyclotomic polynomial of degree below $a$ has conductor at most $2a^2<n$ eventually. Let $\beta$ be such a root marked by its reduction to $x$. Every signed difference of ordinary words of width at most $a$ has the same vanishing at $\beta$ and at $x$. A nonzero resultant has absolute value at most $a^d M(P)^{a-1}<p$ and cannot be divisible by $p$. Thus $Y_t(x)=Y_t(\beta)$ for $t\le a$. [Short-width transfer](testing-binary-growth-on-one-growing-prime-stride.md#the-full-test-and-its-endpoint)

There is at least the original stride-one return in the search. For every tested $W$ of degree $m<a$, vanishing of $W(x^k)$ forces $W(\beta^k)=0$. Otherwise the nonzero integral norm of $W(\beta^k)$ is divisible by $p$. The logarithm of its absolute value is at most $d\ln a+kmH\le a\ln a+(\ln p)/2<\ln p$. Hence $b\le [\mathbb Q(\beta^k):\mathbb Q]\le m$. The increase of $u_\tau$ and (2) now prove (1). When $m\le55$, the stable-degree bound gives the additional unweighted estimate $Y_t(x)\ge 2\lambda^{t-1}$ throughout the prefix. This uses the same witness at any of the tested strides.

For sharpness take reductions of the fixed exterior root $\lambda$ at completely splitting primes. These primes have positive density, and deleting primes with a reduction of order below $\lceil\log_2p\rceil$ costs density zero by the resultant estimate for $L$ against $T^j-1$. For every sufficiently large remaining prime, $m=10$. The polynomial $L$ itself is a signed return, while every power of $\lambda$ has degree ten since it has a unique exterior conjugate. Thus the norm argument rules out smaller signed returns on every tested stride. At $t=a$ the normalized count $\ln(Y_a(x)/2)/(a-1)$ tends to $\ln\lambda$. This proves sharpness at the original width and on every density-one set of primes. [Splitting and the eligible-order estimate](the-two-dilate-minimum-and-the-unrestricted-binary-growth-problem.md#finite-calculation-at-a-fixed-stride)

## Higher powers of the weight on the original reciprocal class

Fix $\tau\ge8$, allowing $\tau=\infty$. Over all nontorsion reciprocal units of degree $d\ge8$ and a fixed real $r\ge3$ one has

~~~math
 \inf_\alpha u_\tau(d)^r s(\alpha)=
    \min\{u_\tau(8)^r\ln\theta_8,\ u_\tau(10)^r\ln\lambda\}.
~~~

Here $s(\alpha)$ denotes the binary growth rate as above. At degrees 8 and 10 the least rates are respectively $\ln\theta_8$ and $\ln\lambda$. For the octic, every other reciprocal of that degree up to reflection has measure at least $1.355$, hence $I(H)>\ln\theta_8$. Indeed Boyd's next primitive octic has measure above $1.359$, and a proper power substitution descends to a reciprocal in degree at most four with measure above $1.46$. For degree ten use the stable-degree theorem. At any ordinary degree $d>10$ whose stable degree is $b\ge12$, (2) gives the needed comparison with degree ten at exponent three, and $u_\tau(d)/u_\tau(10)>1$ extends it to every higher exponent. For smaller stable degrees the same conclusion follows from (2) when $b\ge10$, or directly from $s(\alpha)\ge\min(I(\ln1.3),\ln\theta_8)>\ln\lambda$ when $b\le9$. The two displayed values are realized by the indicated positive Salem roots. For the possible stable degree eleven the unit is nonreciprocal and the same $I(\ln1.3)$ bound applies. [Low-degree census](https://doi.org/10.1090/S0025-5718-1980-0583514-9) · [Numerical checks](verify_first_collision_weighted_binary_growth.py)

## The optimal tail coefficient in the measured collision degree

Set $F(v)=(\ln v/\ln\ln v)^3$ for $v\ge16$, and let $\mathcal D=\liminf_{d\to\infty}F(d)\ln M(\alpha)$ over nontorsion algebraic units of degree $d$. Louboutin's theorem gives $\mathcal D\ge9/4$. For the observable $m=m(p,x)$ defined solely by prime-field word collisions above, and for **any prescribed density-one set of primes** $\mathcal P$, one has the exact identity in the extended reals

~~~math
    \liminf_{\substack{p\in\mathcal P,\ p\to\infty,\ m(p,x)\to\infty
                       \\ \mathrm{ord}_p(x)\ge\lceil\log_2p\rceil}}
      F(m(p,x))\,\frac{\ln(Y_a(x)/2)}{a-1}
        =\mathcal D .
~~~

In particular the far tail in (1) also satisfies the stronger lower estimate $(9/4-o(1))(\ln\ln m/\ln m)^3$ per position. The error tends to zero as $p,m\to\infty$, uniformly for all eligible multipliers. The constant $9/4$ here is an unconditional lower bound for the unknown optimal coefficient. [Louboutin's bound as stated by Smyth, section 2.1](https://www.maths.ed.ac.uk/~chris/papers/Smyth240707.pdf#page=5) · [Earlier width-normalized arithmetic constant](../2026-12-12/the-dobrowolski-constant-in-long-ordinary-words-at-every-prime.md)

For the lower bound consider any sequence on which the expression stays bounded. Eventually the original row has a collision, and $s(\beta)\to0$ implies $H\to0$ by the atom bound. The stable norm has degree $b\to\infty$ because only finitely many polynomials of bounded degree have measure at most two. Since $b\le m$, the eventual increase of $F$ and $I(H)/H\to1$ give a lower limit at least $\mathcal D$. The argument gives the same lower estimate at every prefix $2\le t\le a$, with $a$ replaced by $t$ in the normalized count.

For the reverse inequality suppose $\mathcal D$ is finite. The relative norm descent above shows that the same lower limit is realized along a sequence of power-stable units $\beta$ in degrees $d\to\infty$. In fact the measure is preserved, the degree can only decrease, and the new degrees still tend to infinity. For each such unit there is a signed return of degree $O(d\ln(2d))$, with an absolute implied constant along the sequence. To see this, at $N\ge d$ the binary box bound gives $Y_N(\beta)\le (6N)^d M(\beta)^N$. In the real and complex embedding coordinates take a fundamental parallelepiped of the power-basis order. Both its coordinate radii and those of the word sums are at most $N\max(1,|\beta_i|)^N$. Thicken each word sum by that parallelepiped. The translates have disjoint interiors, their combined box has real lengths at most $4N\max(1,|\beta_i|)^N$ and complex disk radii at most $2N\max(1,|\beta_i|)^N$. The order covolume is at least $2^{-r_2}$ with $r_2$ complex pairs, giving the stated bound. Taking $N=\lceil10d\ln(2d)\rceil$ gives $Y_N<2^N$ for all sufficiently large $d$, since $H\to0$.

For each fixed source select eligible completely splitting primes in $\mathcal P$, arbitrarily large. At these primes $d\le m\le N$ eventually. The upper bound comes from the signed return at stride one, and the lower bound follows from the same norm transfer at every tested stride and the power stability of the source. For this transfer at a fixed source one can use $H\le(\ln a)/2$ and $d<a$ once $p$ is large enough. Since $Y_a(x)=Y_a(\beta)$ there, the normalized count approaches $s(\beta)\le H$. Now $F(N)/F(d)\to1$. Choosing the primes successively proves the claimed upper bound and explains why thinning by a density-zero set of primes cannot change it.
