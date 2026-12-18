# The number of multiple roots of a return in one finite-field coset

Let $p\ge5$ be prime, $n=\lceil\log_2p\rceil$, and $U,V$ independent fair binary polynomials on the first $n$ sites. Put $W=U-V$, let $R_x$ denote $W(x)=0$ in the original prime field, and let $Y_n(x)$ count the distinct binary sums there. Thus $\Pr(R_x)\ge1/Y_n(x)$. The estimates hold for every $x$.

Fix $1\le q\le n$, a multiplicity $t\ge1$, and $u\in\mathbb F_p^\times$. Let $S$ count the distinct roots of $T^q-u$ in the algebraic closure at which $W$ has multiplicity at least $t$, counting all $q$ when $W=0$. Set $m=\lfloor n/q\rfloor$. For an independent pair of fair binary polynomials $A,B$ on the first $m$ sites put

~~~math
 b=\Pr[(T-u)^t\mid A-B\pmod p].
~~~

This is the collision probability of the first $t$ Taylor coefficients at $u$. For $b<\eta\le1$, with $D(\eta\Vert b)=\eta\ln(\eta/b)+(1-\eta)\ln((1-\eta)/(1-b))$ interpreted continuously at one,

~~~math
 \Pr[S\ge\eta q\mid R_x]\le Y_n(x)\exp(-qD(\eta\Vert b)).
 \tag{1}
~~~

Writing $J$ for the number of Frobenius orbits in the coset, a second estimate, valid at every $0<\eta\le1$, is

~~~math
 \Pr[S\ge\eta q\mid R_x]\le Y_n(x)\,2^J b^{\eta q}.
 \tag{2}
~~~

In both bounds the high-multiplicity roots may change with the returning pair. A menu of cosets, periods and multiplicities is allowed by summing the right sides. The earlier adaptive cyclotomic test lifts complete rational root classes at doubly logarithmic word lengths. Here the word has full logarithmic length and the roots and jets are taken in the original finite field. [Earlier adaptive test](../2026-12-14/how-often-additive-returns-may-pass-different-cyclotomic-tests.md) · [Bounds from a common divisor of unsigned collisions](ordinary-subset-sums-from-the-cusps-of-the-unsigned-collision-gcd.md)

## Separation of the lanes and the two tail bounds

For any $r$ prescribed distinct roots $z_i$ of $T^q-u$, the probability that all $r$ have multiplicity at least $t$ is at most $b^r$. To prove it leave both words random on the positions $a+qj$ for $0\le a<r$, $0\le j<m$ and condition on all other digits. Write their random differences in the lanes as $W_a$. Vanishing to order $t$ at $z_i$ requires that the following expression take a prescribed value modulo $Z^t$ for each $i$,

~~~math
 \sum_{a\lt r} z_i^a(1+Z)^a W_a\big(u(1+Z)^q\big).
~~~

The Vandermonde matrix on $z_1,\ldots,z_r$ is invertible. Each factor $(1+Z)^a$ is a unit, and $u((1+Z)^q-1)$ is an invertible change of parameter modulo $Z^t$ since $p\nmid q$. Hence each of the $r$ independent lane differences must take a prescribed Taylor jet at $u$. The probability of a prescribed jet of a difference is at most its probability at zero, by Cauchy–Schwarz applied to the jet law of one word and its translate. This proves the claim even when a prescribed jet lies outside the prime field.

Consequently $\mathbb E\binom Sr\le\binom qr b^r$. For $v\ge0$, binomial expansion gives $\mathbb E(1+v)^S\le(1+bv)^q$. Optimizing Markov's inequality gives the exponent in (1). Alternatively the root set is Frobenius-invariant since $W,u$ are defined over the prime field. Each possible qualifying union of orbits has probability at most $b^{\eta q}$, and there are at most $2^J$ unions. Dividing both bounds by $\Pr(R_x)$ proves the conditional versions.

## Explicit values and bounds for the single-lane probability

At $u=1$ set $h=\lfloor(t+1)/2\rfloor$ and $k=\min(m,1+\lfloor h^2/2\rfloor)$. Then

~~~math
 b\le\min\left(2^{-k},\;4^{-m}\binom{2m}{m}\right).
 \tag{3}
~~~

For the first estimate one word on the first $k$ sites is determined by its jet. Indeed the difference of two such words has signed binomial moments of orders $0$ through $t-1$ vanishing modulo $p$. Each has absolute value at most $\binom{k}{j+1}\le\binom{n}{\lfloor n/2\rfloor}\le2^{n-1}<p$, so all vanish over the integers. Removing an initial monomial preserves the order of vanishing at one. A nonzero remaining word of degree $M\le h^2/2$ cannot have multiplicity $t$. For $M>0$ put $\cos\theta=1-2v/M$. The fourth power of $\sin(h\theta/2)/(h\sin(\theta/2))$ is a polynomial in $v$ of degree at most $2h-2<t$, equals one at $v=0$, and has total absolute weight on the integers $1\le v\le M$ at most $(M/h^2)^2\sum_{j\ge1}j^{-2}<1$. Testing the vanishing moments against this polynomial contradicts the constant coefficient of magnitude one. The constant polynomial case is immediate. Now condition on the other bits of one word and all bits of the other. For the second estimate the constant Taylor coefficient alone requires two independent binomial counts to agree. [Squared Fejér kernel argument in the earlier research](../2026-12-14/dissociated-power-positions-from-the-squared-cyclotomic-multiplicities-of-one-gcd.md#detecting-a-signed-word-by-its-first-moments) · [Borwein, Erdélyi and Kós on bounded-coefficient multiplicity](https://doi.org/10.4064/aa159-4-7)

For a complex coset $z_i^q=u$ with $|u|=1$, the fixed-root probability bound $2^{-kr}$ and the binomial tail with $b=2^{-k}$ persist. In the lane test replace its polynomial $A(T)$ by $A(uT)$, whose coefficients still have magnitude at most one and whose first occupied coefficient has magnitude one. Vanishing of its complex moments is exact. The same kernel comparison proves injectivity. This statement fixes the coset before sampling the pair.

At $u=2$ and $2\le q\le n$, each fair word on $m$ sites at base two has a distinct value modulo $p$, since $2^m<p$. Thus $b=2^{-m}$ for every $t\ge1$. This replaces the multiplicity requirement at unity by a single ordinary evaluation in this coset.

## Arbitrary periods and simple roots at every prime

There is an all-prime improvement of (1) for a fixed coset with $q$ comparable to $n$. It also works for any fixed list of $q$ distinct nonzero test points in the algebraic closure, with no coset assumption. If $S$ counts their simple zeros in $W$ and
~~~math
 j=\left\lfloor\min\big(\eta q/2,\eta^2 n/16\big)\right\rfloor\ge1,
~~~
then
~~~math
            \Pr[S\ge\eta q\mid R_x]\le Y_n(x)\,2^{-j}.
 \tag{7}
~~~
Thus a return may choose the rotation from all the nonzero original subset sums and the period from $\delta n\le q\le n$, even at primes splitting every tested group. If a fraction $\beta_x$ of returns has $\eta q$ simple roots in some such coset $T^q=u$, then $Y_n(x)^2\ge (\beta_x/n)2^{\lfloor n\min(\eta\delta/2,\eta^2/16)\rfloor}$. The second factor of $Y_n(x)$ pays for all possible parameters $u$. The same argument allows any menu of test sets counted before sampling a pair, at the cost of its cardinality.

For a prescribed set of $j$ tested roots, the probability of simultaneous vanishing is at most $c_K^j$ with $K=\lfloor n/j\rfloor$ and $c_K=4^{-K}\binom{2K}{K}\le1/\sqrt{K+1}$. Indeed write the vector of evaluations using its $n$ coefficient columns. Any $j$ consecutive columns are independent over the algebraic closure by the Vandermonde determinant, hence over the prime field. Apply Fourier inversion on the finite additive span of the columns to compute the probability that the difference vector vanishes. Each site contributes the nonnegative factor $\cos^2(\pi h/p)$, where the character takes the value $\exp(2\pi i h/p)$ there. Discard the fewer than $j$ terminal columns and apply Hölder with exponent $K$ to the $K$ consecutive blocks. On each block the $j$ character coordinates are independent uniform residues. The mean of $\cos^{2K}(\pi h/p)$ is exactly $c_K$, since $K\le n<p$ and all its nonconstant frequencies integrate to zero. Taking the indicated roots of the block integrals gives $c_K^j$. Its stated upper bound follows by induction on $K$ using $c_{K+1}/c_K=(2K+1)/(2K+2)$.

Factorial moments now give an unconditional upper bound $\binom qj c_K^j/\binom{\lceil\eta q\rceil}{j}$ for the event in (7). The binomial ratio is at most $(2/\eta)^j$, and $K+1> n/j\ge16/\eta^2$. Dividing by $\Pr(R_x)$ proves (7). For $t$-fold roots the prescribed-set bound improves to $c_{\lfloor n/(jt)\rfloor}^{jt}$ when $jt\le n$. Each $jt$ consecutive columns of the joint jet evaluation are independent, since a polynomial of degree below $jt$ vanishing to order $t$ at all $j$ nonzero points vanishes identically. This proof of (7) uses the full word even when the selected roots are sparse among the test points.

## Multiplicity detected only at finite precision

There is a version in auxiliary residue rings. Fix a period $q\le n$, an integer $t\ge1$, and pairwise coprime integers $M_l\ge2$. Over each ring $(\mathbb Z/M_l)[T]$ choose a monic factorization
~~~math
                         T^q-1=E_l U_l,\qquad (E_l,U_l)=(1),
~~~
and an integer $t_l\ge1$. Put $r=\min_l\deg E_l>0$. Let $\beta_x$ be the conditional probability, given the original return $R_x$, that $E_l^{t_l}$ divides $W$ modulo $M_l$ for all $l$. These auxiliary moduli may differ from the prime at which the subset sums are counted.

Set $h=\lfloor(t+1)/2\rfloor$. Choose an integer $1\le k\le\min(\lfloor n/q\rfloor,1+\lfloor h^2/2\rfloor)$ such that
~~~math
          \prod_{l:\,t_l>j} M_l>\binom{k}{j+1}
                 \qquad(0\le j<\min(t,k)).
~~~
Then the finite-precision data give $Y_n(x)\ge \beta_x 2^{kr}$. In particular a non-exponentially-small fraction suffices for exponential growth when $r$ is a positive fraction of $q$ and $k$ a positive fraction of $n/q$. Different auxiliary factors may detect the different Taylor coefficients.

To prove this, hold fixed the other word and all digits of one word except $a+qi$ with $0\le a<r$ and $0\le i<k$. Two successful selections give a difference of the form $\sum_{a<r} T^a B_a(T^q)$ with signed binary coefficients, divisible by all $E_l^{t_l}$ at their respective moduli. Put $B_a(1+Z)=\sum_j b_{aj}Z^j$ and $A_j(T)=\sum_{a<r}b_{aj}T^a$. In the ring modulo $M_l$ the difference is $\sum_j E_l^j U_l^j A_j(T)$. Reduction modulo $E_l$ forces $A_0=0$ coefficientwise because its degree is less than $\deg E_l$. Cancel $E_l$, which is monic and hence a nonzero divisor. Inductively, $U_l^j$ is invertible modulo $E_l$, so $A_j=0$ coefficientwise for every $j<t_l$. The signed integer coefficient $b_{aj}$ has magnitude at most $\binom{k}{j+1}$. The product of the available coprime moduli therefore forces exact integer vanishing through $j=t-1$, including the automatically zero coefficients above the degree. The multiplicity bound proved in (3) now gives $B_a=0$ in every lane. Thus at most one of the $2^{kr}$ selections can succeed. The unconditional probability of success is at most $2^{-kr}$. Dividing by $\Pr(R_x)\ge1/Y_n(x)$ proves the claim.

For example one may take a single auxiliary modulus, $E=T^q-1$, $U=1$, and precision $M>\max_{1\le i\le\min(t,k)}\binom{k}{i}$. This includes even auxiliary characteristic with $q$ even. The use of multiplicity is substantial: if $n/q\to\infty$ and $t$ is a sufficiently large fixed multiple of $\sqrt{n/q}$ rounded up, one can take $k=\lfloor n/q\rfloor$ even though $\deg E^t=qt=o(n)$. The hypothesis here concerns divisibility at the stated precision.

## Every positive root fraction at periods with few prime factors

Fix $0<\delta\le1$ and any nondecreasing function $A(n)\ge1$ with $A(n)=o(\ln\ln n)$. At a density-one set of primes the number $J_p(q)$ of Frobenius orbits in the $q$-th roots of unity satisfies

~~~math
 \max_{\delta n\le q\le n,\ \omega(q)\le A(n)}\frac{J_p(q)}q=o(1),
 \tag{4}
~~~

where $\omega$ counts distinct prime factors and an empty maximum is zero. In consequence, for every fixed $\eta>0$, if a fraction $\beta_x$ of the ordered equal pairs has at least $\eta q$ distinct zeros among the $q$-th roots at **some** period in (4), then

~~~math
 Y_n(x)\ge\beta_x\exp\big((\eta\delta\ln2-o(1))n\big).
 \tag{5}
~~~

The period and roots may depend on the individual return. Formula (2) with $t=1$ and $b\le1/2$, summed over at most $n$ periods, gives (5). A subexponential support therefore forces an exponentially small conditional fraction passing this collection of simple-root tests. There is no requirement to have one common factor of all the returns.

To prove (4) fix $\epsilon>0$ and an integer $H>2/\epsilon$. Orbits of size greater than $H$ contribute at most $q/(H+1)$ to $J_p(q)$. If $J_p(q)\ge\epsilon q$, at least $\epsilon q/2$ elements are fixed by the $L$-th power of Frobenius, where $`L=\mathop{\mathrm{lcm}}(1,\ldots,H)`$. Then

~~~math
 m'=\gcd(q,p^L-1)\ge\epsilon q/2,\qquad\omega(m')\le A(n).
~~~

For primes $X/2<p\le X$ this puts $m'$ between two positive constant multiples of $\ln X$. Write $N=\lceil 2\log_2 X\rceil$ and $K=\lfloor A(N)\rfloor$. The Hardy–Ramanujan upper bound for the number of integers up to $N$ with exactly $j$ distinct prime factors is at most a constant times $(N/\ln N)(\ln\ln N+C)^{j-1}/(j-1)!$. Since $K=o(\ln\ln N)$, the sum of these last factorial ratios through $K$ is $\exp(o(\ln\ln N))$, by Stirling's inequality. There are therefore at most $N(\ln N)^{-1+o(1)}$ candidate moduli. [Hardy–Ramanujan inequality, Ford, Corollary 1.14](https://ford126.web.illinois.edu/Anatomy_lectnotes.pdf#page=21)

For each candidate, $p\bmod m'$ lies in at most $(2L)^K$ invertible residue classes. This follows from cyclicity of the unit group at odd prime powers and its decomposition into at most two cyclic factors at powers of two, one of order at most two. Also $\varphi(m')\ge m'/2^K$. Brun–Titchmarsh bounds the prime count per candidate by $O_{\epsilon,\delta}((4L)^K X/(\ln X)^2)$. As $(4L)^K=(\ln N)^{o(1)}$, the exception count on the dyadic interval is at most $(X/\ln X)(\ln N)^{-1+o(1)}$. Summing dyadic prime intervals gives density zero for each fixed $\epsilon$. A diagonal choice of cutoffs for $\epsilon=1/j$ gives (4) on a single density-one set. [Brun–Titchmarsh inequality](https://encyclopediaofmath.org/wiki/Brun-Titchmarsh_theorem)

The lower bound (5) still needs information about the zeros of typical returning pairs. The following strengthening lets the rotation be chosen after seeing the whole difference.

## A separate rotation for every returning pair

In (5) each pair may select **any** coset of the $q$-th roots of unity in the algebraic closure of the original prime field. The same inequality holds at **every** prime if one counts complex roots of the integer difference $W$ in any such coset. For complex roots all periods $\delta n\le q\le n$ are permitted with no restriction on their prime factors. These assertions hold for simple roots and hence for higher multiplicities as well.

First fix the field, $q$, a primitive $q$-th root $\zeta$, and a set $I$ of $r\ge1$ indices modulo $q$. The probability that **some** nonzero $v$ has $W(v\zeta^i)=0$ for every $i\in I$ is at most

~~~math
                  2^{-mr}+nr\,2^{1-r}.
 \tag{6}
~~~

To prove it write $W(T)=\sum_{a<q}T^a D_a(T^q)$ in disjoint lanes, each of length $m$ or $m+1$. Condition on the lanes with $a\ge r$. Vandermonde inversion at the distinct points $\zeta^i$, $i\in I$, yields constants $c_{ah}$ and forces, for $0\le a<r$,

~~~math
 F_a(v)=v^a D_a(v^q)+\sum_{h=r}^{q-1} c_{ah} v^h D_h(v^q)=0.
~~~

If all the first $r$ lane polynomials are identically zero their joint probability is at most $2^{-mr}$. Otherwise sum over the choices of an $a<r$ with $D_a\ne0$, exposing that whole lane. This makes $F_a$ a fixed nonzero polynomial of degree below $n$, since its $a$-th residue class of exponents cannot cancel. There are fewer than $n$ possible nonzero roots $v$. For each choice the remaining $r-1$ independent readings $D_j(v^q)$ have prescribed values. Each atom is at most $1/2$ by conditioning on all but one fair bit of that lane. This proves (6) without enumerating field elements or assuming a bound on the height of the rotation.

The possible index sets arising from highly occupied cosets admit a short count. Exclude $W=0$ for the moment, and set $B=\lceil1/(\eta\delta)\rceil$, $M=B!$. For a coset $v\mu_q$ containing $r\ge\eta q$ roots of $W$, put $u=v^q$. Conjugation over the base field sends this coset to the cosets over all conjugates of $u$. They are distinct and disjoint. Since $W$ is defined over the base field, each contains at least $r$ roots. Thus the degree of $u$ over the base field is at most $(n-1)/r\le B$. In characteristic zero the parameters are algebraic because at least one point of the coset is a root of $W$. Every automorphism of the algebraic closure over the base field has $M$-th power fixing $u$.

In the original finite field use the $M$-th power of Frobenius. Its index permutation is $i\mapsto p^M i+c\bmod q$ for some $c\bmod q$. The index set of all roots of $W$ in the coset is invariant. Uniformly in $c$ the number of cycles is $o(q)$ on the density-one set supplied by the proof of (4), with $L$ there replaced by $`M\mathop{\mathrm{lcm}}(1,\ldots,H)`$. Indeed the number of indices fixed by the $j$-th iterate of an affine permutation $i\mapsto di+c$ is at most $\gcd(q,d^j-1)$, by solving one linear congruence. Thus the same large-divisor obstruction and its density estimate apply.

Over the rationals choose a unit $d\bmod q$ that is a primitive root at every odd prime-power factor of $q$ and is $5$ at the two-part. For each fixed $j\ge1$ there is a uniform bound

~~~math
 \gcd(q,d^j-1)\le 2^{2+v_2(j)}\prod_{\ell\ {\rm odd\ prime},\ \ell-1\mid j}\ell^{1+v_\ell(j)} .
~~~

For odd $\ell$ this follows from the order $\varphi(\ell^b)$ at each prime-power divisor $\ell^b$. At two use $v_2(5^j-1)=2+v_2(j)$. Extend the automorphism $\zeta\mapsto\zeta^d$ of the cyclotomic field to the algebraic closure of the rationals. Its $M$-th power fixes $u$ and induces $i\mapsto d^M i+c$ on the coset. Uniformly in $c$ this permutation has $o(q)$ cycles as $q\to\infty$. For each fixed $H$, all cycles of length at most $H$ contain together at most $`\gcd(q,d^{M\mathop{\mathrm{lcm}}(1,\ldots,H)}-1)=O_{H,M}(1)`$ points. The longer cycles number at most $q/(H+1)$. Taking $H$ arbitrarily large proves the assertion.

In either field there are at most $q$ choices of $c$ and at most $2^{o(q)}$ unions of its cycles. Apply (6) to every such union of size at least $\eta q$. The polynomial factors in $n$ from (6) and from the union over $c,q$ cost $\exp(o(n))$. The zero difference, of probability $2^{-n}$, obeys the same combined upper estimate. Division by $\Pr(R_x)$ proves (5) with the adaptive rotations. The missing step for the full subset-sum question is to force such an occupied coset, or obtain growth from the returns that lack one.
