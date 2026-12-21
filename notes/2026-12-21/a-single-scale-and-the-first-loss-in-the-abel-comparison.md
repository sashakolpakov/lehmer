# A single scale and the first loss in the Abel comparison

## A finite experiment

For a prime $p$ of bit length $n$ and a multiplier $x$ of order greater than $p^{1/3}$, set

~~~math
 \begin{aligned}
       v&=\lfloor\ln n\rfloor,\qquad T=\ln v,\qquad u=(\ln2)/68,
       \\ S_l(y)&=\left\{\sum_{i=0}^{l-1}\epsilon_i y^i:
                                  \epsilon_i\in\{0,1\}\right\},
       \\ b_l(y)&=\min\left(1,\frac{\ln|S_l(y)|}{ul}\right).
 \end{aligned}
~~~

Use the pairs of consecutive primes $(r,q)=(2,3),(5,7),(11,13),\ldots$. All sums indexed by $r$ below run over **first** members. Take $W=\lfloor n/v\rfloor$ for an experiment at every prime. We will also give the result for $W=n$ with a specified exceptional set.

Form a step function $D_{p,x}$ by placing the pairs in order on consecutive intervals $I_r$ of length $2\ln r$, starting at zero. Put

~~~math
         D_{p,x}(t)=
          \begin{cases}
             b_W(x^r)-b_v(x^{q^2})& t\in I_r,\ q\le v,
             \\ 0& t\in I_r,\ q>v .
          \end{cases}
~~~

The endpoints may be assigned either way. Compare the sharp average through $T$ with the exponential average at the **same** scale,

~~~math
      J_{p,x}=\int_0^\infty
          \left(\mathbf1_{\{y\le1\}}-e^{-y}\right)D_{p,x}(Ty)\,dy,
            \qquad J_n=\max_{p,x}J_{p,x}.                             \tag{1}
~~~

The integral is a finite sum. We take the signed difference in the displayed order. Relative to the [comparison with two successive limits](an-exact-abel-extremum-and-its-sharp-cutoff-for-paired-prime-strides.md#the-reverse-implication-and-the-optimal-signed-bound), the cutoff now grows with the bit length. Integrating the weights over the prime intervals makes their lengths agree exactly with the degree costs in the proof. This matters for the first error term.

## The bound and the remaining question

Put

~~~math
 \begin{aligned}
    a&=\ln\frac{1+\sqrt{1+8/\mathrm e}}{2},\qquad
       \kappa=1-e^{-a}=2e^{-1-2a},
    \\ V&=1-a+2/\mathrm e-e^{-a}-e^{-1-2a}
                     =0.5001402645\ldots .
 \end{aligned}
~~~

For a nontorsion algebraic unit $\theta$ write $H(\theta)=\ln M(\theta)$, $d(\theta)=[\mathbb Q(\theta):\mathbb Q]$, and $s_\theta=\min(1,H(\theta)/u)$. Let $\lambda=\inf_\theta s_\theta$.

**Theorem.** As $n\to\infty$ one has

~~~math
        \boxed{\displaystyle \lim_{n\to\infty}J_n=V(1-\lambda).}      \tag{2}
~~~

More precisely, if

~~~math
   E(T)=\inf_\theta\left(
          V s_\theta+\kappa\frac{\ln d(\theta)}{T}
                      +\frac{1}{6s_\theta^2T^2}\right),
~~~

then

~~~math
           \boxed{\displaystyle V-J_n=(1+o(1))E(T).}                  \tag{3}
~~~

In particular, unconditionally,

~~~math
       J_n\le V-(c_0-o(1))T^{-2/3},\qquad
       c_0=\min_{z>0}\left(Vz+\frac{1}{6z^2}\right)
                          =\frac{3^{2/3}}2 V^{2/3}.                   \tag{4}
~~~

The same results hold for $W=n$ outside at most $2^{n/34+o(n)}$ specified primes at each bit length. The lower constructions work even after deleting a further $2^{(1-\epsilon)n}$ primes for any fixed $\epsilon>0$.

By the [ordinary binary growth criterion](the-time-to-recover-the-additive-energy-of-ordinary-subset-sums.md#the-two-directions-of-the-abel-test), **a fixed saving below $V$ along any unbounded sequence of bit lengths** is equivalent to uniform exponential growth of the ordinary subset sums at every sufficiently large prime and every multiplier of order at least $n$. The bound $J_n\le 1/2+o(1)$ would suffice. The saving proved in (4) tends to zero.

There is an intermediate benchmark. A strict increase in the coefficient $c_0$ valid at all sufficiently large bit lengths is equivalent to $H(\theta)\gg1/(\ln d(\theta))^2$ for all nontorsion units. We prove this at the end.

## A common estimate for all readings

For a unit $\alpha$ write $e_j(\alpha)=[\mathbb Q(\alpha):\mathbb Q(\alpha^j)]$. Then $H(\alpha^j)=jH(\alpha)/e_j(\alpha)$. Write $c(H)=\min(1,H/u)$.

We use the [simultaneous lift and native bounds (4) and (5)](an-exact-abel-extremum-and-its-sharp-cutoff-for-paired-prime-strides.md#a-simultaneous-lift-at-every-prime). The [prime number theorem](https://alexkontorovich.github.io/PrimeNumberTheoremAnd/blueprint/corollaries-chapter.html) gives $2\sum_{r\le X}\ln r\sim X$, since the alternating sum of successive log primes is $O(\ln X)$. Also $q/r\to1$. Thus for $t\in I_r$ tending to infinity both $r/t$ and $q/t$ tend to one.

If some interval meeting $(0,T)$ in positive length has positive difference, choose its pair $(r_0,q_0)$. We have $q_0=O(T)$. The short reading below one supplies a lift $\alpha$ of $x$ with

~~~math
       d=d(\alpha)\le q_0^2 v/40,\qquad H=H(\alpha)\lt u .
~~~

For every $q\le v$ we have

~~~math
 \begin{aligned}
   b_v(x^{q^2})&\ge c(H(\alpha^{q^2})),
   \\ b_W(x^r)&= c(H(\alpha^r))+O\left(\frac{d\ln(5W)}{uW}\right).
 \end{aligned}                                                       \tag{5}
~~~

The upper bound for a short reading also holds with error $d\ln(5v)/(uv)$, useful when constructing examples of smaller degree. Indeed at $\alpha^j$ any nonzero binary difference of length $l$ has log absolute norm at most $d\ln l+jlH$ in the field of $\alpha$. This is below $\ln p$ for $l=v,j=q^2$ and for $l=\lfloor n/v\rfloor,j=r$, since $v^3=o(n)$ and $u<\ln2$. Thus the counts transfer exactly at these lengths and the native bounds apply.

For $W=n$ we specify a single exclusion. Use all minimal polynomials of nontorsion units with degree $\le v^3$ and $H\le u$, and all first primes $r\le v$. There are $\exp(O(v^6))=2^{o(n)}$ choices by the coefficient bound $2^{v^3}e^u$. For each choice follow the native binary counts at $\alpha^r$ until length $n$ or until the count exceeds $2^{n/68}$. Choose one word per sum there and exclude all prime divisors of the norms of nonzero pair differences. Each log norm is $O(v^3\ln n+vn)$ and there are at most $4\cdot 2^{n/34}$ pairs per choice. This proves the exclusion count. Padding the stopped words proves exact transfer of clipped readings at all remaining primes, giving (5) also in this row. In both rows the long-reading error is $o(1/T)$.

Independently of a lift, every tested reading is at least $\lambda$ by the [finite inverse bound](../2026-12-19/the-original-binary-count-at-the-one-in-sixty-eight-cutoff.md#a-bound-at-every-prime) and the order requirement. Thus without a positive difference before the cutoff, $J_{p,x}\le(1-\lambda)/\mathrm e$.

## The degree left after taking powers

Suppose there is a positive difference before the cutoff and use the resulting lift. Put $s=H/u\in(0,1)$. On the $y$ axis, take unions of the intervals $I_r/T$ according to the following rules, using only $q\le v$.

* Before $1$, put a cell in $F$ if $e_{q^2}(\alpha)>q$, and in $P$ if $1<e_{q^2}(\alpha)\le q$.
* After $1$, put a cell in $G$ if $e_r(\alpha)>1$.

Split a cell meeting both sides at $1$, applying each rule to its own part. Write $|F|,|P|,|G|$ for lengths. There is a power $\eta$ of $\alpha$ with $H(\eta)=H$ and degree $d_0$ such that

~~~math
         |F|+\tfrac12|P|+\tfrac12|G|
                \le 1-\frac{\ln d_0}{T}
                                 +O\left(\frac{\ln T}{T}\right).       \tag{6}
~~~

We give the details, since using just the degree of $\alpha$ would lose the middle term of (3).

Say that a prime $\ell$ gives a full drop at $\gamma$ if $e_\ell(\gamma)=\ell$. Replacing $\gamma$ by $\gamma^\ell$ in that case divides its degree by $\ell$ and preserves its log measure. It preserves every $e_j$ for $j$ coprime to $\ell$, by the [coprime rotation argument following (15)](an-exact-abel-extremum-and-its-sharp-cutoff-for-paired-prime-strides.md#how-many-positive-differences-can-coexist).

Recall also the norm argument there. For $1<e_\ell(\gamma)<\ell$, the relative norm and Bézout produce an $\ell$-th root of $\gamma^\ell$ in $\mathbb Q(\gamma^\ell)$, so $\mathbb Q(\gamma)$ contains the $\ell$-th roots of unity. For odd $q$, if $e_q(\gamma)<q$, the next degree $e_q(\gamma^q)$ cannot be $q$. Indeed $\gamma^q=y^q$ with $y\in\mathbb Q(\gamma^q)$, also when $e_q(\gamma)=1$. If the next degree were $q$, taking norms down to $\mathbb Q(\gamma^{q^2})$ would give a $q$-th root of $\gamma^{q^2}$ there, contradicting irreducibility of $X^q-\gamma^{q^2}$. If both degrees were strictly between one and $q$, the intermediate field would also contain all $q$-th roots of unity, hence $\gamma$, a contradiction.

For every pair in $F$ remove the first full factor $q$, which is forced by $e_{q^2}>q$. Remove a second one if available. If only one was removed, the remaining field contains the $q$-th roots of unity. For $P$ remove one full factor if available. Otherwise the first or second degree is strictly between one and $q$, again providing the roots of unity. For $G$ remove a full factor $r$ if available and otherwise use the same roots-of-unity conclusion. The coprimality property preserves these tests at all other primes, including the tests at their squares. This yields $\eta$. The primes on the two sides of a split cell are distinct.

For clarity, the following estimate applies to every **nontorsion algebraic unit** of log measure at most $u$ and degree at most $v^3$. The sum of $\ln\ell$ over primes for which its field contains the $\ell$-th roots of unity is $O(\ln T)$. Indeed let $k$ be the degree of the cyclotomic subfield generated by these roots. The [relative discriminant estimate (3)](../2026-12-20/the-discriminant-of-the-original-polynomial-at-every-slow-multiplier.md#the-relative-estimate-and-the-index) gives $\ln(v^3)\gg k^{1/3}\ln k$ for large $k$. The root discriminant of this subfield is at most $k$, so the hypothesis of that estimate holds, and the relative discriminant defect is at most the log of the relative degree. Thus $\ln k=O(\ln T)$. The degree $k$ is the product of $\ell-1$ over these primes, and $\ln\ell\le2\ln(\ell-1)$ for $\ell\ge3$.

Consequently the full factors removed have total log at least

~~~math
         T\left(|F|+\tfrac12|P|+\tfrac12|G|\right)-O(\ln T).
~~~

Here a complete interval has length $2\ln r/T$, $q>r$, and incomplete intervals only lower the length charged. The total log removed equals $\ln d-\ln d_0$, with $\ln d\le T+O(\ln T)$. This proves (6).

## The optimal two intervals

Set $f(y)=1-e^{-y}$ on $[0,1]$ and $g(y)=e^{-y}$ on $(1,\infty)$. Define

~~~math
          L(F,G)=\int_F f+\int_G g .
~~~

The maximum of $L$ for $|F|+|G|/2\le1$ occurs at

~~~math
                 F_*=[a,1],\qquad G_*=(1,1+2a].
~~~

Indeed $f(a)=\kappa$ and $g(1+2a)=\kappa/2$. To maximize $L-\kappa(|F|+|G|/2)$ one takes exactly the positive parts of $f-\kappa$ and $g-\kappa/2$, and the resulting lengths use exactly one. Integration gives $V$. The inequality with the unused terms kept is

~~~math
 \begin{aligned}
    V-L(F,G)
       &\ge \kappa\left(1-|F|-\tfrac12|G|\right)
                     +\int_{F\cap[0,a]}(\kappa-f(y))\,dy
       \\ &\ge \kappa\frac{\ln d_0}{T}+\tfrac12\kappa |P|
            +\int_{F\cap[0,a]}(\kappa-f(y))\,dy
                       -O\left(\frac{\ln T}{T}\right).
 \end{aligned}                                                       \tag{7}
~~~

For a rational check that $V>1/2$, take the admissible choice $a=2/5$ in the two intervals instead of the optimizer. Its value is $3/5+2/\mathrm e-e^{-2/5}-e^{-9/5}$. Writing $p_j(t)=\sum_{i=0}^j(-t)^i/i!$, Taylor's remainder gives a lower bound

~~~math
    3/5+2p_{11}(1)-p_{12}(2/5)-p_{12}(9/5)
         =\frac{8355457997278049}{16706250000000000}>0.50013 .
~~~

In particular $V>1/\mathrm e$.

Take $`r_*`$ to be the first prime of the pair at $t=T$, choosing the pair on the right in case of a tie. Let $`b=\min(1,r_*s)`$. Up to the long-reading error in (5), the contribution before one is at most $b-s$ on $F$ and at most zero elsewhere. Indeed $e_{q^2}\le q$ implies $H(\alpha^{q^2})\ge qH>rH$. After one the reversed difference is at most $1-s$ on $G$ and at most $1-b$ elsewhere, since outside $G$ the first reading is at least $\min(1,rs)$ for tested pairs. Thus

~~~math
       J_{p,x}\le(b-s)L(F,G)+(1-b)/\mathrm e+o(1/T).                 \tag{8}
~~~

Combining (7) and (8) gives $J_{p,x}\le(1-\lambda)V+o(1)$ since $s\ge\lambda$. This proves the upper half of (2).

## The initial negative contribution

Consider any sequence with $J_{p,x}\to V$. By (7) and (8), $s\to0$, $b\to1$ and $\ln d_0=o(T)$. Put

~~~math
       h_r(s)=\min(1,q^2s)-\min(1,rs)\ge0 .
~~~

On the part before one outside $F\cup P$, (5) improves the bound zero on the difference to $-h_r(s)+o(1/T)$, since $e_{q^2}=1$. Write $r(y)$ for the index at $t=Ty$. For some small fixed $c>0$, we therefore have

~~~math
 \begin{aligned}
    V-J_{p,x}\ \ge\ & Vs+(1-b)(V-1/\mathrm e)
                   +(b-s)\kappa\frac{\ln d_0}{T}
               \\ &+\int_0^c f(y)h_{r(y)}(s)\,dy
                    -O\left(\frac{\ln T}{T}\right).
 \end{aligned}                                                       \tag{9}
~~~

To check the integral on the entire initial interval, take $c<a$ with $f(c)<\kappa/8$. On $P$ the unused term $(b-s)\kappa/2$ per unit length in (7) pays for $f h_r$. On $F$ the corresponding term is $(b-s)(\kappa-f)$ and suffices too, since $b-s\to1$. This accounts for every point of $[0,c]$.

In fact $Ts\to\infty$. Otherwise take a subsequence with $Ts$ bounded, and bounded below away from zero by $b\to1$ and $`r_*\sim T`$. On some fixed $[c',2c']\subset(0,c)$ we would have $rs\le1/2$ and $q^2s\ge1$ for all large indices. This gives a fixed positive contribution in (9), a contradiction.

Whenever $s\to0$ and $Ts\to\infty$, we have

~~~math
             \int_0^c f(y)h_{r(y)}(s)\,dy
                       =\frac{1+o(1)}{6s^2T^2}.                      \tag{10}
~~~

Only cells with $r<1/s$ contribute, all contained in $y\le 2/(Ts)$ eventually. Substitute $z=sTy$. For each fixed $z>0$ in this range of integration, $s r(y)\to z$, $s q(y)^2\to\infty$ and $sT f(y)\to z$, with $q(y)$ denoting the second prime. The integrand after multiplying by $s^2T^2$ is bounded by $z$ on $[0,2]$. Its limit integrates to $`\int_0^1 z(1-z)\,dz=1/6`$.

Since $s+1/(s^2T^2)\gg T^{-2/3}$, the error $O(\ln T/T)$ is negligible. Using the unit $\eta$ from (6) in the infimum, we obtain

~~~math
         V-J_{p,x}\ge (1-o(1))
             \left(Vs+\kappa\frac{\ln d_0}{T}
                               +\frac{1}{6s^2T^2}\right)
                     \ge (1-o(1))E(T).                               \tag{11}
~~~

## Primes for units of varying degree

The lower construction will produce a nontorsion unit $\alpha$ of log measure below $u$ and degree $D\le v/T^8$. We require an actual reduction $x$ of order greater than $p^{1/3}$ at an $n$-bit prime. We give the uniformity argument because the degree of the unit grows with the cutoff.

Let $K=\mathbb Q(\alpha)$, $\Delta=|\mathop{\mathrm{disc}}K|$ and $X=2^n$. Hadamard on the power basis gives $\Delta\le D^D e^{2DH(\alpha)}$, whence

~~~math
               \ln(\Delta D^D)=O(D\ln(2D))=o(v).
~~~

Apply [Thorner and Zaman, Theorem 1.1 and (1.4)](https://arxiv.org/pdf/1803.02823#page=2) to the identity extension $K/K$. At $X$ and $X/2$ both relative error exponentials tend uniformly to zero since $\ln X\asymp n=\exp(v+O(1))$. If an exceptional real zero $\beta$ occurs, their quoted Stark bound gives $1-\beta\ge\exp(-o(v))$. Hence $(1-\beta)\ln X\to\infty$ and the exceptional logarithmic integral is negligible too. Subtraction gives $(1+o(1))X/(2\ln X)$ prime ideals in the interval. At most $O(D\sqrt X)$ have residue degree above one.

A prime ideal of small order must divide one of the nonzero $\alpha^i-1$ for $1\le i\le X^{1/3}$. The sum of the log absolute norms is $O(DX^{1/3}+X^{2/3})$ by the bound $D\ln2+iH(\alpha)$ for each. The exceptional primes from (5), and any further $X^{1-\epsilon}$ primes, remove at most $D$ ideals each. This leaves $\gg X/(D\ln X)$ distinct rational primes with the desired reduction. This argument does not require any disjointness from cyclotomic fields.

## Building the two intervals with one multiplier

Start with any sequence of nontorsion units $\theta$ of degrees $D_0$ and rates $s=H(\theta)/u$ with

~~~math
         \ln D_0=o(T),\qquad 0\lt s<1,\qquad Ts\to\infty .               \tag{12}
~~~

Fixed units of sufficiently small measure are allowed. We show how to attain (2) and the reverse of (11).

Put $\delta=(\ln D_0+12\ln T)/T$. Select all complete cells $I_r/T$ inside each of

~~~math
             [a+\delta,1]\qquad\text{and}\qquad(1,1+2a].
~~~

Let $m$ be the product of $q^2$ for the first selection and of $r$ for the second. Every prime used has size comparable to $T$, so $m$ is odd for large $T$. By the cell lengths,

~~~math
             \ln m\le T(1-\delta)+O(1).
~~~

Indeed in the first selection the extra cost is $2\sum\ln(q/r)=O(1)$ by telescoping the increases of log primes in an interval $[c_1T,c_2T]$ with fixed $0<c_1<c_2$. This ensures $mD_0\le v/T^8$. Write $F',G'$ for the selected unions. Only $O(\ln T/T)$ length is lost to rounding at their endpoints, and $f(a)=\kappa$, giving

~~~math
      L(F',G')=V-\kappa\frac{\ln D_0}{T}
                         +O\left(\delta^2+\frac{\ln T}{T}\right).           \tag{13}
~~~

Here $L(F',G')$ is the integral from (7).

We need a unit $\gamma$ of degree at most $D_0$ such that $s'=H(\gamma)/u=s(1+O(1/T))$, $s'\le s$, and $X^m-\gamma$ is irreducible over $\mathbb Q(\gamma)$. We also require $e_\ell(\gamma)<\ell$ at every prime $\ell$.

First remove all full drops from $\theta$ by taking powers until none remain. The log measure stays unchanged and the degree decreases at every step. Call the result $\xi$. If $X^m-\xi$ is irreducible over its field, take $\gamma=\xi$.

Otherwise $\xi$ is an $\ell$-th power in its field for some prime $\ell\mid m$. To see this, adjoin successive prime radicals in any factorization of $m$, with repetitions. At the first failure let $\zeta$ be the current root, of odd degree $j$ over $\mathbb Q(\xi)$ with $\zeta^j=\xi$. The prime binomial $X^\ell-\zeta$ has a proper factor. The product of the roots of that factor and Bézout give $\zeta=y^\ell$ in the current field. Taking the norm to $\mathbb Q(\xi)$ gives $\xi=N(y)^\ell$ since $j$ is odd. Such a root generates the field of $\xi$ and has log measure $H(\xi)/\ell$.

Choose a unit $\theta_0$ minimizing positive log measure through degree $D_0$, with least degree in a tie. All its positive powers generate its field and all its radicals have full degree by the [minimality argument for powers and radicals](two-fixed-intervals-for-alternating-growth-at-consecutive-powers.md#how-a-vanishing-infimum-produces-alternation). Put $K_0=H(\xi)/H(\theta_0)\ge\ell$ and let $l$ be the smallest prime factor of $m$. Take the smallest power of two $b>K_0/l$ and set

~~~math
                    k=b\lfloor K_0/b\rfloor .
~~~

The factor $\lfloor K_0/b\rfloor$ lies between one and $l-1$ for large $T$. Thus $(k,m)=1$ and $0\le K_0-k< b\le2K_0/l$. Taking $\gamma=\theta_0^k$ gives the required approximation since $l\gg T$. The binomial for $\gamma$ is irreducible because adjoining its $m$-th root gives an $m$-th root of $\theta_0$ by Bézout.

Now take $\alpha^m=\gamma$. It has degree $m d(\gamma)\le v/T^8$ and $H(\alpha)=H(\gamma)$. For $j\ge1$ and $g_j=\gcd(j,m)$,

~~~math
             H(\alpha^j)=H(\gamma^{j/g_j}).                          \tag{14}
~~~

Indeed $\alpha^j$ satisfies $X^{m/g_j}-\gamma^{j/g_j}$, irreducible over $\mathbb Q(\gamma)$ since it generates the same extension there as $\alpha^{g_j}$. This follows by Bézout and the full degree $m$ of $\alpha$. The same binomial is therefore irreducible over the smaller field generated by its constant term. Computing the log measure proves (14).

Take one of the prime reductions from the preceding section. Both readings in every tested pair have error $O(T^{-7})$ from their clipped heights by (5) and the degree bound. For the unit $\gamma$, all primes at which $e_\ell(\gamma)>1$ require roots of unity in its field because it has no full drops. Likewise if $e_{q^2}(\gamma)>1$ with $e_q(\gamma)=1$, the norm argument preceding (6) forces the $q$-th roots of unity there. The total length in $y$ of all affected cells is $O(\ln T/T)$ by the cyclotomic estimate, since $\ln r\le\ln q$.

Outside these cells (14) gives the following values up to the stated reading errors.

* On $F'$ the two readings are $1,s'$.
* On $G'$ they are $s',1$.
* On every other tested cell they are $\min(1,rs')$ and $\min(1,q^2s')$.

Here $Ts'\to\infty$ gives saturation for the large readings in the first two cases. In the last case only an initial interval $y\le 2/(Ts')$ can have a nonzero difference. The signs there are negative and this interval lies entirely before $F'$ for large $T$. Consequently

~~~math
      J_{p,x}=(1-s') L(F',G')
             -\int_0^c f(y) h_{r(y)}(s')\,dy
                           +O\left(\frac{\ln T}{T}\right).             \tag{15}
~~~

This exhibits the loss from the initial interval in (9) on the constructing inputs themselves.

## Finishing the asymptotic formula

For a fixed unit with $s<1$, the integral in (15) tends to zero, since only finitely many pairs can contribute. Taking these fixed $s$ down to $\lambda$ proves the lower bound in (2) if $\lambda<1$. If $\lambda=1$, all tested readings equal one, proving (2) as well.

By taking fixed units in the infimum and using $E(T)\ge V\lambda$ we see that $E(T)\to V\lambda$. Hence (3) follows from (2) when $\lambda>0$.

Suppose $\lambda=0$. By (2) the maximizing inputs satisfy the hypothesis of (11). On the other hand, for each $T$ choose a unit with objective in $E(T)$ at most $E(T)+1/T$. Its three nonnegative terms all tend to zero, so it satisfies (12) and $s\to0$. Use it in (15) and apply (10) and (13). We get

~~~math
        V-J_n\le (1+o(1))
             \left(Vs+\kappa\frac{\ln D_0}{T}
                               +\frac1{6s^2T^2}\right).
~~~

Indeed $\delta^2=o(\ln D_0/T)+O((\ln T/T)^2)$ along this sequence, and both $\ln T/T$ and $1/T$ are negligible compared with the lower bound $c_0 T^{-2/3}$ for the objective, obtained by putting $z=sT^{2/3}$. This proves (3) and (4).

## The threshold for an inverse square in the log degree

The constant in (4) has an exact interpretation. Put

~~~math
          M_*=\liminf_{d(\theta)\to\infty}
                     (\ln d(\theta))\sqrt{s_\theta}
                    \quad\text{in }[0,\infty].
~~~

Then, with the right side interpreted as infinity for $`M_*=\infty`$,

~~~math
 \boxed{\displaystyle
    \liminf_{n\to\infty} T^{2/3}(V-J_n)
       =\inf_{z>0}\left(Vz+\kappa M_*/\sqrt z+
                                            \frac{1}{6z^2}\right).}   \tag{16}
~~~

Indeed for $z=s_\theta T^{2/3}$ the scaled objective in (3) is exactly

~~~math
             Vz+\frac{\kappa(\ln d(\theta))\sqrt{s_\theta}}{\sqrt z}
                                      +\frac1{6z^2}.
~~~

Along any bounded subsequence of these values $z$ stays in a compact subinterval of $(0,\infty)$, so $s_\theta\to0$ and the degrees tend to infinity by finiteness at bounded degree and measure. Taking subsequences gives the lower bound in (16). Conversely, if $`M_*<\infty`$, choose units approaching this lower limit. Then $s_\theta\to0$. For fixed $z>0$ choose bit lengths with $T\sim(z/s_\theta)^{3/2}$, possible since $T=\ln\lfloor\ln n\rfloor$ grows to infinity with vanishing increments. This gives the matching upper bound.

The right side of (16) is strictly larger than $c_0$ exactly when $`M_*>0`$, equivalently when $H(\theta)\gg(\ln d(\theta))^{-2}$. The [Dobrowolski bound with Louboutin's constant](https://arxiv.org/pdf/1211.3110#page=2) gives a lower bound of order $(\ln\ln d/\ln d)^3$, which does not imply this intermediate assertion. Neither the strict coefficient improvement in (4) nor the fixed saving in (2) is proved here.
