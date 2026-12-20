# Integral Euler exponents at every divisibility level

Let $\alpha$ be a nontorsion algebraic unit of degree $d$, with conjugates $\alpha_1,\ldots,\alpha_d$ closed under inversion. Put $H=\ln M(\alpha)$ and write

~~~math
        P(z)=\prod_{i=1}^d(1-\alpha_i z)
             =\prod_{n\ge1}(1-z^n)^{b_n},\qquad
        p_k=\sum_i\alpha_i^k .
~~~

The last product is formal at zero. Each $b_n$ is an integer. After the factors below $n$ have been divided out, choose $b_n$ to cancel the remaining coefficient at $n$ by dividing by $(1-z^n)^{b_n}$. Logarithmic differentiation gives $p_k=\sum_{n\mid k}n b_n$.

We bound the first nonzero $b_n$ on each list of multiples of an integer $q$, including the first one after an arbitrary cutoff. The estimates are simultaneous in all $q$ for the original polynomial. Powers of the unit need not preserve its degree. We also prove a [uniform saving](#a-uniform-saving-at-small-log-measure) when $A_q H$ is small. We give a [sufficient condition for uniform binary growth](#a-sufficient-condition-for-uniform-binary-growth) at the end.

## The bounds

For each integer $q\ge1$ put

~~~math
     A_q=\sum_{h\mid q} h|\mu(q/h)|
            = q\prod_{p\mid q,\ p\ {\rm prime}}(1+1/p),\qquad
     C_q=\begin{cases}
              2^{\omega(q)} & q\ge2,
              \\ 2 & q=1 .
           \end{cases}
~~~

Here $\mu$ is the Möbius function and $\omega(q)$ counts the distinct prime factors. Use

~~~math
        B_q(t)=\sum_{1\le r\le t} qr\,|b_{qr}|,\qquad
        D_q(k)=\sum_{h\mid q}\mu(q/h)p_{hk}.
~~~

**Theorem.** For every integer $t\ge0$ there is a least $m>t$ with $b_{qm}\ne0$. It satisfies

~~~math
      \boxed{\displaystyle
        qm\le qm|b_{qm}|\le C_q\,e^{A_q H}\big(d+B_q(t)\big).}         \tag{1}
~~~

In particular this bounds $qm|b_{qm}|$ by the same expression with $t=m-1$ for every $m\ge1$, including at zero entries. If $J_q(t)$ counts the nonzero $b_{qr}$ for $1\le r\le t$, we obtain

~~~math
            1+B_q(t)/d\le (1+C_q e^{A_qH})^{J_q(t)} .                 \tag{2}
~~~

Indeed $d+B_q$ can increase by at most the indicated factor at each nonzero entry.

At $t=0$ write $j_q$ for the least index. It is exactly the first $k$ with $D_q(k)\ne0$. Thus for every prime power $q=p^e$ with $e\ge1$,

~~~math
     \boxed{\begin{aligned}
            j_q &=\min\{k\ge1:p_{p^e k}\ne p_{p^{e-1}k}\},
         \\ qj_q &\le |p_{qj_q}-p_{(q/p)j_q}|
                         \le 2d\exp((q+q/p)H).
      \end{aligned}}                                                   \tag{3}
~~~

For example, as $H\to0$ choose a prime $q\sim1/H$ by the prime number theorem. Then $j_q\le(2\mathrm e+o(1))dH$. More generally, all primes $q\le1/H$ have a nonzero exponent at a multiple of $q$ through $(2\mathrm e+o(1))d$.

## Filtering the power sums by divisibility

For all $q,k\ge1$,

~~~math
        D_q(k)=\sum_{\substack{r\mid k\\\gcd(q,k/r)=1}}qr b_{qr}.
                                                                        \tag{4}
~~~

Indeed $n b_n$ occurs in $p_{qk}$ when $n\mid qk$. Inclusion and exclusion deletes the terms with $n\mid qk/p$ for any prime $p\mid q$. Thus $n=qr$ with exactly the stated restrictions. In particular $D_q(j_q)=qj_q b_{qj_q}$ if the first nonzero entry exists. For prime powers this gives the divisibility by the product $qj_q$ even when $p\mid j_q$.

Define the rational functions

~~~math
      U_q(z)=\sum_{h\mid q}\mu(q/h)
                  \sum_i\frac{\alpha_i^h z}{1-\alpha_i^h z},
            \qquad
      \Lambda_q(z)=\sum_{h\mid q}\mu(h)\frac{z^h}{1-z^h}.
~~~

The coefficients of $\Lambda_q$ at positive indices are the indicators of coprimality with $q$. By (4),

~~~math
       U_q(z)=\sum_{k\ge1}D_q(k)z^k
                  =\sum_{r\ge1}qr b_{qr}\Lambda_q(z^r)
~~~

as series at zero. Remove the known terms by forming

~~~math
       V_{q,t}(z)=U_q(z)-\sum_{r=1}^t qr b_{qr}\Lambda_q(z^r).          \tag{5}
~~~

This is nonzero. In fact $H>0$ by Kronecker's theorem, so the largest conjugate modulus is greater than one. The terms with $h=q$ in $U_q$ give poles of strictly smaller modulus than any terms with $h\lt q$. Repetitions of those poles add with the same sign, and the subtracted terms have poles only on the unit circle. Hence a first nonzero $b_{qm}$ beyond $t$ exists. Since $\Lambda_q(z)=z+O(z^2)$, the first nonzero term in (5) is $qm b_{qm} z^m$.

## A boundary bound for signed sums

We give the analytic estimate used on (5). For two finite multisets of nonzero complex numbers, each closed under $v\mapsto 1/\overline v$ including multiplicities, put

~~~math
     V(z)=\sum_{v\in S_+}\frac{vz}{1-vz}
                      -\sum_{v\in S_-}\frac{vz}{1-vz},\qquad
     T_\pm=|S_\pm|,\qquad T=T_++T_- .
~~~

Suppose $V$ is nonzero. For $T_+=T_-$ we have

~~~math
                \exp\int_{\mathbb T}\ln|V(z)|\,d\mu_0(z)\le T,         \tag{6}
~~~

where $\mu_0$ is normalized angular measure on the circle $\mathbb T$. For unequal sizes we will use the upper bound $2T$.

Reflect the exterior points to the closed unit disk by setting $w(v)=v$ if $|v|\le1$ and $w(v)=1/\overline v$ otherwise. Define

~~~math
                  F_\pm(z)=\sum_{v\in S_\pm}
                              \frac{1+w(v)z}{1-w(v)z}.
~~~

These functions are analytic with nonnegative real part in the open unit disk and $F_\pm(0)=T_\pm$. On the circle away from poles, the kernel $(1+vz)/(1-vz)$ for an exterior $v$ is the negative conjugate of the kernel for its reflection. The unit-circle kernels are purely imaginary there. Hence

~~~math
              2V=i\mathop{\mathrm{Im}}(F_+-F_-)-(T_+-T_-).              \tag{7}
~~~

For any $s>0$ the functions $s+F_\pm$ are zero-free in the open disk. They are rational, so Jensen's formula gives
$`\int_{\mathbb T}\ln|s+F_\pm|\,d\mu_0=\ln(s+T_\pm)`$, including when there are boundary poles. Equivalently one may factor the numerator and denominator and apply the circle mean formula to each linear factor.

For real $x,y$ we have $s^2(x-y)^2\le(s^2+x^2)(s^2+y^2)$ by the square $(s^2+xy)^2$. Consequently

~~~math
               |\mathop{\mathrm{Im}}(F_+-F_-)|
                       \le |s+F_+|\,|s+F_-|/s .
~~~

For equal sizes take $s=T/2$. Equation (7) and the two logarithmic means give (6). For unequal sizes take $s=T$. The right side in the last display is at least $T\ge|T_+-T_-|$. Thus $2|V|$ is at most $\sqrt2$ times that right side, whose geometric mean is $(T+T_+)(T+T_-)/T\le9T/4$. This gives the asserted $2T$ bound on the geometric mean of $|V|$.

### First coefficient and pole cost

Let $a z^m$ be the first nonzero Taylor term of $V$ at zero and put

~~~math
       L=\sum_{v}\ln^+|v|,
~~~

where the sum uses each distinct $v$ occurring with nonzero net multiplicity only once. Then

~~~math
       |a|\le e^L
       \begin{cases}
                   T & T_+=T_-,
                   \\ 2T & \text{otherwise}.
       \end{cases}                                                     \tag{8}
~~~

Indeed multiply $V$ by the product of $(1-vz)/(1-z/\overline v)$ over the distinct contributing exterior values. As in the [reflected-root construction](a-linear-height-bound-for-the-logarithm-of-the-polynomial-count.md#the-reflected-roots), this product has constant coefficient one and constant boundary modulus $e^L$. It cancels all poles in the open disk since those poles are simple. Jensen applied after dividing out $z^m$ proves (8) by (6) and (7). Equivalently, the logarithm of the magnitude of the first coefficient is at most the boundary logarithmic mean plus the sum of the log inverse radii of the interior poles.

### Applying the bound

For $V_{q,t}$ the two signed lists from $U_q$ use the powered conjugates with signs $\mu(q/h)$. They are closed under conjugation and inversion. The identity

~~~math
              \frac{z^j}{1-z^j}
                    =\frac1j\sum_{\zeta^j=1}\frac{\zeta z}{1-\zeta z}
~~~

expresses each subtracted term of (5) by the same kernels at roots of unity. Indeed $qr b_{qr} z^{rh}/(1-z^{rh})$ uses multiplicity $(q/h)b_{qr}$ at each of the $rh$ roots, an integer since $h\mid q$. These terms add no interior poles. Accordingly

~~~math
                   L\le A_q H,\qquad
                   T\le 2^{\omega(q)}(d+B_q(t)).
~~~

When $q\ge2$ both signed lists have equal size before canceling common terms, because the sum of the Möbius coefficients over the divisors of $q$ is zero. For $q=1$ use the second bound in (8) if needed. This proves (1) and hence (2) and (3).

## Simultaneous comparison of several prefixes

There is a bound allowing cancellations between different levels. Choose finitely many integers $c_q$ indexed by $q\ge2$, not all zero, and a cutoff $t_q\ge0$ at each chosen level. Collect like terms in $\sum_q c_q V_{q,t_q}$ by defining

~~~math
  \lambda_h=\sum_{q:\ h\mid q}c_q\mu(q/h),\qquad
  \gamma_j=\sum_q\,\sum_{\substack{r\le t_q,\ r\ge1,\ h\mid q\\rh=j}}
                           c_q(q/h)b_{qr}\mu(h).
~~~

Let $g$ be the positive gcd of all the $\lambda_h,\gamma_j$. The largest $q$ with $c_q\ne0$ gives $\lambda_q=c_q\ne0$. If $m$ is the first index where the following integer $a_k$ is nonzero, then

~~~math
 \begin{aligned}
     a_k&=\sum_h\lambda_h p_{hk}-\sum_{j\mid k}j\gamma_j,
     \\ gm\le |a_m|&\le
        \left(d\sum_h|\lambda_h|+\sum_j j|\gamma_j|\right)
                       \exp\left(H\sum_{h:\lambda_h\ne0}h\right).
 \end{aligned}                                                         \tag{9}
~~~

The first index exists by the same largest-modulus pole argument. The upper bound follows from (8), since the signed total size remains zero and each distinct powered list is charged only once in the pole estimate, regardless of its integer weight. For the lower bound define $P_h(z)=\prod_i(1-\alpha_i^h z)$, with integer coefficients by symmetry. Form the integral power series with constant coefficient one

~~~math
             G(z)=\prod_h P_h(z)^{\lambda_h/g}
                            \prod_j (1-z^j)^{-\gamma_j/g}.
~~~

Then $-zG'/G=\sum_{k\ge1}(a_k/g)z^k$. Its leading nonzero coefficient is $-m[z^m]G$, proving the lower bound. One can use (9) when the separate first differences cancel in a chosen combination.

## A degree bound from reciprocity

For $q\ge2$ and $m$ as in (1), put $N=2^{\omega(q)-1}(d+B_q(t))$. Then $m\le N$, and $m\le\lfloor N/2\rfloor$ if $\varphi(q)\sum_{r\le t}b_{qr}$ is even. Here $\varphi$ is Euler's totient. The parity condition holds whenever $q\ge3$ or $t=0$. In particular $j_q\le d/2$ for every prime power $q\ge2$.

Indeed, write $V_{q,t}=-zG'/G$ using

~~~math
       G(z)=\prod_{h\mid q}P_h(z)^{\mu(q/h)}
          \prod_{1\le r\le t,\ h\mid q}
                  (1-z^{rh})^{-(q/h)b_{qr}\mu(h)} .
~~~

Before cancellation the numerator and denominator have constant term one and common degree $N$ by the signed counts after (8). Their difference first has a nonzero coefficient at $m$, proving $m\le N$. Each $P_h$ is reciprocal by inversion pairing. Each $1-z^{rh}$ changes sign under reversal. Thus the two reversal signs agree under the indicated parity condition, since $\sum_{h\mid q}(q/h)\mu(h)=\varphi(q)$. The difference then has matching nonzero coefficients up to sign at $m$ and $N-m$, giving the stronger bound.

## A uniform saving at small log measure

Suppose $q\ge2$, $0<\delta=A_q H\le1/4$, and put $B=B_q(t)$, $C=C_q$. For the first nonzero exponent after $t$ in (1) we have the two bounds

~~~math
 \boxed{\begin{aligned}
    qm|b_{qm}|
       &\le \left(\frac34+O(\sqrt\delta)\right)C(d+B),
    \\ qm|b_{qm}|
       &\le \frac{Cd+(1+C\varphi(q)/q)B}{2}
                          +O\!\left(\delta^{1/4}C(d+B)\right).
 \end{aligned}}                                                       \tag{10}
~~~

All implied constants are absolute. In particular at $t=0$ and a prime power $q\ge2$ the second bound gives $qj_q\le(1+O(\delta^{1/4}))d$. The levels may vary with the unit.

### A polynomial obtained by averaging

Write $V_{q,t}$ as a signed sum of the kernels $vz/(1-vz)$ as after (8), retaining all powered conjugates and the root-of-unity corrections. Let $a=qm b_{qm}$, so the first term is $az^m$. Form $A(z)$ from the factors $(1-vz)/(1-z/\overline v)$ for **all distinct** exterior points in the list, even those canceled between the two signs. Write $L$ for the sum of their log moduli. Then $L\le\delta$. Put

~~~math
      W=e^{-2L}A^2,\qquad \rho=1-\sqrt\delta,\qquad
      F=\frac{(1-\rho)W}{1-\rho W},\qquad c=\frac{\rho}{1+\rho}.
~~~

We have $|W|\le1$ in the disk. Thus $|F-c|\le1/(1+\rho)$ there by the fractional linear formula. In particular $`\|F\|_\infty\le1`$. Also
$F(0)^{-1}=1+(e^{2L}-1)/(1-\rho)=1+O(\sqrt\delta)$.

For bounded analytic $D$ in the disk define the polynomial

~~~math
        P_D(v)=\frac1m[z^m]D(z)\frac{vz}{(1-vz)^2}
              =\sum_{j=0}^{m-1}(1-j/m)([z^j]D)v^{m-j}.
~~~

For $|v|\le1$ we have $`|P_D(v)|\le\|D\|_\infty`$. Indeed on the circle this is the Fejér mean of $D$ at $\overline v$ multiplied by $v^m$. Use the nonnegative kernel $m^{-1}|1+z+\cdots+z^{m-1}|^2$ of mean one, first on smaller circles and then by a limit. Apply the maximum principle to the polynomial. Using $D=F-c$ gives

~~~math
           |P_F(v)-c v^m|\le\frac1{1+\rho}\qquad (|v|\le1).            \tag{11}
~~~

At a listed $|v|>1$, let $w=1/\overline v$. Factor
$W=|v|^{-2}(1-vz)^2(1-wz)^{-2}W_1$ with $`\|W_1\|_\infty\le1`$. The two zeros cancel both denominator factors, giving

~~~math
           P_F(v)=P_D(w),\qquad
           D=\frac{(1-\rho)W_1}{1-\rho W},\qquad
           \|D\|_\infty\le1 .
~~~

Thus $|P_F(v)|\le1$ also at each exterior point. Moreover

~~~math
                     |P_F(v)-P_F(w)|\ll m\ln|v| .                      \tag{12}
~~~

For $m\ln|v|\ge1$ this follows from the two bounds by one. Otherwise $|v|\le e^{1/m}$. On $|z|\le e^{1/m}+1/m$ the polynomial is bounded by $(e^{1/m}+1/m)^m\le e^2$, by applying the maximum principle also to the reversed polynomial. Cauchy's estimate bounds its derivative by $e^2m$ along the segment from $w$ to $v$, whose length is $O(\ln|v|)$.

Write $\epsilon_v$ for the sign of each occurrence multiplied by $`\mathop{\mathrm{sgn}}(a)`$. Differentiating the kernels and using the leading term gives

~~~math
              |a|F(0)=\sum_v\mathop{\mathrm{Re}}(\epsilon_v P_F(v)).
                                                                        \tag{13}
~~~

Indeed the right hand side takes the coefficient of $z^m$ in $FzV'_{q,t}$ divided by $m$, with the indicated overall sign. By (12) we can replace all exterior points by their reflections at cost $O(mA_q H)$, counting repetitions. By (1) and $C\le q$, $m\le e^\delta(d+B)$, so the cost is $O(\delta(d+B))$.

### Powered conjugates and the earlier exponents

For one powered list $v_i=\alpha_i^h$ of sign $\epsilon$, let $w_i$ denote its reflected points as in (7). First,

~~~math
          \prod_i|1-\epsilon w_i^m|
              =e^{-hmH}\left|N_{\mathbb Q(\alpha)/\mathbb Q}
                                   (1-\epsilon\alpha^{hm})\right|
              \ge e^{-hmH}.
~~~

The norm is a nonzero integer by nontorsion. Since $`2(1-\mathop{\mathrm{Re}}(\epsilon w_i^m))\ge |1-\epsilon w_i^m|^2`$, the arithmetic and geometric mean inequality gives

~~~math
          \sum_i\mathop{\mathrm{Re}}(\epsilon w_i^m)
                  \le d-\frac d2 e^{-2hmH/d}\le d/2+hmH .
~~~

Hence by (11) the $C$ powered lists after reflection contribute at most $`3Cd/4+O(\sqrt\delta\,Cd+mA_qH)`$ to (13).

For the earlier exponents the sum of the signed $`m`$th powers has magnitude at most $B$ by (4) and (5). Indeed a given $r$ contributes only if $r\mid m$ and $\gcd(m/r,q)=1$, with magnitude $qr|b_{qr}|$. The total absolute multiplicity is at most $CB$. Thus by (11) these terms contribute at most

~~~math
                 \frac{CB+B}{2}+O(\sqrt\delta\,CB)
                       \le \frac34 CB+O(\sqrt\delta\,CB),
~~~

since $C\ge2$. This proves the first line of (10) after division by $F(0)$.

We can reduce the absolute multiplicity of each correction separately. Let $\nu_k$ be the uniform probability on the roots of unity of order dividing $k$. The signed measure for the correction at $r$, up to sign, is

~~~math
              qr b_{qr}\sum_{h\mid q}\mu(h)\nu_{rh}.
~~~

The sum distributes the mass of $\sum_{h\mid q}\mu(h)\nu_h$ equally among the $r$ preimages of each point under the power map of exponent $r$, preserving the sum of absolute masses. By the Chinese remainder theorem the latter measure is the product of $\nu_1-\nu_\ell$ over primes $\ell\mid q$, using the multiplication map from the product of the corresponding root groups. Its sum of absolute masses is $\prod_{\ell\mid q}2(1-1/\ell)=C\varphi(q)/q$. Thus the $CB$ in the main term for the corrections can be replaced by $CB\varphi(q)/q$.

Finally we improve the contribution of the powered lists. Put $\beta=\alpha^{hm}$, $f=[\mathbb Q(\beta):\mathbb Q]$ and $x=H(\beta)/f=hmH/d$. The points $w_i^m$ are the reflected conjugates of $\beta$ repeated $d/f$ times. The [folded discriminant calculation (3)](a-linear-height-bound-for-the-logarithm-of-the-polynomial-count.md#the-reflected-roots) gives

~~~math
             \left|\frac1d\sum_i w_i^m\right|^2
                              \ll\frac{\ln(2f)}f+x.
~~~

Indeed take folding radius one and damping $e^{-1/f}$ there. The diagonal costs $O(f\ln(2f))$ and the off-diagonal terms cost at most $f/2+2(f-1)H(\beta)$, so retaining only the first moment proves this bound with no restriction on $H(\beta)$. By the [Dobrowolski bound](https://matwbn.icm.edu.pl/ksiazki/aa/aa86/aa8643.pdf#page=1) and positivity at bounded degrees, $x\gg 1/(f\ln^3(2f))$. It follows that $\ln(2f)/f\ll\sqrt x$, since $\ln^5(2f)/f$ is bounded. Hence the absolute normalized first moment is $O(x^{1/4})$, using the trivial bound one for $x\ge1$.

Now $x\le m\delta/d$, so $d x^{1/4}\ll\delta^{1/4}(d+B)$ by the bound on $m$ after (13). Applying (11) with this improved moment gives an upper bound $Cd/2+O(\delta^{1/4}C(d+B))$ on the reflected contribution. Combining with the reduced correction count, (12) and (13) proves the second line of (10).

## A sufficient condition for uniform binary growth

For clarity, every nontorsion unit with $H\le u=(\ln2)/68$ has its conjugates closed under inversion as required above. Here is a short proof. Let $\widetilde P(z)=\prod_i(1-z/\alpha_i)$, also integral since the roots are units. Both $P,\widetilde P$ have constant term one and their boundary moduli agree by conjugation and $\prod_i|\alpha_i|=1$. Put $A(z)=\prod_{|\alpha_i|>1}(1-\alpha_i z)/(1-z/\overline{\alpha_i})$. Then $A$ and $A\widetilde P/P$ are analytic in the closed disk after canceling common factors, including all boundary roots of $P$. Both have boundary modulus $e^H$ and constant term one. By Parseval each nonconstant coefficient has magnitude at most $\sqrt{e^{2H}-1}$. If $\widetilde P-P$ had a first nonzero coefficient, it would be the same coefficient of $A\widetilde P/P-A$, an integer of magnitude at least one. This contradicts $2\sqrt{e^{2u}-1}\lt1$.

It would suffice to find constants $K,\eta>0$ such that for every such unit of sufficiently large degree there are integers $q\ge2$ and $m\ge1$ with $A_q\le K$ satisfying the following inequality, with $C=C_q$ and $B=B_q(m-1)$.

~~~math
           qm|b_{qm}|\ge
              \frac{Cd+(1+C\varphi(q)/q)B}{2}+\eta C(d+B).             \tag{14}
~~~

Alternatively the lower bound $(3/4+\eta)C(d+B)$ alone suffices, by the first line of (10). In (14) the exponent is necessarily nonzero, so (10) applies at $t=m-1$ if $A_q H\le1/4$. Taking $C_0>0$ to bound the absolute implied constant in its second line, we get in all cases

~~~math
              H\ge \frac1K\min\{1/4,(\eta/C_0)^4\}.
~~~

The finitely many lower degrees at bounded measure have a positive minimum if nonempty. Thus there would be a uniform lower bound $h_0>0$ on positive log measures of units. The [all-prime support theorem (1)](../2026-12-19/the-original-binary-count-at-the-one-in-sixty-eight-cutoff.md#a-bound-at-every-prime) would then give at least $\exp(\min(u,h_0)n)$ distinct binary subset sums of $1,x,\ldots,x^{n-1}$ at every odd $n$-bit prime and every multiplier of order at least $n$.

The upper bounds here do not establish (14). They constrain the integral exponents of a possible sequence with $H\to0$ at every level and after every prescribed initial segment.
