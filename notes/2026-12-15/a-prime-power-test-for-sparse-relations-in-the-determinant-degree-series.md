# A prime power test for sparse relations in the determinant degree series

Fix integers $k\ge2$ and $B\ge1$. Say that a unit passes the test if no nonzero integer Laurent polynomial with at most $k$ terms and coefficient magnitudes at most $B$ vanishes there. Let $\alpha$ be a nontorsion algebraic unit for which distinct conjugates have nontorsion quotient. All powers below have the same degree $d$ and field as $\alpha$. Write $H=\log M(\alpha)$, so $h(\alpha)=H/d$ is its absolute logarithmic height.

* Every prime $q>\max(2kB,4k!(k-1)\log(kB))$ gives a unit $\alpha^q$ passing the test, of log measure exactly $qH$.
* There is also a single **composite** exponent $t=t(k,B)$ giving the same conclusion for every such $\alpha$. For $B=k$ the construction below has $\log t=(3+o(1))k$. Thus, for input log measure $H\to0$, one can take $k=B=\lfloor c\log(1/H)\rfloor$ for any fixed $c<1/3$ and still have $\log M(\alpha^t)\to0$. The tests include **every exponent span**.
* A specified height margin $\eta$ on the filtered degree tail gives height margin $\eta/t$ for the full tail provided $0<\eta\le1/10$. The cumulative excess of the full degree moments also survives the deletion up to an additive constant and a fixed shift of dyadic scales. A degree-uniform upper bound on that excess remains open.

A fixed power with linear height cost for fixed sparsity was known from the rational division-line estimate. Here one prime gives an elementary formula for such an exponent, and congruences at small prime powers give the stronger growing-arity bound. [Earlier fixed-power theorem](../2026-12-11/one-fixed-power-removes-every-bounded-arity-test-on-a-small-measure-line.md) · [Definition and finite enumeration of the filtered series](a-finite-sparse-multiple-test-for-the-determinant-degree-series.md)

## Propagating one vanishing polynomial down a power

Let $D=(k-1)\log(kB)$. If $\beta=\alpha^t$ fails the test, take an inclusion-minimal vanishing subsum and divide by its least monomial to obtain a polynomial $W$ of degree $N$ with nonzero constant term. At a gap of length $v$ split $W=U+X^e V$ with $\deg U\le e-v$. The partial value $V(\beta)$ is a nonzero algebraic integer. At a conjugate $z$ on or inside the circle it has modulus at most $kB$. Outside the circle, use the lower part of the relation to bound its modulus by $kB |z|^{-v}$. The norm gives $v h(\beta)\le\log(kB)$. Summing at most $k-1$ gaps yields $Nh(\beta)\le D$. At any algebraic integer $y$ of degree $d$ one also has

~~~math
       |N_{\mathbb Q(y)/\mathbb Q} W(y)|^{1/d}\le kB\exp(Nh(y)).
                                                                        \tag{1}
~~~

This is the geometric-mean bound from the triangle inequality at its conjugates. [Lenstra's gap argument, Proposition 2.3](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1999a/art.pdf#page=4)

Let $P_v$ be the minimal polynomial of $\alpha^v$. For any prime $p$ and positive integer $v$ with $a$ the exponent of $p$ dividing $v$,

~~~math
                        P_{pv}\equiv P_v\pmod {p^{a+1}}.                 \tag{2}
~~~

For a proof take the integer companion matrix of the minimal polynomial of $\alpha^{v/p^a}$. Each coefficient at power $p^a$, up to its fixed sign, is the trace of the $p^a$-th power of an exterior power of this matrix. For any integer matrix $T$ write $\det(I-zT)^{-1}=\prod_{m\ge1}(1-z^m)^{-b_m}$ formally, with $b_m\in\mathbb Z$ determined successively by the coefficient of $z^m$. Taking its logarithmic derivative gives $\mathrm{Tr}(T^n)=\sum_{m\mid n}m b_m$. At $n=p^{a+1}$ the difference from $n=p^a$ is $p^{a+1}b_{p^{a+1}}$. All powered characteristic polynomials here are minimal since the conjugates stay distinct. In particular $W(\alpha^{pv})=0$ makes $W(\alpha^v)$ an element of $p^{a+1}\mathbb Z[\alpha^v]$, by monic divisibility and (2). If its geometric-mean norm is less than $p^{a+1}$ it must vanish as well.

For the prime test put $t=q$ as in the statement. By (1), $|N W(\alpha)|^{1/d}\le kB e^{D/q}<2kB<q$. Thus (2) forces $W(\alpha)=0$. Dobrowolski's sparse-factor inequality applied to the degree-$`d`$ minimal polynomial dividing the degree-$`N`$ polynomial $W$ gives

~~~math
 M(\alpha)\ge 1+\frac{0.31d}{k!N},\qquad
                    Nh(\alpha)\ge\frac1{4k!}.
~~~

For the last inequality $d\le N$ and $\log(1+0.31x)\ge x/4$ on $[0,1]$. But $Nh(\alpha)=Nh(\beta)/q\le D/q<1/(4k!)$. This contradiction proves the prime test. For example $q=25819$ suffices for $k=6,B=1$. [Dobrowolski, Lemma 1](https://www.impan.pl/shop/publication/transaction/download/product/83526#page=3)

## A composite exponent with a smaller cost

Put $L=\mathop{\rm lcm}(1,\ldots,k)$ and

~~~math
   M=\prod_{p\le k\ {\rm prime}}p^{\lfloor\log_p(2kB)\rfloor},\qquad
   q>\max(2kB,2D,k),\qquad t=qML ,
~~~

where $q$ is the first prime above the indicated bound. If $W(\alpha^t)=0$ with the minimal subsum and width above, (1) and (2) imply $W(\alpha^{ML})=0$ since $Nh(\alpha^{ML})\le D/q<1/2$. For every divisor $v$ of $L$, $Nh(\alpha^{Mv})\le D/q$. In a downward step from $pv$ to $v$, with $pv\mid L$, equation (2) on the padded exponents gives divisibility by $p^{1+\nu_p(Mv)}>2kB$, whereas (1) gives geometric-mean norm less than $2kB$. The same $W$ therefore vanishes at $\alpha^{Mv}$ for every $v\mid L$. In particular it vanishes at $\alpha^{Mj}$ for $1\le j\le k$.

Let $e_1,\ldots,e_s$ be its distinct exponents with $s\le k$. The $s$ numbers $z_i=\alpha^{Me_i}$ are distinct and nonzero. Evaluating at the first $s$ powers gives a homogeneous linear system on the coefficients of $W$, with matrix $(z_i^j)_{1\le j,i\le s}$. Its determinant is a nonzero Vandermonde determinant times $\prod_i z_i$, contradicting that the coefficients are nonzero. This proof of the composite test uses no sparse-factor height estimate.

All factors are effectively computable. Bertrand's postulate gives $q=O(kB+k\log(kB))$. For $B=k$ the prime number theorem gives $\log L=(1+o(1))k$. Each prime $p\le k$ occurs in $M$ at least twice. All extra powers lie over $p\le(2k^2)^{1/3}$ and contribute together $O(k^{2/3}\log k)$. Thus $\log M=(2+o(1))k$ and $\log t=(3+o(1))k$. For fixed $B$ the same proof gives $\log t=(2+o(1))k$. In particular the linear arity in the opening statement follows from $tH\le H^{1-3c+o(1)}$. These limits use the usual prime number theorem for the sums of prime and prime-power logarithms.

A real embedding permits a smaller exponent. Put $l=\lceil\log_2 k\rceil$ and take for $t$ the product of $l$ distinct odd primes above $\max(2kB,2D)$. Whenever $W(\alpha^t)=0$ as above, (1) and (2) force $W(\alpha^v)=0$ at **all** divisors $v$ of $t$. At each downward step its geometric-mean norm is at most $kB e^{D/q}<2kB$ for the removed prime $q$. At a real embedding, all $2^l$ powers have the same sign and are distinct, because a real conjugate cannot be $0$ or $\pm1$. Descartes' rule of signs applied to $W(X)$ or $W(-X)$ permits at most $k-1$ distinct roots of that sign. This proves the claim. For $B=k$ and $k\to\infty$ one may choose all $l$ primes between $2k^2$ and $4k^2$, by the prime number theorem. Then $\log t\le (2/\log2+o(1))(\log k)^2$. Thus for any fixed $0<c<\sqrt{(\log2)/2}$ the inputs of vanishing $H$ with a real embedding admit passing powers of vanishing log measure even at $k=B=\lfloor\exp(c\sqrt{\log(1/H)})\rfloor$. Salem units belong to this case.

One can prescribe a target log-measure interval *before* the initial unit. If there are normalized inputs with arbitrarily small $H$, then for every $h>0$ and every finite pair $k,B$ there is a passing power with log measure in $[h,2h]$. Choose $H$ small enough that a prime in $[h/H,2h/H]$ passes the prime threshold. Bertrand's postulate supplies a prime in that interval (or use the prime number theorem after making $H$ sufficiently small). Thus $k$ and $B$ may be chosen as arbitrarily large finite functions of $1/h$. This last existence assertion allows a new initial input at each prescribed interval. It gives no upper bound for the resulting degrees or reducing primes. [Simultaneous tests at prime-field multipliers](additive-and-multiplicative-sidon-conditions-on-long-power-windows.md)

## What this buys for the degree series

Let $a_d$ be the coefficient of $z^{d^2}$ in the full determinant series and $b_d$ its counterpart after the sparse-multiple test. Use any one fixed escape exponent $t$ above. Given $F_{k,B}(q_0)\le L_0$ at some $q_0>1$, use the restricted series stopping rule to compute $D_0$ and $\eta\le1/10$ such that every retained polynomial of degree greater than $D_0$ has $\log M>\eta$. A full-list input of the same degree with $H\le\eta/t$ gives a passing power with $\log M\le\eta$, still inside the coefficient box since its coefficients are bounded by $2^d e^\eta$. Thus the margin on the full tail is $H>\eta/t$ and $R(P)>e^{2\eta/t}$. The last degree $D_0$ itself requires no enlargement. [Input to the stopping rule and explicit choice of the degree](a-finite-sparse-multiple-test-for-the-determinant-degree-series.md#the-stopping-rule-for-the-full-list)

There is also a comparison between the moment sequences when neither series has a known positive margin. For every integer $r$ with $v=2^r>t$, at all sufficiently large $d$ we have

~~~math
                    a_d\le e^{-d^2}+d^{-2} b_d^{1/v}.                    \tag{3}
~~~

Inputs with $H>1$ give the first term since there are at most $e^{d^2}$ inputs and $\log R(P)\ge2H$. For $H\le1$ map $P$ to the minimal polynomial $Q$ of its powered root. All such $Q$ are on the filtered list for large $d$. Indeed their coefficients are bounded by $e^t\binom d{\lfloor d/2\rfloor}$ and $\binom d{\lfloor d/2\rfloor}/2^d\to0$. At most $t$ polynomials $P$ map to any $Q$, since they are distinct degree-$`d`$ factors of $Q(X^t)$. The finite Gram estimate gives $\log R(Q)\le t\log R(P)+O_t(\log d/d)$. The number of possible $Q$ with $\log M(Q)\le t$ is at most $\exp(O_t(d^{3/2}\log d))$ by the small-measure coefficient bound. Summing over $Q$ and applying Hölder gives

~~~math
        a_d\le e^{-d^2}+\exp(O_t(d^{3/2}\log d))b_d^{1/t}.
~~~

The unconditional bound $b_d\le a_d\le2\exp(-2d^2/\log^3(3d))$ absorbs the prefactor and $d^2$ with the spare exponent $1/t-1/v$. This proves (3), including empty filtered lists. [Degree weights, coefficient counts and tail bound](a-finite-degree-cutoff-from-one-arc-of-the-determinant-series.md#what-the-coefficients-actually-measure)

For either sequence $c=a,b$ write $U_l(c)=\sum_d c_d d^{2l}$, $m_l(c)=U_l(c)/U_0(c)$ and $S_J(c)=2\log(m_{2^J}(c)^{1/2^J}/(2^J m_1(c)))$. Uniformly in $J$,

~~~math
           S_J(b)\le S_J(a)+O_{k,B}(1),\qquad
           S_J(a)\le S_{J+r}(b)+O_{k,B,r}(1).
~~~

The first inequality follows from $b_d\le a_d$. To see the second, sum (3) against $d^{2l}$ and apply Hölder to $d^{-2}(b_d d^{2vl})^{1/v}$. The Gaussian sum and finitely many initial degrees contribute in total at most $(C l)^l$ for $l\ge1$. For the Gaussian sum one may maximize $y^l e^{-y/2}$ and sum $e^{-d^2/2}$. Thus $U_l(a)\le (Cl)^l+C U_{vl}(b)^{1/v}$. The bounded-gap family in the filtered list gives $U_{vl}(b)^{1/(vl)}\gg_{k,B,r}l$ by taking an occupied degree at distance $O(1)$ from $\sqrt{vl}$. The second comparison follows on taking $l=2^J$. Hence a divergence of the cumulative moment excess on the original list survives after a fixed shift of scales on the filtered list. [Moment normalization and dyadic telescoping](a-degree-cutoff-from-dyadic-moments-of-the-determinant-series.md) · [The bounded-gap family on the filtered list](a-finite-sparse-multiple-test-for-the-determinant-degree-series.md#dyadic-moment-asymptotics-survive-the-deletion)
