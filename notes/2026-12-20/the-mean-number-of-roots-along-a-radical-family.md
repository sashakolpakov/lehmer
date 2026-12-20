# The mean number of roots along a radical family

Fix a nontorsion algebraic unit $\beta$ with monic minimal polynomial $P$ of degree $d$ and assume that $P(X^r)$ is irreducible for every $r\ge1$. One can arrange this by minimizing positive log Mahler measure up to a fixed degree, by [primitive descent](a-harmonic-sum-over-multipliers-in-one-rate-interval.md#radical-degrees). All limits here fix $P$ first. Write $\mathbb E_n$ for the uniform average over $n$-bit primes and

~~~math
              N_r(p)=\#\{y\in\mathbb F_p^\times:P(y^r)=0\}.
~~~

## The mean and the distribution

There is a nonnegative random variable $Z_P$ of mean one and unbounded support with the following properties. For every real $R=R(n)\to\infty$ with $R\le Cn$ for any fixed $C$,

~~~math
       \boxed{\displaystyle
          \mathbb E_n\sum_{r\le R}N_r(p)=(1+o(1))R,\qquad
          \frac1R\sum_{r\le R}N_r(p)\ \longrightarrow\ Z_P
                             \quad\text{in law}.}                     \tag{1}
~~~

More generally, for any fixed finite union $J$ of intervals in $[0,1]$, restricting $r/R$ to $J$ multiplies both limits after division by $R$ by the length $|J|$. Endpoints may be included or omitted. The following version holds on a sequence of multiples. Let $q=q_n$ be prime with $q\to\infty$, $q=o(n)$ and now put $R=n/q$. Then

~~~math
       \boxed{\displaystyle
           \frac1R\sum_{j/R\in J} N_{qj}(p)
                         \ \longrightarrow\ |J|Z_P
                              \quad\text{in law}.}                    \tag{2}
~~~

Indices in sums are positive integers. If $q\le n/(\ln n)^2$ eventually, including $q\sim\sqrt n$, the means in (2) also converge to $|J|$. For arbitrary $q$ as above the convergence of means holds upon restricting to $q\nmid p-1$. The unrestricted mean for the larger $q$ is left open here.

The identity for the mean at a fixed $r$ follows from irreducibility. It cannot simply be summed through a moving endpoint. We control the large common divisors of $r$ and $p-1$ first.

## A uniform estimate for splitting

Write $M=p-1$, $I(x)=M/\mathop{\rm ord}_p(x)$ and let $X_m(p)$ count the roots $x$ of $P$ modulo $p$ with $m\mid I(x)$. Put $L=n/(\ln n)^2$. We will use

~~~math
             \mathbb E_n X_m(p)\ll_P\frac1{m\varphi(m)}
                                 \qquad(1\le m\le L).                 \tag{3}
~~~

Here and below $\varphi$ denotes Euler's totient. Put $K=\mathbb Q(\beta)$, $F=K(\mu_m)$ and $E=F(\beta^{1/m})$. Apart from the fixed bad primes of the power order and the primes dividing $m$, the roots counted by $X_m$ correspond to degree-one prime ideals of $K$ splitting completely in $E/K$. Indeed a root gives a degree-one prime, and splitting says that the residue field contains $\mu_m$ and an $`m`$th root of the reduced unit. Together these say exactly $m\mid I(x)$. All bad primes are below the bit interval for large $n$.

We give an elementary degree estimate. With $\gamma^m=\beta$ the cyclic group of $E/F$ acts by roots of unity. For $t=[E:F]$ we have $t\mid m$, $z=\gamma^t\in F$ and $z^s=\beta$ where $s=m/t$. For $\sigma\in\mathop{\rm Gal}(F/K)$ write $\chi_\sigma$ for an integer representing its cyclotomic action modulo $m$, and $c_\sigma=\sigma(z)/z\in\mu_s$. Commutation gives

~~~math
             c_\tau^{\chi_\sigma-1}=c_\sigma^{\chi_\tau-1},
       \qquad z^{\chi_\sigma-1}/c_\sigma\in K .
~~~

Set $`b=\gcd(s,\{\chi_\sigma-1\}_\sigma)`$. Then $\mu_b\subset K$, so $b$ is bounded. Bézout and the last display give $w\in K$ with $w^s=\beta^b$, also using $\beta^s$ for the exponent $s$. This $w$ is a nontorsion unit with log measure at most $b\ln M(\beta)/s$. The positive minimum at degrees at most $d$ bounds $s$ in terms of $P$. Hence $[E:K]\gg_P m\varphi(m)$.

Apply [Thorner and Zaman, Theorem 1.4](https://arxiv.org/pdf/1803.02823#page=3) to the identity class of $E/K$ with abelian subgroup $\mathop{\rm Gal}(E/F)$. For $f=[F:\mathbb Q]\le dm$ and maximum finite conductor norm $\mathcal Q$ of its characters the cutoff in that theorem is $(|\Delta_F|\mathcal Q f^f)^{c_2}$ with $c_2$ absolute. We have

~~~math
             \ln(|\Delta_F|\mathcal Q f^f)\ll_P m\ln(2m)=o(n)
                                           \qquad(m\le L).           \tag{4}
~~~

Indeed the root discriminant of $F$ is $O_P(m)$ by the cyclotomic and compositum bounds. Each conductor divides $m^3 O_F$ by the [local conductor argument](../2026-12-16/exponential-decay-from-a-divisor-of-the-multiplicative-index.md#an-upper-bound-for-power-residues-of-a-growing-list-of-algebraic-units). Away from $m$ the unit binomial has unit discriminant. At $v\mid m$ every element of $1+\mathfrak p_v^{2v(m)+1}$ is an $`m`$th power by Hensel's lemma, so local reciprocity makes each character trivial there. Thus $\mathcal Q\le m^{3f}$. For $x=2^n$ the cutoff holds uniformly by (4), and both error exponentials tend to zero since $\ln x/\ln(|\Delta_F|\mathcal Q f^f)$ and $\sqrt{\ln x/f}$ grow without bound (the trivial parameter case is immediate). A possible exceptional zero subtracts from the main term for the identity class. The upper bound $O(\mathop{\rm Li}(2^n)/[E:K])$ for splitting prime ideals therefore suffices. Divide by the number of primes in the bit interval to prove (3).

We will also use, for $m\le Cn$,

~~~math
           \Pr_n(m\mid M)\ll_C 1/\varphi(m),\qquad
           \mathbb E_n X_m\le d\,\Pr_n(m\mid M).                    \tag{5}
~~~

The first assertion is [Brun–Titchmarsh, Lemma 11.1](https://math.dartmouth.edu/~carlp/aks240817.pdf#page=36) and the prime number theorem.

## Passing the end of the effective range

We claim

~~~math
 \begin{aligned}
     \sum_{L\lt m\le Cn}\mathbb E_n X_m &=o(1),
     \\ q\sum_{\substack{L\lt m\le Cn\\q\mid m}}\mathbb E_n X_m &=o(1)
                           &&(q\text{ prime},\ q\le L).
 \end{aligned}                                                       \tag{6}
~~~

For the second line with $q>n^{2/3}$ use $X_m\le X_q$ and (3). The cost is $O_P(n/q^2)$. For the remaining cases write $m=qe$, allowing $q=1$ for the first line. Then

~~~math
             \frac{L}{q}\lt e\le \frac{Cn}{q},\qquad
                      e>\frac{n^{1/3}}{(\ln n)^2}.
~~~

If $e$ has a divisor $t$ in $[(\ln n)^3,n^{1/4}]$, then $m/t\le L$ for large $n$ and $m/t> n^{3/4}/(\ln n)^2$. Use $X_m\le X_{m/t}$ in (3). Even the elementary bound $\varphi(k)\ge\sqrt{k/2}$ gives total cost at most

~~~math
          O_P\left(n\left(n^{3/4}/(\ln n)^2\right)^{-3/2}\right)=o(1),
~~~

including the factor $q$. The totient bound follows by multiplying $\varphi(\ell^a)^2/\ell^a$ over prime powers, each factor at least one except possibly at two.

Otherwise $e$ has the form $k\ell_1\cdots\ell_j$ with $k<(\ln n)^3$ and $1\le j\le4$ primes bigger than $n^{1/4}$, counted with multiplicity. Indeed all smaller prime factors are below $(\ln n)^3$, and if their product reached that threshold a partial product would lie between $(\ln n)^3$ and $(\ln n)^6$. The lower and upper size restrictions on $e$ now give the bounds on $j$.

By (5), $`q\,\mathbb E_n X_{qe}\ll_P 1/\varphi(e)`$ since $\varphi(qe)\ge\varphi(q)\varphi(e)$. Sum over the factorizations above. The $k$ factor costs $O(\ln\ln n)$ using $\sum_{k\le T}1/\varphi(k)\ll\ln(2T)$, which follows from $k/\varphi(k)=\sum_{r\mid k}\mu(r)^2/\varphi(r)$ and $\sum_r 1/(r\varphi(r))<\infty$. Each of the first $j-1$ primes costs $O_C(1)$ since $\sum_{n^{1/4}<\ell\le Cn}1/(\ell-1)=O_C(1)$ over primes. The last prime is confined to an interval of endpoint ratio at most $C(\ln n)^2$ above $n^{1/4}$. Its reciprocal sum costs $O_C(\ln\ln n/\ln n)$ by covering the interval with dyadic intervals and using the prime number theorem. The product tends to zero, proving (6).

## The limiting random variable

Let $\sigma$ have Haar probability on the Galois group over $\mathbb Q$ of the union of the splitting fields of all $P(X^m)$ together with the roots of unity. This means the images on the finite Galois subextensions are uniform. Write $m\mid M_\sigma$ when $\sigma$ fixes $\mu_m$ pointwise. For each root $\alpha$ of $P$ fixed by $\sigma$, write $m\mid I_\sigma(\alpha)$ when $\sigma$ fixes every $`m`$th root of $\alpha$ as well as $\mu_m$. Define

~~~math
      Z_P(\sigma)=
       \sum_{\substack{P(\alpha)=0\\\sigma\alpha=\alpha}}
         \sum_{m\mid I_\sigma(\alpha)}
           \prod_{\substack{\ell\ {\rm prime}\\m\ell\mid M_\sigma}}
                         (1-1/\ell).                                  \tag{7}
~~~

The inner sum is over positive integers. Its expected number of terms for all roots together is $\sum_m 1/[K(\mu_m,\beta^{1/m}):K]<\infty$. Indeed the probability of fixing the indicated field for each conjugate is its reciprocal absolute degree, and there are $d$ conjugates. The products are positive almost surely since the expected sum of $1/\ell$ over primes with $\ell\mid M_\sigma$ is $\sum_\ell 1/(\ell(\ell-1))<\infty$.

## Averaging the root counts

For a root $x$ of $P$ modulo $p$, the number of $`r`$th roots of $x$ in the prime field is

~~~math
                m\,\mathbf1_{\{m\mid I(x)\}},\qquad m=\gcd(r,M),      \tag{8}
~~~

by cyclicity. For $r\le R$, averaging over $r$ with denominator $R$ and summing over the roots, the part with $m>D$ is bounded above by $\sum_{D<m\le R}X_m$, since at most $R/m$ multiples occur. This also handles any subintervals. By (3), (6) its expected value tends to zero as $D\to\infty$ after the upper limit in $n$.

Keep $m\le D$ and write $r=mk$. The condition on the gcd in (8) is $(k,M/m)=1$ when $m\mid I(x)$. Test this only at primes $\ell\le T$. The mean cost of the omissions, by (5) and counting multiples of $m\ell$, is at most

~~~math
       \sum_{m\le D}\sum_{T<\ell\le R/m}
                  \frac d\ell\,\Pr_n(m\ell\mid M)
           \ll_{P,C} D\sum_{\ell>T}\frac1{\ell(\ell-1)}
~~~

where the sums over $\ell$ are over primes. The remaining test is periodic in $k$. On $r/R\in J$ its count after multiplication by $m/R$ is

~~~math
                  |J|\prod_{\substack{\ell\le T,\ \ell\ {\rm prime}
                                      \\ m\ell\mid M}}(1-1/\ell)
                        +O_{D,T,J}(1/R).
~~~

For fixed $D,T$, summing these terms over the eligible $m,x$ gives, in the limit, the corresponding truncation of $|J|Z_P$ in law and mean. This is [Chebotarev](https://arxiv.org/pdf/1803.02823#page=1) on a fixed finite Galois extension. The tests on $x$ and on $M$ are precisely the Frobenius fixed-point tests in (7) away from finitely many primes, and the sum is invariant under conjugation. The truncations in (7) converge in mean by the integrable count of terms, taking $T\to\infty$ before $D\to\infty$. The error bounds just proved now give convergence of means and convergence against every bounded Lipschitz function, hence the law in (1).

To compute $\mathbb E Z_P$, let $N_r(\sigma)$ count fixed roots of $P(X^r)$. Its mean is one by transitivity of the action and the orbit counting lemma. Formula (8) holds with $M_\sigma,I_\sigma$ in place of $M,I$. Indeed on the $r$ roots above a fixed $\alpha$, $\sigma$ acts as $j\mapsto c+u j$ on $\mathbb Z/r\mathbb Z$, with $u$ its cyclotomic action. There are $m=\gcd(u-1,r)$ fixed points exactly when $m\mid c$, which says that all $`m`$th roots of $\alpha$ are fixed. The same periodic averaging argument applies to $\sigma$, with the integrable term count controlling the $m$ tail and $\Pr(m\ell\mid M_\sigma)=1/\varphi(m\ell)$ controlling the prime tail. Thus $R^{-1}\sum_{r\le R}N_r(\sigma)$ tends in mean to $Z_P$, giving $\mathbb E Z_P=1$. This proves (1).

For (2), outside $q\mid M$ we have $N_{qj}=N_j$. The exceptional probability tends to zero by (5), so the law follows. The nonnegative averages of $N_j$ are uniformly integrable by convergence in law and of their means to the mean of the limit, so excluding this event also preserves their limiting mean. For $q\le L$ we can include the exceptional primes. In (8) for $r=qj$, the terms with $q\nmid m$ contribute nothing on this event. The part with $q\mid m$ has mean at most

~~~math
               q\sum_{\substack{m\le n\\q\mid m}}\mathbb E_n X_m ,
~~~

since $m/q$ must divide $j$. Above $L$ use (6). Through $L$ the cost is $O_P(1/\varphi(q))$ by (3) and $\varphi(qe)\ge\varphi(q)\varphi(e)$. This proves all claims for (2).

## Distribution of the contribution to one prescribed power

Assume $H=\ln M(\beta)<a<b<\ln2$. Use $L_n(y)=n^{-1}\ln s_n(y)$ for the log number of ordinary binary sums at $y$ divided by the width. In the [single prescribed power test (3)](a-harmonic-sum-over-multipliers-in-one-rate-interval.md#two-lower-bounds), take the same $q,R$ as in (2). Let $B_{n,p}$ count distinct $y$ satisfying

~~~math
       a\lt L_n(y)\lt b,\qquad L_n(y^q)\lt a,\qquad
       \mathop{\rm ord}_p(y^q)>p^{1/3},\qquad
       P(y^{qj})=0\ \text{for some }1\le j\le R .
~~~

Use the [piecewise linear function](a-harmonic-sum-over-multipliers-in-one-rate-interval.md#the-interval-traversed-by-one-polynomial) $F$ for $\beta$, so $\exp(nF(r/n))$ is the exact native support at a root of $P(X^r)$ for $r\le n$. Set

~~~math
            \lambda=\left|\{t\in(0,1]:a\lt F(t)\lt b\}\right|>0 .
~~~

This is ordinary length. Then

~~~math
           \boxed{\displaystyle
             \frac{q}{n}B_{n,p}\ \longrightarrow\ \lambda Z_P
                     \quad\text{in law},\qquad
             \mathbb E_n B_{n,p}\sim\lambda n/q
                          \quad(q\le n/(\ln n)^2).}                  \tag{9}
~~~

The mean again holds for larger $q$ when restricted to $q\nmid p-1$. The additional polynomial condition isolates just the stated family's contribution to the finite-field test.

To prove this, first remove a vanishing proportion of primes so all reductions of $\beta$ have order above $p^{1/3}$, by the [norm estimate for powers](a-harmonic-sum-over-multipliers-in-one-rate-interval.md#transferring-the-interval-to-a-prime). Also remove primes at which two different $P(X^r)$, $r\le n$, share a root. The integer resultants are nonzero by irreducibility and have log absolute value $O_P(n)$ by Hadamard's inequality on the Sylvester matrices. Hence this costs polynomially many primes. For all $j\le R$ and each $y$ counted by $N_{qj}$, its $`q`$th power is a root of $P(X^j)$ and has order at least that of $y^{qj}$. Also $L_n(y^q)\le F(j/n)<a$ eventually, uniformly since $j/n\le1/q\to0$ and $\limsup_{t\downarrow0}F(t)\le H$.

For fixed small $\epsilon>0$ we can impose
$L_n(y)>c$ whenever $F(r/n)\ge c+\epsilon$, for either $c=a$ or $c=b$, at every root of every $P(X^r)$ with $r\le n$. Indeed if $s=\exp(nF(r/n))$, use one representative of each native value. At a prime violating the bound, Cauchy–Schwarz gives at least $(s^2 e^{-cn}-s)/2$ unordered colliding pairs. Each pair costs $O_P(\ln(2n))$ primes by the norm bound in the linked argument. This excludes $O_P(n\ln(2n)e^{bn})$ primes, a vanishing proportion since $b<\ln2$. The reverse inequality $L_n(y)\le F(r/n)$ is automatic.

Consequently $B_{n,p}$ lies between the sums in (2) with $J$ given respectively by $a+\epsilon<F(t)<b$ and $a<F(t)\le b+\epsilon$, outside a vanishing proportion. These sets are finite unions of intervals since $F$ stays below $a$ near zero. The levels $a,b$ have measure zero. Indeed a constant interval in the [definition of the function](a-harmonic-sum-over-multipliers-in-one-rate-interval.md#the-interval-traversed-by-one-polynomial) requires $U_k^{k+1}=U_{k+1}^k$ for the native support counts. Unique factorization gives $U_k=m^k$, $U_{k+1}=m^{k+1}$ with integral $m$, forcing $m=2$ since $1<U_k\le2^k$. The only possible constant level is $\ln2$. Positivity of $\lambda$ follows by continuity and $F(1)=\ln2$.

Let $\epsilon$ tend to zero after taking the width limit. Both limiting laws approach $\lambda Z_P$, giving the asserted law by the bounds. In the cases with convergence of means, the total sum in (2) for $J=[0,1]$ divided by $R$ is uniformly integrable, so all the exclusions above cost $o(1)$ in normalized mean as well. This proves (9).

## A sharp tail independent of the family

The random variable in (7) satisfies

~~~math
       \boxed{\displaystyle
       \lim_{t\to\infty}
            \frac{\ln\Pr(Z_P>t)}{\ln t\,\ln\ln t}
                   =-\frac{2}{\ln2}.}                               \tag{10}
~~~

In particular it has every fixed power moment and no positive exponential moment. We prove the two directions separately.

**Upper bound.** For each fixed root $\alpha$ the admissible integers $m$ in (7) are almost surely the divisors of a single positive integer. They form a finite set closed under divisors and least common multiples. For the latter assertion take the least common multiple $l$ of two admissible $m_1,m_2$. All $`l`$th roots of unity are fixed. Bézout applied to $l/m_1,l/m_2$ constructs a fixed $`l`$th root of $\alpha$ from fixed $`m_i`$th roots. Write $\tau(m)$ for the number of positive divisors of $m$. Dropping the products in (7), applying the power mean inequality over at most $d$ roots and bounding the probability of each largest admissible $m$ by the probability that $m$ is admissible gives, for integers $k\ge2$,

~~~math
             \mathbb E Z_P^k
                 \ll_P d^{k-1}\sum_{m\ge1}\frac{\tau(m)^k}{m\varphi(m)} .
~~~

The logarithm of this sum is $`O(k\ln(2k)\,2^{k/2})`$. Indeed each Euler factor is

~~~math
            1+\frac{1}{1-1/\ell}\sum_{j\ge1}\frac{(j+1)^k}{\ell^{2j}} .
~~~

At primes $\ell\le2^{k/2}$ use $(j+1)^k\le k!\binom{j+k}{k}$ and sum at $1/4$, for a logarithmic cost $O(k\ln(2k))$ per prime. At larger primes successive terms from $j=1$ have ratio at most $(3/2)^k/\ell^2\le(3/4)^k$. Their total logarithmic cost is $O(\sum_{\ell>2^{k/2}}2^k/\ell^2)=O(2^{k/2})$. Take $k$ the integer part of $(1-\epsilon)(2/\ln2)\ln\ln t$ with $0<\epsilon<1$. Markov's inequality gives the upper limit in (10) on letting $\epsilon$ decrease to zero.

**Lower bound.** Put

~~~math
        z=\frac{1+\epsilon}{\ln2}\ln t\,\ln\ln t,\qquad
                             m=\prod_{\ell\le z,\ \ell\ {\rm prime}}\ell .
~~~

Require $\sigma$ to fix $K(\mu_m,\beta^{1/m})$ pointwise. This has probability at least $1/(d m^2)$. All $\ell>z$ are unramified in this field for large $z$, since the only possible new ramification over $K$ is above $m$. Its intersection with $\mathbb Q(\mu_\ell)$ is trivial, so conditionally $\Pr(\ell\mid M_\sigma)=1/(\ell-1)$. With conditional probability at least one half the sum of $1/\ell$ over the $\ell>z$ dividing $M_\sigma$ is bounded by one, by its expected value. The product of the corresponding factors $1-1/\ell$ is then at least $e^{-2}$. The product through $z$ is at least $1/\lfloor z\rfloor$ by including all integers from two through $\lfloor z\rfloor$. Thus the single root $\beta$ and all divisors of $m$ give

~~~math
                     Z_P\ge e^{-2}\tau(m)/z .
~~~

By the prime number theorem $\ln m\sim z$ and $\ln\tau(m)=(\ln2)\pi(z)=(1+\epsilon+o(1))\ln t$. The last display exceeds $t$ for large $t$, proving the lower limit by letting $\epsilon$ decrease to zero.

## A tail test using no polynomial list

Let $B^{\rm all}_{n,p}$ count the same multipliers as in (9) with the polynomial condition removed. Let $q_n$ be any prescribed primes tending to infinity with $q_n=o(n)$. If the infimum $h$ of positive log Mahler measures of algebraic units is below $a$, primitive descent gives one fixed family to which (9) applies. For every fixed $t$ the open-set bound for convergence in law gives

~~~math
             \liminf_{n\to\infty}
                  \Pr_n\!\left(\frac{q_n}{n}B^{\rm all}_{n,p}>t\right)
                           \ge\Pr(\lambda Z_P>t).
~~~

Since $\lambda>0$, the right side has the same logarithmic asymptotic (10). Thus a sufficient estimate for $h\ge a$ would be an upper bound of

~~~math
         \exp\!\left(-\left(\frac{2}{\ln2}+\epsilon\right)
                                      \ln t\,\ln\ln t\right)
~~~

on the left side for some fixed $\epsilon>0$ and arbitrarily large $t$. A bounded positive exponential moment of $q_n B^{\rm all}_{n,p}/n$ along an unbounded sequence of widths would suffice. The missing upper bound concerns all eligible multipliers. The limit (9) controls a single fixed family.
