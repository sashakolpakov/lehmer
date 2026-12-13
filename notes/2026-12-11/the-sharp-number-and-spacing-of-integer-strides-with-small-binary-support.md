# The sharp number and spacing of integer strides with small binary support

Let $n=\lfloor\log_2 p\rfloor$. Write $K_m(x)$ for the number of ordinary binary sums of $1,x,\ldots,x^{m-1}$ in the prime field, and write $K(x)=K_n(x)$. Fix $C\ge1$. There is a constant $A=A(C)$ and a set of primes of relative density one on which the following holds simultaneously for every $y$ of order greater than $2n^2$. Consider the set of integers
```math
    \mathcal E(y)=\{1\le q\le n^C:K(y)K(y^q)\lt p/n^A\}.
```
It has at most
```math
                \exp\!\left((\ln 2+o(1))\frac{\ln n}{\ln\ln n}\right)       \qquad(1)
```
members. The leading constant is attained on a positive-density set of primes using actual high-order multipliers with both supports at most $p^{\log_2\lambda+o(1)}$, where $\lambda=1.17628\ldots$ is Lehmer's Salem number. The $o(1)$ in the upper bound is uniform in the mark.

There is also a local restriction. For any fixed integer $s\ge1$ and any $\varepsilon>0$, every run of $s$ consecutive strides starting above $n^{1/s+\varepsilon}$ and ending at most $n^C$ has a member outside $\mathcal E(y)$. Consequently, for this class of runs the original multiplier or one of those $s$ powers has at least $\sqrt p/n^{A/2}$ ordinary endpoints. The exponent $1/s$ cannot be decreased. Indeed a common run can start at order $n^{1/s}/\ln n$ and have every product at most $p^{2\log_2\lambda+o(1)}$ on a positive-density set of primes. At any fixed target strictly between $\log_2\lambda$ and $1/2$, the run can start at a sufficiently small constant times $n^{1/s}$ with all the individual supports below that target power of $p$.

## One native factor controls every observed exception

Let $c_m(x)$ be the fair-word collision probability and $u_m(x)=c_m(x)-2^{-m}$ its contribution from pairs of distinct words. Write $u=u_n(y)$. For $u=0$ the original support is $2^n$ and the product exception set is empty. For $u>0$ we construct one nontorsion algebraic unit $\alpha$ of degree $d\le n$ whose minimal polynomial vanishes at $y$ modulo $p$. Put $H=\ln M(\alpha)>0$. On the specified set of primes the construction guarantees, for every $q\le n^C$ and $m\le n$,
```math
     u\,u_m(y^q)>n^{A-2}/p
       \quad\Longrightarrow\quad
     M(\alpha^q)\le\sqrt m.                                                \qquad(2)
```
The constants can be enlarged throughout. A width-one word has no nonzero return. When $K(y)K(y^q)<p/n^A$, both supports are at most $p/n^A$. Cauchy–Schwarz and $2^{-n}<2/p$ give $u_n(x)\ge 1/(2K(x))$ for both marks, so (2) applies.

Here is a weighted sieve proof of the simultaneous choice. Sample two independent polynomial differences $F,G$ of independent fair binary words, using width $n$ for $F$ and width $m$ for $G$. For nonzero $F$ strip the initial monomial and leading sign, and list all its noncyclotomic irreducible factors $P$. Each is a monic integer unit polynomial with $\deg P\le n$ and $M(P)\le\sqrt n$ by Jensen and Parseval. A nonzero signed return at the given mark always contributes a marked factor: $\Phi_a\mid F$ implies $a\le2\varphi(a)^2\le 2n^2$, and any reduced root of $\Phi_a$ has order dividing $a$.

For each $P$ with root $\beta$, use the resultant of $P(X)$ and $G(X^q)$ only when $G\ne0$ and $M(\beta^q)>\sqrt m$. It is a nonzero integer, since every nonzero signed $G$ of width $m$ has measure at most $\sqrt m$. Its logarithmic absolute value is at most
```math
                  (\deg P)\ln m + q(m-1)\ln M(P).
```
Thus it can charge only $n^{O_C(1)}$ primes in the dyad $[2^n,2^{n+1})$. Sum the expected divisibility indicators over all listed factors, $q\le n^C$, and $m\le n$. The sum of these charges over dyadic primes is $n^{O_C(1)}$. Markov's inequality discards $O_C(2^n/n^2)$ primes so that the entire charge at each remaining prime is at most $n^{B_C}/p$, for a constant $B_C$. This one set serves every mark and every later choice of strides.

Condition now on $F$ being a nonzero return at $y$, an event of probability $u$, and fix a deterministic choice of one marked factor from each such $F$. For a particular $q,m$, the conditional probability that this choice has $M(\beta^q)>\sqrt m$ is at most $`n^{B_C}/[p u\,u_m(y^q)]`$ when the denominator is positive. On that event an independently sampled nonzero return $G$ at $y^q$ would put the given prime in the resultant charge. There are at most $n^{C+1}$ tested pairs. Choose $A>B_C+C+5$. A union bound gives positive conditional probability of avoiding all the high-measure events for the pairs on the left of (2). One factor from the conditional sample gives the asserted $\alpha$ for every such pair.

## All exceptional strides are small multiples of divisors of one degree

The **same integer $d\le n$** works for every exceptional stride at $y$. More precisely, take a positive absolute function $v(n)\asymp(\ln\ln n/\ln n)^3$ for large $n$, with $\ln M(\gamma)\ge v(n)$ for every nontorsion algebraic unit of degree at most $n$. This is the uniform form of Dobrowolski's bound, including bounded degrees by reducing the absolute constant. For every tested width and stride we have
```math
      u\,u_m(y^q)>n^{A-2}/p
          \quad\Longrightarrow\quad
      \frac{q}{\gcd(q,d)}\le\frac{\ln m}{2v(n)}.                         \qquad(3)
```
In particular every member of $\mathcal E(y)$ is a divisor of $d$ times an integer at most $V_n=(\ln n)/(2v(n))$. [Voutier's effective height bound](https://arxiv.org/abs/1211.3110)

Here is the relative norm argument. Put $K_0=\mathbb Q(\alpha^q)$, $e=[\mathbb Q(\alpha):K_0]$, $t=\gcd(e,q)$, and $N=N_{\mathbb Q(\alpha)/K_0}(\alpha)$. Then $N^q=(\alpha^q)^e$. Choose integers $b,c$ with $be+cq=t$. The unit $\gamma=N^b(\alpha^q)^c\in K_0$ satisfies $\gamma^q=(\alpha^q)^t$. It is nontorsion and its absolute logarithmic height is $t h(\alpha)$. Therefore
```math
       \ln M(\alpha^q)=[K_0:\mathbb Q]\,q h(\alpha)
          \ge (q/t)\ln M(\gamma)
          \ge \frac{q}{\gcd(q,d)}v(n),
```
where $e\mid d$ implies $t\mid\gcd(q,d)$. Combine this lower bound with (2). The use of the degree of a single marked factor is what lets (3) compare strides chosen after seeing the prime and the binary supports. [Earlier use of the relative norm at rough strides](../2026-12-09/what-several-deficient-prime-strides-force-at-the-original-binary-endpoint.md#a-relative-norm-detects-complete-splitting-at-a-rough-stride)

It follows that $|\mathcal E(y)|\le V_n\tau(d)$, where $\tau(d)$ counts the positive divisors of $d$. The factor $V_n$ is polylogarithmic in $n$. Wigert's maximal-order bound for $\tau(d)$, uniformly for $d\le n$, proves (1). [Wigert's maximal divisor order, reviewed by Buttkewitz et al.](https://www.ford126.web.illinois.edu/wwwpapers/ddn.pdf#page=1)

For a restriction on locations note that the lcm of any $s$ exceptions is at most $d V_n^s$, because each $q_i$ divides $`d\,(q_i/\gcd(q_i,d))`$. For $s$ consecutive integers at least $T$, their lcm is at least $T^s/(s-1)!$. For each prime power $\ell^j$, at most $\lceil s/\ell^j\rceil$ terms are divisible by it, and the excess after allowing the largest exponent is at most $\lfloor(s-1)/\ell^j\rfloor$. This proves the factorial denominator prime by prime. Since $d\le n$ and $V_n$ is polylogarithmic, the claimed run bound follows. Two distinct exceptions of size at least $T$ must differ by at least $T^2/(d V_n^2)$, since their gcd divides their difference.

The same degree gives a test inside the original word. If $q/\gcd(q,d)>\ln m/(2v(n))$, then $u_m(y^q)\le n^{A-2}/(pu)$. Any collision of two different width-$`m`$ words contributes at least $2/4^m$. Thus $4^m n^{A-2}<2pu$ guarantees that every word on this progression has a distinct reading under the displayed degree condition. At $m=\lceil n/q\rceil$ these two inequalities give full dissociation in each individual residue class of positions modulo $q$ in the original window. Independence across classes would require an additional argument.

## Constructions attaining the count and the run exponent

Write $\lambda$ for Lehmer's degree-ten Salem unit. Its native ordinary support satisfies $|S_m(\lambda)|\le C_0(1+m)^{10}\lambda^m$ by counting lattice points in the conjugate box. At a prime admitting a reduction $z$ of $\lambda$, suppose $y^r=z$. Grouping the sites by exponent modulo $r$ gives, for $r\le n$,
```math
       K(y)\le\lambda^n \exp\bigl(O_\lambda(r\ln(2+n/r))\bigr).
```
Indeed the $r$ class lengths sum to $n$ and every class reads a scaled binary sum at $z$. The same estimate holds at $y^q$ with $r$ replaced by $r/q$ for every $q\mid r$. Thus $r=o(n)$ puts all these supports below $p^{\log_2\lambda+o(1)}$. On split primes the order of $z$ exceeds $2n^2$ after a density-zero exclusion: in a dyad the norms of $\lambda^j-1$ for $1\le j\le 2n^2$ have total logarithm $O(n^4)$ at this fixed source. The order of any chosen preimage is at least that of $z$. [Lehmer's Salem number and its conjugates](https://www.maths.ed.ac.uk/~chris/papers/Salem_survey290115.pdf)

For the count, take the largest initial primorial at most $n/\ln n$, with last prime $z_0$. The prime number theorem gives $z_0\sim\ln n$ and $\pi(z_0)\sim\ln n/\ln\ln n$. Remove its factors dividing $p-1$, leaving $r$ squarefree and coprime to $p-1$. At all but a density-zero set of primes the number removed is $o(\pi(z_0))$. Indeed the dyadic prime average of this count is $O(\sum_{\ell\le z_0}1/(\ell-1))=O(\ln\ln(3z_0))$ by Brun–Titchmarsh, and Markov's inequality applies. Take the positive-density set of split primes for $\lambda$ outside these exceptions. The $`r`$th power map is a permutation, furnishing a preimage $y$ of $z$. Every one of the $2^{(1-o(1))\pi(z_0)}$ divisors of $r$ qualifies for $\mathcal E(y)$, since $2\log_2\lambda<1$. These strides are all at most $n$.

For the run fix $s$ and put $R=n^{1/s}/\ln n$, $z_1=(\ln n)/(4s)$ and $W=\mathrm{lcm}(1,\ldots,\lfloor z_1\rfloor)$. Take $T=W\lceil R/W\rceil$, so $T\sim R$ by $\ln W\sim z_1$. Put $r=\mathrm{lcm}(T+1,\ldots,T+s)\le (T+s)^s=o(n)$. For all sufficiently large $n$ its prime-power part supported on primes through $z_1$ is exactly $M=\mathrm{lcm}(1,\ldots,s)$: $T$ is divisible by higher powers of each small prime dividing an $i\le s$ than $i$ is; every other prime up to $z_1$ divides $T$ and cannot divide $T+i$.

At all but a density-zero set of primes one has $\gcd(r/M,p-1)=1$. In fact $r$ is fixed within a dyad and its primes $\ell>z_1$ satisfy $`\sum_{\ell\mid r,\,\ell>z_1}1/(\ell-1)\ll\ln r/(z_1\ln z_1)=o(1)`$. The Brun–Titchmarsh bound is uniform here because those moduli are at most $T+s=n^{O(1)}$. Intersect the remaining primes with those splitting in a fixed normal closure of $\mathbb Q(\lambda^{1/M})$. Reduce $\lambda^{1/M}$ there and take its unique $`(r/M)`$th root in the prime field. This constructs a high-order $y$ with $y^r=z$ and the asserted support throughout the run. For a fixed target $a>\log_2\lambda$ take $R=c_s n^{1/s}$ instead, with $c_s>0$ small enough for the error $O_\lambda((r/n)\ln(2+n/r))$ in the rate to fit below $(a-\log_2\lambda)\ln2$. The same bound works at each $y^{T+i}$.

The bounds control how often a small original binary support can persist under changes of stride. They leave open an exponential lower bound at stride one for every high-order multiplier.

## A criterion using a strict saving in the divisor count

Fix any $0<\kappa<\ln 2$. Lehmer's conjecture is equivalent to the following assertion. There exist $0<a<1/2$ and a density-one set of primes such that for every sufficiently large prime of this set and every $y$ of order greater than $p^{1/3}$,
```math
   \#\{1\le q\le n: K(y)\le p^a,\ K(y^q)\le p^a\}
       \le \exp\!\left((\ln2-\kappa)\frac{\ln n}{\ln\ln n}\right).       \qquad(5)
```
The parameter $a$ may depend on $\kappa$, and a single choice of $\kappa$ suffices. Unconditionally (1) gives the upper coefficient $\ln2+o(1)$ at every fixed $a<1/2$ because $p^{2a}<p/n^A$ eventually. The strict saving in (5) is unproved.

In one direction the finite-field implication of Lehmer gives $K(y)>p^a$ on a density-one set of primes for a sufficiently small fixed $a$ at orders greater than $p^{1/3}$. In applying the published statement take, for example, its exceptional-prime counting exponent $1/2$. The order threshold in its definition of a bad prime is eventually less than $p^{1/3}$. Its words through degree $\lfloor\log_2p\rfloor$ have one more site than ours, which changes the support by a factor at most two. Shrinking $a$ absorbs this factor. [Finite-field formulation, Theorem 4](https://arxiv.org/pdf/1810.13363#page=3)

Conversely, if Lehmer fails, fix any $a>0$ and choose a single nontorsion algebraic unit $\beta$ with $\log_2 M(\beta)<a$. Nonunits have measure at least two. For this fixed source the conjugate lattice box gives $|S_m(\beta)|\le C_\beta(1+m)^{\deg\beta} M(\beta)^m$. Repeat the primorial construction on split primes for $\beta$. We may insist that its reduction has order greater than $p^{1/3}$: summing the logarithms of the nonzero norms of $\beta^j-1$ up to $j\le 2^{(n+1)/3}$ costs $O_\beta(2^{2n/3})$ in the dyad. The bad primes have density zero. Thus a positive-density set of primes has one high-order $y$ and at least $\exp((\ln2-o(1))\ln n/\ln\ln n)$ distinct strides, all with both supports at most $p^a$. In fact the multipliers $y^q$ so obtained are distinct and have the same order as $y$, since all those $q$ divide an integer coprime to $p-1$. This contradicts (5) on any density-one set of primes. The argument uses no hypothesis that the small-measure unit is Salem.
