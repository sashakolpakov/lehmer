# Large prime divisors of the first cyclic resultants

Let $P$ be the minimal polynomial of a nontorsion algebraic unit, $d=\deg P$ and $0<H=\log M(P)\le B$ for a fixed $B$. Set $U_m=|\operatorname{Res}(P,\Phi_m)|$ and

~~~math
 B_d=\prod_{n\le d}|\operatorname{Res}(P,X^n-1)|
     =\prod_{m\le d} U_m^{\lfloor d/m\rfloor}.
~~~

All products over indices start at one. For a set $S$ of rational primes let $U_m(S)$ retain the entire part of $U_m$ supported on primes outside $S$ that do not divide $m$. These primes give reductions of the unit having exact order $m$ in a finite field. Write $B_d(S)=\prod_{m\le d}U_m(S)^{\lfloor d/m\rfloor}$.

* If $Y=d^{o(1)}$ and $S$ consists of all primes at most $Y$, then $\log(B_d/B_d(S))=o_B(d^2H)$.
* For every $0<a<e^{-1/2}$, there is $c_a>0$ such that, uniformly in the unit and the selected primes, for all sufficiently large $d$,

~~~math
 |S|^2\sum_{\ell\in S}\log\ell\le d^a
 \quad\Longrightarrow\quad
 \log B_d(S)\ge c_a d^2H.                                           \tag{1}
~~~

In particular the primes exceeding $d^{1/5}$ retain this positive fraction. More generally the cutoff can be $d^\delta$ for any fixed $\delta<e^{-1/2}/3$. Write $A_d=B_d(\varnothing)$, $\omega(A_d)$ for its number of distinct prime factors, and $\operatorname{rad}(A_d)$ for their product. Taking $S$ to contain precisely these factors in (1) gives the unconditional squarefree lower bound

~~~math
 \omega(A_d)^2\log\operatorname{rad}(A_d)\ge d^{e^{-1/2}-o_B(1)},
 \qquad
 \log\operatorname{rad}(A_d)\ge d^{e^{-1/2}/3-o_B(1)} .               \tag{2}
~~~

The last inequality uses $\omega(A_d)\log 2\le\log\operatorname{rad}(A_d)$. The untrimmed product has $\log B_d\asymp_B d^2H$. Proving $\log B_d(S)\gg d^2$ in (1), even just for $S=\{\ell:\ell\le d^{1/5}\}$, remains equivalent to the uniform positive height gap. [Integer product comparison, equation (8)](reading-a-square-root-window-of-cyclotomic-resultants-from-the-local-modular-forms.md)

## Counting the orders hit by the selected primes

Fix $0<\gamma<1$ and $T\ge1$. Suppose $m\le d$ has a prime divisor $q>d^\gamma$ and some $\ell\in S$ divides $U_m$. Orders for which $q=\ell$ account for at most $|S|d^{1-\gamma}$ indices. Otherwise a common root of $P$ and $\Phi_m$ modulo $\ell$ has multiplicative order $r=m/\ell^{v_\ell(m)}$. Indeed in characteristic $\ell$ the roots of $\Phi_{r\ell^j}$ for $(r,\ell)=1$ are the primitive $r$th roots. In particular $q\mid r$. The irreducible factor of $P\bmod\ell$ containing this root has degree $f=\operatorname{ord}_r(\ell)$, divisible by $\operatorname{ord}_q(\ell)$.

If $\operatorname{ord}_q(\ell)\le T$, then $q$ divides $\prod_{1\le j\le T}(\ell^j-1)$. Its log size is at most $T(T+1)\log\ell/2$. Each distinct $q$ costs at least $\gamma\log d$, and has at most $d^{1-\gamma}$ multiples through $d$. If $\operatorname{ord}_q(\ell)>T$, at most $d/T$ distinct irreducible factors can occur at this $\ell$. Each supplies just one $r$, and then at most $1+\log_2 d$ choices of $m=r\ell^j$. Thus the number of indices of the indicated kind is at most

~~~math
 |S|d^{1-\gamma}
 +\frac{d^{1-\gamma}T(T+1)}{2\gamma\log d}\sum_{\ell\in S}\log\ell
 +\frac{d|S|(1+\log_2 d)}{T}.                                        \tag{3}
~~~

In (1) take $\max(1/2,a)<\gamma<e^{-1/2}$ and select $\kappa>0$ with $a+2\kappa<\gamma$. The empty $S$ has no incidences. Otherwise (3) is $o(d)$ at $T=|S|d^\kappa$, using $|S|^3\log2\le d^a$. Meanwhile an integer $m\le d$ has at most one prime divisor above $d^\gamma$. The number having such a divisor is

~~~math
 \sum_{d^\gamma<q\le d\atop q\ \mathrm{prime}}\lfloor d/q\rfloor
       =d\log(1/\gamma)+o(d).
~~~

This follows from Mertens' second theorem, with the floor error at most $\pi(d)=o(d)$. The coefficient exceeds $1/2$. [Mertens' prime sums](https://wiki.math.ntnu.no/_media/ma3150/2019v/chebyshev_mertens.pdf)

For each fixed $0<\epsilon<1$, all but at most $d/2+o_\epsilon(d)$ orders have $\log U_m>(1-\epsilon)\varphi(m)H$. Remove these possible exceptions and the $o(d)$ incidences from (3). On at least $(\log(1/\gamma)-1/2-o_\epsilon(1))d$ remaining indices, $U_m>1$ and all its prime divisors lie outside $S$. Bateman's estimate $\#\{m:\varphi(m)\le v\}=O(v)$ shows that a positive fraction of those indices have $\varphi(m)\gg_a d$. Their aggregate logarithm is $\gg_a d^2H$, even with every multiplicity set to one. [Exceptional-order estimate](../../research/lehmer-mahler-measure/only-unit-circle-conjugates-contribute-a-linear-exceptional-order-count.md) · [Bateman's totient count](https://doi.org/10.4064/aa-21-1-329-345)

Deleting the parts of all $U_m$ at primes dividing $m$ costs $o_B(d^2H)$ altogether. Indeed the existing bound has this error with weights $\lfloor d/\varphi(m)\rfloor$ over $\varphi(m)\le d$, which dominate the present weights term by term. This proves (1). It also shows that, after the deletion, a positive fraction of the preceding indices still satisfy $\log U_m(S)\gg_a dH$, by discarding those with loss exceeding half their individual lower bound. [Simultaneous removal of the primes dividing each order](../../research/lehmer-mahler-measure/the-median-cyclotomic-resultant-at-the-degree-of-the-input.md#all-compact-congruences-at-once)

## Removing every prime below a subpower cutoff

For $Y=d^{o(1)}$ one has $|S|=d^{o(1)}$ and $\sum_{\ell\in S}\log\ell\le d^{o(1)}$, interpreting these as upper bounds. For every fixed $\gamma>0$ sufficiently small, (3) at $T=d^{\gamma/4}$ shows that only $o_\gamma(d)$ indices with a prime factor above $d^\gamma$ can be hit. Of the remaining integers, those exceeding $d/\log d$ use at least $\log d-\log\log d$ in prime-power contributions to their logarithm. Summed over all $m\le d$, the contribution from primes $q\le d^\gamma$ is at most

~~~math
 d\sum_{q\le d^\gamma\atop q\ \mathrm{prime}}\frac{\log q}{q-1}
       = (\gamma+o(1))d\log d
~~~

by Mertens' first theorem. Thus the set $I$ of all orders hit by $S$ has upper density at most $\gamma$ in this window. Sending $\gamma$ to zero gives $|I|=o(d)$. [Mertens' prime sums](https://wiki.math.ntnu.no/_media/ma3150/2019v/chebyshev_mertens.pdf)

For any set $I\subseteq[1,d]$ its entire logarithmic contribution is at most

~~~math
 \sum_{m\in I}\lfloor d/m\rfloor\log U_m
       \le d|I|H+O_B(d^{3/2}\log^2(3d)).
~~~

Indeed each weighted totient is at most $d$. For every $v\le d$ the one-sided squarefree cyclotomic product estimate bounds the sum of $\log U_m-\varphi(m)H$ over $I\cap[1,v]$ by $O_B(v\sqrt d\log(3d))$, since its total totient is $O(v^2)$. Sum these bounds by parts against the decreasing weights $\lfloor d/m\rfloor$, whose sum is $O(d\log(3d))$. The error is $o_B(d^2H)$ by Dobrowolski. Taking $|I|=o(d)$ and then removing the imprimitive factors as above proves the subpower assertion. [Squarefree product estimate (4)](../../research/lehmer-mahler-measure/the-median-cyclotomic-resultant-at-the-degree-of-the-input.md#a-bound-uniform-over-subsets-of-orders) · [Dobrowolski's degree bound](https://doi.org/10.4064/aa-34-4-391-401)

## A criterion for ordinary subset sums at the original prime

Fix $0<\delta<e^{-1/2}/3$, $A,J>0$, an integer $D_0\ge1$, and

~~~math
 0<\theta<\log\!\left(1/\max(1/2,3\delta)\right)-1/2 .
~~~

Take a prime $p$, put $n=\lceil\log_2 p\rceil$, and take $x\in\mathbb F_p^\times$ of order at least $n$. Suppose there is a nonempty finite list of integer polynomials $F_i$ with $F_i(x)=0\pmod p$, each of degree at most $An$ and coefficient one-norm at most $J$. For each $m$ put $G_m=\gcd_i|\operatorname{Res}(F_i,\Phi_m)|$, using zero when all the integers vanish. Mark $m$ if $G_m=0$ or $G_m$ has a prime divisor greater than $m^\delta$. Suppose at most $\theta L$ indices through $L$ are marked for every integer $D_0\le L\le n$. Then some constant $c=c(A,J,\delta,\theta,D_0)>0$ satisfies

~~~math
 \left|\left\{\sum_{j=0}^{n-1}b_jx^j:b_j\in\{0,1\}\right\}\right|
                      \ge e^{cn}.
~~~

Otherwise a sequence of such inputs has normalized logarithmic support tending to zero. The all-prime inverse supplies an irreducible nontorsion unit polynomial $P$ with $P(x)=0\pmod p$, $d=o(n)$ and $H\to0$. Its degree tends to infinity by bounded-degree coefficient finiteness. For every $F_i$ the resultant, if nonzero, is divisible by $p$ and has logarithm at most $d\log J+AnH=o(n)$. Thus $P$ divides every $F_i$. Choose $\gamma>\max(1/2,3\delta)$ with $\log(1/\gamma)-1/2>\theta$. Apply the order count with $S$ all primes through $d^\delta$ and choose $3\delta<a<\gamma$. More than $\theta d$ indices through $d$ have $U_m>1$ all of whose prime factors exceed $d^\delta$. Since $U_m$ divides $G_m$ whenever the latter is nonzero, every one of these indices is marked. This contradicts the hypothesis at $L=d$. The criterion uses only the sizes of prime divisors common to resultants of the given relations. It leaves open whether arbitrary multipliers supply such relations. [All-prime inverse for the ordinary word](../2026-12-15/how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md)
