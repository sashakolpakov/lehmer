# A divisor sieve for the drop between adjacent ordinary returns

## A condition on the multiplicative order

Let $p$ have $n$ bits, $p$ prime, and $x$ have order $R\ge n$ modulo $p$. Use $m=\lfloor n/2\rfloor\ge2$. Choose two independent ordered lists of $j$ uniform indices in $[0,m)$ with repetitions. Write $M_j$ for the probability that their sums of powers of $x$ agree. Put

~~~math
        W=-\ln M_m,\qquad K=\lceil 4m(\ln2)/W\rceil,\qquad
        \Delta=1-M_{m+1}/M_m .
~~~

Take $L=K$ or $L=\lceil9K/8\rceil$. The [original comparison](a-dimension-bound-for-the-drop-between-consecutive-ordinary-returns.md#only-two-integers-are-needed) and the [weaker comparison](a-random-quadratic-weight-for-the-two-count-test.md#from-the-exponential-average-to-adjacent-coefficients) ask for $\Delta\ge2^{-L}$ for every sufficiently large input with $K$ sufficiently large. Each would imply uniform exponential growth of ordinary subset sums.

**Theorem.** Put

~~~math
     Z=2^{L/2}/K,\qquad
     S_R(Z)=\sum_{\substack{b\mid R\\b\le Z}}\frac{\mu(b)^2}{\varphi(b)} .
~~~

Along every sequence with $K\to\infty$ and $\Delta<2^{-L}$ one has

~~~math
         \boxed{\displaystyle
                R\ge(1-o(1))\frac{mK}2\,S_R(Z).}                      \tag{1}
~~~

Here $\mu$ is the Möbius function and $\varphi$ is Euler's totient. This proves the required drop throughout $R\le(1-\epsilon)mK S_R(Z)/2$ for every fixed $\epsilon>0$ at all sufficiently large $K$, **without a width restriction**. In particular,

* If every prime through $Z$ divides $R$, the drop holds through $R\le(1-\epsilon)(\ln2)mKL/4$. Indeed $\sum_{b\le Z}1/b\ge\ln Z$, and grouping the reciprocals by their radical and allowing all positive powers of its primes bounds this sum above by $S_R(Z)$. Also $\ln Z\sim L(\ln2)/2$.
* Whenever $\sum_{\ell\mid R,\ \ell\ {\rm prime}}(\ln\ell)/\ell=o(K)$, the drop holds through $\varphi(R)\le(1-\epsilon)mK/2$. In fact (1) uses the full totient to relative error $o(1)$ in this regime.
* For the [earlier prime factor test](one-return-drop-controls-the-growth-of-every-larger-digit-alphabet.md#a-range-of-multiplicative-orders-at-arbitrarily-large-widths) one can now use the first $\lfloor e^{\sqrt K}\rfloor$ distinct prime divisors instead of the first $K$, taking all if fewer. If $P$ is that set, the drop holds whenever $R\prod_{\ell\in P}(1-1/\ell)\le(1-\epsilon)mK/2$.

For the last two consequences take any set $P$ of prime divisors. Include each $\ell\in P$ independently with probability $1/\ell$ in a squarefree product $b$. Its probability at any product on this set is $\prod_{\ell\in P}(1-1/\ell)/\varphi(b)$. If the expected log $\sum_{\ell\in P}(\ln\ell)/\ell$ is $o(K)$, then $\Pr(b\le Z)=1-o(1)$ by Markov. For the stated initial segment this expectation is $O(\sqrt K)$, by the elementary estimate below. Thus the contribution from this set alone suffices.

To see the estimate, put $J=\lfloor e^{\sqrt K}\rfloor$. Primes up to $J^2$ contribute $O(\ln J)$ since $\sum_{\ell\le y,\ \ell\ {\rm prime}}\lfloor y/\ell\rfloor\ln\ell\le\ln(\lfloor y\rfloor!)$ and $\lfloor y/\ell\rfloor\ge y/(2\ell)$. At most $J$ larger primes contribute at most $2(\ln J)/J$. In particular the same argument for all prime factors through $(\ln R)^2$ and the at most $\log_2 R$ larger ones gives the full totient conclusion when $\ln\ln R=o(K)$.

## The two quantities controlled by the drop

We first justify the simultaneous choice of a monic irreducible polynomial $Q$ with $Q(x)=0\bmod p$, with nontorsion unit roots, such that

~~~math
          d=\deg Q\ll m2^{-L},\qquad
          H=\ln M(Q)\le(1+o(1))W/m .                                 \tag{2}
~~~

Here $M(Q)$ is Mahler measure. Let $q$ be the first $j\ge1$ with $M_j\ge(2j)!/(2j)^{2j}$. By the [first crossing calculation](a-dimension-bound-for-the-drop-between-consecutive-ordinary-returns.md#only-two-integers-are-needed), $q\to\infty$, $q/m\to0$ and $W\ge2q-O(\ln q)$ along $K\to\infty$. The [dimension theorem (1)](a-dimension-bound-for-the-drop-between-consecutive-ordinary-returns.md#one-walk-at-the-same-prime) at $j=m$ gives a polynomial of degree at most $(2+o(1))m\Delta$ and an irreducible factor $Q$ vanishing at $x$ modulo $p$, with nontorsion unit roots and $H\le(2+o(1))q/m$. This proves both bounds in (2).

## A weighted cyclotomic estimate

Let $Q$ be any polynomial as in (2) with no size hypotheses on $H,d$. For **every** real $Z\ge1$ we have

~~~math
       \boxed{\displaystyle
              \ln p\le\frac{RH}{S_R(Z)}+O(dZ^2\ln(2Z)).}              \tag{3}
~~~

We give the Selberg sieve calculation since it is important that the weights may be fractional. Let $\mathcal D$ be the squarefree divisors of $R$ through $Z$ and $S=S_R(Z)$. Choose real $\lambda_b$ on $\mathcal D$ by

~~~math
         \sum_{\substack{b\in\mathcal D\\v\mid b}}
               \frac{\lambda_b}{b}=\frac{\mu(v)}{\varphi(v)S}
                      \qquad(v\in\mathcal D).
~~~

Inversion gives

~~~math
       \lambda_b=\frac{\mu(b)b}{\varphi(b)S}
            \sum_{\substack{u\mid R,\ u\le Z/b\\(u,b)=1}}
                                \frac{\mu(u)^2}{\varphi(u)} .
~~~

Thus $\lambda_1=1$ and $|\lambda_b|\le1$, since adjoining every divisor of $b$ to each $u$ in the last sum multiplies its weight by $b/\varphi(b)$ in $S$. Writing $[b,c]$ for the least common multiple, we obtain

~~~math
    \sum_{b,c\in\mathcal D}\frac{\lambda_b\lambda_c}{[b,c]}
      =\sum_{v\in\mathcal D}\varphi(v)
          \left(\sum_{\substack{b\in\mathcal D\\v\mid b}}
                       \lambda_b/b\right)^2
      =\frac1S,                                                       \tag{4}
~~~

by expanding $\gcd(b,c)$ as a sum of totients.

For $h\mid R$ set $\omega_h=(\sum_{b\in\mathcal D,\ b\mid R/h}\lambda_b)^2$. These numbers are nonnegative and $\omega_R=1$. For $z$ away from the $R$-th roots of unity put

~~~math
      U(z)=\sum_{h\mid R}\omega_h\ln|\Phi_h(z)|
          =\sum_{b,c\in\mathcal D}\lambda_b\lambda_c
                              \ln|1-z^{R/[b,c]}| .                    \tag{5}
~~~

Here $\Phi_h$ is the cyclotomic polynomial. The total weighted degree on the left is $R/S$ by (4). At each root $\beta$ of $Q$, use $z=\beta$ if $|\beta|\le1$, and $z=1/\bar\beta$ otherwise. The change from $U(z)$ to $U(\beta)$ adds $(R/S)\ln^+|\beta|$ because every zero in (5) is on the unit circle.

For $|z|\le1$ move to $\rho z$ with $\rho=e^{-1/R}$. For any $|\zeta|=1$,

~~~math
      |\zeta-\rho z|^2-\rho|\zeta-z|^2
                  =(1-\rho)(1-\rho |z|^2)\ge0.
~~~

The nonnegative weights on the left of (5) therefore give $U(z)\le U(\rho z)+1/(2S)$. On the right of (5), each factor now satisfies

~~~math
         \frac1{2Z^2}\le 1-e^{-1/[b,c]}
            \le |1-(\rho z)^{R/[b,c]}|\le 2.
~~~

There are at most $Z^2$ pairs. This gives the error in (3) on summing over the roots of $Q$. For the lower bound,

~~~math
     \sum_{Q(\beta)=0}U(\beta)=
         \sum_{h\mid R}\omega_h\ln|\mathop{\mathrm{Res}}(Q,\Phi_h)|\ge\ln p .
~~~

All resultants are nonzero integers, and $p$ divides the one at $h=R$ since $x$ has exact order $R$ and $p\nmid R$. This proves (3). Nonnegativity is needed only on the cyclotomic factors. Integrality of the sieve weights would have imposed an unnecessary restriction.

Finally the choice in (1) gives $d Z^2\ln(2Z)\ll m/K=o(m)$ by (2). Since $\ln p\sim2m\ln2$ and $W/m\sim4(\ln2)/K$, (3) proves (1). When $R$ is much larger than $mK S_R(Z)$ this argument leaves the drop unresolved.
