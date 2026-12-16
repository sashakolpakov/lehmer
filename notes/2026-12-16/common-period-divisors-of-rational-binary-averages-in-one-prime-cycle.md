# Common period divisors of rational binary averages in one prime cycle

Let $n=\lceil\log_2p\rceil$ and let $S_m(x)$ be the ordinary subset sums of $1,x,\ldots,x^{m-1}$ in $\mathbb F_p$. Put $D_m(T)=1+T+\cdots+T^{m-1}$. Consider observations made at the **same** nonzero multiplier $x$ of the form

~~~math
        v W_m(x)=u D_m(x),\qquad
        W_m(T)=\sum_{j=0}^{m-1}\epsilon_j T^j,\quad
        \epsilon_j\in\{0,1\},\quad \gcd(u,v)=1,\quad v\ge2 .          \tag{1}
~~~

Require a single prime $\ell$ to divide each observed denominator $v$. The numerators, denominators, words and lengths can otherwise vary freely. At $u/v=1/2$, (1) says a word with all coefficients in $\{-1,1\}$ evaluates to zero. Using (1) also covers lengths at which the geometric sum vanishes.

* At every sufficiently large prime and every multiplier of order at least $n$, suppose the observed lengths $m\le n$ have gcd one. If each witnessing word has $J$ runs of ones and $2(vJ+|u|)\le65536$ for every observation, then $|S_n(x)|>e^{n/55}$.
* Fix $B>0$. On a set of primes of relative density one, at every nonzero multiplier simultaneously, observations with $m\le n$ and $\max(v,|u|)\le n^B$ whose lengths have gcd one give $|S_n(x)|\ge\sqrt p/(\ln p)^{O_B(1)}$. All binary words are allowed. An arbitrary number of observed lengths may enter their gcd.

Consequently at the eligible inputs in the second statement, the cyclotomic sum constructed from the actual support sizes agrees with the full Kontsevich–Zagier value at order $n+1$ for every fixed threshold $0<\lambda<(\ln2)/4$ and all sufficiently large primes in the stated set. This follows by splitting a full word into blocks as in the one-root criterion. [Cyclotomic sum and block estimate](one-root-of-unity-for-exponential-binary-growth-in-a-prime-cycle.md)

## The period in a finite polynomial ring

Let $P$ be any monic irreducible unit polynomial, and let $\alpha$ be a complex root. If (1) holds at $\alpha$, reduction in $\mathbb Z[\alpha]/\ell\mathbb Z[\alpha]=\mathbb F_\ell[T]/(\bar P)$ gives $\bar P\mid D_m$ because $\ell\nmid u$. Thus $T^m=1$ modulo $(T-1)\bar P$. In that quotient $T$ is a unit, and its multiplicative order $b_\ell(P)$ is at least $\deg P+1$ by polynomial degree. All lengths observed at this source are multiples of that same integer. In particular, for gcd one, each polynomial has at least one observed length for which $\bar P\nmid D_m$. For fixed small Salem numbers the corresponding period at two is also sufficient for all sufficiently long Littlewood returns. [Fixed-source period at two](../2026-12-09/exact-parity-omissions-and-littlewood-multiples-at-a-small-salem-number.md)

For a nontorsion $\alpha$ the period also satisfies

~~~math
                       b_\ell(P)\ln M(P)\ge (\deg P)(\ln2)/2.          \tag{2}
~~~

Indeed $\alpha^b=1+\ell\gamma$ in $\mathbb Z[\alpha]$ for $b=b_\ell(P)$. For $\ell\ge3$, the absolute norm of $1-\alpha^b$ is at least $\ell^d$ and at most $2^d M(P)^b$, where $d=\deg P$. For $\ell=2$ square the identity, giving $1-\alpha^{2b}\in4\mathbb Z[\alpha]$. Its norm is at least $4^d$ and at most $2^d M(P)^{2b}$. Both norms being bounded are nonzero whenever used.

## Lifting all the runs at every prime

If $|S_n(x)|\le e^{n/55}$ at order at least $n$, the all-prime inverse supplies a nontorsion unit polynomial $P$ marking $x$, of degree $d\le(\ln p)/12$ and log measure $H<3/160$. Multiplying (1) by $1-x$ gives a vanishing polynomial $A=(1-T)vW_m-u(1-T^m)$ of degree at most $m$. Each run supplies two endpoints, so $\|A\|_1\le 2(vJ+|u|)$. If $A(\alpha)\ne0$, the norm of $A(\alpha)$ is a nonzero integer divisible by $p$, and

~~~math
             \ln |N(A(\alpha))|\le d\ln65536+nH<\ln p
~~~

for sufficiently large $p$, since $16\ln2/12+3/(160\ln2)<1$. Hence every observation lifts to the same $\alpha$, and $1-\alpha\ne0$ permits cancellation. Their gcd must be divisible by $b_\ell(P)\ge2$. More precisely (2) forces that gcd to exceed $(80\ln2/3)d$ at such a slow mark. [All-prime inverse at the stated rate](../2026-12-15/erasing-binary-positions-to-separate-the-two-halves-of-an-ordinary-sum.md#positive-ordinary-growth-from-a-relation-beyond-the-word)

## Lifting arbitrary words on a density-one set

Work on $X=2^{n-1}<p\le2X$. The catalogue for ordinary binary collisions gives $O(n^2 V)$ monic irreducible factors marking every nonzero multiplier with $|S_n(x)|\le V$, for $2\le V\le\sqrt X$. They have degree at most $n$ and log measure at most $(\ln n)/2$. For each factor with $|S_n(\alpha)|\ge\lceil2V\rceil$, the merger estimate costs $O(V\ln(2n))$ primes. The remaining factors all have measure below three for sufficiently large $n$ and number $\exp(O(n/\ln(2n)))$. These bounds permit cyclotomic factors. [Catalogue and merger estimate](ordinary-binary-growth-from-one-nonintegral-rational-digit-sum.md#a-small-catalogue-without-a-specified-collision-width)

For a remaining $P$, enumerate each $m,u,v$ in the given ranges and each prime $\ell\mid v$ for which $\bar P\nmid D_m$ and $\ell\nmid u$. For every native value $z=W_m(\alpha)$ the integer $N(vz-uD_m(\alpha))$ is nonzero by reduction at $\ell$ in the order. There are at most $\lceil2V\rceil$ native values at any $m$, since $m\le n$. Their reductions include all modular readings at any reduction root of $P$. The norm has log absolute value at most $d\ln(n(v+|u|))+n\ln M(P)=O_B(n\ln(2n))$. Thus its prime divisors in the dyad number $O_B(\ln(2n))$. There are only polynomially many choices of the four parameters. For observations with gcd one the period argument ensures at least one of the enumerated events. Altogether the count of exceptional primes on the dyad is at most

~~~math
 O(n^2 V^2\ln(2n))+\exp(O_B(n/\ln(2n)))V .
~~~

Taking $V=\sqrt X/n^3$ costs $o(X/\ln X)$ primes. Removing them on all dyads proves the second statement. It remains open whether modular obstructions of this kind, or the other known growth criteria, cover all eligible slow candidates.
