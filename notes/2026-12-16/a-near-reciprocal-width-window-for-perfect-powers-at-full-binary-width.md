# A shrinking window for exact powers of full-width subset counts

For an odd prime $p$ put $n=\lceil\log_2p\rceil$ and let $Y_n(x)$ count the distinct subset sums of $1,x,\ldots,x^{n-1}$ in $\mathbb F_p$. For an algebraic unit $\alpha$ write $s_m(\alpha)$ for the corresponding integer cardinality at a complex root and $h(\alpha)=\lim_m m^{-1}\ln s_m(\alpha)$. This limit exists by concatenation. Take an integer $q\ge3$. Suppose some nontorsion unit has $h(\alpha)<1/q$.

For each fixed $0\le\eta<1/2$ and each requested multiplicity $B\ge1$, there are infinitely many full binary widths $n$ and one integer $V_n$ at each such width with the following properties. Write $k=2^{v_2(n)}$. If $\eta=0$, then $k=1$. Otherwise $n^\eta\le k<2n^\eta$. For constants $C,c>0$ depending only on the fixed choices,
~~~math
      |\ln V_n-n/q|\le C\,\frac{k^2\ln\ln\ln n}{n},
             \qquad v_2(V_n)\ge cn .                                      \tag{1}
~~~
At a fixed positive proportion of primes in each selected dyad $(2^{n-1},2^n)$ there are at least $B$ distinct multipliers at **one exact odd order** $r>\sqrt p$ with $4r\mid p-1$. All satisfy
~~~math
                      Y_n(x)=V_n=Y_{n/k}(x^k)^k.                          \tag{2}
~~~
The multipliers may be taken to be a multiplicative coset of a prime-order subgroup with at most one point removed. Their full binary partitions coincide. The primes dividing $V_n$ lie in one fixed finite set. The implied constants and prime proportion can depend on the source, $q,\eta,B$. The widths and $V_n$ do not depend on a prime subsequently chosen in the dyad.

In particular a failure of the uniform positive gap forces (1) and (2) for **every** $q\ge3$. At $q=3,4,5,6$ they hold unconditionally by the degree-ten Salem source, whose log Mahler measure is below $1/6$ and bounds its native rate from above. The two-convergent argument below combines the short-width perfect-power construction with the full-width sieve on pairs of native endpoints. Requiring primitive coefficient pairs improves the error down to (1). [Short-width arithmetic construction](../2026-12-14/a-shrinking-arithmetic-window-for-perfect-power-subset-counts.md) · [Full-width shrinking window and native endpoint bounds](how-large-the-gaps-between-subset-counts-can-be-at-one-exact-order.md#one-prescribed-count-across-many-primes-with-a-shrinking-error)

## An irrational crossing and its integer counts

If $\alpha=\pm u^2$ in $\mathbb Q(\alpha)$, replace it by $u$. The new unit has $h(u)\le h(u^2)=h(\alpha)$ by splitting into even and odd sites and by complementing alternate bits when changing the sign of the multiplier. The absolute Weil height in the initial field halves at each step and the bounded-height list is finite there. We may thus suppose neither sign of $\alpha$ is a square in $K=\mathbb Q(\alpha)$. Let $D$ be the product of odd primes $\ell$ for which $\alpha$ is an $\ell$th power in $K$. This list is finite by the unit theorem. With $P$ the monic minimal polynomial of $\alpha$, the binomial irreducibility criterion gives that $P(T^j)$ is irreducible whenever $(j,D)=1$. The exceptional alternative $\alpha=-4u^4$ would make $-\alpha$ a square. [Binomial irreducibility for the normalized source](../2026-12-14/a-shrinking-arithmetic-window-for-perfect-power-subset-counts.md#an-irrational-crossing-of-two-successive-word-counts)

Choose a fixed odd prime $M$ coprime to $D$ with $M\ge2B$. Write $s_i=s_i(\alpha)$ and $b_i=\ln s_i$. The rates $b_i/i$ begin at $\ln2$ and eventually fall below $1/q$. Equality is impossible by the transcendence of $e^{1/q}$. Thus at some $a\ge1$ the two successive endpoint rates straddle $1/q$, with $b_a/a>1/q>b_{a+1}/(a+1)$. There is a unique $\tau\in(a,a+1)$ such that
~~~math
          (a+1-\tau)b_a+(\tau-a)b_{a+1}=\tau/q .
~~~
This $\tau$ is irrational because at rational $\tau$ the exponential of the interpolated *rate* is algebraic. For a root $\beta^j=\alpha$ with $(j,D)=1$, grouping the $n$ sites by their exponents modulo $j$ gives, whenever $a<n/j<a+1$,
~~~math
             U_{n,j}=s_n(\beta)=s_a^{(a+1)j-n}s_{a+1}^{n-aj}.             \tag{3}
~~~
Indeed $1,\ldots,\beta^{j-1}$ are independent over $K$. The log error from $n/q$ is $(b_{a+1}-b_a-1/q)(n-\tau j)$.

At least one of $s_a,s_{a+1}$ is even. For any width $m$ with odd count, reflection in half the total sum fixes a native endpoint. Its word gives a vanishing polynomial with all $m$ coefficients in $\{-1,1\}$. Consequently the nonconstant monic reduction of $P$ modulo two divides $1+\cdots+T^{m-1}$. These polynomials at consecutive widths are coprime since their difference is a monomial and their constant terms are one. Both exponents in (3) are positive constant multiples of $n$ when $n/j\to\tau$. This will give $v_2(U_{n,j})\ge cn$.

## Choosing the widths

We need odd $H,E$ with $(E,D)=1$, with $H/E$ close to $\tau$, and with a small sum of reciprocal prime factors of $E$. For **any fixed** $\delta>0$, there are infinitely many such pairs with
~~~math
 \sum_{\ell\mid E,\ \ell\ {\rm prime}}\frac1{\ell-1}<\delta,\qquad
 |H-\tau E|\ll_{\tau,D,\delta}\frac{\ln\ln\ln E}{E}.                    \tag{4}
~~~
To prove this take consecutive convergents $A/Q,B'/R$ to $\tau$, with $R<Q$ and determinant $\pm1$. Both integer-vector errors $|A-\tau Q|,|B'-\tau R|$ are at most $1/Q$. Set
~~~math
       (H,E)=h(A,Q)+i(B',R),\qquad I/2\le h\le I,\quad 1\le i\le I,
       \qquad I=\lceil K_0\sqrt{\ln\ln\ln Q}\rceil .
~~~
The constant $K_0$ is fixed below. Then $E\asymp IQ$ and $|H-\tau E|\le2I/Q\ll I^2/E$.

First take a fixed $Z$ above every prime divisor of $2D$. The two parities for $h,i$ making $H,E$ odd are prescribed uniquely by the unimodular matrix. For each odd prime $\ell\le Z$, the linear form for $E$ is nonzero modulo $\ell$ and a fraction $1-1/\ell$ of pairs survive $\ell\nmid E$. Complete residue classes in the rectangle and Mertens' product bound leave at least $c I^2/\ln Z$ candidates at sufficiently large $I$ for an absolute $c>0$. Now insist also that $(h,i)=1$. Common factors at most $Z$ have already been excluded, and pairs with a common prime larger than $Z$ cost $O(I^2/Z+I\ln\ln I+I)$ by counting both coordinates in its multiples. This keeps at least $c I^2/(2\ln Z)$ after enlarging $Z$ and taking large $Q$.

Measured with denominator $I^2$, the contribution to the reciprocal sum from $Z<\ell\le 4I^2$ averaged over the candidate pairs is
~~~math
 O\left(\sum_{\ell>Z}\frac1{\ell(\ell-1)}
     +\frac1I\sum_{\ell\le4I^2}\frac1{\ell-1}\right)
             =O(1/Z)+o(1).
~~~
At least one of $Q,R$ is invertible modulo $\ell$, so at most $O(I^2/\ell+I)$ pairs contribute. For $\ell>4I^2$, two primitive pairs with $\ell\mid E$ would have determinant zero modulo $\ell$. Their determinant has absolute value below $4I^2$, so it vanishes over $\mathbb Z$. Positive primitive proportional pairs are equal. Such a prime therefore occurs at most once. All these primes divide an integer $N$ formed as the product of all the $E$ in the rectangle, with $\ln N=O(I^2\ln Q)$. Splitting prime divisors of $N$ at $\ln N$ and using Mertens' reciprocal-prime estimate shows
~~~math
            \sum_{\ell\mid N}\frac1{\ell-1}
               \ll 1+\ln\ln\ln N\ll 1+\ln\ln\ln Q .
~~~
The last constant may be taken absolute for all sufficiently large $Q$ at each fixed $K_0$. The large-prime contribution, still with denominator $I^2$, is therefore $O(1/K_0^2)$. First choose $Z$ and then $K_0$ to make the sum of both contributions less than $\delta c/(4\ln Z)$ for large $Q$. This gives (4). [Mertens' product estimate](https://dlmf.nist.gov/27.11.E8)

Take $k=1$ if $\eta=0$, and otherwise let $k=2^{\lceil\eta\log_2(MH)/(1-\eta)\rceil}$. Set $n=kMH$ and $j=kME$. Then $k=2^{v_2(n)}$, $(j,D)=1$ and the required bounds for $k$ follow directly. Equation (4) gives $|n-\tau j|\ll k^2\ln\ln\ln n/n$, absorbing the fixed $M$. Formula (3) proves (1) with $V_n=U_{n,j}$.

## Realization in the prime field

Take $F=\mathbb Q(i,\zeta_M,\alpha^{1/M})$, choosing one $M$th root $\lambda$ of $\alpha$. Perucca's Theorem 2 gives a positive natural density $\Delta$ of prime ideals of $F$ where $\lambda$ has odd order, since $i\in F$ and $\lambda$ is nontorsion. Removing higher residue degrees costs $o(X/\ln X)$ ideals of norm in $(X,2X)$, so for all sufficiently large dyads the underlying rational primes occupy a proportion at least $\Delta/(2[F:\mathbb Q])$. All but finitely many are $1\bmod 4M$. Write $z$ for the reduction of $\alpha$ at a selected ideal. Its order exceeds $\sqrt p$ outside dyadic proportion $o(1)$, by the fixed-source order bound using resultants and the shifted-prime divisor theorem. All $M$ roots of $y^M=z$ are present and have odd order, since they are $\bar\lambda$ times the $M$th roots of unity. [Perucca, Theorem 2](https://arxiv.org/pdf/1107.4595#page=1) · [Fixed-source square-root order estimate](a-partition-coefficient-at-the-square-of-the-binary-width.md#many-near-equalities-at-one-exact-order)

The constant in (4) can now be chosen uniformly across the selected dyads. For each prime divisor $\ell$ of $E$, Brun–Titchmarsh gives a proportion at most $C_0/(\ell-1)$ of dyadic primes with $\ell\mid p-1$, with absolute $C_0$ since $E=O(n)=O(\ln X)$. Choose $\delta<\Delta/(8 C_0[F:\mathbb Q])$. Exclude these primes and choose the inverse under exponent $kE$ of each $y$ in its own odd-order subgroup, where exponentiation is invertible. The resulting distinct $x$ satisfy $x^j=z$ and have the same orders as their respective $y$. Writing $r_0=\operatorname{ord}_p z$, each order is of the form $r_0 d$ with $d\mid M$, since $\operatorname{ord}_p y/\gcd(\operatorname{ord}_p y,M)=r_0$. If $M\mid r_0$ all $M$ orders are $Mr_0$. If $M\nmid r_0$, exactly one $M$th root of $z$ lies in its order-$r_0$ subgroup, so the remaining $M-1$ have order $Mr_0$. Passing from $y$ to $x$ preserves the individual orders. All the $x$ are distinct and have the same $kM$th power, the unique $E$th root of $z$. Inside the odd-order subgroup raising to $k$ is invertible, so these $M$ elements form a complete coset of the $M$th roots of unity. After deleting at most one member they have one exact order, which is odd, exceeds $\sqrt p$ and divides $(p-1)/4$.

Finally choose one binary representative of each of the $V_n$ native sums. A difference of two representatives has nonzero integral norm at $\beta$ bounded in log modulus by $j\deg(P)\ln(2n)+(n-1)\ln M(P)$, where $M(P)$ denotes Mahler measure. Every extra equality at any scalar root of $P(T^j)$ occurs at a prime dividing one of these norms. At most $O_\alpha(V_n^2\ln n)$ dyadic primes are lost. This is $o(X/\ln X)$ since $2/q\le 2/3<\ln2$ and (1) has vanishing log error. Every remaining root preserves the full binary partition. In characteristic zero the $k$ rows at stride $k$ are independent since $k\mid j$ and $[\mathbb Q(\beta):\mathbb Q(\beta^k)]=k$ by the degrees of $P(T^j)$ and $P(T^{j/k})$. Each row has the same width $n/k$. Their native partitions and their joint partition transfer, giving (2). Since $kM$ divides both $j$ and $n$, the same degree argument gives the sharper identity $V_n=Y_{n/(kM)}(x^{kM})^{kM}$ for every member of the coset. Every word equality at these marks is equivalent to the same native polynomial divisibility, so their binary partitions agree even with the individual words labeled. The construction therefore retains a fixed positive dyadic proportion, for example at least $\Delta/(4[F:\mathbb Q])$ for all sufficiently late selected widths. [Endpoint sieve on pairs of distinct representatives](how-large-the-gaps-between-subset-counts-can-be-at-one-exact-order.md#comparing-all-widths-up-to-a-fixed-multiple-of-the-binary-width)

There is room to transfer higher additive relations at the same marks. Fix an integer $t\ge1$ with $2t/q<\ln2$. For two sums of $t$ native endpoints each, a nonzero difference has log norm bounded by $j\deg(P)\ln(2tn)+(n-1)\ln M(P)$. There are at most $V_n^{2t}$ ordered choices, so the same sieve loses $o(X/\ln X)$ primes. On the rest every additive equality between two $t$-term sums survives in both directions. In particular for $q\ge7$ this applies to $t=2$. Let $S$ be the original modular endpoint set. In the native basis over $\mathbb Q(\alpha)$ it is a product of $j$ lane sets of size $s_a$ or $s_{a+1}$. A finite set of $s$ points in a characteristic-zero field has at least $2s-1$ distinct pair sums, by ordering the additive subgroup that they generate. Each lane therefore grows in the pair sum by a factor at least $3/2$. The transfer gives
~~~math
                            |S+S|\ge (3/2)^j |S|
~~~
at every selected multiplier, with $j/n\to1/\tau>0$. This is an exponential doubling factor on the original set, including for the common integer counts in (2).

## Consequence for the positive gap

For example set $\eta=1/4$. In (1) the error is then $o(n^{-1/3})$. For any fixed $q\ge3,B\ge1$ let the candidate primes be those with $B$ distinct multipliers of one exact odd order $r>\sqrt p$ dividing $(p-1)/4$ and one common support size $V$ such that
~~~math
 n^{1/4}\le k=2^{v_2(n)}<2n^{1/4},\qquad
 |\ln V-n/q|<n^{-1/3},\qquad Y_n(x)=V=Y_{n/k}(x^k)^k
~~~
at each multiplier. An upper bound of relative density zero for these primes for even one $q,B$ proves a uniform positive gap. One may further restrict to $v_2(V)\ge n/\ln n$, by (1). Conversely a positive gap excludes the window at every sufficiently large fixed $q$ on density-one primes by the finite-field growth theorem. This leaves a target consisting only of highly even, exactly decomposable counts in a shrinking interval at a common order. The density-zero bound for any $q\ge7$ remains open. [Finite-field theorem](https://arxiv.org/pdf/1810.13363#page=3)

## A split hit gives a native witness at every sufficiently large prime

Take $\eta=1/4$ in the displayed candidate test and put $m=n/k$, $y=x^k$. The odd order is preserved. At **every** sufficiently large prime a single tested multiplier gives a nontorsion algebraic unit $\beta$ of degree below $m$ for which every binary word equality through width $m$ at $y$ lifts exactly. In particular
~~~math
        h(\beta)\le
        \frac{\ln Y_m(y)-\ln2}{m-1}
        \le \frac1q-
          \frac{\ln2-1/q-n^{-1/3}/k}{m-1}<\frac1q .
~~~
Indeed the exact power identity gives $\lvert\ln Y_m(y)-m/q\rvert<n^{-1/3}/k$. Thus $Y_m(y)<2^m$. Trim a nonzero signed relation to a polynomial $W$ of degree below $m$ with unit ends and take an irreducible factor $P$ vanishing at $y\bmod p$. The order bound excludes cyclotomic factors since $\varphi(\operatorname{ord}_p y)\ge\sqrt{\operatorname{ord}_p y/2}>m$. For every other signed difference $F$ of width $m$ nonzero at a root $\beta$ of $P$ we have
~~~math
        \ln |N F(\beta)| \le (\deg P)\ln m+(m-1)\ln M(P)
                    \le \tfrac32(m-1)\ln m<\ln p .
~~~
Here $M(P)\le M(W)\le\sqrt m$ and $m\le n^{3/4}$. Reduction therefore creates no extra equalities. The shared-digit inequality at this root gives the claimed bound. The argument is effective at each individual prime when the displayed norm and totient inequalities hold. Consequently the existence of a surviving split hit at arbitrarily large primes, and positive upper density of such primes, are both equivalent to the existence of a unit of native binary rate strictly below $1/q$. If every native rate is at least $1/q$, the split test has only finitely many exceptional primes. [Shared-digit inequality](../../research/lehmer-mahler-measure/one-shared-digit-in-binary-subset-sums.md#counting-along-the-cut)

At $q=7$ this gives $M(\beta)<1.153567$ directly at each such prime. In fact if the observed row has $m\le20{,}000{,}000$, it yields the strict bound $M(\beta)<e^{1/7}$. To check the latter, write $u=1/7$. If $H=\ln M(\beta)\ge u$, the native rate bound puts $H<u+171/10^8$ and gives stable degree at least 56. The four-progression inequality (3) in the linked note gives
~~~math
       \ln Y_m(\beta)>m(u-171/10^8)+0.69\min(56,m/4).
~~~
This contradicts the observed $\ln Y_m(\beta)<mu+n^{-1/3}/k$ for $224\le m\le20{,}000{,}000$, since $0.69\cdot56-(171/10^8)\cdot20{,}000{,}000>4$. For $56\le m<224$ the surplus is greater than one as well. Widths $m\le56$ cannot have the required collision at a unit of degree at least 56. This conditional finite certificate concerns the compressed row at an actually observed split hit. No hit at $q=7$ has been established. [One-seventh measure and degree estimates](what-one-seventh-growth-forces-on-the-measure-of-a-lift.md#a-theta-inequality-with-the-degree-term-retained)
