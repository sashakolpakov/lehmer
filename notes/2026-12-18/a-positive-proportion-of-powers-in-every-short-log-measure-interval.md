# A positive proportion of powers in every short log-measure interval

A small-measure input forces large angular energy on a **positive fraction** of its powers in every prescribed interval of log measures of length at least $H^\beta$, for any fixed $\beta<1/3$. Here $H$ is the original positive log measure. The fraction is uniform even if the interval is chosen after seeing the input.

The same powers work for all integral numerators at once. In particular, the mean negative log modulus of the powered polynomials on the circle has to grow at least as fast as $H^{-1/3}$. This gives an averaged upper estimate that would suffice for the positive gap. The proof below does not provide that upper estimate.

## Statement

Let $Q$ be the minimal polynomial of a nontorsion algebraic unit $\alpha$, of degree $d$. Assume no quotient of distinct conjugates is a root of unity. This restriction is available for the gap by [taking products within torsion classes](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md#why-the-last-determinant-ratio-suffices). Use

~~~math
  H=\ln M(Q),\qquad U=H^{-1/3},\qquad L=\ln(1/H),\qquad W=UL,
  \qquad P_m(X)=\prod_{Q(z)=0}(X-z^m).
~~~

Each $P_m$ for $m\ge1$ is irreducible of degree $d$, and its log measure is $mH$.

Fix $0<a<b<\infty$ and $0<\beta<1/3$. Let $I\subset[a,b]$ be any interval of length at least $H^\beta$, and set

~~~math
                   \mathcal M(I)=\{m\ge1:mH\in I\}.
~~~

For a monic polynomial $P$ write $D_P(n)$ for the log volume of its first $n$ coefficient shifts and $E_P(n)=D_P(n)-n\ln M(P)$. Integrals on the unit circle are against normalized arclength.

**Theorem.** For all sufficiently small $H$, a subset $\mathcal G\subseteq\mathcal M(I)$ of size at least $c|\mathcal M(I)|$ has the following properties. The constants may depend on $a,b,\beta$, but are uniform in $I,d,Q$.

* For every $m\in\mathcal G$ and every $A\le T\le U$, with $A$ a sufficiently large constant,

~~~math
      B_m(T):=\frac1d E_{P_m}(\lfloor Td\rfloor)\gg U\ln T.            \tag{1}
~~~

* For the same $m,T$ there is a probability density $w_{m,T}\le 2T$ on the circle such that simultaneously for all integer polynomials $R$ coprime to $P_m$ with $\deg R\le c dT\ln T$,

~~~math
 \boxed{\displaystyle
  \int w_{m,T}\ln|R/P_m|
       \ge \frac{\ln|\mathrm{Res}(P_m,R)|}{d}+c B_m(T).}              \tag{2}
~~~

* For the support $S_m$ of $P_m$, every real $\theta$ satisfying $1/2\le d\theta\le T^{cU}$ obeys

~~~math
                     \max_{i\in S_m}\|i\theta\|>\eta/T,                \tag{3}
~~~

where $`\|\cdot\|`$ denotes distance to the nearest integer. This conclusion holds although the log measures of the $P_m$ are bounded below by the fixed number $a$.

The [two-factor construction](transferring-angular-energy-to-a-prescribed-positive-log-measure.md#choosing-the-two-factors) works even in shorter intervals of order $1/(UL)$, with a logarithmic loss in the fraction of exponents retained. The point here is to distribute two prime factors across whole ranges of logarithmic scales before choosing the last factor.

## Three factors with bounded multiplicity

Use the single optimizing density $\nu$ for $Q$ and the notation of [the transfer inequalities (2)–(4)](transferring-angular-energy-to-a-prescribed-positive-log-measure.md#one-density-and-its-images-at-powers). To avoid conflict with the constant $A$ above write $`E_*=\mathcal E(\nu)`$, and let $F_m$ be the log energy of the push of $\nu$ by multiplication by $m$ on the circle. We have

~~~math
 E_*=F_1\gg dW,\qquad \delta\ll E_* /(U^4L),\qquad
 F_{gi}+F_{gj}\ge F_g-\delta g(i-1)(j-1)
                    \qquad(\gcd(i,j)=1).                             \tag{4}
~~~

All $F_m$ are nonnegative. In particular $`F_m\ge E_*/27`$ and $m\le b U^3$ imply (1). Indeed the transfer gives $`E_{P_m}(n)\gg E_*\ln(n/d)/L`$ from a sufficiently large fixed multiple of $d$ up to a small fixed multiple of $dU^4L$.

Choose $0<\gamma<\min(1/12,(1-3\beta)/5)$ and take primes

~~~math
 U^{4/3+\gamma}\le p\le U^{4/3+2\gamma},\qquad
 U^{2/3+\gamma}\le q\le U^{2/3+2\gamma}.
~~~

Each range has reciprocal sum bounded below by a positive constant depending on $\gamma$. In fact each interval $[x,4x]$ within the range supplies $\gg1/\ln U$ by the [elementary prime count](a-positive-power-of-the-width-per-degree-in-ordinary-binary-growth.md#the-index-forced-by-the-selected-prime-strides), and there are $\gg_\gamma\ln U$ disjoint such intervals.

All but at most one $p$ have $`F_p\ge E_*/3`$ by (4), since $`\delta U^{8/3+4\gamma}=o(E_*)`$. At each retained $p$, all but at most one $q$ have $`F_{pq}\ge E_*/9`$. Indeed $`\delta p U^{4/3+4\gamma}=o(E_*)`$ since $8/3+6\gamma<4$. Neither deletion affects the positive lower bound on the reciprocal sum.

Now use every integer $r$ with $pqrH\in I$. These are consecutive integers in an interval of length

~~~math
          \frac{|I|U^3}{pq}\ge U^{1-3\beta-4\gamma}\longrightarrow\infty.
~~~

The estimate is uniform in $p,q,I$. For two consecutive choices the cost in (4) is at most

~~~math
         \delta pq\,r(r-1)
              \ll_b E_*\,\frac{U^2}{pq L}=o(E_*).
~~~

It follows that at least one of every consecutive pair satisfies $`F_{pqr}\ge E_*/27`$. Thus we obtain

~~~math
        \gg |I|U^3\sum_p\frac1p\sum_{q\ {\rm retained\ at}\ p}\frac1q
                                   \gg_\gamma |I|U^3
~~~

good triples. Any integer $m\le bU^3$ has a bounded number of prime factors exceeding $U^{2/3}$, so it arises from only a bounded number of triples. Since $|\mathcal M(I)|\sim |I|U^3$, this proves the asserted fraction and (1).

## The numerators and the coefficient positions

For (2) apply the [optimizing-density calculation](negative-moments-with-an-arbitrary-integral-numerator.md#the-arithmetic-estimate-at-the-optimizing-density) to $P=P_m$ at width $n=\lfloor Td\rfloor$. Write $\xi$ for its optimizing density of mass $d$ and $\bar h$ for its mean potential error. The estimates there give

~~~math
     \mathcal E(\xi)\asymp d B_m(T),\qquad
     \bar h\ll\frac{B_m(T)}{T\ln T},\qquad
     \int \frac{\xi}{d}\ln|R/P|
       \ge\frac{\ln|\mathrm{Res}(P,R)|}{d}
            +\frac{\mathcal E(\xi)}d
            -\left(1+\frac{\deg R}{d}\right)(mH+\bar h).
~~~

These steps use only the potential inequality and the nonzero resultant. The log measure of the denominator now satisfies
$mH\le b\ll_b B_m(T)/(T\ln T)$ because of (1) and $T\le U$. Taking $A$ sufficiently large and $c$ sufficiently small proves (2) with $w_{m,T}=\xi/d$.

For (3) we record how to use the [coefficient strip proof](a-short-arc-exclusion-for-the-occupied-coefficient-positions.md#the-statements) in this range. If $`\|i\theta\|\le\eta/T`$ throughout $S_m$, use nearest integers $j_i$ and put $J=\max|j_i|$. The constant term has $j_0=0$ and $j_d\ge1$. The change $`R=\sum_i j_i [X^i]P_m\, X^i`$ is integral, nonzero and coprime to $P_m$. In particular (2) gives $\int w_{m,T}\ln|R/P_m|\gg B_m(T)$. The [strip lattice estimate (6)–(8)](a-short-arc-exclusion-for-the-occupied-coefficient-positions.md#a-shift-lattice-supported-in-a-strip) and the [derivative and specialization bounds (9)–(10)](a-short-arc-exclusion-for-the-occupied-coefficient-positions.md#a-derivative-in-a-rational-direction) give for a fixed large $C$, with $\eta$ sufficiently small in terms of $C$,

~~~math
 \int w_{m,T}\ln|R/P_m|
    \le \ln(T^2J)+O\!\left(T mH+\frac{1+\ln C}{C}B_m(T)+1\right).
~~~

Indeed the upper bound in that proof uses the log measure additively, through the shift volume at width $\lceil CT\rceil d$. The comparison of widths applies as $B_m(T)\gg1$ and the strip lift and derivative estimate have no small-measure hypothesis. The term $TmH/B_m(T)\ll_b T/(U\ln T)$ tends uniformly to zero on $A\le T\le U$, as does $\ln T/B_m(T)$. Choose $C$ sufficiently large to absorb its term, giving $\ln J\gg B_m(T)$. Since $J\le d\theta+1$, this contradicts $d\theta\le T^{cU}$ for sufficiently small $c$. For real $\theta$ decrease $\eta$ and approximate by rationals with unchanged labels, as in the strip argument.

For instance take $T=A$ and $\theta=j/d$ through $1\le j\le\lfloor A^{cU}\rfloor$. Since $0\in S_m$, the [simultaneous short arc bound (5)](subset-sums-of-the-occupied-positions-in-a-multiple-or-a-binary-relation.md#the-size-of-a-simultaneous-short-arc) gives the following conclusion for independent fair bits $b_i$,

~~~math
              \max_{z\in\mathbb Z}\Pr\left(\sum_{i\in S_m} i b_i=z\right)
                                      \le e^{-c' U}.
~~~

Thus on a positive proportion of the powers in every indicated interval, the positions of their nonzero coefficients have at least $\exp(c'U)$ distinct ordinary subset sums. The exponent uses the original $H$, even for output measures in a fixed interval away from zero.

## Averages that would suffice

Take $A$ sufficiently large that $cA\ln A\ge1$ in (2). At $T=A$ this gives

~~~math
 \boxed{\displaystyle
 \frac1{|\mathcal M(I)|}\sum_{m\in\mathcal M(I)}
          \int\ln^+|R_m/P_m|\gg U}                                   \tag{5}
~~~

for any choices of nonzero integer polynomials $R_m$ of degree at most $d$ coprime to $P_m$. Indeed every good index contributes $\gg U$ and the other summands are nonnegative. For $R_m=1$ the summand is just the integral of the negative part of $\ln|P_m|$. Thus an $o(M^{1/3})$ upper bound on the average negative part over $M\le m\le2M$ for $M=\lceil1/H\rceil$ would prove the positive gap. To see this with rounding use $I=[1,2]$ and compare the two index lists. This upper bound remains open.

If $Q$ is reciprocal and $W_m$ is any nonzero integral polynomial of degree at most $d$ with $X^d W_m(1/X)=-W_m(X)$, the same average lower bound applies to

~~~math
                  \ln M(P_m+W_m)-mH .
~~~

Indeed $P_m$ is reciprocal, so $|P_m+W_m|^2=|P_m|^2+|W_m|^2$ on the unit circle and the excess dominates $\int\ln^+|W_m/P_m|$. This gives an average obstruction even for perturbations chosen separately after seeing each coefficient vector.

For a second averaged formulation, denote by $\mathcal G$ the good set in the theorem and fix an integer $k\ge1$. There are $\gg_{a,b,\beta,k}|\mathcal M(I)|$ distinct runs of at most $C_{a,b,\beta,k}$ consecutive exponents in $\mathcal M(I)$ each containing at least $k$ members of $\mathcal G$. In fact partition into blocks of fixed length greater than $4k/c$ and discard the final incomplete block. Blocks with fewer than $k$ good indices account for at most a quarter of the required good count, apart from the bounded rounding term. The rest give the assertion. Thus the simultaneous lower bounds and the strip exclusion persist for arbitrarily large fixed numbers of powers with bounded pairwise exponent differences.
