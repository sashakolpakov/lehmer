# Changing one power sum at a time after deleting binary words

## A question about consecutive powers in one prime field

For an odd prime $p$ put $n=\lceil\log_2 p\rceil$. Choose $x$ of order at least $n$ in the multiplicative group of the field. For a binary word $b$ of length $n$ write

~~~math
   Y_i(b)=\sum_{t=0}^{n-1}b_t x^{it},\qquad
   U_i=\{Y_i(b):b\in\{0,1\}^n\},\qquad s=\frac{\ln|U_1|}{n}.
~~~

All coordinates use **the same bits**. For a set of words $W$ and indices $I$ let $R_I(W)$ be the set of tuples $(Y_i(b))_{i\in I}$ for $b\in W$.

Fix an integer $K\ge2$ and let $`J=\{K,\ldots,2K-1\}`$. Consider the following property of $(p,x)$.

* For **every** $W$ with $|W|\ge 2^n e^{-n/8192}$, there are $I\subseteq J$ with $|I|\ge K/2$ and a nonempty set $B\subseteq R_I(W)$ such that for every $y\in B$ and every $i\in I$,

~~~math
   \left|\{z\in B:z_j=y_j\ \text{for all }j\in I\setminus\{i\}\}\right|
       \ \ge\ \max\left\{|U_1|^{i/2},\ |U_i|^{1/2},
                                 \ e^{n/(8192K)}\right\}.              \tag{1}
~~~

Thus one can change any one retained sum while keeping the others fixed, then repeat from **every** resulting tuple. The set $I$ and the surviving tuples may depend on $W$. The available values may depend on the other sums.

**Theorem.** There is an absolute $c>0$ with the following implications.

1. If the required $I,B$ exist even for one $W$, then $s\le 4\ln(2)/K^2$.
2. If some sufficiently large prime and eligible multiplier have $s\le c/K^2$, there are arbitrarily large primes with a multiplier of order greater than $2Kn$ having the stated property for **every** $W$. At these new inputs,

~~~math
           \frac{1}{512K^2}\le s\le\frac{1}{64K^2}.                  \tag{2}
~~~

The first input and the new inputs can be different. The size threshold on the first prime is absolute. In the second assertion $K$ is fixed while the new primes go to infinity.

Consequently uniform exponential growth is equivalent to excluding this property for all sufficiently large primes at **one fixed** $K$. Such an exclusion would give a lower bound $c/K^2$ for the original log count per bit. The exclusion remains open. Under failure, the new inputs retain exponentially many choices in each of the selected directions even when only an exponentially small fraction of words is kept.

## Two finite counting arguments

For the first implication, project $B$ off one coordinate at a time. After dropping some coordinates, each remaining occupied line in direction $i$ still has at least the stated number of points. Lift a point to $B$ and vary only $i$ there. The new values stay distinct after projection. Hence

~~~math
         2^n\ge |B|\ge |U_1|^{\sum_{i\in I}i/2}
                       \ge |U_1|^{K^2/4}.
~~~

For the other direction we will need a way of finding many directions **at once**. Let $R$ be a finite nonempty set of tuples indexed by $J$, and $R_D$ its projection onto $D\subseteq J$, with $|R_\varnothing|=1$. Suppose that for positive $a_i$, writing $A=\sum_{i\in J}a_i$, we have

~~~math
    \ln|R|\ge A-E,\qquad
    \ln|R_{\{i\}}|\le 1.01a_i.
~~~

Choose $I$ maximizing $\ln|R_I|-\tfrac23\sum_{i\in I}a_i$. Comparing the maximum with the value at $J$ and bounding the projection size by the product of the single sizes gives

~~~math
          \sum_{i\notin I}a_i\le3(E+0.01A).
~~~

Comparing with $`I\setminus\{i\}`$ gives
$`|R_{I\setminus\{i\}}|\le e^{-2a_i/3}|R_I|`$.
From $R_I$ repeatedly remove any nonempty line in a direction $i$ containing fewer than $e^{3a_i/5}$ remaining points. A line is removed at most once and the number of possible lines in that direction is $`|R_{I\setminus\{i\}}|`$. The fraction removed is therefore at most

~~~math
                        \sum_{i\in I} e^{-a_i/15}.                   \tag{3}
~~~

This argument pays for the total deficit $E$ once, even when it exceeds every individual $a_i$.

## A bound for one simultaneous fiber

Let $P$ be a squarefree monic integer polynomial with constant term $\pm1$ and $T=\ln M(P)$, where $M$ is Mahler measure. A single remainder modulo $P$ of a length-$`n`$ binary polynomial can occur for at most

~~~math
              2^n\exp\left(-n\,\frac{1-e^{-2T}}2\right)
                 \le 2^n e^{-n(T-T^2)}                               \tag{4}
~~~

words. Here is a direct variance proof.

Choose a uniform word from any nonempty fiber and replace its bits by signs $S_j=2b_j-1$. Put $u_j=\mathbb E[S_j\mid S_0,\ldots,S_{j-1}]$, $e_j=S_j-u_j$ and $v_j=\mathbb E e_j^2$. The nonzero prediction errors $e_j$ are pairwise orthogonal. For $v_j>0$ the polynomial

~~~math
           Q_j(z)=\frac{1}{v_j}\sum_{\ell=j}^{n-1}
                         \mathbb E[e_j S_\ell]z^{\ell-j}
~~~

has constant term one. It vanishes at every root of $P$ because the sign reading there is constant, $e_j$ has mean zero and it is orthogonal to the earlier signs. The roots are nonzero. Jensen's formula using the roots inside the unit circle, followed by the arithmetic and geometric mean inequality on the circle, gives $`\|Q_j\|_2\ge e^T`$ in coefficient norm. Indeed the product of inverse moduli of the inside roots of $P$ equals $M(P)$.

Apply Bessel's inequality to each $S_\ell$ against $e_j/\sqrt{v_j}$ and sum over $\ell$. This gives

~~~math
             n\ge\sum_{j:v_j>0}v_j\|Q_j\|_2^2
                    \ge e^{2T}\sum_j v_j .
~~~

A sign of mean $u$ has entropy at most $\ln2-u^2/2$ by two differentiations. The entropy chain rule and $\mathbb E u_j^2=1-v_j$ give (4) since the entropy is the log fiber size.

## Choosing the size of the measure

Put $\delta=1/256$. The [prime field lift (1), (2), (4)](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md) gives, for an absolute small threshold on $s$ and all sufficiently large primes, a nontorsion algebraic unit with log Mahler measure at most $48s$. Indeed the lattice minimum per bit there is bounded by $48$ times the negative log largest atom per bit. The latter per-bit cost is at most $s$ because the largest atom is at least $1/|U_1|$. This is the only input needed to pass from the first prime to an algebraic unit. Take $c$ small enough that this applies and $48c\le\delta$.

Among nontorsion units of log measure at most $\delta/K^2$ choose $\alpha$ of least degree $d$. All positive powers have degree $d$. Otherwise the norm of $\alpha$ to the proper field generated by a power is a nontorsion unit of smaller degree. Raising the norm to that power gives a positive power of $\alpha$, and grouping the conjugates in the norm shows that its log measure cannot increase.

Consequently the log measure of $\alpha^r$ is $r\ln M(\alpha)$. Choose the first positive $r$ for which $\beta=\alpha^r$ has log measure $H$ satisfying

~~~math
                   \delta/K^2\le H\le 2\delta/K^2.
~~~

The minimal polynomials $P_i$ of $\beta^i$ have degree $d$ and log measures $iH$, so they are distinct as $i$ varies. For $P=\prod_{i\in J}P_i$ put

~~~math
                  T=H\sum_{i\in J}i,\qquad
                  K^2H\le T\le 3\delta.                             \tag{5}
~~~

## Returning to one prime and retaining all words

Use arbitrarily large primes $p$ where $P_1$ has a root $x$. For existence, given any finite list of primes, evaluate $P_1$ at a sufficiently large multiple of their product. The absolute value exceeds one and no listed prime divides it, since the constant coefficient is $\pm1$. Any prime divisor provides the required root.

Set $n=\lceil\log_2 p\rceil$ at the new prime. For a nonzero value $f(\beta)$ with coefficients of $f$ in $`\{-1,0,1\}`$ and degree at most $2Kn$, the absolute integer norm is bounded by

~~~math
              (2Kn+1)^d e^{2KnH}\lt p
~~~

for all sufficiently large such primes, since $2KH<\ln 2$ and $\beta,K$ are fixed. Reduction $\beta\mapsto x$ cannot kill that value, as its norm would be divisible by $p$. Applying this to $X^j-1$ for $1\le j\le2Kn$ proves the order claim. Applying it to differences of binary readings at each index $1\le i\le2K$ preserves the entire partition of the words in each coordinate. Thus simultaneous equality in all coordinates of $J$ is exactly equality of remainders modulo $P$ over the integers.

The separate support bounds are

~~~math
           \ln|U_i|\le niH+d\ln(2n+1)
                       \le 1.01niH\qquad(1\le i\le 2K).             \tag{6}
~~~

For the first inequality divide the embedding coordinates of a reading at $\beta^i$ by $\max(1,|\sigma(\beta^i)|)^n$ at each embedding $\sigma$. The sup norm is at most $n$, and distinct readings are separated by at least $e^{-niH/d}$ by the nonzero integer norm of their difference. Compare disjoint balls of half that radius with their enclosing ball in the real $d$-dimensional embedding space. The second inequality holds eventually. Together with (4) applied at $P_1$, giving $s\ge H-H^2$, this proves (2).

Finally take **any** allowed $W$. By (4) its joint image $R=R_J(W)$ satisfies

~~~math
       \ln|R|\ge n(T-T^2-1/8192).
~~~

Apply the projection argument with $a_i=niH$, $A=nT$, $E=n(T^2+1/8192)$. By (5) and (6),

~~~math
  \sum_{i\notin I}a_i
     \le 3n(9\delta^2+\delta/32+0.03\delta)
     < n\delta/2 .
~~~

Each $a_i\ge n\delta/K$, so fewer than $K/2$ coordinates are lost. The bound (3) is at most $K e^{-n\delta/(15K)}<1$ eventually. On each surviving line we have at least $e^{3a_i/5}$ points, which exceeds all three thresholds in (1) by (6) and the bound on $a_i$. This proves the theorem uniformly in $W$.
