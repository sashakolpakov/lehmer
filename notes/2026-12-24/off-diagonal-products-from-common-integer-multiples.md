# Off-diagonal products from common integer multiples

## Counting native products

Let $\alpha$ be a nontorsion algebraic unit of degree $d$ with $H=\ln M(\alpha)$, and put $O=\mathbb Z[\alpha]$. For $n\ge1$ write

~~~math
          A=\sum_{i=0}^{n-1}\{0,\alpha^i\},\qquad
          S=\ln |A|,\qquad B=A\setminus\{0\},\qquad N=|B|.
~~~

For $M\ge1$ count solutions to $iy=jz$ with $1\le i,j\le M$ and $y,z\in B$. Write $`E_0`$ for this count in the number field. There are exactly $MN$ diagonal solutions. We give upper bounds for the others at every width and constructive lower bounds at the widths specified below.

For coprime positive integers $`a<q`$ put

~~~math
                     F(a,q)=\#\{(y,z)\in B^2:a y=q z\}.
~~~

For all sufficiently small $H>0$, uniformly in $n$ and $a$,

~~~math
       \boxed{\displaystyle
          \frac{F(a,q)}N\le
          \begin{cases}
              (2/3)^d & q=2,
              \\ 2^{-d} & 3\le q\lt d^{10},
              \\ q^{-d/2}e^H & q\ge d^{10}.
          \end{cases}}                                               \tag{1}
~~~

In particular

~~~math
      \frac{E_0-MN}{MN}
         = \frac{2\lfloor M/2\rfloor}M\frac{F(1,2)}{N}
                  +O\big(d^{10} 2^{-d}\big)
         \le (2/3)^d+O\big(d^{10}2^{-d}\big).                         \tag{2}
~~~

Indeed group by the reduced quotient $a/q$. Each ordered pair of coefficients $(a,q)$ contributes $\lfloor M/q\rfloor F(a,q)$, and reversing both orders doubles the count. Sum (1) using at most $q$ numerators for each $q$.

For a reduction $\alpha\mapsto x$ at a prime $p$ with

~~~math
                       nH+d\ln(2nQ)<\ln p ,
~~~

the ordinary binary partition and **all** equalities with reduced numerator and denominator at most $Q$ are the same at $\alpha$ and $x$. This follows from the norm bound for the difference, which would have norm divisible by $p$ if nonzero. In particular one can transfer (1) through such a $Q$ at every input with $nH+d\ln n=o(\ln p)$ and $H\to0$, $d\to\infty$, taking for instance $Q=\lfloor p^{1/(2d)}\rfloor$. At $n$-bit primes this includes every lifted sequence with $d\ln n=o(n)$ and $H\to0$. For $`M<p`$ all the native equalities still give solutions modulo $p$ once the binary partition agrees. A separate argument is needed to bound the additional modular solutions at greater heights.

## A residue class and a block of positions

If $`n<d`$ there are no off-diagonal equalities by linear independence. Suppose $n\ge d$. Each counted $y$ belongs to $qO$ by Bézout, and it determines $z$. We bound the proportion of $A$ in **any** prescribed class modulo $qO$. For the zero class the proportion cannot increase on passing to $B$.

In the power basis $A$ is a union of translates of $`\{0,1\}^d`$. Along every coordinate line the occupied integer coordinates are unions of intervals each containing at least two integers. For $q=2$ any parity has proportion at most $2/3$ on such a line. For $q\ge3$ any residue has proportion at most $1/2$, since $l$ consecutive integers with $l\ge2$ have at most $\lceil l/3\rceil\le l/2$ in that residue. Impose the prescribed residues one coordinate at a time. All earlier conditions preserve entire lines in the next coordinate. This proves the first two bounds of (1).

Here is a bound that uses more positions. Write $`A_t`$ for the analogous set at width $t$. If $t\le n$ and

~~~math
                     tH+d\ln(2t)\lt d\ln q,
~~~

then every class $Y$ of $A$ modulo $qO$ satisfies

~~~math
                           |Y|\ |A_t|\le |A|.                         \tag{3}
~~~

Choose a binary word for each $y\in Y$. Replace its first $t$ positions by any word for a given member of $`A_t`$. In two choices producing the same output, the two changes differ by an element of $qO$, of absolute norm at most $`e^{tH}(2t)^d<q^d`$. Hence the changes agree, since a nonzero element of $qO$ has norm at least $q^d$. This determines $y$, and then the new prefix value, proving injectivity.

For $q\ge d^{10}$ use $t=\min(n,\lfloor d\ln q/(2H)\rfloor)$. We have $`2t<\sqrt q`$ uniformly as $H\to0$, using $1/H=O((\ln d)^3)$ from the [unit lower bound (2)](../2026-12-21/a-radial-saving-in-the-powered-discriminant-bound.md#keeping-the-radial-contribution). The chosen $t$ satisfies (3). If $t=n$ the zero class has only zero. Otherwise $t/d\to\infty$ and the [binary lower bound (1)](../2026-12-19/an-additive-gain-over-the-full-measure-term-at-every-later-binary-width.md) gives $`\ln|A_t|\ge tH\ge(d/2)\ln q-H`$. This proves (1).

## Simultaneous multiples in the binary set

Now let $H\to0$. We use two ranges of widths.

* At [retained near-minima with rate tending to zero](the-affine-minimum-at-logarithmic-precision.md#the-uniform-estimate), use the lifted $\alpha$. Thus $S$ also measures the original binary count at the prime. Write $s=S/n$, $L=\ln(1/s)$, $X=S-nH$. The rounding model below has parameters

~~~math
 \lambda=\sqrt{s},\qquad
 D=d+O\left(d/L+\sqrt{d Xs/L}+Xs/L\right).
~~~

* For arbitrary nontorsion units one can instead assume $n\ge d^3$. In this case take $\lambda=2H$ and $D=d+o(d)$.

Put $\tau=1/100$ and $\omega=\pi\sqrt{2\lambda}$. Uniformly for integers $q\ge2$ with $q\omega=o(1)$,

~~~math
 \boxed{\displaystyle
 e^{S-D\ln q-o(D)}
 \ \le\ \#\{u\in O\setminus\{0\}:i u\in A
                  \text{ for every }\lceil q/2\rceil\le i\le q\}
 \ \le\ F(q-1,q)\ \le\ e^{S-d\ln q+o(D)}.}                         \tag{4}
~~~

Indeed $q-1$ lies in the required interval. The upper bound holds for $F(a,q)$ at every coprime $a$ with $`1\le a<q`$. A separate uniform bound (8) below uses arbitrarily many disjoint power bases.

In particular for $M\ge2$ the two sides of (2) and (4) give

~~~math
  \exp(-D\ln2-o(D))\le
      \frac{E_0-MN}{MN}
          \le \min\left\{(2/3)^d+O(d^{10}2^{-d}),
                           \ \exp(-d\ln2+o(D))\right\}.                \tag{5}
~~~

When $D\sim d$, the log fraction is $-(\ln2+o(1))d$. This includes all the indicated widths $n\ge d^3$, and all retained inputs with $Xs=o(dL)$. The latter condition holds in particular when $s\ln n=o(L)$, by $X\ll d\ln n$.

## The two rounding requirements

Let $G$ be a monic multiple of the minimal polynomial with unit constant term, degree $D$. Write $V$ for the columns of the first $n$ powers in the integral power basis modulo $G$, $`\pi_0`$ for reduction to $O$, $\Lambda$ for its integer kernel, and

~~~math
        Z=V[-1/2,1/2]^n,\qquad \mu=V\mathbf1/2 .
~~~

Write $`V_\Lambda`$ for volume on the quotient by $\Lambda$, with the usual Lebesgue measure on a fundamental region. We use the following facts.

* For any interval $I$ of a suitable length $b=o(n)$, every integral point of the image under $V$ of the coefficient box

~~~math
       [1/2-\tau,1/2+\tau]\ \text{ on } I,\qquad
       [\eta,1-\eta]\ \text{ elsewhere}
~~~

is a binary reading modulo $G$, where $\eta=o(1)$ is positive.
* A fundamental cell for $\mathbb Z^D$ lies in $2\omega Z$.

In the retained case these facts are [the rounding construction before (12)](../2026-12-23/retained-ordinary-minima-at-arbitrarily-slow-rates.md#the-same-error-for-all-alphabets-and-additive-images), with $b=O(X/s)=o(n)$. The degree bound for $D$ is the one there. For $n\ge d^3$ use the [two-sided construction (2)–(3)](../2026-12-23/rounding-from-both-ends-and-binary-doubling-at-every-decay-rate.md#an-interval-that-can-absorb-both-rounding-errors) with parameter $T=\ln d$. The construction applies because $\max(\ln\ln d,\sqrt{H\ln d\ln\ln d})=o(\ln d)$. Its initial width $m\le3d^2$ gives $b=\lceil\sqrt{mn}\rceil=o(n)$, and the [cell estimate](../2026-12-23/rounding-from-both-ends-and-binary-doubling-at-every-decay-rate.md#choosing-the-interval-by-volume) gives the second fact.

We need to reserve finitely many disjoint rounding intervals without substantial volume cost. Given any fixed integer $l$ and constant $`0<\kappa<1`$, one can choose $l$ such intervals of length $b$ whose union $J$ satisfies, with $`Z_E`$ the partial sum of the segments on positions $E$,

~~~math
         K=Z_{J^c}+\kappa Z_J,\qquad
         V_\Lambda(K)\ge e^{-o(D)} V_\Lambda(Z).                    \tag{6}
~~~

For details, choose among the $\lfloor n/b\rfloor$ disjoint consecutive blocks the $l$ with smallest expected number of selected columns when $D$ columns are sampled proportionally to their absolute minor. The expected number in $J$ is $`O_l(Db/n)`$. By the zonotope volume formula and Jensen, $`\ln(|Z|/|K|)=O_{\kappa,l}(Db/n)`$ for ordinary volume. Also for $`Y=(1-\kappa)Z_J`$, concavity of $`\ln|Z+tY|`$ and its derivative at zero from the same minor formula give $`\ln(|Z+tY|/|Z|)\ll_l tDb/n`$ for $t\ge0$.

To transfer this to quotient volumes put $h=\sqrt{b/n}$. Use the [averaging inequality (6)](deleting-an-interval-from-the-ordinary-subset-sums.md#comparing-volumes-after-a-deletion) and scaling to obtain

~~~math
      V_\Lambda(Z)\le V_\Lambda((1+h)K)
                  \frac{|K+h^{-1}Y|}{|K|}
               \le V_\Lambda(K)\exp(O_{\kappa,l}(Dh)).
~~~

This proves (6). Here scaling a symmetric convex body by $t\ge1$ increases quotient volume by at most $t^D$.

Rounding one box with one such interval and attaching cells in the other direction gives

~~~math
                       \ln V_\Lambda(Z)=S+o(D).                       \tag{7}
~~~

Indeed subtracting a cell rounds points of $\mu+(1-2\eta-2\omega)K$ for $\kappa=\tau$ into binary readings. Conversely the attached cells at binary readings from distinct classes have disjoint interiors modulo $\Lambda$ up to null sets, and lie in $\mu+(1+2\omega)Z$. Each cell has quotient volume one.

## Reserving different intervals for different multiples

Take finitely many $`\beta_j\in[1/2,1-\tau/4]`$ such that for every $t\in[1/2,1]$ some $j$ satisfies $`|t\beta_j-1/2|\le\tau/2`$. For instance approximate $1/(2t)$ within $\tau/2$ by a grid truncated at $1-\tau/4$. Choose disjoint intervals $`I_j`$ as in (6) with $\kappa=\tau/8$.

Consider a box of real coefficients for $q u$ with intervals

~~~math
     [\beta_j-\tau/16,\beta_j+\tau/16]\ \text{ on } I_j,\qquad
     [2\eta,1-2\eta]\ \text{ elsewhere}.
~~~

Whenever an integral vector $v$ satisfies that $qv$ belongs to the image of this box, $iv$ is a binary reading modulo $G$ for every integer $i$ in the top half of $1,\ldots,q$. Indeed multiply the real preimage by $t=i/q$. On the designated interval $`I_j`$ it lies within $\tau$ of $1/2$. Every other coefficient lies in $[\eta,1-\eta]$, also on the remaining reserved intervals, for all sufficiently late inputs. We may perform the binary rounding separately for the different $i$.

The image of this box divided by $q$ contains a translate of $q^{-1}(1-4\eta)K$. Subtracting a cell from the smaller translate of $q^{-1}(1-4\eta-2q\omega/\kappa)K$ lands in the desired box image divided by $q$, since $K\supseteq\kappa Z$. By (6), (7) and quotient scaling, the resulting integral vectors give at least

~~~math
                 q^{-D}\exp(S-o(D))
~~~

distinct $`u=\pi_0(v)`$. We may discard zero, since $D\ln q=o(S)$. For retained inputs this follows from $D\ln(1/s)=o(S)$ and $q\omega=o(1)$. For $n\ge d^3$ it follows from $D\sim d$, $1/H\ll(\ln d)^3$ and $S\ge nH$. This proves the lower bound in (4).

## The upper estimate and the leading denominator

Each of the $q^d$ residue classes in $O/qO$ has a lift to an integral vector in $2q\omega Z$. Indeed start with any integral lift and subtract a vector of $q\mathbb Z^D$ to enter the $q$-fold dilation of the fundamental cell. Add one such representative per class to one lift in $\mu+Z$ of each member of $A\cap qO$. The resulting vectors project to distinct readings in $O$ by reduction modulo $qO$ followed by subtraction. Attaching cells and using (7) shows

~~~math
           q^d\,|A\cap qO|\le V_\Lambda((1+2(q+1)\omega)Z)
                          \le \exp(S+o(D)).
~~~

This proves (4).

## A bound using many bases

In both regimes of (4), every residue class $Y$ of $A$ modulo $qO$ satisfies, for all $q\ge2$ and every positive integer $k$ with $kd=o(n)$,

~~~math
    \frac{|Y|}{|A|}
    \le e^{o(D)}
       \left(\frac1q\sum_{j=0}^{q-1}|\cos(\pi j/q)|^k\right)^d
    \le e^{o(D)}(1/q+C/\sqrt{k})^d .                               \tag{8}
~~~

To prove (8) choose a block $J$ of $kd$ positions with expected number of selected columns $O(Dkd/n)$ under the minor law above. This exists by averaging over disjoint blocks. The derivative argument after (6) gives $`\ln(|Z+tZ_J|/|Z|)\ll tDkd/n`$ for $t\ge0$. Using quotient averaging with $h=\sqrt{kd/n}$ and scaling as before gives

~~~math
               V_\Lambda(Z+Z_J)\le e^{O(Dh)}V_\Lambda(Z).
~~~

Write $`A_J`$ for the binary readings on those positions in $O$. Attaching cells as in (7), now to lifts in a translate of $`Z+Z_J`$, gives $`|A+A_J|\le |A|e^{o(D)}`$.

Each consecutive block of $d$ columns is a unimodular basis of $O$, since $\alpha$ is a unit. Take independent fair bits on $J$ and reduce the resulting reading modulo $qO$. By Fourier inversion its largest probability is bounded by

~~~math
     \mathbb E_\chi
       \prod_{i\in J}\left|\frac{1+\chi(\alpha^i)}{2}\right|,
~~~

where $\chi$ is a uniform additive character of $O/qO$. Apply Hölder with exponent $k$ to the $k$ products over separate bases. Within any basis the character values are independent uniform $q$-th roots, giving the middle factor of (8). Comparing with a Gaussian integral on $0\le j\le q/2$ gives the last bound with an absolute $C$.

The number of classes of $`A_J`$ is at least the reciprocal of the maximum probability. Add one representative per class to each member of $Y$. The sums belong to $`A+A_J`$ and are distinct, since the residue determines the chosen representative. This proves (8).

Taking $k=\lfloor\sqrt{n/d}\rfloor$ gives $F(a,q)\le \exp(S-d\ln3+o(D))$ for every $q\ge3$. Sum through $`q<d^{10}`$ and use (1) thereafter to obtain, uniformly in $M\ge2$,

~~~math
                     E_0-MN=2\lfloor M/2\rfloor F(1,2)
                               +O\big(MN\exp(-d\ln3+o(D))\big).
~~~

Together with (2) and (4) this proves (5). When $D\sim d$ the error exponent is attained for $M\ge3$ by the $q=3$ lower bound in (4). In fact after removing all denominators smaller than any fixed $`q_0\ge2`$, the fraction of solutions left above the diagonal, normalized by $MN$, is $`\exp(-d\ln q_0+o(d))`$ for $`M\ge q_0`$ in this range. These counts concern equality at the algebraic unit. They do not force an exponential lower bound on $N$.
