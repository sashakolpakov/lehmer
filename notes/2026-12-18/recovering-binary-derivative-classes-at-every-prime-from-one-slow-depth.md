# Recovering binary derivative classes at every prime from one slow depth

Let $p$ be a sufficiently large prime, $n=\lceil\log_2p\rceil$, and $x\in\mathbb F_p^\times$ have order at least $n$. For a uniform binary word $U$ of width $n$, read $W_t=U\bmod(T-x)^t$ over $\mathbb F_p$, at integer depth $t\ge1$. Put
~~~math
        a=-\frac1n\ln\max_y\Pr(W_t=y),\qquad L_a=\ln(1/a),\qquad
        \rho_n=\left(\frac{\ln\ln n}{\ln n}\right)^{3/4}.
~~~
One can also use the negative log collision probability or log support size divided by $n$ in the hypotheses, since these are at least $a$.

**Theorem.** There are absolute small positive constants $c,c_0$ such that if $a\le c_0$ and either
~~~math
               a\le c\rho_n
                    \qquad\text{or}\qquad
               a\ln n\le c\,t L_a,                                     \tag{1}
~~~
there is a monic irreducible integer polynomial $P$ of a nontorsion unit, reducing simply at $x$, with $d=\deg P$ and $H=\ln M(P)$ satisfying
~~~math
 \begin{aligned}
                  t H &\le a(1+C\exp(-\pi^2/(4\mathrm e a))),
           \\ dt^2 &\ll na/L_a,\qquad dt\ln n\le n/10 .
 \end{aligned} \tag{2}
~~~
Moreover
~~~math
         dt^2\ll \frac{n a^{4/3}}{L_a}
                   \quad\text{if } a\le c_1(\ln\ln n)^{-3/2},           \tag{3}
~~~
for an absolute $c_1>0$. This stronger degree estimate includes the entire first range for large $n$.

Define the two integer cutoffs
~~~math
        J=\left\lfloor\frac{n}{4d\ln n}\right\rfloor,\qquad
        N=\left\lfloor\frac{n}{8H}\right\rfloor .
~~~
We have $J\ge t$, $N\ge n$. For every nonzero integer polynomial $Z$ of degree below $N$ with coefficient absolute values at most $n$,
~~~math
      \boxed{\displaystyle
        \min(J,\mathop{\mathrm{ord}}_{T=x}\overline Z)
                      =\min(J,\mathop{\mathrm{ord}}_P Z).}                \tag{4}
~~~
Thus on the entire binary cube of width $N$ every partition by the first $j$ Hasse derivatives at $x$ coincides with the partition by residues modulo $P^j$ for $1\le j\le J$. No primes have been excluded. The depth cutoff is at least a constant times $t^2L_a/(a\ln n)$, improved to a constant times $t^2L_a/(a^{4/3}\ln n)$ under (3). In the first range of (1) this last bound is $\gg t^2$.

The [simultaneous recovery theorem](simultaneous-recovery-of-all-binary-collision-multiplicities-at-slow-multipliers.md) allows all depths at widths of order $n$ for arbitrarily slowly vanishing ordinary rates, with exceptional primes. The present result uses smallness at just one chosen depth, with the explicit restrictions (1).

## Locating a factor with enough multiplicity

Use [the construction and estimates (6)–(7) for a large Hasse class](a-sharp-linear-lower-bound-for-binary-hasse-readings.md#an-integer-polynomial-from-a-large-modular-class). They give a monic integral $F$ of degree $O(na/L_a)$ below $n$, with unit constant coefficient, such that $\overline F$ vanishes to order at least $t$ at $x$. All irreducible factors of $F$ reducing to zero at $x$ are noncyclotomic. Whenever $P^s$ is such a factor with its full multiplicity, write $d=\deg P$ and $H=\ln M(P)$. The native peak cost $A_{n,s}$ for the binary remainder modulo $P^s$ satisfies
~~~math
           A_{n,s}/n\le a+C e^{-c_2 L_a/a}\le2a,\qquad
           s H\le a(1+C\exp(-\pi^2/(4\mathrm e a))) .                  \tag{5}
~~~
Also the largest such $s$ satisfies
~~~math
                       (t-s)_+\ll a\ln n/L_a                           \tag{6}
~~~
by [the discriminant estimate](a-sharp-linear-lower-bound-for-binary-hasse-readings.md#how-much-depth-can-disappear-under-reduction).

For every such factor the [quadratic multiplicity bound (1)](a-quadratic-cost-for-repeated-roots-in-binary-return-lattices.md) implies
~~~math
                     ds^2\ll na/L_a.                                  \tag{7}
~~~
Indeed it first gives $ds^2/n\ll a$ and substituting back gives the logarithmic saving. If $a\le c_1(\ln\ln n)^{-3/2}$, we may sharpen this to
~~~math
                     ds^2\ll na^{4/3}/L_a .                            \tag{8}
~~~
To check the hypothesis of [the full-degree estimate (10)](propagating-multiplicities-through-disjoint-groups-of-prime-strides.md#when-all-conjugates-can-be-used), let $H_d$ denote the minimum log measure of a nontorsion unit of degree at most $d$. By the [degree lower bound](the-first-derivative-to-reach-one-for-an-arbitrary-binary-collision.md#location-of-the-crossing), $\ln(H/H_d)\ll\ln\ln n$. For $R=n/(ds^2)$, (7) gives $R/\ln(2+R)\gg1/a$. This alone suffices for $a\ll(\ln\ln n)^{-2}$. For the stated larger range take instead the test width
~~~math
                   n'=\lceil C ds^2(\ln\ln n)^2\ln\ln\ln n\rceil
~~~
with $C$ large enough that the full-degree hypothesis holds at $n'$. If $n<n'$, monotonicity and independent concatenation of most likely classes give $A_{n',s}/n'\le 2A_{n,s}/n\le4a$. But (2) of the cited estimate at $n'$ gives $A_{n',s}/n'\gg(\ln\ln n)^{-3/2}$, impossible for sufficiently small $c_1$. Thus $n\ge n'$, and the full-degree bound at $n$ gives $a\gg(\ln(2+R)/(1+R))^{3/4}$. Inverting this inequality proves (8).

In the first range of (1) we have $L_a\gg\ln\ln n$, so (8) gives $d\ln n\le n/10$ by taking $c$ small. This holds for every marked irreducible factor. There cannot be two of them, and none can acquire repeated roots modulo $p$. In fact the absolute discriminant of a single factor or the product of two different ones is a positive integer with logarithm at most
~~~math
            (d_1+d_2)(\ln(d_1+d_2)+2\ln M(F))<\ln p
~~~
by Hadamard on the Vandermonde matrix, using $d_2=0$ in the single case and $\ln M(F)\le 1/10$ from the construction. In either forbidden case the discriminant would be divisible by $p$. Hence $s\ge t$ for the unique marked $P$. Now (8) gives $dt\ln n\le n/10$ as well, by the same choice of $c$.

In the second range take $P$ with the largest $s$. Then (6) gives $s\ge t/2$ for $c$ small. In (7) this gives $dt\ln n\ll n a\ln n/(t L_a)\le Cc n$. Thus again $dt\ln n\le n/10$, and the same discriminant argument shows that $P$ reduces simply at $x$. Other factors of the auxiliary $F$ need not be controlled. Both cases give (7) and, when available, (8) with $s$ replaced by $t$ up to absolute factors.

## Exact recovery through the larger rectangle

From (5) we have $H\le 3a/t$ by $s\ge t/2$ and small $a$. In particular $H\le1/8$ and $N\ge n$. Also $\ln N=(1+o(1))\ln n$ by the degree lower bound at $d\le n$.

Write $Z=P^j A$ with $P\nmid A$. If $j\ge J$, then both sides of (4) equal $J$. Otherwise the Hasse derivative $D_jZ$ takes the nonzero value $P'(u)^j A(u)$ at each complex root $u$ of $P$. By the coefficient bound it has magnitude at most $n N^{j+1}\max(1,|u|)^N$ there. The nonzero integer resultant satisfies
~~~math
   \begin{aligned}
     \ln|\mathop{\mathrm{Res}}(P,D_jZ)|
       &\le d\ln n+d(j+1)\ln N+NH
       \\ &\le n/10+(1+o(1))n/4+n/8<\ln p .
   \end{aligned}
~~~
Thus $D_jZ(x)\ne0\bmod p$. All earlier coefficients vanish modulo $p$ by the factor $P^j$. This proves (4). Since $J\ge t$, the native peak cost at depth $t$ is now exactly $na$, including in the second case when $s$ might initially have been smaller than $t$. The [native bound (4)–(5)](a-sharp-linear-lower-bound-for-binary-hasse-readings.md#the-native-estimate-with-a-repeated-factor) gives $tH\le a(1+C\exp(-\pi^2/(4\mathrm e a)))$ by the same inversion as in (5). This proves (2)–(4).

## Uniform consequences for the counts

The same polynomial works for **all** depths satisfying (1) and $a\le c_0$ at the given pair $(p,x)$. Indeed each candidate has degree at most $n/(10\ln n)$ and log measure at most $1/8$. If two candidates were different, their product would have nonzero discriminant of magnitude less than $p$ by the same Vandermonde bound, yet a repeated root modulo $p$.

Write $H_n$ for the minimum log measure of a nontorsion algebraic unit of degree at most $n$, and put $v=tH_n$. For a uniform binary word of width $n$ define $a_1=a$ and $a_2=-n^{-1}\ln\Pr(W_t=W'_t)$ with an independent copy $W'_t$. Suppose $0<v\le c_0$ and either
~~~math
             v\le c\rho_n
                 \qquad\text{or}\qquad
             H_n\ln n\le c\ln(1/v).
~~~
Then at every eligible prime and multiplier,
~~~math
       \boxed{\displaystyle
        \frac1n\ln|\mathop{\mathrm{supp}}W_t|\ge a_b
            \ge v\left(1-C\exp\left(-\frac{b\pi^2}{4\mathrm e\, v}\right)\right)
                                      \qquad (b=1,2).}                  \tag{9}
~~~
This enlarges [the range (8) and removes the single-factor hypothesis of (9)](a-sharp-linear-lower-bound-for-binary-hasse-readings.md#two-cases-where-the-full-slope-survives-at-every-prime).

Indeed if $a_b<v$ then $a\le a_b<v$, so (1) holds. By (4) the probability is the native probability at depth $t$. Write $l=tH$. We have $v\le l\le v(1+C\exp(-\pi^2/(4\mathrm e v)))$ by (2), hence $1/l=1/v+o(1)$ as $v\to0$. Apply [the native estimate (5)](a-sharp-linear-lower-bound-for-binary-hasse-readings.md#the-native-estimate-with-a-repeated-factor) at $l$ with the appropriate $b$. This proves (9). The support comparison follows by summing probabilities and by Cauchy–Schwarz.

## Reading farther at the same multiplier

For ordinary sums the recovery has a more precise width. For any positive integer $m$ satisfying
~~~math
                      d\ln m + mH<\ln p,                               \tag{10}
~~~
two binary words of width $m$ agree at $x$ exactly when they agree modulo $P$. In fact their nonzero difference $Z$ has coefficients bounded by one. If $P\nmid Z$, then $`0<|\mathop{\mathrm{Res}}(P,Z)|\le m^d e^{mH}<p`$, as in the proof of (4).

In particular along any sequence satisfying (1) with $a\to0$ and $d\ln n=o(n)$ there is a width
~~~math
                       m=(1-o(1))\frac{\ln p}{H}
~~~
at which the largest probability of an ordinary sum is $p^{-1+o(1)}$, and the support has size $p^{1-o(1)}$. For instance the degree condition holds if $a=o(\rho_n)$ by (3). To choose the width take $m=\lfloor(\ln p-3d\ln n)/H\rfloor$, positive for large $n$. We have $\ln m=(1+o(1))\ln n$ by the degree lower bound and $H\le1/8$, giving (10). Now $H\to0$ by (2), so the native estimate for $s=1$ gives negative log peak at least $(1-o(1))mH$. The upper bound is $\ln p$ by the number of possible residues.

The width in this last conclusion can exceed $n$ by an unbounded factor. A uniform exponential lower bound for the original $n$ sites still requires control when $H$ is small.
