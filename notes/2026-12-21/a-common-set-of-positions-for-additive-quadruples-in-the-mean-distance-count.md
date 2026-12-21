# A common set of positions for additive quadruples in the mean distance count

## The joint law under a small gain

Use the [two integer counts](a-short-prefix-and-the-mean-distance-in-a-prime-cycle.md#two-integer-counts). Thus $p$ is an $n$-bit prime, $x$ has order at least $n$, $s=1/4$, $m=\lceil sn\rceil$ and $Q=2^{\lceil n^{2/3}\rceil}$. Put $y_i(u)=ux^i/p$ in $\mathbb T=\mathbb R/\mathbb Z$, $e(y)=e^{2\pi\mathrm i y}$ and $`\phi(y)=1-4\|y\|`$, using distance to zero on the circle. Write

~~~math
  \mathcal V=\{u:\|y_i(u)\|\le1/Q\ (0\le i\lt m)\},\qquad
  \mathcal C=\left\{u:\sum_{i\lt n}\phi(y_i(u))\ge sn\right\},
  \qquad V=|\mathcal V|,\quad C=|\mathcal C|.
~~~

The position indices range from zero through $n-1$. Choose a quadruple uniformly from the ordered solutions

~~~math
             u_1+u_2+u_3+u_4=0,\qquad u_j\in\mathcal C .
~~~

There are $\mathcal E(\mathcal C)$ such solutions, the additive energy, since $\mathcal C=-\mathcal C$. Suppose along a sequence with $n\to\infty$ that

~~~math
           a=n^{-1}\ln(p/V)\to0,\qquad \ln(C/V)=o(na).
~~~

This is the regime that would defeat the fixed proportional gain. With probability tending to one there is a common set $I\subseteq[0,n)$ with

~~~math
       |I|=sn+o(n),\qquad
         \sum_{j=1}^4\sum_{i\in I}\|y_i(u_j)\|=o(n).                \tag{1}
~~~

On its complement the first three phases are asymptotically independent and uniform. The empirical measures therefore converge weakly in probability,

~~~math
 \boxed{\displaystyle
    \frac1n\sum_{i\lt n}\delta_{(y_i(u_1),y_i(u_2),y_i(u_3))}
           \longrightarrow s\delta_{(0,0,0)}
                      +(1-s)\mathop{\mathrm{Haar}}_{\mathbb T^3}.}        \tag{2}
~~~

The fourth phase is determined by the other three. For example **every fixed nonzero integer combination of the first three inputs** has mean distance tending to $3/16$, including combinations for which the count imposes no condition. All these assertions concern the quadruple law. We give a bound on the fraction of exceptional quadruples below.

## An energy lower bound from the prefix

We first prove

~~~math
               \mathcal E(\mathcal C)\gg V^3/(9^d n^4),              \tag{3}
~~~

where $d$ is the degree of the [unit lift](a-short-prefix-and-the-mean-distance-in-a-prime-cycle.md#why-the-prefix-gives-enough-precision) $\theta$, and $a\to0$ suffices. Write $H=\ln M(\theta)$ for its log Mahler measure. We have $d\ll an^{1/3}$ and $H=o(1)$.

Take independent uniform $X,Y$ on $\mathcal V$ and put $Z=X-Y$. Every character has nonnegative expectation at $Z$. Write $S=\sum_{m\le i<n}\phi(y_i(Z))$. The [triangular expansion](a-short-prefix-and-the-mean-distance-in-a-prime-cycle.md#the-observable-for-the-second-count) is

~~~math
        \phi(y)=\sum_{k\ge1,\ k\ {\rm odd}} c_k\cos(2\pi k y),
       \qquad c_k=\frac8{\pi^2 k^2},\qquad \sum_k c_k=1 .
~~~

Consequently $\mathbb E S\ge0$ and $\mathbb E S^2\ge(n-m)/3$, by keeping the constant coefficient $\int_{\mathbb T}\phi^2=1/3$ on the diagonal. All other contributions are nonnegative. Since $|S|\le n-m$, we have $\mathbb E S_+\ge\mathbb E|S|/2\ge1/6$. Thus $\Pr(S\ge1/12)\gg1/n$. The prefix loses at most $8m/Q$ from $m$, so these pairs yield points of $\mathcal C$ for large $n$. Each difference has at most $V$ representations, giving a subset $B$ of $\mathcal C\cap(\mathcal V-\mathcal V)$ of size $\gg V/n$.

For $u\in 2\mathcal V-2\mathcal V$, center the first $m$ phases in $[-4/Q,4/Q]$. These real vectors lie in a subspace of dimension $d$. Indeed they obey the recurrence given by the monic minimal polynomial $P_\theta$ modulo one. Its coefficient sum in absolute value is at most $2^d e^H$, by multiplying the linear factors. Since $4\cdot2^d e^H/Q<1$, the recurrence holds over the reals. The first $d$ entries determine the rest.

In the sup norm on this subspace take a maximal collection of the vectors with mutual distances greater than $1/Q$. Balls of radius $1/(2Q)$ about them are disjoint and fit in the ball of radius $9/(2Q)$, so there are at most $9^d$ centers. Every point is within $1/Q$ of a center. Subtracting the corresponding residue gives an element of $\mathcal V$. Hence $|B+B|\le9^d V$, and Cauchy–Schwarz proves (3).

## A finite statement for the quadruple law

For this part we need only that $x\ne0$, with $p$ odd. Put

~~~math
   T(u)=\sum_{i\lt n}e(y_i(u)),\quad
   L(t)=\ln\mathbb E_{u\ {\rm uniform}}e^{t\Re T(u)},\qquad
   B_t=1+L(t)+\left(\ln\frac{p^3}{\mathcal E(\mathcal C)}-3snt\right)_+ .
~~~

Take $0<t\le1$ and $b\ge B_t$. There is a deterministic list of at most $\exp(O(b))$ sets of positions such that, except for a fraction at most $e^{-b}$ of the quadruples, one can choose $I$ from this list with

~~~math
    \big||I|-sn\big|+\sum_{j=1}^4\sum_{i\in I}\|y_i(u_j)\|
                                \ll b/t.                              \tag{4}
~~~

Moreover for $v=k_1u_1+k_2u_2+k_3u_3$, simultaneously for all integer triples $k$ nonzero modulo $p$,

~~~math
 \boxed{\displaystyle
    \left|\sum_{i\notin I} e(y_i(v))\right|
       +\left|\sum_{i\notin I}\phi(y_i(v))\right|
                           \ll \|k\|_1 b/t .}                         \tag{5}
~~~

The implied constants are absolute. The same estimates for the full sums hold after subtracting $sn$ inside each absolute value, by (4). The [list of aligned sets at the factorial crossing](../2026-12-20/the-shifts-of-the-aligned-phases-at-the-factorial-crossing.md#a-common-set-of-aligned-sites) concerns a single frequency. We use an energy decomposition here to obtain a list for quadruples with explicit control of the exceptional fraction.

For the proof, the log moment at $t$ of the real sum on any subset of sites with arbitrary phase rotations is at most $L(t)$. Expand each exponential in characters, drop the rotation phases and add the omitted sites using nonnegative coefficients and constant terms at least one. The same upper bound holds after any common nonzero dilation. For a sum of triangular weights with arbitrary signs, the bound is $L(t)+O(1)$. Indeed use Jensen over the $c_k$ and the preceding estimate for each harmonic. Multiples of $p$ have total weight $p^{-2}$ and contribute at most $p^{-2}e^{tn}=O(1)$, since $p\ge2^{n-1}$ and $t\le1$. In particular

~~~math
                    C\le p\exp(-snt+L(t)+O(1)).                       \tag{6}
~~~

## Finding positions on one piece

Suppose $A\subseteq\mathcal C$ has $\mathcal E(A)\ge p^3\exp(-3snt-32b)$. Then $|A|\ge p\exp(-snt-32b/3)$ and $\ln(|A|^3/\mathcal E(A))=O(b)$ by (6). The [Balog–Szemerédi–Gowers theorem](https://arxiv.org/abs/2308.10245) gives a subset $D\subseteq A$ with

~~~math
        \ln(p/|D|)\le snt+O(b),\qquad |D+D|\le e^{O(b)}|D|.
~~~

Here we used [Plünnecke's inequality](https://arxiv.org/abs/1101.3507) to pass from the difference set to the sumset.

Let $Y$ be uniform on $D$ and $a_{i,k}=\mathbb E e(k y_i(Y))$. For every $k$ nonzero modulo $p$,

~~~math
  t\sum_{i\lt n}\big(|a_{i,k}|+c\min(|a_{i,k}|,1-|a_{i,k}|)\big)
                              \le snt+O(b)                           \tag{7}
~~~

with an absolute $c>0$. Indeed apply the [repeated observation estimate (2)](a-finite-energy-inequality-for-weighted-character-sums.md#from-energy-to-a-set-of-characters) directly on $D$. Observing a fixed number of sums of $Y$ with independent uniform noises on $D$ costs at most $O(b)$ in mutual information by the doubling bound. The expected absolute posterior mean of each character is at least its summand on the left before multiplication by $t$. Align the posterior means by rotations and apply the relative entropy inequality against uniform probability. The rotated log moment is at most $L(t)$, which proves (7).

Define $\delta(z)=\min(|z|,1-|z|)+|z|-\Re z$ on the unit disk. Average (7) over odd $k$ with weights $c_k$. Multiples of $p$ cost at most $tn/p^2=O(1)$. Subtract $t\sum_{i,k}c_k\Re a_{i,k}\ge snt$, since $D\subseteq\mathcal C$. We get

~~~math
                     \sum_{i,k} c_k\delta(a_{i,k})\ll b/t.            \tag{8}
~~~

Put $`I=\{i:|a_{i,1}|\ge1/2\}`$. On $I$, $\delta(a_{i,1})=1-\Re a_{i,1}$ and off it $\delta(a_{i,1})\ge|a_{i,1}|$. Also $\sum_i\Re a_{i,1}=sn+O(b/t)$ since the upper bounds on $\sum_i\Re a_{i,k}$ for all the other harmonics in (7) leave at most $O(b/t)$ slack in the weighted average and $c_1>0$. Hence $|I|=sn+O(b/t)$.

### Halving the odd harmonics

At each $i\in I$ we claim

~~~math
             \mathbb E\|y_i(Y)\|\ll\sum_k c_k\delta(a_{i,k}).         \tag{9}
~~~

Write $A_k=1-\Re a_{i,k}$. We need to control $`\sum_k c_k A_k=4\mathbb E\|y_i(Y)\|`$. Call an odd $k$ good if $|a_{i,k}|\ge1/2$. Its cost $A_k$ equals $\delta(a_{i,k})$. If $A_1\ge1/16$, the first harmonic already proves (9). Otherwise start at a bad odd $k$ and repeatedly replace it by the odd $h=(k\pm1)/2$ until first reaching a good index. This terminates since $1$ is good. At every step

~~~math
                  A_k\le 8A_h+2A_1
~~~

by the triangle inequality on unit complex numbers followed by squaring. At the last step $A_k>1/2$, so the first good ancestor has $A_h>3/64$. The total weight of all descendants of any such $h$ is $O(c_h)$. For $h>1$, at depth $j$ there are at most $2^j$ descendants, each at least $2^j(h-1)+1$. For $h=1$ use the sum of all weights. Since $A_k\le2$, summing the costs of the bad indices assigned to each good ancestor proves (9).

Sum (9) over $I$ and apply (8). Retain at least half of $D$ by Markov's inequality to obtain a piece $D'$ with

~~~math
             |D'|\ge p\exp(-snt-O(b)),\qquad
             \sum_{i\in I}\|y_i(u)\|\ll b/t \quad (u\in D').         \tag{10}
~~~

## Controlling all but an exponentially small fraction of the energy

Starting with $A=\mathcal C$, remove a piece as in (10) while the energy of the remainder is at least $p^3 e^{-3snt-32b}$. By (6) and (10) there are at most $\exp(O(b))$ pieces. Record the set of positions for each one. If $A_0$ is the final remainder, the fraction of quadruples using any member of $A_0$ is at most

~~~math
        4\left(\frac{\mathcal E(A_0)}{\mathcal E(\mathcal C)}\right)^{1/4}
                     \le4e^{-31b/4}\le e^{-b}/3.
~~~

This follows by Fourier expansion of the zero-sum count and Hölder, since the fourth moment of the transform of an indicator gives its additive energy with the same normalization for each set.

Fix a choice of four pieces with sets of positions $I_1,I_2,I_3,I_4$. Consider three independent uniform inputs and complete by the negative of their sum. For $J=I_4\setminus I_1$, membership in the pieces forces

~~~math
  \sum_{j=1}^3\sum_{i\in I_j}\Re e(y_i(u_j))
               +\sum_{i\in J}\Re e(y_i(u_4))
                     \ge3sn+|J|-O(b/t)
~~~

by (10). The log moment at $t$ of the left side is at most $3L(t)$. Integrate first over $u_1$, observing that $J$ is disjoint from $I_1$ and the other two inputs merely rotate its phases. Then integrate over the two remaining inputs. Thus the fraction of quadruples of $\mathcal C$ in these four pieces is at most

~~~math
        \frac{p^3}{\mathcal E(\mathcal C)}
                \exp(-3snt-t|J|+O(b))\le \exp(-t|J|+O(b)).
~~~

The same argument works with either of the other free inputs. Taking a union over the choices of pieces costs $\exp(O(b))$. Outside a further fraction at most $e^{-b}/3$ we therefore have $|I_4\setminus I_j|\ll b/t$ for all three indices, choosing a sufficiently large absolute constant. Now $I=I_4$ satisfies (4) on each remaining choice of pieces. This step uses the additive constraint to make the positions common.

## The other positions

Fix such a choice and a triple $k$ as in (5). Permute the free inputs so that $k_1\ne0$ modulo $p$. The triple $v,u_2,u_3$ consists of independent uniform residues before imposing membership in the pieces. Put $`K=\|k\|_1\ge1`$. Membership implies

~~~math
           \sum_{i\in I}\|y_i(v)\|\ll Kb/t .
~~~

For $v$ test the complex sum on the complement of $I$ by one of four rotations, and use unrotated real parts on $I$. To test the triangular sum instead, use one of two signs on the complement and positive triangular weights on $I$. In both cases the log moment at $t$ is at most $L(t)+O(1)$ by the comparisons preceding (6). On $I$ the sum in either test is at least $sn-O(Kb/t)$. For $u_2,u_3$ use unrotated real parts on $I$, each giving at least $sn-O(b/t)$.

If the left side of (5) exceeds $A Kb/t$ for a large constant $A$, at least one of the six tests on the complement gives at least $A Kb/(4t)$. As in the previous section, exponential Markov bounds the exceptional fraction for the chosen pieces and $k$ by

~~~math
                     6\exp(-AKb/4+O(Kb)).
~~~

There are $O(K^2)$ triples at a given $K$ and $\exp(O(b))$ choices of pieces. Since $b\ge1$, summing costs at most $e^{-b}/3$ for sufficiently large $A$. This proves (4)–(5) with the stated exceptional fraction.

## Applying the finite estimate

Take $t=H$. Under the hypotheses for (1), the [two contributions to the gain](a-short-prefix-and-the-mean-distance-in-a-prime-cycle.md#splitting-the-gain-into-two-terms) give

~~~math
       d\ln Q=o(na),\qquad snH\sim na,\qquad
                       d\ln(2n)=o(nH).
~~~

In particular $nH\to\infty$ since $na\ge\ln Q-O(1)$. By (3) and the [prefix count](a-short-prefix-and-the-mean-distance-in-a-prime-cycle.md#reading-the-degree-from-a-second-precision),

~~~math
    \ln(p^3/\mathcal E(\mathcal C))\le3\ln(p/V)+O(d+\ln n)
                                      =3snH+o(nH).
~~~

Also $L(H)\le nP(H)+O(1)=o(nH)$, using the [prime-grid coupling](a-single-prime-error-for-band-persistence-and-the-return-index.md#coupling-with-a-bounded-total-error) and the [critical pressure bound](the-exact-energy-exponent-of-a-fixed-band-from-two-pressures.md#bounds-as-the-measure-decreases). Indeed the unrounded torus log moment is at most $nP(H)$ by superadditivity, retaining products of constant terms on consecutive intervals.

Thus one may take $b\to\infty$ with $B_H\le b=o(nH)$. The list has size $\exp(o(nH))$ and (4) gives (1). For any fixed nonzero $k\in\mathbb Z^3$, (5) makes the corresponding Fourier coefficient of the empirical law on the complement tend to zero. Approximation by trigonometric polynomials gives the Haar assertion. Combining with (4) gives (2).

## A smaller error independent of the precision cost

For completeness one can remove $d\ln Q$ from the energy error. Under the same hypotheses,

~~~math
              \ln(p^3/\mathcal E(\mathcal C))
                       \le 3snH+O(d\ln(2n)).                        \tag{11}
~~~

Take the embedding box of the [prefix volume argument](a-short-prefix-and-the-mean-distance-in-a-prime-cycle.md#reading-the-degree-from-a-second-precision) with half-widths

~~~math
            \frac{1}{1000nd\max(1,|\sigma\theta|^m)}.
~~~

In the metric multiplying each embedding by $\max(1,|\sigma\theta|^m)$ the covering radius for prime-grid rounding is $O(d(e^{mH}/p)^{1/d})=o(1/(nd))$. Let $U$ be the grid points obtained by rounding this box. By the Haar volume bound, $|U|\ge p\exp(-mH-O(d\ln(2n)))$. They have representatives in twice the box. Their prefix phases are bounded in turns by $1/(100n)$ by the trace bound. Thus differences lose at most $8m/(100n)<1/12$ from $m$ on the prefix for large $n$.

Repeat the suffix second-moment proof of (3) on $U$. We get a subset of $\mathcal C\cap(U-U)$ of size $\gg |U|/n$. The grid cells of $2U-2U$ lie in the projection of nine times the original box. Their total measure is at most $9^d$ times its Haar measure, since the original box projects injectively by pairing with the first $d$ powers. Thus $|2U-2U|\le9^d|U|$. Cauchy–Schwarz proves (11).

In particular $b$ in (4)–(5) may be taken of order $nP(H)+d\ln(2n)$, with the list size and exceptional fraction measured at this smaller scale. The argument does not exclude the small-gain sequence.
