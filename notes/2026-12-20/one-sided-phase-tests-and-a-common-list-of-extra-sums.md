# One-sided phase tests and a common list of extra sums

The [common deletion question](the-squared-mass-of-cyclic-phases-on-a-sparse-sample.md#a-deterministic-consequence-after-deleting-positions) asks for many separated phases with bounded total squared cost. We give a sufficient test for growth that can ignore **all** phases on one side of a separated site, at the cost of checking one auxiliary sequence. This sequence can come from just one residue class of a long stride multiplied by a short polynomial. We give an explicit bound explaining why a successful test needs some nonzero auxiliary phases.

The same argument constructs a list of $o(M)$ extra sums that makes every phase of bounded cost lift to a real recurrence on the whole interval. Here $M$ is asymptotic to the natural log of the number of binary sums. The list is common to all frequencies.

## An ordered inequality in any abelian group

Write $`|t|_*=\mathop{\mathrm{dist}}(t,\mathbb Z)`$ and take characters $z$ with values in $\mathbb R/\mathbb Z$, written additively. For two lists $v_i,y_j$ in an abelian group use independent Bernoulli digits $A_i,B_j$ of respective means $a_i,b_j$ in $(0,1/4]$. Put

~~~math
      X=\sum_i A_i v_i,\qquad Y=X+\sum_{j=1}^r B_j y_j .
~~~

For each $j$ choose a character $z_j$ with $`u_j=|z_j(y_j)|_*>0`$. Indices without a chosen test can be omitted from the sum on the left of (1). Set

~~~math
    D_j=\frac{\sum_i a_i|z_j(v_i)|_*^2+
                     \sum_{\ell\lt j} b_\ell |z_j(y_\ell)|_*^2}{u_j^2}.
~~~

Then in nats

~~~math
   \boxed{\displaystyle
    \frac12\sum_j b_j\exp(-8\pi^2D_j)
                    \le \mathsf H(Y)-\mathsf H(X).}                    \tag{1}
~~~

In particular **later** targets have no cost in row $j$, even when they have large phases. Neither list needs distinct elements.

To prove (1), condition first on $B_r,B_{r-1},\ldots,B_{j+1}$. The two conditional laws $P_0,P_1$ of $Y$ given $B_j$ have means against the complex character $e^{2\pi i m z_j}$ differing in modulus by

~~~math
    |e^{2\pi i m z_j(y_j)}-1|
       \prod_i |1-a_i+a_i e^{2\pi i m z_j(v_i)}|
       \prod_{\ell\lt j}|1-b_\ell+b_\ell e^{2\pi i m z_j(y_\ell)}|.
~~~

Take $m=\lceil1/(4u_j)\rceil\le1/u_j$. The first factor is at least $\sqrt2$ since $m u_j\in[1/4,3/4]$. For $0<t\le1/4$ we have

~~~math
 |1-t+t e^{2\pi i m v}|
       =\sqrt{1-4t(1-t)\sin^2(\pi m v)}
       \ge\exp(-4\pi^2t m^2 |v|_*^2)
~~~

by $\frac12\ln(1-s)\ge-s$ for $0\le s\le3/4$. Thus the difference has modulus at least $\sqrt2\exp(-4\pi^2 D_j)$. Total variation between the two laws is at least half this value. By Pinsker's inequality against the mixture $(1-b_j)P_0+b_j P_1$, their weighted divergence is at least $2b_j(1-b_j)$ times their squared total variation. Sum these conditional mutual informations in reverse order and use $\mathsf H(Y\mid B_1,\ldots,B_r)=\mathsf H(X)$.

## Seeds with almost full entropy

Take nontorsion algebraic units $\beta$ of degree $d$ with $H=\ln M(\beta)\to0$ and widths $n\to\infty$ such that $d\ln n=o(M)$, where $M=nH$. We work either in the additive group of $\mathbb Z[\beta]$ with $x=\beta$, or at an $n$-bit prime $p$ with $x$ a root of the minimal polynomial modulo $p$. In the latter setting $z(y)=\xi y/p\bmod1$.

Such units and primes can be taken if uniform exponential growth fails by the [lift and long reductions](balanced-equal-sums-with-all-gaps-near-the-packing-limit.md#taking-the-final-primes). One can also require all positive powers of $\beta$ to have degree $d$. Indeed, when conjugates merge at a power $m$, let $r>1$ be the common fiber size. Replace $\beta$ by its relative norm down to $\mathbb Q(\beta^m)$. This is a nontorsion unit since its $m$-th power is $\beta^{mr}$. Its degree is at most $d/r$, and its logarithmic Mahler measure is at most $H$ by subadditivity of positive parts of the log moduli in each fiber. Iterate before selecting primes.

Let $q\ge1$ satisfy $Q=qH\to0$ and $[\mathbb Q(\beta^q):\mathbb Q]=d$. Take a residue $a\bmod q$, and let $A$ contain all but $o(n/q)$ positions in this residue in $[0,n)$, with no other positions. Use the seed

~~~math
     v_i=F(x)x^i \quad (i\in A),\qquad a_i=Q.                         \tag{2}
~~~

Here $F$ is any integer polynomial nonzero at $x$, of degree $o(n)$ and coefficient bound $B\ge1$ with $d\ln B=o(M)$. In particular $F$ can be an integer. The [entropy bound for arbitrary sets](../2026-12-19/sparse-shannon-entropy-in-every-set-of-prime-cycle-powers.md#every-set-of-powers-at-a-unit) at $\beta^q$, of log measure $Q$, gives

~~~math
                         \mathsf H(X)\ge M-o(M).                     \tag{3}
~~~

Indeed the cardinality of $A$ is asymptotic to $n/q$, and multiplication by a fixed nonzero element preserves entropy. At the prime the binary equalities before multiplication agree with those at the unit, since a nonzero difference has absolute norm at most $n^d e^M\lt p$.

As targets use any $r\le n$ sums $y_j=\sum_{0\le i\lt n}c_{ij}x^i$ with integer coefficients bounded by $B$ in magnitude. Then

~~~math
                          \mathsf H(Y)\le M+o(M).                    \tag{4}
~~~

Indeed lift all sums to the unit. The width is at most $n+\deg F$ and the sum of absolute coefficients is at most $2n^2 B$ eventually. By the [embedding count](../2026-12-19/sparse-poisson-digits-carry-the-full-entropy.md#the-entropy-budget) the log support size is at most $(n+\deg F)H+d\ln(6(1+2n^2 B))$. This also bounds the entropy after reduction. In particular the log number of ordinary sums is $M+o(M)$ by taking $q=1,F=1$ in (3) and using the same support bound.

Thus for every fixed $D$ the indices admitting $D_j\le D$ have total weight $o(M)$. One can replace $Q$ by any fixed positive multiple of $Q$ in (2). One can also combine finitely many independent seeds, even at different strides, using (3) for any one of them and increasing the constant in the support bound.

## A one-sided test by translating a single character

Let $s$ be a multiple of $q$ with $sH=O(1)$. For every character $z$ we have

~~~math
 \boxed{\displaystyle
 |z(1)|_*^2 \le o(1)\left(
     Q \sum_{\substack{|t|\lt n\\ t\equiv a\bmod q}}
                   |z(F(x)x^t)|_*^2
      +sH\sum_{j=1}^{\lfloor n/s\rfloor}|z(x^{-js})|_*^2
                          \right).}                                 \tag{5}
~~~

Here and below the error is uniform in the characters. The second term has just **one** side. It can be replaced by its positive-exponent counterpart. Negative powers exist because $x$ is a unit.

Indeed take the targets $x^h$ for multiples $h$ of $s$ in $[0,n)$ in increasing order, with biases $\min(sH,1/4)$. Their total bias is bounded below by a positive constant times $M$. Use $y\mapsto z(x^{-h}y)$ for the target at $h$. The target phase is $z(1)$, the translated seed exponents lie in the first sum and the earlier target exponents lie in the second. If (5) fails on a subsequence, every row has bounded $D_j$, contradicting (1), (3) and (4). Reversing the order gives the other direction. More generally, one can replace $z(1)$ and $z(x^{-js})$ by $z(G(x))$ and $z(G(x)x^{-js})$ for any integer polynomial $G$ of degree $o(n)$ and coefficient bound $B$. Use only $h\lt n-\deg G$ and targets $G(x)x^h$.

In the prime, a sufficient condition for growth is therefore to find a frequency with a nonzero central phase and the parenthesis in (5) bounded by a constant times its squared central phase, on every proposed sequence of small units and reductions. Only **one** frequency per input would be needed. The cost can involve $O(M)$ target phases by taking $s$ a multiple of $q$ near $1/H$.

At the unit take $F=b$ an integer with $2\le b\le B$. Any bi-infinite solution $c_t$ modulo $b$ of the recurrence of the minimal polynomial defines a character by $z(\beta^t)=c_t/b\bmod1$. Indeed the first $d$ entries give its values on a basis, and the recurrence determines both directions. Now the entire first sum vanishes, giving

~~~math
         |c_0/b|_*^2
           \le o(sH)\sum_{j=1}^{\lfloor n/s\rfloor}|c_{-js}/b|_*^2 .  \tag{6}
~~~

Here one may always use $q=1$. More generally any character trivial on $F(\beta)\mathbb Z[\beta]$ makes the first sum vanish. This version uses a finite additive quotient since multiplication by $F(\beta)\ne0$ has nonzero determinant.

### Why exact vanishing alone cannot give a witness

There is a finite obstruction that covers even the first sum in (5) vanishing only on the indicated progression. For an automorphism $U$ of a finite abelian group $K$, $y\in K$, a character $z$ nonzero at $y$, and $N\ge1$, put

~~~math
       T=\sum_{j=1}^{N-1}|z(U^{-j}y)|_*^2/|z(y)|_*^2.
~~~

Take no seed in (1), targets $U^h y$ with $0\le h\lt N$, characters $z\circ U^{-h}$, and all biases equal to $1/(8\pi^2(1+T))$. The entropy is at most $\ln|K|$, so

~~~math
                          1+T\ge\frac{N}{16e\pi^2\ln|K|}.
~~~

At the unit, if the first sum in (5) vanishes, the character annihilates $F(\beta)\beta^a\mathbb Z[\beta^q]$. Indeed the displayed progression contains $d$ consecutive powers of $\beta^q$ after removing $\beta^a$, and these form a basis because $\beta^q$ is a unit. The quotient $K$ of $\mathbb Z[\beta]$ by this subgroup carries the automorphism $U$ of multiplication by $\beta^s$. Its size satisfies

~~~math
 \ln|K|\le d\ln((1+\deg F)B)+(\deg F)H+
                              (d/2)\ln d+(d-1)Q=o(M).
~~~

For the factor $F(\beta)$ use its absolute norm. For the index of $\mathbb Z[\beta^q]$ divide the absolute Vandermonde determinant at the conjugates of $\beta^q$ by the corresponding determinant at the conjugates of $\beta$, which is at least one by the integral discriminant. Hadamard's inequality on the rows gives the last two terms.

Thus $N=1+\lfloor n/s\rfloor$ gives $sH(1+T)\to\infty$ even without the sparse entropy theorem. At the prime exact vanishing forces $z=0$ already. A useful test in (5) must allow nonzero phases in the auxiliary progression.

## A short common list for all frequencies

Fix a seed (2). Let $\mathcal T$ be **any** family of targets as in (4), with no restriction on the size of the family. There is a list $R$ of $o(M)$ members of $\mathcal T$ such that, simultaneously for all characters,

~~~math
 \boxed{\displaystyle
   \max_{y\in\mathcal T}|z(y)|_*^2\le o(1) E_R(z),\qquad
   E_R(z)= Q\sum_{i\in A}|z(F(x)x^i)|_*^2+
                          \sum_{y\in R}|z(y)|_*^2 .}                 \tag{7}
~~~

The second sum counts multiplicities. Repetitions are permitted because (7) controls the maximum also on the list itself. For the family of ordinary powers every entry is an individual power.

Start with the empty list. While some $y\in\mathcal T$ and $z$ satisfy $`D|z(y)|_*^2>E_R(z)`$, append $y$ and save $z$ for that row. Give the appended entries bias $1/4$. Then $D_j\le D$ in (1). Put

~~~math
       L=1+(n+\deg F)H+d\ln(6(1+2n^2 B))-\mathsf H(X).
~~~

We have $1\le L=o(M)$. Every initial segment of length $r\le n$ satisfies $r\le8L\exp(8\pi^2D)$. Take $D=\ln(M/L)/(16\pi^2)$. This gives $r\le8\sqrt{ML}=o(M)$, so the procedure stops before $n$ steps. The stopping condition proves (7) with factor $1/D$.

Take now the full family of signed integer words of coefficient bound $B$, with $B$ an integer. If $E_R(z)\lt D/16$, then

~~~math
       \boxed{\displaystyle
                  B\sum_{i=0}^{n-1}|z(x^i)|_*
                       \le\sqrt{E_R(z)/D}.}                         \tag{8}
~~~

Indeed put $\delta=\sqrt{E_R(z)/D}\lt1/4$. Choose the sign of each power so its centered phase is nonnegative and add each signed power $B$ times. Every partial sum belongs to the family, so its phase is within $\delta$ of an integer. Each real increment is at most $\delta$ by (7). Starting from zero the real partial sums cannot pass from $[0,\delta]$ to $[1-\delta,1+\delta]$. This proves (8).

In particular take $B$ at least the coefficient height of the minimal polynomial $P=\sum_j P_j T^j$ when this is allowed, for example at sufficiently large final widths at each fixed unit. If $E_R(z)=O(1)$, the centered representatives $w_i$ of $z(x^i)$ have

~~~math
             \sum_{j=0}^d P_j w_{i+j}=0\quad(0\le i\lt n-d).
~~~

Each sum is an integer by $P(x)=0$, and its absolute value is $o(1)$ by (8). The list is selected before the frequencies and the bound applies right up to both ends of the interval.

This construction adds tests to a sparse progression. It does not remove sites from the phase cost in the common deletion question. A positive result would follow by finding, against every such short list for the full family, a character with bounded $E_R$ and $B$ times the sum of the distances bounded away from zero, or by constructing the single witness described after (5). Neither construction is established here.
