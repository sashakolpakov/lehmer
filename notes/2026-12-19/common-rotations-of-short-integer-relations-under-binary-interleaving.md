# Common rotations of short integer relations under binary interleaving

Suppose the [one-class test](one-residue-class-of-one-zero-sum-and-the-exact-cutoff.md#finite-group-question) fails. Every signed relation on the given interval then vanishes separately in every class. We prove a consequence for **arbitrary integer coefficients**. All relations below a weight threshold must vanish at a common, large set of rotations. At prime strides this forces complete splitting for relations involving sufficiently few classes. Conversely a violation gives exponentially many first-class values of signed zero sums, with an exponent measured against the original binary count.

## A criterion using only the prime field

Let $p$ be an odd prime, $n=\lceil\log_2 p\rceil$, $k\ge 2$ and $x\in\mathbb F_p^\times$. Suppose $y=x^k$ has order at least $n$. Put

~~~math
  A_m=\left\{\sum_{i=0}^{m-1}b_i y^i:b_i\in\{0,1\}\right\},
  \quad S_m=\ln|A_m|,\quad A=A_n,\quad S=S_n,\quad R=n/S .
~~~

Use the set of first-class values

~~~math
  T=\left\{u_0:u\in(A-A)^k,\ \sum_{j=0}^{k-1}x^j u_j=0\right\}.
~~~

Take any collection $\mathcal P$ of integer polynomials vanishing at $x$ modulo $p$. Write

~~~math
 P(X)=\sum_{j=0}^{k-1} X^j P_j(X^k),\qquad
   L(P)^2=\sum_{j=0}^{k-1}\|P_j\|_1^2 ,
~~~

where $`\|P_j\|_1`$ is the sum of absolute values of the integer coefficients. Suppose $\deg P\lt kb$ and $L(P)\le L$ throughout, with an integer $1\le b\lt n$. Compute over $\mathbb F_p$ the integer

~~~math
 r=k-\deg\gcd\big(X^k-y,\ P(X)\ (P\in\mathcal P)\big).
~~~

When $p\nmid k$, the number $k-r$ counts those $\omega^k=1$ for which **every** polynomial in the collection vanishes at $\omega x$, allowing rotations in the algebraic closure.

**Theorem.** For $R$ sufficiently large let $V=\ln R$, $E=\ln(2+V)/(1+V)$ and $Q=2S-S_{2n}$, so $0\le Q\le S$. There is an integer $g\ge1$ depending only on $p,y,n$, with

~~~math
             g\le (1+O(E)) S/V ,\qquad g\ll Q/V,
~~~

such that simultaneously for all these collections,

~~~math
 \boxed{\displaystyle
   \frac{k-1}{k}\ln|T|
      \ \ge\ \frac rk S_{n-b}
           -\frac g2\ln\left(1+\frac rk L^2\right)-O(EQ).}           \tag{1}
~~~

In particular if $`T=\{0\}`$, for $b\le n/2$ and $0\le a\le1$, **all** such polynomials with $L(P)\le R^a$ satisfy

~~~math
                  \frac rk\le\frac{a+o(1)}{1-b/n}                     \tag{2}
~~~

as $R\to\infty$. There is no charge for the number of polynomials. One can include relations with varying starting positions by first dividing each by its lowest power of $X$.

For a concrete consequence fix $0<\epsilon<1/2$. At every sufficiently large **prime** stride $k$, any integer polynomial $P$ with

~~~math
 \begin{gathered}
 P(x)=0,\qquad \deg P\lt k\lfloor\epsilon n/4\rfloor,\qquad
           \max_j \|P_j\|_1\le k^{1/2-\epsilon},
        \\ 1\le\#\{j:P_j(y)\ne0\}\le \epsilon k/4
 \end{gathered}                                                       \tag{3}
~~~

forces $\ln|T|\ge c\epsilon S$ with an absolute $c>0$. More generally the same conclusion holds with the coefficient restriction replaced by $L(P)\le k^{1-\epsilon}$. For example, a polynomial supported on two classes may carry in each total absolute coefficient weight up to $k^{1-\epsilon}/\sqrt 2$. The conclusion concerns signed digits in the original interval even when the input has larger coefficients.

If $p$ generates the multiplicative group modulo $k$, the upper bound on the number of nonvanishing classes in (3) can be deleted. In particular **every** short relation of the indicated weight with even one nonzero class then suffices.

## A larger alphabet with full splitting at every stride

For $b\le n/2$, $R$ sufficiently large and $r\ge1$, (1) gives

~~~math
 \frac{k-1}{k}\ln|T|\ge \frac{S}{2k}
            - C Q\,\frac{\ln(2+V)+\ln(1+L)}{V}.                       \tag{4}
~~~

Indeed $S_{n-b}\ge S/2$ by subadditivity. In particular suppose $R\to\infty$ and $Q=O(S/\ln n)$. At any $k=o(V)$, if the binary interleaving is injective, **every integer relation of degree below $k\lfloor n/2\rfloor$ with coefficients of size at most $n^D$ splits into its classes**, for every fixed $D>0$ and all sufficiently large indices. There is no primality or support restriction here. To see this use $L\le kn^{D+1}$, so the subtracted term in (4) is $o(S/k)$. The rank $r$ must be zero, precisely divisibility by $X^k-y$ in the prime field.

Equivalently, the map $(u_j)\mapsto\sum_{j=0}^{k-1} x^j u_j$ retains exact injectivity on the product of the $k$ sets with digits $0,\ldots,\lfloor n^D\rfloor$ at width $\lfloor n/2\rfloor$. The conclusion follows by subtracting two such tuples. This gives a way to use a collision with large digits in the original binary test. In fact a failure of the larger-digit injectivity in this range gives $\ln|T|\ge (1/2-o(1))S/k$.

One can even take the larger digits on a fraction tending to one of the sites in each class. Use any integer $1\le b\lt n$ with $(n-b)V/(nk)\to\infty$, for instance $b=n-\lceil n\sqrt{k/V}\rceil$. Indeed $S_{n-b}\ge S/\lceil n/(n-b)\rceil$ and the same subtracted term is $O(S/V)$, which is now $o(S_{n-b}/k)$. Thus (1) still forces $r=0$.

## A Euclidean norm for the ordinary word

We first obtain a monic integral polynomial $G$ of degree $g\ge1$, with unit constant term and $G(y)=0$ modulo $p$. In real power coordinates modulo $G$ there is a Euclidean norm $`\|\cdot\|`$ such that

~~~math
 \left\|\sum_{i=0}^{n-1} c_i X^i\bmod G\right\|\le \sqrt g
            \quad (|c_i|\le1),\qquad
   -\ln\det_{\|\cdot\|}\mathbb Z^g\le S+O(EQ).                       \tag{5}
~~~

The determinant means covolume in this norm. The dimension estimate in (1) will follow from the same construction.

Use the [small native model and estimates (7)–(9)](the-height-of-a-dilate-from-the-loss-in-one-affine-intersection.md#choosing-a-small-native-model) at width $n$. In their notation take the full gcd $F$, write $f=\deg F\ll Q/V$, let $O=\mathbb Z[X]/(F)$, and let $I$ be the kernel of evaluation at $y$ in the prime field. Here we use $0\le 2S-S_{2n}\le S$. With the width-$`w`$ Lewis norm on $O$, write

~~~math
 D_w=-\ln\det_w O,\qquad
 \mathcal F_w(I)=\max_{J\subseteq I}(-\ln\det_w J)
~~~

over sublattices. The cited estimates give, for $n\le w\le n+f$,

~~~math
 D_w\ll S,\qquad
 D_w-\mathcal F_w(I)\le S+O(EQ).
~~~

Indeed $D_w-D_n\ll EQ$ and the identity contracts, so $\mathcal F_w(I)\ge\mathcal F_n(I)$.

At some such $w$ a maximizing lattice $J$ has rational span invariant under $X$, by the [two-contraction argument](all-ideals-at-a-single-slow-binary-word.md#the-contribution-of-an-invariant-subspace). Its saturation in $O$ is $GO$ for a monic divisor $G$ of $F$. Then $J=I\cap GO$ by maximality. Since $-\ln\det_w GO\le D_w$ by the same ambient maximizing property, $[GO:J]\le\exp(D_w)<p$ when $R$ is sufficiently large. The index divides $p$, so $J=GO$, $G(y)=0$ and $g=\deg G\ge1$.

In the quotient metric on $\mathbb Z[X]/(G)$, minus the log covolume is $D_w-\mathcal F_w(I)$. All coefficient vectors from the width-$`n`$ cube of radius one give norm at most $\sqrt f$ since this holds before projection. The volume of this ball in ordinary power coordinates is at most $\exp(S+O(EQ)+O(f))$ since a $g$-ball of radius $\sqrt f$ has Euclidean volume at most $(C\sqrt{f/g})^g\le e^{O(f)}$.

Write $Z$ for the image modulo $G$ of the centered unit cube of side one at width $n$. The preceding bound gives $\ln\mathrm{vol}(Z)\le S+O(EQ)$. Every block of $g$ consecutive columns is a unimodular basis since $X$ acts by an integral automorphism. By Brunn–Minkowski on $\lfloor n/g\rfloor$ disjoint blocks,

~~~math
          g\ln\lfloor n/g\rfloor\le \ln\mathrm{vol}(Z)\le S+O(EQ).
~~~

Since $g\le f\ll S/V$, the logarithm on the left is at least $V$ for large $R$, as required. For (5) take the [Lewis norm](lifting-masks-at-the-actual-log-support.md#a-metric-for-the-entire-word) for $G$ itself at width $n$. The coefficient bound follows from its quotient formula. The negative log covolume is at most $\ln\mathrm{vol}(Z)$ by the [weighted minor bound (5)](all-ideals-at-a-single-slow-binary-word.md#volume-after-identifying-native-readings).

## Independent shifts of the given relations

In the algebra $\mathbb F_p[X]/(X^k-y)$ the ideal generated by the collection has dimension $r$, by the gcd formula. It is spanned by the shifts $X^aP$, $0\le a<k$, so choose $r$ of them as a basis. Write the chosen shifts over the integers as

~~~math
                X^{a_h}P^{(h)}(X)
                    =\sum_{j=0}^{k-1} X^j C_{jh}(X^k),
                           \qquad 1\le h\le r .
~~~

In each column the shift permutes the classes and may multiply a class by the variable. Thus $\deg C_{jh}\le b$ and $`\sum_j\|C_{jh}\|_1^2\le L^2`$. The matrix $C(y)$ has column rank $r$ and each column is killed by the functional $\Pi(u)=\sum_j x^ju_j$.

Take $U$ uniform on one representative in $A^k$ per value of $\Pi$. Take $W_1,\dots,W_r$ independent of each other and of $U$, each uniform on $A_{n-b}$. Then

~~~math
                    U+C(y)W
~~~

determines $U$ by applying $\Pi$, and hence $W$ by the column rank. Its entropy in nats is $\ln|\Pi(A^k)|+rS_{n-b}$.

Choose fixed binary representatives of all input values. For row $j$ form the random integral remainder $Z_j$ modulo $G$ using the representative of $U_j$ and adding the products of $C_{jh}$ with the representatives of $W_h$. This determines the field output in that row. Its variance in the norm (5) satisfies

~~~math
       \mathbb E\|Z_j-\mathbb E Z_j\|^2
            \le g\left(1+\sum_h\|C_{jh}\|_1^2\right).
~~~

Indeed the products have degree below $n$ with coefficients bounded by $`\|C_{jh}\|_1`$. The summands within the row are independent, so their centered second moments add.

Add a uniform independent vector in the centered unit cell of the integral power basis. Its squared norm is at most $g$ by (5). These translated cells are disjoint up to boundaries, so the differential entropy in metric volume equals the discrete entropy of $Z_j$ plus the log covolume. Gaussian maximal entropy with the trace bound now gives

~~~math
       \mathsf H(Z_j)\le S+O(EQ)+
                 \frac g2\ln\left(1+\sum_h\|C_{jh}\|_1^2\right).
~~~

Here $O(g)$ is absorbed in $O(EQ)$. By subadditivity of entropy and concavity of the logarithm,

~~~math
         \ln|\Pi(A^k)|+rS_{n-b}
              \le kS+O(kEQ)+\frac{kg}2\ln(1+rL^2/k).
~~~

By [peeling off the first class](one-residue-class-of-one-zero-sum-and-the-exact-cutoff.md#recovering-all-classes-by-peeling-off-just-the-first-one), $kS\le\ln|\Pi(A^k)|+(k-1)\ln|T|$. This proves (1). One can replace $rL^2$ by the sum of the squared weights of just the selected basis relations.

## Keeping the fraction of the word

For $m=n-b\ge n/2$ we have uniformly

~~~math
                         S_m\ge(m/n-o(1))S .                           \tag{6}
~~~

In fact the [small native model (8)](the-height-of-a-dilate-from-the-loss-in-one-affine-intersection.md#choosing-a-small-native-model) at width $m$ gives a reducing unit of native log count $S_0=S_m+o(S_m)$, since $S_m/m\le2/R$. For that unit the [later-width bound (24)](two-blocks-suffice-for-the-loss-at-a-single-multiplier.md#retaining-the-full-support-excess-at-every-later-width) bounds its width-$`n`$ log count by $nH+X+o(X)$, with $X=S_0-mH\ge0$ for the full gcd measure $H$ there. Reduction gives $S\le (n/m)S_0+o(S_0)$, proving (6). Substitution in (1) proves (2).

## Prime strides

We verify (3). If $kS\ge2\ln p$, peeling gives $\ln|T|\ge S/2$. Otherwise $R>k/(2\ln2)$. We also have $k\ll(\ln n)^3$ for large $k$. Indeed $S/n<2\ln2/k$ allows the [all-prime bound](the-original-binary-count-at-the-one-in-sixty-eight-cutoff.md#a-bound-at-every-prime) at $y$, followed by the [log measure estimate in terms of degree](../2026-12-18/one-short-orbit-and-the-exact-exponential-threshold.md#a-comparison-at-every-bit-length). Here $n\to\infty$ since $S\ge\ln2$. In particular $p>k^{k^2}$.

For such $p$ every square minor of the $k$-point Fourier matrix in the algebraic closure of the prime field is nonzero. We include the argument. For distinct row indices $a_i$ and distinct column indices $c_j$ from $0$ through $k-1$, with $1\le i,j\le t$, divide $\det(Z_i^{c_j})$ by the Vandermonde in the $Z_i$. The quotient is an integer polynomial by alternation. At $(1,\ldots,1)$ its value, up to sign, is

~~~math
       \det\left(\binom{c_j}{i-1}\right)_{i,j=1}^t
                =\frac{\prod_{i\lt j}(c_j-c_i)}{\prod_{i=0}^{t-1}i!}.
~~~

For the first identity substitute $Z_i=1+u_i$ and use the lowest alternating degree in the determinant. The second follows from the leading coefficients of the binomial polynomials. The displayed value is nonzero modulo the prime $k$. Therefore at $Z_i=\zeta^{a_i}$ for a complex primitive $`k`$th root $\zeta$ the quotient is nonzero by reduction modulo $1-\zeta$, where the residue field has size $k$. The Vandermonde is nonzero too. Each conjugate of the original determinant has absolute value at most $t^{t/2}$ by Hadamard. Its nonzero absolute norm is thus less than $p$, so reduction at any primitive $`k`$th root in characteristic $p$ preserves nonvanishing.

Now take $`\mathcal P=\{P\}`$. The vector $(x^jP_j(y))_j$ has support size $t$ between one and $\epsilon k/4$. If there were $t$ vanishing rotations, the corresponding square Fourier minor would annihilate its nonzero entries. Thus $r/k\ge 1-\epsilon/4$. Use $b=\lfloor\epsilon n/4\rfloor$, (6), and $L\le k^{1-\epsilon}$ in (1). In units of $S$ the first term on the right is at least $(1-\epsilon/4)^2-o(1)$ and the subtracted terms together are at most $1-\epsilon+o(1)$. This gives the assertion, for instance with $c=1/4$.

If $p$ generates the multiplicative group modulo $k$, the nontrivial $`k`$th roots of unity form one Frobenius orbit. Since $x$ lies in the prime field, vanishing at any one nontrivial rotation implies vanishing at all of them. Together with $P(x)=0$, this would give $k$ roots of the polynomial $\sum_{j=0}^{k-1} x^j P_j(y)Z^j$ in $Z$, contrary to a nonzero class. Hence $r=k-1$ and the same estimate applies with no upper bound on $t$.

The argument does not supply a relation meeting (3) for every multiplier. At an injective input the problem is now to produce integer relations of controlled weight whose cyclic shifts span enough dimensions. Counting only signed relations without information on that span does not provide such a bound.
