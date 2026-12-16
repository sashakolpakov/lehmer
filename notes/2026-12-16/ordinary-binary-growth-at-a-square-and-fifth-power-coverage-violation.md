# Ordinary binary growth at a square and fifth-power coverage violation

Let $p$ be prime, $n=\lceil\log_2p\rceil$, $L=n^4$, and let $x\in\mathbb F_p^\times$ have order at least $n$. Write $S_n(y)$ for the subset sums of $1,y,\ldots,y^{n-1}$, including zero. Suppose the $L$-fold sumsets at $x^2$ and $x^5$ each miss a residue, and the $L$-fold sumset at $x^{10}$ equals $\mathbb F_p$. Then, uniformly as $p\to\infty$,

~~~math
 \log |S_n(x)|\ \ge \left(\frac{2\log 2}{9}-o(1)\right)
               \frac{n\log\log n}{\log n}.                              \tag{1}
~~~

There is a positive exponential rate on two of the three possible field indices. The two missing sumsets give compatible units $\beta,\gamma$ lifting $x^2,x^5$, with $\delta=\beta^5=\gamma^2$. Put $e=[\mathbb Q(\beta):\mathbb Q(\delta)]\in\{1,2,4\}$. If $e=2$ or $4$, then

~~~math
 \frac{\log |S_n(x)|}{n}\ \ge \frac{1-2^{-(8e-9)/31}}{2}-o(1).                                      \tag{2}
~~~

In particular, in any sequence of violations with subexponential ordinary support, the extension at the square has index one eventually. The common field then has degree $D$ in the interval

~~~math
 \left(\frac{2\log2}{9}-o(1)\right)\frac{n}{\log n}
 \ \le D\le \left(\frac{\log2}{4}+o(1)\right)\frac{n}{\log n}.                          \tag{3}
~~~

All counts in (1) and (2) concern the original multiplier $x$ and digit set $\{0,1\}$.

## Using the power-basis zonotope at the covered multiplier

For an algebraic integer $z$ of degree $D\le n$, let $h=\log M(z)$ and let $F$ be its minimal polynomial. Let $K_{n,L}(z)$ be the number of sums $\sum_{j<n}a_j z^j$ with integer digits between zero and $L$. One has

~~~math
 \log K_{n,L}(z)\le D\log(L+1)+\tfrac12\log\binom nD
        +\tfrac D2\log n+(n-1)h-\tfrac12\log|\operatorname{disc}F|.       \tag{4}
~~~

Indeed, write $C$ for the $D$-by-$n$ integral matrix of the powers in the basis $1,z,\ldots,z^{D-1}$ and let $Z=C[0,1]^n$. All the sums are lattice points in $LZ$. The first $D$ columns are the identity, so the unit cube lies in $Z$. The unit cubes based at distinct lattice points have disjoint interiors and lie in $(L+1)Z$. Their number is at most $(L+1)^D\operatorname{vol}(Z)$. The volume of a zonotope is the sum of the absolute values of its maximal column minors. Indeed, adding a segment of length $s$ increases a convex body's volume by $s$ times its orthogonal projection volume in the perpendicular hyperplane. Induction on the number of generators and the dimension gives the minor formula, including for lower-dimensional intermediate sums. By Cauchy–Schwarz and Cauchy–Binet the volume is at most $\binom nD^{1/2}\det(CC^{\mathsf T})^{1/2}$.

Evaluation on the conjugates gives the matrix $VC$, where $V$ is the square Vandermonde matrix of the first $D$ powers. Its absolute determinant is $|\operatorname{disc}F|^{1/2}$. At a conjugate $z_i$ the row of $VC$ has Euclidean length at most $\sqrt n\max(1,|z_i|^{n-1})$. The Gram determinant of these rows is $|\operatorname{disc}F|\det(CC^{\mathsf T})$, and Hadamard gives (4).

## Transferring every ordinary word at the original multiplier

Put $Q=\log p$ and $t=\log L-\tfrac12\log\log(2n)-\log 10-2\log2$. Write $E=\mathbb Q(\delta)$, $D=[E:\mathbb Q]$ and $K=\mathbb Q(\beta)$. The common-power construction gives $\theta\in E$ and $\eta\in K$ such that $\theta^{10}=\delta$, $\eta^2=\beta$, $\eta^5=\gamma$, and the minimal polynomial of $\eta$ marks $x$ modulo $p$. Write $H=\log M(\theta)$ and $d=eD$. The construction gives $\deg\eta=d$, $\log M(\eta)=eH$, $\log M(\delta)=10H$ and

~~~math
                  2enH+t eD<Q,\qquad 5nH+tD<Q .                        \tag{5}
~~~

These inequalities use the digit-cube covering cutoff $t+2\log2$. It is available at $L=n^4$ for all sufficiently large primes. The source estimates arise from $(n-2k)\log M+(t+2\log2)k<Q$ for a complementary rank $k$ at least the source degree, with $\log M<\log2$. [Compatible lift of the original multiplier](the-square-and-fifth-power-coverage-test-at-bounded-and-divisible-orders.md#lifting-the-original-multiplier) · [Digit-cube covering cutoff](two-missing-power-sumsets-and-coverage-at-their-common-power.md#a-nearly-linear-digit-cap-for-each-fixed-pair)

If a difference $B$ of two width-$n$ binary words is nonzero at $\eta$, the absolute norm of $B(\eta)$ is a positive integer with logarithm at most $(n-1)eH+d\log n$. By (5) and $t>\log n$ this is less than $Q$. Thus $B(x)\ne0$. Conversely, divisibility by the minimal polynomial of $\eta$ shows that $B(\eta)=0$ implies $B(x)=0$. This proves $|S_n(x)|=|S_n(\eta)|$ with no exceptional primes once the indicated cutoff is valid. In particular

~~~math
 \frac{\log|S_n(x)|}{n}\ge\frac{1-e^{-2eH}}2,\qquad
 |S_n(x)|\ge (1+\lfloor n/d\rfloor)^d.                                  \tag{6}
~~~

The first inequality is the finite native binary largest-atom estimate. For the second, each disjoint block of $d$ consecutive powers is a rational basis. A vector list has at least as many distinct subset sums as independent sublists. Upon adjoining a nonzero vector, each occupied fiber modulo its line contributes at least one extra sum. Induction on the projected and original lists proves the claim. In $b=\lfloor n/d\rfloor$ bases an independent ordered $j$-tuple has at least $b(d-j)$ extensions, giving at least $\binom dj b^j$ independent sublists of length $j$. Sum over $j$. [Finite native atom estimate](../../research/lehmer-mahler-measure/the-sharp-lehmer-bound-and-signed-polynomial-gcds.md#a-bound-on-the-largest-binary-word-fiber) · [Independent sublists of consecutive bases](../2026-12-15/an-explicit-all-prime-bound-for-ordinary-binary-words.md#many-distinct-sums-from-consecutive-bases)

## Comparing the covered and missing sumsets

Since $\delta$ reduces to $x^{10}$, coverage gives $p\le K_{n,L}(\delta)$. By (5), $D=O(n/\log n)$. Thus $\log\binom nD\le D\log(en/D)=O(n\log\log n/\log n)=o(n)$ uniformly. Using (4), $L=n^4$, and the nonzero integral discriminant now gives

~~~math
              Q\le 10nH+\tfrac92 D\log n+o(n).                         \tag{7}
~~~

At $e\ge2$, replace $D$ on the right of (7) by its upper bound $(Q/e-2nH)/t$ from the square hole. Since $t/\log n\to4$ and $Q/n\to\log2$, this yields

~~~math
 \left(1-\frac{9}{8e}\right)\log2\le\frac{31}{4}H+o(1).
~~~

Substituting into (6) proves (2).

To prove (1), any sequence along which the left side of (1), divided by $n\log\log n/\log n$, is bounded has $\log|S_n(x)|=o(n)$. By (2) it has $e=1$ eventually, and (6) then implies $H=o(1)$. Equations (7) and (5) now give the lower and upper bounds of (3). In particular $\log(n/D)=\log\log n+O(1)$. Using $1+\lfloor n/D\rfloor\ge n/D$ in (6) proves (1). Whether a uniform positive exponential rate also holds at index one remains open.
