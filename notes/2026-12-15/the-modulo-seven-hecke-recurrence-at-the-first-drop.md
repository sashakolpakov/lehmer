# How often the Eisenstein recurrence fails modulo seven

Let $`G_m`$ be the minimum of $`2^{\deg P}\|P^{[m]}\|_1`$ over minimal polynomials of nontorsion algebraic units. The roots of $`P^{[m]}`$ are the $`m`$-th powers of those of $`P`$, counted with multiplicity. Set

~~~math
c_d=(G_{64d^6}/1024)\bmod 2,\qquad
L(q)=\frac54+\sum_{d\ge1}c_d\frac{d q^d}{1-q^d}.
~~~

The arithmetic input is the established alternative for these score bits. If the degree-ten benchmark never loses the minimum at the dyadic widths under consideration, then $`c_d=\mathbf1_{31\nmid d}`$. If it loses, the support is finite. In both cases $`c_1=1`$ and $`c_{2d}\le c_d`$. Write $`u`$ for the first $`j\ge1`$ with $`c_{2^j}=0`$, with $`u=\infty`$ if there is none. [Score comparison and transition](how-a-first-drop-changes-a-positive-fraction-of-the-modular-coefficients.md#from-one-missing-coefficient-to-a-finite-transition-interval)

On the positive Fourier coefficients use the weight-two Hecke operator $`(T_2 a)_j=a_{2j}+2a_{j/2}`$, taking the second term as zero at odd $`j`$. Write $`b_k=[q]T_2^kL`$, $`J(t)=\sum_{k\ge0}b_k t^k`$, and let

~~~math
E(X)=\#\{1\le k\le X:b_k\not\equiv3b_{k-1}\pmod7\},\qquad
\theta=\frac{\log 4}{\log 7}.
~~~

At the benchmark $`J(t)=1/(1-3t)`$ and $`E(X)=0`$. After any first drop,

~~~math
E(X)\asymp_u X^\theta\qquad(X\longrightarrow\infty).
~~~

Thus the modular recurrence holds on a set of natural density one in both cases. Proving $`E(X)=o(X^\theta)`$ for the actual score minima would exclude a first drop. There is also a test using only $`k=49^j`$. Infinitely many residues $`b_{49^j}\equiv3\pmod7`$ would already exclude a drop. No estimate on the location of a hypothetical first drop is used in either implication.

## The moment generating function

Work first over the integers, and let $`W=t(1+2W^2)`$ be the formal solution with constant term zero. On dyadic coefficients $`f_j=a_{2^j}`$, the operator acts by $`f_{j+1}+2f_{j-1}`$ with $`f_{-1}=0`$. Its resolvent row from site zero has entry $`(1+2W^2)W^j`$ at site $`j\ge0`$. Indeed its entries $`R_j`$ obey $`R_0=1+2tR_1`$ and $`R_j=tR_{j-1}+2tR_{j+1}`$ for $`j\ge1`$, as follows by appending the last step. The proposed entries satisfy both equations and have order at least $`j`$, which determines all coefficients successively.

The dyadic inputs are $`a_{2^j}=\sum_{0\le i\le j,\ i<u}2^i`$. Summing the row and using $`t=W/(1+2W^2)`$ gives the exact identity

~~~math
(1-3t)J(t)=
\begin{cases}
1,&u=\infty,\\
1-(2W)^u,&1\le u<\infty .
\end{cases}
~~~

In characteristic seven the algebraic extension here is quadratic. Indeed $`W=(1-\sqrt{1-8t^2})/(4t)`$, and $`1-8t^2`$ has simple roots at $`1,-1`$ over $`\mathbb F_7`$. The conjugation over $`\mathbb F_7(t)`$ sends $`W`$ to $`1/(2W)`$. For any positive finite $`u`$, the functions $`(2W)^u`$ and $`W^{-u}`$ differ, since $`W`$ is nonconstant. Consequently $`J\bmod7`$ is rational exactly at the benchmark. In particular a representation of the entire reduced sequence as $`b_k=v^{\mathsf T}A^k w`$ for one fixed finite matrix and vectors over $`\mathbb F_7`$ would prove the sharp benchmark, by the rational matrix resolvent formula. This criterion does not furnish such a representation.

## Counting every failure up to a growing cutoff

Put $`s=t^2`$ and $`H(s)=(1-8s)^{-1/2}\in\mathbb F_7[[s]]`$, with constant coefficient one. When $`u<\infty`$, expanding the numerator of $`(2tW)^u=2^{-u}(1-\sqrt{1-8s})^u`$ gives polynomials $`A,Q\in\mathbb F_7[s]`$ such that

~~~math
t^u(2W)^u=A(s)+Q(s)H(s).
~~~

The polynomial $`Q`$ is nonzero by the conjugation just proved. For each $`e\ge1`$, Frobenius gives

~~~math
H(s)=(1-8s)^{(7^e-1)/2}H(s^{7^e}).
~~~

At $`e=1`$ the polynomial factor has four nonzero coefficients in degrees zero through three. Its positions occupy separate residue classes modulo seven. Iteration shows that exactly $`4^j`$ of the first $`7^j`$ coefficients of $`H`$ are nonzero.

Now fix $`e`$ large enough that $`B(s)=Q(s)(1-8s)^{(7^e-1)/2}`$ has degree less than $`7^e`$. This is possible since $`\deg Q`$ is fixed and $`B\ne0`$. Each coefficient of $`BH(s^{7^e})`$ comes from exactly one residue position in $`B`$. For $`j\ge e`$, the number of nonzero coefficients of $`QH`$ in degrees below $`7^j`$ is therefore exactly

~~~math
|\operatorname{supp}B|\,4^{j-e}.
~~~

The polynomial $`A`$ can change only finitely many positions. Monotonicity between consecutive powers of seven, followed by the degree change $`k=2m-u`$, proves the claimed two-sided count for the failures. The constants and the scale where the estimate starts can depend on $`u`$.

## Sampling the Hecke moments at Frobenius powers

Let $`V_0=1, V_1=X, V_{m+1}=XV_m-2V_{m-1}`$. The origin row for $`V_m(T_2)`$ evaluates $`a_{2^m}`$, by induction from the dyadic action above. Substitution of $`X=Y+2/Y`$ gives, for $`m\ge2`$,

~~~math
V_m(X)-2V_{m-2}(X)=Y^m+(2/Y)^m.
~~~

If $`m=7^l`$ with $`l\ge1`$, this equals $`X^m`$ in characteristic seven. The substitution is injective on polynomials by their highest Laurent powers. Hence $`b_m\equiv a_{2^m}-2a_{2^{m-2}}\pmod7`$. [Dickson polynomial identities](https://dept.math.lsa.umich.edu/~zieve/papers/manjul.pdf)

For finite $`u`$ and $`m\ge u+1`$, both dyadic coefficients equal $`2^u-1`$, giving $`b_m\equiv1-2^u\in\{0,4,6\}\pmod7`$. At the benchmark $`b_m=3^m\equiv3\pmod7`$. Thus even the subsequence $`m=7^l`$ separates the alternatives, and $`m=49^j`$ suffices. The latter choice also has a direct level-31 interpretation. The characteristic polynomial of $`T_2`$ on the weight-two trivial-character space is $`(X-3)(X^2-X-1)`$. Modulo seven it has distinct roots in $`\mathbb F_{49}`$, so $`T_2^{49}=T_2`$ on the reduction of its integral Fourier lattice. For the actual series $`b_1=1+2c_2\in\{1,3\}`$, disjoint from all three possible late residues following a drop. Agreement with a single form in this space at $`b_1`$ and infinitely many $`b_{49^j}`$ would suffice. The Frobenius identity is proved on the modular space. Its validity on the actual minimizing scores is the outstanding arithmetic step. [Level-31 Hecke data](a-positive-hecke-projector-for-the-first-drop-generating-function.md#the-projector-and-its-sign-on-the-actual-coefficients)

The same sample also locates the cutoff relative to its index. For $m=7^l$, if $u>m$ both coefficients in the difference have their benchmark values, so $b_m\equiv3$. If $u=m$, they are $2^m-1$ and $2^{m-1}-1$, so $b_m\equiv1$. If $u<m$ the residue lies in $\{0,4,6\}$. These three sets of readings are disjoint modulo seven.

## Varying the prime and the periodic-orbit zeta function

Let $`\ell`$ range over the odd primes. The same substitution $`X=Y+2/Y`$ now gives $`X^\ell=V_\ell(X)-2V_{\ell-2}(X)`$ modulo $`\ell`$. Hence at the benchmark $`b_\ell\equiv3\pmod\ell`$ for every $`\ell`$. After a drop, every prime $`\ell\ge u+1`$ satisfies

~~~math
     b_\ell\equiv a_{2^\ell}-2a_{2^{\ell-2}}
              \equiv 1-2^u \pmod\ell.
~~~

In particular $`b_\ell\equiv3\pmod\ell`$ at infinitely many primes would exclude a drop. After a drop all passing primes either satisfy $`\ell\le u`$ or divide $`2^u+2`$. More precisely, the representative of $`b_\ell\bmod\ell`$ in $`(-\ell/2,\ell/2)`$ eventually equals the same integer at every prime. This integer is $`3`$ at the benchmark and $`1-2^u`$ after a drop, recovering the precise dyadic cutoff $`u`$ in the latter case.

Consider the formal periodic-orbit zeta function

~~~math
        Z(t)=\exp\left(\sum_{m\ge1}\frac{b_m}{m}t^m\right).
~~~

The benchmark gives $`Z_0(t)=1/(1-3t)`$. If $`u`$ is finite, there is an exact characteristic-zero expression. With $`t=W/(1+2W^2)`$ as above, it is

~~~math
    Z(t)=(1+2W^2)(1-W)^{2^u-1}\exp(P_u(W)),\qquad
    P_u(W)=\sum_{j=1}^{u-1}\frac{2^u+2^j}{j}W^j+\frac{2^u}{u}W^u.
~~~

Indeed $`t Z'/Z=J-1`$. Subtract the benchmark logarithmic derivative and change variables to $`W`$ to obtain

~~~math
  d\log(Z/Z_0)
   =-2^u W^{u-1}\frac{1-2W^2}{(1-W)(1-2W)}\,dW
   =-2^u W^{u-1}\left(-1+\frac1{1-W}+\frac1{1-2W}\right)dW.
~~~

For $`a=1,2`$, divide $`W^{u-1}`$ by $`1-aW`$, or expand $`W^{u-1}/(1-aW)=a^{1-u}((1-aW)^{-1}-\sum_{j=0}^{u-2}(aW)^j)`$. Integration at zero gives $`(1-W)^{2^u}(1-2W)\exp(P_u(W))`$ for $`Z/Z_0`$. Substituting $`Z_0=(1+2W^2)/((1-W)(1-2W))`$ proves the formula, including $`u=1`$ with the empty sum. For every finite $`u`$, $`P_u`$ has degree $`u`$ and positive leading coefficient. At $`W=\infty`$ this expression has an essential singularity on the second sheet over $`t=0`$. Equivalently its magnitude on the positive real ray eventually grows faster than every power of $`W`$. An algebraic function of $`W`$ has at most polynomial growth there by a root bound for its defining polynomial. Thus $`Z`$ is transcendental over $`\mathbb Q(t)`$ after every drop.

There is also an arithmetic obstruction visible at individual coefficients. Write $`Z=\sum z_jt^j`$. At prime degree $`\ell`$, the exponential expansion has only two summands whose denominators can be divisible by $`\ell`$, namely $`b_\ell/\ell`$ and $`b_1^\ell/\ell!`$. Every other part and every multiplicity in a partition of $`\ell`$ is smaller than $`\ell`$. Wilson's and Fermat's congruences therefore give

~~~math
                   \ell z_\ell\equiv b_\ell-b_1\pmod\ell.
~~~

Here the rational number on the left has denominator coprime to $`\ell`$. Since $`b_1\in\{1,3\}`$ and $`1-2^u<0`$, after a drop the reduced denominator of $`z_\ell`$ contains $`\ell`$ exactly once for every sufficiently large prime $`\ell`$. In particular $`Z`$ cannot then be the diagonal of a fixed rational function over $`\mathbb Q`$ regular at the origin. All coefficients of such a multivariate Taylor series belong to $`\mathbb Z[1/N]`$ for one fixed $`N`$, by expanding the inverse of its denominator.

A dynamical realization of the actual $`b_m`$ as finite fixed-point counts of the $`m`$th iterates of one map would give $`b_\ell\equiv b_1\pmod\ell`$ at every prime. Indeed on the fixed points of the $`\ell`$th iterate, points outside the fixed set of the map form cycles of length $`\ell`$. The varying-prime test shows that this realization would force the benchmark. The series $`Z`$ is defined formally from the moments above. A periodic-orbit realization of the minimizing scores remains open.
