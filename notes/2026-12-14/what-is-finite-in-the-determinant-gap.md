# What is finite in the determinant gap?

For each even degree $d\ge8$, take the monic reciprocal irreducible integer polynomials with coefficients of magnitude at most $2^{d+1}$ and no root-of-unity quotient of distinct roots. For such a polynomial $P$, let $\Delta_k$ be the Gram determinant of $P,TP,\ldots,T^{k-1}P$ in the coefficient inner product, and set $\Delta_0=1$ and $R_k=\Delta_k/\Delta_{k-1}$.

**The reduction gives one finite comparison per polynomial and a finite list per degree. The degree ranges over all sufficiently large even integers.** The outstanding assertion is $\exists\epsilon>0\ \exists d_0\ \forall d\ge d_0\ \forall P:\ R_{d^2}(P)\ge1+\epsilon$. A proposed rational margin and degree threshold can be refuted by one exact failing input. Proving that some margin works requires control of the unbounded degree. A uniform argument over finitely many families would do this if every family had a proved positive margin. [Standalone inequality](one-determinant-ratio.md) · [Proof of equivalence](one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md#why-the-last-determinant-ratio-suffices)

At degree $d$, reciprocity leaves $d/2$ free integer coefficients, so at most $(2^{d+2}+1)^{d/2}$ candidates precede the irreducibility and root tests. For two distinct roots $\alpha,\beta$, a torsion quotient of order $q$ has $\varphi(q)\le[\mathbb Q(\alpha,\beta):\mathbb Q]\le d^2$. Since $q\le2\varphi(q)^2$, testing squarefreeness of the power-root polynomial for $2\le q\le2d^4$ suffices. All these tests and the determinant calculation use exact integer arithmetic.

One can isolate the entire infinite quantifier in a single integer sequence. For each even $d\ge8$ put

~~~math
 C_d=\max_P
 \left\lceil\frac{\Delta_{d^2-1}(P)}
                   {\Delta_{d^2}(P)-\Delta_{d^2-1}(P)}\right\rceil
~~~

and take the value zero for an empty list. The denominator is positive by the strict inequality below. The remaining theorem is exactly $\sup_d C_d<\infty$. Indeed $C_d\le m$ precisely when the margin $1/m$ works throughout degree $d$. Finitely many initial degrees can be absorbed by increasing $m$. Voutier's bound and $R_{d^2}\ge M(P)^2\ge1+2\ln M(P)$ already give $C_d\le\lceil 2(\ln d/\ln\ln d)^3\rceil$. This bound still grows with $d$. A recurrence or an induction controlling $C_d$ across degrees would address the unbounded parameter directly. [Voutier, *An effective lower bound for the height of algebraic numbers*](https://arxiv.org/abs/1211.3110)

There are two limits to distinguish. At cutoff $D$, write $h_D$ for the minimum log Mahler measure on its list, and $u_D$ for one half the logarithm of the smallest $R_{D^2}$ on that list. The proved bound $0\le u_D-h_D=O(\ln D/D)$ controls the approximation to the **current** minimum. Future degrees can decrease $h_D$. In fact a finite cutoff can overstate even the margin supported by one of its present polynomials. Every finite $R_k(P)$ is strictly larger than $M(P)^2$: the minimizing monic multiple of $P$ has coefficient norm at least its Mahler measure, with equality only for constant modulus on the unit circle. A polynomial of constant modulus there is a monomial, whereas $P$ has nonzero roots. Choose a rational number strictly between $e^{2h_D}$ and the observed minimum of $R_{D^2}$. The whole list passes it at this cutoff. At a later common cutoff the same polynomial minimizing $h_D$ fails it, because $R_k(P)\to M(P)^2$. This observation concerns the common-cutoff test and leaves the one-index-per-polynomial equivalence intact.

## An exact generating function at fixed degree

Write $P(Z)=\prod_{i=1}^d(Z-\alpha_i)$ and use the $2d$ variables $b=(\alpha_1,\ldots,\alpha_d,\alpha_1,\ldots,\alpha_d)$. Reciprocity gives the Toeplitz symbol $P(Z)P(Z^{-1})=Z^{-d}P(Z)^2$. Its coefficients are signed elementary symmetric functions of $b$. The dual Jacobi–Trudi identity then gives

~~~math
              \Delta_k=s_{(k^d)}(b).
~~~

Indeed the determinant entries, up to row and column signs, are $e_{d-i+j}(b)$. The overall sign is $(-1)^{kd}=1$. Expand the alternant formula for this rectangular Schur polynomial in its $d$ rows of highest exponents. For distinct indeterminates this is a sum of fixed coefficients times $(\prod_{i\in I} b_i)^k$, over $d$-element subsets $I$ of the $2d$ positions. Consequently the forward shift $E$ in $k$ satisfies

~~~math
 \left(\prod_{\substack{I\subseteq\{1,\ldots,2d\}\\ |I|=d}}
        \left(E-\prod_{i\in I} b_i\right)\right)\Delta_k=0
       \qquad(k\ge0).
~~~

The recurrence is a polynomial identity in the variables and survives their specialization to the repeated roots above. Its coefficients become rational algebraic integers, hence integers. Thus $G_P(z)=\sum_{k\ge0}\Delta_k z^k$ is a rational generating function, computable from the recurrence and its finite initial values. The displayed recurrence has order $\binom{2d}{d}$ before cancellation. [Alexandersson, *Schur Polynomials, Banded Toeplitz Matrices and Widom's Formula*](https://arxiv.org/abs/1208.5607)

There is a shorter exact computation at $k=d^2$. Let $C$ be the $2d$ by $2d$ integer matrix of multiplication by $T$ in the power basis modulo $P^2$. With zero-based indices $`I=\{d,\ldots,2d-1\}`$ one has

~~~math
                 \Delta_k=\det (C^k)_{I,I}.
~~~

Indeed, form the coefficient columns of $P^2,TP^2,\ldots,T^{k-1}P^2$ in $k+2d$ rows. The middle $k$ rows, starting at row $d$, form $A_k(P)$. The orthogonal complementary columns have rows equal to the coefficient lists of $T^i\bmod P^2$. Their first $2d$ rows are the identity, and the bottom $k$ rows of the shift matrix are unit triangular. Hence corresponding complementary minors have the same absolute value, with sign given by the parity of the sum of the selected row indices relative to the bottom $k$ rows. Moving those rows by $d$ gives sign $(-1)^{kd}=1$. In the complementary minor the first $d$ rows are standard basis rows. Expansion along them leaves the transpose of the claimed block. This identity also gives $G_P(z)=[(1-z\bigwedge^d C)^{-1}]_{I,I}$ using the exterior-power basis indexed by $d$-element subsets.

The **first positive pole** of the reduced $G_P$ is exactly $1/M(P)^2$. The determinant bounds give $R_k\downarrow M(P)^2$ for fixed $P$, so the radius of convergence is $1/M(P)^2$. Also $\Delta_k\ge M(P)^{2k}$. Thus the series diverges on approach to that radius along the positive real axis, and rationality makes this point a pole.

This gives a uniform positive certificate on a specified class. Suppose the irreducible factor of the reduced denominator containing this pole has degree at most a fixed $B$. Then every polynomial in the class satisfies

~~~math
                     R_k(P)\ \ge\ 1+3^{1-B}\qquad(k\ge1).
~~~

In fact $\lambda=M(P)^2>1$ is an algebraic integer by the monic recurrence. All its conjugates also occur as reciprocals of poles, so their absolute values are at most $\lambda$. If $\lambda\le2$, the nonzero algebraic norm of $\lambda-1$ gives $1\le(\lambda-1)3^{B-1}$. The case $\lambda>2$ also gives the assertion. For example, for the reciprocal polynomial $P=T^2-3T+1$, exact initial values and the recurrence give $G_P(z)=(1+z)/((1-z)^3(1-7z+z^2))$.

Even a nontorsion reciprocal of a **different** pole of bounded degree $B$ gives a genuine finite test for its class. If $\lambda\le2$, this algebraic integer and all its conjugates have modulus at most two. Enumerate the monic polynomials in degrees $1\le b\le B$ with coefficient of $T^{b-i}$ bounded by $2^i\binom bi$, retaining the irreducible unit polynomials with nontorsion roots and house at most two. Their houses (maximum conjugate moduli) are all strictly above one by Kronecker's theorem. Whenever such a pole occurs the finite list is nonempty and its minimum is a computable lower bound for $\lambda$. The next argument checks whether a single $B$ could cover every admissible input this way.

There is a second certificate that allows unbounded pole degree. Suppose a nontorsion reciprocal pole $\beta$ has a fraction $f>0$ of real conjugates. All products of $d$ letters from the doubled alphabet, and their inverses, have absolute value at most $\lambda$. Indeed the inverse alphabet is the same multiset, and the product of the $d$ largest moduli is $M(P)^2$ by reciprocity. Thus every conjugate of $\beta$ lies in the annulus from $1/\lambda$ to $\lambda$. The unit $\beta$ makes $\beta-\beta^{-1}$ a nonzero algebraic integer. At the real conjugates its modulus is at most $\lambda-\lambda^{-1}$. At all others it is at most $\lambda+\lambda^{-1}$. Taking the absolute norm and the root of order $\deg\beta$ gives

~~~math
                 1\le(\lambda-\lambda^{-1})^f
                       (\lambda+\lambda^{-1})^{1-f}.
~~~

For any fixed lower bound on $f$ this gives a uniform positive margin at all degrees. In particular, one totally real nontorsion reciprocal pole gives $R_k\ge(1+\sqrt5)/2$ at every index. This test uses one factor of the reduced rational generating function and its real-root count.

## How the recurrence size varies

A common bound on the pole degree cannot cover the full displayed input list. Consider $F_n(T)=T^n(T-2)+1-2T$ for $n\ge3$. It has a real root $\theta_n\in(2,3)$. On the unit circle $|T-2|=|1-2T|$, so Rouché applied with a factor $0<c<1$ on the second term gives exactly one exterior root. Passing to $c=1$ gives at most one strictly exterior root, counted with multiplicity. Reciprocity supplies $\theta_n^{-1}$ and puts all other roots on the circle. The irreducible factor $P_n$ of $\theta_n$ is a unit polynomial, hence must contain its inverse to give a norm of modulus one. It is reciprocal and its other roots have modulus one. Its even degree is denoted $d_n$.

The roots $\theta_n$ are different for different $n$ by subtracting their defining equations. Since $M(P_n)=\theta_n<3$, the coefficient bound $|[T^i]P_n|\le3\binom{d_n}i\le2^{d_n+1}$ gives only finitely many at bounded degree. Thus the degrees are unbounded. No two distinct conjugates have torsion quotient, since a Galois automorphism carrying one to the unique exterior root would carry the other to another root of the same modulus. In particular squaring preserves all $d_n$ distinct conjugates, so $M(P_n)^2=\theta_n^2$ has degree $d_n$. The least possible order of a rational constant-coefficient scalar recurrence for this family is at least $d_n$, as its generating function has a pole of that degree. These examples themselves have $R_k>4$. The argument leaves open a different finite symbolic proof of the uniform inequality or a sharper classification near measure one.

In fact at any Salem polynomial of degree $d=2l$ there are at least $2^l$ distinct poles. Choose one root $\gamma_i$ from each inverse pair. They are multiplicatively independent. In a relation $\prod_i\gamma_i^{u_i}=1$, carry $\gamma_i$ to the unique exterior conjugate by a Galois automorphism. All the other chosen roots then have images on the unit circle, forcing $u_i=0$. For each choice of signs $\epsilon_i$, select both copies of $\gamma_i^{\epsilon_i}$ from the doubled alphabet and neither copy of its inverse. The product $\prod_i\gamma_i^{2\epsilon_i}$ uniquely determines this selection by independence. For distinct variables the coefficient of such a product to the power $k$ in the alternant expansion is

~~~math
                     \frac{\prod_{i\in I} b_i^{d}}
                          {\prod_{i\in I,\,h\notin I}(b_i-b_h)} .
~~~

It remains nonzero and finite when the two copies coalesce, since no equal-root pair straddles $I$. To see that this pole persists, multiply $G_P(z)$ before specialization by the full recurrence denominator $\prod_J(1-z\prod_{i\in J}b_i)$. Its numerator is polynomial in the variables by the finite recurrence and the initial Schur polynomials. At the reciprocal of the selected mode its value is the displayed coefficient times the product of the other denominator factors. Each factor stays nonzero in the limit by uniqueness of the selection. This proves the exponential lower bound on scalar recurrence order, while the integer block formula above remains available for evaluating a single index.

There is also a restriction on **every** denominator factor. For a Salem input of degree $d=2l\ge8$, any product $\prod_i\gamma_i^{v_i}$ with a nonzero integer exponent vector has algebraic degree at least $d$. Indeed complex conjugation fixes the real inverse pair and inverts every other pair. Conjugating this action by Galois elements gives the sign change at all but any one prescribed pair, since the pairs are permuted transitively. Composing two of these actions changes the signs on precisely those two pairs. If $v$ has $h<l$ nonzero coordinates, these changes give all $2^h$ signs on its support, using an unused coordinate when needed. The orbit of the support contains at least $l/h$ different supports since they cover all $l$ positions. Independence proved above gives at least $2^h l/h\ge2l$ distinct conjugates of the product. For full support the even sign changes alone give $2^{l-1}\ge2l$. Every reciprocal pole is a product of this form by the recurrence. Thus every irreducible denominator factor other than the one for a pole at one has degree at least $d$. No fixed bounded-degree search among the pole factors covers this unbounded Salem family.

The same action computes the real fraction in the second certificate. A conjugate product is real exactly when complex conjugation fixes its exponent vector. Its nonzero coordinates must therefore be confined to the single real inverse pair. With more than one occupied pair no conjugate is real. With exactly one occupied pair the fraction is $1/l=2/d$ by transitivity. Hence searching all pole factors of an unbounded-degree Salem family still yields at most this fraction.

There is a separate check on the role of the admissibility hypothesis. For $P=T^d+1$ at $d=2^h$, $h\ge1$, splitting the coefficient shifts by their index modulo $d$ gives tridiagonal Gram blocks. A block of length $\ell$ has determinant $\ell+1$ by the two-term continuant recursion. At $k=d^2$, all $d$ blocks have length $d$, and at $k-1$ one has length $d-1$. Hence $R_{d^2}=(d+1)/d\to1$. These cyclotomic polynomials are excluded by the torsion-quotient test. This calculation shows exactly where a proof using only positivity, integrality and the Toeplitz structure would also admit ratios approaching one.

## Exact check at the degree-ten example

For $P=T^{10}+T^9-T^7-T^6-T^5-T^4-T^3+T+1$, direct Gram determinants and the two $10$ by $10$ minors of the powers of the $20$ by $20$ multiplication matrix both give

~~~math
                 R_{100}=\frac{29968795561458211947615}
                                {20148679502331732000352}.
~~~

The margin $29/20$ passes at index $100$ and fails at index $200$ for this same polynomial. Only index $100$ is used in its own-degree test. Both comparisons and the degree-ten minor can be reproduced in PARI/GP.

~~~gp
gram(P,k)=if(k==0,1,matdet(matrix(k,k,i,j,polcoef(P^2,poldegree(P)+i-j))));
minor(P,k)={my(d=poldegree(P),C=matcompanion(P^2),A=C^k);matdet(matrix(d,d,i,j,A[d+i,d+j]))};
P=x^10+x^9-x^7-x^6-x^5-x^4-x^3+x+1;
for(k=99,100,if(gram(P,k)!=minor(P,k),error("minor mismatch")));
if(20*minor(P,100)<=29*minor(P,99)||20*minor(P,200)>=29*minor(P,199),error("threshold"));
print(minor(P,100)/minor(P,99))
~~~
