# A finite degree model for polynomials with a prescribed number of terms

Fix a term bound $K\ge2$, a modulus $q\ge1$ and a rational accuracy $\delta>0$. Write $m(P)=\log M(P)$ for logarithmic Mahler measure. There is an explicit degree $D=D(K,q,\delta)$ such that every integer polynomial $P$ with $P(0)\ne0$ and at most $K$ terms has a polynomial $Q$ of degree at most $D$ with the following properties.

* The ordered list of nonzero coefficients is identical. Each new exponent is congruent to the corresponding old exponent modulo $q$. In particular $Q=P$ in $\mathbb Z[X]/(X^q-1)$.
* One has $|m(P)-m(Q)|<\delta$ and $m(P)=0$ if and only if $m(Q)=0$.
* If $P$ is reciprocal or antireciprocal, $Q$ has the same symmetry. Taking $q$ even also preserves the parity of the degree.

Thus at fixed term count one can remove **all** larger degrees at a prescribed accuracy, including when several prescribed cyclotomic evaluations must be kept exactly. This applies to the values of the measure. The degree bound depends on the number of terms.

## From the first moments to a degree bound

For $P=\sum_{i=0}^s c_iX^{v_i}$ with $0=v_0<v_1<\cdots<v_s$, put $k=s+1$, $L=\sum_i|c_i|$ and $Z=|P(e^{it})|^2/L^2$ on the circle with normalized measure. Constants can be copied verbatim, so assume $k\ge2$. The one-variable small-value estimate gives $\Pr(Z\le u)\le12k u^\beta$ for $0<u\le1$, where $\beta=1/(2(k-1))$. There is a common estimate from the first $N$ moments,

~~~math
 0\le J_N(P)-m(P)\le E_K(N),\qquad
 E_K(N)=24K(K-1)(N+1)^{-1/(K-1)}.
~~~

Indeed with $B=N+1$ and $T_B$ the Chebyshev polynomial, put $U(u)=(1-T_B(1-2u))/(2B^2u)$. Its value at zero is one and the sine formula gives $0\le U(u)\le\min(1,1/(B^2u))$. Then $`J_N=\log L-\tfrac12\mathbb E\int_Z^1(1-U(u))\,du/u`$ depends on moments through $N$, since the integrand is a polynomial of degree at most $N-1$. Its excess over $m(P)$ is at most $`6k\int_0^1 U(u)u^{\beta-1}\,du\le 6k B^{-2\beta}/[\beta(1-\beta)]\le E_K(N)`$. In particular two polynomials with the same ordered coefficients and the same first $N$ moments differ in log measure by at most $E_K(N)$. [Brunault, Guilloux, Mehrabdollahei and Pengo, Theorem 4.6](https://arxiv.org/pdf/2203.12259#page=9) · [Moment estimate and reciprocal degree search](a-finite-degree-search-from-the-moments-of-a-reciprocal-polynomial.md)

An explicit fixed-term separation between zero and positive log measure is

~~~math
 g_K=\log\!\left(1+\exp[-3^{(K-2)/4}K^2\log K]\right).
~~~

Dobrowolski's Theorem 1 implies $m(P)\ge g_K$ whenever $m(P)>0$ and $2\le k\le K$. Here the constant in the exponent has been increased to one. Choose $\eta=\min(\delta,g_K)$, an integer $N\ge2$ with $E_K(N)<\eta$, and set

~~~math
                    D=q(K-1)(2N)^{K-2}.
~~~

The one-sided moment errors now ensure that agreement of those moments preserves whether the measure is positive. For integer polynomials with nonzero constant term, measure one means a product of cyclotomic polynomials up to sign. [Dobrowolski, Theorem 1](https://www.impan.pl/shop/publication/transaction/download/product/83526#page=2)

To match the moments, assign to the exponent vector $v=(v_1,\ldots,v_s)$ the signs of $h\cdot v$ for all $h\in\mathbb Z^s$ with $`\|h\|_1\le2N`$. Any other vector in the same sign pattern gives the same moments. Indeed the integral of $|P|^{2j}$ keeps exactly those terms in $`P^j\overline P^{\,j}`$ whose exponent difference $h\cdot v$ is zero, and $`\|h\|_1\le2j`$.

Close the sign chamber by retaining its equalities and replacing its strict inequalities by weak ones. This rational polyhedral cone is pointed since the coordinate and ordering tests occur among its normals. Its extreme rays have primitive integral generators $u$ with $`\|u\|_\infty\le(2N)^{s-1}`$. For $s>1$, take $s-1$ independent constraint normals tight along the ray, including equalities. Their signed maximal minors span the ray, and Hadamard's inequality gives the bound. For $s=1$ the ray generator is one.

By conic Carathéodory, express $v=\sum_{j=1}^{t} a_j u_j$ using $t\le s$ such ray generators and $a_j>0$. Replace each $a_j$ by $a'_j=a_j-q(\lceil a_j/q\rceil-1)\in(0,q]$. Then $w=\sum_j a'_j u_j$ is an integer vector congruent to $v$ modulo $q$, because their difference lies in $q\mathbb Z^s$. Equalities persist. An inequality strict at $v$ is strict on at least one selected ray, which still has positive coefficient. Hence $0<w_1<\cdots<w_s\le qs(2N)^{s-1}\le D$. Set $w_0=0$ and $Q=\sum c_iX^{w_i}$. Reciprocity uses the equalities $v_i+v_{s-i}=v_s$, whose normals have norm at most three. This proves all the assertions.

## A finite minimum and its error

Fix a class by prescribing any combination of term count up to $K$, coefficient pattern, the stated symmetry and exponent residues modulo $q$. Put $`h=\inf(\{\log 2\}\cup\{m(P)>0:P\text{ in the class}\})`$. Form $b$ by taking the minimum over the same set restricted to degrees at most $D$ and coefficient magnitudes at most $2^{K-1}$, again including $\log 2$. Then

~~~math
                         b-E_K(N)\le h\le b .
~~~

Every polynomial with $0<m(P)<\log2$ has height at most $2^{K-1}$ by the coefficient bound $\max_i|c_i|\le2^{k-2}M(P)$ for $k\ge2$. Its bounded representative has the same height and positive log measure. This proves the lower inequality, and inclusion of the finite list proves the upper one. A one-term input with nonzero constant term is an integer constant and adds no measure strictly between one and two. The finite minimum can be enclosed by real algebraic root isolation followed by certified logarithms. For a threshold $1<T<2$, $b-E_K(N)\ge\log T$ certifies $M(P)\ge T$ at every positive-log-measure member of the class. If $b<\log T$, the finite list contains a counterexample to that bound. Thresholds between these certificates require a smaller error or a separate equality argument. [Dobrowolski and Smyth, Corollary 2](https://arxiv.org/pdf/1606.04376#page=2)

The same interval encloses the capped infimum on **every degree tail** of this class. For a nonconstant member $Q$, the polynomials $Q(X^{1+jq})$ remain in the class for every $j\ge0$ and have arbitrarily large degree. The circle power map preserves Haar measure, so each has exactly the measure of $Q$.

Irreducibility needs a separate test. For example $F=X^3-2X^2+X-1$ is irreducible by the rational-root test, while $F(X^2)=(X^3-X-1)(X^3-X+1)$. They have identical coefficient lists and circle moments in every order. Their common measure is the square of the real root of $X^3-X-1$, strictly between one and two. The finite minimum above consequently gives a valid lower bound for irreducible members of the class. A reducible polynomial in the finite list can witness failure only for the larger class. For the reciprocal squarefree determinant problem, $\Delta_{d^2}(P)/\Delta_{d^2-1}(P)\ge M(P)^2$ transfers the proved lower bound directly to the original polynomial. [Gram determinant inequality](../2026-12-14/one-determinant-ratio-and-one-multiplier-per-degree-cutoff.md)
