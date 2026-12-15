# A discriminant test at every slow prime multiplier

Let $p$ be prime, $n=\lceil\log_2 p\rceil$, and let $Y$ count the distinct sums of subsets of $1,x,\ldots,x^{n-1}$ in $\mathbb F_p$. Write $g=(\log Y)/n$, in nats. Suppose the multiplicative order of $x$ is at least $n$ and $g\to0$ along a sequence of primes tending to infinity. Then at **every** sufficiently late member of the sequence there is an irreducible nontorsion unit polynomial $P$ with $P(x)=0\bmod p$ and a second, canonically determined polynomial $Q$ for which, with $m=\deg Q$,

~~~math
 \log\frac{m}{|\mathrm{disc}(Q)|^{1/m}}
       \ \ge\ (12^{-1/3}-o(1))\,g^{-1/3}\log(1/g).                       \tag{1}
~~~

To form $Q$, partition the complex roots of $P$ by the equivalence relation that their quotient is a root of unity. Take the product within each class and let those products be the roots of $Q$. If every class is a singleton, $Q=P$. The same bound holds for the sliding-arc variance integral of $Q$, which is at least the left side of (1). This applies to the original logarithmic word at every eligible prime in the finite-field formulation. It permits additional modular collisions at that width. [All-prime lift and count of possible witnesses](how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md) · [Variance identity](what-the-variance-of-sliding-arc-counts-forces-in-a-prime-cycle.md#including-the-radial-coordinates-exactly) · [Published finite-field formulation](https://arxiv.org/pdf/1810.13363#page=3)

There is a test on the original $P$ even when some classes have more than one root. Write $e=\deg P/m$. If $\log e=o(g^{-2/3})$, then (1) also holds with $P$ and $\deg P$ in place of $Q$ and $m$. Thus violation on the original polynomial by any fixed fraction of the leading constant forces $\log e\gg g^{-2/3}$ along that subsequence. The unrestricted positive exponent requires excluding witnesses even when (1) holds.

## A finite prime sum for any proposed set of weights

Let $\beta$ be any nontorsion algebraic unit with minimal polynomial $B$, degree $d$, and $H=\log M(B)$. Choose finitely many primes $q$ for which $\beta^q$ has degree $d$, a positive integer $k$ and nonnegative integer weights $w_q$. Put

~~~math
 W=k+\sum w_q,\qquad S=k^2+\sum w_q^2,\qquad A=k+\sum q w_q .
~~~

Then the discriminant of the power order satisfies

~~~math
 F(B):=\log\frac{d}{|\mathrm{disc}(B)|^{1/d}}
 \ \ge\ \frac{2k\sum w_q\log q-2HWA}{S}-\log W .                         \tag{2}
~~~

Indeed, let $B_q$ be the monic polynomial with roots the $`q`$th powers of the roots of $B$. The degree choice makes it the minimal polynomial, and its discriminant is the original discriminant times the square of an integer index. Its coefficients agree with those of $B$ modulo $q$ by Frobenius. Hence $q^d$ divides the resultant of $B$ and $B_q$. The polynomials for distinct exponents have disjoint root sets because their roots have distinct positive absolute logarithmic heights.

Use a confluent Vandermonde determinant with multiplicity $k$ at the roots of $B$ and $w_q$ at the roots of each $B_q$. Its squared absolute value is at least $|\mathrm{disc}(B)|^S\prod_q q^{2dk w_q}$. Its size is $N=dW$. The row of Taylor coefficients of order $j$ at a node $z$ has norm at most $N^{j+1/2}\max(1,|z|)^N$. Hadamard's inequality bounds the same squared determinant by $N^{dS}\exp(2N A H)$. Taking logarithms proves (2). This is the prime-resultant method of Dobrowolski with Matveev's discriminant normalization. The weights in (2) need only the indicated prime powers to retain degree. [Earlier finite inequality for prime layers](../2026-12-11/dyadic-resultants-and-the-discriminant-of-the-original-unit.md#a-discriminant-bound-from-an-interval-of-primes) · [Matveev's discriminant theorem](https://www.mathnet.ru/eng/mzm1729)

## Choosing the weights and their cutoff

Write $u=\log(1/H)$ and $z=tH^{-2/3}u$ where $t=(2/3)^{2/3}$. Suppose all but $o(z/\log z)$ of the primes up to $z$ retain degree. Use those primes in (2). Put $s=z/\log z$, $L=\lceil\log z\rceil$, and take
~~~math
 k=\lceil L\sqrt{2s/3}\rceil,\qquad w_q=\lfloor L(1-q/z)\rfloor .
~~~
By the prime number theorem and partial summation, with $f(v)=1-v$ on $[0,1]$, the normalized sums of $w_q$, $w_q^2$ and $q w_q$ have limits $\int f=1/2$, $\int f^2=1/3$ and $\int vf=1/6$. Their respective normalizations are $Ls,L^2s,Lsz$. Also $\sum w_q\log q\sim Lz/2$. The rounding contributes $O(1/L)$ to each normalized sum, and the omitted primes contribute $o(1)$. In particular $S\sim L^2s$, $W\sim Ls/2$ and $A\sim Lsz/6$. [Prime number theorem](https://dlmf.nist.gov/27.2#E3)

Since $\log z\sim 2u/3$, inequality (2) becomes
~~~math
 \frac{F(B)}{H^{-1/3}u}
      \ \ge\ \frac23\sqrt t-\frac{t^2}{4}-o(1)
      \ =\ 12^{-1/3}-o(1).
~~~
The logarithm of $W$ is negligible at this scale. The coefficient is the discriminant version of the classical $9/4$ in the cubic height bound, since $(3\cdot12^{-1/3})^3=9/4$. [Louboutin's degree bound as recorded by Smyth](https://webhomes.maths.ed.ac.uk/~chris/papers/Smyth240707.pdf)

## Returning to the measured prime

The all-prime inverse estimate gives $P(x)=0\bmod p$ with $H=\log M(P)\le g+O(\exp(-c/g))$ for an absolute $c>0$. The order hypothesis needed there holds because the largest dissociated set of positions has size at most $ng/\log2$. For a root $\alpha$ of $P$, all quotient classes above have the same size $e$ by transitivity. The product of a class is $\alpha_i^e$ times a root of unity for a root $\alpha_i$ of that class. Distinct products have nontorsion quotient, and they form one orbit. Their common absolute height is $eH/\deg P$. Their minimal polynomial $Q$ thus has degree $m=\deg P/e$ and log measure exactly $H$. Every positive power of a root of $Q$ retains its degree. Applying (2) at $Q$ and using the upper bound on $H$ proves (1). This step identifies $Q$ from the original integer polynomial; it requires no choice of a reduction of $Q$ at $p$.

For $P$ itself, let $q_1,\ldots,q_j$ be any distinct primes at which its degree drops. Raising to the product of the first $i-1$ primes preserves a nontrivial quotient of order $q_i$ between some two conjugates. Their images coalesce on raising to $q_i$, so each successive field degree drops by at least two. The fibers under any one positive power are contained in the original root-of-unity classes. Thus $2^j\le e$. If $\log e=o(g^{-2/3})$, the number of missed primes is $o(H^{-2/3})=o(z/\log z)$. Formula (2) applies directly to $P$ with the same leading constant. [Degrees of conjugate classes](../2026-12-14/the-sharp-logarithmic-weight-for-ordinary-subset-sums-in-a-prime-cycle.md#the-sharp-comparison-in-characteristic-zero)

In particular, for a fixed bound $F_0$ on $F(Q)$, (1) rules out arbitrarily small measured rates $g$ uniformly in the prime. On the remaining class $F(Q)\to\infty$ is necessary, and no unrestricted upper bound on it is proved here.

## A larger range for the discriminant of the original factor

Remove the greatest common divisor $a$ of the nonzero exponents of $P$, so $P(X)=P_0(X^a)$, and put $d_0=\deg P_0$. The new polynomial is irreducible, has the same Mahler measure, and satisfies $F(P)=F(P_0)$ exactly. Indeed the derivative formula for composition gives $|\mathrm{disc}(P)|=a^{a d_0}|\mathrm{disc}(P_0)|^a$, since the roots are units. This first step can remove arbitrarily many losses under powering without any cost in (1).

Let $\alpha_0$ be a root of $P_0$, put $K=\mathbb Q(\alpha_0)$, and write $b=[K\cap\mathbb Q^{\mathrm{ab}}:\mathbb Q]$ for the degree of the largest abelian subfield. The original polynomial obeys (1) whenever
~~~math
                    \log b=o\big(g^{-2/3}\log(1/g)\big).                \tag{3}
~~~
For a prime $q$ at which the degree drops, put $E=\mathbb Q(\alpha_0^q)$, $j=[K:E]$. We have $1<j\le q$. Equality $j=q$ would give $P_0(X)=P_{\alpha_0^q}(X^q)$, contradicting the exponent gcd. Otherwise $q$ and $j$ are coprime. Writing $y=N_{K/E}(\alpha_0)$ gives $y^q=(\alpha_0^q)^j$. Bézout yields a $`q`$th root of $\alpha_0^q$ in $E$. Its quotient with $\alpha_0$ is a nontrivial $`q`$th root of unity in $K$, so $\mathbb Q(\zeta_q)\subseteq K$. For any set of distinct dropped primes their cyclotomic fields have compositum of degree $\prod(q-1)$, which divides $b$. At most $\sqrt z$ of the missed primes up to $z$ are at most $\sqrt z$, and at most $O(\log b/\log z)$ are larger. Condition (3) thus omits $o(z/\log z)$ in the prime sum at $P_0$. This proves the assertion. [Power fields and cyclotomic degree losses](../2026-12-09/which-prime-strides-split-an-ordinary-binary-collision-into-separate-returns.md)

Since $b\le d_0\le\deg P\le n$ on this lift, no field computation is needed in the range $g=o((\log\log n/\log n)^{3/2})$. Indeed $g^{-2/3}\log(1/g)/\log n$ then tends to infinity. At these rates the original marked factor itself must meet the power-law discriminant and variance bounds. The field test (3) also applies at larger rates when $b$ is small.

## When the class product gives a multiplier in the same prime cycle

Let $\theta$ be the product of the class containing $\alpha$. Every automorphism of the splitting field fixing $\alpha$ preserves its class, so $\theta\in\mathbb Q(\alpha)$. We have $\theta=\zeta\alpha^e$ for a root of unity $\zeta$ in that same field. If its order is $h$, then $\varphi(h)\le d=\deg P$ and $h\le 2d^2$. The latter follows by multiplying the inequalities $\varphi(\ell^a)^2/\ell^a\ge1$ for odd prime powers and $\varphi(2^a)^2/2^a\ge1/2$.

If $P'(x)\ne0\bmod p$, Hensel's lemma embeds $\mathbb Q(\alpha)$ into $\mathbb Q_p$ with $\alpha$ reducing to $x$. Then $\theta$ reduces to a root $z=\xi x^e$ of $Q$ in $\mathbb F_p$, with $\xi^h=1$. The order of $z$ is at least $`\mathop{\mathrm{ord}}_p(x)/(2d^3)`$, since $z^h=x^{eh}$. If $P$ has any real conjugate, its field admits a real embedding, so $\zeta=\pm1$. In this case $P$ divides $Q(\pm X^e)$ over the integers with the appropriate sign, and the conclusion also holds at repeated reduction roots. In particular, when the original order exceeds $\sqrt p$, these roots $z$ still have order above $\sqrt p/(2n^3)$.

For $g\le s$ small, even the primes where some polynomial on the common list has a repeated root have cardinality at most $\exp[(1/8+o(1))ns^2/\log(1/s)]$ among the primes of bit length $n$. Indeed such a prime divides the nonzero discriminant of a polynomial on the list. At degree $d$ its log modulus is at most $d\log d+(2d-2)H$ by the ordinary Vandermonde bound; here $H\le s+O(s^3)$. Summing over the list multiplies its count by at most a polynomial in its maximum contributing degree, whose log is negligible by the degree estimate in the counting proof. This exceptional-prime estimate concerns the choice of a reduction of the class product. The discriminant bound (1) holds at every original prime. [Uniform list and its degree overhead](how-many-collision-factors-can-occur-at-a-slow-prime-multiplier.md#counting-the-candidate-polynomials)

For an example where the class product changes the multiplier, take the degree-ten Lehmer polynomial $L$ with exterior root $\tau$ and let $\alpha=\zeta_3\tau$. The polynomials $P=\mathrm{Res}_y(L(y),X^2+yX+y^2)$ and $Q=\mathrm{Res}_y(L(y),X-y^2)$ are irreducible of degrees 20 and 10. The two rotations of each conjugate of $\tau$ form one class. Distinct conjugates of the Salem number have nontorsion quotient, as an embedding can take one to the unique conjugate outside the unit circle. At $p=67$ one can take $\tau=16$ and $\zeta_3=29$ modulo $p$. The original multiplier is $x=62$ of order 11, and the class product gives $z=55$ of order 33. This example checks the passage to $z$ independently of the small-growth hypothesis.

~~~gp
L=y^10+y^9-y^7-y^6-y^5-y^4-y^3+y+1;
P=polresultant(L,x^2+y*x+y^2,y); Q=polresultant(L,x-y^2,y);
if(!polisirreducible(P) || !polisirreducible(Q) || poldegree(P)!=20 || poldegree(Q)!=10,error("degrees"));
p=67; t=Mod(16,p); u=Mod(29,p); a=u*t; z=t^2;
if(subst(P,x,a)!=0 || subst(Q,x,z)!=0 || poldisc(P)%p==0,error("roots"));
if(lift(a)!=62 || lift(z)!=55 || znorder(a)!=11 || znorder(z)!=33,error("orders"));
~~~
