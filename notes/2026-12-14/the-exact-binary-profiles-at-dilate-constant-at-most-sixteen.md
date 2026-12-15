# The exact binary profiles at dilate constant at most sixteen

Let $p$ be prime, $a=\lfloor\log_2\lceil\log_2 p\rceil\rfloor$, and let $x\in\mathbb F_p^\times$ have order at least $\lceil\log_2 p\rceil$. Write $Y_a(x)$ for the number of distinct ordinary binary sums of its first $a$ powers. Suppose a set $A$ of size $m$ satisfies $|A+xA|\le K m$. We consider sequences with $m\to\infty$ and $p/m\to\infty$, allowing the size to be chosen for existence examples. The sharp dilate theorem supplies a finite list of algebraic lifts and its limiting lower bound for the dilation ratio. [Sharp expansion constant](the-sharp-dilate-constant-at-a-prescribed-prime-field-set-size.md) · [Finite list of slopes](a-finite-polynomial-list-for-small-sums-of-dilates-in-prime-fields.md)

Let $\varphi=(1+\sqrt5)/2$, let $\rho$ be the real root of $X^3-X-1$, and set

~~~math
 G=2+\sqrt5,\qquad D(u)=(1+u)(1+u^{-1/2})^2,\qquad C=D(\rho)=8.119197\ldots .
~~~

For $3\le K\le16$, at every sufficiently late input of any such sequence the following alternatives hold.

| Expansion budget | Possible binary profiles |
| --- | --- |
| $3\le K<G$ | All $2^a$ sums are distinct. |
| $G\le K<C$ | Full injectivity or exactly $F_{a+3}-1$ sums, with $F_0=0,F_1=1$. |
| $C\le K\le16$ | The two preceding profiles and each cubic profile below for which $D(u)\le K$. |

The cubic profiles, in their order of appearance, are the ordinary binary sums at the real roots $u>1$ of

~~~math
 X^3-X-1,\qquad X^3-X^2-1,\qquad X^3-2X^2+X-1,\qquad X^3-X^2-X-1 .
~~~

Their thresholds are approximately $8.11920,8.22118,8.48391,8.57009$. Each listed profile occurs along eligible prime sequences, even when the budget equals its threshold. The worst limiting exponent $a^{-1}\ln Y_a$ is respectively $\ln2,\ln\varphi,\ln\rho$ in the three intervals. The cubic case also has an exact finite-width minimum: among the available profiles, the golden one is smallest at widths three through eight, and the plastic one is smallest at **every width from nine onward**. All agree through width two. [Verifier for all four series and the minima](verify_cubic_binary_dilate_profiles.py)

## Why there are exactly four cubics

A binary collision gives a nontorsion algebraic unit $\alpha$ dividing a signed word after removing an initial monomial. Every root of that signed polynomial has magnitude below two, by dominance of the leading term at $|z|\ge2$. Reversing the relation gives the same bound for the inverses. For the connection with the finite slope list, let $F$ be its fixed primitive irreducible polynomial at a recurring colliding slope. For any trimmed signed collision $W$ of degree less than $a$, a nonzero resultant with $F$ has absolute value at most $a^{\deg F} M(F)^a=o(p)$. Thus $F$ divides the signed word over the rationals and can be normalized as a monic unit polynomial. This same argument shows that its binary partition through width $a$ agrees with the prime partition. A root of unity of fixed degree gives bounded order, excluded at large primes. The sharp dilate bound requires

~~~math
                      \prod_{\sigma}(1+|\sigma\alpha|)\le K.
~~~

The product exceeds $2^d$ at degree $d$, by $1+r\ge2\sqrt r$, the norm-one-in-absolute-value condition and Kronecker's theorem. Thus even $K=16$ only admits $d\le3$. Degree one has no nontorsion unit. A quadratic inside this annulus is golden up to negation and inversion. Indeed a nonreal quadratic unit has both roots on the circle. A real quadratic with constant term one needs absolute trace at least three, forcing house greater than two. With constant term minus one, its trace must be zero or $\pm1$, and zero gives roots of unity. The golden product is $(1+\varphi)(1+1/\varphi)=G$. The endpoint count $F_{a+3}-1$ follows from the Zeckendorf normal form. Negation complements odd-indexed bits up to translation, and inversion reverses all sites up to dilation. [Exact golden count](../../research/lehmer-mahler-measure/subset-sums-when-a-power-has-a-totally-real-or-cm-lift.md)

For a cubic $X^3+bX^2+cX+e$, the root and inverse bounds give $|b|,|c|<6$, $e=\pm1$. Reducibility is equivalent to having root $1$ or $-1$. For the remaining polynomials a Sturm count on $(-2,-1/2)\cup(1/2,2)$ rules out three real roots in this set. With one real root, take signs and inverses so that this root $u$ lies in $(1,2)$. Its other two roots have modulus $u^{-1/2}$ and $e=-1$. The complete enumeration in the verifier gives just the four displayed polynomials. The roots respectively lie in $(1.32,1.33),(1.46,1.47),(1.75,1.76),(1.83,1.84)$ by opposite endpoint signs. Their products are $D(u)$, which increases strictly for $u>1$ by the expression $2+u+u^{-1}+2(u^{1/2}+u^{-1/2})$. The first of these units is also the classical smallest Pisot number. [Dufresnoy and Pisot](https://www.numdam.org/article/ASENS_1955_3_72_1_69_0.pdf#page=25)

At each cubic, for every $n$ we have $Y_n(u)\ge u^n$: the infinite binary fractional sums fill $[0,1/(u-1)]$, since the two first-digit subintervals cover it for $1<u\le2$. The $n$-digit prefixes therefore cover this interval by $Y_n$ intervals scaled by $u^{-n}$. Conversely distinct sums differ by more than $1/64$. The algebraic norm of their difference is a nonzero integer and both complex conjugates of the difference have absolute value less than $1/(1-u^{-1/2})<8$. The real diameter is $(u^n-1)/(u-1)$, giving $Y_n(u)\le1+64(u^n-1)/(u-1)<200u^n$. Each cubic therefore actually has a binary collision at sufficiently long widths and has limiting rate $\ln u$.

## Realizing the boundary budgets

Full injectivity with $K=3$ is witnessed by $x=2$ and growing intervals of size $o(p)$, since the mixed sumset has size $3m-2$ and $2^j<p$ for $j<\lceil\log_2 p\rceil$. For each unit $u$ above use the lattice $\Lambda=\mathbb Z[u]$ in its real and complex embedding space, and a body $B$ that is the product of centered intervals and complex disks of positive radius. The ratio of the volumes of $B+uB$ and $B$ is exactly the product of $1+|\sigma u|$.

For each large real $L$, take the lattice points in $LB+w$. Their sumset with their $u$-dilate lies inside the lattice points in $L(B+uB)+(1+u)w$. Average both lattice-point counts over $w$ in the quotient torus. The second translation has Haar distribution, since the nonzero integer linear map $1+u$ induces a surjection on the torus. The two means are exactly the corresponding volumes divided by the covolume. Thus some translate has dilation ratio at most the volume ratio, including equality as an allowed budget. The first count tends to infinity uniformly in the translate by containing a growing ball. At each $L$ choose a sufficiently large split prime so that reduction preserves the finite set cardinality and $p/m$ grows. Among the positive proportion of split primes one can also enforce the order condition: in a dyadic interval $(X,2X]$ the ineligible reductions divide the product of norms of $u^j-1$ through $\lceil\log_2(2X)\rceil$, of total logarithm $O_u((\ln X)^2)$. This constructs the claimed sequences. The averaging argument chooses the set size. At a prescribed size the sharp dilate theorem concerns the limiting ratio.

## The plastic generating function and the finite-width comparison

Write $S(z)=\sum_{n\ge0}Y_n(\rho)z^n=N(z)/Q(z)$ with $Q(0)=1$. The verifier contains the integer coefficients of $N$ and $Q$ for all four cubics. At the plastic number the numerator has degree 35 and the denominator degree 27, with factors

~~~math
 Q(z)=(1-z)^3(1+z+z^2)(1-z^2-z^3)
 (1-z+z^3-z^4+z^6-z^7-z^9+z^{10}-z^{12}-z^{17}+z^{18}-z^{19}).
~~~

The first coefficients are $1,2,4,8,14,24,38,59,90,134,196,282$. The pole at $z=1/\rho$ is simple. Evaluating its coefficient and checking the remaining poles gives

~~~math
 Y_n(\rho)=\frac{9106\rho^2+12032\rho+7323}{1725}\,\rho^n+O((6/5)^n).
~~~

Here is the finite proof behind the polynomial identity. For any of the cubics, read a pair of words from highest exponent to lowest, keeping their difference evaluated so far as a carry $s$. On digits $d,e$ the new carry is $us+d-e$. A complete match is a path from zero to zero. On such a path the real embedding of $s$ has absolute value at most $1/(u-1)<4$ by summing the remaining digits backwards. The other two embeddings have magnitude below $8$ by summing the prefix forward. Write $s=r_0+r_1u+r_2u^2$ in the integer power basis. Lagrange interpolation at the three roots bounds every $|r_i|<100$. Indeed each numerator coefficient of a Lagrange basis polynomial before dividing by $P'(u_j)$ has magnitude at most four. At the real root $P'(u)=|u-u'|^2>1$ since $u-\Re u'=(3u+b)/2>1$ in the four isolating intervals. At either nonreal root $`|P'(u')|^2=|\mathop{\mathrm{disc}}P|/P'(u)>1`$ since the four absolute discriminants are at least 23 and $P'(u)<9$. Thus each coefficient has magnitude less than $3\cdot8\cdot4=96$.

The verifier takes the forward-reachable carries inside the integer box of radius 100 and keeps those from which zero is reachable. The four resulting carry sets have sizes $179,49,13,7$. To recognize the least word of each endpoint in lexicographic order, track the set of carries attained by strictly smaller competitors. A digit one permits a competitor to start with zero there after an equal prefix. Reaching zero from a strictly smaller word permanently rejects the current prefix and all its extensions. With the rejecting state included this gives deterministic automata of $444,77,21,5$ states, respectively. Counting accepted words counts each distinct sum once. This construction is an instance of finite automata for Pisot representations. [Frougny and Pelantová, *Two applications of the spectrum of numbers*](https://www.irif.fr/~cf/publications/1512.04234.pdf)

For an automaton with transition-count matrix $T$ of size $s$, its counting series has denominator $\det(I-zT)$ and a numerator of degree at most $s-1$ before cancellation. Thus agreement with the reported $N/Q$ through degree $s+\max(\deg N,\deg Q)$ is a proof of identity. The verifier makes those exact comparisons. For the plastic asymptotic it uses the Schur recursion on the reversed degree-19 factor at $(6/5)X$ to place all its roots in the open unit disk after scaling. The cubic and cyclotomic factors account for the other poles. It checks the constant by polynomial remaindering in $\mathbb Q[\rho]$.

The four series and the Fibonacci formula give the finite-width minimum through width 63 by exact comparison. Thereafter every other available profile has at least $(29/20)^n$ endpoints, by its real root or by injectivity. This exceeds $200\rho^n$ since $\rho<4/3$ and $87^{64}>200\cdot80^{64}$. The comparison settles every later width.
