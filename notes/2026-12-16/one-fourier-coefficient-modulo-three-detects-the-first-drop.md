# One Fourier coefficient modulo three detects the first drop

Let $`G_n`$ be the minimum of $`2^{\deg P}\|P^{[n]}\|_1`$ over minimal polynomials of nontorsion algebraic units, counting powered roots with multiplicity. Put

~~~math
 c_d=(G_{64d^6}/1024)\bmod2,\qquad
 L(q)=\frac54+\sum_{d\ge1} d c_d\frac{q^d}{1-q^d},
 \qquad a_n=[q^n]L=\sum_{d\mid n} d c_d\quad(n\ge1).
~~~

The degree-ten benchmark persists at every dyadic width from 64 onward **if and only if**

~~~math
                     a_{11\cdot7^{5k-1}}\equiv0\pmod3
                     \quad\text{for unboundedly many integers }k\ge1 .
~~~

Every rational weight-two form on $`\Gamma_0(31)`$ with 3-integral positive-index Fourier coefficients obeys this congruence for every $`k`$. Its Eisenstein series even has $`[q^{11\cdot7^j}]E\equiv0\pmod3`$ for every $`j\ge0`$. For the actual minimum following a drop, the coefficient $`a_{11\cdot7^j}`$ is divisible by three precisely for $`j<u`$, where $`u`$ is the first $`i\ge0`$ with $`c_{11\cdot7^i}=0`$. The same single-coefficient test characterizes any specified square-width gap threshold below.

There is also a test modulo two. Persistence is equivalent to **both integers**

~~~math
                       a_{3\cdot7^j},\qquad a_{11\cdot7^j}
~~~

**being even for unboundedly many $`j`$.** At persistence they are even for every $`j\ge0`$. At a first drop they are both even precisely for $`0\le j<u`$.

The two evenness conditions are exact classical modular relations: every rational form in $`M_2(\Gamma_0(31))`$ with 2-integral positive-index Fourier coefficients satisfies both at every $`j`$. The same test applies to the square-width positive-gap threshold below. The arithmetic premise still needed is simultaneous evenness for the minimizing scores at unbounded indices. [Earlier single-prime congruence modulo 25](one-more-hecke-digit-at-five-on-the-dyadic-coefficients.md)

## The single coefficient and its exact generating function

At persistence $`L=E=(31E_2(31z)-E_2(z))/24`$, whose coefficient at $`11\cdot7^j`$ is $`12(1+7+\cdots+7^j)`$. At a drop the first omitted eligible index $`M`$ and the transition bound $`b`$ described below satisfy $`b\le\sqrt2`$ for both selectors. The divisor formula gives

~~~math
  \frac{12a_{7^j}-a_{11\cdot7^j}}{11}
          =\sum_{i=0}^{j}7^i(c_{7^i}-c_{11\cdot7^i}).
~~~

The two strings are nested initial segments, since a present $`11d`$ gives $`d<bM/11<M`$ and all these indices are prime to 31. A contributing $`7^i`$ lies in $`[M/11,bM)`$, an interval with endpoint ratio $`11b<49`$. The largest $`7^i<M`$ contributes because $`11\cdot7^i\ge 11M/7>bM`$. Consequently the contributing exponents form a nonempty block of one or two consecutive integers, beginning at $`u`$. Each contributes one to $`a_{11\cdot7^j}`$ modulo three, since $`7\equiv1`$ and $`-11\equiv1\pmod3`$. This proves the claimed first failure with no return and the unconditional generating-function identity

~~~math
  (1-z)\sum_{j\ge0}a_{11\cdot7^j}z^j\pmod3
       \ \in\ \{0\}\ \cup\ \{z^u,\ z^u(1+z):u\ge0\}.
~~~

The zero numerator occurs exactly at persistence. The proof applies to either selector.

For the classical comparison, the cusp space consists of one conjugate pair of newforms. On both, $`T_5`$ has eigenvalue one; on $`E`$ it has eigenvalue six. Thus $`(T_5-I)/5`$ projects onto the Eisenstein line and preserves 3-integrality of positive coefficients by the good-prime Hecke formula. The Eisenstein part of a 3-integral form has 3-integral scalar, read at its first coefficient, and its coefficient at $`11\cdot7^j`$ is divisible by 3 for every $`j`$.

On the cusp space the eigenvalue of $`T_7`$ is $`x=2\beta-3`$ or its conjugate, where $`\beta=(1+\sqrt5)/2`$. Its trace is $`-4`$ and its norm is $`-1`$, so $`T_7^2+4T_7-I=0`$ there. The polynomial $`X^2+X-1`$ is irreducible modulo three and each of its roots in $`\mathbb F_9`$ has fourth power $`-1`$ by the field norm. Thus $`T_7^4+I=0`$ on the 3-integral cuspidal lattice modulo three. Let $`U_r`$ be the operator $`T_{7^r}`$, with $`U_{-1}=0`$ and $`U_0=I`$. In $`U_r=T_7U_{r-1}-7U_{r-2}`$ the fourth term is $`U_4=T_7^4-21T_7^2+49I`$, which vanishes modulo three. The companion matrix with rows $`(T_7,-7I)`$ and $`(I,0)`$ has fifth power with rows $`(U_5,-7U_4)`$ and $`(U_4,-7U_3)`$. It therefore has equal diagonal blocks and zero off-diagonal blocks modulo three, since $`U_5\equiv-7U_3`$. Its powers at $`5k`$ have zero lower-left block, giving $`U_{5k-1}\equiv0`$. Taking the coefficient at 11 proves the assertion for the cusp part, hence for every rational form with 3-integral positive coefficients. [Level-31 newforms and their eigenvalues](https://www.lmfdb.org/ModularForm/GL2/Q/holomorphic/31/2/a/a/) · [Prime-power Hecke recurrence](https://public.websites.umich.edu/asnowden/teaching/2013/679/L16.html)

## Two integral Hecke identities

The weight-two space at level 31 with trivial character consists of the Eisenstein line and the two conjugates of one normalized cusp form. On the Eisenstein line $`T_p`$ acts by $`1+p`$ at good primes. On the cusp form, put $`\beta=(1+\sqrt5)/2`$. Its eigenvalues at $`2,3,5,11`$ are respectively $`\beta,-2\beta,1,2`$. Evaluating on all three eigenforms proves

~~~math
                   T_3=2(T_5-T_2-I),\qquad T_{11}=2T_5.
~~~

For $`F=\sum b_nq^n`$ the good-prime formula at positive indices is $`[q^n]T_p F=b_{pn}+p b_{n/p}`$, with a noninteger index giving zero. Consequently $`b_{3n}`$ and $`b_{11n}`$ are even in $`\mathbb Z_{(2)}`$ whenever $`(n,33)=1`$ and all positive $`b_n`$ belong to $`\mathbb Z_{(2)}`$. Here $`\mathbb Z_{(p)}`$ denotes rational numbers with denominator prime to $`p`$. This convention includes the Eisenstein form $`E=(31E_2(31z)-E_2(z))/24`$ with constant term $`5/4`$. [Level-31 cusp eigenvalues](https://www.lmfdb.org/ModularForm/GL2/Q/holomorphic/31/2/a/a/) · [Eisenstein dimension and weight two](https://wstein.org/books/modform/weight_two.html) · [Hecke action](https://public.websites.umich.edu/asnowden/teaching/2013/679/L16.html)

## The first and last simultaneous evens

At persistence $`L=E`$. Following a drop there is a first omitted $`M\ge2`$ prime to 31, every positive $`t<M`$ prime to 31 is present, and every $`t\ge bM`$ is absent, with $`b=(17/6)^{1/6}<6/5`$. For $`d=7^i`$ these facts give $`c_d\ge c_{3d}\ge c_{11d}`$. For example, $`c_{11d}=1`$ gives $`3d<(3b/11)M<M`$. The two sorts of strict differences can occur only in the following intervals:

~~~math
 c_d-c_{3d}=1 \quad\Longrightarrow\quad M/3\le d\lt bM,
~~~

~~~math
 c_{3d}-c_{11d}=1 \quad\Longrightarrow\quad M/11\le d\lt bM/3.
~~~

Each interval contains **at most one** power of seven, since its endpoint ratio is respectively $`3b`$ or $`11b/3`$, both smaller than seven. There is at least one strict difference of either sort: the largest $`d=7^i<M`$ has $`c_d=1`$ and $`11d\ge11M/7>bM`$. This also shows that the first missing $`11\cdot7^u`$ occurs while $`7^u`$ is present. Indeed each of the three strings $`c_{t7^i}`$, for $`t=1,3,11`$, consists of initial ones and terminal zeros, since the factor seven exceeds $`b`$. [Arithmetic cutoff for the actual minima](../2026-12-15/how-a-first-drop-changes-a-positive-fraction-of-the-modular-coefficients.md#from-one-missing-coefficient-to-a-finite-transition-interval)

All divisors involved are odd. The two parities

~~~math
        a_{3\cdot7^j},\qquad a_{3\cdot7^j}+a_{11\cdot7^j}\pmod2
~~~

are therefore the partial sums through $`i=j`$ of the first and second differences, respectively. Each sum remains zero or switches permanently from zero to one. At least one switches, and the earliest switch occurs exactly at $`u`$. Since both displayed parities vanish precisely when both original coefficients are even, this proves the assertion.

In particular the two generating functions of these transformed Fourier sections have a common fixed denominator over $`\mathbb F_2`$, for the actual scores under either alternative. Each of

~~~math
 (1-z)\sum_{j\ge0}a_{3\cdot7^j}z^j,\qquad
 (1-z)\sum_{j\ge0}(a_{3\cdot7^j}+a_{11\cdot7^j})z^j
~~~

is zero or a single monomial. At a drop the least exponent of the nonzero numerators is $`u`$.

Alternatively, for $`0<\lambda<\log2`$ use $`c_d=\mathbf1_{31\nmid d}\mathbf1_{G_{d^2}\ge e^{\lambda d^2}}`$. The same proof works with $`b=\sqrt2`$: here also $`3b<7`$, $`11b/3<7`$ and $`11/7>b`$. If any unit has log measure below $`\lambda`$, its score eventually falls below the threshold. At the first omission a winner of degree $`D`$ and log measure $`H`$ satisfies $`(\lambda-H)M^2>D\log2`$. Its score at width $`n^2`$ is at most $`4^D e^{n^2 H}<e^{\lambda n^2}`$ for $`n\ge\sqrt2 M`$. If all units have log measure at least $`\lambda`$, every eligible index is present. Hence a **positive uniform gap** is equivalent to simultaneous evenness along an unbounded subsequence for some fixed $`\lambda>0`$ below $`\log2`$.

## Three dyadic observations with arbitrary cusp and Eisenstein components

Set $`m=2^j`$ and $`R_j=a_{25m}-7a_{5m}+11a_m`$. Every rational $`F\in M_2(\Gamma_0(31))`$ satisfies the corresponding identity with right-hand side zero. Indeed $`(T_5-I)(T_5-6I)=0`$, since the two cusp eigenvalues at five are both one. For $`5\nmid m`$, the $`m`$th coefficient of $`T_5^2 F`$ is $`b_{25m}+5b_m`$.

Put $`A_t=\sum_{i=0}^j2^i c_{t2^i}`$ for $`t=1,5,25`$. The actual divisor sums yield

~~~math
      R_j=5(A_1-6A_5+5A_{25})\equiv5(A_1-A_5)\pmod{25}.
~~~

Following a drop the indices contributing to $`A_1-A_5`$ form an interval of at most three consecutive exponents: the two selector strings are nested initial segments, and a contribution needs $`M/5\le2^i<bM`$, with $`5b<8`$. Some exponent contributes, since the largest $`2^i<M`$ has $`5\cdot2^i\ge5M/2>bM`$. Once contributions begin, their partial sum has odd part $`1,3`$ or $`7`$. Consequently $`v_5(R_j)=1`$ from that first contribution onward. At persistence $`R_j=0`$. This holds for the sharp selector and the square-width threshold. [Single-prime divisor identity](one-more-hecke-digit-at-five-on-the-dyadic-coefficients.md)

For $`j\not\equiv3\pmod4`$, the three observations have the exact best simultaneous error

~~~math
 \min_F\max_{s\in\{m,5m,25m\}}|a_s-b_s|_5=|R_j|_5 .
~~~

The minimum ranges over rational $`F`$ in the same space with **all** coefficients in $`\mathbb Z_{(5)}`$, and $`|5|_5=1/5`$. Moreover, **any two** of these three observations can be matched exactly by such a form even after a drop. Thus precision 25 and all three samples are necessary for detecting the failure by fitting these particular observations on this set of dyadics.

To prove this, let $`g=(f+f^\sigma)/2`$ for the normalized cusp form and its conjugate, write $`e=[q^m]E=2^{j+1}-1`$, $`v=[q^m]g`$. Both are 5-adic units: reducing $`\beta`$ at the ramified prime above five gives $`3`$, and the cusp recurrence there has characteristic polynomial $`(T-1)(T-2)`$. Hence the cusp coefficient is $`2^{j+1}-1\pmod{\sqrt5}`$, and its half-trace is congruent to $`e\pmod5`$. The rows of the three coefficient readings on the two rational forms $`(E,g)`$ are

~~~math
                     (e,v),\qquad(6e,v),\qquad(31e,-4v).
~~~

Their pairwise determinants are $`-5ev,-35ev,-55ev`$, each of valuation one. The two rows in any pair coincide modulo five, and the two target entries coincide modulo five by the divisor formula. Cramer's rule therefore gives an exact solution in $`\mathbb Z_{(5)}`$ for that pair. The annihilating linear functional has 5-integral coefficients, giving the lower bound $`|R_j|_5`$ for any triple fit. Matching the first pair makes the error on the third exactly $`R_j`$ and attains the bound. The optimal error is thus zero at persistence and exactly $`1/5`$ at all sufficiently large $`j\not\equiv3\pmod4`$ after a drop. [Related two-coefficient fit with prescribed Eisenstein constant](two-fourier-coefficients-of-a-level-31-form-at-the-first-drop.md)
