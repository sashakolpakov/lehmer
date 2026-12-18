# Ordinary subset sums in quotients of two integer boxes

Let $`p`$ be a prime, $`n=\lceil\log_2 p\rceil`$, and let $`x\in\mathbb F_p^\times`$ have multiplicative order at least $`n`$. Write

~~~math
 A=\left\{\sum_{i=0}^{n-1}e_ix^i:e_i\in\{0,1\}\right\},
 \qquad Y=|A|.
~~~

Given two vectors $`u,v\in\mathbb F_p^r`$ and an integer $`B\ge1`$, let $`\mathcal R(u,v;B)`$ consist of all finite fractions

~~~math
          \frac{a\cdot u}{b\cdot v},
          \qquad a,b\in[-B,B]^r\cap\mathbb Z^r,\quad b\cdot v\ne0 .
~~~

**Theorem.** There is an absolute $`C\ge2`$ such that, for every $`r\ge1`$ and $`0<\eta\le1`$,

~~~math
 |A\cap\mathcal R(u,v;B)|\ge Y^\eta
 \quad\Longrightarrow\quad
 \frac{\ln(2B)}{n}\ge\left(\frac{\eta}{Cr}\right)^{Cr^2}.                 \tag{1}
~~~

Both vectors can depend arbitrarily on the marked prime and multiplier. In particular, for fixed $`r,\eta,K>0`$, a chart of size parameter $`B\le Y^K`$ containing $`Y^\eta`$ endpoints gives $`Y\ge\exp(c_{r,\eta,K}n)`$ for all sufficiently large eligible primes. For fixed $`r`$ and $`\ln(2B)=o(n)`$, every such chart contains at most $`Y^{o(1)}`$ endpoints, simultaneously at every eligible multiplier. The proof extends the all-prime progression and projective-line criteria to quotients with independent numerator and denominator steps. [Earlier progression and projective criteria](when-many-ordinary-endpoints-lie-in-one-progression-or-projective-chart.md)

## Distinguishing tuples over a function field

Choose one label $`(a_d,b_d)`$ for each $`d`$ in $`D=A\cap\mathcal R(u,v;B)`$. In $`2r`$ indeterminates $`U,V`$ put $`P_d=a_d\cdot U`$ and $`Q_d=b_d\cdot V`$. At the original modular point $`(u,v)`$, all $`Q_d`$ are nonzero and the fractions $`P_d/Q_d`$ are distinct. Thus the polynomials

~~~math
              Q_d,\qquad P_dQ_e-P_eQ_d\quad(d\ne e)                       \tag{2}
~~~

are all nonzero there.

Choose $`h=\lceil64(1+r^8)^2/\eta^2\rceil`$, so $`\eta h/(1+r^8)>2\lceil\log_2(h+1)\rceil`$. For every integer $`1\le j\le n/h`$ form the sums $`\sum_{i=0}^{h-1}x^{ij}d_i`$ over all tuples in $`D^h`$. Each is a sum of shifted binary words of total width at most $`2n`$ with digits between $`0`$ and $`h`$. Expanding digits in binary and cutting each resulting word into two blocks of width at most $`n`$ bounds their number by

~~~math
                  M=Y^{\,2\lceil\log_2(h+1)\rceil}.                       \tag{3}
~~~

For every pair of tuples with equal modular sums impose the equation

~~~math
       \sum_{i=0}^{h-1}T^i
       \left(\frac{P_{d_i}}{Q_{d_i}}-\frac{P_{e_i}}{Q_{e_i}}\right)=0,   \tag{4}
~~~

cleared with the product of the distinct denominators appearing in the pair. The resulting integral equations $`F=0`$ have degree at most $`2h`$ in $`(U,V)`$, degree at most $`h-1`$ in $`T`$, and coefficient one-norm at most $`2h(rB)^{2h}`$. They all hold modulo $`p`$ at $`(x^j,u,v)`$.

Work now over $`k=\overline{\mathbb Q(T)}`$. Suppose some solution of the equations keeps (2) nonzero, and denote the specialized fractions by $`z_d`$. Extend the valuation at $`T=0`$ to $`k`$, normalized by $`\nu(T)=1`$. On a rational vector space of dimension $`s`$ inside $`k`$ its nonzero elements assume at most $`s`$ valuation values. Indeed any elements with distinct valuations are linearly independent over $`\mathbb Q`$ by the unique lowest term. Numerators of all $`z_d-z_e`$ lie in the rational span of the $`r^2`$ products $`U_iV_j`$, and their denominators in the span of the $`r^2`$ products $`V_iV_j`$. Hence the set $`W`$ of valuations of all nonzero differences has size at most $`r^4`$.

On the slot indices $`0,\ldots,h-1`$ join two different indices $`i,k'`$ if $`i+W`$ and $`k'+W`$ meet. Every vertex has degree at most $`|W-W|\le r^8`$. A greedy independent set has at least $`h/(1+r^8)`$ slots. Vary their labels independently and fix all other labels. Any two resulting sums $`\sum_i T^iz_{d_i}`$ differ, because the nonzero terms of their difference have pairwise distinct valuations. This gives at least $`|D|^{h/(1+r^8)}>M`$ distinct sums. But by (4) every two tuples equal at the modular point are equal at this solution, giving at most $`M`$ sums. This proves that the common zero set of (4) over $`k`$ lies in the union of the zero sets from (2).

## A bounded polynomial at each stride

The common zero set of (4) in affine $`2r`$-space has at most $`J=(2h)^{2r}`$ irreducible components. To see this, intersect successively with the equations and weight each component $`Z`$ by $`\deg(Z)(2h)^{\dim Z}`$. A proper hypersurface cut lowers dimension and gives total degree at most $`2h\deg(Z)`$ by affine Bézout. A contained component is retained and duplicates may be removed. Thus the sum of the weights never exceeds its initial value $`J`$. By irreducibility, on each component one member of (2) vanishes identically. Take $`G`$ to be the product of one such polynomial per component, with empty product one. It is integral, has degree at most $`2J`$ in the variables, and its modular value at $`(u,v)`$ is nonzero.

Over $`k`$ the equations (4) together with $`1-ZG=0`$ have no simultaneous solution in $`m=2r+1`$ variables. Jelonek's effective Nullstellensatz gives a certificate $`1=\sum_i H_i F_i`$ whose summands have total degree at most twice the product of at most $`m`$ input degrees, each used at most once. Here include $`1-ZG`$ among the $`F_i`$, and discard identically zero equations. One nonzero constant equation over $`k`$ gives a degree-zero certificate directly. At most one input degree exceeds $`2h`$, giving the uniform degree bound

~~~math
                     E=2(1+2J)(2h)^{2r}.                                 \tag{5}
~~~

All degrees in (5) concern $`U,V,Z`$ only. The separate degree of each input in $`T`$ remains at most $`h`$. This use of individual degrees keeps the final exponent quadratic in $`r`$. [Jelonek, *On the effective Nullstellensatz*, Theorem 1.1](https://doi.org/10.1007/s00222-004-0434-8)

Write the certificate equation as a linear system whose columns are the input polynomials times all monomials allowed by (5). Its rows are indexed by monomials of total degree at most $`E`$ in $`m`$ variables. There are at most $`\binom{E+m}{m}\le(Ch)^{Cr^2}`$ rows for an absolute $`C`$. The matrix has entries in $`\mathbb Z[T]`$. Consistency over $`k`$ implies consistency over $`\mathbb Q(T)`$ by equality of ranks. Choose a basis of columns of rank $`q`$ and $`q`$ rows giving a nonzero minor $`L_j(T)`$. Cramer's rule on those rows, followed by multiplication by $`L_j`$, gives an identity on all rows expressing $`L_j(T)`$ as an integral polynomial combination of the inputs. At $`T=x^j`$ the modular point satisfies all inputs on taking $`Z=1/G(u,v)`$. Thus $`L_j(x^j)=0\bmod p`$.

Every matrix entry has $`T`$-degree at most $`h`$. For the collision equations its coefficient one-norm obeys the bound after (4). For $`1-ZG`$ the one-norm is at most $`1+(2(rB)^2)^J`$ by (2). In the determinant expansion a product contributes at most the product of these one-norms, and there are at most $`q!`$ products. As $`h\ge r`$, increasing the absolute $`C`$ gives, uniformly in the number of labels or equations,

~~~math
 \deg L_j\le U_*,\qquad \ln\|L_j\|_1\le U_*\ln(2B),\qquad
 U_*=(Ch)^{Cr^2}.                                                        \tag{6}
~~~

## Selecting a stride and excluding every possible factor

Put $`L=U_*\ln(2B)`$. Suppose $`\ln(2B)/n<U_*^{-6}`$. Then $`n>U_*^6\ln2`$, $`U_*L<n/10`$, and $`n\ge20U_*h(1+L)`$ by enlarging the absolute constant in (6). The polynomials include $`L_1`$, whose one-norm is less than $`p`$. Its integer content is prime to $`p`$, so some primitive irreducible factor $`P`$ vanishes at $`x`$ modulo $`p`$. Its degree $`d`$ is between $`1`$ and $`U_*`$. Put $`H=\ln M(P)`$, where $`M(P)`$ is its Mahler measure. Then $`H\le L`$ by multiplicativity and the coefficient bound. Take

~~~math
                j=\left\lfloor\frac{n}{10U_*h(1+H)}\right\rfloor.
~~~

This lies in $`[1,n/h]`$ and is at least half the quantity inside the floor. The integer resultant of $`P(T)`$ and $`L_j(T^j)`$ is divisible by $`p`$. Evaluating the latter polynomial at the conjugates of a root $`\alpha`$ of $`P`$, including the leading coefficient of $`P`$ in the resultant formula, bounds its absolute value by $`\exp(dL+jU_*H)<p`$. Therefore the resultant vanishes over $`\mathbb Q`$ and $`L_j(\alpha^j)=0`$. With $`h_{\rm abs}`$ the absolute logarithmic height, the factor bound for $`L_j`$ gives

~~~math
       \frac{jH}{d}=h_{\rm abs}(\alpha^j)\le L,\qquad
       H\le20U_*^2h\,\frac{L}{n}(1+H).
~~~

The assumption on $`\ln(2B)/n`$ forces $`H\le40h/U_*^3\le40/U_*^2`$. For nonzero $`\alpha`$ of degree $`d`$ that is not a root of unity, Voutier's bound gives $`H\gg1/\ln^3(2d)`$, using bounded-degree finiteness for small $`d`$. This contradicts $`d\le U_*`$ for the absolute constant chosen in (6). The root zero is excluded by $`x\ne0`$. If $`P`$ is cyclotomic of conductor $`q`$, then $`q\le2d^2`$ by Euler's product inequality $`\varphi(q)\ge\sqrt{q/2}`$. The congruence gives $`x^q=1`$, whereas $`q\le2U_*^2<n\le\mathop{\mathrm{ord}}_p(x)`$. This proves $`\ln(2B)/n\ge U_*^{-6}`$. Substituting the value of $`h`$ proves (1) with a new absolute constant. [Voutier, *An effective lower bound for the height of algebraic numbers*](https://arxiv.org/abs/1211.3110) · [Earlier stride argument](when-many-ordinary-endpoints-lie-in-one-progression-or-projective-chart.md#two-estimates-for-shifted-endpoints)

## Modular-group balls at arbitrary centers

Let $`z=[z_0:z_1]\in\mathbb P^1(\mathbb F_p)`$ and $`H_0\in\mathrm{PGL}_2(\mathbb F_p)`$ be arbitrary. Take all matrices $`M\in\mathrm{SL}_2(\mathbb Z)`$ whose largest absolute entry is at most $`B`$. Every finite value of $`H_0Mz`$ belongs to a chart as in (1) of rank four. Indeed for either row $`(s,t)`$ of a representative of $`H_0`$ the corresponding homogeneous coordinate is the dot product of the four entries of $`M`$ in row order with

~~~math
                  (s z_0,s z_1,t z_0,t z_1).
~~~

With $`H_0`$ the identity the two coordinates require only the two steps $`z_0,z_1`$. This also works for centers at infinity. Consequently a family of such images covering $`Y^\eta`$ ordinary endpoints must have $`\ln(2B)\ge c\eta^{C_1}n`$ for absolute $`c,C_1>0`$.

In particular consider the ball of words of length at most $`\ell`$ in translation by one, its inverse, and negative inversion. The maximum absolute row-sum norm of each generator matrix is at most two, hence every word matrix has largest absolute entry at most $`2^\ell`$. If the image of that ball at $`z`$, followed by $`H_0`$, contains at least $`Y^\eta`$ distinct finite members of $`A`$, then

~~~math
                        1+\ell\ge c'\eta^{C_1} n .
~~~

Thus for fixed $`\eta,K>0`$ such a ball of radius at most $`K\ln Y`$ proves positive exponential growth at the original multiplier. Ordered tuples of labels or words need no multiplicity bounds since the hypothesis counts distinct ordinary endpoints. A proof of unrestricted growth would still require an argument covering multipliers for which no short ball or small quotient chart meets that many endpoints.
