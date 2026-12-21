# A strict lower bound at each even cutoff of the binary partition

## The side from which the even integers are approached

At an $m$-bit prime $p$ let $y$ have order at least $m$. Partition the binary words of length $m$ by equality of their sums on $1,y,\ldots,y^{m-1}$. Let $S$ be the log number of classes and $L$ the integral span of all differences within classes. Put

~~~math
 s=S/m,\qquad r=m-\mathop{\mathrm{rank}}L,\qquad
 V=\ln\mathop{\mathrm{covol}} L,\qquad U=r-\frac{2(S-V)}{\ln m}.
~~~

Use natural logarithms and covolume in the span. Fix a constant $C>0$. For $U\le C$, $s\le\rho$ sufficiently small and $m$ sufficiently large the [single-partition theorem (2)](a-single-binary-partition-and-the-number-of-roots-off-the-unit-circle.md#what-the-partition-forces) gives a nontorsion algebraic unit $\beta$ reducing to $y$ with the identical partition. Write $P$ for its minimal polynomial, $d=\deg P\le r$, $H=\ln M(\beta)\le s$, and $h$ for the number of conjugates off the unit circle. We have $2\le h\le U+o(1)$ and $h$ is even.

**Theorem.** For $\rho$ sufficiently small depending on $C$, uniformly over these inputs,

~~~math
 \boxed{\displaystyle
 (U-h)\ln m\gg
   (r-d)\ln(2r)+\ln|\mathop{\mathrm{disc}} P|
                   +d H^{-1/3}\ln(1/H).}                              \tag{1}
~~~

In particular $U>h$. One obtains the full lower bound $`(U-h)\ln m\gg_B d\ln d`$ whenever $H\le B(\ln\ln d/\ln d)^3$ for a fixed $B>0$. It also holds when $h\le4$, as shown below. The proof for arbitrary bounded $h$ gives (1) without a restriction relating $H$ and the degree.

For the more precise estimate put

~~~math
 c=12^{-1/3},\qquad C_0=\tfrac32\ln(1/(3c))-\tfrac{25}{12},
 \qquad L_H=\ln(1/H).
~~~

As $H\to0$ with $U\le C$,

~~~math
 \begin{aligned}
 (U-h)\ln m
   &\ge r\ln r-d\ln d+\ln|\mathop{\mathrm{disc}} P|-O_C(r)
   \\ &\qquad +c d H^{-1/3}
             (L_H+\tfrac32\ln L_H+C_0-o(1)).
 \end{aligned} \tag{2}
~~~

The point is to retain the cost of very small nonzero radial distances in a determinant at a shorter, independently chosen length. Estimating just the original Vandermonde determinant can use up the entire $d\ln d$ term.

## The exact cutoff and a window of width one over log length

Fix $k\ge1$ and $\rho=(\ln2)/a$ with $a$ a sufficiently large integer depending on $k$. Write $`I_j(\rho)`$ for the infimum of $\ln M(\alpha)$ over nontorsion algebraic units with $`0<\ln M(\alpha)<\rho`$ and at most $2j$ conjugates off the circle. Use $+\infty$ for every empty extremum. For a real sequence $`a_m=o(\ln m)`$ let

~~~math
          F_m=\min\{s:s\le\rho,\ U\le 2k+a_m/\ln m\},
~~~

where the minimum ranges over all the primes and multipliers above. Then

~~~math
 \boxed{\displaystyle
 \lim_{m\to\infty} F_m=
 \begin{cases}
 I_{k-1}(\rho),&a_m\le0\text{ eventually, or }a_m\to0,
 \\ I_k(\rho),&a_m\to+\infty .
 \end{cases}}                                                        \tag{3}
~~~

In particular the exact cutoff $2$ admits no inputs for all sufficiently large $m$. The exact cutoff $4$ gives the infimum for Salem numbers in this range.

For a fixed $A>0$ and $`a_m=A`$, any additional inputs with $h=2k$ satisfy

~~~math
  (r-d)\ln(2r)+dH^{-1/3}\ln(1/H)+\ln|\mathop{\mathrm{disc}}P|\ll A .
                                                                         \tag{4}
~~~

Only finitely many minimal polynomials can supply them. In particular for $A\to\infty$ the measures of these extra polynomials satisfy
$H\ge(9/4-o(1))(\ln\ln A/\ln A)^3$, since $d\ll A$ and the [degree bound (3)](the-second-term-in-the-fourth-root-bound.md) applies on every sequence with $H\to0$. For each fixed $A$ one has the first limit in (3) also at $`a_m=A`$ if $\rho$ is chosen sufficiently small in terms of $k,A$. At a previously chosen $\rho$, (4) is a necessary condition for the extra polynomials.

Indeed use (1) with $C=2k+1$. Every lift has $`H<\rho`$, since $M(\beta)$ is a product of conjugates up to sign, hence a unit, and cannot have $a$-th power two. In the first range of (3), $h\ge2k$ is excluded by the positive lower bound in (1), and in the second range $h\ge2k+2$ is excluded. This gives the lower bounds on the minima by $s\ge H$. For the reverse inequalities, each fixed contributing unit has reductions on a positive proportion of primes at every sufficiently large length with $s\to H$ and $`U=h+O_\beta(1/\ln m)`$ by the [fixed-unit converse (3)](a-single-binary-partition-and-the-number-of-roots-off-the-unit-circle.md#the-converse-at-a-fixed-unit). Each such unit eventually passes the respective test. Thus the same limits hold after arbitrary deletions of a vanishing fraction of primes at each length. Finally (4) follows from (1) at $h=2k$, and its middle term alone becomes arbitrarily large when $\rho$ decreases. This proves the stated conclusions given (1).

## The cost of all the off-circle rows

For every off-circle root $`z_i`$ of $P$ put $`u_i=|\ln|z_i||`$ and write

~~~math
                    W=\sum_{i\ \mathrm{off}} \ln(1/u_i).
~~~

The roots occur in pairs $z,1/\bar z$ by reciprocity. By the [first bound on the radial distances (8)](a-single-binary-partition-and-the-number-of-roots-off-the-unit-circle.md#keeping-every-off-circle-pair), $W\ll d\ln(2d)$. In particular $`1/u_i\le\exp(O(d\ln(2d)))`$. We first prove

~~~math
               (U-h)\ln m\ge r\ln r-W-O_C(r).                         \tag{5}
~~~

Here one needs the error independent of $\ln\ln m$, even when the unit is fixed.

Take a sufficiently large absolute constant $`A_0`$ and keep the $q$ off-circle roots with $`m u_i\ge A_0 d\ln(2d)`$, ordered by decreasing $`u_i`$. Their rows $`(1,z_i,\ldots,z_i^{m-1})`$ belong to the complexified orthogonal complement of $L$ because the binary partition lifts. Multiply each expanding row by $`z_i^{1-m}`$. The entries now decay from the appropriate endpoint as $`e^{-ju_i}`$ at distance $j$.

For any linear combination of these rows of norm one the coefficients are at most $\exp(O(d\ln(2d)))$. Indeed $d\le r$ and $`r\ln r\ll_C\ln m`$, so the first and last $d$ columns are disjoint for large $m$. On these columns the two diagonal blocks, reversing the last $d$ columns, are row subsets of the Vandermonde matrices on the roots and their inverses. The full square matrices have inverse norm $\le\exp(O(d\ln(2d)))$ by the cofactor bound, since their determinants have modulus at least one and each cofactor costs at most $d^{d/2} e^{dH}$ by Hadamard. Restricting to a subset of rows preserves this lower singular value bound on row combinations. The two opposite blocks have entries at most $`\exp(-A_0 d\ln(2d)/2)`$, which gives the assertion on taking $`A_0`$ large enough.

Apply Gram–Schmidt in this order and let $`a_i`$ denote the one-norm of its $i$-th unit row. All the rows contributing to it decay at least as fast as $`e^{-ju_i}`$. Outside the two end intervals of length $`\lceil A_1 d\ln(2d)/u_i\rceil`$, the geometric tail bound for its one-norm is

~~~math
           \exp(O(d\ln(2d)))\, e^{-A_1 d\ln(2d)}/u_i\le 1
~~~

for sufficiently large absolute $`A_1`$. The earlier bound on $`1/u_i`$ justifies the last step. On the end intervals use Cauchy–Schwarz. Thus $`a_i\ll\sqrt{d\ln(2d)/u_i}`$, also if the intervals cover the word.

Complete the rows to an orthonormal basis. The [projection packing estimate (7)](a-single-binary-partition-and-the-number-of-roots-off-the-unit-circle.md#packing-by-minors-of-an-orthogonal-projection) gives

~~~math
       U\ln m\ge q\ln m+r\ln r-q\ln r-2\sum_{i=1}^q\ln a_i-O(r).
~~~

Each omitted root contributes at least $`\ln m-\ln(A_0 d\ln(2d))`$ to $W$. Substitution proves (5) since $`h=O_C(1)`$.

## A determinant at a separate length

Now take any integer $N\ge d$. Write $`S_N^*`$ for the log number of ordinary binary readings at $\beta$ over the integers, and let $`E_N`$ be the matrix of rows of powers through exponent $N-1$ at all roots of $P$. We claim

~~~math
   2(S_N^*-NH)
     \le d\ln d-\ln|\mathop{\mathrm{disc}}P|-W
                         +2d\ln(N/d)+h\ln N+O(d).                    \tag{6}
~~~

In the power basis of the order the reading matrix is $`V_N=E_d^{-1}E_N`$, with integral entries. Attaching unit cubes to the binary readings gives disjoint interiors within $`V_N[0,2]^N`$ since its first $d$ columns are the identity. The [zonotope volume formula](the-radial-contribution-and-the-largest-folded-minor.md#statements), Cauchy–Schwarz and Cauchy–Binet thus give

~~~math
   e^{2S_N^*}\le 4^d\binom Nd\det(V_NV_N^{\mathsf T})
                =4^d\binom Nd\frac{\det(E_NE_N^*)}{|\mathop{\mathrm{disc}}P|}.
~~~

For a pair $z=e^{u+i\phi}$ and $1/\bar z=e^{-u+i\phi}$ multiply the expanding row by the positive real scalar $e^{-(N-1)u}$. Subtract the contracting row from this scaled row. Their phases agree in each column. At column $j$ the new entry has modulus

~~~math
          |e^{-(N-1-j)u}-e^{-ju}|\le\min(1,Nu).
~~~

All pairs are disjoint. The total row scaling costs $e^{(N-1)H}$ in volume. Every remaining row has norm at most $\sqrt N$. Hence Hadamard yields

~~~math
 \det(E_NE_N^*)\le e^{2(N-1)H}N^d
                      \prod_{i\ \mathrm{off}}\min(1,Nu_i).
~~~

Here the square of each row saving accounts for both members of its pair. Bound the product by $N^h e^{-W}$ and use $\ln\binom Nd\le d\ln(eN/d)$ to get (6).

For $H\to0$ use the single length

~~~math
            N=\left\lceil dH^{-4/3} L_H^2\right\rceil .
~~~

It satisfies $`NH/(dH^{-1/3} L_H)\to\infty`$. The [fourth root lower bound (2)](the-second-term-in-the-fourth-root-bound.md) gives

~~~math
     2(S_N^*-NH)\ge
           c dH^{-1/3}(L_H+\tfrac32\ln L_H+C_0-o(1)).
~~~

Here $2d\ln(N/d)+h\ln N+O(d)=o(dH^{-1/3})$, since $`h=O_C(1)`$, $`\ln(N/d)=O(L_H)`$ and $`H^{1/3}L_H\to0`$. Combining with (6) and substituting in (5) gives (2). No transfer to a prime is needed at length $N$.

To deduce (1), first take $\rho$ small enough that $d$ is sufficiently large in terms of $C$, by finiteness in bounded degree and measure. Since $r\ge d$,

~~~math
         r\ln r-d\ln d\ge(r-d)\ln r .
~~~

The part $`O_C(r-d)`$ of the error in (2) is absorbed by this term, and $`O_C(d)`$ is absorbed by the positive measure term on further decreasing $\rho$. This proves (1). If $H\le B(\ln\ln d/\ln d)^3$, monotonicity of $H^{-1/3}\ln(1/H)$ gives a lower bound $`\gg_B\ln d`$ for this factor.

Finally if $h\le4$, either all off-circle roots are real or there is one nonreal quadruple. For each real off-circle root, the nonzero integer $P(1)$ or $P(-1)$ has modulus at least one. All other factors at the corresponding sign are bounded by three, so $`u_i\gg 3^{-d}`$. In the quadruple case all four radial distances equal $H/2$, so $W=4\ln(2/H)=O(\ln(2d))$ by the degree bound. In either case $W\ll d$, and (5) gives $`(U-h)\ln m\ge r\ln r-O_C(r)`$. This proves the further assertion for $h\le4$.

The argument does not establish a fixed fraction of $d\ln d$ for arbitrary bounded $h$ when the log measure decays much more slowly than the degree bound. It leaves open a uniform positive lower bound on $H$.
